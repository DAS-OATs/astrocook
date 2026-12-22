from astropy import units as au
from astropy.constants import c as c_light
import logging
import warnings

import numpy as np
from numpy.polynomial.polynomial import polyfit
from scipy.interpolate import interp1d
from scipy.ndimage import gaussian_filter1d, label, median_filter
from scipy.stats import binned_statistic
from typing import TYPE_CHECKING, Dict, List, Optional, Sequence, Tuple

from astrocook.core.atomic_data import ATOM_DATA, get_multiplet_velocity_lags, STANDARD_MULTIPLETS, xem_d
from astrocook.core.structures import DataColumn, SpectrumData 
from astrocook.core.units import FLUX_AUX_COLUMNS, has_no_unit
from astrocook.core.debug_hooks import request_debug_plot

if TYPE_CHECKING:
    from astrocook.core.spectrum import Spectrum

logger = logging.getLogger(__name__)

# We assume 'xem' (the Ly-alpha rest wavelength) is accessible here for the custom equivalency
# You must ensure this global is either imported or defined here (Technical Debt).
XEM_LYA = 121.567 * au.nm 
XEM_LYA_KM_S_ZERO = (XEM_LYA * (1 + 0.0)).to(au.km/au.s, equivalencies=au.equivalencies.doppler_optical(XEM_LYA)).value

def convert_axis_velocity(
    x_quantity: au.Quantity, 
    z_ref: float, # Renamed from zem
    target_unit: au.Unit
) -> au.Quantity:
    """
    Converts X-axis data between wavelength (nm) and velocity (km/s) space,
    using the V1 zero-point logic (Ly-alpha rest-frame relative to z_ref).
    """
    
    v_c = c_light.to(au.km/au.s).value
    
    # Define a custom conversion function
    # Lambda to Velocity (Forward)
    def lambda_to_v(lambda_val):
        # Use z_ref as the zero-point for the velocity conversion
        return np.log(lambda_val / (XEM_LYA.value * (1 + z_ref))) * v_c

    # Velocity to Lambda (Reverse)
    def v_to_lambda(v_val):
        return np.exp(v_val / v_c) * (XEM_LYA.value * (1 + z_ref))

    custom_equiv = [
        (au.nm, au.km/au.s, lambda_to_v, v_to_lambda),
        (au.Angstrom, au.km/au.s, lambda_to_v, v_to_lambda) # Add Angstrom
    ]
    
    if target_unit.is_equivalent(au.km/au.s) or target_unit.is_equivalent(au.nm):
        return x_quantity.to(target_unit, equivalencies=custom_equiv)
    else:
        return x_quantity.to(target_unit)

def convert_x_axis(spec_data: SpectrumData, z_ref: float, xunit: au.Unit) -> Tuple[au.Quantity, au.Quantity, au.Quantity]:
    """
    Performs X-axis conversion based on V1 logic and returns new Quantity arrays.
    """
    
    x = spec_data.x.quantity
    xmin = spec_data.xmin.quantity
    xmax = spec_data.xmax.quantity
    
    if xunit.is_equivalent(au.km/au.s) or x.unit.is_equivalent(au.km/au.s):
        # Use the V2 dedicated velocity conversion logic
        x_new = convert_axis_velocity(x, z_ref, xunit)
        xmin_new = convert_axis_velocity(xmin, z_ref, xunit)
        xmax_new = convert_axis_velocity(xmax, z_ref, xunit)
        
    else:
        # Simple wavelength-to-wavelength
        x_new = x.to(xunit)
        xmin_new = xmin.to(xunit)
        xmax_new = xmax.to(xunit)
    
    return x_new, xmin_new, xmax_new

def convert_y_axis(spec_data: SpectrumData, yunit: au.Unit
                   ) -> Tuple[DataColumn, DataColumn, Dict[str, DataColumn]]:
    """
    Performs Y-axis unit conversion on flux and error data using native Astropy methods.

    Returns
    -------
    tuple
        ``(y, dy, aux_cols)``: the converted flux and error columns, and the
        auxiliary columns, with those in flux units converted too and the
        others copied unchanged.
    """
    
    # Get Quantities from V2 Data
    y = spec_data.y.quantity
    dy = spec_data.dy.quantity

    # Apply standard Astropy conversion
    y_new = y.to(yunit) 
    dy_new = dy.to(yunit) 
    
    # Create new DataColumn instances
    new_y = DataColumn(y_new.value, yunit)
    new_dy = DataColumn(dy_new.value, yunit)

    new_aux_cols = {}
    original_y_unit = spec_data.y.unit # The unit of the data before conversion

    for name, data_col in spec_data.aux_cols.items():
        if name in FLUX_AUX_COLUMNS and has_no_unit(data_col.unit):
            # A continuum or a model without a unit is in the unit of the flux
            # (F130: it was left as it was, and the flux divided by the
            # continuum changed by the factor of the conversion)
            converted_quantity = au.Quantity(data_col.values, original_y_unit).to(yunit)
        elif data_col.unit.is_equivalent(original_y_unit):
            # Flux-like (equivalent to the unit of the flux)
            converted_quantity = data_col.quantity.to(yunit)
        else:
            # Another unit (quality flags, resolution): copied as it is
            new_aux_cols[name] = data_col
            continue
        new_aux_cols[name] = DataColumn(
            converted_quantity.value, yunit, description=data_col.description)

    return new_y, new_dy, new_aux_cols

def smooth_spectrum(
    x: au.Quantity,
    y: np.ndarray,
    sigma_kms: float, # std in km/s
    z_ref: float = 0.0
) -> np.ndarray:
    """
    Smooths a flux array using a Gaussian filter with a given std in km/s.
    """
    
    # 1. Smooth the result (V1's _gauss_convolve logic)
    if sigma_kms > 0:
        # 2. Convert x-axis to km/s to get pixel size
        # We need the x-axis as a Quantity to convert it
        x_kms = convert_axis_velocity(x, z_ref=z_ref, target_unit=au.km/au.s).value
        avg_dv = np.mean(np.gradient(x_kms))

        # 3. Convert smoothing std (km/s) to pixels
        smooth_std_pix = sigma_kms / avg_dv

        # 4. Apply the filter
        y_final = gaussian_filter1d(y, smooth_std_pix)
    else:
        # No smoothing requested
        y_final = y
        
    return y_final

def compute_flux_scaling(
    x_ref: np.ndarray, 
    y_ref: np.ndarray, 
    x_in: np.ndarray, 
    y_in: np.ndarray, 
    order: int = 0,
    smooth_window_kms: float = 1000.0  # The "Heavy" Smoothing Kernel
) -> np.ndarray:
    """
    Computes a flux scaling factor by comparing heavily smoothed versions of the spectra.
    
    Strategy:
    1. Resample both spectra onto a coarse velocity grid (~50 km/s).
    2. Apply a large Gaussian smooth (smooth_window_kms) to wash out local features.
    3. Compute the ratio of the smoothed profiles.
    4. Fit a polynomial (if order >= 0) or return the spline (if order < 0).
    """
    correction = np.ones_like(y_in)

    # 1. Identify Global Overlap
    x_min_ov = max(np.nanmin(x_ref), np.nanmin(x_in))
    x_max_ov = min(np.nanmax(x_ref), np.nanmax(x_in))
    
    if x_max_ov <= x_min_ov:
        return correction

    # 2. Define a Coarse Calculation Grid (Linear in Velocity / Log Lambda)
    # We use ~50 km/s pixels. This is high enough to trace the continuum 
    # but low enough to make smoothing instant.
    # c_kms = 299792.458
    # d_log_lam = 50.0 / c_kms
    # num_bins = int(np.log(x_max_ov / x_min_ov) / d_log_lam)
    
    # Simple Linear Approximation (sufficient for scaling)
    # Average x ~ 500nm -> 50km/s is ~0.08 nm.
    step_nm = (x_min_ov + x_max_ov) / 2.0 * (50.0 / 300000.0)
    num_bins = int((x_max_ov - x_min_ov) / step_nm)
    num_bins = max(num_bins, 10) # Safety floor

    bin_edges = np.linspace(x_min_ov, x_max_ov, num_bins + 1)
    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])

    # 3. Bin the Spectra (Handling "Shredded" Pixels naturally)
    # We ignore NaNs and negative fluxes to get a clean continuum estimate.
    mask_ref = (x_ref >= x_min_ov) & (x_ref <= x_max_ov) & (y_ref > 0) & np.isfinite(y_ref)
    mask_in = (x_in >= x_min_ov) & (x_in <= x_max_ov) & (y_in > 0) & np.isfinite(y_in)
    
    if np.sum(mask_ref) < 10 or np.sum(mask_in) < 10:
        return correction

    # binned_statistic handles unsorted/overlapped arrays automatically
    ref_binned, _, _ = binned_statistic(x_ref[mask_ref], y_ref[mask_ref], statistic='median', bins=bin_edges)
    in_binned, _, _ = binned_statistic(x_in[mask_in], y_in[mask_in], statistic='median', bins=bin_edges)

    # 4. Handle Gaps (Interpolate over empty bins)
    def fill_nans(arr):
        mask = np.isfinite(arr)
        if not np.any(mask): return arr
        return np.interp(np.arange(len(arr)), np.arange(len(arr))[mask], arr[mask])

    ref_filled = fill_nans(ref_binned)
    in_filled = fill_nans(in_binned)

    # 5. Heavy Gaussian Smoothing
    # Convert window (km/s) to bin pixels.
    # We used 50 km/s bins, so sigma ~ window / 50.
    sigma_pix = smooth_window_kms / 50.0
    
    ref_smooth = gaussian_filter1d(ref_filled, sigma_pix)
    in_smooth = gaussian_filter1d(in_filled, sigma_pix)

    # 6. Compute Ratio of Smoothed Profiles
    # Avoid div by zero
    valid = (in_smooth > 0)
    if np.sum(valid) < 5:
        return correction

    ratio_grid = np.ones_like(ref_smooth)
    ratio_grid[valid] = ref_smooth[valid] / in_smooth[valid]
    
    # 7. Generate Correction Model
    if order < 0:
        # Spline Interpolation (Follows the smooth ratio exactly)
        interp = interp1d(bin_centers, ratio_grid, kind='linear', fill_value='extrapolate')
        return interp(x_in)
        
    elif order == 0:
        # Robust Scalar (Median of the smooth ratio)
        scalar = np.nanmedian(ratio_grid)
        return np.full_like(y_in, scalar)
        
    else:
        # Polynomial Fit to the smooth ratio
        coeffs = np.polyfit(bin_centers[valid], ratio_grid[valid], order)
        # Note: np.polyfit returns coeffs highest-to-lowest. 
        # numpy.polynomial.polynomial.polyval expects lowest-to-highest.
        # We use np.polyval (standard) for consistency with polyfit.
        return np.polyval(coeffs, x_in)
    

def rebin_spectrum(
        x_in: au.Quantity, xmin_in: au.Quantity, xmax_in: au.Quantity,
        spec_data: SpectrumData,
        xstart: Optional[au.Quantity], xend: Optional[au.Quantity], 
        dx: au.Quantity, calc_unit: au.Unit,
        kappa: Optional[float], filling: float
    ) -> Tuple[au.Quantity, au.Quantity, au.Quantity, au.Quantity, au.Quantity,
               Optional[np.ndarray]]:
    """
    The rebinning of :func:`rebin_with_columns`, without other columns than
    the resolution.
    """
    return rebin_with_columns(x_in, xmin_in, xmax_in, spec_data, xstart, xend,
                              dx, calc_unit, kappa, filling)[0]


def rebin_with_columns(
        x_in: au.Quantity, xmin_in: au.Quantity, xmax_in: au.Quantity,
        spec_data: SpectrumData,
        xstart: Optional[au.Quantity], xend: Optional[au.Quantity],
        dx: au.Quantity, calc_unit: au.Unit,
        kappa: Optional[float], filling: float,
        mean_columns: Sequence[str] = ()
    ) -> Tuple[Tuple[au.Quantity, au.Quantity, au.Quantity, au.Quantity, au.Quantity,
                     Optional[np.ndarray]],
               Dict[str, np.ndarray]]:
    """
    High-performance vectorized rebinning (Inverse/Drizzle method)
    with optional local sigma clipping (single pass, upward only): pixels
    more than ``kappa`` sigma above a running median of the input pixels
    (spikes) are rejected; absorption features are never clipped, and a bin
    is never emptied by the clipping.

    Returns the new ``x``, ``xmin``, ``xmax``, ``y``, ``dy`` and resolving
    power (None without the column ``resol``), and the auxiliary columns
    named in ``mean_columns``, each the linear mean of its input pixels with
    the weights of the flux, over the pixels that the clipping of the flux
    keeps (F190). A pixel whose value is not finite does not enter the mean
    of its column; a new pixel with none is NaN.
    """
    # 1. Prepare Units and Arrays
    xunit_target = dx.unit
    # The zero of a velocity axis (F84): z_em when it is not kept
    if spec_data.z_ref is not None:
        z_ref = spec_data.z_ref
    else:
        z_ref = spec_data.z_em if spec_data.z_em else 0.0

    def _to_target_val(q: au.Quantity):
        if q is None: return None
        return convert_axis_velocity(q, z_ref, xunit_target).value

    # Output Grid
    if xstart is None: xstart_val = np.nanmin(_to_target_val(x_in))
    else: xstart_val = _to_target_val(xstart)

    if xend is None: xend_val = np.nanmax(_to_target_val(x_in))
    else: xend_val = _to_target_val(xend)
        
    dx_val = dx.to_value(xunit_target)
    edges_out = np.arange(xstart_val, xend_val + dx_val, dx_val)
    x_out_val = 0.5 * (edges_out[:-1] + edges_out[1:])
    N_out = len(x_out_val)
    
    # Input Arrays
    xmin_in_val = _to_target_val(xmin_in)
    xmax_in_val = _to_target_val(xmax_in)
    x_in_val = 0.5 * (xmin_in_val + xmax_in_val) # Center for interpolation
    
    y_val = spec_data.y.quantity.to_value(spec_data.y.unit)
    dy_val = spec_data.dy.quantity.to_value(spec_data.y.unit)
    
    # Extract resolution array if present
    resol_val = None
    if 'resol' in spec_data.aux_cols:
        # As R, whatever the unit of the column (#526): the drizzle below
        # averages 1/R^2
        from astrocook.core.resolution import column_to_resolving_power
        col = spec_data.aux_cols['resol']
        resol_val = column_to_resolving_power(col.values, col.unit)

    mean_vals = {name: np.asarray(spec_data.aux_cols[name].values, dtype=float)
                 for name in mean_columns}

    # Initial Mask (NaNs and bad pixels)
    valid_mask = np.isfinite(y_val) & (xmax_in_val > xmin_in_val) & (dy_val > 0)
    
    # --- HELPER: Core Drizzle Logic ---
    def _drizzle_pass(mask_in):
        # Filter inputs
        xmin_v = xmin_in_val[mask_in]
        xmax_v = xmax_in_val[mask_in]
        y_v = y_val[mask_in]
        dy_v = dy_val[mask_in]
        
        # Map Inputs to Outputs
        idx_start = np.searchsorted(edges_out, xmin_v, side='right') - 1
        idx_end = np.searchsorted(edges_out, xmax_v, side='left') - 1
        
        num = np.zeros(N_out)
        den = np.zeros(N_out)
        var = np.zeros(N_out)  # sum of weights^2 * sigma^2, for the error
        
        if resol_val is not None:
            res_v = resol_val[mask_in]
            num_res = np.zeros(N_out)
            den_res = np.zeros(N_out)
        else:
            num_res, den_res = None, None
        # Weighted sum and sum of the weights of each of the mean columns
        means = {name: (np.zeros(N_out), np.zeros(N_out)) for name in mean_vals}

        max_span = np.max(idx_end - idx_start) if len(idx_start) > 0 else 0
        
        for k in range(int(max_span) + 1):
            target_bin_indices = idx_start + k
            active = (target_bin_indices <= idx_end) & \
                     (target_bin_indices >= 0) & \
                     (target_bin_indices < N_out)
            
            if not np.any(active): continue
            
            valid_sub = np.where(active)[0]
            bin_idx = target_bin_indices[valid_sub]
            
            bin_edge_left = edges_out[bin_idx]
            bin_edge_right = edges_out[bin_idx+1]
            
            ov_min = np.maximum(xmin_v[valid_sub], bin_edge_left)
            ov_max = np.minimum(xmax_v[valid_sub], bin_edge_right)
            
            overlap_width = np.maximum(0.0, ov_max - ov_min)
            frac = overlap_width / dx_val
            
            sigma_sq = dy_v[valid_sub]**2
            weights = frac / sigma_sq
            
            np.add.at(num, bin_idx, y_v[valid_sub] * weights)
            np.add.at(den, bin_idx, weights)
            np.add.at(var, bin_idx, weights**2 * sigma_sq)

            # --- Proper 1/R^2 weighted resolution accumulation ---
            if resol_val is not None:
                valid_res = res_v[valid_sub] > 0
                if np.any(valid_res):
                    w_res = weights[valid_res]
                    inv_r_sq = 1.0 / (res_v[valid_sub][valid_res]**2)
                    np.add.at(num_res, bin_idx[valid_res], w_res * inv_r_sq)
                    np.add.at(den_res, bin_idx[valid_res], w_res)

            for name, (num_col, den_col) in means.items():
                col_v = mean_vals[name][mask_in][valid_sub]
                ok = np.isfinite(col_v)
                np.add.at(num_col, bin_idx[ok], col_v[ok] * weights[ok])
                np.add.at(den_col, bin_idx[ok], weights[ok])

        return num, den, var, num_res, den_res, means

    # --- PASS 1: Consensus ---
    num1, den1, _, num_res1, den_res1, _ = _drizzle_pass(valid_mask)
    
    # --- LOCAL CLIPPING (single pass, upward only) ---
    # Each pixel is compared with a running median of the input pixels
    # (robust against the outliers themselves, unlike the mean of the first
    # pass), over at least 5 pixels or the number of pixels per output bin.
    # Only pixels ABOVE the median are rejected (spikes, cosmic rays): the
    # cores of narrow absorption lines lie below a running median and were
    # clipped by a two-sided test (equivalent width of a 2.5-pixel line
    # reduced by ~20%; findings register F2, agreed with Guido).
    restore_candidates = None
    if kappa is not None and np.any(valid_mask):
        order = np.argsort(x_in_val)
        sorted_valid = order[valid_mask[order]]
        dx_in = np.nanmedian(xmax_in_val[sorted_valid] - xmin_in_val[sorted_valid])
        n_per_bin = int(np.ceil(dx_val / dx_in)) if dx_in > 0 else 1
        window = max(5, n_per_bin)
        window += 1 - window % 2  # odd
        y_median = np.full(len(y_val), np.nan)
        # Native float64: FITS data are often big-endian, which median_filter
        # does not support
        y_sorted = np.asarray(y_val[sorted_valid], dtype=np.float64)
        y_median[sorted_valid] = median_filter(y_sorted, size=window, mode='nearest')
        deviation = y_val - y_median
        is_outlier = valid_mask & (deviation > kappa * dy_val)
        restore_candidates = (is_outlier, deviation / dy_val)
        valid_mask = valid_mask & ~is_outlier

    # --- PASS 2: Final Rebinning ---
    num_final, den_final, var_final, num_res_final, den_res_final, means_final = \
        _drizzle_pass(valid_mask)

    # Never empty a bin by clipping: where all the pixels of a bin were
    # rejected, keep the one closest to the running median
    if restore_candidates is not None:
        is_outlier, score = restore_candidates
        emptied = (den_final <= 0) & (den1 > 0)
        if np.any(emptied):
            out_idx = np.flatnonzero(is_outlier)
            bin_of = np.searchsorted(edges_out, x_in_val[out_idx], side='right') - 1
            for b in np.flatnonzero(emptied):
                cand = out_idx[bin_of == b]
                if len(cand):
                    valid_mask[cand[np.argmin(score[cand])]] = True
            num_final, den_final, var_final, num_res_final, den_res_final, means_final = \
                _drizzle_pass(valid_mask)

    # Finalize Output
    valid_out = den_final > 0
    y_out_val = np.full(N_out, filling)
    dy_out_val = np.full(N_out, filling)
    
    y_out_val[valid_out] = num_final[valid_out] / den_final[valid_out]
    # Error of the weighted mean, as in V1: sqrt(sum w^2 sigma^2) / sum w,
    # with w = frac / sigma^2 (sigma / sqrt(N) for N equal, fully covered
    # pixels). 1 / sqrt(sum w) would be right only for frac = 1.
    dy_out_val[valid_out] = np.sqrt(var_final[valid_out]) / den_final[valid_out]
    
    # --- Finalize Resolution Array ---
    resol_out = None
    if resol_val is not None:
        resol_out = np.zeros(N_out)
        valid_res_out = den_res_final > 0
        inv_r_sq_out = num_res_final[valid_res_out] / den_res_final[valid_res_out]
        resol_out[valid_res_out] = 1.0 / np.sqrt(inv_r_sq_out)

    columns_out = {}
    for name, (num_col, den_col) in means_final.items():
        has = den_col > 0
        columns_out[name] = np.full(N_out, np.nan)
        columns_out[name][has] = num_col[has] / den_col[has]

    # Reconstruct Quantities
    x_out = au.Quantity(x_out_val, xunit_target)
    xmin_out = au.Quantity(edges_out[:-1], xunit_target)
    xmax_out = au.Quantity(edges_out[1:], xunit_target)
    y_out = au.Quantity(y_out_val, spec_data.y.unit)
    dy_out = au.Quantity(dy_out_val, spec_data.y.unit)
    
    return (x_out, xmin_out, xmax_out, y_out, dy_out, resol_out), columns_out

def follow_mask(old_lo: np.ndarray, old_hi: np.ndarray, mask: np.ndarray,
                new_lo: np.ndarray, new_hi: np.ndarray) -> np.ndarray:
    """
    A boolean mask on a new grid (F72, phase 7-bis, B7; rule chosen by
    Guido, 16 November 2026): a new pixel is masked if *any* masked old
    pixel overlaps it, over a width greater than zero.

    The rule is the cautious one for a mask of the absorbed pixels (True =
    absorbed, used to exclude pixels from the continuum): no absorbed pixel
    is let through, and a region grows by at most one new pixel on each
    side. A new pixel beyond the data, or with no masked old pixel on it, is
    False. A mask whose True means "good" would need the opposite rule
    (``all``): none exists in the package.

    Parameters
    ----------
    old_lo, old_hi : np.ndarray
        Edges of the old pixels, in the same unit as the new ones.
    mask : np.ndarray
        Boolean mask of the old pixels.
    new_lo, new_hi : np.ndarray
        Edges of the new pixels.
    """
    old_lo, old_hi = np.asarray(old_lo, float), np.asarray(old_hi, float)
    new_lo, new_hi = np.asarray(new_lo, float), np.asarray(new_hi, float)
    keep = np.asarray(mask, bool) & (old_hi > old_lo)
    out = np.zeros(new_lo.shape, dtype=bool)
    if not keep.any():
        return out
    lo, hi = old_lo[keep], old_hi[keep]
    order = np.argsort(lo)
    lo, hi = lo[order], hi[order]
    # Of the masked old pixels that start before the end of a new pixel, the
    # one that ends last: it overlaps the new pixel if it ends after its start
    n_before = np.searchsorted(lo, new_hi, side='left')
    reach = np.maximum.accumulate(hi)
    has = n_before > 0
    out[has] = reach[n_before[has] - 1] > new_lo[has]
    return out


def _window_counts(n: int, window_size: int) -> np.ndarray:
    """Number of pixels of the array inside a centred window, at each pixel
    (``window_size`` in the interior, fewer within h pixels of the edges)."""
    return np.convolve(np.ones(n), np.ones(window_size), mode='same')


def running_mean(y: np.ndarray, h: int) -> np.ndarray:
    """
    Computes a running mean of an array, over a window of ``2h + 1`` pixels.

    Within h pixels of the edges the window is truncated: the mean is taken
    over the pixels that exist (F30; zero padding used to bias it towards 0).
    """
    window_size = 2 * h + 1
    if window_size > len(y):
        logger.warning(f"The running-mean window ({window_size} pixels) is longer than "
                       f"the array ({len(y)} pixels): the mean of the whole array is used.")
        return np.full_like(y, np.mean(y))

    kernel = np.ones(window_size)
    return np.convolve(y, kernel, mode='same') / _window_counts(len(y), window_size)

def running_std(y: np.ndarray, h: int) -> np.ndarray:
    """
    Computes a running standard deviation (RMS with respect to the local mean),
    over a window of ``2h + 1`` pixels, truncated within h pixels of the edges
    (F30: the statistics use the pixels that exist, no zero padding).
    Uses the identity: var = <y^2> - <y>^2
    """
    window_size = 2 * h + 1
    if window_size > len(y):
        logger.warning(f"The running-std window ({window_size} pixels) is longer than "
                       f"the array ({len(y)} pixels): the standard deviation of the "
                       "whole array is used.")
        return np.full_like(y, np.nanstd(y))

    kernel = np.ones(window_size)
    counts = _window_counts(len(y), window_size)

    # 1. Running mean of y: <y>
    mean_y = np.convolve(y, kernel, mode='same') / counts

    # 2. Running mean of y squared: <y^2>
    mean_y_sq = np.convolve(y**2, kernel, mode='same') / counts

    # 3. Variance: <y^2> - <y>^2
    running_var = mean_y_sq - mean_y**2

    # 4. Clip small negative values due to floating-point errors
    running_var[running_var < 0] = 0

    return np.sqrt(running_var)

#: find_absorbed_regions: a pixel above the running mean by more than
#: SPIKE_KAPPA times its error and by more than SPIKE_MIN_FRACTION of the
#: mean is not used as a continuum anchor (#465). Upward spikes (cosmic
#: rays, bad pixels; frequent in NIR spectra) otherwise pulled the running
#: mean up until only the spikes were left as anchors: with 1% of the
#: pixels in spikes of 30 sigma the continuum came out 2-20 times too high.
#: The minimum fraction keeps the peaks of the emission lines, which the
#: running mean does not follow exactly, as anchors at high S/N: with 2%
#: the 5th percentile of the forest continuum dropped to 0.89 at S/N 100
#: and 0.56 at S/N 300 on the mocks; with 10% it stays at 0.95-0.98, as
#: without spike rejection. Spikes below 10% of the continuum are kept.
SPIKE_KAPPA = 5.0
SPIKE_MIN_FRACTION = 0.10
#: find_absorbed_regions: pixels where the median S/N over
#: LOCAL_SNR_WINDOW pixels is below LOCAL_SNR_MIN are not used as continuum
#: anchors (regions with no signal). Testing the S/N of each pixel instead
#: (y < 3 dy, as before #465) dropped the lower half of the noise at S/N
#: ~3, and the continuum came out 26% too high.
LOCAL_SNR_MIN = 1.0
LOCAL_SNR_WINDOW = 101


def _masked_window_mean(values: np.ndarray, valid: np.ndarray, h: int) -> np.ndarray:
    """Mean of the valid ``values`` in a window of 2h+1 pixels around each
    pixel (NaN where the window holds no valid pixel). Exact at the edges,
    where the window holds fewer pixels."""
    w = valid.astype(float)
    v = np.where(valid, values, 0.0)
    cs_v = np.concatenate(([0.0], np.cumsum(v)))
    cs_w = np.concatenate(([0.0], np.cumsum(w)))
    n = len(values)
    lo = np.clip(np.arange(n) - h, 0, n)
    hi = np.clip(np.arange(n) + h + 1, 0, n)
    num = cs_v[hi] - cs_v[lo]
    den = cs_w[hi] - cs_w[lo]
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(den > 0, num / den, np.nan)


def find_absorbed_regions(
    x: au.Quantity,
    y: np.ndarray, 
    dy: np.ndarray, 
    z_em: float,
    smooth_len_lya: au.Quantity, 
    smooth_len_out: au.Quantity, 
    kappa: float, 
    template: bool,
    maxiter: int = 100
) -> np.ndarray:
    """
    Finds absorbed regions by iterative clipping against a running mean.

    The running mean is taken over windows of ``smooth_len_lya`` (in the
    Lyman-alpha forest) or ``smooth_len_out`` (elsewhere), in km/s on the
    pixel grid, of the pixels not clipped yet; pixels below it by more
    than ``kappa`` times their error are clipped as absorbed. Pixels with
    no signal (median S/N below ``LOCAL_SNR_MIN``) and upward spikes
    (``SPIKE_KAPPA``, ``SPIKE_MIN_FRACTION``) are not used as continuum
    anchors either. Revised in #465 (spikes, F30, measured on the mock
    benchmark of phase 4).

    Returns
    -------
    np.ndarray
        Boolean mask, True for the pixels that are not continuum anchors
        (absorbed, without signal, or spikes).
    """
    
    # --- 1. Initial Masking ---
    mask_unabs = np.ones_like(y, dtype=bool)
    valid_data = ~np.isnan(y) & ~np.isnan(dy) & (dy > 0)
    mask_unabs[~valid_data] = False
    
    # Exclude the regions with no signal from being 'continuum anchors'
    from scipy.ndimage import median_filter
    with np.errstate(invalid='ignore', divide='ignore'):
        snr_pix = np.where(valid_data, y / dy, 0.0)
    local_snr = median_filter(snr_pix, size=LOCAL_SNR_WINDOW, mode='nearest')
    mask_unabs[local_snr <= LOCAL_SNR_MIN] = False
    
    # Define Ly-alpha proximity
    if z_em == 0.0:
        logger.warning("z_em is not set (0): smooth_len_out is used for the whole "
                       "spectrum, the Lyman-alpha forest included.")
        lya_prox_nm = -np.inf * au.nm
    else:
        lya_obs = (121.567 * au.nm) * (1 + z_em) 
        prox_kms = 5000 * au.km/au.s
        c_kms = 299792.458 * au.km/au.s
        lya_prox_nm = lya_obs * (1 - prox_kms / c_kms)

    # --- 2. Handle Template (Placeholder) ---
    y_proc = y.copy()
    if template:
        pass # Template logic would go here

    # --- 3. Calculate pixel size (dv) & Setup X ---
    x_kms = convert_axis_velocity(x, z_ref=0.0, target_unit=au.km/au.s).value
    dv = np.gradient(x_kms)
    x_val = x.value # Work with raw values for speed

    # --- 4. Define Regions ---
    in_lya_forest = (x < lya_prox_nm)
    out_of_forest = (x >= lya_prox_nm)
    
    intervals = [
        (in_lya_forest, smooth_len_lya),
        (out_of_forest, smooth_len_out)
    ]
    
    mask_clipped = np.zeros_like(y, dtype=bool) 
    mask_spike = np.zeros_like(y, dtype=bool)

    # --- 5. Iterative Clipping Loop ---
    for i in range(maxiter):
        
        y_rm_full = np.full_like(y, np.nan)
        
        for region_bool, smooth_len in intervals:
            mask_interval = region_bool & mask_unabs
            
            # Points of this interval not clipped and not spikes
            current_mask = mask_interval & ~mask_clipped & ~mask_spike
            
            if np.sum(current_mask) < 10: 
                continue
                
            # Window of smooth_len (km/s) on the pixel grid, from the
            # smallest pixel (#465: before, a window of smooth_len / 8 in
            # pixels of the clipped array, which grew as pixels were
            # clipped and was biased towards 0 at its edges, F30)
            dv_segment = np.abs(dv[current_mask])
            min_dv = np.min(dv_segment) if len(dv_segment) > 0 else 1.0
            if min_dv == 0: min_dv = 1.0 
            smooth_val = smooth_len.to_value(au.km/au.s)
            hwindow = max(3, int(smooth_val / min_dv / 2))
            
            y_rm = _masked_window_mean(y_proc, current_mask, hwindow)
            
            # Interpolate (in x) where the window held no anchor
            ok = np.isfinite(y_rm) & mask_interval
            if np.sum(ok) < 2:
                continue
            order = np.argsort(x_val[ok])
            y_rm_full[mask_interval] = np.interp(
                x_val[mask_interval], x_val[ok][order], y_rm[ok][order])

        # 6. Find new outliers: absorbed if below the mean by kappa sigma
        with np.errstate(invalid='ignore'):
            is_outlier = (y_proc - y_rm_full) < (-kappa * dy)
            # Spikes, recomputed at each iteration (not cumulative): pixels
            # next to an absorber can be above a mean still pulled down by
            # it, and come back when the mean settles
            spike_thr = np.maximum(SPIKE_KAPPA * dy,
                                   SPIKE_MIN_FRACTION * np.abs(y_rm_full))
            new_spike = ((y_proc - y_rm_full) > spike_thr) & mask_unabs
        
        is_outlier[~mask_unabs] = False 
        spikes_changed = bool((new_spike != mask_spike).any())
        mask_spike = new_spike
        
        if np.sum(is_outlier) == 0 and not spikes_changed:
            logger.debug(f"Clipping converged after {i+1} iterations.")
            break
        
        mask_clipped = mask_clipped | is_outlier 
        mask_unabs = mask_unabs & ~is_outlier
        
        if i == maxiter - 1:
            logger.warning(f"The clipping of the absorbed pixels did not converge in "
                           f"{maxiter} iterations: the mask of the last one is used.")

    return ~mask_unabs | mask_spike

def compute_auto_fudge(
    y: np.ndarray,
    mask_abs: np.ndarray,
    cont_model: np.ndarray
) -> float:
    """
    Calculates a scalar fudge factor to center the continuum residuals.
    Fixes the 'Low Bias' issue where sigma-clipped continuums sit too low.

    In ``Spectrum.fit_continuum`` it is applied to the interpolated
    continuum, which passes through the unabsorbed pixels, so it returns 1
    there (findings register F3, accepted: see ``fit_continuum``).
    """
    mask_unabs = ~mask_abs
    if np.sum(mask_unabs) < 10: 
        return 1.0
    
    y_valid = y[mask_unabs]
    model_valid = cont_model[mask_unabs]
    
    # Calculate Residuals (Data - Model)
    # If model is low, residuals are positive.
    with np.errstate(invalid='ignore'):
        residuals = y_valid - model_valid
    
    # Use Median to be robust against non-Gaussian outliers (a model of NaN
    # only is handled below: without the warning of numpy, phase 6)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="All-NaN slice encountered",
                                category=RuntimeWarning)
        avg_residual = np.nanmedian(residuals)
        avg_model = np.nanmedian(model_valid)
    
    if avg_model == 0 or np.isnan(avg_model): 
        return 1.0
    
    # V1 Logic: fudge = 1 + (residual / model)
    fudge_factor = 1.0 + (avg_residual / avg_model)
    
    return float(fudge_factor)

def interpolate_continuum_mask(
    x: np.ndarray,
    y: np.ndarray,
    mask_abs: np.ndarray
) -> np.ndarray:
    """
    Interpolates the unabsorbed points to create a raw continuum guess.
    """
    mask_unabs = ~mask_abs
    x_unabs = x[mask_unabs]
    y_unabs = y[mask_unabs]
    
    if len(x_unabs) < 2:
        raise ValueError("Cannot fit the continuum: fewer than 2 unabsorbed pixels.")
        
    # Simple linear interpolation over the gaps
    cont_interp = np.interp(x, x_unabs, y_unabs)
    return cont_interp

def fit_powerlaw_to_regions(
    x: np.ndarray,
    y: np.ndarray,
    dy: np.ndarray, # <-- ADD dy
    z_em: float,
    regions_str: str,
    kappa: float = 3.0, # <-- ADD kappa
    max_iter: int = 10  # Safety limit for iterations
) -> np.ndarray:
    """
    Fits a power-law continuum (linear in log-log space) to specified
    rest-frame regions.
    """
    
    # 1. Parse regions and select initial data
    all_x = []
    all_y = []
    all_dy = [] # We need dy for clipping

    for region in regions_str.split(','):
        if '-' not in region: continue
        rf_min, rf_max = map(float, region.split('-'))
        obs_min = rf_min * (1.0 + z_em)
        obs_max = rf_max * (1.0 + z_em)

        # Select valid, positive data within region
        indices = np.where((x >= obs_min) & (x <= obs_max) & (y > 0) & np.isfinite(y))[0]
        if len(indices) > 0:
            all_x.append(x[indices])
            all_y.append(y[indices])
            all_dy.append(dy[indices])

    if not all_x:
        raise ValueError("No valid data points found in specified regions.")

    x_sel = np.concatenate(all_x)
    y_sel = np.concatenate(all_y)
    dy_sel = np.concatenate(all_dy)

    # 2. Iterative Fit and Clip Loop
    mask = np.ones(len(x_sel), dtype=bool) # Start with all selected points
    intercept, slope = 0.0, 0.0

    for i in range(max_iter):
        if np.sum(mask) < 2:
            raise ValueError("Kappa-sigma clipping removed too many points to fit.")

        # A. Fit in log-log space using ONLY currently unmasked points
        x_fit = np.log10(x_sel[mask])
        y_fit = np.log10(y_sel[mask])
        intercept, slope = polyfit(x_fit, y_fit, 1)

        # B. Evaluate model on ALL selected points to check for outliers
        y_model_sel = (10**intercept) * (x_sel**slope)

        # C. Identify outliers: data is below model by more than kappa * sigma
        # We primarily care about clipping absorption (negative outliers)
        resid = y_sel - y_model_sel
        is_outlier = resid < (-kappa * dy_sel)

        # D. Update mask
        n_old = np.sum(mask)
        mask = mask & ~is_outlier # Keep only points that were good AND are not new outliers
        n_new = np.sum(mask)

        logger.debug(f"Power-law iter {i+1}: slope={slope:.3f}, clipped {n_old - n_new} points.")

        if n_new == n_old:
            break # Converged

    logger.info(f"Power-law continuum: slope {slope:.3f}, intercept {intercept:.3f}, "
                f"from {np.sum(mask)} of {len(x_sel)} pixels.")

    # 3. Generate final model over the FULL x-axis
    y_pl = (10**intercept) * (x**slope)
    return y_pl


def detect_regions(
    mask: np.ndarray,
    min_pix: int = 3
) -> Tuple[np.ndarray, int]:
    """
    Detects contiguous regions in a boolean mask (where True = region to detect).
    Returns an integer mask (0=background, 1, 2, 3...=regions) and the count.
    """
    # 1. Label contiguous regions
    # scipy.ndimage.label treats 0/False as background, non-zero as objects.
    region_map, num_regions = label(mask)
    
    # 2. Filter by minimum size
    if min_pix > 1 and num_regions > 0:
        # bincount gives the size of each region (index 0 is background)
        sizes = np.bincount(region_map.ravel())
        
        # Find labels that are too small
        # (Start from 1 because 0 is background)
        bad_labels = np.where((sizes < min_pix) & (np.arange(len(sizes)) > 0))[0]
        
        if len(bad_labels) > 0:
            # Set pixels of bad regions back to 0
            # np.isin is fast for checking multiple values
            mask_to_remove = np.isin(region_map, bad_labels)
            region_map[mask_to_remove] = 0
            
            # Re-label to ensure consecutive IDs (optional but nice)
            # (If we don't re-label, we might have gaps like 1, 3, 4...)
            # A quick way to re-label is just to run label() again on the cleaned mask
            region_map, num_regions = label(region_map > 0)

    return region_map, num_regions

def merge_regions_by_velocity(
    region_map: np.ndarray,
    x: au.Quantity,
    z_ref: float,
    merge_dv: float
) -> Tuple[np.ndarray, int]:
    """
    Merges contiguous absorption regions separated by less than a given
    velocity (dv) threshold.
    """
    if merge_dv <= 0:
        # No merging requested
        num_regions = len(np.unique(region_map)) - 1
        return region_map, num_regions

    # 1. Get velocity axis
    x_kms = convert_axis_velocity(x, z_ref=z_ref, target_unit=au.km/au.s).value

    # 2. Find the start/end *indices* of each region
    # Find where the region ID changes
    change_indices = np.where(np.diff(region_map) != 0)[0] + 1
    
    # Add start (0) and end (len-1)
    region_boundaries = np.unique(np.concatenate(([0], change_indices, [len(region_map)])))
    
    if len(region_boundaries) < 2:
        # No regions or only one region
        num_regions = len(np.unique(region_map)) - 1
        return region_map, num_regions

    # 3. Store region properties: {id: (v_min, v_max, [indices])}
    region_info = {}
    
    for i in range(len(region_boundaries) - 1):
        idx_start = region_boundaries[i]
        idx_end = region_boundaries[i+1] - 1 # Inclusive end index
        
        region_id = region_map[idx_start]
        if region_id == 0:
            continue # Skip continuum gaps

        # Get velocity range
        v_min = x_kms[idx_start]
        v_max = x_kms[idx_end]
        
        if region_id not in region_info:
            region_info[region_id] = {
                'v_min': v_min, 
                'v_max': v_max, 
                'indices': [idx_start, idx_end] # Store as min/max index
            }
        else:
            # This handles regions split by a single pixel
            info = region_info[region_id]
            info['v_min'] = min(info['v_min'], v_min)
            info['v_max'] = max(info['v_max'], v_max)
            info['indices'][0] = min(info['indices'][0], idx_start)
            info['indices'][1] = max(info['indices'][1], idx_end)

    if not region_info:
        logger.debug("merge_regions: No regions found to merge.")
        return region_map, 0

    # 4. Sort regions by starting velocity
    sorted_regions = sorted(region_info.items(), key=lambda item: item[1]['v_min'])
    
    # 5. Iterate and merge
    merged_map = np.zeros_like(region_map, dtype=int)
    if not sorted_regions:
        return merged_map, 0
        
    new_id_counter = 1
    
    # Start with the first region
    current_id, current_info = sorted_regions[0]
    current_v_max = current_info['v_max']
    current_idx_min = current_info['indices'][0]
    current_idx_max = current_info['indices'][1]
    
    for i in range(1, len(sorted_regions)):
        next_id, next_info = sorted_regions[i]
        
        # Calculate velocity gap
        v_gap = next_info['v_min'] - current_v_max
        
        if v_gap < merge_dv:
            # --- Merge ---
            # Extend the v_max and index_max of the current merged region
            current_v_max = max(current_v_max, next_info['v_max'])
            current_idx_max = max(current_idx_max, next_info['indices'][1])
        else:
            # --- Finalize previous region ---
            # Fill the merged_map with the new ID
            merged_map[current_idx_min:current_idx_max+1] = new_id_counter
            new_id_counter += 1
            
            # Start a new region
            current_v_max = next_info['v_max']
            current_idx_min = next_info['indices'][0]
            current_idx_max = next_info['indices'][1]

    # Finalize the last region
    merged_map[current_idx_min:current_idx_max+1] = new_id_counter
    
    # 6. Re-run 'detect_regions' to clean up any pixels in the map
    # that were part of the *original* mask but *outside* the new
    # min/max indices (e.g., gaps we just filled).
    final_map, final_num_regions = detect_regions(merged_map > 0, min_pix=1)

    logger.info(f"{len(sorted_regions)} absorbed regions merged into {final_num_regions} "
                f"(closer than {merge_dv} km/s).")
    
    return final_map, final_num_regions

def _find_kinematic_doublet_candidates(
    region_map: np.ndarray,
    x: au.Quantity,
    z_ref: float,
    multiplet_name: str,
    z_em: float
) -> List[Tuple[int, int, float]]:
    """
    Performs a kinematic region-overlap check to find doublet candidates.
    This is Step 2 & 3 of the new algorithm.
    """
    if not multiplet_name in STANDARD_MULTIPLETS:
        return []
    
    lines = STANDARD_MULTIPLETS[multiplet_name]
    if len(lines) < 2:
        return [] # Not a doublet

    # 1. Get velocity lags
    lags_kms = get_multiplet_velocity_lags(multiplet_name)
    secondary_line = lines[1]
    dv_kms = lags_kms[secondary_line] # e.g., ~498 km/s for CIV

    # 2. Get x-axis in velocity space
    x_kms = convert_axis_velocity(x, z_ref=z_ref, target_unit=au.km/au.s).value

    # 3. Create a "shifted" region map
    # Interpolate the region map onto an axis shifted by dv_kms
    # We use 'nearest' to preserve integer region IDs
    interp = interp1d(x_kms + dv_kms, region_map, kind='nearest', 
                      bounds_error=False, fill_value=0)
    shifted_map = interp(x_kms).astype(int)

    # 4. Find overlaps
    # Find where both original and shifted maps have a *non-zero* region ID
    overlap_mask = (region_map > 0) & (shifted_map > 0)
    if not np.any(overlap_mask):
        return []

    # 5. Get all (region_id, shifted_region_id) pairs
    overlapping_pairs = np.unique(
        np.stack((region_map[overlap_mask], shifted_map[overlap_mask])), 
        axis=1
    )

    # 6. For each unique pair, calculate the best-guess redshift
    candidates = []
    x_nm = x.to_value(au.nm)
    secondary_wave_nm = xem_d[lines[1]].to_value(au.nm)

    for (rid_1, rid_2) in overlapping_pairs.T:
        # Find the pixels corresponding to this specific overlap
        pair_mask = (region_map == rid_1) & (shifted_map == rid_2)

        # Calculate the geometric mean of the x-range of this overlap
        x_overlap_nm = x_nm[pair_mask]
        if len(x_overlap_nm) == 0: continue

        x_min = np.min(x_overlap_nm)
        x_max = np.max(x_overlap_nm)
        x_center = np.sqrt(x_min * x_max) # Geometric mean is good for log-space

        # Calculate the z_test for this overlap
        z_test = (x_center / secondary_wave_nm) - 1.0

        # Add (region_id_of_primary, z_test)
        candidates.append((rid_1, rid_2, z_test))

    return candidates

def rate_doublet_candidate(
    spectrum: 'Spectrum',
    region_mask_1: np.ndarray,
    region_mask_2: np.ndarray,
    multiplet_name: str,
    z_test: float,
    debug_rating: bool = False
) -> float:
    """
    Rates a doublet candidate using the R^2 score on the 
    NORMALIZED FLUX profiles (Power-Law Model).
    
    Physics: tau_1 = gamma * tau_2  ==>  F_1 = F_2 ^ gamma
    
    NOTE: region_mask_1 is the REDDER region (e.g., CIV_1550)
          region_mask_2 is the BLUER region (e.g., CIV_1548),
          as found by _find_kinematic_doublet_candidates
    """
    try:
        # 1. Get lines and data
        lines = STANDARD_MULTIPLETS[multiplet_name]
        primary_line, secondary_line = lines[0], lines[1] 
        
        lags_kms = get_multiplet_velocity_lags(multiplet_name)
        dv_kms = lags_kms[secondary_line] 

        f_1 = ATOM_DATA[primary_line]['f']
        f_2 = ATOM_DATA[secondary_line]['f']
        lam_1 = ATOM_DATA[primary_line]['wave']
        lam_2 = ATOM_DATA[secondary_line]['wave']
        
        if f_2 == 0: return 0.0
        
        # Exponent for the flux relationship: tau_1/tau_2 = (f1*lam1)/(f2*lam2)
        gamma_exp = (f_1 * lam_1) / (f_2 * lam_2)

        # 2. Get Velocity Grid (relative to primary), in the logarithmic
        # frame of the lags, c ln(lambda / lambda_primary) (F68, phase 7,
        # PR 7c.1): a linear frame, c dlambda / lambda, put the two lines
        # 0.4 (CIV), 1 (MgII), 6 (SiIV) and ~4100 km/s (Ly-a/Ly-b) apart
        primary_wave_obs = xem_d[primary_line] * (1.0 + z_test)
        c_kms = c_light.to_value(au.km / au.s)
        x_kms_test_frame = c_kms * np.log(
            (spectrum.x / primary_wave_obs).to_value(au.dimensionless_unscaled))

        # 3. Get Global Normalized Flux
        cont = spectrum.cont.value if spectrum.cont is not None else np.ones_like(spectrum.y.value)
        
        # Handle bad continuum or zero division
        norm_flux = np.ones_like(spectrum.y.value)
        valid_cont = (cont > 0)
        norm_flux[valid_cont] = spectrum.y.value[valid_cont] / cont[valid_cont]
        
        # Clip unphysical values for stability (flux must be >= 0 for power law)
        norm_flux = np.clip(norm_flux, 0.0, 1.5)

        # Global Interpolator
        interp_flux = interp1d(x_kms_test_frame, norm_flux, kind='linear', bounds_error=False, fill_value=1.0)

        # 4. Define Intersection Window
        v_region_blue = x_kms_test_frame[region_mask_2]
        v_region_red = x_kms_test_frame[region_mask_1]
        if len(v_region_blue) < 2 or len(v_region_red) < 2: return 0.0

        v_red_shifted = v_region_red - dv_kms 

        v_start = max(np.min(v_region_blue), np.min(v_red_shifted))
        v_end = min(np.max(v_region_blue), np.max(v_red_shifted))
        
        padding_kms = 30.0
        v_start -= padding_kms
        v_end += padding_kms

        if v_start >= v_end: return 0.0

        # Select grid points
        mask_compare = (x_kms_test_frame >= v_start) & (x_kms_test_frame <= v_end)
        v_compare = x_kms_test_frame[mask_compare]
        if len(v_compare) < 3: return 0.0

        # 5. Construct Vectors (Absorption Signal: 1 - F)
        
        # Y_data: The Blue Flux (Observed)
        flux_blue_raw = interp_flux(v_compare)
        Y_data = 1.0 - flux_blue_raw

        # Y_model: The Red Flux transformed to look like Blue
        # We sample Red at (v + dv)
        flux_red_raw = interp_flux(v_compare + dv_kms)
        
        # Apply Physics: F_blue_model = (F_red)^(gamma)
        flux_blue_model = np.power(flux_red_raw, gamma_exp)
        
        # Convert to "Absorption Signal" for correlation
        Y_model = 1.0 - flux_blue_model

        # 6. Calculate R^2
        # Note: We do NOT mean-subtract here. We want to match the absolute zero-point (continuum).
        ss_res = np.sum((Y_data - Y_model)**2)
        ss_tot = np.sum((Y_data - np.mean(Y_data))**2)
        
        if ss_tot == 0: return 0.0
            
        r2_score = 1.0 - (ss_res / ss_tot)
        
        if debug_rating:
            plot_data = {
                'title': f"{multiplet_name} z={z_test:.4f} (R2={r2_score:.3f})",
                'v_compare': v_compare,
                'Y_data': Y_data,   # Blue Absorption (1-F)
                'Y_model': Y_model, # Modeled Blue Absorption
            }
            request_debug_plot(plot_data)

        return max(0.0, r2_score)

    except ValueError as e:
        # A candidate that cannot be rated (too few pixels to interpolate)
        # is not a doublet; the other errors reach the recipe (phase 6)
        logger.debug(f"The {multiplet_name} candidate at z = {z_test:.5f} "
                     f"cannot be rated ({e}): score 0.")
        return 0.0
