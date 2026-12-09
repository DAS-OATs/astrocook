"""Generation of mock spectra."""
from typing import List, Optional, Tuple

import numpy as np
import astropy.units as au
from scipy.interpolate import CubicSpline

from astrocook.core.lsf_table import META_KEY as LSF_TABLE_KEY
from astrocook.core.spectrum import Spectrum
from astrocook.core.structures import DataColumn, SpectrumData
from astrocook.core.telluric import TELLURIC_COLUMN
from astrocook.mocks.physics import (
    C_KMS, FWHM_TO_SIGMA, add_optical_depth_local, bal_optical_depth,
    convolve_velocity, is_hydrogen, lyman_limit_optical_depth, optical_depth,
)
from astrocook.mocks.lsf import convolve_table
from astrocook.mocks.telluric import telluric_optical_depth
from astrocook.mocks.truth import MockTruth


def make_grid(lam_min_nm: float, lam_max_nm: float,
              dv_kms: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Pixel centres and edges (nm), uniform in velocity.

    Returns
    -------
    x, xmin, xmax : np.ndarray
        Centres and edges; the edges of adjacent pixels coincide.
    """
    step = np.log1p(dv_kms / C_KMS)
    n = int(np.floor(np.log(lam_max_nm / lam_min_nm) / step))
    edges = lam_min_nm * np.exp(step * np.arange(n + 1))
    x = np.sqrt(edges[:-1] * edges[1:])
    return x, edges[:-1], edges[1:]


def pixel_grid(truth: MockTruth) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Pixel centres and edges (nm) of ``truth``: those of
    :func:`make_grid`, or of the given pixels (``truth.pixels``), before
    the gaps of ``truth.noise_model`` are removed."""
    if truth.pixels is None:
        return make_grid(truth.lam_min_nm, truth.lam_max_nm, truth.dv_kms)
    xmin = np.asarray(truth.pixels.xmin_nm, dtype=float)
    xmax = np.asarray(truth.pixels.xmax_nm, dtype=float)
    if xmin.shape != xmax.shape or np.any(xmax <= xmin) or np.any(np.diff(xmin) <= 0):
        raise ValueError("the given pixels need increasing edges, xmax > xmin")
    return np.sqrt(xmin * xmax), xmin, xmax


def _fine_grid(truth: MockTruth) -> np.ndarray:
    """Sub-pixel centres (nm), uniform in velocity with the step
    ``dv_kms / oversample``, over the range of the given pixels."""
    assert truth.pixels is not None
    step = np.log1p(truth.dv_kms / int(truth.oversample) / C_KMS)
    lo, hi = truth.pixels.xmin_nm[0], truth.pixels.xmax_nm[-1]
    n = int(np.ceil(np.log(hi / lo) / step))
    return lo * np.exp(step * (np.arange(n) + 0.5))


def subpixel_grid(truth: MockTruth) -> Tuple[np.ndarray, np.ndarray]:
    """Pixel centres and the ``oversample`` sub-pixels per pixel (nm) on
    which the model of ``truth`` is computed (with given pixels, a grid
    uniform in velocity over their range, see
    :class:`~astrocook.mocks.GivenPixels`)."""
    if truth.pixels is not None:
        return pixel_grid(truth)[0], _fine_grid(truth)
    x, xmin, _ = make_grid(truth.lam_min_nm, truth.lam_max_nm, truth.dv_kms)
    k = int(truth.oversample)
    step = np.log1p(truth.dv_kms / C_KMS)
    sub = np.repeat(xmin, k) * np.exp(step * (np.tile(np.arange(k), len(x)) + 0.5) / k)
    return x, sub


def _bin_given_pixels(truth: MockTruth, values: np.ndarray) -> np.ndarray:
    """Average of ``values`` on the fine grid over each given pixel (the
    fine values constant over their sub-pixels)."""
    assert truth.pixels is not None
    sub = _fine_grid(truth)
    step = np.log1p(truth.dv_kms / int(truth.oversample) / C_KMS)
    edges = np.log(sub[0]) - 0.5 * step + step * np.arange(len(sub) + 1)
    cum = np.concatenate([[0.0], np.cumsum(values) * step])
    lo = np.log(np.asarray(truth.pixels.xmin_nm))
    hi = np.log(np.asarray(truth.pixels.xmax_nm))
    return (np.interp(hi, edges, cum) - np.interp(lo, edges, cum)) / (hi - lo)


def components_optical_depth(truth: MockTruth, sub_nm: np.ndarray,
                             components) -> np.ndarray:
    """Optical depth of ``components`` (with their Lyman limit, if
    ``truth.lyman_limit``) at the wavelengths ``sub_nm``. With
    ``truth.tau_floor`` each line only where it is above that value."""
    tau = np.zeros_like(sub_nm)
    lam_ang = sub_nm * 10.0
    for comp in components:
        if truth.tau_floor is None:
            tau += optical_depth(lam_ang, comp.series, comp.z, comp.logN,
                                 comp.b, comp.btur)
        else:
            add_optical_depth_local(tau, lam_ang, comp.series, comp.z, comp.logN,
                                    comp.b, comp.btur, truth.tau_floor)
        if truth.lyman_limit and is_hydrogen(comp.series):
            tau += lyman_limit_optical_depth(lam_ang, comp.z, comp.logN)
    return tau


def bal_tau(truth: MockTruth, sub_nm: np.ndarray) -> np.ndarray:
    """Optical depth of the BAL troughs of ``truth``."""
    tau = np.zeros_like(sub_nm)
    for trough in truth.bal_troughs:
        tau += bal_optical_depth(sub_nm * 10.0, truth.z_em, trough)
    return tau


def pixel_transmission(truth: MockTruth, transmission_sub: np.ndarray,
                       n_pixels: int) -> np.ndarray:
    """A transmission on the sub-pixels, convolved with the instrumental
    profile (the tabulated one of ``truth.lsf``, if any, else the Gaussian
    of ``truth.resol``) and averaged over each pixel."""
    k = int(truth.oversample)
    if truth.lsf is not None:
        _, sub = subpixel_grid(truth)
        flux_sub = convolve_table(transmission_sub, sub, truth.dv_kms / k, truth.lsf)
    else:
        flux_sub = convolve_velocity(transmission_sub, truth.dv_kms / k, truth.resol)
    if truth.pixels is not None:
        return _bin_given_pixels(truth, flux_sub)
    return flux_sub.reshape(n_pixels, k).mean(axis=1)


def _astro_tau(truth: MockTruth, sub: np.ndarray) -> np.ndarray:
    """The optical depth of everything but the tellurics of the exposures."""
    tau = components_optical_depth(truth, sub, truth.components)
    if truth.bal_troughs:
        tau += bal_tau(truth, sub)
    if truth.telluric is not None:
        tau += telluric_optical_depth(sub, truth.telluric)
    return tau


def exposure_fluxes(truth: MockTruth) -> Tuple[np.ndarray, List[np.ndarray]]:
    """Noiseless normalised flux of each exposure of
    ``truth.telluric_exposures`` (each with its own tellurics)."""
    assert truth.telluric_exposures is not None
    x, sub = subpixel_grid(truth)
    tau = _astro_tau(truth, sub)
    return x, [pixel_transmission(truth, np.exp(-tau - telluric_optical_depth(sub, e)),
                                  len(x))
               for e in truth.telluric_exposures.exposures]


def exposure_transmissions(truth: MockTruth) -> List[np.ndarray]:
    """The telluric transmission of each exposure of
    ``truth.telluric_exposures``, convolved and averaged over the pixels
    (before the gaps)."""
    assert truth.telluric_exposures is not None
    x, sub = subpixel_grid(truth)
    return [pixel_transmission(truth, np.exp(-telluric_optical_depth(sub, e)), len(x))
            for e in truth.telluric_exposures.exposures]


def telluric_exposures_transmission(truth: MockTruth) -> np.ndarray:
    """The weighted mean of the telluric transmissions of the exposures,
    convolved and averaged over the pixels (before the gaps), with their
    nominal weights: that of the truth map and of the noiseless flux."""
    assert truth.telluric_exposures is not None
    w = truth.telluric_exposures.normalized_weights()
    return sum(wi * t for wi, t in zip(w, exposure_transmissions(truth), strict=True))


def normalized_flux(truth: MockTruth) -> Tuple[np.ndarray, np.ndarray]:
    """Noiseless normalised flux, convolved and averaged over each pixel.

    The model is computed on ``oversample`` sub-pixels per pixel, convolved
    with the instrumental profile on that grid, then averaged over the
    sub-pixels of each pixel. The absorbers, the BAL troughs and the
    tellurics (in the observed frame) all come before the convolution.
    With ``telluric_exposures``, the weighted mean of the exposures. The
    pixels are all those of the grid (the gaps of ``noise_model`` are
    removed by :func:`generate`, see :func:`observed_pixels`).

    Returns
    -------
    x_nm, flux : np.ndarray
    """
    if truth.telluric_exposures is not None:
        x, fluxes = exposure_fluxes(truth)
        w = truth.telluric_exposures.normalized_weights()
        return x, sum(wi * f for wi, f in zip(w, fluxes, strict=True))
    x, sub = subpixel_grid(truth)
    return x, pixel_transmission(truth, np.exp(-_astro_tau(truth, sub)), len(x))


def _perturbation(truth: MockTruth, x_nm: np.ndarray) -> np.ndarray:
    """The smooth perturbation p of :class:`~astrocook.mocks.ContinuumShape`
    (from the seed of the mock, its own stream)."""
    shape = truth.continuum_shape
    assert shape is not None
    lo, hi = float(np.min(x_nm)), float(np.max(x_nm))
    step = np.log1p(shape.perturbation_scale_kms / C_KMS)
    n = int(np.ceil(np.log(hi / lo) / step)) + 3
    knots = np.log(lo) - step + step * np.arange(n)
    rng = np.random.default_rng([truth.seed, 3])
    values = shape.perturbation_rms * rng.standard_normal(n)
    return CubicSpline(knots, values)(np.log(x_nm))


def continuum(truth: MockTruth, x_nm: np.ndarray) -> np.ndarray:
    """Power law plus the Gaussian emission lines of ``truth`` (each with
    its shift from the systemic z_em and its asymmetry); with
    ``continuum_shape`` the power law broken and the whole perturbed; with
    a continuum of the given pixels, that one (``x_nm`` must then be the
    pixels of the grid)."""
    if truth.pixels is not None and truth.pixels.cont is not None:
        cont = np.asarray(truth.pixels.cont, dtype=float)
        if cont.shape != np.shape(x_nm):
            raise ValueError("the given continuum needs one value per pixel")
        return cont
    power_law = truth.cont_amplitude * (x_nm / truth.cont_ref_nm) ** truth.cont_slope
    shape = truth.continuum_shape
    if shape is not None and shape.break_rest_nm is not None:
        x_break = shape.break_rest_nm * (1.0 + truth.z_em)
        at_break = truth.cont_amplitude * (x_break / truth.cont_ref_nm) ** truth.cont_slope
        power_law = np.where(x_nm < x_break,
                             at_break * (x_nm / x_break) ** shape.slope_blue, power_law)
    bumps = np.zeros_like(x_nm)
    for line in truth.emission_lines:
        centre = line.rest_nm * (1.0 + truth.z_em) * (1.0 + line.shift_kms / C_KMS)
        if not -1.0 < line.asymmetry < 1.0:
            raise ValueError(f"asymmetry must be between -1 and 1, not {line.asymmetry}")
        # Two half-Gaussians (the same one when asymmetry = 0)
        fwhm = np.where(x_nm < centre, line.fwhm_kms * (1.0 + line.asymmetry),
                        line.fwhm_kms * (1.0 - line.asymmetry))
        sigma = fwhm / C_KMS * centre * FWHM_TO_SIGMA
        bumps += line.amplitude * np.exp(-0.5 * ((x_nm - centre) / sigma) ** 2)
    out = power_law * (1.0 + bumps)
    if shape is not None and shape.perturbation_rms > 0:
        out = out * (1.0 + _perturbation(truth, x_nm))
    return out


def snr_factor(truth: MockTruth, x_nm: np.ndarray) -> np.ndarray:
    """The S/N relative to the nominal one at each pixel: the blaze of the
    orders and the fall of the blue arm of ``truth.noise_model`` (1
    without them)."""
    out = np.ones(np.shape(x_nm))
    model = truth.noise_model
    if model is None:
        return out
    if model.blaze_depth:
        phase = np.log(np.asarray(x_nm)) / np.log1p(model.order_width_kms / C_KMS)
        out = out * (1.0 - model.blaze_depth * np.sin(np.pi * phase) ** 2)
    if model.blue_fall_nm is not None:
        fall = 0.5 * (1.0 + np.tanh((np.asarray(x_nm) - model.blue_fall_nm)
                                    / model.blue_fall_width_nm))
        out = out * np.maximum(fall, 0.02)
    return out


def noise_sigma(truth: MockTruth, cont: np.ndarray, true_flux: np.ndarray,
                x_nm: Optional[np.ndarray] = None) -> np.ndarray:
    """Error per pixel of ``truth`` (see :class:`MockTruth`, ``snr`` and
    ``noise_floor``), from the continuum and the noiseless flux; the true
    sigma of the given pixels, if any; divided by :func:`snr_factor` at
    ``x_nm`` when a noise model is set."""
    if truth.pixels is not None and truth.pixels.sigma is not None:
        return np.asarray(truth.pixels.sigma, dtype=float)
    sigma_cont = cont / truth.snr
    if truth.noise_model is not None and x_nm is not None:
        sigma_cont = sigma_cont / snr_factor(truth, x_nm)
    if truth.noise_floor is None:
        return sigma_cont
    a = float(truth.noise_floor)
    if not 0.0 <= a <= 1.0:
        raise ValueError(f"noise_floor must be between 0 and 1, not {a}")
    ratio = np.clip(true_flux / cont, 0.0, None)
    return sigma_cont * np.sqrt(a + (1.0 - a) * ratio)


def rebinned_noise(rng: np.random.Generator, n: int, native: float,
                   phase: float) -> np.ndarray:
    """Unit-variance noise on ``n`` pixels, correlated as by a rebinning
    from native pixels of size ``native`` (in pixels), shifted by
    ``phase`` pixels: each pixel the overlap-weighted sum of the white
    noise of the native pixels it covers, divided by the norm of its
    weights."""
    if native <= 0:
        raise ValueError(f"rebin_pixel must be positive, not {native}")
    phase = float(phase) % native
    m0 = -1
    m1 = int(np.ceil((n - phase) / native)) + 1
    native_edges = phase + native * np.arange(m0, m1 + 1)
    edges = np.unique(np.concatenate([np.arange(n + 1, dtype=float),
                                      native_edges[(native_edges > 0) & (native_edges < n)]]))
    mid = 0.5 * (edges[:-1] + edges[1:])
    length = np.diff(edges)
    j = np.minimum(np.floor(mid).astype(int), n - 1)
    m = np.floor((mid - phase) / native).astype(int) - m0
    white = rng.standard_normal(m1 - m0 + 1)
    num = np.bincount(j, weights=length * white[m], minlength=n)
    # Sum of the squared weights per (pixel, native pixel) pair
    key = j * (m1 - m0 + 2) + m
    uniq, inv = np.unique(key, return_inverse=True)
    w = np.bincount(inv, weights=length)
    den = np.bincount(uniq // (m1 - m0 + 2), weights=w**2, minlength=n)
    return num / np.sqrt(den)


def unit_noise(truth: MockTruth, rng: np.random.Generator, n: int) -> np.ndarray:
    """Unit-variance noise of ``n`` pixels: white, or correlated by the
    rebinning of ``truth.noise_model``."""
    model = truth.noise_model
    if model is None or model.rebin_pixel is None:
        return rng.standard_normal(n)
    return rebinned_noise(rng, n, model.rebin_pixel, model.rebin_phase)


def observed_pixels(truth: MockTruth, x_nm: np.ndarray) -> np.ndarray:
    """True for the pixels outside the gaps of ``truth.noise_model``."""
    keep = np.ones(np.shape(x_nm), dtype=bool)
    if truth.noise_model is not None:
        for lo, hi in truth.noise_model.arm_gaps_nm:
            keep &= ~((x_nm >= lo) & (x_nm <= hi))
    return keep


def spike_indices(truth: MockTruth, n_pixels: int) -> np.ndarray:
    """Pixel indices of the spikes of ``truth`` (reproducible from the seed)."""
    rng = np.random.default_rng([truth.seed, 1])
    return np.sort(rng.choice(n_pixels, size=truth.n_spikes, replace=False))


def _combine_exposures(truth: MockTruth, x: np.ndarray, cont: np.ndarray,
                       fluxes: List[np.ndarray], rng: np.random.Generator
                       ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The flux and the error of the combination of the exposures (see
    :class:`~astrocook.mocks.TelluricExposures`), and the weight of each
    exposure in each pixel (its inverse variance, zero where clipped)."""
    te = truth.telluric_exposures
    assert te is not None
    w = np.array(te.normalized_weights())
    ys, sigmas = [], []
    for wi, f in zip(w, fluxes, strict=True):
        sigma = noise_sigma(truth, cont, cont * f, x) / np.sqrt(wi)
        ys.append(cont * f + unit_noise(truth, rng, len(x)) * sigma)
        sigmas.append(sigma)
    y_e, s_e = np.array(ys), np.array(sigmas)
    keep = np.ones(y_e.shape, dtype=bool)
    if te.clip_sigma is not None and len(fluxes) > 2:
        median = np.median(y_e, axis=0)
        keep = np.abs(y_e - median) <= te.clip_sigma * s_e
        keep[:, ~keep.any(axis=0)] = True
    ivar = np.where(keep, 1.0 / s_e**2, 0.0)
    return ((ivar * y_e).sum(axis=0) / ivar.sum(axis=0), 1.0 / np.sqrt(ivar.sum(axis=0)),
            ivar)


def generate(truth: MockTruth, truth_columns: bool = True) -> Spectrum:
    """Mock spectrum for ``truth``.

    The spectrum has the true continuum (with emission lines) in the
    ``cont`` column and the noiseless flux in ``mock_flux``; ``z_em`` and the resolving power are
    set (the latter also in the metadata, so that it survives a save). A
    mock with a tabulated LSF (``truth.lsf``) carries it, as the
    :class:`~astrocook.core.lsf_table.LSFTable` of the spectrum (7d.8).

    With ``truth_columns=False`` the two columns are left out, as for an
    observed spectrum: the recipes would otherwise use the true continuum
    (in the MCP pilot an agent fitted on it). The flux is the same.

    With ``telluric_exposures`` the flux is the combination of the
    exposures, and with its ``column`` the spectrum has the column
    ``telluric`` (not a truth column: a pipeline would give it). With
    ``noise_model`` the error column is the true sigma times its
    ``error_scale``, and the pixels in its gaps are left out.
    """
    x, xmin, xmax = pixel_grid(truth)
    cont = continuum(truth, x)
    rng = np.random.default_rng(truth.seed)
    noisy = truth.snr is not None or (truth.pixels is not None
                                      and truth.pixels.sigma is not None)
    weights = None
    if truth.telluric_exposures is None:
        _, flux = normalized_flux(truth)
        true_flux = cont * flux
        if not noisy:
            y = true_flux.copy()
            dy = np.zeros_like(x)
        else:
            dy = noise_sigma(truth, cont, true_flux, x)
            y = true_flux + unit_noise(truth, rng, len(x)) * dy
    else:
        _, fluxes = exposure_fluxes(truth)
        w = truth.telluric_exposures.normalized_weights()
        true_flux = cont * sum(wi * f for wi, f in zip(w, fluxes, strict=True))
        if not noisy:
            y = true_flux.copy()
            dy = np.zeros_like(x)
        else:
            y, dy, weights = _combine_exposures(truth, x, cont, fluxes, rng)
    if truth.n_spikes:
        spikes = spike_indices(truth, len(x))
        y[spikes] += truth.spike_amplitude * (dy[spikes] if noisy else cont[spikes])

    unit = au.dimensionless_unscaled
    aux = {
        "cont": DataColumn(cont, unit, description="True continuum"),
        "mock_flux": DataColumn(true_flux, unit, description="Noiseless flux"),
    } if truth_columns else {}
    if truth.resol is not None:
        # The resolution goes into the resol column only (#526)
        aux["resol"] = DataColumn(np.full(len(x), float(truth.resol)), unit,
                                    description="Resolving power")
    te = truth.telluric_exposures
    if te is not None and te.column:
        # The transmission of the combination: the exposures with the
        # weights and the clipping of the flux, as a fit of the tellurics to
        # the combined spectrum would give it (F189; their nominal mean
        # without noise)
        if weights is None:
            trans = telluric_exposures_transmission(truth)
        else:
            t_e = np.array(exposure_transmissions(truth))
            trans = (weights * t_e).sum(axis=0) / weights.sum(axis=0)
        aux[TELLURIC_COLUMN] = DataColumn(
            trans ** (1.0 + te.column_residual), unit,
            description="Telluric transmission (of the combination of the exposures)")
    if truth.noise_model is not None:
        dy = dy * truth.noise_model.error_scale
        keep = observed_pixels(truth, x)
        if not keep.all():
            x, xmin, xmax, y, dy = (a[keep] for a in (x, xmin, xmax, y, dy))
            aux = {k: DataColumn(c.values[keep], c.unit, description=c.description)
                   for k, c in aux.items()}
    meta: dict = {"MOCK": True}
    if truth.lsf is not None:
        meta[LSF_TABLE_KEY] = truth.lsf.as_lsf_table()
    data = SpectrumData(
        x=DataColumn(x, au.nm), xmin=DataColumn(xmin, au.nm),
        xmax=DataColumn(xmax, au.nm),
        y=DataColumn(y, unit), dy=DataColumn(dy, unit),
        aux_cols=aux, meta=meta, z_em=truth.z_em)
    return Spectrum(data)
