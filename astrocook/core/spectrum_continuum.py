"""Continuum methods of :class:`~astrocook.core.spectrum.Spectrum`.

Part of the split of ``spectrum.py`` into thematic modules (phase 5): the
methods are defined here, in a mixin class that ``Spectrum`` inherits, and
are used as before (``spec.fit_continuum(...)``).
"""
import astropy.units as au
from copy import deepcopy
import dataclasses
import logging
import numpy as np
from scipy.interpolate import PchipInterpolator
from typing import Self, List, Union, cast

from astrocook.core.spectrum_operations import find_absorbed_regions, fit_powerlaw_to_regions
from astrocook.core.structures import DataColumn
from astrocook.core._spectrum_host import HostBase
from astrocook.core.telluric import telluric_transmission

logger = logging.getLogger(__name__)

#: The telluric transmission below which a pixel is not used for the
#: estimate of the continuum, but taken as absorbed (F188, Guido, 9 December
#: 2026): there the flux divided by the transmission amplifies the error of
#: the transmission. Measured on the mock ``telluric_column`` of the
#: development set of 7a.1-ter (a column with an error of 3 per cent in
#: optical depth on purpose), the continuum over the true one in the B band,
#: the A band and the H2O band at the red end: 0.984, 0.999, 1.018 without a
#: threshold, 0.985, 0.991, 1.010 with 0.5 (0.960, 0.858, 0.909 before
#: F188). A first measure, on a column that was not the transmission of the
#: combined flux (F189), had made the threshold look necessary (1.077 and
#: 1.116 without it): it is kept for a real column less accurate in the
#: cores of the deep lines than that of the mocks
TELLURIC_MIN_TRANSMISSION = 0.5


def flux_without_tellurics(data):
    """The flux and its error of a ``SpectrumData`` divided by the telluric
    transmission, and the pixels too deep to be used (below
    TELLURIC_MIN_TRANSMISSION, or not finite); the flux as it is and None
    without the column ``telluric`` or when the flux is already corrected
    (``telluric_transmission``). The estimate of the continuum works on
    these, so that ``cont`` is the intrinsic continuum and
    ``Spectrum.norm``, ``cont`` times the transmission, counts the
    tellurics once (F188)."""
    y, dy = data.y.values, data.dy.values
    trans = telluric_transmission(data)
    if trans is None:
        return y, dy, None
    trans = np.asarray(trans, dtype=float)
    deep = ~np.isfinite(trans) | (trans < TELLURIC_MIN_TRANSMISSION)
    # The deep pixels divided by the threshold: bounded, and absorbed
    div = np.where(deep, TELLURIC_MIN_TRANSMISSION, trans)
    return y / div, dy / div, deep


class ContinuumMixin(HostBase):
    """Estimate of the continuum: absorbed regions, interpolated or
    power-law continuum, continuum from manual knots.

    Mixed into ``Spectrum``, whose data and methods it uses: ``_data``,
    ``history``, ``x``, ``get_column``, ``has_aux_column``,
    ``update_column`` and ``_renormalize_model``. The results are new
    instances of the class (``self.__class__``).
    """

    def find_absorbed(self, smooth_len_lya: au.Quantity, smooth_len_out: au.Quantity, 
                      kappa: float, template: bool) -> Self:
        """
        Identify absorbed regions using V1 logic.

        Parameters
        ----------
        smooth_len_lya : Quantity
            Smoothing length for the Ly-alpha forest.
        smooth_len_out : Quantity
            Smoothing length outside the forest.
        kappa : float
            Sigma clipping threshold.
        template : bool
            Use PCA template (Not Implemented).

        With a column ``telluric`` (and the flux not corrected) the flux and
        its error are divided by the transmission, and the pixels below
        TELLURIC_MIN_TRANSMISSION are absorbed (F188).

        Returns
        -------
        Spectrum
            A new instance with the ``abs_mask`` column added/updated.
        """
        y, dy, deep = flux_without_tellurics(self._data)
        # Call Pure Function
        mask = find_absorbed_regions(
            x=self._data.x.quantity,
            y=y,
            dy=dy,
            z_em=self._data.z_em,
            smooth_len_lya=smooth_len_lya,
            smooth_len_out=smooth_len_out,
            kappa=kappa,
            template=template
        )
        if deep is not None:
            mask = np.asarray(mask, dtype=bool) | deep

        # State Update
        new_aux_cols = deepcopy(self._data.aux_cols)
        new_aux_cols['abs_mask'] = DataColumn(
            values=mask,
            unit=au.dimensionless_unscaled,
            description="Mask of absorbed regions (True=absorbed)"
        )
        new_data = dataclasses.replace(self._data, aux_cols=new_aux_cols)
        return self.__class__(data=new_data, history=self.history + [f"Found absorbed (kappa={kappa})"])
        
    def fit_continuum(self, fudge: Union[float, str], smooth_std_kms: float, 
                      mask_col: str = 'abs_mask', renorm_model: bool = False,
                      template: bool = False) -> Self:
        """
        Fit a continuum to the unabsorbed regions.

        Orchestrates: Interpolate -> Auto-Fudge -> Smooth -> Renormalize Model.
        With a column ``telluric`` (and the flux not corrected) the continuum
        is fitted to the flux divided by the transmission, the pixels below
        TELLURIC_MIN_TRANSMISSION excluded: ``cont`` is the intrinsic
        continuum (F188).

        Parameters
        ----------
        fudge : float or str
            Fudge factor. Can be a float or ``'auto'``. With ``'auto'`` the
            factor is computed from the residuals of the unabsorbed pixels
            around the interpolated continuum, which passes through those
            pixels: it is 1 by construction. In V1 the automatic fudge
            corrected the running mean from which V1 builds the continuum;
            V2 interpolates instead, so there is nothing to correct
            (findings register F3, accepted). The bias of the final
            smoothing is not corrected.
        smooth_std_kms : float
            Smoothing width for the continuum spline in km/s.
        mask_col : str, optional
            Name of the mask column to use. Defaults to ``'abs_mask'``.
        renorm_model : bool, optional
            If True, re-normalizes the 'model' column to the new continuum.
        template : bool, optional
            If True, uses a QSO template to trace Lyman-alpha emission.

        Returns
        -------
        Spectrum
            A new instance with the ``cont`` column added/updated.
        """
        from astrocook.core.spectrum_operations import (
            interpolate_continuum_mask, 
            compute_auto_fudge,
            smooth_spectrum
        )

        # 1. Validation & Setup
        if mask_col not in self._data.aux_cols:
            raise ValueError(f"Mask column '{mask_col}' not found. Run 'find_absorbed' first.")
        
        mask_abs = self._data.aux_cols[mask_col].values.astype(bool)
        
        # The telluric transmission, as in Spectrum.norm (None without the
        # column or when the flux is already corrected)
        telluric_vals = telluric_transmission(self._data)

        # The continuum is fitted to the flux divided by the transmission,
        # the deep pixels of the bands excluded (F188)
        y_div, _, deep = flux_without_tellurics(self._data)
        if deep is not None:
            mask_abs = mask_abs | deep
        y_fit = np.array(y_div, dtype=float)
        y_interp = None
        
        # --- NEW: Apply QSO Template Normalization ---
        if template:
            from astrocook.core.templates import qso_composite
            from scipy.interpolate import interp1d

            # The composite is in Angstroms. Convert to nm and shift to observed frame.
            x_template, y_template = qso_composite()
            x_template_nm = (x_template / 10.0) * (1.0 + self._data.z_em)

            # Interpolate template onto the current spectrum's grid (in nm)
            interp_fn = interp1d(x_template_nm, y_template, bounds_error=False, fill_value=1.0)
            y_interp = interp_fn(self.x.to_value(au.nm))

            # Normalize the working flux to flatten the emission peak
            valid = y_interp > 0
            y_fit[valid] = y_fit[valid] / y_interp[valid]
            logger.info("The continuum is fitted to the flux divided by the QSO template.")
        # ---------------------------------------------

        # 2. Step A: Interpolate (Raw Guess)
        # A ValueError (fewer than two unabsorbed pixels) reaches the
        # recipe: it returned the spectrum unchanged, with an ERROR in the
        # log only (phase 6, F95)
        cont_raw = interpolate_continuum_mask(
            x=self._data.x.values,
            y=y_fit, # Use flattened flux
            mask_abs=mask_abs
        )

        # 3. Step B: Auto-Fudge
        applied_fudge = 1.0
        if isinstance(fudge, str) and fudge.lower() == 'auto':
            applied_fudge = compute_auto_fudge(
                y=y_fit, # Use flattened flux
                mask_abs=mask_abs,
                cont_model=cont_raw
            )
            logger.info(f"Fudge factor from the data: {applied_fudge:.4f}.")
        else:
            try:
                applied_fudge = float(fudge)
            except (ValueError, TypeError):
                logger.warning(f"The fudge '{fudge}' is not a number: 1.0 is used.")

        cont_fudged = cont_raw * applied_fudge
        
        # 4. Step C: Smooth
        # We smooth the FLATTENED continuum to avoid smearing the template's Ly-a peak
        if smooth_std_kms > 0:
            cont_intrinsic = smooth_spectrum(
                x=self._data.x.quantity,
                y=cont_fudged,
                sigma_kms=smooth_std_kms,
                z_ref=self._data.z_em
            )
        else:
            cont_intrinsic = cont_fudged
            
        # --- NEW: Restore the Emission Peak ---
        if template and y_interp is not None:
            cont_intrinsic = cont_intrinsic * y_interp
        # --------------------------------------
        
        # 5. Build New Auxiliary Columns
        new_aux_cols = deepcopy(self._data.aux_cols)
        
        # [CRITICAL] Store the Intrinsic Continuum
        new_aux_cols['cont'] = DataColumn(
            values=cont_intrinsic,
            unit=self._data.y.unit, 
            description=f"Continuum (smooth={smooth_std_kms} km/s, fudge={applied_fudge:.3f}, template={template})"
        )
        
        # 6. Step D: Renormalize Model
        old_cont_col = self._data.aux_cols.get('cont')
        old_model_col = self._data.aux_cols.get('model')

        if renorm_model and old_cont_col is not None and old_model_col is not None:
            old_norm_vals = old_cont_col.values
            new_norm_vals = cont_intrinsic
            
            if telluric_vals is not None:
                old_norm_vals = old_norm_vals * telluric_vals
                new_norm_vals = new_norm_vals * telluric_vals

            new_model_col = self._renormalize_model(
                old_cont_vals=old_norm_vals,
                new_cont_vals=new_norm_vals,
                old_model_col=old_model_col
            )
            if new_model_col:
                new_aux_cols['model'] = new_model_col

        # 7. Create New Data Core
        new_data = dataclasses.replace(self._data, aux_cols=new_aux_cols)
        
        # 8. Return New Spectrum
        hist_entry = f"Fitted continuum (fudge={applied_fudge:.3f}, smooth={smooth_std_kms} km/s, template={template})"
        return self.__class__(data=new_data, history=self.history + [hist_entry])
    

    def fit_powerlaw(self, regions_str: str, kappa: float = 3.0) -> Self:
        """
        Fit a power-law continuum to specified rest-frame regions.

        Parameters
        ----------
        regions_str : str
            Comma-separated list of regions (e.g. ``'128.0-129.0, 131.5-132.5'``).
        kappa : float, optional
            Sigma-clipping threshold. Defaults to ``3.0``.

        Returns
        -------
        Spectrum
            A new instance containing the ``cont_pl`` column.
        """
        
        # 1. Call the pure function
        pl_values = fit_powerlaw_to_regions(
            x=self._data.x.values,
            y=self._data.y.values,
            dy=self._data.dy.values,
            z_em=self._data.z_em, # Get z_em from self
            regions_str=regions_str,
            kappa=kappa
        )
        
        # 2. Create new data core
        new_aux_cols = deepcopy(self._data.aux_cols)
        new_aux_cols['cont_pl'] = DataColumn(
            values=pl_values,
            unit=self._data.y.unit, # Power-law has same unit as flux
            description=f"Power-law fit to regions: {regions_str}"
        )
        
        new_data = dataclasses.replace(self._data, aux_cols=new_aux_cols)
        
        # 3. Return new Spectrum
        new_history = self.history + [f"Fitted power-law (regions={regions_str})"]
        return self.__class__(data=new_data, history=new_history)
    
    def update_continuum_from_knots(self, knots_x: List[float], knots_y: List[float], 
                                    renorm_model: bool = True) -> Self:
        """
        Update the continuum using a Cubic Spline through provided knots.

        Parameters
        ----------
        knots_x : list of float
            X-coordinates of the knots.
        knots_y : list of float
            Y-coordinates of the knots.
        renorm_model : bool, optional
            If True, re-normalizes the 'model' column.

        Returns
        -------
        Spectrum
            A new instance with the updated continuum.
        """
        # 1. Validation (Safe for numpy arrays)
        # Check for None first, then length. Avoid "if not knots_x" on arrays.
        # (They returned the spectrum unchanged with a WARNING, and the edit
        # of the continuum was lost; phase 6, F95)
        if knots_x is None or len(knots_x) == 0:
            raise ValueError("There are no knots to build the continuum from.")

        if len(knots_x) != len(knots_y):
            raise ValueError(f"The knots have {len(knots_x)} wavelengths and "
                             f"{len(knots_y)} fluxes.")

        # 2. Create Spline
        # (A failure returned the spectrum unchanged, with an ERROR in the log
        # only: the edit was lost; phase 6, F95)
        knots_x_arr = np.array(knots_x, dtype=float)
        knots_y_arr = np.array(knots_y, dtype=float)
        sorter = np.argsort(knots_x_arr)
        knots_x_arr, knots_y_arr = knots_x_arr[sorter], knots_y_arr[sorter]
        if len(knots_x_arr) < 2:
            raise ValueError("At least two knots are needed to build the continuum.")
        if np.any(np.diff(knots_x_arr) == 0):
            raise ValueError("Two knots have the same wavelength: move or remove "
                             "one of them.")
        cs = PchipInterpolator(knots_x_arr, knots_y_arr)

        # Evaluate on current grid
        new_cont = cs(self.x.value)

        # 3. Update 'cont' column
        new_spec = self.update_column('cont', new_cont, description="Spline from manual knots")
        
        # 4. Handle Model Renormalization (needs the old continuum, as in
        #    fit_continuum: without it the model is kept as it is)
        if (renorm_model and new_spec.has_aux_column('model')
                and self.has_aux_column('cont')):
            old_cont_col = self.get_column('cont')
            
            # We can use the helper we used in smooth_column/fit_continuum
            # Note: We access _data directly inside the class for the helper
            new_model_data_col = self._renormalize_model(
                old_cont_vals=cast(au.Quantity, old_cont_col).value,
                new_cont_vals=new_cont,
                old_model_col=self._data.aux_cols['model']
            )
            
            if new_model_data_col:
                # We use internal update logic to avoid creating two Spectrum objects
                new_aux = deepcopy(new_spec._data.aux_cols)
                new_aux['model'] = new_model_data_col
                new_data = dataclasses.replace(new_spec._data, aux_cols=new_aux)
                new_spec = self.__class__(new_data, new_spec.history)

        # 5. History
        new_spec.history.append("Updated continuum from knots")
        return new_spec
