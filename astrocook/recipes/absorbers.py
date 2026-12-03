from astrocook._renamed import renamed
import astropy.units as au
import dataclasses
import json
import logging
import numpy as np
from typing import TYPE_CHECKING, Any, Optional, cast

from astrocook.core.identification import META_KEY as IDENTIFICATION_KEY
from astrocook.core.identification import Identification
from astrocook.core.atomic_data import ATOM_DATA, STANDARD_MULTIPLETS, is_multiplet, series_lines
from astrocook.fitting.voigt_fitter import NoPixelsToFit, VoigtFitter
from astrocook.fitting.hypotheses import MAX_GROUP, PREFILTER_R2, SCREEN_DELTA
from astrocook.fitting.upper_limits import DEFAULT_B as DEFAULT_LIMIT_B

from astrocook.fitting.voigt_model import LINK_ERRORS, LINK_FUNCTIONS
from astrocook.recipes.errors import InvalidParameter, MissingPrerequisite, RecipeFailed
from astrocook.recipes._spectrum import spec_of
from astrocook.recipes.params import typed_recipe
from astrocook.recipes.progress import check_cancelled, progress
from astrocook.recipes.result import report, report_removed
from astrocook.recipes.messages import msg_no_resolution, msg_z_em_unset
from astrocook.recipes._sessions import open_session
from astrocook.recipes._components import check_series, check_uuids, link_target

if TYPE_CHECKING:
    from astrocook.session.session import Session

logger = logging.getLogger(__name__)

# Depth of the friends-of-friends expansion used when fitting the groups
# built by refit_all and metals_auto. These calls asked for depth 0, but
# set_active_components ignored the depth and always used 2 (findings
# register F11). Depth 2 is kept on purpose: with 0 the neighbours stay
# frozen at their initial values, and on the J0103-1305 full chain the fits
# got 2.75 times faster but worse (chi2 +14% in the forest, CIV logN off by
# up to 0.5 dex). Decided with Guido.
FIT_EXPANSION_DEPTH = 2

# --- The text of the methods (phase 6-ter, PR 5c: astrocook.methods_text) ---
from astrocook.methods_text import (fit_bounds, mask_words, region_words, series_list,
                                    series_name)
def _beyond(p):
    return f"up to {p['z_em_margin_kms']} km/s beyond z_em"


def _methods_components_auto(p):
    if p.raw('method') == 'hypotheses':
        return (_methods_hypotheses(p, region_words(p.raw('region_limit'))) +
                f". The accepted candidates were fitted with Voigt profiles, with "
                f"{fit_bounds(p)}")
    return (f"The candidate systems of {series_list(p.raw('multiplets'))} were "
            f"searched for{region_words(p.raw('region_limit'))}{p.menu}. The absorbed "
            f"regions (merged within {p['merge_dv']} km/s, at least "
            f"{p['min_pix_region']} pixels wide) were found on {mask_words(p)}, and "
            f"each candidate was scored by the correlation of its lines (accepted for "
            f"R^2 >= {p['score_threshold']}, {_beyond(p)}; Cupani et al. 2026). The "
            f"accepted candidates were fitted with Voigt profiles, with {fit_bounds(p)}")


def _methods_doublets_auto(p):
    if p.raw('method') == 'hypotheses':
        return (_methods_hypotheses(p, " redward of the Lyman-alpha emission") +
                f". The accepted candidates were fitted with Voigt profiles, with "
                f"{fit_bounds(p)}")
    return (f"The doublets of {series_list(p.raw('multiplets'))} were searched "
            f"for redward of the Lyman-alpha emission{p.menu}. The absorbed regions "
            f"were found on {mask_words(p)}, and each candidate was scored by the "
            f"correlation of its two lines (accepted for R^2 >= {p['score_threshold']}, "
            f"{_beyond(p)}; Cupani et al. 2026). The accepted candidates were fitted "
            f"with Voigt profiles, with {fit_bounds(p)}")


def _methods_lya_auto(p):
    return (f"Single Lyman-alpha lines were searched for in the forest, between "
            f"Lyman-beta and Lyman-alpha{p.menu}. The absorbed regions were found on "
            f"{mask_words(p)}, and the lines accepted for a score >= "
            f"{p['score_threshold']} ({_beyond(p)}; Cupani et al. 2026) were fitted "
            f"with Voigt profiles, with {fit_bounds(p)}. Lines narrower than "
            f"b = {p['min_b']} km/s were removed as interlopers, and the others refitted")


def _methods_forest_auto(p):
    return (f"Lyman-alpha lines were searched for in the forest, between the Lyman "
            f"limit and Lyman-alpha, and fitted each as a Lyman series, "
            f"from Lyman-alpha to the Lyman limit, so that the higher-order lines "
            f"constrain the column density{p.menu}. The lines were accepted for a "
            f"score >= {p['score_threshold']} ({_beyond(p)}; Cupani et al. 2026) and "
            f"fitted with Voigt profiles, with {fit_bounds(p)}; systems narrower than "
            f"b = {p['min_b']} km/s were removed")


def _methods_metals_auto(p):
    return (f"For each system, the ions {series_list(p.raw('ions'))} were tried "
            f"at its redshift, and each was kept if its fit gave log N >= 12 and "
            f"2 <= b <= 50 km/s, neither at the bounds of the fit, and decreased the "
            f"Akaike information criterion by at least {p['aic_penalty']} (Cupani et "
            f"al. 2026){p.menu}; the systems were then refitted, with {fit_bounds(p)}")


#: The criteria of the identification by hypotheses, in words
_CRITERION_WORDS = {'spic': "the SpIC_H of Webb et al. (2021)",
                    'bic': "the Bayesian information criterion",
                    'aic': "the Akaike information criterion"}


def _methods_hypotheses(p, where: str = "") -> str:
    """The identification by hypotheses (PR 7c.4c), for the texts of the
    recipes that have its ``method``."""
    crit = p.raw('criterion') if 'criterion' in p else 'spic'
    text = (f"The candidate systems of {series_list(p.raw('multiplets'))} were "
            f"identified{where} as a comparison between hypotheses{p.menu}: the "
            f"absorbed regions were found by filters matched to the line widths, "
            f"the pairs of regions at the lag of two lines of a species "
            f"{'with R^2 > ' + p['prefilter'] + ' ' if 'prefilter' in p else ''}"
            f"({_beyond(p)}) grouped, and the alternative identifications of each "
            f"group (each pair, and the regions unidentified) fitted and weighted by "
            f"{_CRITERION_WORDS.get(crit, crit)}")
    if 'screen' in p:
        text += (f", after a screen at {p['screen']} by the apparent optical depth, "
                 f"in groups of at most {p['max_group']} regions")
    if 'temper' in p and p.raw('temper'):
        text += ", the weights tempered by the reduced chi2 of the accepted model"
    return text


def _methods_identify_lines(p):
    for name in ('bypass_scoring', 'debug_rating'):
        p.raw(name)
    if p.raw('method') == 'hypotheses':
        return _methods_hypotheses(p) + ", and written in a new session"
    return (f"The candidate systems of {series_list(p.raw('multiplets'))} were "
            f"identified in the absorbed regions of the mask {p['mask_col']} (merged "
            f"within {p['merge_dv']} km/s, at least {p['min_pix_region']} pixels wide), "
            f"each scored by the correlation of its lines (accepted for R^2 >= "
            f"{p['score_threshold']}, {_beyond(p)}; Cupani et al. 2026), and written "
            f"in a new session{p.menu}")


def _methods_add_component(p):
    btur = f", b_tur = {p['btur']} km/s" if p.raw('btur') else ""
    return (f"A {series_name(str(p.raw('series')))} component was added at "
            f"z = {p['z']} (starting from log N = {p['logN']}, b = {p['b']} km/s"
            f"{btur}) and fitted with its neighbours, with {fit_bounds(p)}{p.menu}")


_SET_WORDS = (('z', "z = {}"), ('logN', "log N = {}"), ('b', "b = {} km/s"),
              ('btur', "b_tur = {} km/s"), ('series', "the series {}"),
              ('resol', "the resolving power R = {}"))


def _set_parts(p):
    parts = []
    for name, words in _SET_WORDS:
        if name in p and p.given(name):
            value = (series_name(str(p.raw(name))) if name == 'series' else p[name])
            parts.append(words.format(value))
    return ", ".join(parts) or "nothing"


def _methods_update_component(p):
    p.raw('uuid')
    return f"The parameters of a component were set by hand: {_set_parts(p)}{p.menu}"


def _methods_update_components(p):
    n = len(p.raw('uuids') or [])
    return (f"The parameters of {n} component{'s' if n != 1 else ''} were set by "
            f"hand: {_set_parts(p)}{p.menu}")


def _methods_delete_component(p):
    uuids = list(p.raw('uuids') or [])
    if p.given('uuid'):
        uuids.append(p.raw('uuid'))
    n = len(set(uuids))
    if n == 1:
        return f"A component was deleted by hand{p.menu}"
    return f"{n} components were deleted by hand{p.menu}"


def _methods_fit_component(p):
    p.raw('uuid')
    return (f"A component was fitted with its neighbours (group depth "
            f"{p['group_depth']}), with {fit_bounds(p)} and at most {p['max_nfev']} "
            f"evaluations of the model{p.menu}")


def _methods_update_constraint(p):
    p.raw('uuid'), p.raw('target_uuid')
    param = p['param'].replace('logN', 'log N').replace('btur', 'b_tur')
    if p.given('expression'):
        return (f"The parameter {param} of a component was linked to another "
                f"component by the expression {p['expression']}{p.menu}")
    state = "freed" if p.raw('is_free') else "frozen"
    return f"The parameter {param} of a component was {state}{p.menu}"


def _methods_update_constraints_column(p):
    param = p['param'].replace('logN', 'log N').replace('btur', 'b_tur')
    state = "freed" if p.raw('is_free') else "frozen"
    return f"The parameter {param} of all the components was {state}{p.menu}"


def _methods_add_linked_system(p):
    return (f"Components of {series_list(p.raw('series_list'))} were added at "
            f"z = {p['z']}, with their redshifts linked (starting from log N = "
            f"{p['logN']}, b = {p['b']} km/s), and fitted, with {fit_bounds(p)}{p.menu}")


def _methods_optimize_system(p):
    p.raw('uuid')
    return (f"Components were added to a system one at a time where the residuals "
            f"exceeded {p['threshold_sigma']} sigma, at least {p['min_dv']} km/s from "
            f"the others and within +-{p['z_window_kms']} km/s of the system, each kept "
            f"only if it decreased the Akaike information criterion by at least "
            f"{p['aic_penalty']} (at most {p['max_components']} components, stopping "
            f"after {p['patience']} tries without an improvement; group depth "
            f"{p['group_depth']}; at most {p['max_nfev']} evaluations of the model "
            f"per fit; Cupani et al. 2026){p.menu}")


def _methods_fit_bayesian(p):
    n = len(p.raw('uuids') or [])
    group = f"a group of {n} component{'s' if n != 1 else ''}" if n else "a group of components"
    if p.raw('engine') == 'nested':
        p.raw('nsteps')
        how = (f"nested sampling (dynesty; Speagle 2020), with {p['nlive']} live "
               f"points")
    else:
        p.raw('nlive')
        how = (f"MCMC (emcee; Foreman-Mackey et al. 2013), with {p['nsteps']} steps "
               f"per walker")
    seed = p.raw('seed')
    seeded = f", seed {seed}" if seed is not None else ""
    return (f"The posterior of the parameters of {group} (group depth "
            f"{p['group_depth']}{seeded}) was sampled with {how}{p.menu}")


def _methods_refit_all(p):
    selected = p.raw('selected_uuids')
    if selected:
        which = (f"The {len(selected)} selected component{'s' if len(selected) != 1 else ''}"
                 f" and their groups were refitted")
    else:
        which = "All the components were refitted"
    region = region_words(p.raw('region_limit'), before=", ")
    return (f"{which}{region} group by group{p.menu}. A group joins the components "
            f"blended with each other, up to {p['group_depth']} steps away, with at "
            f"most {p['max_group_size']} components and {p['max_nfev']} evaluations "
            f"of the model. The fit allowed {fit_bounds(p)}")


def _methods_evaluate_model(p):
    pixels = []
    if p.given('x_ranges'):
        pixels.append(f"in {p['x_ranges']} nm")
    if p.given('mask_col'):
        pixels.append(f"where '{p['mask_col']}' is true")
    where = " and ".join(pixels) if pixels else "on the whole spectrum"
    counted = []
    if p.given('uuids'):
        n = len(p.raw('uuids') or [])
        counted.append(f"{n} selected component{'s' if n != 1 else ''}")
    if p.given('series'):
        counted.append(f"the components of {series_list(p.raw('series'))}")
    if p.given('z_min') or p.given('z_max'):
        lo = p['z_min'] if p.given('z_min') else "-"
        hi = p['z_max'] if p.given('z_max') else "-"
        counted.append(f"the components at z {lo} to {hi}")
    which = (" counting " + ", ".join(counted)) if counted else ""
    if not p.given('uuids'):
        which += (f"{',' if which else ''} the components with an influence on the pixels "
                  f"of at least {p['min_influence']} (sum of the squared depth over the error)"
                  if p.raw('min_influence') else
                  f"{',' if which else ''} all the components, whatever their influence")
    return (f"The model was evaluated on the pixels {where}{which}, without fitting "
            f"(chi2, AIC, AICc, BIC and the SpIC of Webb et al. 2021){p.menu}")



def _methods_upper_limit(p):
    where = (f"z = {p['z']}" if p.given('z') else "the redshift of the selected component")
    if p.given('b') and p.raw('b') is not None:
        b = f"b = {p['b']} km/s"
    elif p.given('uuid') and p.raw('uuid'):
        b = "the b of that component"
    else:
        b = f"b = {DEFAULT_LIMIT_B:g} km/s"

    if p.raw('method') == 'ew':
        how = (f"from the error of the equivalent width within one FWHM of each line, on the "
               f"linear part of the curve of growth, the lines combined by inverse variance, at "
               f"{p['sigma']} sigma")
    else:
        how = (f"by the profile likelihood on fixed pixels: a component with z and b fixed, "
               f"the components with a line on the pixels refitted at each log N, the limit "
               f"where the chi2 rises by {p['sigma']}^2 above its minimum")
    return (f"An upper limit on the column of {series_name(str(p.raw('series')))} at {where} "
            f"was computed with {b}, {how}{p.menu}")


def _methods_delete_upper_limit(p):
    return f"An upper limit was deleted{p.menu}"

def _methods_clean_negligible(p):
    broad = (f"b > {p['max_b']} km/s and log N < 13" if p.raw('combined_check')
             else f"b > {p['max_b']} km/s")
    return (f"The components with log N < {p['min_logN']}, b < {p['min_b']} km/s, or "
            f"{broad} were removed as negligible or unphysical{p.menu}")


ABSORBERS_RECIPES_SCHEMAS = {
    # --- 1. THE MASTER PIPELINE ---
    "components_auto": {
        "methods": _methods_components_auto,
        "references": ("C26", "SciPy"),
        "brief": "Auto-detect and fit components.",
        "url": "tutorials/absorption_systems.html#general-detection",
        "requires": ("z_em", "resolution", "continuum"),
        "details": "Finds the absorbed regions, identifies the candidate systems of the given multiplets (Identify lines), adds them as components and fits them all (Refit all); the pipeline behind the other automatic recipes.",
        "params": [
            {"name": "multiplets", "type": str, "default": "CIV,SiIV,MgII,Ly_ab", "doc": "Comma-separated multiplets to search for, e.g. 'CIV,SiIV,MgII,Ly_ab'."},
            {"name": "score_threshold", "type": float, "default": 0.5, "min": 0, "max": 1, "doc": "Minimum score (0-1, the R^2 of the match of the lines of a multiplet) to accept a candidate."},
            {"name": "merge_dv", "type": float, "default": 10.0, "min": 0, "doc": "Absorbed regions closer than this (km/s) are merged."},
            {"name": "min_pix_region", "type": int, "default": 3, "min": 1, "doc": "Minimum width of an absorbed region (pixels)."},
            {"name": "mask_col", "type": str, "default": "abs_mask", "doc": "Column of the mask of the absorbed pixels.", "kind": "column"},
            {"name": "z_window_kms", "type": float, "default": 20.0, "gt": 0, "doc": "Half-width of the window in which the redshift of a component can move in the fit (km/s)."},
            {"name": "max_b", "type": float, "default": 50.0, "gt": 1, "max": 300, "doc": "Upper bound on b in the fits (km/s); components at the bound may be broader and can be refitted."},
            {"name": "max_logN", "type": float, "default": 19.0, "gt": 10, "max": 23, "doc": "Upper bound on logN in the fits; damped systems (logN > 19) are to be fitted by hand."},
            # New generic region limiter
            {"name": "region_limit", "type": str, "default": "None", "doc": "Search and fit only in a region: 'red_side', 'lya_forest', 'all_ly_forest', or 'None' for the whole spectrum.", "choices": ["None", "lya_forest", "all_ly_forest", "red_side"]},
            {"name": "mask", "type": str, "default": "new", "doc": "Mask of the absorbed pixels used to find the regions: 'new' (made again with the defaults of Find absorbed regions) or 'session' (the 'abs_mask' already in the session, e.g. from Auto-estimate continuum with other parameters).", "choices": ["new", "session"]},
            {"name": "z_em_margin_kms", "type": float, "default": 3000.0, "min": 0, "doc": "How far beyond z_em a candidate system can lie (km/s): the associated absorbers and the uncertainty of z_em."},
            {"name": "method", "type": str, "default": "doublets", "choices": ["doublets", "hypotheses"], "doc": "'doublets' (regions of the mask, a doublet accepted by its R^2) or 'hypotheses' (prototype: regions of matched filters, the alternative identifications of each group compared by an information criterion, with weights; Ly-a only when asked)."},
        ],
    },
    # --- 2. WRAPPERS ---
    "doublets_auto": {
        "methods": _methods_doublets_auto,
        "references": ("C26", "SciPy"),
        "brief": "Auto-fit metal doublets (Red Side).",
        "url": "tutorials/absorption_systems.html#metal-doublets",
        "menu": "Absorbers > Auto-detect &Doublets",
        "requires": ("z_em", "resolution", "continuum"),
        "details": "Finds and fits metal doublets (CIV, SiIV, MgII by default) on the red side of the Lyman-alpha emission, where the forest does not confuse them; candidates are kept up to z_em_margin_kms beyond z_em.",
        "params": [
            {"name": "multiplets", "type": str, "default": "CIV,SiIV,MgII", "doc": "Comma-separated doublets to search for."},
            {"name": "score_threshold", "type": float, "default": 0.5, "min": 0, "max": 1, "doc": "Minimum score (0-1, the R^2 of the match of the two lines) to accept a candidate."},
            {"name": "z_window_kms", "type": float, "default": 20.0, "gt": 0, "doc": "Half-width of the window in which the redshift of a component can move in the fit (km/s)."},
            {"name": "max_b", "type": float, "default": 50.0, "gt": 1, "max": 300, "doc": "Upper bound on b in the fits (km/s); components at the bound may be broader and can be refitted."},
            {"name": "max_logN", "type": float, "default": 19.0, "gt": 10, "max": 23, "doc": "Upper bound on logN in the fits; damped systems (logN > 19) are to be fitted by hand."},
            {"name": "mask", "type": str, "default": "new", "doc": "Mask of the absorbed pixels used to find the regions: 'new' (made again with the defaults of Find absorbed regions) or 'session' (the 'abs_mask' already in the session, e.g. from Auto-estimate continuum with other parameters).", "choices": ["new", "session"]},
            {"name": "z_em_margin_kms", "type": float, "default": 3000.0, "min": 0, "doc": "How far beyond z_em a candidate system can lie (km/s): the associated absorbers and the uncertainty of z_em."},
            {"name": "method", "type": str, "default": "doublets", "choices": ["doublets", "hypotheses"], "doc": "'doublets' (regions of the mask, a doublet accepted by its R^2) or 'hypotheses' (prototype: regions of matched filters, the alternative identifications of each group compared by an information criterion, with weights; Ly-a only when asked)."},
        ],
    },
    "lya_auto": {
        "methods": _methods_lya_auto,
        "references": ("C26", "SciPy"),
        "brief": "Auto-fit Ly-alpha forest.",
        "url": "tutorials/absorption_systems.html#ly-alpha-forest",
        "menu": "Absorbers > Auto-fit &Ly-alpha Forest",
        "requires": ("z_em", "resolution", "continuum"),
        "details": "Finds and fits single Lyman-alpha lines in the forest (between Ly-beta and Ly-alpha); lines narrower than min_b (metal lines or noise) are removed and the rest refitted.",
        "params": [
            {"name": "score_threshold", "type": float, "default": 0.1, "min": 0, "max": 1, "doc": "Minimum score (0-1) to accept a line; low, as single lines have no partner to match."},
            {"name": "min_b", "type": float, "default": 10.0, "min": 0, "doc": "Lines narrower than this (km/s) are removed as interlopers."},
            {"name": "z_window_kms", "type": float, "default": 100.0, "gt": 0, "doc": "Half-width of the window in which the redshift of a component can move in the fit (km/s)."},
            {"name": "max_b", "type": float, "default": 50.0, "gt": 1, "max": 300, "doc": "Upper bound on b in the fits (km/s); components at the bound may be broader and can be refitted."},
            {"name": "max_logN", "type": float, "default": 19.0, "gt": 10, "max": 23, "doc": "Upper bound on logN in the fits; damped systems (logN > 19) are to be fitted by hand."},
            {"name": "mask", "type": str, "default": "new", "doc": "Mask of the absorbed pixels used to find the regions: 'new' (made again with the defaults of Find absorbed regions) or 'session' (the 'abs_mask' already in the session, e.g. from Auto-estimate continuum with other parameters).", "choices": ["new", "session"]},
            {"name": "z_em_margin_kms", "type": float, "default": 3000.0, "min": 0, "doc": "How far beyond z_em a candidate system can lie (km/s): the associated absorbers and the uncertainty of z_em."},
        ],
    },
    "forest_auto": {
        "methods": _methods_forest_auto,
        "references": ("C26", "SciPy"),
        "brief": "Auto-fit full Lyman series.",
        "url": "tutorials/absorption_systems.html#automated-detection-pipelines",
        "requires": ("z_em", "resolution", "continuum"),
        "details": "Fits the Lyman-alpha lines of the forest (Lyman limit to Ly-alpha) each as a Lyman series; systems narrower than min_b are removed. The components outside are not refitted.",
        "params": [
            {"name": "score_threshold", "type": float, "default": 0.1, "min": 0, "max": 1, "doc": "Minimum score (0-1) to accept a line."},
            {"name": "min_b", "type": float, "default": 10.0, "min": 0, "doc": "Lyman systems narrower than this (km/s) are removed."},
            {"name": "z_window_kms", "type": float, "default": 20.0, "gt": 0, "doc": "Half-width of the window in which the redshift of a component can move in the fit (km/s)."},
            {"name": "max_b", "type": float, "default": 50.0, "gt": 1, "max": 300, "doc": "Upper bound on b in the fits (km/s); components at the bound may be broader and can be refitted."},
            {"name": "max_logN", "type": float, "default": 19.0, "gt": 10, "max": 23, "doc": "Upper bound on logN in the fits; damped systems (logN > 19) are to be fitted by hand."},
            {"name": "z_em_margin_kms", "type": float, "default": 3000.0, "min": 0, "doc": "How far beyond z_em a candidate system can lie (km/s): the associated absorbers and the uncertainty of z_em."},
        ],
    },
    "metals_auto": {
        "methods": _methods_metals_auto,
        "references": ("C26", "SciPy"),
        "brief": "Check for associated metals.",
        "url": "tutorials/absorption_systems.html#automated-detection-pipelines",
        "requires": ("z_em", "resolution", "continuum"),
        "details": "For each system in the list, tries to add other metal ions at its redshift and keeps those whose fit is within the bounds and lowers the AIC by the AIC penalty; then refits all.",
        "params": [
            {"name": "ions", "type": str, "default": "CIV,SiIV,NV,OVI,CII,MgII", "doc": "Comma-separated ions to try, e.g. 'CIV,SiIV,NV,OVI,CII,MgII'."},
            {"name": "aic_penalty", "type": float, "default": 5.0, "min": 0, "doc": "Decrease of the AIC needed to keep a new ion (against the same model without it, on the pixels of its fit)."},
            {"name": "z_window_kms", "type": float, "default": 20.0, "gt": 0, "doc": "Half-width of the window in which the redshift of a component can move in the fit (km/s)."},
            {"name": "max_b", "type": float, "default": 50.0, "gt": 1, "max": 300, "doc": "Upper bound on b in the fits (km/s); components at the bound may be broader and can be refitted."},
            {"name": "max_logN", "type": float, "default": 19.0, "gt": 10, "max": 23, "doc": "Upper bound on logN in the fits; damped systems (logN > 19) are to be fitted by hand."}
        ],
    },
    "identify_lines": {
        "methods": _methods_identify_lines,
        "references": ("C26",),
        "brief": "Identify likely absorption systems.",
        "url": "tutorials/absorption_systems.html#general-detection",
        "menu": "Absorbers > &Identify Absorption Lines",
        "requires": ("z_em", "resolution", "continuum"),
        "branching": True,
        "details": "Finds the absorbed regions from the mask, scores how well each multiplet matches them (R^2 of the correlation of its lines) and writes the best candidates in a new session.",
        "params": [
            {"name": "multiplets", "type": str, "default": "CIV,SiIV,MgII,Ly_ab", "doc": "Comma-separated multiplets to search for, e.g. 'CIV,SiIV,MgII,Ly_ab'."},
            {"name": "mask_col", "type": str, "default": "abs_mask", "doc": "Column of the mask (True for the absorbed pixels), e.g. 'abs_mask' of Find absorbed regions.", "kind": "column"},
            {"name": "min_pix_region", "type": int, "default": 3, "min": 1, "doc": "Minimum width of an absorbed region (pixels)."},
            {"name": "merge_dv", "type": float, "default": 10.0, "min": 0, "doc": "Absorbed regions closer than this (km/s) are merged."},
            {"name": "score_threshold", "type": float, "default": 0.5, "min": 0, "max": 1, "doc": "Minimum score (0-1, the R^2 of the match of the lines) to accept a candidate."},
            {"name": "bypass_scoring", "type": bool, "default": False, "doc": "Accept every candidate found by the positions of its lines, without the score (for debugging).", "agents": False},
            {"name": "debug_rating", "type": bool, "default": False, "doc": "Show the plots of the scores (for debugging).", "agents": False},
            {"name": "z_em_margin_kms", "type": float, "default": 3000.0, "min": 0, "doc": "How far beyond z_em a candidate system can lie (km/s): the associated absorbers and the uncertainty of z_em."},
            {"name": "method", "type": str, "default": "doublets", "choices": ["doublets", "hypotheses"], "doc": "'doublets' (regions of the mask, a doublet accepted by its R^2) or 'hypotheses' (prototype: regions of matched filters, the alternative identifications of each group compared by an information criterion, with weights; Ly-a only when asked)."},
            {"name": "criterion", "type": str, "default": "spic", "choices": ["spic", "bic", "aic"], "doc": "Method 'hypotheses': the information criterion of the weights, 'spic' (SpIC_H of Webb et al. 2021), 'bic' or 'aic'."},
            {"name": "prefilter", "type": float, "default": PREFILTER_R2, "min": 0, "max": 1, "doc": "Method 'hypotheses': the R^2 of the lines of a pair of regions above which it is a candidate to compare."},
            {"name": "screen", "type": float, "default": SCREEN_DELTA, "optional": True, "gt": 0, "doc": "Method 'hypotheses': the hypotheses behind the best by more than this in the criterion, by the apparent optical depth before their fit, are dropped; None for no screen (every hypothesis fitted)."},
            {"name": "max_group", "type": int, "default": MAX_GROUP, "min": 2, "doc": "Method 'hypotheses': the largest group of regions compared together; a larger one is split at its weakest pairs."},
            {"name": "temper", "type": bool, "default": False, "doc": "Method 'hypotheses': the differences of the criterion divided by the reduced chi2 of the accepted model, when above 1 (an error spectrum not calibrated)."},
            {"name": "refine", "type": bool, "default": True, "doc": "Method 'hypotheses': each alternative refined before the comparison, with up to 3 components added where its residuals ask for them, while they lower the criterion."},
            {"name": "sweep", "type": str, "default": "HI", "choices": ["HI", "all", "none"], "doc": "Method 'hypotheses': after the pairs, the H I ('HI') or the H I and the other common species ('all') tested at the redshift of each metal system found, accepted where they do not raise the criterion; 'all' is slow and accepts false species in the forest."},
        ],
    },
    "populate_from_identification": {
        "methods": "Components were added at the candidate systems of the identification{menu}",
        "brief": "Populate components from identification.",
        "url": "tutorials/absorption_systems.html#general-detection",
        "requires": ("continuum",),
        "details": "Populates the system list using the regions and candidates found by 'identify_lines'.",
        "params": [
            {"name": "region_id_col", "type": str, "default": "abs_ids", "doc": "Column of the region of each pixel, written by Identify lines.", "kind": "column"},
            {"name": "series_map_json", "type": str, "default": "", "doc": "JSON object: region -> series of its candidate."},
            {"name": "z_map_json", "type": str, "default": "", "doc": "JSON object: region -> redshift of its candidate."}
        ],
        "gui_hidden": True
    },
    "add_component": {
        "methods": _methods_add_component,
        "references": ("SciPy",),
        "brief": "Add a single component.",
        "url": "tutorials/absorption_systems.html#adding-components",
        "requires": ("resolution", "continuum"),
        "details": "Adds a Voigt component of a transition or multiplet at a redshift and fits it with its neighbours.",
        "params": [
            {"name": "series", "type": str, "default": "Ly_a", "doc": "Transition or multiplet, e.g. 'Ly_a', 'CIV', or a multiplet of its own written as its transitions, e.g. 'FeII_2586,FeII_2600' (several series at the same redshift: add_linked_system)."},
            # Required (phase 6-quater, PR 10): the default 0.0 never
            # fell on the spectrum, and the fit failed with "no pixels"
            {"name": "z", "type": float, "default": None, "gt": -1, "doc": "Redshift."},
            {"name": "logN", "type": float, "default": 13.5, "min": 10, "max": 23, "doc": "Starting column density (log cm^-2)."},
            {"name": "b", "type": float, "default": 10.0, "min": 1, "max": 300, "doc": "Starting Doppler parameter (km/s)."},
            {"name": "btur", "type": float, "default": 0.0, "min": 0, "max": 100, "doc": "Turbulent broadening (km/s); frozen in the fits unless freed."},
            {"name": "z_window_kms", "type": float, "default": 20.0, "gt": 0, "doc": "Half-width of the window in which the redshift can move in the fit (km/s)."}
        ],
    },
    "update_component": {
        "methods": _methods_update_component,
        "brief": "Update component.",
        "url": "tutorials/absorption_systems.html#interactive-fitting-editing",
        "details": "Changes the parameters of a component; a parameter left at None keeps its value (at least one must be given).",
        "params": [
            {"name": "uuid", "type": str, "default": "", "doc": "Identifier of the component.", "gui_hidden": True},
            {"name": "z", "type": float, "default": None, "optional": True, "gt": -1, "doc": "Redshift."},
            {"name": "logN", "type": float, "default": None, "optional": True, "min": 10, "max": 23, "doc": "Column density (log cm^-2)."},
            {"name": "b", "type": float, "default": None, "optional": True, "min": 1, "max": 300, "doc": "Doppler parameter (km/s)."},
            {"name": "btur", "type": float, "default": None, "optional": True, "min": 0, "max": 100, "doc": "Turbulent broadening (km/s)."},
            {"name": "series", "type": str, "default": None, "optional": True, "doc": "Transition or multiplet, e.g. 'CIV'."},
            {"name": "resol", "type": float, "default": None, "optional": True, "min": 0, "doc": "Resolving power R of this component, instead of that of the spectrum; 0 removes it (the component follows the spectrum)."}
        ],
        "gui_hidden": True
    },
    "update_components": {
        "methods": _methods_update_components,
        "brief": "Batch update components.",
        "url": "tutorials/absorption_systems.html#interactive-fitting-editing",
        "details": "Sets the same parameters on several components; a parameter left at None keeps its value (at least one must be given).",
        "params": [
            {"name": "uuids", "type": list, "default": None, "gui_hidden": True, "doc": "Identifiers of the components."},
            {"name": "z", "type": float, "default": None, "optional": True, "gt": -1, "doc": "Redshift."},
            {"name": "logN", "type": float, "default": None, "optional": True, "min": 10, "max": 23, "doc": "Column density (log cm^-2)."},
            {"name": "b", "type": float, "default": None, "optional": True, "min": 1, "max": 300, "doc": "Doppler parameter (km/s)."},
            {"name": "btur", "type": float, "default": None, "optional": True, "min": 0, "max": 100, "doc": "Turbulent broadening (km/s)."},
            # In the registry since phase 6-quater, PR 10 (a string,
            # 'None' for unchanged, before)
            {"name": "series", "type": str, "default": None, "optional": True, "doc": "Transition or multiplet, e.g. 'CIV'."},
            {"name": "resol", "type": float, "default": None, "optional": True, "min": 0, "doc": "Resolving power R of these components, instead of that of the spectrum; 0 removes it (the components follow the spectrum)."}
        ]
    },
    "delete_component": {
        "methods": _methods_delete_component,
        "brief": "Delete component(s).",
        "url": "tutorials/absorption_systems.html#interactive-fitting-editing",
        "details": "Deletes one or more components (uuid, uuids, or both) and recomputes the model.",
        "params": [
            {"name": "uuid", "type": str, "default": None, "optional": True, "gui_hidden": True, "doc": "Identifier of the component to delete."},
            {"name": "uuids", "type": list, "default": None, "optional": True, "gui_hidden": True, "doc": "Identifiers of the components to delete."}
        ]
    },
    "detect_anchor": {
        "methods": "The redshift at which {trans_self} in this session and {trans_sibling} in the session {sibling_name} overlap best was found{menu}",
        "brief": "Detect doublet anchor redshift.",
        "url": "tutorials/absorption_systems.html#doublet-anchor-across-two-sessions",
        "details": "Finds the redshift at which a transition of this session and one of a sibling session (e.g. the two lines of a doublet, in two sessions) overlap best, on the flux normalized by the continuum.",
        "params": [
            {"name": "sibling_name", "type": str, "default": "", "doc": "Name of the sibling session.", "kind": "session"},
            # Required (phase 6-quater, PR 10): the defaults of the
            # registry were not those of the method, which had none
            {"name": "trans_self", "type": str, "default": "", "doc": "Transition in this session, e.g. 'OVI_1031'."},
            {"name": "trans_sibling", "type": str, "default": "", "doc": "Transition in the sibling session, e.g. 'OVI_1037'."}
        ],
    },
    "fit_component": {
        "methods": _methods_fit_component,
        "references": ("SciPy",),
        "brief": "Fit component.",
        "url": "tutorials/absorption_systems.html#interactive-fitting-editing",
        "requires": ("resolution", "continuum"),
        "details": "Fits a component with its neighbours (the components blended with it) using the Voigt fitter.",
        "params": [
            {"name": "uuid", "type": str, "default": "", "doc": "Identifier of the component.", "gui_hidden": True},
            {"name": "max_nfev", "type": int, "default": 2000, "min": 1, "doc": "Maximum number of evaluations of the model."},
            {"name": "z_window_kms", "type": float, "default": 20.0, "gt": 0, "doc": "Half-width of the window in which the redshift can move in the fit (km/s)."},
            {"name": "group_depth", "type": int, "default": 2, "min": 0, "doc": "How far the group extends: 0 the component alone, 1 the components blended with it, 2 also those blended with them."} 
        ],
        "gui_hidden": True
    },
    "update_constraint": {
        "methods": _methods_update_constraint,
        "brief": "Update constraint.",
        "url": "tutorials/absorption_systems.html#constraints-fix-free",
        "details": "Freezes or frees a parameter of a component, or links it to a parameter of another component with an expression (a linked parameter is frozen; freeing it removes the link).",
        "params": [
            {"name": "uuid", "type": str, "default": "", "doc": "Identifier of the component.", "gui_hidden": True},
            {"name": "param", "type": str, "default": "", "doc": "Parameter: 'z', 'logN', 'b' or 'btur'.", "choices": ["z", "logN", "b", "btur"]},
            {"name": "is_free", "type": bool, "default": None, "optional": True, "doc": "True: free to vary in the fits (and not linked); False: frozen; None: as it is (frozen if an expression is given)."},
            {"name": "expression", "type": str, "default": None, "optional": True, "doc": "Expression that links the parameter to another component, e.g. \"p['<uuid of the other component>'].z\" (None: no link); one that cannot be evaluated, or that names the component itself, is refused."},
            {"name": "target_uuid", "type": str, "default": None, "optional": True, "doc": "Identifier of the component it is linked to, which the fits include in its group: one named by the expression (None: the first it names)."} 
        ],
        "gui_hidden": True
    },
    "update_constraints_column": {
        "methods": _methods_update_constraints_column,
        "brief": "Bulk update constraints.",
        "url": "tutorials/absorption_systems.html#constraints-fix-free",
        "details": "Freezes or frees a parameter of all the components.",
        "params": [
            {"name": "param", "type": str, "default": "", "doc": "Parameter: 'z', 'logN', 'b' or 'btur'.", "choices": ["z", "logN", "b", "btur"]},
            # Required (phase 6-quater, PR 10): the default True of the
            # registry was not that of the method, which had none
            {"name": "is_free", "type": bool, "default": None, "doc": "True: free to vary in the fits (the links removed); False: frozen."}
        ],
        "gui_hidden": True
    },
    "add_linked_system": {
        "methods": _methods_add_linked_system,
        "references": ("SciPy",),
        "brief": "Add linked system.",
        "url": "tutorials/absorption_systems.html#parameter-linking",
        "requires": ("resolution", "continuum"),
        "details": "Adds components of several series at the same redshift, with the redshifts linked, and fits them.",
        "params": [
            # Required (phase 6-quater, PR 10): the defaults of the
            # registry were not those of the method, which had none
            {"name": "series_list", "type": str, "default": "", "doc": "Comma-separated series, each a transition or a multiplet, e.g. 'CIV,SiIV'; the redshifts are linked to that of the first."},
            {"name": "z", "type": float, "default": None, "gt": -1, "doc": "Redshift."},
            {"name": "logN", "type": float, "default": 13.5, "min": 10, "max": 23, "doc": "Starting column density (log cm^-2)."},
            {"name": "b", "type": float, "default": 10.0, "min": 1, "max": 300, "doc": "Starting Doppler parameter (km/s)."},
            {"name": "z_window_kms", "type": float, "default": 20.0, "gt": 0, "doc": "Half-width of the window in which the redshift can move in the fit (km/s)."}
        ],
        "gui_hidden": True
    },
    "optimize_system": {
        "methods": _methods_optimize_system,
        "references": ("C26", "SciPy"),
        "brief": "Optimize system (Iterative Fit).",
        "url": "tutorials/absorption_systems.html#refitting",
        "requires": ("resolution", "continuum"),
        "details": "Adds components to a system one at a time where the residuals are significant, keeping each only if it improves the fit by the AIC penalty.",
        "params": [
            {"name": "uuid", "type": str, "default": "", "doc": "Identifier of a component of the system.", "gui_hidden": True},
            {"name": "max_components", "type": int, "default": 5, "min": 0, "doc": "Maximum number of candidate components tried (each counts, also one rejected or too close to another)."},
            {"name": "threshold_sigma", "type": float, "default": 2.5, "gt": 0, "doc": "Residual (in sigma) above which a new component is tried."},
            {"name": "aic_penalty", "type": float, "default": 5.0, "min": 0, "doc": "Decrease of the AIC needed to keep a new component."},
            {"name": "z_window_kms", "type": float, "default": 100.0, "gt": 0, "doc": "Half-width of the velocity window around the first line of the system (km/s): where the residuals are searched and the AIC is computed, and how far the redshifts can move in the fits."},
            {"name": "min_dv", "type": float, "default": 10.0, "min": 0, "doc": "Minimum separation of a new component from the others (km/s); lower to resolve blends."},
            {"name": "group_depth", "type": int, "default": 2, "min": 0, "doc": "How far the group extends: 0 the component alone, 1 the components blended with it, 2 also those blended with them."},
            {"name": "patience", "type": int, "default": 2, "min": 0, "doc": "Number of tries without an improvement before stopping."},
            {"name": "max_nfev", "type": int, "default": 1000, "min": 1, "doc": "Maximum number of evaluations of the model in each fit; a fit that reaches it counts as failed (its candidate is rejected)."}
        ],
    },
    "fit_bayesian": {
        "methods": _methods_fit_bayesian,
        "references": ("emcee", "dynesty"),
        "brief": "Fit Bayesian.",
        "url": "tutorials/absorption_systems.html#bayesian-fitting-experimental",
        "requires": ("resolution", "continuum"),
        "details": "Samples the posterior of the parameters of a group of components, with MCMC (emcee) or nested sampling (dynesty), and gives the components its medians, with its standard deviations as errors; the prior is flat, z within +-20 km/s of its current value, logN and b within the bounds of the fit. Needs the [bayes] extra.",
        "params": [
            {"name": "uuids", "type": list, "default": None, "gui_hidden": True, "doc": "Identifiers of the components of the group."},
            {"name": "engine", "type": str, "default": "mcmc", "doc": "Sampler: 'mcmc' (emcee) or 'nested' (dynesty).", "choices": ["mcmc", "nested"]},
            {"name": "nsteps", "type": int, "default": 500, "min": 1, "doc": "Number of steps of each walker (MCMC; 32 walkers, or twice the free parameters if more than 16; the first min(200, nsteps/2) steps are discarded)."},
            {"name": "nlive", "type": int, "default": 250, "min": 10, "doc": "Number of live points (nested sampling): at least 10 per free parameter."},
            {"name": "group_depth", "type": int, "default": 2, "min": 0, "doc": "How far the group extends: 0 the components alone, 1 the components blended with them, 2 also those blended with these."},
            {"name": "seed", "type": int, "default": None, "optional": True, "min": 0, "doc": "Seed of the random numbers, for a sampling that can be repeated (None: not repeatable)."}
        ],
        "gui_hidden": True
    },
    "refit_all": {
        "methods": _methods_refit_all,
        "references": ("SciPy",),
        "brief": "Refit all systems.",
        "url": "tutorials/absorption_systems.html#refitting",
        "menu": "Absorbers > &Refit All Systems",
        "requires": ("resolution", "continuum"),
        "details": "Fits all the components, group by group (the components blended with each other), each group on its own.",
        "params": [
            {"name": "max_nfev", "type": int, "default": 200, "min": 1, "doc": "Maximum number of evaluations of the model, per group."},
            {"name": "z_window_kms", "type": float, "default": 100.0, "gt": 0, "doc": "Half-width of the window in which the redshift of a component can move in the fit (km/s)."},
            {"name": "group_depth", "type": int, "default": 2, "min": 0, "doc": "How far a group extends: 0 each component alone, 1 the components blended with it, 2 also those blended with them."},
            {"name": "max_group_size", "type": int, "default": 20, "min": 1, "doc": "Maximum number of components fitted together: larger groups are split."},
            {"name": "max_b", "type": float, "default": 300.0, "gt": 1, "max": 300, "doc": "Upper bound on b in the fits (km/s)."},
            {"name": "max_logN", "type": float, "default": 23.0, "gt": 10, "max": 23, "doc": "Upper bound on logN in the fits (log cm^-2)."},
            {"name": "region_limit", "type": str, "default": "None", "doc": "Fit only the components in a region: 'red_side', 'lya_forest', 'all_ly_forest', or 'None' for all.", "choices": ["None", "lya_forest", "all_ly_forest", "red_side"]},
            {"name": "selected_uuids", "type": list, "default": None, "optional": True, "gui_hidden": True, "doc": "Fit only these components, with their groups (None: all)."}
        ],
    },
    "evaluate_model": {
        "methods": _methods_evaluate_model,
        "references": ("W21",),
        "brief": "Evaluate the model on fixed pixels.",
        "url": "tutorials/absorption_systems.html#evaluating-a-model",
        "menu": "Absorbers > &Evaluate Model",
        "requires": ("resolution", "continuum"),
        "details": "Measures the whole model on fixed pixels, without fitting: chi2, k, AIC, AICc, BIC, SpIC (Webb et al. 2021) and the residuals. The selection decides only which components are counted.",
        "params": [
            {"name": "x_ranges", "type": str, "default": "", "doc": "Comma-separated wavelength ranges (nm) of the pixels, e.g. '403.5-407.5, 448.5-450.5'; empty: the whole spectrum (or the mask alone)."},
            {"name": "mask_col", "type": str, "default": "", "doc": "Column of a mask (True for the pixels to use), combined with the ranges; empty: no mask.", "kind": "column"},
            {"name": "uuids", "type": list, "default": None, "optional": True, "gui_hidden": True, "doc": "Identifiers of the components counted (None: all, or those of series and z_min, z_max)."},
            {"name": "series", "type": str, "default": "", "doc": "Count only the components of these series, comma-separated, e.g. 'CIV,SiIV'; empty: all."},
            {"name": "z_min", "type": float, "default": None, "optional": True, "gt": -1, "doc": "Count only the components at this redshift or above."},
            {"name": "z_max", "type": float, "default": None, "optional": True, "gt": -1, "doc": "Count only the components at this redshift or below."},
            {"name": "min_influence", "type": float, "default": 1.0, "min": 0, "doc": "A component is counted if sum ((1 - its profile) / error)^2 on the pixels, about the chi2 change of removing it, reaches this; 0: all (uuids are always counted)."},
            {"name": "residuals_col", "type": str, "default": "", "doc": "Column where the normalized residuals (flux - model) / error are written, NaN out of the pixels; empty: none."}
        ],
    },
    "clean_negligible": {
        "methods": _methods_clean_negligible,
        "brief": "Remove unphysical/negligible components.",
        "url": "tutorials/absorption_systems.html#cleaning-results",
        "menu": "Absorbers > &Clean Negligible Components",
        "details": "Removes the components that are too weak, too narrow, or too broad (and weak) to be real absorbers.",
        "params": [
            {"name": "min_logN", "type": float, "default": 11.5, "doc": "Components with a lower column density (log cm^-2) are removed."},
            {"name": "max_b", "type": float, "default": 80.0, "gt": 0, "doc": "Components broader than this (km/s) are removed (see combined_check)."},
            {"name": "min_b", "type": float, "default": 3.0, "min": 0, "doc": "Components narrower than this (km/s) are removed."},
            {"name": "combined_check", "type": bool, "default": True, "doc": "True: remove a component broader than max_b only if it is also weak (logN < 13); False: remove all of them."}
        ],
    },
    "upper_limit": {
        "methods": _methods_upper_limit,
        "references": ("SciPy",),
        "brief": "Compute an upper limit on the column of a species.",
        "url": "tutorials/absorption_systems.html#upper-limits",
        "menu": "Absorbers > &Upper Limit",
        "requires": ("resolution", "continuum"),
        "details": "The log N below which a species not detected lies at a redshift, from the chi2 with the blends refitted or from the noise; kept out of the model, removed when its pixels change.",
        "params": [
            {"name": "series", "type": str, "default": "", "doc": "Species or transition, e.g. 'SiIV' (all its lines) or 'SiIV_1402'."},
            {"name": "z", "type": float, "default": None, "optional": True, "gt": -1, "doc": "Redshift (or uuid)."},
            {"name": "uuid", "type": str, "default": None, "optional": True, "gui_hidden": True, "doc": "Take the redshift of this component."},
            {"name": "b", "type": float, "default": None, "optional": True, "min": 1, "max": 300, "doc": "Doppler parameter, fixed (km/s); None: that of the component (uuid), else 10."},
            {"name": "sigma", "type": float, "default": 3.0, "gt": 0, "doc": "Confidence (sigma): the chi2 rises by sigma^2 at the limit."},
            {"name": "method", "type": str, "default": "profile", "choices": ["profile", "ew"], "doc": "'profile': chi2 profile with the blends refitted; 'ew': quick, from the noise alone."}
        ],
    },
    "delete_upper_limit": {
        "methods": _methods_delete_upper_limit,
        "brief": "Delete an upper limit.",
        "url": "tutorials/absorption_systems.html#upper-limits",
        "details": "Deletes an upper limit computed by Upper Limit.",
        "params": [
            {"name": "uuid", "type": str, "default": "", "gui_hidden": True, "doc": "Identifier of the upper limit."}
        ],
        "gui_hidden": True
    },
}

#: Rounds of "remove the Ly-a narrower than min_b, refit the rest" in
#: lya_auto (#517, F21, agreed with Guido): the refit can narrow other
#: lines below min_b, so the filter runs again after it, with one more
#: refit; what is still below min_b after the last refit is removed
#: without a refit. Before, the filter ran once, before the last refit,
#: and 39 Ly-a with b < 10 km/s were left on J0103-1305
MIN_B_ROUNDS = 2


def _region_ident_dict(value) -> dict:
    """The identifications of the regions ({region ID: [[transition,
    score], ...]}), stored as a JSON string or, after an .acs2 round trip, as
    a dict (F27)."""
    if not value:
        return {}
    raw = json.loads(value) if isinstance(value, str) else value
    return {int(float(k)): v for k, v in raw.items()}


def _identification_extra(spec) -> dict:
    """The identification of :meth:`RecipeAbsorbers.identify_lines`, for
    the structured result (phase 6-bis, PR 4b; F49: the candidate systems
    keep their region and their score): the candidate systems and the
    regions, with their range in x and their identifications."""
    meta = spec.meta
    series = _region_ident_dict(meta.get('series_map_json'))
    maps = {k: _region_ident_dict(meta.get(f"{k}_map_json"))
            for k in ('z', 'logN', 'b', 'region', 'score')}
    candidates = [{'series': name, 'z': maps['z'].get(sid),
                   'logN_guess': maps['logN'].get(sid), 'b_guess': maps['b'].get(sid),
                   'region': maps['region'].get(sid), 'score': maps['score'].get(sid)}
                  for sid, name in sorted(series.items())]
    regions = []
    idents = _region_ident_dict(meta.get('region_identifications') or {})
    if spec.has_aux_column('abs_ids'):
        ids = np.asarray(spec.get_column('abs_ids').value)
        x = np.asarray(spec.x.value)
        for rid in sorted(int(r) for r in np.unique(ids) if r > 0):
            inside = x[ids == rid]
            regions.append({'region': rid, 'x_min': float(inside.min()),
                            'x_max': float(inside.max()), 'x_unit': str(spec.x.unit),
                            'identifications': [
                                {'transition': t, 'score': float(sc)}
                                for t, sc in sorted(idents.get(rid, []),
                                                    key=lambda ts: -ts[1])]})
    dropped = meta.get('rejected_candidates_json') or '[]'
    dropped = json.loads(dropped) if isinstance(dropped, str) else list(dropped)
    return {'candidates': candidates, 'regions': regions,
            'dropped_candidates': dropped}


def merge_region_ids(old_ids, old_ident, new_ids, new_ident):
    """Merge the regions of a new identification with those of earlier
    steps of a pipeline.

    The old regions are kept; the new ones, with their IDs shifted past the
    largest old ID, fill the pixels that no old region covers. The
    identifications follow the same IDs: the old ones are kept, the new ones
    get the shifted IDs, and only the regions left in the merged column are
    kept (F90).

    Returns
    -------
    tuple
        The merged region IDs (array) and identifications (dict).
    """
    old_ids = np.asarray(old_ids)
    new_ids = np.asarray(new_ids)
    max_old = np.max(old_ids) if len(old_ids) > 0 else 0
    shifted_new = np.zeros_like(new_ids)
    mask_new = new_ids > 0
    shifted_new[mask_new] = new_ids[mask_new] + max_old
    final_ids = old_ids.copy()
    fill_mask = (shifted_new > 0) & (final_ids == 0)
    final_ids[fill_mask] = shifted_new[fill_mask]

    merged = dict(_region_ident_dict(old_ident))
    for rid, cands in _region_ident_dict(new_ident).items():
        merged[int(rid + max_old)] = cands
    present = set(np.unique(final_ids[final_ids > 0]).astype(int).tolist())
    merged = {k: v for k, v in merged.items() if k in present}
    return final_ids, merged


def _without_components(session, uuids):
    """The session without the components ``uuids`` (and the constraints
    on them), with the model recomputed from the remaining ones."""
    from astrocook.fitting.voigt_fitter import VoigtFitter
    systs = session.systs.delete_component(uuids=list(uuids))
    session = session.with_new_system_list(systs)
    if systs.components:
        _, model_flux = VoigtFitter(session.spec, systs).compute_model_flux()
        session = session.with_new_spectrum(session.spec.update_model(model_flux))
    return session


def _redrawn(session):
    """The session with the ``model`` column recomputed from its components,
    without a fit (F152: ``update_component(s)`` and ``update_constraint``
    changed the parameters and left the model drawn as it was). A session
    without a model column (never fitted) or without a continuum (the model
    cannot be computed) is returned as it is."""
    from astrocook.fitting.voigt_fitter import VoigtFitter
    spec, systs = session.spec, session.systs
    if spec is None or not systs or not systs.components:
        return session
    if not spec.has_aux_column('model') or spec.norm is None:
        return session
    _, model_flux = VoigtFitter(spec, systs).compute_model_flux()
    return session.with_new_spectrum(spec.update_model(model_flux))


def _remove_narrow(session, series: str, min_b: float, refit_kwargs: dict):
    """Remove the components of ``series`` narrower than ``min_b`` and refit
    the rest, MIN_B_ROUNDS times; remove without a refit those still
    narrower after the last refit (#517, F21; F65 for ``forest_auto``)."""
    def narrow(s):
        return [c.uuid for c in s.systs.components
                if c.series == series and c.b < min_b] if s.systs else []

    for _ in range(MIN_B_ROUNDS):
        uuids = narrow(session)
        if not uuids:
            break
        logger.info(f"{len(uuids)} lines narrower than {min_b} km/s removed; refitting the others.")
        report_removed(uuids, f"narrower than min_b = {min_b} km/s")
        if len(uuids) == len(session.systs.components):
            # Nothing left to refit (its 0 said so before phase 6-bis, PR 3)
            return _without_components(session, uuids)
        trimmed = session.with_new_system_list(session.systs.delete_component(uuids=uuids))
        # A failure of the refit is a RecipeError, which the cleaning
        # boundary of the pipeline turns into a WARNING (phase 6); before
        # phase 6-bis (PR 3) its 0 removed the lines without a refit, silently
        session = RecipeAbsorbers(trimmed).refit_all(**refit_kwargs)
    uuids = narrow(session)
    if uuids:
        logger.info(f"{len(uuids)} lines still narrower than {min_b} km/s after the last refit removed.")
        report_removed(uuids, f"narrower than min_b = {min_b} km/s after the last refit")
        session = _without_components(session, uuids)
    return session


#: The errors of a fit that does not converge or cannot be evaluated
#: (ValueError covers np.linalg.LinAlgError and a start outside the bounds)
FIT_ERRORS = (ValueError, ArithmeticError)


#: A fitted value within this fraction of its bound is at the bound
AT_BOUND_RTOL = 1e-3


def _metals_rejection(comp, delta_aic: float, aic_penalty: float, b_max: float,
                      logN_max: float) -> Optional[str]:
    """Why ``metals_auto`` does not keep a trial ion, or None if it does.

    The thresholds on logN and b are those the recipe always used. The
    values at the bounds of the fit and the AIC (F121, Guido's choice,
    phase 6-ter PR 7-quater): once the ions found were kept (F111), the
    criterion kept 192 ions of 239 on J0103-1305, 67 with b at its bound
    of 50 km/s; a value at its bound is not a measure (the fit wanted
    more), and ``aic_penalty`` was documented and not used.
    """
    if comp.logN < 12.0:
        return "logN below 12"
    if comp.b < 2.0:
        return "b below 2 km/s"
    if comp.b > 50.0:
        return "b above 50 km/s"
    if comp.b >= b_max * (1 - AT_BOUND_RTOL):
        return f"b at its bound ({b_max:g} km/s)"
    if comp.logN >= logN_max * (1 - AT_BOUND_RTOL):
        return f"logN at its bound ({logN_max:g})"
    if delta_aic > -aic_penalty:
        return f"AIC change above -{aic_penalty:g}"
    return None


def _fit_cancelled() -> bool:
    """The stop check of the fitter (called at each evaluation of the
    residuals): raises RecipeCancelled when the recipe was cancelled, so
    that a long fit stops too (phase 6-ter, PR 7-quater)."""
    check_cancelled()
    return False


#: The live points of nested sampling needed per free parameter (with fewer
#: dynesty fails or does not end; phase 6-quater, PR 10-bis, Guido)
NLIVE_PER_PARAMETER = 10


def _warn_if_unconvolved(spec) -> None:
    """WARNING when a fit runs without a resolution (it was at DEBUG only,
    in the fitter): the profiles are not convolved, so b includes the
    instrumental broadening."""
    from astrocook.core.resolution import resolution_summary
    if not resolution_summary(spec)[0] > 0:
        logger.warning(msg_no_resolution)


def _warn_cleaning_failed(session, series: str, min_b: float, error: Exception):
    """The cleaning of the narrow lines failed: say what the result keeps."""
    n = (sum(1 for c in session.systs.components
             if c.series == series and c.b < min_b) if session.systs else 0)
    logger.warning(f"The lines narrower than {min_b} km/s could not be removed "
                   f"({type(error).__name__}: {error}): {n} of them are in the result.")
    logger.debug("Traceback of the cleaning:", exc_info=error)


def _check_region(spec, region_limit: str) -> None:
    """RecipeFailed if ``region_limit`` cannot be used.

    An unknown region (or ``z_em`` not set) used to be skipped with a
    WARNING, and the pipeline or the refit worked on the whole spectrum
    (phase 6); it was an ERROR and 0 until phase 6-bis (PR 3).
    """
    if region_limit == "None":
        return
    if spec._data.z_em == 0.0:
        # A prerequisite of the region, not of the recipe (PR 5)
        raise MissingPrerequisite(f"The region '{region_limit}' needs the emission "
                                  f"redshift: {msg_z_em_unset}")
    try:
        spec.get_region_bounds(region_limit)
    except ValueError as e:
        raise RecipeFailed(f"The region '{region_limit}' cannot be used: {e}") from e


#: The region of ``forest_auto``: from the Lyman limit to the Lyman-alpha
#: emission, where the lines of the Lyman series lie (phase 7-bis, PR B8, F102)
FOREST_AUTO_REGION = 'all_ly_forest'


def _restricted_mask(session, mask_col: str, region: str):
    """The session with ``mask_col`` set to False outside ``region``, and the
    column of the mask to give back with the result. A missing mask is made
    with the defaults of ``find_absorbed``, as ``identify_lines`` does."""
    spec = spec_of(session)
    if not spec.has_aux_column(mask_col):
        logger.info(f"There is no column '{mask_col}': the absorbed regions are "
                    "found with find_absorbed and its defaults.")
        spec = spec.find_absorbed(smooth_len_lya=5000.0 * au.km/au.s,
                                  smooth_len_out=400.0 * au.km/au.s,
                                  kappa=2.0, template=False)
    kept_mask = spec._data.aux_cols[mask_col]
    obs_min, obs_max = spec.get_region_bounds(region)
    return session.with_new_spectrum(spec.mask_region(mask_col, obs_min, obs_max)), kept_mask


def _drop_negligible(session):
    """The automatic pipelines remove the components that end at the lower
    bound of logN (10, flag ``logN_at_lower_bound``, #517): they absorb
    nothing measurable, and were 12 of the forest of J0103-1305 (F21)."""
    if not session or not session.systs:
        return session
    uuids = [c.uuid for c in session.systs.components if 'logN_at_lower_bound' in c.flags]
    if not uuids:
        return session
    logger.info(f"Removed {len(uuids)} component{'s' if len(uuids) > 1 else ''} "
                 "at the lower bound of logN (negligible).")
    report_removed(uuids, "logN at the lower bound of the fit (negligible)")
    return _without_components(session, uuids)


#: The flag of the components whose group refit_all could not fit (phase
#: 6-bis, PR 4b): they keep their values from before the fit
NOT_FITTED = 'not_fitted'


def _flag_not_fitted(systs, uuids):
    """The system list with the flag ``not_fitted`` on the components
    ``uuids``."""
    import dataclasses
    from astrocook.core.system_list import SystemList
    targets = set(uuids)
    comps = [dataclasses.replace(c, flags=tuple(c.flags or ()) + (NOT_FITTED,))
             if c.uuid in targets and NOT_FITTED not in (c.flags or ()) else c
             for c in systs.components]
    return SystemList(dataclasses.replace(systs._data, components=comps))


def _log_flags(components) -> None:
    """Log how many of the fitted ``components`` have flags (#517): a
    parameter at a bound of the fit, or uncertainties not computed."""
    from collections import Counter
    counts = Counter(f for c in components for f in c.flags)
    n = sum(1 for c in components if c.flags)
    if not n:
        return
    listed = ", ".join(f"{flag.replace('_', ' ')}: {k}" for flag, k in sorted(counts.items()))
    logger.warning(f"{n} component{'s' if n > 1 else ''} with fit warnings ({listed}). "
                    "A parameter at a bound has an unreliable value and error: refit "
                    "with wider bounds (e.g. Refit Selected) or check the component.")


def _changes(**values) -> dict:
    """The parameters of a component to change: those not None (None and
    the string 'None' of the dialogs and the logs mean "unchanged"); a
    resolution of 0 removes that of the component (phase 6-quater, PR 10).
    :class:`InvalidParameter` if there is none, or the series is unknown."""
    changes = {k: v for k, v in values.items() if v is not None}
    if not changes:
        # A state that changed nothing, before phase 6-quater, PR 10
        raise InvalidParameter("give at least one parameter to change (z, logN, b, btur, "
                               "series, resol)")
    if 'series' in changes:
        check_series(changes['series'], 'series')
    if changes.get('resol') == 0:
        changes['resol'] = None  # the component follows the spectrum
    return changes


def _identify_hypotheses(session, multiplet_list, x_range=None, **kwargs):
    """The spectrum of ``session`` identified by the prototype of PR 7c.4c
    (:func:`astrocook.fitting.hypotheses.identify_hypotheses`), the
    components of the session fixed; ``x_range`` (nm) limits the regions
    (``region_limit`` of :meth:`RecipeAbsorbers.components_auto`)."""
    from astrocook.fitting.hypotheses import identify_hypotheses
    try:
        result = identify_hypotheses(
            spec_of(session), multiplet_list, fixed=session.systs, x_range=x_range,
            params={'method': 'hypotheses'}, **kwargs)
    except ValueError as e:
        raise InvalidParameter(str(e)) from e
    return result.spectrum


class RecipeAbsorbers:
    """
    Recipes for identification, fitting, and management of absorption lines.

    These methods are accessed via the ``session.absorbers`` attribute and delegate
    logic to :class:`~astrocook.core.system_list.SystemList`,
    :class:`~astrocook.core.spectrum.Spectrum`, and the fitting engine.
    """
    def __init__(self, session_v2: 'Session'):
        self._session = session_v2
        self._tag = 'abs'

    @typed_recipe
    def components_auto(self, multiplets: str = "CIV,SiIV,MgII,Ly_ab",
                        score_threshold: float = 0.5,
                        merge_dv: float = 10.0,
                        min_pix_region: int = 3,
                        mask_col: str = "abs_mask",
                        z_window_kms: float = 20.0,
                        region_limit: str = "None",
                        max_b: float = 50.0, max_logN: float = 19.0,
                        mask: str = "new",
                        z_em_margin_kms: float = 3000.0,
                        method: str = "doublets") -> 'Session':
        """
        Auto-detect and fit components.

        The Master Pipeline: Identifies candidates (doublets or singles), populates
        them as systems, and refits the spectrum. Supports masking by region.
        Delegates to :meth:`identify_lines`, :meth:`populate_from_identification`,
        and :meth:`refit_all`.

        Parameters
        ----------
        multiplets : str, optional
            Comma-separated list of multiplets to search for. Defaults to ``"CIV,SiIV,MgII,Ly_ab"``.
        score_threshold : float, optional
            Min R^2 score (0-1) to accept a candidate. Defaults to ``0.5``.
        merge_dv : float, optional
            Max velocity (km/s) to merge adjacent regions. Defaults to ``10.0``.
        min_pix_region : int, optional
            Minimum width in pixels to count as a region. Defaults to ``3``.
        mask_col : str, optional
            Name of the mask column (True=Absorbed). Defaults to ``"abs_mask"``.
        z_window_kms : float, optional
            Velocity window for fitting (km/s). Defaults to ``20.0``.
        region_limit : str, optional
            Limit search to ``'red_side'``, ``'lya_forest'``, or ``'None'``.
            Defaults to ``"None"``.
        max_b : float, optional
            Upper bound on b (km/s) in the fits. It keeps the components from
            broadening into their neighbours, which makes the fits of the
            forest slow and gives spurious broad lines; components that end
            at the bound may be broader and can be refitted with
            :meth:`refit_all` or :meth:`fit_component`. Defaults to ``50.0``.
        max_logN : float, optional
            Upper bound on logN in the fits. In a saturated trough that the
            candidates do not fill, a component can otherwise fill it with
            its damping wings and run away to logN 20-23, blacking out the
            model around it (findings register F62). With 19, the Lyman-limit
            systems stay within reach; damped systems are to be fitted by
            hand. Components that end at the bound can be refitted with
            :meth:`refit_all`. Defaults to ``19.0``.
        mask : str, optional
            The mask of the absorbed pixels used to find the regions:
            ``'new'`` (made again with the defaults of
            :meth:`~astrocook.recipes.continuum.RecipeContinuum.find_absorbed`)
            or ``'session'`` (the ``abs_mask`` already in the session, e.g.
            from ``estimate_auto`` with other parameters). Defaults to
            ``'new'`` (F50, phase 6-bis, PR 6b).
        z_em_margin_kms : float, optional
            How far beyond ``z_em`` a candidate system can lie (km/s).
            Defaults to ``3000.0`` (F55, phase 6-bis, PR 6b).
        method : str, optional
            The method of :meth:`identify_lines`: ``"doublets"`` or
            ``"hypotheses"`` (the prototype of phase 7, PR 7c.4c, with its
            defaults; its regions are those of the matched filters, limited
            to ``region_limit``, and the components start from the
            parameters of its short fit). Defaults to ``"doublets"``.

        Returns
        -------
        Session
            A new :class:`~astrocook.session.session.Session` with detected systems.
        """
        progress(logger, 0)
        logger.info(f"Searching for components (region: {region_limit}).")
        _check_region(self._session.spec, region_limit)

        # --- 1. PREPARE REGION MASK ---
        # We create a temporary session with a restricted mask to force identify_lines
        # to ignore specific regions.
        
        session_current = self._session

        # The mask of the user (e.g. from "Auto-estimate continuum" with other
        # parameters) is given back with the result: the fresh mask below,
        # restricted by region_limit, is used only inside the pipeline (F50)
        user_mask = spec_of(session_current)._data.aux_cols.get(mask_col)
        
        if mask == "session":
            # The mask of the session, e.g. of Auto-estimate continuum with
            # other parameters (F50, phase 6-bis, PR 6b)
            if user_mask is None:
                raise MissingPrerequisite(
                    f"The session has no mask '{mask_col}' to use (mask='session'): "
                    "make it with Find absorbed regions or Auto-estimate continuum, "
                    "or use mask='new'.")
            logger.info(f"Using the absorbed regions of the session (column '{mask_col}').")
        else:
            # --- 0. FORCE MASK REGENERATION ---
            # Always generate a fresh mask to ensure it matches current z_em/flux state.
            # This prevents "stale mask" bugs when running recipes sequentially.
            logger.info(f"Finding the absorbed regions (column '{mask_col}').")
            from astrocook.recipes.continuum import RecipeContinuum
            rec_cont = RecipeContinuum(session_current)
            session_current = rec_cont.find_absorbed(
                smooth_len_lya="5000.0", 
                smooth_len_out="400.0",
                kappa="2.0",
                template="False"
            )
        kept_mask = (user_mask if user_mask is not None
                     else spec_of(session_current)._data.aux_cols[mask_col])

        def with_kept_mask(session):
            spec = session.spec.update_column(
                mask_col, kept_mask.values, unit=kept_mask.unit,
                description=kept_mask.description)
            return session.with_new_spectrum(spec)
        
        # --- 0.5 SMART CLEAN (Refactored) ---
        if region_limit != "None" and session_current.systs:
            spec = spec_of(session_current)
            # Get bounds as Quantities
            obs_min, obs_max = spec.get_region_bounds(region_limit)

            # Delegate logic to SystemList
            new_systs = session_current.systs.remove_in_region(obs_min, obs_max)
            kept = {c.uuid for c in new_systs.components}
            report_removed([c.uuid for c in session_current.systs.components
                            if c.uuid not in kept],
                           f"in the region of the pipeline ({region_limit}): replaced by "
                           "its components")
            session_current = session_current.with_new_system_list(new_systs)
        
        # --- 1. PREPARE REGION MASK ---
        target_mask_col = mask_col
        if region_limit != "None":
            # (Checked at the start: it was skipped with a WARNING, and the
            # pipeline worked on the whole spectrum, phase 6)
            obs_min, obs_max = spec_of(session_current).get_region_bounds(region_limit)
            new_spec = spec_of(session_current).mask_region(mask_col, obs_min, obs_max)
            session_current = session_current.with_new_spectrum(new_spec)
        
        # --- 2. IDENTIFY (using the masked session) ---
        logger.info("Identifying the doublets (step 1 of 3).")
        
        # Capture the OLD abs_ids before they are overwritten
        old_abs_ids = None
        old_ident = spec_of(session_current).meta.get('region_identifications')
        if spec_of(session_current).has_aux_column('abs_ids'):
            old_col = spec_of(session_current).get_column('abs_ids')
            assert old_col is not None  # has_aux_column('abs_ids') just said so
            old_abs_ids = old_col.value.copy()
            
        # Create a temp recipe wrapper for the masked session
        rec_temp = RecipeAbsorbers(session_current)
        
        if method == "hypotheses":
            # The regions of the matched filters, not of the mask: the
            # region of the pipeline limits them (PR 7c.4c)
            x_range = None
            if region_limit != "None":
                lo_q, hi_q = spec_of(session_current).get_region_bounds(region_limit)
                x_range = (float(lo_q.to_value(au.nm)), float(hi_q.to_value(au.nm)))
            new_spec = _identify_hypotheses(
                session_current, [m.strip() for m in multiplets.split(',') if m.strip()],
                x_range=x_range, z_em_margin_kms=z_em_margin_kms)
            session_step1 = cast(Any, session_current.with_new_spectrum(new_spec))
        else:
            session_step1 = rec_temp.identify_lines(
                multiplets=multiplets,
                mask_col=target_mask_col, # Use the restricted mask
                min_pix_region=min_pix_region,
                merge_dv=merge_dv,
                score_threshold=score_threshold,
                bypass_scoring="False",
                debug_rating="False",
                z_em_margin_kms=z_em_margin_kms
            )
        
        progress(logger, 30)

        # --- 2.5 MERGE IDENTIFICATION IDs ---
        if old_abs_ids is not None and session_step1.spec.has_aux_column('abs_ids'):
            # The regions of the earlier steps are kept, the new ones fill
            # the gaps with shifted IDs; the identifications of the
            # regions are merged in the same way (F90: they kept the
            # unshifted IDs of the last step only, and pointed to the
            # wrong regions)
            final_ids, merged_ident = merge_region_ids(
                old_abs_ids, old_ident,
                session_step1.spec.get_column('abs_ids').value,
                session_step1.spec.meta.get('region_identifications'))
            final_spec = session_step1.spec.update_column('abs_ids', final_ids)
            final_spec._data.meta['region_identifications'] = json.dumps(
                {str(k): v for k, v in merged_ident.items()})
            # The structures of the identification, with the same IDs
            # (PR 7c.3)
            old_structure = spec_of(session_current).meta.get(IDENTIFICATION_KEY)
            new_structure = final_spec._data.meta.get(IDENTIFICATION_KEY)
            if new_structure is not None:
                if old_structure is None:  # (abs_ids of an older version)
                    old_structure = Identification(method=new_structure.method, params={})
                final_spec._data.meta[IDENTIFICATION_KEY] = old_structure.merged(
                    new_structure, int(np.max(old_abs_ids)) if len(old_abs_ids) else 0,
                    np.unique(old_abs_ids).astype(int),
                    np.unique(session_step1.spec.get_column('abs_ids').value).astype(int))
            session_step1 = session_step1.with_new_spectrum(final_spec)

        spec_meta = session_step1.spec.meta
        series_map_json = spec_meta.get('series_map_json')
        z_map_json = spec_meta.get('z_map_json')
        
        if not series_map_json:
            logger.warning("No candidates found: no components are added.")
            return self._session

        # --- 3. POPULATE ---
        logger.info("Adding the components (step 2 of 3).")
        rec_step2 = RecipeAbsorbers(session_step1)
        session_step2 = rec_step2.populate_from_identification(
            region_id_col='abs_ids',
            series_map_json=series_map_json,
            z_map_json=z_map_json
        )

        progress(logger, 50)
        
        # --- 4. REFIT ALL ---
        logger.info("Fitting the components (step 3 of 3).")
        rec_step3 = RecipeAbsorbers(session_step2)
        final_session = rec_step3.refit_all(
            max_nfev='200',
            z_window_kms=z_window_kms,
            group_depth='1',
            max_group_size='25',
            region_limit=region_limit,
            max_b=max_b,
            max_logN=max_logN
        )
        
        # With no components refit_all gives the session back with a
        # WARNING; a fit that fails is a RecipeError, the failure of the
        # pipeline (Guido, phase 6-bis, PR 3: its 0 made the pipeline give
        # back the components unfitted, as a result)

        # Check for stop request on the valid final session

        check_cancelled()
        
        final_session = _drop_negligible(final_session)
        logger.debug("Component pipeline complete.")
        return with_kept_mask(final_session)

    @typed_recipe
    def doublets_auto(self, multiplets: str = "CIV,SiIV,MgII",
                      score_threshold: float = 0.5,
                      z_window_kms: float = 20.0,
                      max_b: float = 50.0, max_logN: float = 19.0,
                      mask: str = "new",
                      z_em_margin_kms: float = 3000.0,
                      method: str = "doublets") -> 'Session':
        """
        Auto-fit metal doublets (Red Side).

        Wrapper for :meth:`components_auto` targeted at the red side (z < z_em).
        Finds CIV, SiIV, MgII.

        Parameters
        ----------
        multiplets : str, optional
            Multiplets to search for. Defaults to ``"CIV,SiIV,MgII"``.
        score_threshold : float, optional
            Min R^2 score (0-1). Defaults to ``0.5``.
        z_window_kms : float, optional
            Fit window (km/s). Defaults to ``20.0``.
        max_b : float, optional
            Upper bound on b (km/s) in the fits, see :meth:`components_auto`.
            Defaults to ``50.0``.
        max_logN : float, optional
            Upper bound on logN in the fits, see :meth:`components_auto`.
            Defaults to ``19.0``.
        mask : str, optional
            The mask of the absorbed pixels used to find the regions:
            ``'new'`` (made again with the defaults of
            :meth:`~astrocook.recipes.continuum.RecipeContinuum.find_absorbed`)
            or ``'session'`` (the ``abs_mask`` already in the session, e.g.
            from ``estimate_auto`` with other parameters). Defaults to
            ``'new'`` (F50, phase 6-bis, PR 6b).
        z_em_margin_kms : float, optional
            How far beyond ``z_em`` a candidate system can lie (km/s).
            Defaults to ``3000.0`` (F55, phase 6-bis, PR 6b).
        method : str, optional
            The method of the identification, see :meth:`components_auto`;
            with ``"hypotheses"`` the systems of every species of
            ``multiplets`` (also ``"all"``) are taken. Defaults to
            ``"doublets"``.

        Returns
        -------
        Session
            A new :class:`~astrocook.session.session.Session` with detected doublets.
        """
        return self.components_auto(
            multiplets=multiplets,
            score_threshold=score_threshold,
            z_window_kms=z_window_kms,
            region_limit="red_side",  # <--- FORCE RED SIDE
            max_b=max_b,
            max_logN=max_logN,
            mask=mask,
            z_em_margin_kms=z_em_margin_kms,
            method=method
        )

    @typed_recipe
    def lya_auto(self, score_threshold: float = 0.1, min_b: float = 10.0,
                 z_window_kms: float = 100.0, max_b: float = 50.0,
                 max_logN: float = 19.0, mask: str = "new",
                 z_em_margin_kms: float = 3000.0) -> 'Session':
        """
        Auto-fit Ly-alpha forest.

        Wrapper for :meth:`components_auto` targeted at the forest. Includes
        filtering of interlopers based on the b-parameter.
        Delegates to :meth:`astrocook.core.system_list.SystemList.filter_by_criteria`.

        Parameters
        ----------
        score_threshold : float, optional
            Lower threshold for single lines (R^2). Defaults to ``0.1``.
        min_b : float, optional
            Minimum b parameter (km/s) to keep. Defaults to ``10.0``.
        z_window_kms : float, optional
            Fit window (km/s). Defaults to ``100.0``.
        max_b : float, optional
            Upper bound on b (km/s) in the fits, see :meth:`components_auto`.
            Defaults to ``50.0``.
        max_logN : float, optional
            Upper bound on logN in the fits, see :meth:`components_auto`.
            Defaults to ``19.0``.
        mask : str, optional
            The mask of the absorbed pixels used to find the regions:
            ``'new'`` (made again with the defaults of
            :meth:`~astrocook.recipes.continuum.RecipeContinuum.find_absorbed`)
            or ``'session'`` (the ``abs_mask`` already in the session, e.g.
            from ``estimate_auto`` with other parameters). Defaults to
            ``'new'`` (F50, phase 6-bis, PR 6b).
        z_em_margin_kms : float, optional
            How far beyond ``z_em`` a candidate system can lie (km/s).
            Defaults to ``3000.0`` (F55, phase 6-bis, PR 6b).

        Returns
        -------
        Session
            A new :class:`~astrocook.session.session.Session` with the forest model.
        """
        progress(logger, 0)
        logger.info("Fitting the Lyman-alpha forest.")
        
        # 1. Run Pipeline (FORCE region='lya_forest')
        final_session = self.components_auto(
            multiplets="Ly_a",
            score_threshold=score_threshold,
            z_window_kms=z_window_kms,
            mask_col='abs_mask',
            region_limit='lya_forest', # <--- FORCE FOREST
            max_b=max_b,
            max_logN=max_logN,
            mask=mask,
            z_em_margin_kms=z_em_margin_kms
        )
        check_cancelled()
        
        # 2. Cleanup Phase (Interlopers): the Ly-a narrower than min_b are
        # removed and the rest refitted, MIN_B_ROUNDS times; those still
        # narrower after the last refit are removed without a refit (#517)
        progress(logger, 0)
        logger.info(f"Removing the lines narrower than {min_b} km/s (interlopers).")
        
        min_b_val = min_b
            # A boundary of the step (B, Guido's choice, phase 6): the result of
        # the pipeline is kept if the cleaning fails, with a WARNING
        try:
            # The refit is limited to the forest, as the pipeline: before
            # phase 6-bis (PR 4c, F102, Guido's decision) it refitted every
            # component of the session, e.g. the metals of the red side
            final_session = _remove_narrow(final_session, 'Ly_a', min_b_val, dict(
                max_nfev='200', z_window_kms=z_window_kms, group_depth='1',
                max_group_size='25', max_b=max_b, max_logN=max_logN,
                region_limit='lya_forest'))
        except Exception as e:
            _warn_cleaning_failed(final_session, 'Ly_a', min_b_val, e)
        final_session = _drop_negligible(final_session)

        return final_session

    @typed_recipe
    def forest_auto(self, score_threshold: float = 0.1, min_b: float = 10.0,
                    z_window_kms: float = 20.0, max_b: float = 50.0,
                    max_logN: float = 19.0,
                    z_em_margin_kms: float = 3000.0) -> 'Session':
        """
        Auto-fit full Lyman series.

        Pipeline that models the entire Lyman series (Ly-alpha to Ly-limit)
        simultaneously. Uses 'Ly_a' detection but maps it to 'Lyman' series.
        It works in the region ``'all_ly_forest'``, from the Lyman limit to the
        Lyman-alpha emission: the lines are searched for there, and the fits
        take only the components there (with the neighbours of their groups);
        the other components of the session, e.g. the metals of the red side,
        are not refitted.

        Parameters
        ----------
        score_threshold : float, optional
            Threshold for detection. Defaults to ``0.1``.
        min_b : float, optional
            Minimum b parameter (km/s). Defaults to ``10.0``.
        z_window_kms : float, optional
            Fit window (km/s). Defaults to ``20.0``.
        max_b : float, optional
            Upper bound on b (km/s) in the fits, see :meth:`components_auto`.
            Defaults to ``50.0``.
        max_logN : float, optional
            Upper bound on logN in the fits, see :meth:`components_auto`.
            Defaults to ``19.0``.
        z_em_margin_kms : float, optional
            How far beyond ``z_em`` a candidate system can lie (km/s).
            Defaults to ``3000.0`` (F55, phase 6-bis, PR 6b).

        Returns
        -------
        Session
            A new :class:`~astrocook.session.session.Session` with Lyman series systems.
        """
        logger.info("Fitting the Lyman series in the forest.")
        # Before phase 7-bis (PR B8, F102, Guido's decision) the pipeline had
        # no region: it identified on the whole mask (identify_lines looks for
        # single Ly-a lines in the forest only, but a region across its edges
        # was taken whole) and its two refits took every component of the
        # session, e.g. the metals of the red side
        region = FOREST_AUTO_REGION
        _check_region(self._session.spec, region)

        # 1. IDENTIFY 'Ly_a' lines in the region, on a copy of the mask
        # restricted to it; the mask of the session is given back as it was
        session_masked, kept_mask = _restricted_mask(self._session, 'abs_mask', region)
        session_id_only = RecipeAbsorbers(session_masked).identify_lines(
            multiplets="Ly_a",
            score_threshold=score_threshold,
            z_em_margin_kms=z_em_margin_kms,
        )
        session_id_only = session_id_only.with_new_spectrum(
            spec_of(session_id_only).update_column(
                'abs_mask', kept_mask.values, unit=kept_mask.unit,
                description=kept_mask.description))

        # 2. MODIFY MAPS: Swap 'Ly_a' -> 'Lyman'
        import json
        spec_meta = session_id_only.spec.meta
        series_json = spec_meta.get('series_map_json')
        
        if series_json:
            series_map = json.loads(series_json)
            for k, v in series_map.items():
                if v == 'Ly_a': series_map[k] = 'Lyman'
            new_series_json = json.dumps(series_map)
        else:
            new_series_json = None

        # 3. POPULATE & FIT
        rec_step2 = RecipeAbsorbers(session_id_only)
        session_step2 = rec_step2.populate_from_identification(
            series_map_json=new_series_json,
            z_map_json=spec_meta.get('z_map_json')
        )
        
        # 4. Refit All
        rec_step3 = RecipeAbsorbers(session_step2)
        # max_nfev as before the defaults were aligned with the GUI (#573)
        refit_kwargs = dict(z_window_kms=z_window_kms, group_depth='1',
                            max_nfev='100', max_b=max_b, max_logN=max_logN,
                            region_limit=region)
        fitted = rec_step3.refit_all(**refit_kwargs)
        # The Lyman systems narrower than min_b are removed as in lya_auto
        # (F65: before, min_b was taken and not used)
        min_b_val = min_b
        # A boundary of the step, as in lya_auto (phase 6)
        try:
            fitted = _remove_narrow(fitted, 'Lyman', min_b_val, refit_kwargs)
        except Exception as e:
            _warn_cleaning_failed(fitted, 'Lyman', min_b_val, e)
        return _drop_negligible(fitted)

    @typed_recipe
    def metals_auto(self, ions: str = "CIV,SiIV,NV,OVI,CII,MgII",
                    aic_penalty: float = 5.0, z_window_kms: float = 20.0,
                    max_b: float = 50.0, max_logN: float = 19.0) -> 'Session':
        """
        Check for associated metals.

        Scans existing systems and attempts to add other common metal ions
        (e.g., NV, SiIV) at the same redshift, keeping them if fit quality holds.
        Delegates to :meth:`astrocook.core.system_list.SystemList.add_component`.

        Parameters
        ----------
        ions : str, optional
            Comma-separated list of ions to check. Defaults to ``"CIV,SiIV,NV,OVI,CII,MgII"``.
        aic_penalty : float, optional
            Decrease of the AIC needed to keep a new ion, against the same
            model without it on the pixels of its fit. An ion is also kept
            only if its fit gives logN >= 12 and 2 <= b <= 50 km/s, with
            neither b nor logN at the bounds of the fit (F121). Each ion
            tried is reported (``tried`` in the extra of the result), with
            the reason when it is not kept. Defaults to ``5.0``.
        z_window_kms : float, optional
            Fit window (km/s) for local island fitting. Defaults to ``20.0``.
        max_b : float, optional
            Upper bound on b (km/s) in the fits, see :meth:`components_auto`.
            Defaults to ``50.0``.
        max_logN : float, optional
            Upper bound on logN in the fits, see :meth:`components_auto`.
            Defaults to ``19.0``.

        Returns
        -------
        Session
            A new :class:`~astrocook.session.session.Session` with added metals.
        """
        ion_list = [i.strip() for i in ions.split(',')]
        z_win = z_window_kms
        b_max = max_b
        logN_max = max_logN
        
        if not self._session.systs or not self._session.systs.components:
            # Nothing to do, not a failure (Guido, phase 6-bis, PR 3)
            logger.warning("There are no systems to search metals at: nothing is added.")
            return self._session

        logger.info(f"Searching {len(ion_list)} ions at the redshifts of the systems.")
        _warn_if_unconvolved(self._session.spec)
        
        current_session = self._session
        # Optimization: Group components by Z
        from collections import defaultdict
        systems_by_z = defaultdict(list)
        for c in current_session.systs.components:
            z_round = round(c.z, 4)
            systems_by_z[z_round].append(c)
        trials = [(z_val, ion) for z_val, comps in systems_by_z.items()
                  for ion in ion_list if ion not in {c.series for c in comps}]

        spec = spec_of(current_session)
        running_systs = current_session.systs
        count_added = 0
        failed_trials = 0
        out_of_spectrum = []
        tried = []
        progress(logger, 0)

        for i, (z_val, ion) in enumerate(trials):
            check_cancelled()
            logger.debug(f"  Checking {ion} at z={z_val}...")

            # A. Add
            trial_systs = running_systs.add_component(ion, z_val, logN=13.0, b=10.0)
            new_uuid = trial_systs.components[-1].uuid

            # B. Fit (Local Island)
            group = trial_systs.get_connected_group([new_uuid], spec=spec)

            try:
                with trial_systs.fitting_context(list(group), group_depth=FIT_EXPANSION_DEPTH,
                                                 spec=spec):
                    fitter = VoigtFitter(spec, trial_systs, check_stop=_fit_cancelled)
                    # The models only on the pixels of the fit, the only
                    # ones compared below (F167, phase 7, PR 7c.4d-bis)
                    fitted_systs, model_flux, res = fitter.fit(max_nfev=100, z_window_kms=z_win,
                                                               verbose=0, b_max=b_max,
                                                               logN_max=logN_max,
                                                               model='fit_pixels')
            except NoPixelsToFit:
                # Its lines are outside the spectrum: it cannot be tried, and
                # it was fitted on the whole spectrum, for hours on a long
                # one, and kept at its first values (F111, Guido's choice)
                out_of_spectrum.append(f"{ion} at z = {z_val}")
                continue
            except FIT_ERRORS as e:
                # A trial that cannot be fitted is a candidate rejected;
                # the other errors reach the recipe (phase 6)
                failed_trials += 1
                logger.debug(f"The trial fit of {ion} at z = {z_val} failed: {e}")
                continue
            finally:
                progress(logger, int(100 * (i + 1) / len(trials)))

            # C. Evaluate
            fitted_comp = fitted_systs.get_component_by_uuid(new_uuid)
            if not fitted_comp:
                continue
            # The AIC with the ion against the same model without it, on
            # the pixels of its fit (3 more free parameters)
            chi2_with, n_pix = fitter.chi2_on_fit_pixels(model_flux)
            _, flux_without = VoigtFitter(
                spec, fitted_systs.delete_component(uuid=new_uuid)).compute_model_flux(
                    pixels=fitter.fit_mask)
            chi2_without, _ = fitter.chi2_on_fit_pixels(flux_without)
            delta_aic = chi2_with - chi2_without + 2 * 3
            reason = _metals_rejection(fitted_comp, delta_aic, aic_penalty, b_max, logN_max)
            keep = reason is None
            tried.append({"ion": ion, "z": float(z_val), "logN": round(float(fitted_comp.logN), 3),
                          "b": round(float(fitted_comp.b), 2), "pixels": n_pix,
                          "delta_aic": round(float(delta_aic), 2), "kept": keep,
                          "reason": reason or ""})
            logger.info(f"Tried {ion} at z = {z_val}: logN = {fitted_comp.logN:.2f}, "
                        f"b = {fitted_comp.b:.1f} km/s, AIC change {delta_aic:+.1f} on "
                        f"{n_pix} pixels: {'kept' if keep else 'not kept, ' + str(reason)}.")
            if keep:
                logger.info(f"Found {ion} at z = {z_val} (logN = {fitted_comp.logN:.2f}).")
                running_systs = fitted_systs
                count_added += 1

        report("tried", tried)
        if out_of_spectrum:
            listed = ", ".join(out_of_spectrum[:10])
            more = f" and {len(out_of_spectrum) - 10} more" if len(out_of_spectrum) > 10 else ""
            logger.warning(f"{len(out_of_spectrum)} trial ion{'s' if len(out_of_spectrum) > 1 else ''} "
                           f"not tried, their lines outside the spectrum: {listed}{more}.")
        if failed_trials:
            logger.warning(f"{failed_trials} trial fit{'s' if failed_trials > 1 else ''} "
                           "failed: those candidates were not added.")
        if count_added > 0:
            logger.info(f"Added {count_added} metal components.")
            # The values the pipeline always used, before the defaults of
            # refit_all were aligned with the GUI (#573). The session with
            # the ions found: it refitted the session it started from, and
            # lost them (F111)
            found = current_session.with_new_system_list(running_systs)
            return RecipeAbsorbers(found).refit_all(max_b=max_b, max_logN=max_logN,
                                                      group_depth='0', max_nfev='100')
        else:
            logger.info("No metals found.")
            return current_session

    @typed_recipe
    def identify_lines(self, 
                       multiplets: str = "CIV,SiIV,MgII,Ly_ab",
                       mask_col: str = 'abs_mask', 
                       min_pix_region: int = 3,
                       merge_dv: float = 10.0,
                       score_threshold: float = 0.5,
                       bypass_scoring: bool = False,
                       debug_rating: bool = False,
                       z_em_margin_kms: float = 3000.0,
                       method: str = "doublets",
                       criterion: str = "spic",
                       prefilter: float = PREFILTER_R2,
                       screen: Optional[float] = SCREEN_DELTA,
                       max_group: int = MAX_GROUP,
                       temper: bool = False,
                       refine: bool = True,
                       sweep: str = "HI") -> 'Session':
        """
        Identify likely absorption systems.

        Finds absorption regions, computes correlation signals for multiplets, and
        identifies the most likely candidates using a scoring system.
        Delegates to :meth:`astrocook.core.spectrum.Spectrum.identify_lines`.

        Parameters
        ----------
        multiplets : str, optional
            Multiplets to search for (comma-separated). Defaults to ``"CIV,SiIV,MgII,Ly_ab"``.
        mask_col : str, optional
            Column of the mask (True for the absorbed pixels, used to find the absorbed regions). Defaults to ``"abs_mask"``.
        min_pix_region : int, optional
            Minimum width in pixels to count as a region. Defaults to ``3``.
        merge_dv : float, optional
            Max velocity (km/s) to merge adjacent regions. Defaults to ``10.0``.
        score_threshold : float, optional
            Min R^2 score (0 to 1) to accept a doublet candidate. Defaults to ``0.5``.
        bypass_scoring : bool, optional
            If ``True``, accept all kinematic candidates ignoring score.
            Defaults to ``False``.
        debug_rating : bool, optional
            If ``True``, show debug plots. Defaults to ``False``.
        z_em_margin_kms : float, optional
            How far beyond ``z_em`` a candidate system can lie (km/s).
            Defaults to ``3000.0`` (F55, phase 6-bis, PR 6b).
        method : str, optional
            ``"doublets"`` (the regions of the mask, the doublets scored by
            their R^2) or ``"hypotheses"`` (the prototype of phase 7, PR
            7c.4c, :mod:`astrocook.fitting.hypotheses`: the regions of the
            matched filters, the alternative identifications of each group
            of regions compared by an information criterion, each with its
            weight). ``mask_col``, ``min_pix_region``, ``merge_dv``,
            ``score_threshold``, ``bypass_scoring`` and ``debug_rating``
            are of the first, ``criterion``, ``prefilter``, ``screen``,
            ``max_group``, ``temper``, ``refine`` and ``sweep`` of the second; with
            ``"hypotheses"``, ``multiplets`` also takes ``"all"`` (every
            metal anchor), and the Ly-a only when ``Ly_a`` or ``Ly_ab`` is
            asked (F51). Defaults to ``"doublets"``.
        criterion : str, optional
            The criterion of the weights of the hypotheses: ``"spic"``
            (SpIC_H), ``"bic"`` or ``"aic"``. Defaults to ``"spic"``.
        prefilter : float, optional
            The R^2 of a pair of regions above which it is a candidate to
            compare (method ``"hypotheses"``). Defaults to ``PREFILTER_R2``.
        screen : float or None, optional
            The hypotheses behind the best by more than this in the
            criterion, with the parameters of the apparent optical depth,
            are dropped before the short fit; ``None`` for no screen (every
            hypothesis fitted). Defaults to ``SCREEN_DELTA``.
        max_group : int, optional
            The largest group of regions compared together; a larger one
            is split at its weakest pairs. Defaults to ``MAX_GROUP``.
        temper : bool, optional
            The differences of the criterion divided by the reduced chi2 of
            the accepted model of the group, when above 1 (for an error
            spectrum that is not calibrated). Defaults to ``False``.
        refine : bool, optional
            Each alternative of a group refined before the comparison, with
            up to 3 components added where the residuals of its short fit
            ask for them, while they lower the criterion (method
            ``"hypotheses"``, F170). Defaults to ``True``.
        sweep : str, optional
            The sweep of the anchored systems (method ``"hypotheses"``,
            phase 7, PR 7c.4d, :mod:`astrocook.fitting.hypotheses_sweep`):
            the species with a line in the coverage tested at the redshift
            of each metal system found by its pair, against the labels of
            its pixels: ``"HI"`` (the H I), ``"all"`` (the H I and the other
            common species: slow, and without a prior of the chance
            coincidences it accepts false species in the forest, F174) or
            ``"none"``. Defaults to ``"HI"``.

        Returns
        -------
        Session
            A new :class:`~astrocook.session.session.Session` with identification maps
            in metadata.
        """
        multiplet_list = [m.strip() for m in multiplets.split(',') if m.strip()]
        if method == "hypotheses":
            new_spec_v2 = _identify_hypotheses(
                self._session, multiplet_list, criterion=criterion, prefilter=prefilter,
                screen=screen, max_group=max_group, temper=temper, refine=refine,
                sweep=sweep, z_em_margin_kms=z_em_margin_kms)
            for key, value in _identification_extra(new_spec_v2).items():
                report(key, value)
            return self._session.with_new_spectrum(new_spec_v2)
        
        logger.debug("identify_lines: Calling spec.identify_lines...")
        new_spec_v2 = spec_of(self._session).identify_lines(
            multiplet_list=multiplet_list,
            mask_col=mask_col,
            min_pix_region=min_pix_region,
            merge_dv=merge_dv,
            score_threshold=score_threshold,
            bypass_scoring=bypass_scoring,
            debug_rating=debug_rating,
            z_em_margin_kms=z_em_margin_kms
        )
        for key, value in _identification_extra(new_spec_v2).items():
            report(key, value)
        return self._session.with_new_spectrum(new_spec_v2)
    @typed_recipe
    def populate_from_identification(self, region_id_col: str = 'abs_ids',
                       series_map_json: str = '', z_map_json: str = '') -> 'Session':
        """
        Populate components from identification.

        Populates the system list using the regions and candidates found by
        :meth:`identify_lines`. Delegates to :meth:`astrocook.core.system_list.SystemList.add_component`
        and :meth:`astrocook.core.spectrum.Spectrum.update_model`.

        Parameters
        ----------
        region_id_col : str, optional
            Column containing region IDs. Defaults to ``"abs_ids"``.
        series_map_json : str, optional
            JSON string mapping Region ID -> Series Name.
        z_map_json : str, optional
            JSON string mapping Region ID -> Redshift.

        Returns
        -------
        Session
            A new :class:`~astrocook.session.session.Session` with populated systems
            and updated model.
        """
        from astrocook.fitting.voigt_fitter import VoigtFitter

        if not series_map_json or not z_map_json:
            raise RecipeFailed("There is no identification to build the components from: "
                         "run Identify Lines first.")
        
        try:
            series_map = json.loads(series_map_json)
            z_map = json.loads(z_map_json)
            series_map = {int(k): v for k, v in series_map.items()}
            z_map = {int(k): v for k, v in z_map.items()}
        except (ValueError, TypeError, AttributeError) as e:
            # ValueError covers json.JSONDecodeError
            raise RecipeFailed(f"The identification cannot be read: {e}") from e

        running_systs = self._session.systs
        spec = spec_of(self._session)

        # 1. Trigger Continuum if needed
        # The continuum, if missing, was provided before the recipe (PR 5)
        cont_sess = self._session
        spec = spec_of(cont_sess)
        
        logger.info(f"Adding {len(series_map)} components from the identification.")

        # The identification by hypotheses (PR 7c.4c) gives the parameters of
        # its short fit as the start (design/identification.md, section
        # 12); the current method its guesses are not used (13.5 and 15)
        structure = spec._data.meta.get(IDENTIFICATION_KEY)
        starts: dict[int, tuple] = {}
        if structure is not None and structure.method == "hypotheses":
            logn_map = _region_ident_dict(spec._data.meta.get('logN_map_json'))
            b_map = _region_ident_dict(spec._data.meta.get('b_map_json'))
            starts = {k: (logn_map[k], b_map[k]) for k in logn_map if k in b_map}

        # 2. Iterate and Build
        uuid_of: dict[int, str] = {}  # candidate system -> its component (PR 7c.3)
        for sys_id in sorted(series_map.keys()):
            series = series_map[sys_id]
            z_val = z_map.get(sys_id, 0.0)
            before = {c.uuid for c in running_systs.components}
            logN_0, b_0 = starts.get(sys_id, (13.5, 15.0))
            
            # A. Add Single Component (e.g. 'CIV')
            running_systs = running_systs.add_component(series, z_val, logN=logN_0, b=b_0)
            added = [c.uuid for c in running_systs.components if c.uuid not in before]
            if len(added) == 1:
                uuid_of[sys_id] = added[0]

        # 3. Cleanup and Model Generation (Refactored)
        if running_systs.constraint_model:
            running_systs.constraint_model.set_active_components(None)

        final_fitter = VoigtFitter(spec, running_systs)
        _, model_flux = final_fitter.compute_model_flux()
        
        # Delegate to Spectrum
        new_spec = spec.update_model(model_flux)
        
        # Remove temporary JSON maps to prevent FITS header overflow
        # These keys are no longer needed once components are populated.
        if hasattr(new_spec, 'remove_meta_keys'):
            new_spec = new_spec.remove_meta_keys([
                'series_map_json', 
                'z_map_json', 
                'logN_map_json', 
                'b_map_json'
            ])
        # The components of the accepted hypotheses, in the structure of
        # the identification (PR 7c.3)
        structure = new_spec._data.meta.get(IDENTIFICATION_KEY)
        if structure is not None and uuid_of:
            new_meta = dict(new_spec._data.meta)
            new_meta[IDENTIFICATION_KEY] = structure.with_uuids(uuid_of)
            new_spec = new_spec.__class__(
                data=dataclasses.replace(new_spec._data, meta=new_meta),
                history=new_spec.history)

        return self._session.with_new_spectrum(new_spec).with_new_system_list(running_systs)
        
    @typed_recipe
    def add_component(self, series: str = 'Ly_a', z: Optional[float] = None,
                      logN: float = 13.5, b: float = 10.0, btur: float = 0.0,
                      z_window_kms: float = 20.0) -> 'Session':
        """
        Add a single component.

        Adds a new manual Voigt component at a specific redshift and auto-fits it.
        Delegates to :meth:`astrocook.core.system_list.SystemList.add_component`.

        Parameters
        ----------
        series : str, optional
            Transition or multiplet (e.g. ``'CIV'``), or a multiplet of its
            own written as its transitions (``'FeII_2586,FeII_2600'``).
            Defaults to ``"Ly_a"``. An unknown one is refused.
        z : float
            Redshift (required; the default 0.0 of the registry was removed
            in phase 6-quater, PR 10).
        logN : float, optional
            Column Density (log cm^-2). Defaults to ``13.5``.
        b : float, optional
            Doppler parameter (km/s). Defaults to ``10.0``.
        btur : float, optional
            Turbulent broadening (km/s). Defaults to ``0.0``.
        z_window_kms : float, optional
            Max shift for initial fit (km/s). Defaults to ``20.0``.

        Returns
        -------
        Session
            A new :class:`~astrocook.session.session.Session` with the added component.
        """
        if z is None:
            # Not a default of its own: the parameter comes after series
            raise InvalidParameter("z: a value is needed")
        check_series(series, 'series', several='add_linked_system')
        z_f, logN_f, b_f, btur_f, z_win_f = z, logN, b, btur, z_window_kms

        # A custom multiplet ("FeII_2586,FeII_2600") carries its transitions in
        # its name (atomic_data.series_lines): it was added to
        # STANDARD_MULTIPLETS here, for the whole process (F12, phase 6-bis PR 7)
        if is_multiplet(series) and series not in STANDARD_MULTIPLETS:
            logger.info(f"Custom multiplet {series} ({', '.join(series_lines(series))}).")

        if self._session.systs is None:
            from astrocook.core.structures import SystemListData
            from astrocook.core.system_list import SystemList
            empty_systs = SystemList(SystemListData())
            new_systs = empty_systs.add_component(series, z_f, logN_f, b_f, btur_f)
        else:
            new_systs = self._session.systs.add_component(series, z_f, logN_f, b_f, btur_f)
            
        added_comp = new_systs.components[-1]
        temp_session = self._session.with_new_system_list(new_systs)
        temp_recipe = RecipeAbsorbers(temp_session)
            
        logger.info(f"Fitting the new {added_comp.series} component.")
        final_session = temp_recipe.fit_component(added_comp.uuid, z_window_kms=z_win_f)
        return final_session

    @typed_recipe
    def update_component(self, uuid: str, z: Optional[float] = None, logN: Optional[float] = None,
                         b: Optional[float] = None, btur: Optional[float] = None,
                         series: Optional[str] = None, resol: Optional[float] = None) -> 'Session':
        """
        Update component parameters.

        Modifies the physical parameters of an existing component; the
        ``model`` column, if any, is redrawn from the new parameters
        (without a fit).
        Delegates to :meth:`astrocook.core.system_list.SystemList.update_component`.

        Parameters
        ----------
        uuid : str
            Component UUID.
        z : float or None, optional
            Redshift. Defaults to None (unchanged).
        logN : float or None, optional
            Column Density (log). Defaults to None (unchanged).
        b : float or None, optional
            Doppler parameter (km/s). Defaults to None (unchanged).
        btur : float or None, optional
            Turbulent broadening (km/s). Defaults to None (unchanged).
        series : str or None, optional
            Transition or multiplet. Defaults to None (unchanged).
        resol : float or None, optional
            Resolving power R of the component, instead of that of the
            spectrum; 0 removes it. Defaults to None (unchanged).

        Returns
        -------
        Session
            A new :class:`~astrocook.session.session.Session` with updated component.
        """
        check_uuids(self._session, [uuid], 'uuid')
        changes = _changes(z=z, logN=logN, b=b, btur=btur, series=series, resol=resol)
        new_systs = self._session.systs.update_component(uuid, **changes)
        return _redrawn(self._session.with_new_system_list(new_systs))
    @typed_recipe
    def update_components(self, uuids: list, z: Optional[float] = None,
                          logN: Optional[float] = None, b: Optional[float] = None,
                          btur: Optional[float] = None, series: Optional[str] = None,
                          resol: Optional[float] = None) -> 'Session':
        """
        Batch update component parameters.

        Modifies the physical parameters of multiple existing components
        simultaneously; the ``model`` column, if any, is redrawn from the
        new parameters (without a fit).
        Delegates to :meth:`astrocook.core.system_list.SystemList.update_components`.

        Parameters
        ----------
        uuids : list
            List of component UUIDs to update.
        z : float or None, optional
            Redshift. Defaults to None (unchanged).
        logN : float or None, optional
            Column Density (log). Defaults to None (unchanged).
        b : float or None, optional
            Doppler parameter (km/s). Defaults to None (unchanged).
        btur : float or None, optional
            Turbulent broadening (km/s). Defaults to None (unchanged).
        series : str or None, optional
            Transition or multiplet. Defaults to None (unchanged; the
            string ``'None'`` of the old logs too).
        resol : float or None, optional
            Resolving power R of the components, instead of that of the
            spectrum; 0 removes it. Defaults to None (unchanged).

        Returns
        -------
        Session
            A new :class:`~astrocook.session.session.Session` with updated components.
        """
        if not uuids:
            raise InvalidParameter("uuids: give at least one component")
        check_uuids(self._session, uuids, 'uuids')
        changes = _changes(z=z, logN=logN, b=b, btur=btur, series=series, resol=resol)

        new_systs = self._session.systs.update_components(uuids, **changes)
        return _redrawn(self._session.with_new_system_list(new_systs))
            
    @typed_recipe
    def delete_component(self, uuid: Optional[str] = None, uuids: Optional[list] = None) -> 'Session':
        """
        Delete component(s).

        Removes specified components and updates the model. Without a
        continuum the model cannot be computed: the components are deleted
        anyway and the ``model`` column, if any, is removed.
        Delegates to :meth:`astrocook.core.system_list.SystemList.delete_component`
        and :meth:`astrocook.core.spectrum.Spectrum.update_model`.

        Parameters
        ----------
        uuid : str, optional
            UUID of a single component to delete.
        uuids : list, optional
            List of UUIDs to delete.

        Returns
        -------
        Session
            A new :class:`~astrocook.session.session.Session` with components removed.
        """
        from astrocook.fitting.voigt_fitter import VoigtFitter

        # Nothing to delete, or a component that is not there: refused
        # (phase 6-quater, PR 10; a state that changed nothing, before)
        if not uuid and not uuids:
            raise InvalidParameter("give the component to delete (uuid or uuids)")
        check_uuids(self._session, ([uuid] if uuid else []) + list(uuids or []),
                    'uuids' if uuids else 'uuid')

        # 1. Delegate to SystemList (which we updated to handle lists)
        # We pass both arguments; SystemList handles the set logic.
        new_systs = self._session.systs.delete_component(uuid=uuid, uuids=uuids)
        kept = {c.uuid for c in new_systs.components}
        report_removed([c.uuid for c in self._session.systs.components if c.uuid not in kept],
                       "deleted")
        spec = spec_of(self._session)

        # 2. Without a continuum the model cannot be computed: delete the
        # components anyway and drop the model column, which would still
        # include them.
        if spec.norm is None:
            logger.warning("There is no continuum: the model is not recomputed, and "
                           "its column is removed.")
            if spec.has_aux_column('model'):
                spec = spec.remove_columns(['model'])
            return self._session.with_new_spectrum(spec).with_new_system_list(new_systs)

        # 3. Recompute Model (Only once!)
        fitter = VoigtFitter(spec, new_systs)
        _, model_flux = fitter.compute_model_flux()
            
        # 4. Update Spectrum
        new_spec = spec.update_model(model_flux)
            
        return self._session.with_new_spectrum(new_spec).with_new_system_list(new_systs)
            
    @typed_recipe
    def detect_anchor(self, sibling_name: str, trans_self: str, trans_sibling: str) -> float:
        """
        Detect doublet anchor redshift.

        Finds the redshift of maximum overlap between this session and a sibling
        session (useful for doublet identification across orders/exposures).
        Delegates to :meth:`astrocook.core.spectrum.Spectrum.detect_doublet_z`.

        Parameters
        ----------
        sibling_name : str
            Name of the sibling session.
        trans_self : str
            Transition in this session (e.g., ``'OVI_1031'``).
        trans_sibling : str
            Transition in sibling session (e.g., ``'OVI_1037'``).

        Returns
        -------
        float
            The detected redshift.
        """
        for name, trans in (('trans_self', trans_self), ('trans_sibling', trans_sibling)):
            if trans not in ATOM_DATA:
                raise InvalidParameter(f"{name}: {trans!r} is not a known transition")
        # The rule of the sessions (phase 6-quater, PR 9): a name among the
        # open sessions, or in a script the session itself (without the GUI
        # it failed with an AttributeError, hidden by a broad except until
        # phase 6-bis)
        sibling_session = open_session(self._session, sibling_name, 'sibling_name')

        z_found = spec_of(self._session).detect_doublet_z(
            spec_of(sibling_session), trans_self, trans_sibling
        )
        logger.info(f"Anchor redshift: z = {z_found:.5f}.")
        return z_found
            
    @typed_recipe
    def fit_component(self, uuid: str, max_nfev: int = 2000, z_window_kms: float = 20.0,
                      group_depth: int = 2) -> 'Session':
        """
        Fit component.

        Fits the selected component (and its connected neighbors) using the Voigt engine.
        Delegates to :meth:`astrocook.core.system_list.SystemList.fitting_context`
        and :class:`astrocook.fitting.voigt_fitter.VoigtFitter`.

        Parameters
        ----------
        uuid : str
            Target Component UUID.
        max_nfev : int, optional
            Max iterations for the optimizer. Defaults to ``2000``.
        z_window_kms : float, optional
            Max velocity shift allowed during fit (km/s). Defaults to ``20.0``.
        group_depth : int, optional
            Grouping depth (1=Neighbors, 2=FoF). Defaults to ``2``.

        Returns
        -------
        Session
            A new :class:`~astrocook.session.session.Session` with updated parameters
            and model.
        """
        max_nfev_i, z_win_f, depth_i = max_nfev, z_window_kms, group_depth

        if not self._session.systs or not self._session.systs.components:
            raise RecipeFailed("There are no components to fit.")
        # An unknown component fitted nothing, and the state was recorded
        # (phase 6-quater, PR 10, F142)
        check_uuids(self._session, [uuid], 'uuid')

        current_session = self._session

        _warn_if_unconvolved(current_session.spec)
        with current_session.systs.fitting_context([uuid], group_depth=depth_i,
                                                   spec=current_session.spec):
            fitter = VoigtFitter(spec_of(current_session), current_session.systs,
                                   check_stop=_fit_cancelled)
            new_systs, model_flux, res = fitter.fit(max_nfev=max_nfev_i, z_window_kms=z_win_f)

        if new_systs.constraint_model:
            new_systs.constraint_model.set_active_components(None)

        # Delegate to Spectrum
        new_spec = spec_of(current_session).update_model(model_flux)
            
        return current_session.with_new_spectrum(new_spec).with_new_system_list(new_systs)
            
    @typed_recipe
    def update_constraint(self, uuid: str, param: str, is_free: Optional[bool] = None, 
                          expression: Optional[str] = None, target_uuid: Optional[str] = None) -> 'Session':
        """
        Update constraint.

        Freeze, unfreeze, or link component parameters. A link sets the
        value of the parameter: the ``model`` column, if any, is redrawn
        (without a fit).
        Delegates to :meth:`astrocook.core.system_list.SystemList.update_constraint`.

        Parameters
        ----------
        uuid : str
            Component UUID.
        param : str
            Parameter name (``z``, ``logN``, ``b``).
        is_free : bool, optional
            True: free (and not linked); False: frozen; None: as it is,
            frozen if an expression is given.
        expression : str, optional
            Math expression for linking (e.g., ``"p['uuid'].z"``).
        target_uuid : str, optional
            UUID of the component it is linked to, which the fits put in its
            group: one named by the expression; None: the first it names.

        Returns
        -------
        Session
            A new :class:`~astrocook.session.session.Session` with updated constraints.
        """
        is_free, expression, target_uuid = self._checked_constraint(
            uuid, is_free, expression, target_uuid)
        try:
            new_systs = self._session.systs.update_constraint(
                uuid, param, is_free, expression, target_uuid
            )
        except ValueError as e:
            # The link cannot be evaluated: refused, nothing stored (F117;
            # a RecipeFailed from the core until phase 6-quater, PR 10)
            raise InvalidParameter(f"expression: {e}") from e

        if expression and not is_free:
            class CompProxy:
                def __init__(self, c): self.c = c
                @property
                def z(self): return self.c.z
                @property
                def logN(self): return self.c.logN
                @property
                def b(self): return self.c.b
                @property
                def btur(self): return self.c.btur

            comp_map = {c.uuid: CompProxy(c) for c in new_systs.components}
            # The functions of the fit (F98: 'sqrt' was offered here and
            # not by the fit, which then ignored such a link)
            eval_globals = {'p': comp_map, **LINK_FUNCTIONS}
                
            try:
                new_val = float(eval(expression, eval_globals))
                logger.info(f"Linked: {param} set to {new_val:.4f}.")
                new_systs = new_systs.update_component(uuid, **{param: new_val})
            except LINK_ERRORS as e:
                # The link is checked by SystemList.update_constraint:
                # this should not happen (phase 6)
                logger.warning(f"The linked {param} could not be computed ({e}): it "
                               "keeps its value until the next fit.")

        session = self._session.with_new_system_list(new_systs)
        # Freezing or freeing changes no value: the model is redrawn only
        # for a link, which sets the value of the parameter
        return _redrawn(session) if expression else session
            
    def _checked_constraint(self, uuid, is_free, expression, target_uuid):
        """The arguments of :meth:`update_constraint`, checked (phase
        6-quater, PR 10, F146): the components exist; something is asked;
        a link is not freed in the same call, and is stored frozen (as the
        fit treats it); its target is the component its expression names."""
        check_uuids(self._session, [uuid], 'uuid')
        expression = expression or None
        if is_free is None and expression is None:
            raise InvalidParameter("give is_free, or an expression to link the parameter")
        if expression is None:
            if target_uuid is not None:
                raise InvalidParameter("target_uuid: there is no expression to link the "
                                       "parameter with")
            return is_free, None, None
        if is_free:
            raise InvalidParameter("is_free: a linked parameter is not free (is_free=True "
                                   "removes the link); give one of the two")
        if target_uuid is not None:
            check_uuids(self._session, [target_uuid], 'target_uuid')
        return False, expression, link_target(uuid, expression, target_uuid)

    @typed_recipe
    def update_constraints_column(self, param: str, is_free: bool) -> 'Session':
        """
        Bulk update constraints.

        Updates the constraint status (free/frozen) for a specific parameter
        across ALL components in the session.

        Parameters
        ----------
        param : str
            Parameter name (``z``, ``logN``, ``b``, ``btur``).
        is_free : bool
            Set to ``True`` (free) or ``False`` (frozen).

        Returns
        -------
        Session
            A new :class:`~astrocook.session.session.Session` with updated constraints.
        """
        if not self._session.systs or not self._session.systs.components:
            raise RecipeFailed("There are no components.")

        current_systs = self._session.systs
        # Iterate over all components and apply the update_constraint logic
        # Since update_constraint returns a NEW system list, we chain the updates.
        
        # Optimization: We can modify the map directly if we access the underlying dict,
        # but let's use the API loop to be safe, modifying the wrapper in place.
        
        running_systs = current_systs
        
        for c in current_systs.components:
            # We explicitly pass None for expression/target to clear links if setting to free,
            # or preserve them if just freezing? 
            # Usually "Freeze All" implies breaking links or just fixing values.
            # The `update_constraint` logic handles "is_free=True/False" by updating the flag.
            
            # Note: If is_free=True, update_constraint clears links.
            # If is_free=False, it keeps links if they exist, or just freezes value.
            running_systs = running_systs.update_constraint(
                c.uuid, param, is_free=is_free
            )
            
        return self._session.with_new_system_list(running_systs)

    @typed_recipe
    def add_linked_system(self, series_list: str, z: float, logN: float = 13.5, 
                          b: float = 10.0, z_window_kms: float = 20.0) -> 'Session':
        """
        Add linked system.

        Add multiple components (e.g. CIV, SiIV) and link their redshifts to the
        first component in the list.

        Parameters
        ----------
        series_list : str
            Comma-separated list of series (e.g., ``"CIV,SiIV"``).
        z : float
            Redshift.
        logN : float, optional
            Column Density. Defaults to ``13.5``.
        b : float, optional
            Doppler parameter. Defaults to ``10.0``.
        z_window_kms : float, optional
            Fit window. Defaults to ``20.0``.

        Returns
        -------
        Session
            A new :class:`~astrocook.session.session.Session` with linked components
            fitted.
        """
        series_names = [s.strip() for s in series_list.split(',') if s.strip()]
        if not series_names:
            raise InvalidParameter("series_list: give at least one series")
        # Unknown and repeated series refused (phase 6-quater, PR 10, F143:
        # an unknown one was added as a component without lines, a repeated
        # one as a second component with the same lines and z)
        for name in series_names:
            check_series(name, 'series_list')
        repeated = sorted({n for n in series_names if series_names.count(n) > 1})
        if repeated:
            raise InvalidParameter(f"series_list: {', '.join(repeated)} given twice")
        
        current_session = self._session
        
        # 1. Add Primary (The Anchor)
        primary_series = series_names[0]
        logger.info(f"Adding {primary_series} at z = {z:.5f}.")
        
        # Use existing add_component recipe logic to handle creation
        # (This handles empty list creation etc.)
        # But we need the UUID, so we call the SystemList API directly
        
        if current_session.systs is None:
            from astrocook.core.structures import SystemListData
            from astrocook.core.system_list import SystemList
            new_systs = SystemList(SystemListData())
        else:
            new_systs = current_session.systs
            
        # Add Primary
        new_systs = new_systs.add_component(primary_series, z, logN, b)
        primary_uuid = new_systs.components[-1].uuid
        
        # 2. Add Secondaries (Linked)
        secondary_uuids = []
        
        for s_name in series_names[1:]:
            logger.info(f"Adding {s_name}, linked to it.")
            new_systs = new_systs.add_component(s_name, z, logN, b)
            sec_uuid = new_systs.components[-1].uuid
            secondary_uuids.append(sec_uuid)
            
            # Link Z to Primary
            expr = f"p['{primary_uuid}'].z"
            new_systs = new_systs.update_constraint(
                sec_uuid, 'z', is_free=False, expression=expr, target_uuid=primary_uuid
            )
            
        # 3. Create Temp Session & Fit
        # We fit the Primary (which pulls in the linked secondaries via grouping)
        temp_session = current_session.with_new_system_list(new_systs)
        temp_recipe = RecipeAbsorbers(temp_session)
        
        logger.info("Fitting the linked components.")
        # Fit centered on Primary
        final_session = temp_recipe.fit_component(primary_uuid, z_window_kms=z_window_kms)
        
        return final_session

    @typed_recipe
    def optimize_system(self, uuid: str, max_components: int = 5,
                        threshold_sigma: float = 2.5, aic_penalty: float = 5.0,
                        z_window_kms: float = 100.0, min_dv: float = 10.0,
                        group_depth: int = 2, patience: int = 2,
                        max_nfev: int = 1000) -> 'Session':
        """
        Optimize system (Iterative Fit).

        Iteratively adds components to a system to minimize residuals using the
        Akaike Information Criterion (AIC).
        Delegates to :meth:`astrocook.core.system_list.SystemList.optimize_hierarchy`.

        Parameters
        ----------
        uuid : str
            Target Component UUID (seed).
        max_components : int, optional
            Max candidate components to try: each counts, also one rejected
            by the AIC or too close to another (``min_dv``). Defaults to ``5``.
        threshold_sigma : float, optional
            Residual threshold (sigma) to trigger new component. Defaults to ``2.5``.
        aic_penalty : float, optional
            Min AIC improvement to accept new component (the AIC already
            counts 2 per free parameter; 5 asks for substantial support).
            Defaults to ``5.0``.
        z_window_kms : float, optional
            Half-width (km/s) of the window around the first line of the
            system where the residuals are searched and the AIC is
            computed; it is also how far the redshifts can move in the fits
            (``z_window_kms`` of :meth:`fit_component`). Defaults to ``100.0``.
        min_dv : float, optional
            Min separation (km/s). Defaults to ``10.0``.
        group_depth : int, optional
            Grouping depth. Defaults to ``2``.
        patience : int, optional
            Trials allowed without AIC improvement. Defaults to ``2``.
        max_nfev : int, optional
            Max evaluations of the model in each fit (the starting one and
            one per candidate). A fit that reaches it counts as failed: its
            candidate is rejected, and if the starting fit fails no
            component is added (F149). Defaults to ``1000``, the value that
            was fixed before phase 6-quater, PR 10-bis.

        Returns
        -------
        Session
            A new :class:`~astrocook.session.session.Session` with optimized systems.
        """
        max_c, thresh, aic_p = max_components, threshold_sigma, aic_penalty
        z_win, min_dv_f, depth, pat = z_window_kms, min_dv, group_depth, patience

        if not self._session.systs or not self._session.systs.components:
            raise RecipeFailed("There are no components to optimize.")
        check_uuids(self._session, [uuid], 'uuid')

        current_session = self._session

        _warn_if_unconvolved(current_session.spec)

        trace: dict[str, Any] = {}
        new_systs = current_session.systs.optimize_hierarchy(
            spec=spec_of(current_session),
            uuid_seed=uuid,
            max_components=max_c,
            threshold_sigma=thresh,
            aic_penalty=aic_p,
            z_window_kms=z_win,
            min_dv=min_dv_f,
            group_depth=depth,
            patience=pat,
            max_nfev=max_nfev,
            trace=trace
        )
        # What the search tried and why it stopped, for the result (F118)
        report('optimization', trace)
            
        if new_systs.constraint_model:
            new_systs.constraint_model.set_active_components(None)

        from astrocook.fitting.voigt_fitter import VoigtFitter
        fitter = VoigtFitter(spec_of(current_session), new_systs)
        _, model_flux = fitter.compute_model_flux()
            
        # Delegate to Spectrum
        new_spec = spec_of(current_session).update_model(model_flux)
            
        return current_session.with_new_spectrum(new_spec).with_new_system_list(new_systs)
                        
    @typed_recipe
    def fit_bayesian(self, uuids: list[str], engine: str = 'mcmc',
                     nsteps: int = 500, nlive: int = 250,
                     group_depth: int = 2, seed: Optional[int] = None) -> 'Session':
        """
        Run Bayesian sampling (MCMC or Nested) on a group of components.

        The prior is flat: z within ±20 km/s of its current value, logN and
        b within the bounds of the constraint model (10-23 and 1-300 km/s).
        The components get the medians of the posterior, and its standard
        deviations as errors.

        Parameters
        ----------
        uuids : list of str
            The UUIDs of the components to fit (their group, by
            ``group_depth``, is sampled).
        engine : {'mcmc', 'nested'}, optional
            The sampling engine to use (default: 'mcmc').
        nsteps : int, optional
            Number of MCMC steps of each walker (default: 500). The walkers
            are 32, or twice the free parameters when these are more than
            16; the first ``min(200, nsteps // 2)`` steps are discarded
            (burn-in).
        nlive : int, optional
            Number of live points for Nested Sampling (default: 250); at
            least 10 per free parameter (with fewer the sampler fails or
            does not end).
        group_depth : int, optional
            Depth of connected group search (FoF) to define the fitting group (default: 2).
        seed : int, optional
            Seed of the random numbers, for a sampling that can be repeated
            (default: None, not repeatable).

        Raises
        ------
        ImportError
            If the sampler of ``engine`` is not installed (optional
            dependencies: ``pip install "astrocook[bayes]"``).
        """
        if not self._session.systs or not self._session.systs.components:
            raise RecipeFailed("There are no components to fit.")
        if not uuids:
            raise InvalidParameter("uuids: give at least one component")
        check_uuids(self._session, uuids, 'uuids')

        from ..fitting.bayesian_fitter import BayesianVoigtFitter, require_bayes_engine
        # Raised, not turned into a return value of 0 like the other
        # failures: the user must know what to install
        require_bayes_engine(str(engine))

        nsteps_i, nlive_i, depth_i = nsteps, nlive, group_depth
        current_session = self._session
        _warn_if_unconvolved(current_session.spec)

        with current_session.systs.fitting_context(uuids, group_depth=depth_i,
                                                   spec=current_session.spec):
            b_fitter = BayesianVoigtFitter(current_session.spec, current_session.systs)

            try:
                if engine.lower() == 'nested':
                    # With fewer live points dynesty fails (nlive 1 and 3
                    # with 3 free parameters) or does not end (4 and 7):
                    # phase 6-quater, PR 10-bis (Guido)
                    if nlive_i < NLIVE_PER_PARAMETER * b_fitter.ndim:
                        raise InvalidParameter(
                            f"nlive: at least {NLIVE_PER_PARAMETER} live points per free "
                            f"parameter are needed, {NLIVE_PER_PARAMETER * b_fitter.ndim} "
                            f"for the {b_fitter.ndim} of this group (got {nlive_i})")
                    logger.debug(f"Running nested sampling (nlive={nlive_i}).")
                    res = b_fitter.run_nested(nlive=nlive_i, seed=seed)
                else:
                    logger.debug(f"Running MCMC (nsteps={nsteps_i}).")
                    res = b_fitter.run_mcmc(nsteps=nsteps_i, seed=seed)
            except RuntimeError as e:
                # An error of the sampler (e.g. emcee with too few walkers,
                # F141) is a failure of the recipe, not a bug
                raise RecipeFailed(f"The sampler failed: {e}") from e

            # Never overwrite the components with non-finite values
            if not np.all(np.isfinite(res['medians'])):
                raise RecipeFailed("The sampler returned non-finite parameters: the "
                             "components are not changed.")

            # 1. Update component parameters with medians
            # We do this INSIDE the context so the fitter's constraints match the sampling results
            new_systs = b_fitter.apply_results(res)
                
            # 2. Store samples in metadata for later corner plot
            new_meta = dict(new_systs._data.meta)
            if 'bayesian_results' not in new_meta:
                new_meta['bayesian_results'] = {}
                
            # We store results for ALL active components in the context
            # so the corner plot is accessible from any of them.
            constraints = b_fitter.fitter._constraints
            assert constraints is not None  # set by the fitter from the system list
            group_results = {
                'samples': res['samples'],
                'labels': constraints.get_active_param_labels(),
                'engine': engine
            }
                
            active_uuids = constraints._active_uuids
            assert active_uuids is not None
            for active_uuid in active_uuids:
                new_meta['bayesian_results'][active_uuid] = group_results
                
            from dataclasses import replace
            final_systs_data = replace(new_systs._data, meta=new_meta)
            from ..core.system_list import SystemList
            final_systs = SystemList(final_systs_data)

        # 3. Update Model flux
        from ..fitting.voigt_fitter import VoigtFitter
        fitter = VoigtFitter(spec_of(current_session), final_systs)
        _, model_flux = fitter.compute_model_flux()
        new_spec = spec_of(current_session).update_model(model_flux)

        return current_session.with_new_spectrum(new_spec).with_new_system_list(final_systs)

    @typed_recipe
    def refit_all(self, max_nfev: int = 200, z_window_kms: float = 100.0,
                  group_depth: int = 2, max_group_size: int = 20,
                  region_limit: str = "None",
                  selected_uuids: Optional[list] = None,
                  max_b: float = 300.0, max_logN: float = 23.0) -> 'Session':
        """
        Refit all systems.

        Iteratively fits all disjoint groups of components (islands) in the spectrum.
        Uses chunking for large groups.
        Delegates to :meth:`astrocook.core.system_list.SystemList.get_connected_group`
        and :class:`astrocook.fitting.voigt_fitter.VoigtFitter`.

        Parameters
        ----------
        max_nfev : int, optional
            Max iterations per group. Defaults to ``200``.
        z_window_kms : float, optional
            Fit window around lines (km/s). Defaults to ``100.0``.
        group_depth : int, optional
            Grouping depth (0=Iterative Single, 1=Neighbors, 2=FoF).
            Defaults to ``2``, as the GUI dialog (#573, F11).
        max_group_size : int, optional
            Max components per fit group (chunking). Defaults to ``20``.
        region_limit : str, optional
            Limit fitting to ``'red_side'`` or ``'lya_forest'``. Defaults to ``"None"``.
        max_b : float, optional
            Upper bound on b (km/s). Defaults to ``300.0``, the physical
            limit of the constraint model; the automatic pipelines pass
            ``"50.0"`` (see :meth:`components_auto`).
        max_logN : float, optional
            Upper bound on logN. Defaults to ``23.0``, the physical limit
            of the constraint model; the automatic pipelines pass ``"19.0"``
            (see :meth:`components_auto`).

        Returns
        -------
        Session
            A new :class:`~astrocook.session.session.Session` with all systems refitted.
        """
        max_nfev_i, z_win_f, depth_i = max_nfev, z_window_kms, group_depth
        max_size_i, b_max_f, logN_max_f = max_group_size, max_b, max_logN

        if not self._session.systs or not self._session.systs.components:
            # Nothing to do, not a failure (Guido, phase 6-bis, PR 3): the
            # pipelines that find no candidates go on with it
            logger.warning("There are no components to fit.")
            return self._session

        # The continuum, if missing, was provided before the recipe (PR 5)
        current_session = self._session
        _warn_if_unconvolved(current_session.spec)

        # --- START NEW CONSOLIDATED LOGIC FOR BETA.4 ---
        # If selected_uuids is provided (e.g., from 'Refit Selected' in UI),
        # we fit the entire connected group once instead of looping.
        if selected_uuids:
            logger.info(f"Refitting {len(selected_uuids)} component{'s' if len(selected_uuids) > 1 else ''}.")
                
            # Use our new spatial-index-powered grouping logic
            combined_active_set = current_session.systs.get_connected_group(
                selected_uuids, max_depth=depth_i, spec=current_session.spec
            )

            # Execute a single fit pass for the entire 'Super-Group'
            with current_session.systs.fitting_context(list(combined_active_set), group_depth=FIT_EXPANSION_DEPTH,
                                                       spec=current_session.spec):
                fitter = VoigtFitter(spec_of(current_session), current_session.systs, 
                                      check_stop=_fit_cancelled)
                new_systs, model_flux, res = fitter.fit(
                    max_nfev=max_nfev_i, z_window_kms=z_win_f, b_max=b_max_f,
                    logN_max=logN_max_f
                )
                    
            # Update model and return immediately
            new_spec = spec_of(current_session).update_model(model_flux)
            _log_flags([c for c in new_systs.components
                        if c.uuid in combined_active_set])
            return current_session.with_new_spectrum(new_spec).with_new_system_list(new_systs)
        # --- END NEW CONSOLIDATED LOGIC ---

        # --- 0. DETERMINE FILTER BOUNDS ---
        obs_min_limit = 0.0 * au.nm
        obs_max_limit = 1e6 * au.nm
        use_region_filter = False

        if region_limit != "None":
            # (It fitted the whole spectrum, with a WARNING, phase 6)
            _check_region(current_session.spec, region_limit)
            obs_min_limit, obs_max_limit = spec_of(current_session).get_region_bounds(region_limit)
            use_region_filter = True
            logger.info(f"Refit limited to {region_limit} ({obs_min_limit:.1f} to {obs_max_limit:.1f}).")

        # --- 1. IDENTIFY VALID COMPONENTS (Filtering Step) ---
        from astrocook.core.atomic_data import ATOM_DATA
            
        uuids_in_region = set()
            
        # Prepare selection set
        target_set = set(selected_uuids) if selected_uuids else None

        for c in current_session.systs.components:
            # Check selection first
            if target_set is not None and c.uuid not in target_set:
                continue

            is_valid = True
            if use_region_filter:
                # Resolve primary rest wavelength
                series = c.series
                lam_rest = None
                if series in ATOM_DATA:
                    lam_rest = ATOM_DATA[series]['wave']
                elif is_multiplet(series):
                    prim = series_lines(series)[0]
                    if prim in ATOM_DATA:
                        lam_rest = ATOM_DATA[prim]['wave']
                    
                if lam_rest:
                    lam_obs_ang = lam_rest * (1 + c.z)
                    lam_obs_q = lam_obs_ang * au.Angstrom
                    if not (obs_min_limit <= lam_obs_q <= obs_max_limit):
                        is_valid = False
                
            if is_valid:
                uuids_in_region.add(c.uuid)

        if not uuids_in_region:
            logger.info(f"There are no components to fit in {region_limit}.")
            return current_session

        # --- 2. BUILD WORK UNITS (Grouping Step) ---
        work_units = []

        # 1. Define Work Units
        if depth_i == 0:
            logger.debug("Refit All: Strategy = Iterative Single-Component (Robust).")
            # Filter the list, then sort by Z
            valid_comps = [c for c in current_session.systs.components if c.uuid in uuids_in_region]
            sorted_comps = sorted(valid_comps, key=lambda c: c.z)
            work_units = [[c.uuid] for c in sorted_comps]
        else:
            logger.debug(f"Refit All: Strategy = Connected Groups (depth={depth_i}).")
            # The groups of the components in the region; their neighbours
            # outside it can be pulled in (moved to SystemList.fit_groups
            # in phase 6-ter, PR 3: the MCP server shows the same groups)
            work_units = current_session.systs.fit_groups(
                uuids_in_region, max_depth=depth_i, spec=current_session.spec,
                max_size=max_size_i)

        total_units = len(work_units)
        logger.info(f"Fitting {total_units} groups of components.")
        progress(logger, 0)

        # 2. Sequential Local Fit Loop
        reference_systs = current_session.systs
        updated_components_map = {} 

        import dataclasses
        from astrocook.core.system_list import SystemList

        failed_units = []
        not_fitted: list[Any] = []  # the components of the groups that could not be fitted
        for i, target_uuids in enumerate(work_units):

            progress(logger, int(100 * (i + 1) / total_units))
                
            if target_uuids:
                peek_comp = next((c for c in reference_systs.components if c.uuid == target_uuids[0]), None)
                if peek_comp:
                    series_str = peek_comp.series
                    z_str = f"{peek_comp.z:.4f}"
                    logger.info(f"Fitting group {i+1} of {total_units}: {series_str} at z = {z_str}.")
                else:
                    logger.info(f"Fitting group {i+1} of {total_units}.")

            if not target_uuids: continue
                
            # A. Define Local Context Window
            target_comps = [c for c in reference_systs.components if c.uuid in target_uuids]
            if not target_comps: continue
                
            min_z = min(c.z for c in target_comps)
            max_z = max(c.z for c in target_comps)
                
            c_kms = 299792.458
            dz_buffer = (1 + max_z) * (1000.0 / c_kms)
            z_start = min_z - dz_buffer
            z_end = max_z + dz_buffer
                
            local_comps = [c for c in reference_systs.components if z_start <= c.z <= z_end]
            local_systs_data = dataclasses.replace(reference_systs._data, components=local_comps)
            local_systs = SystemList(local_systs_data)
                
            try:
                fitter = VoigtFitter(spec_of(current_session), local_systs)
                    
                with local_systs.fitting_context(target_uuids, group_depth=FIT_EXPANSION_DEPTH,
                                                 spec=current_session.spec):
                    new_local_systs, _, res = fitter.fit(max_nfev=max_nfev_i, z_window_kms=z_win_f, verbose=0,
                                                         b_max=b_max_f, logN_max=logN_max_f,
                                                         model=False)
                    
                for fitted_comp in new_local_systs.components:
                    if fitted_comp.uuid in target_uuids:
                        updated_components_map[fitted_comp.uuid] = fitted_comp
                            
            except FIT_ERRORS as e:
                # The group keeps its values; reported once below, the
                # other errors reach the recipe (phase 6)
                failed_units.append(min(c.z for c in target_comps))
                not_fitted.extend(c.uuid for c in target_comps)
                logger.debug(f"The fit of group {i + 1} failed: {e}")

        if failed_units:
            listed = ", ".join(f"{z:.5f}" for z in failed_units[:10])
            more = f" and {len(failed_units) - 10} more" if len(failed_units) > 10 else ""
            logger.warning(f"{len(failed_units)} of {total_units} groups could not be "
                           f"fitted (z = {listed}{more}): their components keep "
                           "their previous values.")

        # 3. Batch Merge
        progress(logger, 100)
        logger.debug(f"Refit All: Merging {len(updated_components_map)} fitted components...")
            
        final_comps = []
        for c in reference_systs.components:
            if c.uuid in updated_components_map:
                final_comps.append(updated_components_map[c.uuid])
            else:
                final_comps.append(c)
            
        new_systs_data = dataclasses.replace(reference_systs._data, components=final_comps)
        final_systs = SystemList(new_systs_data)

        # 3b. Uncertainties on the final model (issue #534): each unit was
        # fitted while its neighbours still had their initial values, so
        # the errors are recomputed at the final parameters (one Jacobian
        # per unit, no refit)
        final_systs = self._final_uncertainties(current_session.spec, final_systs,
                                                work_units, z_win_f)
        if not_fitted:
            # Flagged (phase 6-bis PR 4b, agreed with Guido in phase 6): the
            # GUI shows them with the other flags, and a later fit clears it
            final_systs = _flag_not_fitted(final_systs, not_fitted)
            report('not_fitted', list(not_fitted))

        # 4. Final Global Model
        if final_systs.constraint_model:
            final_systs.constraint_model.set_active_components(None)
            
        final_fitter = VoigtFitter(spec_of(current_session), final_systs)
        _, model_flux = final_fitter.compute_model_flux()

        # Delegate to Spectrum
        new_spec = spec_of(current_session).update_model(model_flux)
        _log_flags(final_systs.components)
            
        return current_session.with_new_spectrum(new_spec).with_new_system_list(final_systs)

    def _final_uncertainties(self, spec, systs, work_units, z_window_kms):
        """Recompute the uncertainties of each work unit on the final model."""
        import dataclasses
        from astrocook.core.system_list import SystemList
        from astrocook.fitting.voigt_fitter import VoigtFitter
        c_kms = 299792.458
        updated = {}
        for target_uuids in work_units:
            targets = [c for c in systs.components if c.uuid in target_uuids]
            if not targets:
                continue
            dz_buffer = (1 + max(c.z for c in targets)) * (1000.0 / c_kms)
            z_lo = min(c.z for c in targets) - dz_buffer
            z_hi = max(c.z for c in targets) + dz_buffer
            local = SystemList(dataclasses.replace(
                systs._data, components=[c for c in systs.components if z_lo <= c.z <= z_hi]))
            try:
                with local.fitting_context(list(target_uuids), group_depth=FIT_EXPANSION_DEPTH,
                                           spec=spec):
                    evaluated = VoigtFitter(spec, local).evaluate_uncertainties(z_window_kms)
                for c in evaluated.components:
                    if c.uuid in target_uuids:
                        updated[c.uuid] = c
            except (ValueError, ArithmeticError, KeyError, TypeError) as e:
                # The errors of a fit (ValueError covers LinAlgError)
                logger.warning(f"The uncertainties of a group could not be recomputed at "
                               f"the final parameters ({e}): it keeps those of its fit.")
        comps = [updated.get(c.uuid, c) for c in systs.components]
        return SystemList(dataclasses.replace(systs._data, components=comps))

    @typed_recipe
    def clean_negligible(self, min_logN: float = 11.5, max_b: float = 80.0,
                         min_b: float = 3.0, combined_check: bool = True) -> 'Session':
        r"""
        Clean negligible components.

        Removes unphysical or negligible components from the system list. This is useful 
        for cleaning up results after automated fitting procedures, which may produce 
        artifacts such as extremely broad, shallow lines (ghosts) or narrow noise spikes.

        The cleaning criteria are:
        1. **Narrow Spikes**: Components with ``b < min_b``.
        2. **Weak Lines**: Components with ``logN < min_logN``.
        3. **Broad/Ghost Lines**: Components with ``b > max_b``.
        
        If ``combined_check`` is ``True``, broad lines are only removed if they 
        are *also* weak (``logN < 13.0``). This protects strong, broad features 
        like DLA wings or OVI absorbers.

        Parameters
        ----------
        min_logN : float, optional
            Minimum column density (log cm\ :sup:`-2`) to keep. Defaults to ``11.5``.
        max_b : float, optional
            Maximum Doppler parameter (km/s). Components broader than this may be removed. 
            Defaults to ``80.0``.
        min_b : float, optional
            Minimum Doppler parameter (km/s). Components narrower than this are always removed. 
            Defaults to ``3.0``.
        combined_check : bool, optional
            If ``True``, broad components (``b > max_b``) are only removed if they are 
            also weak (``logN < 13.0``). If ``False``, all broad components are removed. 
            Defaults to ``True``.

        Returns
        -------
        Session
            A new :class:`~astrocook.session.session.Session` with the flagged components removed.
        """
        lim_N, lim_b_max, lim_b_min = min_logN, max_b, min_b
        use_combined = combined_check

        if not self._session.systs or not self._session.systs.components:
            # Nothing to do, not a failure (Guido, phase 6-bis, PR 3)
            logger.warning("There are no components to clean.")
            return self._session

        to_remove = []
        for c in self._session.systs.components:
            # 1. Unphysically Narrow (Noise spikes) -> Always Remove
            if c.b < lim_b_min:
                logger.debug(f"{c.series} at z = {c.z:.4f} removed: b = {c.b:.1f} km/s, too narrow.")
                to_remove.append(c.uuid)
                report_removed([c.uuid], f"b < min_b = {lim_b_min} km/s (too narrow)")
                continue

            # 2. Too Weak (Negligible)
            if c.logN < lim_N:
                logger.debug(f"{c.series} at z = {c.z:.4f} removed: logN = {c.logN:.2f}, too weak.")
                to_remove.append(c.uuid)
                report_removed([c.uuid], f"logN < min_logN = {lim_N} (too weak)")
                continue

            # 3. Too Broad (Continuum drifts / Ghosts)
            if c.b > lim_b_max:
                if use_combined:
                    # Only remove if ALSO weak (e.g. logN < 13.0)
                    # This protects strong, broad features (like DLA wings or broad OVI)
                    if c.logN < 13.0: 
                        logger.debug(f"{c.series} at z = {c.z:.4f} removed: b = {c.b:.1f} km/s and "
                                     f"logN = {c.logN:.2f}, broad and weak.")
                        to_remove.append(c.uuid)
                        report_removed([c.uuid], f"b > max_b = {lim_b_max} km/s and "
                                                 "logN < 13 (broad and weak)")
                else:
                    # Unconditional removal
                    logger.debug(f"{c.series} at z = {c.z:.4f} removed: b = {c.b:.1f} km/s, too broad.")
                    to_remove.append(c.uuid)
                    report_removed([c.uuid], f"b > max_b = {lim_b_max} km/s (too broad)")

        if to_remove:
            logger.info(f"{len(to_remove)} components removed (too narrow, weak or broad).")
            # Use existing delete method which handles model updates
            return self.delete_component(uuids=to_remove)
        else:
            logger.info("No components to remove.")
            return self._session

    @typed_recipe
    def evaluate_model(self, x_ranges: str = "", mask_col: str = "",
                       uuids: Optional[list] = None, series: str = "",
                       z_min: Optional[float] = None, z_max: Optional[float] = None,
                       min_influence: float = 1.0, residuals_col: str = "") -> 'Session':
        """
        Evaluate the model on a fixed set of pixels, without fitting (F154).

        The model is the whole system list; the selection (``uuids``,
        ``series``, ``z_min``, ``z_max``, all combined) decides only which
        components are counted: their free parameters (k: frozen and linked
        parameters do not count) and their terms of the SpIC (Webb et al.
        2021, MNRAS 501, 2268; see :mod:`astrocook.fitting.model_evaluation`).
        Delegates to :func:`astrocook.fitting.model_evaluation.evaluate_model`.

        Parameters
        ----------
        x_ranges : str, optional
            Comma-separated wavelength ranges in nm, ``'min-max, min-max'``.
            Defaults to ``""``: the whole spectrum (or the mask alone).
        mask_col : str, optional
            Column of a mask, True for the pixels to use, combined with the
            ranges. Defaults to ``""``: no mask.
        uuids : list of str, optional
            The components counted. Defaults to ``None``: all.
        series : str, optional
            Count only the components of these series (comma-separated).
            Defaults to ``""``: all.
        z_min, z_max : float, optional
            Count only the components within this redshift range.
            Defaults to ``None``: no limit.
        min_influence : float, optional
            Of these, count only those whose influence on the pixels,
            sum ((1 - I) / sigma)^2 of their own profile I, reaches this
            (about the change of the chi2 if they were removed; see
            :data:`astrocook.fitting.model_evaluation.MIN_INFLUENCE`). The
            components named in ``uuids`` are always counted. Defaults to
            ``1.0``; ``0``: all.
        residuals_col : str, optional
            Column for the normalized residuals, NaN out of the pixels.
            Defaults to ``""``: none.

        Returns
        -------
        Session
            The same session, or a new one with the column of the residuals.
            The numbers are reported in ``extra['evaluation']`` of the result
            (:func:`astrocook.recipes.result.run`) and logged.
        """
        from astrocook.fitting.model_evaluation import evaluate_model

        spec = spec_of(self._session)
        pixels = _evaluation_pixels(spec, x_ranges, mask_col)
        if residuals_col.strip() in CORE_COLUMNS:
            raise InvalidParameter(f"residuals_col: {residuals_col!r} is a column of the "
                                   "spectrum itself; give another name")
        systs = self._session.systs
        counted = _counted_components(self._session, systs, uuids, series, z_min, z_max)
        selected = uuids is not None or series.strip() or z_min is not None or z_max is not None
        if selected and not counted:
            logger.warning("No component matches the selection: none is counted (k = 0).")
        try:
            ev = evaluate_model(spec, systs, pixels, counted,
                                min_influence=0.0 if uuids is not None else min_influence)
        except ValueError as e:
            raise InvalidParameter(f"x_ranges, mask_col: {e}") from None
        report("evaluation", ev.as_dict())
        if ev.n_not_counted:
            logger.info(f"{ev.n_not_counted} component{'s' if ev.n_not_counted != 1 else ''} "
                        f"not counted: influence on the pixels below {min_influence}.")

        def fmt(v):
            return "n/a" if v is None else f"{v:.2f}"
        logger.info(f"Model evaluated on {ev.n_pixels} pixels, {len(ev.components)} "
                    f"component{'s' if len(ev.components) != 1 else ''} counted: chi2 = "
                    f"{ev.chi2:.2f}, k = {ev.k}, reduced chi2 = {fmt(ev.chi2_reduced)}, "
                    f"AIC = {ev.aic:.2f}, AICc = {fmt(ev.aicc)}, BIC = {fmt(ev.bic)}, "
                    f"SpIC = {ev.spic:.2f}; mean residual {fmt(ev.resid_mean)}, "
                    f"{100 * (ev.frac_beyond_3sigma or 0.0):.1f}% beyond 3 sigma.")
        if not residuals_col.strip():
            return self._session
        new_spec = spec.update_column(residuals_col.strip(), ev.residuals,
                                      unit=au.dimensionless_unscaled,
                                      description="Normalized residuals of the model")
        return self._session.with_new_spectrum(new_spec)


    @typed_recipe
    def upper_limit(self, series: str = "", z: Optional[float] = None,
                    uuid: Optional[str] = None, b: Optional[float] = None,
                    sigma: float = 3.0, method: str = "profile") -> 'Session':
        """
        Compute an upper limit on the column of a species not detected (F156).

        The limit is stored apart from the model, in the system list
        (:mod:`astrocook.core.upper_limits`): the System Inspector shows it
        as a row of its own, and it is saved in the archive. It is removed
        when the data or the components on its pixels change; a limit of
        the same series within 1 km/s is replaced. Delegates to
        :func:`astrocook.fitting.upper_limits.upper_limit`.

        Parameters
        ----------
        series : str
            Species (all its lines, e.g. ``'SiIV'``) or transition
            (``'SiIV_1402'``). Required.
        z : float, optional
            Redshift. Give it or ``uuid``.
        uuid : str, optional
            Take the redshift of this component.
        b : float, optional
            Doppler parameter, fixed (km/s). Defaults to ``None``: with
            ``uuid`` the b of that component (b and b_tur in quadrature,
            the width of its lines), else 10 km/s
            (:data:`astrocook.fitting.upper_limits.DEFAULT_B`; Guido, 3
            December 2026, F183).
        sigma : float, optional
            Confidence (sigma). Defaults to ``3.0``: the chi2 rises by 9 at
            the limit.
        method : str, optional
            ``'profile'`` (the default): the profile likelihood on fixed
            pixels, the components with a line there refitted at each log N;
            ``'ew'``: from the noise of the equivalent width alone.

        Returns
        -------
        Session
            A new session whose system list holds the limit. The limit is
            reported in ``extra['upper_limit']`` of the result.
        """
        from astrocook.core.upper_limits import limits_of, with_limits
        from astrocook.fitting.upper_limits import upper_limit

        check_series(series, 'series')
        b_from = "given"
        if (z is None) == (uuid is None):
            raise InvalidParameter("z, uuid: give one of them (the redshift, or the "
                                   "component whose redshift to take)")
        systs = self._session.systs
        if uuid is not None:
            check_uuids(self._session, [uuid], 'uuid')
            comp = systs.get_component_by_uuid(uuid)
            assert comp is not None  # checked above
            z = comp.z
            if b is None:
                # The width of its lines (F183, Guido, 3 December 2026)
                b, b_from = float(np.hypot(comp.b, comp.btur or 0.0)), "component"
        assert z is not None
        spec = spec_of(self._session)
        try:
            lim = upper_limit(spec, systs, series, z, b=b, sigma=sigma, method=method,
                              ref_uuid=uuid, b_from=b_from, check_stop=_fit_cancelled)
        except ValueError as e:
            raise RecipeFailed(f"No upper limit on {series} at z = {z:.5f}: {e}.") from None

        if lim.skipped:
            logger.info(f"Lines of {series} left out (outside the spectrum or without valid "
                        f"pixels): {', '.join(lim.skipped)}.")
        if lim.significance > sigma:
            if method == "ew":
                logger.warning(
                    f"The pixels of {series} at z = {z:.5f} absorb ({lim.significance:.1f} "
                    f"sigma): the limit from the noise is a sensitivity, not a limit; use the "
                    f"method 'profile', which refits what absorbs there.")
            else:
                best = "" if lim.logN_best is None else f", log N {lim.logN_best:.2f} at the minimum"
                logger.warning(
                    f"{series} at z = {z:.5f} is detected at {lim.significance:.1f} sigma "
                    f"(with b = {lim.b:.1f} km/s{best}): the limit is not meaningful; a "
                    f"component would describe it.")
        logger.info(f"Upper limit on {series} at z = {z:.5f}: log N < {lim.logN_lim:.2f} "
                    f"({sigma:g} sigma, b = {lim.b:.1f} km/s, method '{method}', "
                    f"{lim.n_pix} pixels, {len(lim.refitted)} component"
                    f"{'s' if len(lim.refitted) != 1 else ''} refitted).")
        report("upper_limit", upper_limit_summary(lim))

        kept = tuple(old for old in limits_of(systs)
                     if not (old.series == lim.series
                             and abs(old.z - lim.z) / (1 + lim.z) * 299792.458 < SAME_LIMIT_KMS))
        if len(kept) < len(limits_of(systs)):
            logger.info(f"It replaces the earlier limit on {series} at this redshift.")
        return self._session.with_new_system_list(with_limits(systs, kept + (lim,)))

    @typed_recipe
    def delete_upper_limit(self, uuid: str = "") -> 'Session':
        """
        Delete an upper limit.

        Parameters
        ----------
        uuid : str
            Identifier of the upper limit (``UpperLimit.uuid``).

        Returns
        -------
        Session
            A new session without the limit.
        """
        from astrocook.core.upper_limits import limits_of, with_limits
        limits = limits_of(self._session.systs)
        kept = tuple(lim for lim in limits if lim.uuid != uuid)
        if len(kept) == len(limits):
            raise InvalidParameter(f"uuid: there is no upper limit {uuid!r} in the session")
        return self._session.with_new_system_list(with_limits(self._session.systs, kept))


#: The columns of the spectrum itself, which the residuals cannot replace
CORE_COLUMNS = ("x", "xmin", "xmax", "y", "dy", "cont", "model")


def _evaluation_pixels(spec, x_ranges: str, mask_col: str) -> np.ndarray:
    """The pixels of ``evaluate_model``: in the ranges (all if none) and in
    the mask (if any)."""
    x = spec.x.to_value(au.nm)
    pixels = np.ones(len(x), dtype=bool)
    if x_ranges.strip():
        in_ranges = np.zeros(len(x), dtype=bool)
        for part in x_ranges.split(","):
            try:
                lo, hi = (float(v) for v in part.strip().split("-"))
            except ValueError:
                raise InvalidParameter(f"x_ranges: {part.strip()!r} is not a range "
                                       "'min-max' in nm") from None
            if not (np.isfinite(lo) and np.isfinite(hi) and lo < hi):
                raise InvalidParameter(f"x_ranges: {part.strip()!r} is not a range "
                                       "'min-max' with min < max")
            in_ranges |= (x >= lo) & (x <= hi)
        pixels &= in_ranges
    if mask_col.strip():
        col = spec.get_column(mask_col.strip())
        if col is None:
            raise InvalidParameter(f"mask_col: the spectrum has no column {mask_col.strip()!r}")
        values = np.asarray(getattr(col, 'value', col))
        pixels &= np.isfinite(values) & (values != 0) if values.dtype.kind == 'f' \
            else values.astype(bool)
    return pixels


def _counted_components(session, systs, uuids, series: str, z_min, z_max) -> list:
    """The components counted by ``evaluate_model``: those of ``uuids`` (all
    if None) of the series and in the redshift range."""
    if uuids is not None:
        check_uuids(session, uuids, "uuids")
    if z_min is not None and z_max is not None and z_min > z_max:
        raise InvalidParameter(f"z_min, z_max: {z_min} is above {z_max}")
    wanted = {s.strip() for s in series.split(",") if s.strip()}
    chosen = set(uuids) if uuids is not None else None
    return [c.uuid for c in systs.components
            if (chosen is None or c.uuid in chosen)
            and (not wanted or c.series in wanted or c.series == series.strip())
            and (z_min is None or c.z >= z_min) and (z_max is None or c.z <= z_max)]


#: A limit of the same series within this velocity of a new one is replaced
#: by it (km/s): the same redshift, to the rounding of a z typed by hand
SAME_LIMIT_KMS = 1.0


def upper_limit_summary(lim) -> dict:
    """What a reader of a limit needs (the MCP outputs, ``extra``): its
    fields without the fingerprints."""
    d = lim.to_dict()
    for key in ("components", "data", "reach_nm"):
        d.pop(key, None)
    return d

# Old names (phase 6-quater, PR 6): see astrocook/_renamed.py
__getattr__ = renamed(__name__, {"RecipeAbsorbersV2": "RecipeAbsorbers"})
