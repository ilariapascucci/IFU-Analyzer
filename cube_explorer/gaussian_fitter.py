"""
Gaussian Fitting Module for Spectral Line Analysis

This module provides tools for fitting Gaussian profiles to spectral lines
after baseline subtraction. Used for measuring line properties like FWHM,
equivalent width, and integrated flux.
"""

from astropy.io import fits
from dataclasses import dataclass
from astropy.units import Quantity
from typing import Optional, Tuple
import threading
import multiprocessing
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
import numpy as np
from astropy.stats import gaussian_sigma_to_fwhm, mad_std
from scipy.optimize import curve_fit

from .fits_export import set_instrument_keywords
from .unit_converter import (get_wave_unit, convert_area_to_cgs, extract_value_from_quantity,
                             cgs_flux_label, gaussian_area, cube_rest_wavelength, wavelength_to_doppler_velocity,
                             remove_systemic_velocity)
from .utils import safe_worker_count, detect_instrument_from_header, resolving_power

# Detection threshold in noise sigmas. Every tool uses it by default.
DEFAULT_DETECTION_SIGMA = 3.0
# Sigma-clipping threshold that removes outlier points from a line fit.
OUTLIER_CLIP_SIGMA = 3.0
# Fewest finite points that a noise window needs for a noise estimate. Below it the estimate is None.
MIN_NOISE_POINTS = 4
# Fewest finite points that a Gaussian fit needs, in the GUI and the API. A window with fewer
# gives no fit, and a map pixel with fewer gets an upper limit.
MIN_FINITE_POINTS = 5


def build_gaussian_fit_curve(wavelength, results, return_baseline=False):
    """Build the Gaussian fit on the full wavelength grid.

    Each fitted chunk gives its baseline plus all of its Gaussians. Wavelengths that
    no chunk covers are NaN. Where two chunks overlap, the chunk with the nearest line wins.

    Args:
        wavelength (numpy.ndarray): Wavelength grid that the lines were fitted on.
        results (list): GaussianFitResult objects (a single fit, or the detection and
            contaminant lines of a multi-Gaussian fit).
        return_baseline (bool): True to also return the baseline on the same grid.

    Returns:
        fit (numpy.ndarray): Fit flux on `wavelength`, NaN outside every chunk. With
            return_baseline, a tuple (fit, baseline) where baseline has the same NaN rule.

    Raises:
        ValueError: If a result's x_data is not a subset of `wavelength`.
    """
    wavelength = np.asarray(wavelength, dtype=float)
    fit = np.full(len(wavelength), np.nan)
    baseline_curve = np.full(len(wavelength), np.nan)
    nearest_line = np.full(len(wavelength), np.inf)

    # Lines in one chunk share one joint model, so group them by chunk extent.
    chunks = {}
    for result in results:
        if not result.success:
            continue
        extent = (round(float(result.x_data[0]), 6), round(float(result.x_data[-1]), 6))
        chunks.setdefault(extent, []).append(result)

    for chunk_results in chunks.values():
        first = chunk_results[0]
        idx = np.flatnonzero(np.isin(wavelength, first.x_data))
        if len(idx) != len(first.x_data):
            raise ValueError(
                "A fitted chunk does not match the wavelength grid. "
                "Use the same wavelength array that was used for the fit."
            )
        centers = np.array([r.center for r in chunk_results], dtype=float)
        distance = np.min(np.abs(wavelength[idx][:, None] - centers[None, :]), axis=1)
        closer = distance < nearest_line[idx]
        fit[idx[closer]] = (np.asarray(first.y_fit) + np.asarray(first.baseline))[closer]
        baseline_curve[idx[closer]] = np.asarray(first.baseline)[closer]
        nearest_line[idx[closer]] = distance[closer]
    return (fit, baseline_curve) if return_baseline else fit


def fitted_baseline_curve(baseline, x_data, chunk_model=None):
    """Give the baseline that a fit used, on the wavelengths of the fit.
    A multi-Gaussian fit adds a local line, a + b*(x - x0), to the continuum that was subtracted.
    A single fit has no local line, so its baseline is the one that was subtracted.

    Args:
        baseline (numpy.ndarray): Continuum that was subtracted before the fit.
        x_data (numpy.ndarray): Wavelengths of the baseline, same length as baseline.
        chunk_model (dict): The chunk_model of a multi-Gaussian result, or None for a single fit.

    Returns:
        fitted (numpy.ndarray): The baseline plus the local line, or the baseline if chunk_model is None.
    """
    baseline = np.asarray(baseline, dtype=float)
    if chunk_model is None:
        return baseline
    # The local line gives an offset a at x0 and a slope b per wavelength unit.
    return baseline + chunk_model["a"] + chunk_model["b"] * (np.asarray(x_data, dtype=float) - chunk_model["x0"])


def save_spectrum_and_fit(path, wavelength, spectrum, fit, title, wave_unit=None, flux_unit=None,
                          header_lines=()):
    """Save the wavelength, original spectrum, fit and residual columns to a text file.

    The columns are separated by tabs. The comment lines at the top start with "#".
    NaN in the fit column means that no fit was made at that wavelength. The residual
    is the original spectrum minus the fit, so it is NaN there too.

    Args:
        path (str): Output file path.
        wavelength (numpy.ndarray): Wavelength grid.
        spectrum (numpy.ndarray): Original spectrum on the same grid.
        fit (numpy.ndarray): Fit on the same grid, NaN where there is no fit.
        title (str): First comment line of the file.
        wave_unit (str): Wavelength unit for the file header, or None for "Unknown".
        flux_unit (str): Flux unit for the file header, or None for "Unknown".
        header_lines (list): Extra comment lines (str) to write below the title.

    Returns:
        None

    Raises:
        ValueError: If the three arrays differ in length.
    """
    wavelength = np.asarray(wavelength, dtype=float)
    spectrum = np.asarray(spectrum, dtype=float)
    fit = np.asarray(fit, dtype=float)
    if not len(wavelength) == len(spectrum) == len(fit):
        raise ValueError("wavelength, spectrum and fit must have the same length.")

    wave_text = wave_unit or "Unknown"
    with open(path, 'w', encoding='utf-8') as f:
        f.write(f"# {title}\n")
        for line in header_lines:
            f.write(f"# {line}\n")
        f.write(f"# Wavelength unit: {wave_text}\n")
        f.write(f"# Flux unit: {flux_unit or 'Unknown'}\n")
        f.write("# Fit is NaN where no fit was made. Original-Fit is NaN there too.\n")
        f.write("#\n")
        f.write(f"# Wavelength ({wave_text})\tOriginal\tFit\tOriginal-Fit\n")
        for w, o, m in zip(wavelength, spectrum, fit):
            f.write(f"{w:.10e}\t{o:.6e}\t{m:.6e}\t{o - m:.6e}\n")


def save_gaussian_fit(path, wavelength, spectrum, results, wave_unit=None, flux_unit=None,
                      header_lines=(), entries=None, fit_type=None, markers=None):
    """Save the original spectrum and a Gaussian fit to a text file that can be loaded again.

    Use this for a single fit or a multi-Gaussian fit. The columns are wavelength,
    original spectrum, fit, original minus fit and baseline. The fit is NaN where no chunk was fitted.
    The comment lines hold every fitted line with all its numbers, so fit_file.read_fit_file can read it.

    Args:
        path (str): Output file path.
        wavelength (numpy.ndarray): Wavelength grid that the lines were fitted on.
        spectrum (numpy.ndarray): Original spectrum on the same grid.
        results (list): GaussianFitResult objects (a single fit, or the detection and
            contaminant lines of a multi-Gaussian fit).
        wave_unit (str): Wavelength unit for the file header, or None for "Unknown".
        flux_unit (str): Flux unit for the file header, or None for "Unknown".
        header_lines (list): Extra comment lines (str) to write below the title.
        entries (list): Dicts with 'kind' ('line', 'contaminant' or 'skipped'), 'line' (catalog dict) and
            'result'. None makes one 'line' entry for each result.
        fit_type (str): 'single' or 'multi'. None gives 'single' for one line and 'multi' for more.
        markers (dict): The fit markers of a single fit (fit_left, peak, fit_right, noise_left, noise_right).

    Returns:
        None

    Raises:
        ValueError: If no result succeeded, or the arrays differ in length.
    """
    from .fit_file import write_fit_file

    if entries is None:
        entries = [{'kind': 'line', 'line': {}, 'result': r} for r in results]
    if fit_type is None:
        fit_type = 'single' if len(entries) == 1 else 'multi'
    write_fit_file(path, wavelength, spectrum, entries, fit_type, wave_unit=wave_unit, flux_unit=flux_unit,
                   header_lines=header_lines, markers=markers)


def write_residual_cube_fits(residual_cube, out_path="residual_cube.fits", header=None, instrument_hint=None,
                             first_channel=0):
    """
    Write the normalized residual cube of a Gaussian map to a FITS file.
    The map keeps these residuals, (y_corrected - y_fit) / noise, when it fits each pixel.
    This function fits nothing again.

    Args:
        residual_cube (numpy.ndarray): The 'residuals_cube' of a Gaussian map, with shape
            (n_wavelength_in_fit_window, n_y, n_x)
        out_path (str): Output FITS filename
        header (astropy.io.fits.Header): Header of the original cube, to copy its metadata, or None
        instrument_hint (str): Instrument name used if the header lacks INSTRUME/TELESCOP
        first_channel (int): Index of the first channel of the residual cube in the spectral axis of the original
            cube. The wavelength axis of the file starts there. 0 means the same first channel as the original cube.

    Returns:
        None

    Raises:
        ValueError: if residual_cube does not have 3 dimensions
    """
    residual_cube = np.asarray(residual_cube).astype(np.float32, copy=False)
    if residual_cube.ndim != 3:
        raise ValueError(f"The residual cube must have 3 dimensions, but it has {residual_cube.ndim}.")
    n_wave_sel, n_y, n_x = residual_cube.shape

    if header is not None:
        out_header = header.copy()
    else:
        out_header = fits.Header()

    set_instrument_keywords(out_header, instrument_hint)
    out_header['BUNIT'] = 'Normalized Residuals'
    out_header['OBJECT'] = (out_header.get('OBJECT', 'Unknown') + ' (Residuals)')
    out_header['COMMENT'] = 'Gaussian fit residuals: (data - fit) / noise; wavelength-limited'

    # Update NAXIS and axis sizes
    out_header['NAXIS'] = 3
    out_header['NAXIS1'] = int(n_x)
    out_header['NAXIS2'] = int(n_y)
    out_header['NAXIS3'] = int(n_wave_sel)

    # The file keeps only the channels of the fit window. Moving the reference pixel by the number of
    # skipped channels keeps the wavelength of every channel the same as in the original cube.
    if 'CRPIX3' in out_header:
        out_header['CRPIX3'] = float(out_header['CRPIX3']) - int(first_channel)

    hdu = fits.PrimaryHDU(residual_cube, header=out_header)
    hdul = fits.HDUList([hdu])
    hdul.writeto(out_path, overwrite=True)
    print(f"Residual cube FITS written to {out_path}")


@dataclass
class GaussianFitResult:
    """Container for Gaussian fit results and diagnostics"""
    # Fitted parameters
    amplitude: float  # Peak height of Gaussian (A)
    center: float  # Center wavelength (mu)
    sigma: float  # Gaussian width (sigma)
    
    # Derived quantities
    fwhm: float  # Full Width at Half Maximum
    area: float  # Integrated area under Gaussian
    
    # Baseline parameters
    baseline_slope: float  # Linear baseline slope
    baseline_intercept: float  # Linear baseline at x1
    
    # Data arrays
    x_data: np.ndarray  # Wavelength values
    y_data: np.ndarray  # Original flux values
    baseline: np.ndarray  # Baseline model
    y_corrected: np.ndarray  # Baseline-subtracted flux
    y_fit: np.ndarray  # Fitted Gaussian model
    residuals: np.ndarray  # Fit residuals
    
    # Quality metrics
    r_squared: float  # R-squared coefficient
    success: bool  # Whether fit converged
    message: str  # Status or error message

    # Unit bookkeeping for area
    area_unit: str = ""  # Units of area, for example "erg/s/cm**2"
    area_native: float = 0.0  # Area before any CGS conversion

    # Populated by both fit_gaussian_to_line and fit_hitran_lines_collective,
    # from each one's own curve_fit covariance -- None only if that fit failed.
    amplitude_error: Optional[float] = None
    sigma_error: Optional[float] = None
    # Pascucci's area-error formula (_propagate_area_error), same one
    # rotational_diagram_h2_fitter.py/flux_map_extractor.py already use.
    area_error: Optional[float] = None
    catalog_sigma: Optional[float] = None
    noise_std: Optional[float] = None

    # The local continuum plus this one line's own fitted Gaussian, not cropped. This is
    # distinct from y_fit (the whole chunk's joint model). None when the fit failed.
    y_fit_own: Optional[np.ndarray] = None

    # A multi-Gaussian fit only: the local continuum (a + b*(x - x0)) and every Gaussian of the chunk, also the
    # neighbour lines that have no result of their own. A fit file stores it to build the chunk curve again.
    chunk_model: Optional[dict] = None

    # The markers of a single-line fit, in the unit of the spectrum's wavelength: the left and right
    # edges of the fit window, the peak marker, and the line-free noise region (low, high). A Gaussian map
    # takes its window and noise region from these. None when the fit did not get them (a multi-Gaussian
    # fit, or a fit file that holds no markers).
    fit_window: Optional[tuple] = None
    peak_marker: Optional[float] = None
    noise_window: Optional[tuple] = None

    # What the baseline of a single-line fit was, in the words of the report ("fitted continuum" or
    # "straight line between the window edges"). None when the fit does not say.
    baseline_source: Optional[str] = None

    @property
    def fitted_baseline(self):
        """
        Baseline that the fit used. For a multi-Gaussian fit this is the continuum plus the local line.
        For a single fit it is the baseline.

        Args:
            None

        Returns:
            fitted (numpy.ndarray): The baseline that the fit used, on x_data
        """
        return fitted_baseline_curve(self.baseline, self.x_data, self.chunk_model)

    @property
    def equivalent_width(self):
        """
        Width of a rectangle at the height of the continuum that has the same area as the line.
        It is the area divided by the mean continuum that the fit used. It is the value of
        "Equivalent Width" in the Gaussian Fit Results window.

        Args:
            None

        Returns:
            ew (float): Equivalent width in wavelength units, or NaN if the fit failed or the mean continuum is not above 0
        """
        if not self.success:
            return float('nan')
        continuum_level = np.mean(self.fitted_baseline)
        if continuum_level <= 0:
            return float('nan')
        return self.area_native / continuum_level

    def __str__(self):
        """
        Human-readable summary of fit results.

        Args:
            None

        Returns:
            summary (str): Multi-line summary of the fitted parameters and status
        """
        return (
            f"Gaussian Fit Results:\n"
            f"  Center (μ):     {self.center:.4f}\n"
            f"  Amplitude (A):  {self.amplitude:.4e}\n"
            f"  FWHM:           {self.fwhm:.6g}\n"
            f"  Area:           {self.area:.4e} {self.area_unit}\n"
            f"  R²:             {self.r_squared:.4f}\n"
            f"  Status:         {self.message}"
        )

#NBedit: Added baseline calculation for cases where y1 and y2 are NaN (happens at the edge of IFU)
def calculate_baseline(x1: float, y1: float, x2: float, y2: float, 
                       x_data: np.ndarray, y_data: np.ndarray) -> np.ndarray:
    """
    Calculate linear baseline between two points.
    The baseline is a straight line connecting (x1, y1) and (x2, y2):
    
    Args:
        x1, y1 (float): Left boundary point
        x2, y2 (float): Right boundary point
        x_data (array): Wavelength values where baseline is evaluated
        y_data (array): Flux values where baseline is evaluated
    
    Returns:
        baseline (array): Array of baseline values at each x_data point
    """
        
    finite_indices = np.flatnonzero(np.isfinite(y_data))

    if finite_indices.size == 0:
        return np.zeros_like(x_data)
    
    # if the new y1 and y2 go completely crazy, we could just return a flat baseline at the median of the finite y values
    # If y1 is NaN -> replace with lowest x having finite y
    if np.isnan(y1):
        first_idx = finite_indices[0]
        x1 = x_data[first_idx]
        y1 = y_data[first_idx]

    # If y2 is NaN -> replace with largest x having finite y
    if np.isnan(y2):
        last_idx = finite_indices[-1]
        x2 = x_data[last_idx]
        y2 = y_data[last_idx]
    
    if x2 == x1:
        # Avoid division by zero - return constant baseline
        return np.full_like(x_data, y1)

    slope = (y2 - y1) / (x2 - x1)
    baseline = y1 + slope * (x_data - x1)
    return baseline


def compute_line_free_noise_std(x_data: np.ndarray, y_data: np.ndarray, degree: int = 1) -> Optional[float]:
    """
    Estimate the noise std of a line-free wavelength window.
    Fits an ordinary (non-robust) polynomial baseline, then takes the std of the residuals.
    Checked against a RANSAC version on real noise regions: median ratio 0.95-1.0, and RANSAC
    never read lower, so its outlier robustness wasn't rescuing anything here. Use this only
    where no emission line is in the window -- a real line in the window inflates the residuals.

    Args:
        x_data (array): Wavelength for the noise window
        y_data (array): Flux for the noise window
        degree (int): Polynomial degree (1=linear, 2=quadratic, 3=cubic)

    Returns:
        std (float): Noise std, or None if there are too few finite points or the estimate is not positive

    Raises:
        Exception: any error from numpy's polynomial fit. It is not caught, so a failed
            fit stops the run and reaches the user, instead of a fallback hiding it
    """
    if x_data is None or y_data is None:
        return None

    finite_mask = np.isfinite(y_data) & np.isfinite(x_data)
    if np.count_nonzero(finite_mask) < max(MIN_NOISE_POINTS, degree + 2):  # Need enough points for polynomial fit
        return None

    x_noise = x_data[finite_mask]
    y_noise = y_data[finite_mask]

    coeffs = np.polyfit(x_noise, y_noise, degree)
    std_residuals = np.std(y_noise - np.polyval(coeffs, x_noise))

    if np.isfinite(std_residuals) and std_residuals > 0:
        return float(std_residuals)
    return None


def compute_mad_noise_std(y_data: np.ndarray) -> float:
    """
    Estimate the noise std of a spectrum that still contains emission lines.
    Uses the median absolute deviation, which the lines barely change, scaled to a Gaussian sigma.
    Use it for whole spectra with lines, not for line-free windows.

    Args:
        y_data (array): Continuum-subtracted flux. Can contain NaN

    Returns:
        std (float): Noise std in the units of y_data. NaN if y_data has no finite values
    """
    return float(mad_std(y_data, ignore_nan=True))


def gaussian_flux_upper_limit(sigma_noise: float, sigma: float, n_sigma: float = DEFAULT_DETECTION_SIGMA) -> float:
    """
    n-sigma upper-limit flux: the area of an artificial Gaussian with amplitude
    n_sigma*sigma_noise and the given sigma, using the same area formula as every
    other line fit in this app (amplitude * sigma * sqrt(2*pi)). Flux Map and
    Rotational Diagram Map use the default 3; the Rot Diag map buttons can pass their own.

    Args:
        sigma_noise (float): Noise standard deviation, from the chunk fit's
            own residuals (fit_glines' noise_std_chunk)
        sigma (float): Instrumental sigma the line was actually fit with
        n_sigma (float): Number of noise sigmas for the ceiling. 3.0 by default

    Returns:
        F_ul (float): Upper limit flux, same units as sigma_noise * sigma
    """
    return gaussian_area(n_sigma * sigma_noise, sigma)


def safe_nanstd(arr: np.ndarray, fallback: float = 0.0) -> float:
    """
    Safely compute nanstd without triggering "Degrees of freedom <= 0" warnings.
    
    Uses ddof=0 (population std) to avoid Bessel's correction issues with small arrays.
    Returns fallback value if array has fewer than 2 finite values.
    
    Args:
        arr (array): Input array, can contain NaNs
        fallback (float): Value to return if insufficient finite values
    
    Returns:
        std (float): Standard deviation, or fallback if too few finite values
    """

    finite_mask = np.isfinite(arr)
    n_finite = np.count_nonzero(finite_mask)
    
    if n_finite < 2:
        return fallback
    
    # Use ddof=0 (population std) to avoid Bessel's correction warnings
    return float(np.nanstd(arr, ddof=0))


def gaussian(x: np.ndarray, amplitude: float, center: float, 
             sigma: float) -> np.ndarray:
    """
    Gaussian function.
    
    G(x) = A * exp(-(x - mu)**2 / (2*sigma**2))

    Args:
        x (array): Independent variable (wavelength)
        amplitude (float): Peak height (A)
        center (float): Center position (mu)
        sigma (float): Width parameter (sigma)
    
    Returns:
        gaussian (array): Gaussian values at each x
    """

    return amplitude * np.exp(-(x - center)**2 / (2 * sigma**2))


# Mirrors flux_map_extractor.SYSTEMATIC_FLUX_ERROR_FRACTION -- not imported
# directly since that module already imports from this one (circular import).
AREA_SYSTEMATIC_ERROR_FRACTION = 0.05


def _propagate_area_error(amplitude: float, sigma: float, pcov: Optional[np.ndarray],
                          area: float, area_native: float) -> Tuple[Optional[float], Optional[float], Optional[float]]:
    """
    Pascucci's area-error formula: statistical propagation from curve_fit's
    covariance, plus a flux-calibration systematic floor in quadrature --
    the same formula flux_map_extractor.py uses for the multi-Gaussian engine.

    Args:
        amplitude (float): Fitted amplitude, cube units
        sigma (float): Fitted sigma, cube units
        pcov (array or None): 3x3 covariance matrix from curve_fit ([amplitude,
            center, sigma] order), or None if the fit never produced one
        area (float): Integrated area, in whatever units it's reported in
        area_native (float): Integrated area in cube units

    Returns:
        errors (tuple): (amplitude_error, sigma_error, area_error), each
            None if pcov is None or area_native is 0
    """
    if pcov is None or not area_native:
        return None, None, None
    amp_err = float(np.sqrt(np.abs(pcov[0, 0])))
    sig_err = float(np.sqrt(np.abs(pcov[2, 2])))
    area_error_native = np.sqrt(2 * np.pi * (sigma ** 2 * amp_err ** 2 + amplitude ** 2 * sig_err ** 2))
    area_error_statistical = area_error_native * (area / area_native)
    area_error = float(np.sqrt(area_error_statistical ** 2 + (AREA_SYSTEMATIC_ERROR_FRACTION * area) ** 2))
    return amp_err, sig_err, area_error


def fit_gaussian_with_sigma_clipping(x_data: np.ndarray, y_data: np.ndarray,
                                     p0: np.ndarray, bounds: Tuple,
                                     clip_thresh: float = OUTLIER_CLIP_SIGMA,
                                     clip_iters: int = 2) -> Tuple[np.ndarray, Optional[np.ndarray], bool, np.ndarray]:
    """
    Fit a Gaussian with iterative sigma clipping, not RANSAC (no random sampling):
    fit, drop points beyond clip_thresh sigma of the residuals, refit on what's
    left. This is robust against bad pixels.

    Args:
        x_data (array): Wavelength array
        y_data (array): Flux array
        p0 (array): Initial parameter guess [amplitude, center, sigma]
        bounds (tuple): Parameter bounds for curve_fit
        clip_thresh (float): Outlier threshold, in sigma of the residuals
        clip_iters (int): Maximum fit-clip-refit iterations

    Returns:
        fit (tuple): Tuple of (popt, pcov, success, inlier_mask)
            popt (array): Fitted parameters [amplitude, center, sigma]
            pcov (array or None): Covariance matrix for popt, or None on failure
            success (bool): Whether fit converged
            inlier_mask (array): Boolean mask of inlier points
    """

    # Start with all points as inliers
    inlier_mask = np.ones(len(x_data), dtype=bool)
    best_popt = p0
    best_pcov = None
    best_inlier_count = 0

    try:
        # Initial fit with all points (reduced maxfev for speed)
        popt, pcov = curve_fit(gaussian, x_data, y_data, p0=p0, bounds=bounds, maxfev=1000)
        y_fit = gaussian(x_data, *popt)
        residuals = y_data - y_fit
        residuals_std = np.std(residuals)

        # Iterative outlier rejection (reduced iterations)
        for iteration in range(clip_iters):
            # Identify outliers: points > thresh * sigma from fit
            if residuals_std > 0:
                outlier_mask = np.abs(residuals) > clip_thresh * residuals_std
            else:
                outlier_mask = np.zeros_like(residuals, dtype=bool)

            inlier_mask = ~outlier_mask
            n_inliers = np.sum(inlier_mask)

            # Track best fit (most inliers)
            if n_inliers > best_inlier_count:
                best_inlier_count = n_inliers
                best_popt = popt.copy()
                best_pcov = pcov.copy()

            # If all points are inliers, convergence reached
            if n_inliers == len(x_data):
                break

            # Require at least 4 inliers to refit
            if n_inliers < 4:
                break

            # Refit using only inliers (reduced maxfev for speed)
            try:
                popt, pcov = curve_fit(gaussian, x_data[inlier_mask], y_data[inlier_mask],
                                      p0=popt, bounds=bounds, maxfev=1000)
                y_fit = gaussian(x_data, *popt)
                residuals = y_data - y_fit
                residuals_std = np.std(residuals[inlier_mask])
            except RuntimeError:
                # If refit fails, use best found so far
                popt = best_popt
                break

        # Final inlier identification with best fit
        y_fit_final = gaussian(x_data, *best_popt)
        residuals_final = y_data - y_fit_final
        residuals_std_final = np.std(residuals_final)
        if residuals_std_final > 0:
            inlier_mask_final = np.abs(residuals_final) <= clip_thresh * residuals_std_final
        else:
            inlier_mask_final = np.ones_like(x_data, dtype=bool)

        return best_popt, best_pcov, True, inlier_mask_final

    except Exception as e:
        # Clipping/fit failed: return the initial guess with all points as inliers
        return p0, None, False, inlier_mask


def estimate_gaussian_params(x_data: np.ndarray, 
                             y_data: np.ndarray) -> Tuple[float, float, float]:
    """
    Estimate initial Gaussian parameters (amplitude, center, sigma) from the peak and half-width of the data.

    Args:
        x_data (array): Wavelength values
        y_data (array): Baseline-corrected flux values
    
    Returns:
        guesses (tuple): (amplitude_guess, center_guess, sigma_guess)
    """
    # Find peak
    max_idx = np.argmax(y_data)
    amplitude_guess = y_data[max_idx]
    center_guess = x_data[max_idx]
    
    # Estimate sigma from half-width
    # Find points near half maximum
    half_max = amplitude_guess / 2.0
    above_half = y_data > half_max
    
    if np.sum(above_half) >= 2:
        # Find approximate FWHM
        indices = np.where(above_half)[0]
        left_idx = indices[0]
        right_idx = indices[-1]
        fwhm_guess = x_data[right_idx] - x_data[left_idx]
        # Convert FWHM to sigma: FWHM = 2*sqrt(2*ln(2)) * sigma
        sigma_guess = fwhm_guess / gaussian_sigma_to_fwhm
    else:
        # Default: use 1/4 of the range
        sigma_guess = (x_data[-1] - x_data[0]) / 4.0
    
    # Ensure positive and reasonable values
    amplitude_guess = max(amplitude_guess, 1e-10)
    sigma_guess = max(sigma_guess, (x_data[1] - x_data[0]))  # At least one pixel

    return amplitude_guess, center_guess, sigma_guess


def estimate_initial_gaussian_guess(x_data: np.ndarray,
                                    y_corrected: np.ndarray) -> Optional[Tuple[float, float, float]]:
    """
    Estimate an initial (amplitude, center, sigma) guess for a single pixel's spectrum from the
    peak and half-width of its shape. Shared by the per-pixel map and by
    fit_gaussians_per_pixel, which uses it only when its global seed fit fails.

    Args:
        x_data (array): Wavelength values
        y_corrected (array): Baseline-corrected flux values

    Returns:
        guess (tuple or None): (amp_guess, center_guess, sigma_guess), or None if estimation failed
    """
    try:
        return estimate_gaussian_params(x_data, y_corrected)
    except Exception:
        return None

def _invalid_selection(x_data: np.ndarray, y_data: np.ndarray,
                       message: str) -> GaussianFitResult:
    """
    Failed result for a selection that cannot be fitted, with the reason.
    
    Args:
        x_data (array): Wavelength values
        y_data (array): Baseline-corrected flux values
        message (str): Result message
    
    Returns:
        fail (GaussianFitResult): Failed Gaussian
    """

    empty = np.array([])
    return GaussianFitResult(
        amplitude=0, center=0, sigma=0, fwhm=0, area=0,
        baseline_slope=0, baseline_intercept=0,
        x_data=x_data, y_data=y_data,
        baseline=empty, y_corrected=empty,
        y_fit=empty, residuals=empty,
        r_squared=0,
        success=False,
        message=message
    )


def velocity_shift_reason(results):
    """
    Say why a Gaussian map has no velocity map because of a Doppler shift. A map that was fitted on a shifted
    spectrum has line centers on the shifted wavelengths, so they are not the observed wavelengths.

    Args:
        results (dict): The Gaussian map result.

    Returns:
        reason (str): A sentence that says why, or None if the spectrum was not shifted.
    """
    if results.get('wave_shift_factor', 1.0) != 1.0:
        return ("The spectrum was shifted when this map was fit, so the line centers are not the "
                "observed wavelengths. Revert the shift of this spectrum, then fit the map again.")
    return None


def gaussian_map_velocity(results, rest_wavelength, wave_unit, header, systemic_velocity=0.0):
    """
    Build the Doppler velocity map of a Gaussian map: the velocity of every fitted line center, relative to a rest
    line. Zero velocity is the rest wavelength, moved by the systemic velocity. A pixel with no fitted center is NaN.
    The Gaussian map window, the API and the FITS export all build the map here.

    Args:
        results (dict): The Gaussian map result, with 'center' and 'wave_shift_factor'.
        rest_wavelength (float): Vacuum wavelength of the rest line, in um.
        wave_unit (str): Wavelength unit of the cube, for example 'um'.
        header (astropy.io.fits.Header): Cube header, for the medium (air or vacuum).
        systemic_velocity (float): Systemic velocity in km/s that the map is relative to.

    Returns:
        result (tuple): (velocity, rest, medium). velocity is a 2D numpy.ndarray in km/s. rest is the rest wavelength
        as the cube measures it, in wave_unit. medium is 'air' or 'vacuum'.

    Raises:
        ValueError: if the spectrum was shifted when the map was fitted, the header does not state the medium, the
            spectral axis is not a wavelength, or the systemic velocity is not a finite number greater than -c
    """
    reason = velocity_shift_reason(results)
    if reason is not None:
        raise ValueError(reason)
    rest, medium = cube_rest_wavelength(rest_wavelength, wave_unit, header)
    velocity = wavelength_to_doppler_velocity(results['center'], rest, wave_unit)
    return remove_systemic_velocity(velocity, systemic_velocity), rest, medium


def marker_fields(fit_left: Optional[float], fit_right: Optional[float], peak: Optional[float] = None,
                  noise_left: Optional[float] = None, noise_right: Optional[float] = None) -> dict:
    """
    Give the marker fields of a GaussianFitResult from the markers of a single-line fit.
    The edges of the window and of the noise region can be in any order.

    Args:
        fit_left (float): One edge of the fit window, or None
        fit_right (float): The other edge of the fit window, or None
        peak (float): The peak marker, or None
        noise_left (float): One edge of the noise region, or None
        noise_right (float): The other edge of the noise region, or None

    Returns:
        fields (dict): 'fit_window' (low, high) or None, 'peak_marker' or None, 'noise_window' (low, high)
            or None. A window with a missing edge is None
    """
    def _window(first, second):
        if first is None or second is None:
            return None
        first, second = float(extract_value_from_quantity(first)), float(extract_value_from_quantity(second))
        return (min(first, second), max(first, second))

    return {'fit_window': _window(fit_left, fit_right),
            'peak_marker': None if peak is None else float(extract_value_from_quantity(peak)),
            'noise_window': _window(noise_left, noise_right)}


def fit_gaussian_to_line(x1: float, x2: float,
                         spectrum_x: np.ndarray,
                         spectrum_y: np.ndarray,
                         peak_x: float,
                         noise_min: Optional[float] = None,
                         noise_max: Optional[float] = None,
                         header: Optional[object] = None,
                         wave_unit: Optional[str] = None,
                         continuum: Optional[np.ndarray] = None) -> GaussianFitResult:
    """
    Fit a Gaussian to a spectral line between two selected points.
    The baseline is the fitted continuum if one is given. If not, it is the straight
    line between the flux values at the two window edges.
    The result keeps the markers of the fit (window, peak and noise region), so a Gaussian map can use them.

    Args:
        x1 (float): Left boundary wavelength (scalar or Quantity)
        x2 (float): Right boundary wavelength (scalar or Quantity)
        spectrum_x (array): Full spectrum wavelength array (numpy array or Quantity array)
        spectrum_y (array): Full spectrum flux array
        peak_x (float): Explicit peak wavelength the user selected (scalar or Quantity)
        noise_min (float): Optional left boundary of a line-free noise region
        noise_max (float): Optional right boundary of a line-free noise region
        header (astropy.io.fits.Header): Optional FITS header for unit conversion (reads CDELT1, CDELT2)
        wave_unit (str): Wavelength unit string, used for the area's CGS conversion
        continuum (array): Optional fitted continuum, same length as spectrum_y. When given, it
            is the baseline. A continuum with no value where the flux has data fails the fit

    Returns:
        fit (GaussianFitResult): Fit result; on failure, success is False and message explains why.
            A window with fewer than 5 finite points is a failure
    """
    result = _fit_gaussian_to_line(x1, x2, spectrum_x, spectrum_y, peak_x, noise_min=noise_min,
                                   noise_max=noise_max, header=header, wave_unit=wave_unit,
                                   continuum=continuum)
    for name, value in marker_fields(x1, x2, peak_x, noise_min, noise_max).items():
        setattr(result, name, value)
    return result


def _fit_gaussian_to_line(x1: float, x2: float,
                          spectrum_x: np.ndarray,
                          spectrum_y: np.ndarray,
                          peak_x: float,
                          noise_min: Optional[float] = None,
                          noise_max: Optional[float] = None,
                          header: Optional[object] = None,
                          wave_unit: Optional[str] = None,
                          continuum: Optional[np.ndarray] = None) -> GaussianFitResult:
    """
    Do the fit of fit_gaussian_to_line. The arguments are the same.

    Args:
        x1 (float): Left boundary wavelength (scalar or Quantity)
        x2 (float): Right boundary wavelength (scalar or Quantity)
        spectrum_x (array): Full spectrum wavelength array (numpy array or Quantity array)
        spectrum_y (array): Full spectrum flux array
        peak_x (float): Explicit peak wavelength the user selected (scalar or Quantity)
        noise_min (float): Optional left boundary of a line-free noise region
        noise_max (float): Optional right boundary of a line-free noise region
        header (astropy.io.fits.Header): Optional FITS header for unit conversion
        wave_unit (str): Wavelength unit string, used for the area's CGS conversion
        continuum (array): Optional fitted continuum, same length as spectrum_y

    Returns:
        fit (GaussianFitResult): Fit result; on failure, success is False and message explains why
    """

    # Extract values from Quantities if needed
    x1 = extract_value_from_quantity(x1)
    x2 = extract_value_from_quantity(x2)
    peak_x = extract_value_from_quantity(peak_x)
    spectrum_x = extract_value_from_quantity(spectrum_x)
    spectrum_y = extract_value_from_quantity(spectrum_y)
    noise_min = extract_value_from_quantity(noise_min)
    noise_max = extract_value_from_quantity(noise_max)
    
    # Boundaries must be given in order.
    if x1 >= x2:
        return _invalid_selection(
            np.array([]), np.array([]),
            f"Error: Left boundary ({x1:.6f}) must be less than the right "
            f"boundary ({x2:.6f}). Re-select the boundaries in order."
        )

    # ========== STEP 1: EXTRACT & BASELINE SUBTRACTION ==========
    # Extract data within selected region [x1, x2]
    mask = (spectrum_x >= x1) & (spectrum_x <= x2)
    x_data = spectrum_x[mask]
    y_data = spectrum_y[mask]
    
    # Validation checks
    if np.count_nonzero(np.isfinite(y_data)) < MIN_FINITE_POINTS:
        return _invalid_selection(
            x_data, y_data,
            f"Error: Not enough finite points in selected region (need at least {MIN_FINITE_POINTS})"
        )

    # Reject peak outside boundaries
    if not (x1 <= peak_x <= x2):
        return _invalid_selection(
            x_data, y_data,
            f"Error: Peak ({peak_x:.6f}) lies outside the fit window "
            f"[{x1:.6f}, {x2:.6f}]. Move the Peak marker inside the "
            f"Left/Right boundaries."
        )

    if continuum is not None:
        # STEP 1a: The fitted continuum is the baseline. Slope and start are read from its
        # first and last valid values in the window.
        continuum = np.asarray(extract_value_from_quantity(continuum), dtype=float)
        if continuum.shape != spectrum_y.shape:
            return _invalid_selection(
                x_data, y_data,
                "Error: The fitted continuum and the spectrum have different lengths. "
                "Fit the continuum again."
            )
        baseline = continuum[mask]
        has_baseline = np.isfinite(baseline)
        if np.any(np.isfinite(y_data) & ~has_baseline) or np.count_nonzero(has_baseline) < 2:
            return _invalid_selection(
                x_data, y_data,
                "Error: The fitted continuum has no value at some wavelengths of the fit window. "
                "Fit the continuum again, or clear it."
            )
        x_base, y_base = x_data[has_baseline], baseline[has_baseline]
        baseline_slope = (y_base[-1] - y_base[0]) / (x_base[-1] - x_base[0])
        baseline_start = y_base[0]
    else:
        # Get boundary flux values for baseline
        y1 = y_data[0]
        y2 = y_data[-1]

        # STEP 1a: Linear baseline (y1 + slope*(x-x1)) isolates the line by
        # removing the continuum.
        baseline = calculate_baseline(x1, y1, x2, y2, x_data, y_data)
        baseline_slope = (y2 - y1) / (x2 - x1) if x2 != x1 else 0
        baseline_start = y1

    # STEP 1b: Subtract baseline to isolate the spectral line
    # y_corrected = y_data - baseline, ready for Gaussian fitting
    y_corrected = y_data - baseline

    # Optional noise region for robust std estimation
    noise_std = None
    if noise_min is not None and noise_max is not None:
        nmin, nmax = (noise_min, noise_max) if noise_min <= noise_max else (noise_max, noise_min)
        noise_mask = (spectrum_x >= nmin) & (spectrum_x <= nmax)
        if np.count_nonzero(noise_mask) >= MIN_NOISE_POINTS:
            noise_std = compute_line_free_noise_std(spectrum_x[noise_mask], spectrum_y[noise_mask])

    std_val_fit = safe_nanstd(y_corrected, fallback=1.0)
    std_val = noise_std if (noise_std is not None and np.isfinite(noise_std)) else std_val_fit
    
    # ========== STEP 2: ESTIMATE INITIAL PARAMETERS ==========
    # Single-pixel mode (METHOD B): estimate amplitude robustly around the user-selected peak.
    center_guess = peak_x
    # Find nearest index to peak
    peak_idx = np.argmin(np.abs(x_data - peak_x))
    # Use window around peak (+/- 4 points) to estimate amplitude robustly
    window_start = max(0, peak_idx - 4)
    window_end = min(len(y_corrected), peak_idx + 5)
    amp_guess = np.nanmax(y_corrected[window_start:window_end])
    # For selected peak: use NARROW sigma based on local window spacing
    # This keeps Gaussian focused on just the selected peak, not spreading into empty space
    if window_end - window_start > 1:
        local_width = x_data[min(window_end-1, len(x_data)-1)] - x_data[window_start]
        sigma_guess = local_width / 2.0  # Half of the local window width
    else:
        sigma_guess = (x2 - x1) / 20.0  # Fallback: very narrow

    # STEP 2b: Validate that a positive peak exists for fitting
    # Check if there's a meaningful peak
    if np.nanmax(y_corrected) <= 0:
        return GaussianFitResult(
            amplitude=0, center=np.mean(x_data), sigma=0, fwhm=0, area=0,
            baseline_slope=baseline_slope, baseline_intercept=baseline_start,
            x_data=x_data, y_data=y_data,
            baseline=baseline, y_corrected=y_corrected,
            y_fit=np.zeros_like(x_data), residuals=y_corrected,
            r_squared=0,
            success=False,
            message="Error: No positive peak found after baseline subtraction"
        )
    
    # ========== STEP 3: DEFINE BOUNDS (CONSTRAINTS) ==========
    # Keeps the fit physical: amplitude in [0, 10x max], center inside the selected range.
    x_range = x2 - x1
    
    # If peak is explicitly selected, keep Gaussian narrow and focused
    if peak_x is not None:
        sigma_lower = 0.0001 * x_range  # Very tight lower bound
        sigma_upper = 0.15 * x_range  # Max 15% of range - much tighter focus on the peak
    else:
        sigma_lower = 0.001 * x_range
        sigma_upper = 2 * x_range  # Default: 2x range for auto-detection
    
    bounds = (
        [0, x1, sigma_lower],  # Lower bounds
        [10 * np.nanmax(y_corrected), x2, sigma_upper]  # Upper bounds
    )
    
    # STEP 3b: Clamp initial guesses to bounds (prevents "x0 is infeasible" error from curve_fit)
    amp_guess = np.clip(amp_guess, bounds[0][0], bounds[1][0])
    center_guess = np.clip(center_guess, bounds[0][1], bounds[1][1])
    sigma_guess = np.clip(sigma_guess, bounds[0][2], bounds[1][2])
    
    # ========== STEP 4: FIT GAUSSIAN WITH ITERATIVE SIGMA CLIPPING ==========
    try:
        # STEP 4a: Iteratively fit the Gaussian and reject outliers (cosmic rays, bad pixels)
        # Returns best-fit parameters [amplitude, center, sigma] and inlier mask
        popt, pcov, converged, inlier_mask = fit_gaussian_with_sigma_clipping(
            x_data, y_corrected,
            p0=[amp_guess, center_guess, sigma_guess],
            bounds=bounds,
            clip_thresh=OUTLIER_CLIP_SIGMA,
            clip_iters=3
        )
        # A failed fit returns the starting guess, which is not a result
        if not converged:
            raise RuntimeError("the solver did not converge")

        amplitude, center, sigma = popt

        # ========== STEP 5: CALCULATE FITTED PARAMETERS & DERIVED QUANTITIES ==========
        # STEP 5a: y_fit = A * exp(-(lambda - mu)**2 / (2*sigma**2)) at all wavelengths
        y_fit = gaussian(x_data, amplitude, center, sigma)
        residuals = y_corrected - y_fit

        # STEP 5b: Calculate derived quantities from fitted parameters
        # FWHM = 2*sqrt(2*ln(2)) * sigma (Full Width at Half Maximum)
        fwhm = gaussian_sigma_to_fwhm * sigma

        # STEP 5c: Calculate integrated area (AUC) - total flux under the Gaussian
        # Area = A * sigma * sqrt(2*pi) [integrated line flux formula]
        area_native = gaussian_area(amplitude, sigma)

        # STEP 5d: Convert area to CGS units (erg/s/cm**2) if FITS header provided with pixel scales
        unit = get_wave_unit(header, wave_unit)
        area_cgs = convert_area_to_cgs(amplitude, sigma, center, header, unit) if header is not None else None
        if area_cgs is not None:
            area = area_cgs
            area_unit = cgs_flux_label()
        else:
            # Conversion unavailable (no header, or flux is not MJy/sr). Reports the
            # cube-unit area, labeled with its real units, instead of assuming MJy/sr.
            area = area_native
            flux_unit = (header.get('BUNIT', 'flux') if header is not None else 'flux')
            area_unit = f"{flux_unit}·{unit.lower() if unit else 'wave'}"
        
        # STEP 5e: Calculate goodness-of-fit metrics (quality indicators)
        # R**2 = 1 - (SS_residuals / SS_total) - measures variance explained by fit
        ss_res = np.sum(residuals**2)
        ss_tot = np.sum((y_corrected - np.mean(y_corrected))**2)
        r_squared = 1 - (ss_res / ss_tot) if ss_tot > 0 else 0

        # Check fit quality
        if r_squared < 0.5:
            message = f"Warning: Poor fit quality (R² = {r_squared:.3f})"
            success = True  # Still succeeded, just warn
        else:
            message = f"Success: Good fit (R² = {r_squared:.3f})"
            success = True

        amp_err, sig_err, area_err = _propagate_area_error(amplitude, sigma, pcov, area, area_native)
        return GaussianFitResult(
            amplitude=amplitude, center=center, sigma=sigma,
            fwhm=fwhm, area=area, area_unit=area_unit, area_native=area_native,
            baseline_slope=baseline_slope, baseline_intercept=baseline_start,
            x_data=x_data, y_data=y_data,
            baseline=baseline, y_corrected=y_corrected,
            y_fit=y_fit, residuals=residuals,
            r_squared=r_squared,
            success=success, message=message,
            amplitude_error=amp_err, sigma_error=sig_err, area_error=area_err,
        )
        
    except Exception as e:
        # Fit failed
        return GaussianFitResult(
            amplitude=0, center=center_guess, sigma=sigma_guess,
            fwhm=0, area=0,
            baseline_slope=baseline_slope, baseline_intercept=baseline_start,
            x_data=x_data, y_data=y_data,
            baseline=baseline, y_corrected=y_corrected,
            y_fit=np.zeros_like(x_data), residuals=y_corrected,
            r_squared=0,
            success=False,
            message=f"Error: Fit failed - {str(e)}"
        )


# Per-pixel outcome codes.
STATUS_NO_DATA = 0
STATUS_UPPER_LIMIT = 1
STATUS_DETECTION = 2


def pixel_fit_status(results: dict, row: int, col: int) -> int:
    """
    Return the STATUS_* code for one pixel of a fit_gaussians_per_pixel result.

    Args:
        results (dict): Output of fit_gaussians_per_pixel
        row (int): Pixel row index
        col (int): Pixel column index

    Returns:
        status (int): One of STATUS_NO_DATA, STATUS_UPPER_LIMIT, STATUS_DETECTION
    """
    if bool(results['is_detection'][row, col]):
        return STATUS_DETECTION
    if bool(results.get('is_upper_limit', np.zeros_like(results['is_detection']))[row, col]):
        return STATUS_UPPER_LIMIT
    return STATUS_NO_DATA


def fit_status_map(results: dict) -> np.ndarray:
    """
    Collapse the per-pixel boolean masks into one categorical STATUS_* map.

    Returned as float (not int) so it survives the GUI's region masking, which NaNs out
    non-boolean maps outside the selected region.

    Args:
        results (dict): Output of fit_gaussians_per_pixel

    Returns:
        status_map (array): Float array of STATUS_* codes, same shape as the input masks
    """
    det = np.asarray(results['is_detection'], dtype=bool)
    upper = np.asarray(results.get('is_upper_limit', np.zeros_like(det)), dtype=bool)

    status = np.full(det.shape, float(STATUS_NO_DATA))
    status[upper] = STATUS_UPPER_LIMIT
    status[det] = STATUS_DETECTION  # last: a detection is never also a limit
    return status


def _center_limits(x_data, global_guess):
    """Return the lowest and highest line center that a pixel fit may use.

    The limits are three average wavelength steps either side of the summed-spectrum
    center, inside the fit window. Without a summed-spectrum fit, they are the window edges.

    Args:
        x_data (numpy.ndarray): Wavelengths of the fit window.
        global_guess (tuple): (amplitude, center, sigma) of the summed-spectrum fit, or None.

    Returns:
        limits (tuple): (lowest, highest) center wavelength, in the unit of x_data.
    """
    x1 = x_data[0]
    x2 = x_data[-1]
    if global_guess is None:
        return x1, x2
    x_space = (x2 - x1) / len(x_data)  # Average wavelength spacing
    center_global = global_guess[1]
    return max(x1, center_global - 3 * x_space), min(x2, center_global + 3 * x_space)


def _upper_limit_sigma(header, unit, global_guess, lambda_0, x1, x2):
    """
    Pick the Gaussian width that every upper limit in a Gaussian map uses.
    MIRI, NIRSpec and MUSE use the width from their spectral resolution R(lambda), at the line center.
    Other instruments have no R(lambda) here, so they use the sigma of the global fit.

    Args:
        header (astropy.io.fits.Header): FITS header that names the instrument, or None
        unit (str): Wavelength unit of the cube, for example 'um'
        global_guess (tuple): (amplitude, center, sigma) of the global fit, or None
        lambda_0 (float): Line wavelength given by the user, or None
        x1 (float): Left edge of the fit window
        x2 (float): Right edge of the fit window

    Returns:
        ul_sigma (float): Gaussian sigma for the upper-limit area, in the wavelength unit of the cube

    Raises:
        ValueError: if the wavelength unit of a MIRI, NIRSpec or MUSE cube is not valid, if the
            NIRSpec grating is not known, or if an instrument without R(lambda) has no global fit
    """
    instrument = detect_instrument_from_header(header) if header is not None else None
    if instrument in ('MIRI', 'NIRSpec', 'MUSE'):
        if global_guess is not None:
            center = float(global_guess[1])
        elif lambda_0 is not None:
            center = float(lambda_0)
        else:
            center = (x1 + x2) / 2
        resolution = resolving_power(center, unit, instrument, header)
        sigma = (center / resolution) / gaussian_sigma_to_fwhm
        print(f"Upper-limit width: R-based sigma = {sigma:.5f} {unit} "
              f"(R = {resolution:.0f} at {center:.4f} {unit}, {instrument}).")
        return sigma

    if global_guess is None:
        raise ValueError(
            "Cannot choose a width for the upper limits: this cube has no spectral resolution "
            "R(lambda) here and the global fit to the summed spectrum failed.")
    sigma = float(global_guess[2])
    print(f"Upper-limit width: global-fit sigma = {sigma:.5f} {unit} "
          f"(no R(lambda) for {instrument or 'an unknown instrument'}).")
    return sigma


def _fit_row_worker(row_idx: int, spectra_row: np.ndarray, spectra_noise_row: Optional[np.ndarray],
                    ctx: dict):
    """
    Fit Gaussian to all pixels in one row (y=const) of the cube.
    Runs in a worker process, so the row's spectra and every setting come in as arguments.

    Args:
        row_idx (int): Row index in the cube's spatial y-axis
        spectra_row (array): Flux in the fit window for this row, shape (n_wave_sel, n_x)
        spectra_noise_row (array): Flux in the noise window for this row, shape (n_noise, n_x), or None
        ctx (dict): Settings shared by every row: 'x_data' (fit-window wavelengths), 'noise_x'
            (noise-window wavelengths or None), 'global_guess' (seed (amp, center, sigma) or None),
            'ul_sigma' (width for every upper limit), 'fac_above_stdres', 'header',
            'unit' (wavelength unit) and 'flux_unit'

    Returns:
        row (tuple): (row_idx, amp_row, ctr_row, fwhm_row, area_row,
            amp_err_row, area_err_row, qual_row, det_row, uplim_row,
            fail_row, residuals_row, cont_row), each a length-n_x array except row_idx
            and residuals_row (shape (n_wave_sel, n_x))
    """
    x_data = ctx['x_data']
    noise_x = ctx['noise_x']
    global_guess = ctx['global_guess']
    ul_sigma = ctx['ul_sigma']
    fac_above_stdres = ctx['fac_above_stdres']
    header = ctx['header']
    unit = ctx['unit']
    flux_unit = ctx['flux_unit']
    x1 = x_data[0]
    x2 = x_data[-1]
    x_range = x2 - x1
    n_wave_sel, n_x = spectra_row.shape
    amp_row = np.full(n_x, np.nan)
    ctr_row = np.full(n_x, np.nan)
    fwhm_row = np.full(n_x, np.nan)
    area_row = np.full(n_x, np.nan)
    amp_err_row = np.full(n_x, np.nan)
    area_err_row = np.full(n_x, np.nan)
    qual_row = np.full(n_x, np.nan)
    det_row = np.zeros(n_x, dtype=bool)  # Detection flag
    uplim_row = np.zeros(n_x, dtype=bool)  # Upper limit flag
    fail_row = np.zeros(n_x, dtype=bool)  # Fit-could-not-be-made flag (subset of uplim_row)
    residuals_row = np.full((n_wave_sel, n_x), np.nan, dtype=np.float32)
    cont_row = np.full(n_x, np.nan)  # Mean of the baseline over the fit window, for every pixel with data

    def _mark_upper_limit(ix, std, center_for_area, fit_failed=False):
        """
        Record a fac_above_stdres-sigma upper limit for pixel ix, NaN-ing the fitted-parameter
        maps. Every non-detection path below uses it, and all of them use the same width (ul_sigma).
        Only the noise, the line center, and whether the fit itself broke differ per call site.

        Args:
            ix (int): Pixel column index within this row
            std (float): Noise standard deviation used to scale the upper-limit amplitude
            center_for_area (float): Line center used for the CGS area conversion
            fit_failed (bool): True if the fit machinery itself never ran/converged

        Returns:
            None
        """
        upper_limit_amplitude = fac_above_stdres * std
        area_native = gaussian_area(upper_limit_amplitude, ul_sigma)
        if header is not None:
            area_cgs = convert_area_to_cgs(upper_limit_amplitude, ul_sigma, center_for_area, header, unit, flux_unit)
            area_row[ix] = area_cgs if area_cgs is not None else area_native
        else:
            area_row[ix] = area_native
        amp_row[ix] = np.nan
        ctr_row[ix] = np.nan
        fwhm_row[ix] = np.nan
        qual_row[ix] = np.nan
        uplim_row[ix] = True
        if fit_failed:
            fail_row[ix] = True

    for ix in range(n_x):
        # ===== PIXEL (row_idx, ix) FITTING START =====
        y_data = spectra_row[:, ix]
        noise_std = None
        if spectra_noise_row is not None and noise_x is not None:
            # Compute robust noise estimate from line-free region (if provided)
            noise_std = compute_line_free_noise_std(noise_x, spectra_noise_row[:, ix])

        # ===== STEP 1: EXTRACT & BASELINE SUBTRACTION =====
        # Get boundary flux values for this pixel's spectrum
        y1 = y_data[0]
        y2 = y_data[-1]
        # STEP 1a: Calculate linear baseline from endpoints
        #NBedit: Added y_data to the calculate_baseline function
        baseline = calculate_baseline(x1, y1, x2, y2, x_data, y_data)
        # STEP 1b: Subtract baseline to isolate the spectral line
        y_corrected = y_data - baseline

        # ===== DATA VALIDATION: Require minimum 5 finite points =====
        # Skip pixels with too many NaNs or masked values (prevents R^2 calculation warnings)
        finite_mask = np.isfinite(y_corrected)
        n_finite = np.count_nonzero(finite_mask)

        if n_finite == 0:
            # Completely outside the FOV (all-NaN spectrum). Leaves every output NaN, with
            # no upper-limit area: the only noise estimate here (safe_nanstd's 1.0 fallback) is artificial.
            continue

        # The continuum of this pixel: the mean of the baseline that the fit subtracts.
        # A pixel with no line has it too.
        cont_row[ix] = np.mean(baseline)

        if n_finite < MIN_FINITE_POINTS:
            # Some data, but not enough for a full fit: assigns an upper limit instead.
            # Uses fallback=None so safe_nanstd can signal "no real estimate" rather than inventing one.
            std_temp = noise_std if (noise_std is not None and np.isfinite(noise_std)) else safe_nanstd(y_data, fallback=None)
            if std_temp is None or not np.isfinite(std_temp):
                # Cannot compute a real noise estimate -- pixel has no usable data,
                # leave every output NaN (treat as outside FOV).
                continue
            # Too few samples to fit at all, not a weak line
            _mark_upper_limit(ix, std_temp, (x1 + x2) / 2, fit_failed=True)
            continue

        # ===== STEP 2: ESTIMATE INITIAL PARAMETERS =====
        # Compute the noise level of this pixel
        std_val_fit = safe_nanstd(y_corrected, fallback=1.0)
        std_val = noise_std if (noise_std is not None and np.isfinite(noise_std)) else std_val_fit

        # STEP 2 Decision: Use METHOD A (global) or B (shape)?
        if global_guess is not None:
            # Use METHOD A: Global fit parameters for all pixels (fastest)
            amp_guess, center_guess, sigma_guess = global_guess
        else:
            # Use METHOD B: shape-based guess from this pixel's own spectrum
            guess = estimate_initial_gaussian_guess(x_data, y_corrected)
            if guess is None:
                # Could not form an initial guess. Only the area (an upper limit) means
                # anything here; a limit amplitude and midpoint center would be invented numbers.
                _mark_upper_limit(ix, std_val, (x1 + x2) / 2, fit_failed=True)
                continue
            amp_guess, center_guess, sigma_guess = guess

        # STEP 2c: Cap the starting sigma at 1% of the window, so weak fits start narrow.
        sigma_guess = min(sigma_guess, 0.01 * x_range)

        # STEP 2d: Validate that a positive peak exists
        # Require positive peak
        if np.nanmax(y_corrected) <= 0:
            # Genuine non-detection, not an estimation failure
            _mark_upper_limit(ix, std_val, (x1 + x2) / 2)
            continue

        # ===== STEP 3: DEFINE BOUNDS ===== sigma_lower stays independent of x_range;
        # center/sigma bounds refine below using the global fit when available.
        sigma_lower = 0
        sigma_upper = 2 * x_range
        center_lower, center_upper = _center_limits(x_data, global_guess)
        if global_guess is not None:
            # Refine bounds based on global fit sigma estimate
            _, center_global, sigma_global = global_guess
            sigma_lower = max(sigma_lower, 0.25 * sigma_global)
            sigma_upper = min(sigma_upper, 4.0 * sigma_global)

        # STEP 3a: local_max <= 0 in this (possibly narrowed) window is the same
        # genuine non-detection STEP 2d already checks, just found later.
        local_mask = (x_data >= center_lower) & (x_data <= center_upper)
        local_max = np.nanmax(y_corrected[local_mask]) if np.any(local_mask) else np.nan
        if not (local_max > 0):
            # Match the center STEP 3b would hand _mark_upper_limit below.
            limit_center = center_global if global_guess is not None else center_guess
            _mark_upper_limit(ix, std_val, limit_center)
            continue

        bounds = (
            [0.5 * local_max, center_lower, sigma_lower],
            [2 * local_max, center_upper, sigma_upper]
        )

        # STEP 3b: Clamp guesses within bounds to avoid curve_fit's
        # "x0 is infeasible" error; refined further below using the global fit.
        amp_guess = np.clip(amp_guess, bounds[0][0], bounds[1][0])
        center_guess = np.clip(center_guess, bounds[0][1], bounds[1][1])
        sigma_guess = np.clip(sigma_guess, bounds[0][2], bounds[1][2])
        if global_guess is not None:
            # Further refine center guess to be near global fit center
            amp_guess = local_max  # Peak in local window
            center_guess = center_global
            sigma_guess = sigma_global

        # ===== STEP 4: FIT GAUSSIAN WITH ITERATIVE SIGMA CLIPPING =====
        try:
            # STEP 4a: Fit the Gaussian and reject bad pixels (2-iteration, fast)
            # Always clip for robust fitting
            popt, pcov, fit_success, inlier_mask = fit_gaussian_with_sigma_clipping(
                x_data, y_corrected,
                p0=[amp_guess, center_guess, sigma_guess],
                bounds=bounds,
                clip_thresh=OUTLIER_CLIP_SIGMA,
                clip_iters=2  # Very fast: 2 iterations is enough, minimal outliers in spectral data
            )

            amplitude, center, sigma = popt

            # ===== STEP 5: CALCULATE FITTED PARAMETERS & DERIVED QUANTITIES =====
            # STEP 5a: y_fit = A * exp(-(lambda - mu)^2 / (2*sigma^2))
            y_fit = gaussian(x_data, amplitude, center, sigma)
            residuals = y_corrected - y_fit

            # STEP 5b: FWHM = 2*sqrt(2*ln(2)) * sigma (standard Gaussian relationship)
            fwhm = gaussian_sigma_to_fwhm * sigma

            # STEP 5c: Area = A * sigma * sqrt(2*pi), the analytical integral of a Gaussian (total flux).
            area_native = gaussian_area(amplitude, sigma)
            # STEP 5d: Convert area to CGS units (erg/s/cm^2) if a FITS header was provided.
            if header is not None:
                area_cgs = convert_area_to_cgs(amplitude, sigma, center, header, unit, flux_unit)
                area = area_cgs if area_cgs is not None else area_native
            else:
                area = area_native

            # STEP 5e: chi2_red uses the independently measured noise (not the
            # residuals' own std, which floors near n/dof -- see gaussian_fitting_cube.rst).
            n_points = len(y_corrected)
            dof = max(1, n_points - 3)
            if std_val is not None and np.isfinite(std_val) and std_val > 0:
                chi_squared_red = np.sum(residuals**2) / (dof * std_val**2)
            else:
                chi_squared_red = np.inf

            # ===== STEP 6: APPLY DETECTION THRESHOLD =====
            # True detection: the fit converged and its amplitude clears the SNR threshold. Nothing
            # else gates it (the lenient 0.5*std path and the residual-scatter check are removed).
            snr_passes_threshold = amplitude >= fac_above_stdres * std_val
            is_detection = fit_success and snr_passes_threshold

            if is_detection:
                # ===== DETECTION: Store full fitted parameters =====
                amp_row[ix] = amplitude
                ctr_row[ix] = center
                fwhm_row[ix] = fwhm
                area_row[ix] = area
                amp_err, _sig_err, area_err = _propagate_area_error(
                    amplitude, sigma, pcov, area, area_native)
                amp_err_row[ix] = amp_err if amp_err is not None else np.nan
                area_err_row[ix] = area_err if area_err is not None else np.nan
                qual_row[ix] = chi_squared_red
                det_row[ix] = True

                # Cache normalized residuals (residual/std) for later analysis
                std_val_for_norm = std_val if (std_val is not None and std_val > 0) else 1.0
                normalized_residuals = residuals / std_val_for_norm
                residuals_row[:, ix] = normalized_residuals.astype(np.float32)
            else:
                # UPPER LIMIT: converged but too weak, or the fit machinery never ran.
                # Upper limit = fac_above_stdres * std * ul_sigma * sqrt(2*pi).
                _mark_upper_limit(ix, std_val, center_guess if 'center_guess' in locals() else (x1 + x2) / 2,
                                 fit_failed=not fit_success)

        except Exception:
            # ===== EXCEPTION: Fitting algorithm failed =====
            fail_row[ix] = True
            _mark_upper_limit(ix, std_val, center_guess if 'center_guess' in locals() else (x1 + x2) / 2)

    return (row_idx, amp_row, ctr_row, fwhm_row, area_row, amp_err_row, area_err_row,
            qual_row, det_row, uplim_row, fail_row, residuals_row, cont_row)



def _fit_summed_spectrum(cube, wave_mask, x_data, x1, x2, x_range, lambda_0_orig, header, unit,
                         flux_unit):
    """
    Fit one Gaussian to the summed spectrum of the cube.
    The result seeds the per-pixel fits.
    The fit window is the one that wave_mask selects.

    Args:
        cube (numpy.ndarray): 3D data cube, shape (n_wavelength, n_y, n_x).
        wave_mask (numpy.ndarray): Boolean mask of the wavelengths in the fit window.
        x_data (numpy.ndarray): Wavelengths in the fit window.
        x1 (float): First wavelength of the fit window.
        x2 (float): Last wavelength of the fit window.
        x_range (float): Width of the fit window, x2 - x1.
        lambda_0_orig (float): Line-list wavelength that seeds the center, or None.
        header (astropy.io.fits.Header): FITS header for unit conversion, or None.
        unit (str): Wavelength unit of x_data.
        flux_unit (str): Flux unit of the cube.

    Returns:
        result (tuple): (global_guess, global_fit_info). global_guess is (amplitude, center, sigma),
            or None if the fit could not run. global_fit_info is the dict stored as 'global_fit' in the
            results of fit_gaussians_per_pixel, or None.
    """
    global_guess = None
    global_fit_info = None
    try:
        # STEP 2 GLOBAL-a: Stack all spatial pixels into one average spectrum
        #NBedit: Using sum instead of mean to preserve total flux for better peak detection
        total_spectrum = np.nansum(cube[wave_mask, :, :], axis=(1, 2))
        finite_mask_total = np.isfinite(total_spectrum) & np.isfinite(x_data)
        if np.count_nonzero(finite_mask_total) >= MIN_FINITE_POINTS:
            x_total = x_data[finite_mask_total]
            y_total = total_spectrum[finite_mask_total]
            # STEP 1 GLOBAL: Extract baseline from total spectrum endpoints
            #NBedit: Added y_total to the calculate_baseline function
            baseline_total = calculate_baseline(x_total[0], y_total[0], x_total[-1], y_total[-1], x_total, y_total)
            # STEP 1 GLOBAL: Subtract baseline from total spectrum
            y_total_corrected = y_total - baseline_total

            # STEP 2 GLOBAL-b: Estimate initial Gaussian parameters from total spectrum (METHOD B)
            # Find peak, center at peak wavelength, estimate sigma from half-width
            amp_guess_tot, center_guess_tot, sigma_guess_tot = estimate_gaussian_params(x_total, y_total_corrected)
            center_source = "total-spectrum"
            # STEP 2 GLOBAL-c: Optionally override center with line-list wavelength (METHOD A variant)
            if lambda_0_orig is not None and x_total[0] <= lambda_0_orig <= x_total[-1]:
                center_guess_tot = lambda_0_orig
                center_source = "line-list"

            # STEP 3 GLOBAL: Define bounds for global fit
            bounds_tot = (
                [0, x1, 0.001 * x_range],
                [10 * np.nanmax(y_total_corrected), x2, 2 * x_range]
            )

            # STEP 3 GLOBAL-b: Clamp guesses to bounds
            amp_guess_tot = np.clip(amp_guess_tot, bounds_tot[0][0], bounds_tot[1][0])
            center_guess_tot = np.clip(center_guess_tot, bounds_tot[0][1], bounds_tot[1][1])
            sigma_guess_tot = np.clip(sigma_guess_tot, bounds_tot[0][2], bounds_tot[1][2])

            # STEP 4 GLOBAL: Fit Gaussian to total spectrum with iterative sigma clipping
            popt_tot, pcov_tot, fit_success_tot, _ = fit_gaussian_with_sigma_clipping(
                x_total, y_total_corrected,
                p0=[amp_guess_tot, center_guess_tot, sigma_guess_tot],
                bounds=bounds_tot,
                clip_thresh=OUTLIER_CLIP_SIGMA,
                clip_iters=2
            )
            # STEP 5 GLOBAL: Extract final global guess for seeding all pixels
            if fit_success_tot:
                global_guess = tuple(popt_tot)
            else:
                global_guess = (amp_guess_tot, center_guess_tot, sigma_guess_tot)

            g_amp, g_center, g_sigma = global_guess
            g_area_native = gaussian_area(g_amp, g_sigma)
            g_area_cgs = convert_area_to_cgs(g_amp, g_sigma, g_center, header, unit, flux_unit) \
                if header is not None else None
            g_area = g_area_cgs if g_area_cgs is not None else g_area_native
            _, _, g_area_error = _propagate_area_error(g_amp, g_sigma, pcov_tot, g_area, g_area_native)
            g_y_fit = gaussian(x_total, g_amp, g_center, g_sigma) + baseline_total
            g_ss_res = np.sum((y_total - g_y_fit) ** 2)
            g_ss_tot = np.sum((y_total - np.mean(y_total)) ** 2)
            g_r_squared = float(1 - g_ss_res / g_ss_tot) if g_ss_tot > 0 else None

            global_fit_info = {
                "amplitude": float(g_amp),  # Cube flux unit, for example MJy/sr. Not CGS-converted
                "center": float(g_center),
                "sigma": float(g_sigma),
                "fwhm": float(gaussian_sigma_to_fwhm * g_sigma),
                "center_source": center_source,
                "success": bool(fit_success_tot),
                # The small stacked spectrum this came from, kept so an
                # export can reconstruct a real Fit view, not just stats.
                "x_data": x_total, "y_data": y_total, "baseline": baseline_total,
                "area": g_area, "area_error": g_area_error, "r_squared": g_r_squared,
            }
    except Exception:
        # Global fit failed - will fall back to per-pixel METHOD B or C
        global_guess = None
        global_fit_info = None
    return global_guess, global_fit_info


def mask_map_results(results, mask):
    """Copy Gaussian map results and empty every map outside a region. The whole cube is
    still fitted. A boolean map gets False there, and every other map gets NaN.

    Args:
        results (dict): Results of fit_gaussians_per_pixel.
        mask (numpy.ndarray): 2D boolean mask of the region.

    Returns:
        masked (dict): The results with the maps masked.
    """
    mask = np.asarray(mask, dtype=bool)
    masked = {}
    for key, value in results.items():
        if isinstance(value, np.ndarray) and value.ndim >= 2 and value.shape[-2:] == mask.shape:
            array = value.copy()
            if np.issubdtype(array.dtype, np.bool_):
                array[..., ~mask] = False
            else:
                array = array.astype(float, copy=False)
                array[..., ~mask] = np.nan
            masked[key] = array
        else:
            masked[key] = value
    return masked


def fit_gaussians_per_pixel(cube: np.ndarray, wavelength: np.ndarray,
                            lam_min: Optional[float] = None,
                            lam_max: Optional[float] = None,
                            n_jobs: Optional[int] = None,
                            fac_above_stdres: float = DEFAULT_DETECTION_SIGMA,
                            noise_min: Optional[float] = None,
                            noise_max: Optional[float] = None,
                            header: Optional[object] = None,
                            wave_unit: Optional[str] = None,
                            flux_unit: Optional[str] = None,
                            lambda_0: Optional[float] = None,
                            progress_callback: Optional[callable] = None,
                            cancel_event: Optional[threading.Event] = None) -> Optional[dict]:
    """
    Fit a Gaussian to each pixel's spectrum in the cube, using the same per-pixel fit as
    fit_gaussian_to_line() but seeded by a global fit to the stacked spectrum first.

    Args:
        cube (array): 3D data cube with shape (n_wavelength, n_y, n_x)
        wavelength (array): 1D wavelength array with length n_wavelength
        lam_min (float): Minimum wavelength for the fit window. Defaults to the full range
        lam_max (float): Maximum wavelength for the fit window. Defaults to the full range
        n_jobs (int): Number of worker processes. Defaults to auto-detect CPUs
        fac_above_stdres (float): Detection threshold in units of noise std (3.0 = 3-sigma)
        noise_min (float): Optional left boundary of a line-free noise region
        noise_max (float): Optional right boundary of a line-free noise region
        header (astropy.io.fits.Header): Optional FITS header for unit conversion (reads CDELT1, CDELT2)
        wave_unit (str): Wavelength unit string
        flux_unit (str): Input flux unit, for example 'MJy/sr' or 'Jy/beam'. Used to check the CGS conversion
        lambda_0 (float): Optional line-list reference wavelength (um) to seed the global 1D fit
        progress_callback (callable): Optional progress_callback(current, total) called after each row
        cancel_event (threading.Event): Checked once per cube row; if set, fitting stops after
            in-flight rows finish and the function returns None instead of a results dict

    Returns:
        results (dict or None): None if cancelled via cancel_event, otherwise 2D parameter maps:
            'amplitude': Peak amplitude map, cube flux unit (not CGS-converted)
            'continuum': Continuum map, cube flux unit. Each pixel is the mean, over the fit window,
                of the baseline that the fit subtracted. A pixel with data has a value, also when it
                has no line. NaN where the pixel has no data
            'center': Center wavelength map
            'fwhm': FWHM map (2*sqrt(2*ln(2)) * sigma)
            'area': Integrated area map, in erg/s/cm**2 if header is given, else cube units
            'amplitude_error': Amplitude uncertainty map, from curve_fit's covariance
            'area_error': Area uncertainty map (_propagate_area_error, NaN where undetected)
            'chi2': Reduced chi-squared (chi2_red) fit quality map
            'is_detection': Boolean mask of true detections (amplitude > fac_above_stdres * noise)
            'is_upper_limit': Boolean mask of upper limits (failed the detection threshold)
            'fit_failed': Subset of 'is_upper_limit' whose limit came from a fit that never ran
                (too few finite samples, or parameter estimation/fit raised), not one that
                converged on something too weak
            'residuals_cube': Normalized (residual / std) residuals, cached during fitting
            'fac_above_stdres': The detection threshold that was used
            'wavelength_unit': Unit string, from the Quantity if wavelength was one, else wave_unit
            'center_limits': (lowest, highest) line center a pixel fit may use, in the wavelength
                unit. A center at either end is stuck at the limit, not freely measured
            'fit_window': (low, high) wavelengths of the fit window, in the wavelength unit
            'fit_window_first_channel': index of the first channel of the fit window in the spectral axis
                of the cube. The residual cube file uses it for its wavelength axis
            'global_fit': dict with the global 1D fit used to seed initial guesses
                (also carries area/area_error/r_squared and the x_data/y_data/
                baseline it was fit from, for the Area (AUC) export), or None
    """
    # ========== PER-PIXEL GAUSSIAN FITTING SETUP ==========
    # Get cube dimensions
    n_wave, n_y, n_x = cube.shape

    # Get wavelength unit
    unit = get_wave_unit(header, wave_unit)
    
    # Extract values from Quantity if needed (handle both raw arrays and Quantities)
    wavelength_values = extract_value_from_quantity(wavelength)
    lam_min_orig = extract_value_from_quantity(lam_min)
    lam_max_orig = extract_value_from_quantity(lam_max)
    noise_min_orig = extract_value_from_quantity(noise_min)
    noise_max_orig = extract_value_from_quantity(noise_max)
    lambda_0_orig = extract_value_from_quantity(lambda_0)
    
    # Set wavelength range
    if lam_min_orig is None:
        lam_min_orig = wavelength_values[0]
    if lam_max_orig is None:
        lam_max_orig = wavelength_values[-1]
    
    # Ensure lam_min < lam_max
    if lam_min_orig > lam_max_orig:
        lam_min_orig, lam_max_orig = lam_max_orig, lam_min_orig
    
    # Create wavelength mask
    wave_mask = (wavelength_values >= lam_min_orig) & (wavelength_values <= lam_max_orig)
    x_data = wavelength_values[wave_mask]
    
    if len(x_data) < MIN_FINITE_POINTS:
        raise ValueError(f"Not enough wavelength points in range [{lam_min}, {lam_max}] (need at least {MIN_FINITE_POINTS})")
    
    # Initialize output maps
    amplitude_map = np.full((n_y, n_x), np.nan)
    center_map = np.full((n_y, n_x), np.nan)
    fwhm_map = np.full((n_y, n_x), np.nan)
    area_map = np.full((n_y, n_x), np.nan)
    amplitude_error_map = np.full((n_y, n_x), np.nan)
    area_error_map = np.full((n_y, n_x), np.nan)
    chi2_map = np.full((n_y, n_x), np.nan)
    is_detection_map = np.zeros((n_y, n_x), dtype=bool)  # True if SNR threshold passed
    is_upper_limit_map = np.zeros((n_y, n_x), dtype=bool)  # True if upper limit computed
    fit_failed_map = np.zeros((n_y, n_x), dtype=bool)  # True if the fit could not be attempted/converged
    continuum_map = np.full((n_y, n_x), np.nan)

    # Optional noise region mask for robust std estimation
    noise_wave_mask = None
    noise_x = None
    if noise_min_orig is not None and noise_max_orig is not None:
        nmin, nmax = (noise_min_orig, noise_max_orig) if noise_min_orig <= noise_max_orig else (noise_max_orig, noise_min_orig)
        noise_wave_mask = (wavelength_values >= nmin) & (wavelength_values <= nmax)
        if np.count_nonzero(noise_wave_mask) < MIN_NOISE_POINTS:
            noise_wave_mask = None
        else:
            noise_x = wavelength_values[noise_wave_mask]

    # Initialize residuals cube (for caching during fitting)
    n_wave_sel = np.sum(wave_mask)
    residuals_cube = np.full((n_wave_sel, n_y, n_x), np.nan, dtype=np.float32)
    
    # Get boundary wavelengths
    x1 = x_data[0]
    x2 = x_data[-1]
    x_range = x2 - x1

    # ========== STEP 2 GLOBAL: METHOD A - Global 1D Fit (seed all pixels) ==========
    # Fits the stacked spectrum once to seed every pixel with consistent starting parameters.
    global_guess, global_fit_info = _fit_summed_spectrum(
        cube, wave_mask, x_data, x1, x2, x_range, lambda_0_orig, header, unit, flux_unit)
    # Progress tracking
    total_pixels = n_y * n_x
    completed = 0
    
    print(f"Fitting Gaussians to {total_pixels} pixels in wavelength range [{lam_min:.4f}, {lam_max:.4f}]")
    
    # One width for every upper limit, chosen once here so no pixel has its own guess.
    ul_sigma = _upper_limit_sigma(header, unit, global_guess, lambda_0_orig, x1, x2)
    center_limits = tuple(float(c) for c in _center_limits(x_data, global_guess))

    # ========== MAIN PER-PIXEL FITTING LOOP ==========
    # Everything a row needs besides its own spectra, as one picklable dict for the workers.
    ctx = {
        'x_data': x_data, 'noise_x': noise_x, 'global_guess': global_guess, 'ul_sigma': ul_sigma,
        'fac_above_stdres': fac_above_stdres, 'header': header, 'unit': unit, 'flux_unit': flux_unit,
    }

    def _row_inputs(row_idx: int):
        """
        Read one row's fit-window and noise-window spectra out of the cube.

        Args:
            row_idx (int): Row index in the cube's spatial y-axis

        Returns:
            inputs (tuple): The arguments _fit_row_worker takes for this row
        """
        spectra_row = cube[wave_mask, row_idx, :]  # shape: (n_wave_sel, n_x)
        spectra_noise_row = cube[noise_wave_mask, row_idx, :] if noise_wave_mask is not None else None
        return row_idx, spectra_row, spectra_noise_row, ctx

    # Determine workers. None uses the CPU cores (at most 8). The memory cap runs
    # also when a caller passes its own n_jobs.
    n_jobs = safe_worker_count(n_jobs)

    cancelled = False

    if n_jobs <= 1:
        # Serial path
        for iy in range(n_y):
            if cancel_event is not None and cancel_event.is_set():
                cancelled = True
                break
            (_, amp_row, ctr_row, f_row, a_row, ae_row, aee_row, q_row,
             d_row, u_row, fl_row, res_row, c_row) = _fit_row_worker(*_row_inputs(iy))
            amplitude_map[iy, :] = amp_row
            center_map[iy, :] = ctr_row
            fwhm_map[iy, :] = f_row
            area_map[iy, :] = a_row
            amplitude_error_map[iy, :] = ae_row
            area_error_map[iy, :] = aee_row
            chi2_map[iy, :] = q_row
            is_detection_map[iy, :] = d_row
            is_upper_limit_map[iy, :] = u_row
            fit_failed_map[iy, :] = fl_row
            residuals_cube[:, iy, :] = res_row
            continuum_map[iy, :] = c_row

            # Progress per row. The callback fires every row, so a GUI progress bar moves.
            # The console print stays throttled to every 5th row, so a large cube does not flood the terminal.
            completed += n_x
            if progress_callback:
                progress_callback(completed, total_pixels)
            if completed % (n_x * 5) == 0:
                print(f"  Progress: {completed}/{total_pixels} pixels ({100*completed/total_pixels:.1f}%)")
    else:
        # Rows run in separate processes. The per-pixel work is mostly Python code, so
        # threads share one GIL and measured slower than a single thread.
        print(f"Using {n_jobs} worker processes ({total_pixels:,} pixels)")

        # A few rows in flight at a time, so a large cube is never copied out all at once.
        max_in_flight = 2 * n_jobs
        with ProcessPoolExecutor(max_workers=n_jobs, mp_context=multiprocessing.get_context("spawn")) as ex:
            pending = set()
            next_row = 0
            while (next_row < n_y or pending) and not cancelled:
                while next_row < n_y and len(pending) < max_in_flight:
                    pending.add(ex.submit(_fit_row_worker, *_row_inputs(next_row)))
                    next_row += 1
                done, pending = wait(pending, return_when=FIRST_COMPLETED)
                for fut in done:
                    (row_idx, amp_row, ctr_row, f_row, a_row, ae_row, aee_row, q_row,
                     d_row, u_row, fl_row, res_row, c_row) = fut.result()
                    amplitude_map[row_idx, :] = amp_row
                    center_map[row_idx, :] = ctr_row
                    fwhm_map[row_idx, :] = f_row
                    area_map[row_idx, :] = a_row
                    amplitude_error_map[row_idx, :] = ae_row
                    area_error_map[row_idx, :] = aee_row
                    chi2_map[row_idx, :] = q_row
                    is_detection_map[row_idx, :] = d_row
                    is_upper_limit_map[row_idx, :] = u_row
                    fit_failed_map[row_idx, :] = fl_row
                    residuals_cube[:, row_idx, :] = res_row
                    continuum_map[row_idx, :] = c_row

                    # See the serial path: callback every row, console every 5th row.
                    completed += n_x
                    if progress_callback:
                        progress_callback(completed, total_pixels)
                    if completed % (n_x * 5) == 0:
                        print(f"  Progress: {completed}/{total_pixels} pixels ({100*completed/total_pixels:.1f}%)")

                if cancel_event is not None and cancel_event.is_set():
                    cancelled = True
                    # Drops rows that have not started yet. The pool's own __exit__ still waits
                    # for in-flight rows to finish, so a few rows complete after this point.
                    for f in pending:
                        f.cancel()

    if cancelled:
        print(f"Fitting cancelled: {completed}/{total_pixels} pixels completed before stopping")
        return None

    # Final summary
    n_detections = np.sum(is_detection_map)
    n_upper_limits = np.sum(is_upper_limit_map)
    n_failed = np.sum(fit_failed_map)
    print(f"Fitting complete: {total_pixels} pixels")
    print(f"  Detections: {n_detections} ({100*n_detections/total_pixels:.1f}%)")
    print(f"  Upper limits: {n_upper_limits} ({100*n_upper_limits/total_pixels:.1f}%)")
    print(f"    of which the fit itself failed: {n_failed} ({100*n_failed/total_pixels:.1f}%)")

    return {
        'amplitude': amplitude_map,  # Cube flux unit, for example MJy/sr. Not CGS-converted
        'continuum': continuum_map,  # Mean of the subtracted baseline over the fit window, cube flux unit
        'center': center_map,
        'fwhm': fwhm_map,
        'area': area_map,
        'amplitude_error': amplitude_error_map,
        'area_error': area_error_map,  # Pascucci's formula -- see _propagate_area_error
        'chi2': chi2_map,  # Reduced chi-squared
        'is_detection': is_detection_map,  # True detections (passed SNR threshold)
        'is_upper_limit': is_upper_limit_map,  # Upper limits (failed detection)
        'fit_failed': fit_failed_map,  # Subset of is_upper_limit: the fit itself never ran/converged
        'residuals_cube': residuals_cube,  # Cached residuals computed during fitting
        'fac_above_stdres': fac_above_stdres,  # Detection threshold used
        # Prefer the Quantity's own unit, then the wave_unit argument the caller passed.
        # Reporting 'unknown' while wave_unit was supplied is just dropping information.
        'wavelength_unit': (wavelength.unit.to_string() if isinstance(wavelength, Quantity)
                            else (wave_unit or 'unknown')),
        'global_fit': global_fit_info,  # Global 1D fit used for initial guesses
        'center_limits': center_limits,  # Lowest and highest center a pixel fit may use
        'fit_window': (float(lam_min_orig), float(lam_max_orig)),  # The fit window, low to high, for the plots
        # Index of the first channel of the fit window in the spectral axis of the cube, for the residual cube file
        'fit_window_first_channel': int(np.flatnonzero(wave_mask)[0]),
    }