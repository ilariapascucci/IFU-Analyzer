"""
Flux Extraction Module

Fits multiple target lines and contaminating lines simultaneously from IFU spectra,
extracting and summing the total flux to create integrated flux maps.
"""

import inspect
import re
import sys
import numpy as np
import pandas as pd
import time
import warnings
from threading import Lock
from scipy.optimize import curve_fit
from concurrent.futures import CancelledError, ThreadPoolExecutor, as_completed

# RANSAC for continuum fitting (from Pascucci)
from sklearn.preprocessing import PolynomialFeatures
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import RANSACRegressor

# Suppress specific warnings
warnings.filterwarnings('ignore', category=RuntimeWarning, message='.*All-NaN slice encountered.*')
warnings.filterwarnings('ignore', category=FutureWarning, message='.*DataFrame concatenation with empty or all-NA entries.*')

from scipy.ndimage import median_filter
from scipy.signal import find_peaks
from scipy.interpolate import UnivariateSpline

# REUSE: Import helper functions from gaussian_fitter
from .gaussian_fitter import (
    compute_line_free_noise_std, compute_mad_noise_std, gaussian_flux_upper_limit,
    GaussianFitResult, gaussian, fitted_baseline_curve, DEFAULT_DETECTION_SIGMA,
)
from astropy.stats import gaussian_sigma_to_fwhm, mad_std
from .utils import default_worker_count, resolving_power
from .spectrum_file import normalize_wave_unit
from .unit_converter import (
    integrated_flux_to_cgs, get_wave_unit, _resolve_flux_unit, convert_area_to_cgs, gaussian_area,
    extract_units, extract_value_from_quantity, cgs_flux_label, CGS_FLUX_NAME,
)

# fit_glines' actual curve_fit bounds on fitted sigma, x instrumental sigma.
SIGMA_BOUND_LOWER_MULTIPLIER = 0.5
SIGMA_BOUND_UPPER_MULTIPLIER = 2.0

# Systematic flux-calibration floor (Pascucci, told directly for the rot-diagram case;
# applied uniformly here so every consumer of area_error gets the same number).
SYSTEMATIC_FLUX_ERROR_FRACTION = 0.05

# Display/diagnostic-only reduced constant (does not affect curve_fit)
DISPLAY_CROP_SIGMA_MULTIPLIER = 3.0

# A line whose area_error exceeds this fraction of its own area is flagged unreliable
# (near-singular covariance, usually two lines blended under 1 instrumental sigma apart).
AREA_ERROR_SANITY_RATIO = 1.0

# Derived from the bounds above (center +/-1sigma, fitted sigma <= SIGMA_BOUND_UPPER_MULTIPLIER):
# 3*(2x instrumental sigma) + 1sigma center shift = 7sigma is as far as real flux can land.
DEFAULT_SIGMA_MULTIPLIER = 7.0

# ================== Continuum Masks ==================

# The fewest points that must stay outside the masked ranges, so that the continuum can be fitted.
MIN_UNMASKED_POINTS = 10


def merge_mask_ranges(mask_ranges):
    """Check the masked wavelength ranges, and join the ranges that overlap or touch.
    Each range is a pair (low, high) in the wavelength unit of the spectrum.
    The result is sorted by wavelength.

    Args:
        mask_ranges (list): (low, high) pairs. The two numbers of a pair can be in any order.

    Returns:
        merged (list): Sorted (low, high) tuples of float that do not overlap. Empty if mask_ranges is None or empty.

    Raises:
        ValueError: if a range is not a pair of two finite numbers, or if its two numbers are equal.
    """
    pairs = []
    for item in (mask_ranges if mask_ranges is not None else []):
        try:
            low, high = (float(value) for value in item)
        except (TypeError, ValueError):
            raise ValueError(f"A masked range must be a pair of two numbers (low, high). Got: {item!r}")
        if not (np.isfinite(low) and np.isfinite(high)):
            raise ValueError(f"A masked range must have finite numbers. Got: {item!r}")
        if low == high:
            raise ValueError(f"A masked range must have a width. The two numbers are equal in: {item!r}")
        pairs.append((min(low, high), max(low, high)))
    merged = []
    for low, high in sorted(pairs):
        if merged and low <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], high))
        else:
            merged.append((low, high))
    return merged


def masked_points(wavelength, mask_ranges):
    """Find the points of a wavelength array that are inside the masked ranges.
    The two ends of a range are inside the range.

    Args:
        wavelength (numpy.ndarray): Wavelength array
        mask_ranges (list): (low, high) pairs in the unit of the wavelength array, or None

    Returns:
        masked (numpy.ndarray): Boolean array of the same length as wavelength. True where a point is masked.

    Raises:
        ValueError: if a range is not valid (see merge_mask_ranges)
    """
    wavelength = np.asarray(wavelength, dtype=float)
    masked = np.zeros(wavelength.shape, dtype=bool)
    for low, high in merge_mask_ranges(mask_ranges):
        masked |= (wavelength >= low) & (wavelength <= high)
    return masked


def mask_file_lines(mask_ranges, wave_unit, shift_factor):
    """Write the lines of a masks file. The file is tab-separated text with one (low, high) pair on each line.
    Each number is written so that it reads back exactly.

    Args:
        mask_ranges (list): (low, high) pairs on the wavelength axis of the spectrum
        wave_unit (str): Wavelength unit of the pairs
        shift_factor (float): Doppler shift factor of the wavelength axis. It is 1.0 if the axis is not shifted.

    Returns:
        lines (list): The lines of the file, as str with no line break at the end

    Raises:
        ValueError: if a masked range is not valid
    """
    lines = ["# IFU Analyzer continuum masks, format 1",
             f"# Wavelength unit: {wave_unit or 'Unknown'}",
             f"# Wavelength shift factor: {shift_factor:.12g}",
             "# Columns: low, high"]
    lines.extend(f"{low!r}\t{high!r}" for low, high in merge_mask_ranges(mask_ranges))
    return lines


def read_mask_file(path):
    """Read a masks file that mask_file_lines wrote. A comma or a space can also separate the two numbers.

    Args:
        path (str): Path of the masks file

    Returns:
        result (tuple): (mask_ranges, wave_unit, shift_factor). mask_ranges is a sorted list of (low, high) tuples
            of float. wave_unit (str) and shift_factor (float) are None if the file does not give them.

    Raises:
        OSError: if the file cannot be opened
        ValueError: if a line is not a pair of numbers, a range is not valid, or the file has no range
    """
    pairs = []
    wave_unit = None
    shift_factor = None
    with open(path, "r") as f:
        for number, line in enumerate(f, start=1):
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                key, _, value = line.lstrip("#").partition(":")
                if key.strip().lower() == "wavelength unit" and value.strip().lower() not in ("", "unknown"):
                    wave_unit = value.strip()
                elif key.strip().lower() == "wavelength shift factor":
                    try:
                        shift_factor = float(value.split()[0])
                    except (ValueError, IndexError):
                        raise ValueError(f"Line {number}: the wavelength shift factor is not a number.")
                continue
            cells = [cell for cell in re.split(r"[,\s]+", line) if cell]
            try:
                low, high = (float(cell) for cell in cells)
            except ValueError:
                raise ValueError(f"Line {number} is not a pair of two numbers (low, high): {line}")
            pairs.append((low, high))
    if not pairs:
        raise ValueError("The file has no masked range.")
    if shift_factor is not None and not (np.isfinite(shift_factor) and shift_factor > 0):
        raise ValueError("The wavelength shift factor must be a positive number.")
    return merge_mask_ranges(pairs), wave_unit, shift_factor


def move_masks_to_axis(mask_ranges, file_unit, file_shift, wave_unit, shift_factor=1.0):
    """
    Move masked ranges that a file gives onto another wavelength axis.
    The unit can be another unit of length. The Doppler shift can be different.
    A unit or a shift that the file does not give is taken to be the same as the axis.

    Args:
        mask_ranges (list): (low, high) pairs on the axis of the file
        file_unit (str): Wavelength unit of the file, or None if the file does not give it
        file_shift (float): Doppler shift factor of the file, or None if the file does not give it
        wave_unit (str): Wavelength unit of the new axis
        shift_factor (float): Doppler shift factor of the new axis. It is 1.0 if the axis is not shifted.

    Returns:
        moved (list): (low, high) tuples of float on the new axis

    Raises:
        ValueError: if a unit is not a unit of length that this program uses, or if the unit
            of the file is not the same kind of unit as the unit of the axis
    """
    factor = 1.0
    if file_unit is not None:
        file_name, file_factor = normalize_wave_unit(file_unit)
        name, factor_now = normalize_wave_unit(wave_unit)
        if file_name != name:
            raise ValueError(f"The masks are in {file_unit}, but the spectrum is in {wave_unit}.")
        factor = file_factor / factor_now
    if file_shift is not None:
        factor *= shift_factor / file_shift
    return [(float(low) * factor, float(high) * factor) for low, high in mask_ranges]


# ================== Unit Utilities ==================

def fit_auto_continuum(wavelength, flux, window_size=51, sigma_threshold=2.0,
                                peak_width=1, peak_distance=3, peak_exclusion=3,
                                iterations=2, smoothing_factor=5, mask_ranges=None):
    """
    Fit continuum using peak detection and median filter method: finds emission peaks,
    excludes them, and fits a smooth continuum through the rest via median filtering and
    spline smoothing. Same method used by the GUI's Automatic Continuum button.
    The spline smoothing follows the noise of the spectrum, so the continuum has the same shape
    in any flux unit (for example MJy/sr or Jy).

    Args:
        wavelength (array): Wavelength array
        flux (array): Flux array
        window_size (int): Size of median filter window (must be odd)
        sigma_threshold (float): Prominence threshold for peak detection, in units of sigma
        peak_width (int): Minimum width of peaks in pixels
        peak_distance (int): Minimum distance between peaks in pixels
        peak_exclusion (int): Number of pixels to exclude on each side of a peak
        iterations (int): Number of iterative sigma clipping iterations
        smoothing_factor (float): Spline smoothing divisor. The spline may differ from the median-filtered
            continuum by a total squared residual of N * noise**2 / smoothing_factor, where N is the number of
            points outside the masked ranges and noise is the robust noise of the spectrum. A higher value
            follows the data more closely.
        mask_ranges (list): (low, high) wavelength pairs, in the unit of wavelength, or None. The points in
            these ranges are not used to fit the continuum. The continuum crosses a masked range as a smooth
            curve between its two sides, so it is not measured data there.

    Returns:
        continuum (array): Fitted continuum matching wavelength, or all-NaN if fitting fails

    Raises:
        ValueError: if a masked range is not valid, or if fewer than 10 finite points are outside the masked ranges
    """
    wavelength = np.asarray(wavelength)
    # The masks are checked here, outside the try block, so a wrong mask reaches the caller. It is not an all-NaN result.
    user_masked = masked_points(wavelength, mask_ranges)
    if user_masked.any():
        finite = np.isfinite(wavelength) & np.isfinite(flux)
        n_left = int(np.sum(finite & ~user_masked))
        # A spectrum with too few finite points is not the fault of the masks. It gives an all-NaN result, as without masks.
        if np.sum(finite) >= MIN_UNMASKED_POINTS and n_left < MIN_UNMASKED_POINTS:
            raise ValueError(
                f"The masked ranges leave {n_left} points to fit the continuum. At least {MIN_UNMASKED_POINTS} are needed.")
    try:
        # Remove NaN and infinite values
        mask = np.isfinite(wavelength) & np.isfinite(flux)
        wavelength_clean = wavelength[mask]
        flux_clean = flux[mask]
        user_masked_clean = user_masked[mask]

        if len(wavelength_clean) < MIN_UNMASKED_POINTS:
            return np.full_like(wavelength, np.nan)

        # STEP 1: Initial median filter to smooth noise
        flux_smoothed = median_filter(flux_clean, size=window_size, mode='reflect')

        # STEP 2: Find peaks (emission lines) in the spectrum
        # The masked points are not in the spread of the spectrum, so a masked dip does not raise the threshold.
        peaks, properties = find_peaks(
            flux_clean,
            prominence=np.std(flux_clean[~user_masked_clean]) * sigma_threshold,
            width=peak_width,
            distance=peak_distance
        )

        # STEP 3: Create mask to exclude peaks and surrounding region
        exclude_mask = user_masked_clean.copy()
        for peak_idx in peaks:
            left_edge = max(0, peak_idx - peak_exclusion)
            right_edge = min(len(flux_clean), peak_idx + peak_exclusion + 1)
            exclude_mask[left_edge:right_edge] = True

        # STEP 4: Fit continuum using only non-peak regions
        good_indices = np.where(~exclude_mask)[0]
        if len(good_indices) < MIN_UNMASKED_POINTS:
            # Fallback if too many peaks excluded. The masked ranges of the user stay.
            exclude_mask = user_masked_clean.copy()
        
        # Apply median filter to good (non-peak) regions
        flux_good = flux_clean.copy()
        flux_good[exclude_mask] = np.nan
        
        # Interpolate over NaN (peak) regions
        if np.any(exclude_mask):
            flux_good[exclude_mask] = np.interp(
                wavelength_clean[exclude_mask],
                wavelength_clean[~exclude_mask],
                flux_clean[~exclude_mask]
            )
        
        # Apply median filter to the interpolated data
        continuum = median_filter(flux_good, size=window_size, mode='reflect')
        
        # STEP 5: Iterative sigma clipping for fine-tuning
        for iteration in range(iterations):
            residuals = flux_clean - continuum
            sigma = np.std(residuals[~exclude_mask])
            
            # Only clip points ABOVE continuum (emission) that weren't already excluded
            outliers = (residuals > 2.0 * sigma) & (~exclude_mask)
            
            if np.sum(outliers) == 0:
                break  # No more outliers found
            
            # Update mask
            exclude_mask |= outliers
            
            # Re-interpolate and filter
            flux_good = flux_clean.copy()
            flux_good[exclude_mask] = np.interp(
                wavelength_clean[exclude_mask],
                wavelength_clean[~exclude_mask],
                flux_clean[~exclude_mask]
            )
            continuum = median_filter(flux_good, size=window_size, mode='reflect')
        
        # STEP 6: Final smoothing with spline
        # The spline s is a sum of squared residuals, so it must scale with the noise of the data.
        # Then the smoothing is the same in every flux unit.
        noise = mad_std((flux_clean - flux_smoothed)[~user_masked_clean])
        noise = float(noise) if np.isfinite(noise) else 0.0
        try:
            spline = UnivariateSpline(
                wavelength_clean[~exclude_mask],
                continuum[~exclude_mask],
                s=int(np.sum(~user_masked_clean)) * noise ** 2 / smoothing_factor,
                k=3
            )
            # The spline only knows the unmasked points. Masked samples before the first or after
            # the last one get its edge value, because a cubic spline extrapolates far off the data.
            fitted_wavelength = wavelength_clean[~exclude_mask]
            continuum_smooth = spline(np.clip(wavelength_clean, fitted_wavelength[0], fitted_wavelength[-1]))
        except Exception:
            continuum_smooth = continuum
        
        # Create full continuum array matching original wavelength
        continuum_values = np.full_like(wavelength, np.nan)
        continuum_values[mask] = continuum_smooth
        
        return continuum_values
        
    except Exception as e:
        # Return NaN array if anything fails
        return np.full_like(wavelength, np.nan)


# ================== Continuum Record (header lines of saved files) ==================
# The GUI and the API write these lines into the header of a Save Spectrum file and a Save Fit file.
# They say which continuum the file used.

# The settings of the automatic continuum, in the order that the parameter window shows them.
AUTO_PARAMETERS = ("window_size", "sigma_threshold", "peak_width", "peak_distance",
                   "peak_exclusion", "iterations", "smoothing_factor", "mask_ranges")

NONE_LINES = ["Continuum: none"]
UNKNOWN_LINES = ["Continuum: unknown (the settings were not recorded)"]
CALLER_LINES = ["Continuum: supplied by the caller (the settings are not recorded)"]


def default_auto_parameters():
    """Give the settings that fit_auto_continuum uses when no setting is given.

    Args:
        None

    Returns:
        params (dict): The name and the default value of each setting in AUTO_PARAMETERS
    """
    signature = inspect.signature(fit_auto_continuum).parameters
    return {name: signature[name].default for name in AUTO_PARAMETERS}


def automatic_lines(params=None, default=False):
    """Write the line for an automatic continuum.

    Args:
        params (dict): The settings that were used, with the names in AUTO_PARAMETERS. None gives the defaults.
        default (bool): True if the defaults were used because no setting was given

    Returns:
        lines (list): One line of text, without "#". The masked ranges are written as (low, high) pairs in the
            wavelength unit of the spectrum, or as None if there are none.

    Raises:
        ValueError: if a masked range is not valid
    """
    values = default_auto_parameters()
    values.update(params or {})
    values["mask_ranges"] = merge_mask_ranges(values["mask_ranges"]) or None
    text = ", ".join(f"{name}={values[name]}" for name in AUTO_PARAMETERS)
    return [f"Continuum: automatic{', default settings' if default else ''} ({text})"]


def mask_ranges_from_lines(comments):
    """Read the masked ranges out of the header lines of a saved file. The line is the one that
    automatic_lines wrote. A file with no automatic continuum line, or with no masked range, gives an empty list.

    Args:
        comments (list): The comment lines of the file, each with its "#" at the start

    Returns:
        mask_ranges (list): Sorted (low, high) tuples of float, in the wavelength unit of the file

    Raises:
        ValueError: if the line has masked ranges that cannot be read as pairs of numbers
    """
    for line in comments:
        if not line.lstrip("#").strip().startswith("Continuum: automatic"):
            continue
        found = re.search(r"mask_ranges=(None|\[[^\]]*\])", line)
        if found is None or found.group(1) == "None":
            return []
        numbers = re.findall(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?", found.group(1))
        if len(numbers) % 2:
            raise ValueError(f"The masked ranges are not pairs of numbers: {found.group(1)}")
        return merge_mask_ranges(list(zip(map(float, numbers[::2]), map(float, numbers[1::2]))))
    return []


def custom_lines(points):
    """Write the lines for a custom continuum. The curve is a natural cubic spline through the points.
    The points are on the wavelength axis of the saved file. Each number is written so that it reads back exactly.

    Args:
        points (list): (wavelength, flux) tuples that the spline goes through

    Returns:
        lines (list): Two lines of text, without "#"
    """
    ordered = sorted((float(x), float(y)) for x, y in points)
    text = "; ".join(f"{repr(x)}, {repr(y)}" for x, y in ordered)
    return [f"Continuum: custom, natural cubic spline through {len(ordered)} points", f"Continuum points: {text}"]


# ================== Gaussian Functions ==================

def many_gaussians_list(xl, a, b, *params):
    """
    Sum of multiple Gaussians plus a linear continuum. This function uses a broadcast, not
    a loop over each point and line, because curve_fit's Jacobian calls this model many
    times per fit. The result is the same; only the method is different.

    Args:
        xl (array): Wavelength values to evaluate at
        a (float): Continuum baseline (a in a + b*x)
        b (float): Continuum slope (b in a + b*x)
        *params (float): Gaussian params, grouped as [amp0, cen0, sig0, amp1, cen1, sig1, ...]

    Returns:
        model (array): Sum of all Gaussians plus continuum, evaluated at xl
    """
    N = 3  # Parameters per Gaussian
    xl = np.asarray(xl)
    params = np.asarray(params)
    min_freq = np.min(xl)
    amps, cens, sigs = params[0::N], params[1::N], params[2::N]
    # A loop over each point and line here used 81% of one chunk's fit time in tests.
    # The broadcast below computes the same (n_points, n_lines) grid without a loop.
    gaussians = amps[np.newaxis, :] * np.exp(
        -0.5 * ((xl[:, np.newaxis] - cens[np.newaxis, :]) / sigs[np.newaxis, :]) ** 2
    )
    return a + b * (xl - min_freq) + gaussians.sum(axis=1)


# ================== Line Detection ==================

def find_lines(xwave, yflux, lines_to_search, contaminating_lines=None, remove_duplicate=False, noise_std=None):
    """
    Identify which spectral lines are detected in a spectrum, and set a starting
    max_amplitude for each one. Finds peaks near each line and compares them to the
    local noise, then removes duplicate lines and avoids contaminating lines.

    Args:
        xwave (array): Wavelength array
        yflux (array): Flux array
        lines_to_search (pd.DataFrame): Columns 'line_wave_um', 'species', others optional
        contaminating_lines (pd.DataFrame): Optional column 'line_wave_um' for lines to avoid
        remove_duplicate (bool): True to remove duplicate detections (keep the strongest per group)
        noise_std (float): Precomputed noise estimate. Pass this to avoid a repeat noise
            calculation for the same (xwave, yflux) pair, for example in
            extract_flux_from_spectrum's two calls. If None, this function computes it.

    Returns:
        lines (pd.DataFrame): Columns line, species, disposition (0/1), max_amplitude, line_flux
    """
    xres = np.nanmean(np.diff(xwave))

    # Estimate noise level for significance testing
    if noise_std is None:
        noise_std = compute_mad_noise_std(yflux)

    # at start all lines are assumed to be non-detections and assigned NAN for max_amplitude
    data = {
        'line': lines_to_search['line_wave_um'],
        'species': lines_to_search['species'],
        'disposition': [0] * len(lines_to_search['line_wave_um']),
        'max_amplitude': [None] * len(lines_to_search['line_wave_um']),
        'line_flux': [None] * len(lines_to_search['line_wave_um'])
    }
    lines_dispositions = pd.DataFrame(data)
    potential_lines = []
    
    for ii in range(len(lines_dispositions['line'])):
        cline = lines_dispositions['line'][ii]  # current line
        idx_cline = np.argmin(np.abs(xwave - cline))  # index of the wave closest to the line
        cwave = xwave[max(0, idx_cline - 2):min(len(xwave), idx_cline + 3)]
        cflux = yflux[max(0, idx_cline - 2):min(len(yflux), idx_cline + 3)]
        
        cflux_min, cflux_max = np.nanmin(cflux), np.nanmax(cflux)
        cflux_idx_max = np.argmax(cflux)
        peak_amplitude = cflux_max - cflux_min
        
        # Check if peak exists, is at right location, and is statistically significant
        if (cflux_max > cflux_min) and (cwave[cflux_idx_max] <= cline + xres) and (cwave[cflux_idx_max] >= cline - xres):
            # The peak must be at least DEFAULT_DETECTION_SIGMA times the noise
            if peak_amplitude > DEFAULT_DETECTION_SIGMA * noise_std:
                if isinstance(contaminating_lines, pd.DataFrame):
                    # Check if peak is away from contaminating lines
                    if all(np.abs(cwave[cflux_idx_max] - iline) > xres for iline in contaminating_lines['line_wave_um']):
                        lines_dispositions.loc[ii, 'disposition'] = 1
                        lines_dispositions.loc[ii, 'max_amplitude'] = peak_amplitude
                        lines_dispositions.loc[ii, 'line_flux'] = yflux[idx_cline]
                        potential_lines.append((ii, yflux[idx_cline]))
                else:
                    # No need to check for contaminating lines
                    lines_dispositions.loc[ii, 'disposition'] = 1
                    lines_dispositions.loc[ii, 'max_amplitude'] = peak_amplitude
                    lines_dispositions.loc[ii, 'line_flux'] = yflux[idx_cline]
                    potential_lines.append((ii, yflux[idx_cline]))

    # Remove duplicates: keep strongest line in each close group
    if remove_duplicate:
        # Step 1: Create groups of lines that are within `2 * xres` of each other
        groups = []
        for i, (idx1, _) in enumerate(potential_lines):
            group = [idx1]
            for j, (idx2, _) in enumerate(potential_lines[i + 1:], start=i + 1):
                if abs(lines_dispositions.loc[idx1, 'line'] - lines_dispositions.loc[idx2, 'line']) <= 2 * xres:
                    group.append(idx2)
                    groups.append(group)
        
         # Step 2 & 3: Find the strongest line in each group and set the disposition of other lines to 0
        for group in groups:
            if len(group) > 1:
                # No species bias here (see the matching comment in extract_flux_from_spectrum).
                # The catalog can hold any molecule, so this code keeps only the strongest line.
                strongest_line_idx = max(group, key=lambda idx: lines_dispositions.loc[idx, 'line_flux'])
                
                # Mark others as not detected
                for idx in group:
                    if idx != strongest_line_idx:
                        lines_dispositions.loc[idx, 'disposition'] = 0
    
    return lines_dispositions


# ================== Continuum Fitting (RANSAC) ==================

def cont_fit_ransac(x, y, pdeg, return_params=False, exclude_wavelength_ranges=None):
    """
    Fit continuum using RANSAC polynomial regression (from Pascucci), robust to outliers.

    Args:
        x (array): Wavelength values
        y (array): Flux values
        pdeg (int): Polynomial degree (1=linear, 2=quadratic, etc.)
        return_params (bool): If True, return polynomial coefficients instead of the continuum
        exclude_wavelength_ranges (list of tuples): Wavelength ranges to exclude from fitting

    Returns:
        result (tuple): (continuum or coefficients, std_residuals)
    """
    # Combine x and y into a single array
    data = np.column_stack((x, y))
    # Remove rows with NaN values for fitting
    valid_data = data[~np.isnan(data).any(axis=1)]
    # Separate the input variables and target variable for fitting
    xfit = valid_data[:, 0]
    yfit = valid_data[:, 1]
    if exclude_wavelength_ranges is not None:
        # Filter data to exclude points within the specified wavelength ranges
        for exclude_range in exclude_wavelength_ranges:
            mask = ~((xfit >= exclude_range[0]) & (xfit <= exclude_range[1]))
            xfit = xfit[mask]
            yfit = yfit[mask]

    # Pipeline: polynomial features + RANSAC. random_state pinned (like
    # gaussian_fitter.py) to keep the continuum and its noise estimate reproducible.
    ransac_pipeline = make_pipeline(
        PolynomialFeatures(degree=pdeg),
        RANSACRegressor(random_state=42)
    )
    # Fit the pipeline on the valid data and calculate the stddev of the residuals
    ransac_pipeline.fit(xfit[:, np.newaxis], yfit)
    std_residuals = np.std(yfit - ransac_pipeline.predict(xfit[:, np.newaxis]))
    # Predict y-values for all x-values (including NaNs)
    yfit_all = ransac_pipeline.predict(x[:, np.newaxis])
    # Replace predicted values corresponding to NaN x-values with NaN
    yfit_all[np.isnan(x)] = np.nan

    if return_params:
        best_fit_params = ransac_pipeline.named_steps['ransacregressor'].estimator_.coef_
        return best_fit_params, std_residuals
    else:
        return yfit_all, std_residuals


# ================== Multi-Gaussian Fitting ====================

# What each issue key means, for the summary that create_flux_map prints.
ISSUE_DESCRIPTIONS = {
    'too_few_points': "line group(s) skipped: not enough finite points to fit",
    'no_noise_estimate': "line group(s) without a noise estimate: no degrees of freedom left",
    'negative_flux': "line group(s) with a negative target flux",
    'not_converged': "line group(s) where the fit did not converge (a 3-sigma upper limit was used)",
    'continuum_nan': "pixel(s) where the continuum fit gave only NaN (the original spectrum was used)",
    'continuum_failed': "pixel(s) where the continuum fit failed (the original spectrum was used)",
}


class IssueCounter:
    """Thread-safe counts of the problems that the per-pixel fits meet.
    A full-cube run would print one line for each problem, so it counts them instead.
    """

    def __init__(self):
        """Make an empty counter.

        Args:
            None

        Returns:
            None
        """
        self._lock = Lock()
        self.counts = {}

    def add(self, key):
        """Count one more problem of one kind.

        Args:
            key (str): Kind of problem, a key of ISSUE_DESCRIPTIONS.

        Returns:
            None
        """
        with self._lock:
            self.counts[key] = self.counts.get(key, 0) + 1


def _report_issue(issue_counts, key, message):
    """Count a problem if a counter is given, or else warn about it.
    A single-spectrum call has few chunks, so each problem gets its own warning.

    Args:
        issue_counts (IssueCounter): Counter of a full-cube run, or None.
        key (str): Kind of problem, a key of ISSUE_DESCRIPTIONS.
        message (str): Text of the warning when there is no counter.

    Returns:
        None
    """
    if issue_counts is None:
        warnings.warn(message)
    else:
        issue_counts.add(key)


def fit_glines(xwave, yflux, list_wboundaries, det_target_lines, detcontaminating_lines, sigma,
                progress_callback=None, flux_unit_label=None, wave_unit_label=None, header=None,
                list_wboundaries_extent=None, half_width_sigma=DEFAULT_SIGMA_MULTIPLIER,
                issue_counts=None):
    """
    Fit simultaneously many Gaussians and the underlying continuum in each wavelength chunk
    (given in list_wboundaries), via curve_fit on many_gaussians_list.

    Args:
        xwave (array): Wavelength array
        yflux (array): Flux array. The continuum is still in it; this function fits the
            continuum and the lines together
        list_wboundaries (array): Flat, sorted chunk boundaries: elements [2*i, 2*i+1] make
            chunk i's own (lo, hi). This array sets which lines belong to which chunk; each
            line belongs to exactly one chunk
        det_target_lines (pd.DataFrame): Detected target lines with 'line'/'disposition'/'max_amplitude',
            plus an optional per-line 'sigma' (falls back to the shared `sigma` if absent)
        detcontaminating_lines (pd.DataFrame): Same columns, for contaminating lines
        sigma (float): Shared fallback Gaussian sigma, used only where a line has no own 'sigma'
        progress_callback (callable): Optional progress_callback(current_chunk, total_chunks),
            called after each chunk finishes (converged or not)
        flux_unit_label (str): Cosmetic unit label, for the debug prints only. Every returned
            value stays in xwave/yflux's own cube units. This function does not convert to CGS
        wave_unit_label (str): Cosmetic wavelength unit label, same debug-print-only role
        header (astropy.io.fits.Header): Optional. Used only for an approximate erg/s/cm**2
            preview next to the cube-unit value in the debug prints. This is not a source of truth
        list_wboundaries_extent (array): Same shape as list_wboundaries, but each chunk can be
            wider (see _merged_wave_boundaries). curve_fit and the plots use this array, so a
            capped chunk never cuts off a member line's own window. If None, uses list_wboundaries
        half_width_sigma (float): Must match the value used to build list_wboundaries. This
            function uses it only to find "borrowed" lines (see below), not to rebuild boundaries
        issue_counts (IssueCounter): Optional. A full-cube run passes one, and this function
            counts each problem chunk in it. With None, each problem gives a warning.

    Returns:
        result (tuple): (sum_target_area, sum_contaminating_area, mean_cont, df_residual,
            df_continuum, per_line_fits, per_contam_fits), all in cube units. per_line_fits
            and per_contam_fits are lists of per-line dicts (amplitude, center, sigma, area,
            x/y/fit data). A caller that needs per-line detail, for example
            fit_hitran_lines_collective, uses them. A caller that needs only the total, for
            example extract_flux_from_spectrum, can ignore them.
    """
    sum_target_area, sum_contaminating_area, mean_cont = 0, 0, 0
    df_residual = pd.DataFrame({
        'wave': xwave,
        'residual': np.zeros(len(xwave))
    })
    df_continuum = pd.DataFrame({
        'wave': xwave,
        'continuum': np.full(len(xwave), np.nan)
    })
    per_line_fits = []
    per_contam_fits = []

    # Every known line. Used below to find lines a chunk must borrow: not owned, but close
    # enough to bias the continuum if left unfit. Built once, then filtered per chunk.
    all_lines_pool = pd.concat([det_target_lines, detcontaminating_lines], ignore_index=True)
    pool_wave = all_lines_pool['line'].astype(float).values
    pool_disp = all_lines_pool['disposition'].values
    pool_sigma = (all_lines_pool['sigma'].astype(float).values if 'sigma' in all_lines_pool.columns
                  else np.full(len(all_lines_pool), sigma))
    pool_nat_lo = pool_wave - half_width_sigma * pool_sigma
    pool_nat_hi = pool_wave + half_width_sigma * pool_sigma

    def _fit_record(cen_i, amp_i, sig_i, cat_wave, amp_err_i, sig_err_i, catalog_sigma_i,
                     a, b, par, min_freq_chunk, x_local, y_local, noise_std_chunk):
        """
        Build one line's per_line_fits/per_contam_fits dict from a joint fit's own params.

        Args:
            cen_i (float): This line's fitted center
            amp_i (float): This line's fitted amplitude
            sig_i (float): This line's fitted sigma
            cat_wave (float): Catalog (rest) wavelength for this line
            amp_err_i (float): This line's amplitude uncertainty
            sig_err_i (float): This line's sigma uncertainty
            catalog_sigma_i (float): The fixed instrumental sigma this line was given
            a (float): Joint fit's continuum offset
            b (float): Joint fit's continuum slope
            par (array): Joint fit's Gaussian parameters, 3 per line, amp/center/sigma order
            min_freq_chunk (float): This extent's own minimum, continuum's x origin
            x_local (array): This extent's own wavelength samples
            y_local (array): This extent's own flux samples
            noise_std_chunk (float): This extent's own residual-based noise estimate

        Returns:
            record (dict): Per-line fit dict, see fit_glines' own Returns for its keys
        """
        # Full extent model: the local continuum plus every Gaussian in it, not just this
        # line's own. This shows the real data, including overlap with a neighbor.
        y_fit_local = a + b * (x_local - min_freq_chunk)
        for jj in range(0, len(par), 3):
            y_fit_local = y_fit_local + gaussian(x_local, par[jj], par[jj + 1], par[jj + 2])
        # Same local continuum, but only this line's own fitted Gaussian, not cropped.
        # Any gap from y_fit_local near a neighbor line stays visible here.
        y_fit_own = a + b * (x_local - min_freq_chunk) + gaussian(x_local, amp_i, cen_i, sig_i)
        return {
            'wavelength': cat_wave, 'amplitude': amp_i, 'center': cen_i, 'sigma': sig_i,
            'area': gaussian_area(amp_i, sig_i),
            # amp_err_i/sig_err_i: from curve_fit's joint covariance matrix, not a separate
            # local fit. A line that overlaps a close neighbor gets a larger error here.
            'amplitude_error': amp_err_i,
            'sigma_error': sig_err_i,
            # catalog_sigma_i: the fixed instrumental sigma given as input, not the fitted
            # `sig_i`. Used for the upper-limit Gaussian when the fit is not real.
            'catalog_sigma': catalog_sigma_i,
            'noise_std': noise_std_chunk,
            'x_data': x_local, 'y_data': y_local, 'y_fit': y_fit_local,
            'y_fit_own': y_fit_own,
            # The model that made y_fit_local, kept so that a fit file can build the curve again.
            'chunk_model': {'a': float(a), 'b': float(b), 'x0': float(min_freq_chunk),
                            'gaussians': [(float(par[jj]), float(par[jj + 1]), float(par[jj + 2]))
                                          for jj in range(0, len(par), 3)]},
            'success': True, 'message': 'Success',
        }

    n_chunks = len(list_wboundaries) // 2
    # Keyed by each extent's own (lo, hi). Distinct owners can widen to the exact same
    # extent in a dense line list -- reuse that joint fit instead of repeating it per owner.
    extent_fit_cache = {}
    # Step 2, not 1: each chunk is its own (lo, hi) pair at [ii, ii+1]. Extent pairs can
    # genuinely overlap between chunks by design, so a sliding-window read is wrong here.
    for ii in range(0, len(list_wboundaries), 2):
        xwave_min, xwave_max = list_wboundaries[ii], list_wboundaries[ii + 1]
        # xwave_min/xwave_max set which lines belong to this chunk. ext_min/ext_max (can be
        # wider) set the data the chunk fits and plots, so a small chunk keeps each line's window.
        if list_wboundaries_extent is not None:
            ext_min, ext_max = list_wboundaries_extent[ii], list_wboundaries_extent[ii + 1]
        else:
            ext_min, ext_max = xwave_min, xwave_max
        # Excludes NaN/inf up front (real IFU spaxels are often partially covered) so a few bad
        # samples don't throw out the whole chunk; everything below only ever sees finite data.
        idx_xwave = (xwave >= ext_min) & (xwave <= ext_max) & np.isfinite(xwave) & np.isfinite(yflux)

        # Filtering the DataFrame based on the disposition and the wavelength range: target and contaminating lines
        filtered_target_lines = det_target_lines[
            (det_target_lines['disposition'] == 1) &
            (det_target_lines['line'] >= xwave_min) &
            (det_target_lines['line'] <= xwave_max)
        ]
        filtered_contaminatinglines = detcontaminating_lines[
            (detcontaminating_lines['disposition'] == 1) &
            (detcontaminating_lines['line'] >= xwave_min) &
            (detcontaminating_lines['line'] <= xwave_max)
        ]

        # Find number of contaminating lines for Gauss fit and store
        ncont_lines = filtered_contaminatinglines.shape[0]
        n_target = len(filtered_target_lines)

        cache_key = (round(float(ext_min), 9), round(float(ext_max), 9))
        cached = extent_fit_cache.get(cache_key)
        if cached is not None and cached['success']:
            a, b, par, cov = cached['a'], cached['b'], cached['par'], cached['cov']
            pool_wave_cached = cached['pool_wave']
            min_freq_chunk, noise_std_chunk = cached['min_freq_chunk'], cached['noise_std_chunk']
            x_local, y_local = xwave[idx_xwave], yflux[idx_xwave]

            # Nearest-match, not exact float equality -- robust to any float-path drift
            # between how this owner's line and the cache-populating owner's line arrived.
            def _cached_slice(line_wave):
                """Look up the cached fit slice nearest to this line's wavelength.

                Args:
                    line_wave (float): Wavelength of the line to look up.

                Returns:
                    slice (tuple): (amplitude, center, sigma, amp_err, sig_err) for the nearest cached line.
                """
                k = int(np.argmin(np.abs(pool_wave_cached - line_wave)))
                amp_i, cen_i, sig_i = par[3 * k], par[3 * k + 1], par[3 * k + 2]
                amp_err_i = float(np.sqrt(np.abs(cov[2 + 3 * k, 2 + 3 * k])))
                sig_err_i = float(np.sqrt(np.abs(cov[2 + 3 * k + 2, 2 + 3 * k + 2])))
                return amp_i, cen_i, sig_i, amp_err_i, sig_err_i

            current_sum_target = 0.0
            for _, coline in filtered_target_lines.iterrows():
                amp_i, cen_i, sig_i, amp_err_i, sig_err_i = _cached_slice(float(coline['line']))
                current_sum_target += gaussian_area(amp_i, sig_i)
                catalog_sigma_i = coline['sigma'] if 'sigma' in coline else sigma
                per_line_fits.append(_fit_record(
                    cen_i, amp_i, sig_i, coline['line'], amp_err_i, sig_err_i, catalog_sigma_i,
                    a, b, par, min_freq_chunk, x_local, y_local, noise_std_chunk))
            current_sum_contaminating = 0.0
            for _, contam_line in filtered_contaminatinglines.iterrows():
                amp_j, cen_j, sig_j, amp_err_j, sig_err_j = _cached_slice(float(contam_line['line']))
                current_sum_contaminating += gaussian_area(amp_j, sig_j)
                catalog_sigma_j = contam_line['sigma'] if 'sigma' in contam_line else sigma
                per_contam_fits.append(_fit_record(
                    cen_j, amp_j, sig_j, contam_line['line'], amp_err_j, sig_err_j, catalog_sigma_j,
                    a, b, par, min_freq_chunk, x_local, y_local, noise_std_chunk))

            sum_target_area = sum_target_area + current_sum_target
            sum_contaminating_area = sum_contaminating_area + current_sum_contaminating
            mean_cont = mean_cont + a
            if progress_callback is not None:
                progress_callback(ii // 2 + 1, n_chunks)
            continue

        # A borrowed line is not owned by this chunk, but its window overlaps this chunk's
        # data. This code fits it here too, but does not sum its flux; its own chunk does that.
        not_owned = (pool_wave < xwave_min) | (pool_wave > xwave_max)
        overlaps_extent = (pool_nat_lo < ext_max) & (pool_nat_hi > ext_min)
        borrowed_lines = all_lines_pool[not_owned & overlaps_extent & (pool_disp == 1)]

        # Append contaminating lines, then any borrowed lines, at the end of the target lines
        filtered_lines = pd.concat([filtered_target_lines, filtered_contaminatinglines, borrowed_lines], ignore_index=True)

        if len(filtered_lines) == 0:
            continue

        # curve_fit needs at least as many finite points as free params (2 + 3 per line). If
        # there are fewer, this code marks the chunk failed instead of giving a random answer.
        n_finite = np.count_nonzero(idx_xwave)
        n_params_needed = 2 + 3 * len(filtered_lines)
        if n_finite <= n_params_needed:
            _report_issue(issue_counts, 'too_few_points',
                          f'Only {n_finite} finite points for {n_params_needed} parameters '
                          f'in a line group, so the group was skipped.')
            for _, coline in filtered_target_lines.iterrows():
                per_line_fits.append({
                    'wavelength': coline['line'], 'amplitude': 0.0, 'center': coline['line'],
                    'sigma': 0.0, 'area': 0.0, 'amplitude_error': None, 'sigma_error': None,
                    'catalog_sigma': coline['sigma'] if 'sigma' in coline else None, 'noise_std': None,
                    'x_data': xwave[idx_xwave], 'y_data': yflux[idx_xwave],
                    'y_fit': np.zeros(n_finite),
                    'success': False,
                    'message': f"Not enough finite data points ({n_finite}) for {n_params_needed} parameters",
                })
            for _, contam_line in filtered_contaminatinglines.iterrows():
                per_contam_fits.append({
                    'wavelength': contam_line['line'], 'amplitude': 0.0, 'center': contam_line['line'],
                    'sigma': 0.0, 'area': 0.0, 'amplitude_error': None, 'sigma_error': None,
                    'catalog_sigma': contam_line['sigma'] if 'sigma' in contam_line else None, 'noise_std': None,
                    'x_data': xwave[idx_xwave], 'y_data': yflux[idx_xwave],
                    'y_fit': np.zeros(n_finite),
                    'success': False,
                    'message': f"Not enough finite data points ({n_finite}) for {n_params_needed} parameters",
                })
            continue

        # Uses each line's own sigma if the caller gives one. If not, it uses the shared
        # `sigma` for every line, but one shared width can under-resolve a different line.
        if 'sigma' in filtered_lines.columns:
            line_sigmas = filtered_lines['sigma'].astype(float).values
        else:
            line_sigmas = np.full(len(filtered_lines), sigma)

        # Create the NumPy array with input params
        p0_2d = np.column_stack((
            filtered_lines['max_amplitude'].astype(float),
            filtered_lines['line'],
            line_sigmas
        ))
        p0 = np.ravel(p0_2d)  # 1d array
        # NaN-safe and scoped to this chunk, to match p0slope below. The whole-spectrum
        # np.nanmin(yflux) can sit far from this chunk's real level and give bad bounds.
        p0base, p0slope = np.nanmin(yflux[idx_xwave]), (yflux[idx_xwave][-1] - yflux[idx_xwave][0]) / (xwave[idx_xwave][-1] - xwave[idx_xwave][0])
        p0 = np.insert(p0, [0, 0], [p0base, p0slope])

        # Create NumPy arrays with lower and upper bounds
        lower_bounds_2d = np.column_stack((
            [0.0] * len(filtered_lines),
            filtered_lines['line'] - line_sigmas,
            SIGMA_BOUND_LOWER_MULTIPLIER * line_sigmas
        ))
        lower_bounds = np.ravel(lower_bounds_2d)
        lower_bounds = np.insert(lower_bounds, [0, 0], [p0base - 2 * np.abs(p0slope), -2 * np.abs(p0slope)])

        upper_bounds_2d = np.column_stack((
            filtered_lines['max_amplitude'].astype(float) * 1.1,
            filtered_lines['line'] + line_sigmas,
            SIGMA_BOUND_UPPER_MULTIPLIER * line_sigmas
        ))
        upper_bounds = np.ravel(upper_bounds_2d)
        upper_bounds = np.insert(upper_bounds, [0, 0], [p0base + 2 * np.abs(p0slope), 2 * np.abs(p0slope)])

        # Perform the fit (Pascucci fit_Glines). Inside the try on purpose now -- a real
        # non-convergence must hit the RANSAC fallback below, not crash the whole run.
        try:
            if cached is not None and not cached['success']:
                # A prior owner already hit this exact extent and failed; curve_fit is
                # deterministic on the same data, so skip straight to the fallback.
                raise RuntimeError('curve_fit already failed for this extent (cached)')
            par, cov = curve_fit(many_gaussians_list, xwave[idx_xwave], yflux[idx_xwave], p0=p0,
                                 bounds=(lower_bounds, upper_bounds), method='trf', ftol=1e-5, maxfev=5000)

            a, b = par[0], par[1]  # Extracts which parameters relate to the continuum
            par = par[2:]  # Extracts which parameters relate to the Gaussians

            bfit = many_gaussians_list(xwave[idx_xwave], a, b, *par)
            df_residual.loc[idx_xwave, 'residual'] = yflux[idx_xwave] - bfit
            # many_gaussians_list's continuum term is a + b*(x - min_freq), not a + b*x. This
            # line must match that exactly, or the plotted curve is off by b*min_freq.
            df_continuum.loc[idx_xwave, 'continuum'] = a + b * (xwave[idx_xwave] - xwave[idx_xwave].min())

            # Noise from this chunk's own residuals, with the real dof of the full model. This
            # is the same value curve_fit uses to scale `cov`, so it matches the amp errors below.
            n_data_chunk = np.count_nonzero(idx_xwave)
            dof_chunk = n_data_chunk - (len(par) + 2)
            if dof_chunk > 0:
                noise_std_chunk = float(np.sqrt(np.sum((yflux[idx_xwave] - bfit) ** 2) / dof_chunk))
            else:
                _report_issue(issue_counts, 'no_noise_estimate',
                              f'Line group {ii}: dof={dof_chunk} <= 0, so the noise cannot be estimated from the residuals.')
                noise_std_chunk = None

            # Owned params only. This code still fits borrowed lines and subtracts them from
            # the residual, but never sums them here, so n_owned_params excludes them.
            n_owned_params = 3 * (n_target + ncont_lines)
            if ncont_lines > 0:
                current_sum_target = sum(gaussian_area(par[jj], par[jj + 2])
                                    for jj in range(0, 3 * n_target, 3))
                current_sum_contaminating = sum(gaussian_area(par[jj], par[jj + 2])
                                               for jj in range(3 * n_target, n_owned_params, 3))
            else:
                current_sum_contaminating = 0  # there are no contaminating lines in this wave range!
                current_sum_target = sum(gaussian_area(par[jj], par[jj + 2])
                                    for jj in range(0, n_owned_params, 3))

            if current_sum_target < 0:
                _report_issue(issue_counts, 'negative_flux',
                              f'Negative target flux. Intensities ({flux_unit_label}): '
                              f'{[par[jj] for jj in range(0, len(par) - 3 * ncont_lines, 3)]}')

            # filtered_lines holds target lines, then contaminating lines. `par` follows the same
            # order in 3-param groups: filtered_target_lines.iloc[i] maps to par[3*i:3*i+3].
            min_freq_chunk = np.nanmin(xwave[idx_xwave])
            x_local, y_local = xwave[idx_xwave], yflux[idx_xwave]
            extent_fit_cache[cache_key] = {
                'success': True, 'a': a, 'b': b, 'par': par, 'cov': cov,
                'pool_wave': filtered_lines['line'].astype(float).values,
                'min_freq_chunk': min_freq_chunk, 'noise_std_chunk': noise_std_chunk,
            }

            for i, (_, coline) in enumerate(filtered_target_lines.iterrows()):
                amp_err_i = float(np.sqrt(np.abs(cov[2 + 3 * i, 2 + 3 * i])))
                sig_err_i = float(np.sqrt(np.abs(cov[2 + 3 * i + 2, 2 + 3 * i + 2])))
                per_line_fits.append(_fit_record(
                    par[3 * i + 1], par[3 * i], par[3 * i + 2], coline['line'], amp_err_i, sig_err_i,
                    line_sigmas[i], a, b, par, min_freq_chunk, x_local, y_local, noise_std_chunk))
            for j, (_, contam_line) in enumerate(filtered_contaminatinglines.iterrows()):
                jj = 3 * (n_target + j)
                amp_err_j = float(np.sqrt(np.abs(cov[2 + jj, 2 + jj])))
                sig_err_j = float(np.sqrt(np.abs(cov[2 + jj + 2, 2 + jj + 2])))
                per_contam_fits.append(_fit_record(
                    par[jj + 1], par[jj], par[jj + 2], contam_line['line'], amp_err_j, sig_err_j,
                    line_sigmas[n_target + j], a, b, par, min_freq_chunk, x_local, y_local, noise_std_chunk))

        except RuntimeError as e:
            _report_issue(issue_counts, 'not_converged',
                          f"curve_fit did not converge ({e}), so a 3-sigma upper limit was used.")
            # Cache the failure too -- a later owner sharing this extent gets the same
            # RuntimeError from curve_fit, skipping straight to its own fallback.
            extent_fit_cache[cache_key] = {'success': False}
            continuum, std_residuals = cont_fit_ransac(xwave[idx_xwave], yflux[idx_xwave], pdeg=1)
            # Uses median(line_sigmas), not the scalar sigma. This gives the same value when
            # broadcast (Flux Map), but the real per-line width when it varies (fit_hitran_lines_collective).
            fallback_sigma = np.median(line_sigmas)
            current_sum_contaminating = gaussian_area(DEFAULT_DETECTION_SIGMA * np.median(std_residuals), fallback_sigma)
            current_sum_target = gaussian_area(DEFAULT_DETECTION_SIGMA * np.median(std_residuals), fallback_sigma)
            a = np.nanmedian(continuum)
            df_continuum.loc[idx_xwave, 'continuum'] = continuum
            for i, (_, coline) in enumerate(filtered_target_lines.iterrows()):
                per_line_fits.append({
                    'wavelength': coline['line'], 'amplitude': 0.0, 'center': coline['line'],
                    'sigma': 0.0, 'area': 0.0, 'amplitude_error': None, 'sigma_error': None,
                    'catalog_sigma': line_sigmas[i], 'noise_std': None,
                    'x_data': xwave[idx_xwave], 'y_data': yflux[idx_xwave],
                    'y_fit': np.zeros(np.count_nonzero(idx_xwave)),
                    'success': False, 'message': f"Line group fit failed: {e}",
                })
            for j, (_, contam_line) in enumerate(filtered_contaminatinglines.iterrows()):
                per_contam_fits.append({
                    'wavelength': contam_line['line'], 'amplitude': 0.0, 'center': contam_line['line'],
                    'sigma': 0.0, 'area': 0.0, 'amplitude_error': None, 'sigma_error': None,
                    'catalog_sigma': line_sigmas[n_target + j], 'noise_std': None,
                    'x_data': xwave[idx_xwave], 'y_data': yflux[idx_xwave],
                    'y_fit': np.zeros(np.count_nonzero(idx_xwave)),
                    'success': False, 'message': f"Line group fit failed: {e}",
                })

        sum_target_area = sum_target_area + current_sum_target
        sum_contaminating_area = sum_contaminating_area + current_sum_contaminating
        mean_cont = mean_cont + a

        if progress_callback is not None:
            progress_callback(ii // 2 + 1, n_chunks)

    mean_cont = mean_cont / n_chunks

    return sum_target_area, sum_contaminating_area, mean_cont, df_residual, df_continuum, per_line_fits, per_contam_fits


def _line_sigma(wl, header, wave_unit):
    """
    Instrumental Gaussian sigma at wavelength `wl`, from the real spectral resolution
    (R = lambda/delta_lambda) in `header`. This function has no fallback value: MIRI and
    NIRSpec headers must have this data, so a bad header must raise an error here.

    Args:
        wl (float): Wavelength, in wave_unit
        header (astropy.io.fits.Header): FITS header identifying the instrument (MIRI/NIRSpec)
        wave_unit (str): Unit of wl, for example 'um'. Required, no unit is assumed.

    Returns:
        sigma (float): Instrumental Gaussian sigma, same units as `wl`

    Raises:
        ValueError: if header is None, wave_unit is missing, the instrument isn't MIRI/NIRSpec, or
            (NIRSpec) the grating is missing/unrecognized
    """
    if header is None:
        raise ValueError("Cannot determine spectral resolution: no FITS header given.")
    if not wave_unit:
        raise ValueError("Cannot determine spectral resolution: the wavelength unit is not known.")
    instrument = header.get('INSTRUME', '').strip().upper()
    if 'MIRI' in instrument:
        R = resolving_power(wl, wave_unit, 'MIRI', header)
    elif 'NIRSPEC' in instrument:
        R = resolving_power(wl, wave_unit, 'NIRSpec', header)
    else:
        raise ValueError(f"No spectral resolution formula for instrument {instrument!r} "
                          f"(only MIRI and NIRSpec are supported).")
    return (wl / R) / gaussian_sigma_to_fwhm


def line_range_edge_pad(wavelength, header, wave_unit):
    """Give the margin around a wavelength range in which a contaminating line still matters.
    It is 4 line sigmas, the padding of the fit chunks, so a line just outside the range that
    bleeds into a line at the edge stays in the fit.

    Args:
        wavelength (array): Wavelengths of the whole spectrum or cube.
        header (astropy.io.fits.Header): FITS header that gives the resolution (MIRI or NIRSpec).
        wave_unit (str): Unit of the wavelengths, for example 'um'.

    Returns:
        pad (float): The margin, in the unit of the wavelengths.

    Raises:
        ValueError: The header or the unit does not give the spectral resolution.
    """
    wave = np.asarray(wavelength, dtype=float)
    return 4 * max(_line_sigma(float(np.nanmin(wave)), header, wave_unit),
                   _line_sigma(float(np.nanmax(wave)), header, wave_unit))


def contaminants_in_range(contam_lines, wave_min, wave_max, wavelength, header, wave_unit):
    """Keep the contaminating lines near a wavelength range, as Contam. Lines in the window does.
    A line from the file stays if it is in the range or within line_range_edge_pad of it. A line
    that the user marked on the spectrum (origin 'manual') always stays.

    Args:
        contam_lines (pandas.DataFrame): Lines with the column line_wave_um, or None.
        wave_min (float): Lower end of the range, as the λ min box gives it.
        wave_max (float): Upper end of the range, as the λ max box gives it.
        wavelength (array): Wavelengths of the whole spectrum or cube.
        header (astropy.io.fits.Header): FITS header that gives the resolution.
        wave_unit (str): Unit of the wavelengths.

    Returns:
        kept (pandas.DataFrame): The lines that stay, or None if contam_lines is None or none stay.

    Raises:
        ValueError: The header or the unit does not give the spectral resolution.
    """
    if contam_lines is None or len(contam_lines) == 0:
        return None
    pad = line_range_edge_pad(wavelength, header, wave_unit)
    keep = contam_lines['line_wave_um'].astype(float).between(wave_min - pad, wave_max + pad)
    if 'origin' in contam_lines.columns:
        keep = keep | (contam_lines['origin'] == 'manual')
    kept = contam_lines[keep].reset_index(drop=True)
    return kept if len(kept) else None



def _trough_is_elevated(center_a, center_b, xwave, y_corrected, noise_std):
    """
    Check the real spectrum between two line centers for a genuine blend.

    Args:
        center_a (float): First line's center wavelength
        center_b (float): Second line's center wavelength
        xwave (array): Real wavelength array
        y_corrected (array): Real continuum-subtracted flux array, same length as xwave
        noise_std (float): Real noise estimate, same units as y_corrected

    Returns:
        elevated (bool): True if the two lines must be fit together (real flux stays above
            noise between them, or there is no real data there to judge by). False if the
            spectrum drops back to baseline, so the two lines can be fit separately.
    """
    mid = (center_a + center_b) / 2.0
    nearest = np.argsort(np.abs(xwave - mid))[:6]
    local = y_corrected[nearest]
    if len(local) == 0 or not np.any(np.isfinite(local)):
        return True
    return float(np.nanmin(local)) > DEFAULT_DETECTION_SIGMA * noise_std


def _merged_wave_boundaries(centers, sigmas, xwave, y_corrected, noise_std,
                             half_width_sigma=DEFAULT_SIGMA_MULTIPLIER):
    """
    Build fit_glines' list_wboundaries from each line's own instrumental width and
    the real spectrum, not a fixed grid or a size cap. Each line gets a
    [center-N*sigma, center+N*sigma] window; two overlapping windows merge only when the real data between them stays above the noise floor (a genuine blend).

    Args:
        centers (array): Line center wavelengths
        sigmas (array): Each line's own instrumental sigma, same units as centers
        xwave (array): Real wavelength array, for the blend check between candidate lines
        y_corrected (array): Real continuum-subtracted flux array, same length as xwave
        noise_std (float): Real noise estimate, same units as y_corrected
        half_width_sigma (float): Each line's window half-width, in multiples of its own sigma

    Returns:
        ownership_boundaries (array): Flat, sorted chunk boundaries. Each consecutive pair
            makes one chunk. This array sets which lines fit_glines assigns to which chunk.
            Size is whatever the real blending in the data supports, not a fixed limit.
        extent_boundaries (array): Same shape as ownership_boundaries, and paired the same
            way. Each pair is widened, never narrowed, to cover every owned or borrowed
            line's own +/-half_width_sigma window, so none of them is ever data-starved.
            fit_glines must use this array to fit and plot, not ownership_boundaries.
    """
    intervals = sorted(
        (c - half_width_sigma * s, c + half_width_sigma * s, s, c)
        for c, s in zip(centers, sigmas)
    )
    merged = [list(intervals[0][:2])]
    prev_center = intervals[0][3]
    for lo, hi, s, c in intervals[1:]:
        windows_overlap = lo <= merged[-1][1]
        blended = windows_overlap and _trough_is_elevated(prev_center, c, xwave, y_corrected, noise_std)
        if blended:
            merged[-1][1] = max(merged[-1][1], hi)
        else:
            # Cut at the real midpoint, not the previous chunk's raw edge -- that edge
            # can reach past this line's window and leave hi < lo otherwise.
            cut = (prev_center + c) / 2.0
            merged[-1][1] = min(merged[-1][1], cut)
            merged.append([max(lo, cut), hi])
        prev_center = c
    ownership_boundaries = np.array([b for lo, hi in merged for b in (lo, hi)])

    centers_arr = np.asarray(centers, dtype=float)
    windows_lo = centers_arr - half_width_sigma * np.asarray(sigmas, dtype=float)
    windows_hi = centers_arr + half_width_sigma * np.asarray(sigmas, dtype=float)
    extent_pairs = []
    for lo, hi in merged:
        owned = (centers_arr >= lo) & (centers_arr <= hi)
        if np.any(owned):
            lo = min(lo, np.min(windows_lo[owned]))
            hi = max(hi, np.max(windows_hi[owned]))
        # Also widen for borrowed neighbors (not just owned members), repeating until
        # stable -- their real data must never be starved either.
        while True:
            reaching_in = (windows_lo < hi) & (windows_hi > lo)
            new_lo = min(lo, np.min(windows_lo[reaching_in])) if np.any(reaching_in) else lo
            new_hi = max(hi, np.max(windows_hi[reaching_in])) if np.any(reaching_in) else hi
            if new_lo >= lo and new_hi <= hi:
                break
            lo, hi = new_lo, new_hi
        extent_pairs.append((lo, hi))
    extent_boundaries = np.array([b for lo, hi in extent_pairs for b in (lo, hi)])

    return ownership_boundaries, extent_boundaries


def fit_hitran_lines_collective(spectrum_x, spectrum_y, hitran_lines, continuum,
                                 header=None, wave_unit=None, contam_lines=None,
                                 sigma_multiplier=DEFAULT_SIGMA_MULTIPLIER, progress_callback=None):
    """
    Fit a hand-picked list of HITRAN lines (for example, from the species dialog) at once,
    in per-line instrumental-width chunks, through fit_glines(). This uses the same engine
    as Flux Map, but with no SNR detection; the caller has already picked the lines.

    Args:
        spectrum_x (array): Full spectrum wavelength array (numpy or Quantity)
        spectrum_y (array): Full spectrum flux array (numpy or Quantity)
        hitran_lines (list): Dicts with 'lambda_micron' or 'wavelength', plus any metadata
            (species, transition, ...) the caller wants carried through to the result
        continuum (array): Continuum matching spectrum_x/spectrum_y, subtracted before fitting
        header (astropy.io.fits.Header): For the erg/s/cm**2 area conversion (same rule as fit_gaussian)
        wave_unit (str): Wavelength unit, same role as header
        contam_lines (pd.DataFrame): Optional. Has a 'line_wave_um' column and, if present, a
            'species' column. This function fits these lines too, so their flux does not
            leak into a nearby requested line's amplitude
        sigma_multiplier (float): Each line's fit window half-width, in multiples of its own
            _line_sigma. See DEFAULT_SIGMA_MULTIPLIER's own comment for where the default comes from.

    Returns:
        result (tuple): (results, contam_results, None). The third element is an unused
            placeholder; this function does not correct for velocity shift, since line
            centers fit freely within fit_glines' own bounds. results and contam_results
            are lists of (line_dict, GaussianFitResult) pairs. results keeps hitran_lines' order.

    Raises:
        ValueError: if the noise of the spectrum cannot be estimated for the blend check
            (the estimate is missing, zero, negative, or not finite)
    """
    spectrum_x = extract_value_from_quantity(spectrum_x)
    spectrum_y = extract_value_from_quantity(spectrum_y)
    continuum = extract_value_from_quantity(continuum)

    valid = []
    for idx, line in enumerate(hitran_lines):
        wl = line.get('lambda_micron')
        if wl is None:
            wl = line.get('wavelength')
        if wl is not None:
            valid.append((idx, float(wl), line))

    if not valid or len(spectrum_x) < 4:
        return [], [], None

    y_corrected = spectrum_y - continuum

    def _local_max_amp(wl, half_window=2):
        """
        Estimate max_amplitude for a line the same simple way find_lines() does: local
        peak-to-trough over a small window around the catalog wavelength.

        Args:
            wl (float): Catalog (rest) wavelength to center the window on
            half_window (int): Samples on each side of the nearest pixel to include

        Returns:
            amplitude (float): Local peak-to-trough amplitude, or NaN if the window is empty
                or every sample in it is NaN (a real gap, not a genuinely zero-flux line)
        """
        idx_c = int(np.argmin(np.abs(spectrum_x - wl)))
        w0, w1 = max(0, idx_c - half_window), min(len(spectrum_x), idx_c + half_window + 1)
        local = y_corrected[w0:w1]
        if len(local) == 0 or not np.any(np.isfinite(local)):
            return np.nan
        return float(np.nanmax(local) - np.nanmin(local))

    def _no_signal_result(wl, reason):
        """
        A failed GaussianFitResult for a line that fit_glines never tried to fit. This
        function reports it the same honest way as a fit that ran and failed. It does not
        drop the line or give it a made-up amplitude.

        Args:
            wl (float): Catalog wavelength this line was requested at
            reason (str): Human-readable reason no fit was attempted

        Returns:
            result (GaussianFitResult): success=False, message=reason, all-zero fit fields
        """
        empty = np.array([])
        return GaussianFitResult(
            amplitude=0, center=wl, sigma=0, fwhm=0, area=0,
            baseline_slope=0.0, baseline_intercept=0.0,
            x_data=empty, y_data=empty, baseline=empty, y_corrected=empty,
            y_fit=empty, residuals=empty,
            r_squared=0, success=False, message=reason,
        )

    # No amplitude floor. A line with no real local signal gets one retry with a wider
    # window. If that fails too, this code excludes it and calls _no_signal_result.
    lines_data = []
    skipped = []
    for orig_idx, wl, line in valid:
        amp = _local_max_amp(wl)
        if not np.isfinite(amp) or amp <= 0:
            amp = _local_max_amp(wl, half_window=5)
        if not np.isfinite(amp) or amp <= 0:
            skipped.append((orig_idx, line, _no_signal_result(
                wl, f"No usable signal near {wl:.6f} µm (flat or missing data even in a "
                    f"widened window) -- line excluded rather than fit with a guessed amplitude.")))
            continue
        lines_data.append((orig_idx, wl, line, amp))

    if not lines_data:
        results = [None] * len(hitran_lines)
        for orig_idx, line, result in skipped:
            results[orig_idx] = (line, result)
        return [r for r in results if r is not None], [], None

    unit = get_wave_unit(header, wave_unit)
    # Per-line sigma from the instrument's own resolution (_line_sigma), not one shared
    # guess. A single estimate over the whole spectrum cannot know each line's real width.
    det_target_lines = pd.DataFrame({
        'line': [d[1] for d in lines_data],
        'disposition': [1] * len(lines_data),
        'max_amplitude': [d[3] for d in lines_data],
        'sigma': [_line_sigma(d[1], header, unit) for d in lines_data],
    })

    if contam_lines is not None and len(contam_lines) > 0:
        # Uses the same rule as the requested lines above: exclude a line with no real
        # signal instead of faking it. A phantom contaminant would add a Gaussian with nothing to explain.
        contam_pairs = []
        for wl in contam_lines['line_wave_um'].astype(float).values:
            amp = _local_max_amp(wl)
            if not np.isfinite(amp) or amp <= 0:
                amp = _local_max_amp(wl, half_window=5)
            if np.isfinite(amp) and amp > 0:
                contam_pairs.append((wl, amp))
        detcontaminating_lines = pd.DataFrame({
            'line': [p[0] for p in contam_pairs],
            'disposition': [1] * len(contam_pairs),
            'max_amplitude': [p[1] for p in contam_pairs],
            'sigma': [_line_sigma(p[0], header, unit) for p in contam_pairs],
        })
    else:
        detcontaminating_lines = pd.DataFrame(columns=['line', 'disposition', 'max_amplitude', 'sigma'])

    # Noise for the merge blend-check below. An unusable value stops the run
    # instead of being replaced by a different estimator.
    noise_std = compute_line_free_noise_std(spectrum_x, y_corrected, degree=1)
    if noise_std is None or not np.isfinite(noise_std) or noise_std <= 0:
        raise ValueError(
            "Cannot estimate this spectrum's noise for the blend check: "
            "the estimate is missing, zero, negative, or not finite."
        )

    all_centers = list(det_target_lines['line']) + list(detcontaminating_lines['line'])
    all_sigmas = list(det_target_lines['sigma']) + list(detcontaminating_lines['sigma'])
    wave_boundaries, wave_boundaries_extent = _merged_wave_boundaries(
        all_centers, all_sigmas, spectrum_x, y_corrected, noise_std, half_width_sigma=sigma_multiplier)

    # This is only fit_glines' scalar fallback, for the RuntimeError path. The per-line
    # 'sigma' column above drives the real fit.
    sigma = float(np.median(det_target_lines['sigma']))

    # This code has no fallback string. MIRI, NIRSpec, and MUSE headers always carry BUNIT.
    # None here means the header is missing something real, and the debug prints must show it.
    _, _, _, _, _, per_line_fits, per_contam_fits = fit_glines(
        spectrum_x, y_corrected, wave_boundaries, det_target_lines, detcontaminating_lines, sigma,
        progress_callback=progress_callback,
        flux_unit_label=header.get('BUNIT') if header is not None else None,
        wave_unit_label=get_wave_unit(header, wave_unit),
        list_wboundaries_extent=wave_boundaries_extent, half_width_sigma=sigma_multiplier,
    )

    # fit_glines groups and loops by chunk, not by input order. This code matches results
    # back by wavelength, so it keeps species/transition data and the caller's own order.
    by_wavelength = {round(f['wavelength'], 9): f for f in per_line_fits}

    def _to_result(fit):
        """
        Convert one fit_glines per-line fit dict into a GaussianFitResult, with the CGS area
        conversion and a local (this-line-only) R-squared.

        Args:
            fit (dict): One per_line_fits/per_contam_fits entry from fit_glines

        Returns:
            result (GaussianFitResult): Fit result for this one line
        """
        residuals = fit['y_data'] - fit['y_fit']
        baseline = continuum[np.isin(spectrum_x, fit['x_data'])]
        if not fit['success']:
            return GaussianFitResult(
                amplitude=0, center=fit['center'], sigma=0, fwhm=0, area=0,
                baseline_slope=0.0, baseline_intercept=float(baseline[0]) if len(baseline) else 0.0,
                x_data=fit['x_data'], y_data=fit['y_data'],
                baseline=baseline, y_corrected=fit['y_data'],
                y_fit=fit['y_fit'], residuals=residuals,
                r_squared=0, success=False, message=fit['message'],
                catalog_sigma=fit.get('catalog_sigma'),
            )
        fwhm = gaussian_sigma_to_fwhm * fit['sigma']
        area_native = fit['area']
        area_cgs = (convert_area_to_cgs(fit['amplitude'], fit['sigma'], fit['center'], header, unit)
                    if header is not None else None)
        if area_cgs is not None:
            area, area_unit = area_cgs, cgs_flux_label()
        else:
            area = area_native
            # This code has no fallback string. A missing BUNIT here means the header is
            # incomplete, so "UNKNOWN" flags that instead of guessing a unit.
            flux_unit = (header.get('BUNIT') if header is not None else None) or 'UNKNOWN'
            area_unit = f"{flux_unit}·{unit.lower() if unit else 'UNKNOWN'}"

        # This is Pascucci's statistical area-error formula, plus her flux-calibration floor
        # in quadrature. It gives one number, used the same way for every consumer.
        amp_err, sig_err = fit.get('amplitude_error'), fit.get('sigma_error')
        if amp_err is not None and sig_err is not None and area_native:
            area_error_native = np.sqrt(2 * np.pi * (
                fit['sigma'] ** 2 * amp_err ** 2 + fit['amplitude'] ** 2 * sig_err ** 2
            ))
            area_error_statistical = area_error_native * (area / area_native)
            area_error = float(np.sqrt(
                area_error_statistical ** 2 + (SYSTEMATIC_FLUX_ERROR_FRACTION * area) ** 2
            ))
        else:
            area_error = None

        # R2 comes from this line's own local peak (the DISPLAY_CROP_SIGMA_MULTIPLIER window),
        # not the whole shared chunk. Otherwise every line in a chunk reports the same number.
        local_mask = np.abs(fit['x_data'] - fit['center']) <= DISPLAY_CROP_SIGMA_MULTIPLIER * abs(fit['sigma'])
        local_res, local_y = residuals[local_mask], fit['y_data'][local_mask]
        ss_res = np.sum(local_res ** 2)
        ss_tot = np.sum((local_y - np.mean(local_y)) ** 2)
        r_squared = 1 - (ss_res / ss_tot) if ss_tot > 0 else 0
        message = (f"Warning: Poor fit quality (R² = {r_squared:.3f})" if r_squared < 0.5
                   else f"Success: Good fit (R² = {r_squared:.3f})")
        # Slope and left end of the baseline that the fit used: the continuum plus the local line.
        fitted = fitted_baseline_curve(baseline, fit['x_data'], fit.get('chunk_model'))
        x_fit = np.asarray(fit['x_data'], dtype=float)
        has_span = len(fitted) > 1 and x_fit[-1] != x_fit[0]
        return GaussianFitResult(
            amplitude=fit['amplitude'], center=fit['center'], sigma=fit['sigma'],
            fwhm=fwhm, area=area, area_unit=area_unit, area_native=area_native,
            baseline_slope=float((fitted[-1] - fitted[0]) / (x_fit[-1] - x_fit[0])) if has_span else 0.0,
            baseline_intercept=float(fitted[0]) if len(fitted) else 0.0,
            x_data=fit['x_data'], y_data=fit['y_data'],
            baseline=baseline, y_corrected=fit['y_data'],
            y_fit=fit['y_fit'], residuals=residuals,
            r_squared=r_squared, success=True, message=message,
            amplitude_error=fit.get('amplitude_error'), sigma_error=fit.get('sigma_error'),
            area_error=area_error,
            catalog_sigma=fit.get('catalog_sigma'), noise_std=fit.get('noise_std'),
            y_fit_own=fit.get('y_fit_own'), chunk_model=fit.get('chunk_model'),
        )

    results = [None] * len(hitran_lines)
    for orig_idx, wl, line, _max_amp in lines_data:
        fit = by_wavelength.get(round(wl, 9))
        if fit is not None:
            results[orig_idx] = (line, _to_result(fit))
    # These lines were excluded before fit_glines ran (see _no_signal_result above). This
    # code carries them through, so the caller sees every requested line, success or not.
    for orig_idx, line, result in skipped:
        results[orig_idx] = (line, result)

    contam_results = []
    if contam_lines is not None and len(contam_lines) > 0:
        contam_species = dict(zip(contam_lines['line_wave_um'].astype(float), contam_lines.get('species', [])))
        for fit in per_contam_fits:
            if not fit['success'] or fit['amplitude'] <= 0:
                continue
            species = contam_species.get(round(fit['wavelength'], 9), 'Contaminant')
            contam_line = {'species': species, 'wavelength': fit['wavelength']}
            contam_results.append((contam_line, _to_result(fit)))

    return [r for r in results if r is not None], contam_results, None


# ================== High-Level Extraction ==================

def unreliable_area_error_reason(result):
    """Find the known cause of an unreliable area error, if there is one.

    The area error is unreliable when it is larger than the area. Then there are two
    causes: the fitted sigma sits at its fit bound, or two close lines are blended.

    Args:
        result (GaussianFitResult): One line's fit result.

    Returns:
        reason (str): 'bound' if the fitted sigma sits at a curve_fit bound, 'blend' if
            the error is larger than the area for another reason, or None if reliable.
    """
    if (result.area_error is None
            or abs(result.area_error) <= AREA_ERROR_SANITY_RATIO * abs(result.area)):
        return None
    if result.catalog_sigma:
        lower = SIGMA_BOUND_LOWER_MULTIPLIER * result.catalog_sigma
        upper = SIGMA_BOUND_UPPER_MULTIPLIER * result.catalog_sigma
        if abs(result.sigma - lower) < 0.01 * lower or abs(result.sigma - upper) < 0.01 * upper:
            return 'bound'
    return 'blend'


PARAMETER_COLUMNS = (
    'kind', 'species', 'catalog_wavelength', 'transition', 'a_coeff', 'e_upper',
    'center', 'amplitude', 'sigma', 'fwhm', 'area', 'area_error', 'area_unit',
    'r_squared', 'flag', 'note',
)


def save_gaussian_parameters(path, entries, wave_unit=None, flux_unit=None, header_lines=()):
    """Save the fitted line parameters of a Gaussian fit to a text file.

    The file has one row for each line. The columns are separated by tabs, and the comment
    lines at the top start with "#". A number that is not available is written as nan.

    Args:
        path (str): Output file path.
        entries (list): Dicts with 'kind' ('line', 'contaminant' or 'skipped'), 'line'
            (the catalog dict of the line, may be empty) and 'result' (GaussianFitResult).
        wave_unit (str): Wavelength unit for the file header, or None for "Unknown".
        flux_unit (str): Flux unit for the file header, or None for "Unknown".
        header_lines (list): Extra comment lines (str) to write below the title.

    Returns:
        None

    Raises:
        ValueError: If entries is empty.
    """
    if not entries:
        raise ValueError("No fitted lines to save.")

    def _num(value, spec=".6e"):
        """Format a number, or return "nan" if it is missing or not finite.

        Args:
            value (float): Number to format.
            spec (str): Format spec to apply.

        Returns:
            text (str): Formatted number, or "nan".
        """
        if value is None or not np.isfinite(value):
            return "nan"
        return format(value, spec)

    wave_text = wave_unit or "Unknown"
    flags = {'bound': 'sigma_at_bound', 'blend': 'error_exceeds_area'}
    with open(path, 'w', encoding='utf-8') as f:
        f.write("# Gaussian fit parameters export from IFU Analyzer\n")
        for line in header_lines:
            f.write(f"# {line}\n")
        f.write(f"# Wavelength unit: {wave_text} (catalog_wavelength, center, sigma, fwhm)\n")
        f.write(f"# Flux unit: {flux_unit or 'Unknown'} (amplitude)\n")
        f.write("# The unit of area and area_error is in the area_unit column.\n")
        f.write("# flag: ok, or the reason that area_error is not reliable.\n")
        f.write("#\n")
        f.write("\t".join(PARAMETER_COLUMNS) + "\n")
        for entry in entries:
            line, result = entry['line'], entry['result']
            kind = entry['kind']
            if not result.success:
                kind, note = 'skipped', result.message
                numbers = ["nan"] * 6
                area_unit, flag = "N/A", "N/A"
            else:
                note = "-"
                numbers = [_num(result.center, ".6f"), _num(result.amplitude), _num(result.sigma, ".6g"),
                           _num(result.fwhm, ".6g"), _num(result.area), _num(result.area_error)]
                area_unit = result.area_unit or "N/A"
                flag = flags.get(unreliable_area_error_reason(result), 'ok')
            r_squared = _num(result.r_squared, ".4f") if result.success else "nan"
            row = [
                kind, str(line.get('species', 'N/A')),
                _num(line.get('lambda_micron', line.get('wavelength')), ".6f"),
                str(line.get('transition') or 'N/A'),
                _num(line.get('a_coeff')), _num(line.get('e_upper'), ".2f"),
                *numbers, area_unit, r_squared, flag, note,
            ]
            f.write("\t".join(row) + "\n")


def extract_flux_from_spectrum(spectrum_wave, spectrum_flux, target_catalog, contam_catalog,
                                   wave_boundaries=None, wave_min=None, wave_max=None, do_duplicate_removal=True,
                                   excluded_wavelengths=None,
                                   continuum_params=None, header=None, wave_unit=None,
                                   issue_counts=None):
    """
    Extract total flux from a single spectrum by detecting and fitting all target lines.

    Args:
        spectrum_wave (array or Quantity): Wavelength array for the spectrum
        spectrum_flux (array or Quantity): Flux array for the spectrum
        target_catalog (pd.DataFrame): Target line catalog, any species (columns: line_wave_um, species, ...)
        contam_catalog (pd.DataFrame): Contaminating lines catalog (column: line_wave_um)
        wave_boundaries (array): Fit-chunk boundaries. Auto-calculated from wave_min/wave_max if None
        wave_min (float): Minimum wavelength to fit. Defaults to min of target_catalog line_wave_um
        wave_max (float): Maximum wavelength to fit. Defaults to max of target_catalog line_wave_um
        do_duplicate_removal (bool): True to remove duplicate line detections
        excluded_wavelengths (set or list): Wavelengths to exclude from flux calculation
        continuum_params (dict): Overrides for fit_auto_continuum()'s defaults, which work
            well for typical spectra
        header (astropy.io.fits.Header): Required as soon as this function detects a line.
            Each line's fit width comes from the instrument's real spectral resolution
            (_line_sigma, MIRI/NIRSpec only). A missing header raises ValueError instead of
            guessing a width
        wave_unit (str): Wavelength unit, for example 'um', used with header for the CGS conversion
        issue_counts (IssueCounter): Optional. create_flux_map passes one, so that the problems
            of every pixel are counted. With None, each problem gives a warning.

    Returns:
        result (dict): 'flux', 'contam_flux', 'mean_continuum', 'detected_lines', 'residuals',
            'continuum_curve', 'flux_unit' ('erg/s/cm2' if the CGS conversion succeeded,
            otherwise the cube's cube flux unit)

    Raises:
        ValueError: if a line is detected but header is None
    """
    spectrum_wave, spectrum_wave_unit = extract_units(spectrum_wave)
    spectrum_flux, spectrum_flux_unit = extract_units(spectrum_flux)

    # Subtract continuum before line detection.
    continuum_model = None
    try:
        continuum_model = fit_auto_continuum(
            spectrum_wave, spectrum_flux, **(continuum_params or {})
        )
        if continuum_model is not None and not np.all(np.isnan(continuum_model)):
            spectrum_flux = spectrum_flux - continuum_model
        else:
            _report_issue(issue_counts, 'continuum_nan',
                          "The continuum fit gave only NaN, so the original spectrum was used.")
    except Exception as e:
        _report_issue(issue_counts, 'continuum_failed',
                      f"The continuum fit failed ({e}), so the original spectrum was used.")
        continuum_model = None

    resolved_wave_unit = get_wave_unit(header, spectrum_wave_unit or wave_unit)
    resolved_flux_unit = _resolve_flux_unit(spectrum_flux_unit, header)

    def _to_cgs(value, line_center):
        """
        Convert a cube-unit flux value to erg/s/cm**2 at a given line center, or None
        if the conversion isn't reachable (no header, or a unit that doesn't convert).

        Args:
            value (float): Flux value in resolved_flux_unit x resolved_wave_unit
            line_center (float): Line center wavelength, in resolved_wave_unit

        Returns:
            flux (float or None): Flux in erg/s/cm**2, or None if unreachable
        """
        if header is None or value is None or line_center is None or not np.isfinite(line_center):
            return None
        return integrated_flux_to_cgs(
            value, resolved_flux_unit, wavelength=line_center,
            header=header, wave_unit=resolved_wave_unit,
        )

    # Auto-determine wavelength range if not provided
    if wave_min is None:
        wave_min = target_catalog['line_wave_um'].min()
    if wave_max is None:
        wave_max = target_catalog['line_wave_um'].max()

    # Tests once, with a dummy value, whether CGS conversion is reachable here (for
    # example, ALMA's Jy/beam never is). This sets one label for flux/contam_flux below.
    flux_unit_label = spectrum_flux_unit or resolved_flux_unit or 'UNKNOWN'
    if _to_cgs(1.0, (wave_min + wave_max) / 2.0) is not None:
        flux_unit_label = CGS_FLUX_NAME
    
    # If wave_boundaries is not given, this code builds it further down, after it
    # detects this pixel's own lines. See the comment there for why.

    # Narrow to the requested fit range
    fit_range_mask = (spectrum_wave >= wave_min) & (spectrum_wave <= wave_max)
    spectrum_wave = spectrum_wave[fit_range_mask]
    spectrum_flux = spectrum_flux[fit_range_mask]
    if continuum_model is not None:
        continuum_model = continuum_model[fit_range_mask]

    # Filter out excluded wavelengths from target catalog
    target_catalog_for_fit = target_catalog
    if excluded_wavelengths and len(excluded_wavelengths) > 0:
        excluded_set = set(excluded_wavelengths) if not isinstance(excluded_wavelengths, set) else excluded_wavelengths
        # Remove lines within 0.001 micron tolerance of excluded wavelengths
        mask = ~target_catalog['line_wave_um'].apply(
            lambda w: any(abs(w - ew) < 0.001 for ew in excluded_set)
        )
        target_catalog_for_fit = target_catalog[mask].copy()
        # IMPORTANT: Reset index so positions match indices (0, 1, 2, ... not original indices like 0, 5, 10, 220, ...)
        target_catalog_for_fit = target_catalog_for_fit.reset_index(drop=True)

    # Whole spectrum with lines in it: MAD, since the lines would inflate a plain std.
    shared_noise_std = compute_mad_noise_std(spectrum_flux)

    # Find detected lines (contam_catalog can be None if user didn't upload contaminating lines)
    detected_lines = find_lines(
        spectrum_wave, spectrum_flux, target_catalog_for_fit,
        contaminating_lines=contam_catalog,
        remove_duplicate=do_duplicate_removal,
        noise_std=shared_noise_std
    )
    
    if detected_lines is None or len(detected_lines) == 0:
        # No lines detected at all. This code still shows the early (pre-line-fit) continuum
        # if it fit one, so the plot has something to compare against the raw spectrum.
        no_fit_continuum = np.full_like(spectrum_flux, np.nan)
        if continuum_model is not None:
            no_fit_continuum = continuum_model
        return {
            'flux': 0,
            'contam_flux': 0,
            'mean_continuum': np.nanmedian(spectrum_flux),
            'detected_lines': pd.DataFrame(),
            'detected_contam': pd.DataFrame(),
            'residuals': pd.DataFrame({'wave': spectrum_wave, 'residual': np.zeros_like(spectrum_flux)}),
            'continuum_curve': pd.DataFrame({'wave': spectrum_wave, 'continuum': no_fit_continuum}),
            'flux_unit': flux_unit_label,
            'mean_detected_wavelength': np.nan
        }
    
    # No species filter here: target_catalog can hold any molecule, and every detected line
    # in it counts toward 'flux'. Only contam_catalog's lines count toward 'contam_flux'.
    try:
        detected_target = detected_lines[
            (detected_lines['disposition'] == 1)
        ].copy()
    except KeyError as e:
        print(f"  Error: detected_lines missing column - columns are: {detected_lines.columns.tolist()}")
        print(f"  detected_lines head:\n{detected_lines.head()}")
        raise

    # Per-line sigma from the instrument's own resolution (_line_sigma), the same as
    # fit_hitran_lines_collective. One shared sigma under-resolves a narrow line.
    detected_target['sigma'] = [_line_sigma(wl, header, resolved_wave_unit) for wl in detected_target['line']]

    # This runs peak detection against the contaminant catalog itself, with no avoidance
    # of target lines. A contaminant near a target line needs its own Gaussian, not to be dropped.
    if contam_catalog is not None and len(contam_catalog) > 0:
        detected_contam_lines = find_lines(
            spectrum_wave, spectrum_flux, contam_catalog,
            remove_duplicate=do_duplicate_removal,
            noise_std=shared_noise_std
        )
        detected_contam = detected_contam_lines[detected_contam_lines['disposition'] == 1].copy()
        detected_contam['sigma'] = [_line_sigma(wl, header, resolved_wave_unit) for wl in detected_contam['line']]
    else:
        # Empty DataFrame - still needs the right columns for fit_glines
        detected_contam = pd.DataFrame(columns=['line', 'disposition', 'max_amplitude', 'species', 'sigma'])

    # Fit if any lines detected
    if len(detected_target) > 0 or len(detected_contam) > 0:
        # This is only fit_glines' required positional arg. Every detected line already
        # carries its own real 'sigma', so fit_glines never reads this scalar.
        all_sigmas = pd.concat([detected_target['sigma'], detected_contam['sigma']])
        sigma = float(np.median(all_sigmas))

        # Uses the same _merged_wave_boundaries() approach as fit_hitran_lines_collective,
        # built from this pixel's own detected lines. Each pixel needs its own set.
        wave_boundaries_extent = None
        if wave_boundaries is None:
            all_centers = list(detected_target['line']) + list(detected_contam['line'])
            wave_boundaries, wave_boundaries_extent = _merged_wave_boundaries(
                all_centers, list(all_sigmas), spectrum_wave, spectrum_flux, shared_noise_std)

        # This code has no fallback string (see fit_glines' docstring). None here means the
        # header is missing something normally present in a MIRI, NIRSpec, or MUSE header.
        _, _, mean_cont, residuals, continuum_curve, per_line_fits, per_contam_fits = fit_glines(
            spectrum_wave, spectrum_flux, wave_boundaries,
            detected_target, detected_contam, sigma,
            flux_unit_label=resolved_flux_unit, wave_unit_label=resolved_wave_unit,
            list_wboundaries_extent=wave_boundaries_extent, issue_counts=issue_counts,
        )

        # Decision 2: each line's own fit-residual noise decides detection now, not the
        # pre-fit MAD screen -- same 3-sigma test Rotational Diagram Map uses.
        by_wavelength = {round(f['wavelength'], 9): f for f in per_line_fits}
        flux = 0.0
        for idx in detected_target.index:
            fit = by_wavelength.get(round(float(detected_target.loc[idx, 'line']), 9))
            if fit is None or not fit['success'] or fit.get('noise_std') is None:
                detected_lines.loc[idx, 'disposition'] = 0
                detected_target.loc[idx, 'disposition'] = 0
                continue
            if fit['area'] < gaussian_flux_upper_limit(fit['noise_std'], fit['catalog_sigma']):
                detected_lines.loc[idx, 'disposition'] = 0
                detected_target.loc[idx, 'disposition'] = 0
                continue
            flux += fit['area']

        by_wavelength_contam = {round(f['wavelength'], 9): f for f in per_contam_fits}
        contam_flux = 0.0
        for idx in detected_contam.index:
            fit = by_wavelength_contam.get(round(float(detected_contam.loc[idx, 'line']), 9))
            if fit is None or not fit['success'] or fit.get('noise_std') is None:
                detected_contam.loc[idx, 'disposition'] = 0
                continue
            if fit['area'] < gaussian_flux_upper_limit(fit['noise_std'], fit['catalog_sigma']):
                detected_contam.loc[idx, 'disposition'] = 0
                continue
            contam_flux += fit['area']
    else:
        flux, contam_flux, mean_cont = 0, 0, np.nanmedian(spectrum_flux)
        residuals = pd.DataFrame({'wave': spectrum_wave, 'residual': np.zeros_like(spectrum_flux)})
        continuum_curve = pd.DataFrame({'wave': spectrum_wave, 'continuum': np.full_like(spectrum_flux, np.nan)})
        detected_target = pd.DataFrame()

    # Calculate mean wavelength of detected target lines for flux conversion
    mean_detected_wavelength = np.nan
    if len(detected_target) > 0 and 'line' in detected_target.columns:
        detected_co_only = detected_target[detected_target['disposition'] == 1]
        if len(detected_co_only) > 0:
            mean_detected_wavelength = np.mean(detected_co_only['line'].values)

    # contam_flux needs its own reference wavelength (a pixel can have a contaminant
    # but no target lines). Post-fit filtering above can now zero out some rows here too.
    mean_detected_contam_wavelength = np.nan
    if len(detected_contam) > 0 and 'line' in detected_contam.columns:
        contam_detected_only = detected_contam[detected_contam['disposition'] == 1]
        if len(contam_detected_only) > 0:
            mean_detected_contam_wavelength = np.mean(contam_detected_only['line'].values)

    # conversion -- flux and contam_flux each convert off their own detections, not
    # gated on the other one having succeeded.
    flux_cgs = _to_cgs(flux, mean_detected_wavelength)
    if flux_cgs is not None:
        flux = flux_cgs
    contam_flux_cgs = _to_cgs(contam_flux, mean_detected_contam_wavelength)
    if contam_flux_cgs is not None:
        contam_flux = contam_flux_cgs

    # continuum_curve so far only holds fit_glines' own per-chunk baseline (a + b*wave), fit
    # against the ALREADY continuum-subtracted spectrum.
    if continuum_model is not None:
        continuum_curve = continuum_curve.copy()
        continuum_curve['continuum'] = continuum_model + continuum_curve['continuum'].fillna(0.0).values

    return {
        'flux': flux,
        'contam_flux': contam_flux,
        'mean_continuum': mean_cont,
        'detected_lines': detected_lines,
        'detected_contam': detected_contam,
        'residuals': residuals,
        'continuum_curve': continuum_curve,
        'flux_unit': flux_unit_label,
        'mean_detected_wavelength': mean_detected_wavelength
    }


# ================== Full Cube Processing ==================

def create_flux_map(cube_data, target_catalog, contam_catalog, n_jobs=None, progress_callback=None, cancel_flag=None,
                       wave_min=None, wave_max=None, excluded_wavelengths=None,
                       continuum_params=None):
    """
    Create a 2D map of total flux by extracting each pixel's spectrum and
    calling extract_flux_from_spectrum() on it, in parallel across rows.

    Args:
        cube_data (CubeData): Loaded cube; needs cube, wavelength, get_pixel_spectrum(x, y)
        target_catalog (pd.DataFrame): Target line catalog, any species (columns: line_wave_um, species, ...)
        contam_catalog (pd.DataFrame): Contaminating lines catalog (column: line_wave_um)
        n_jobs (int): Number of parallel worker threads for processing rows. None uses the CPU cores,
            at most 4: more threads were slower in a measurement of this work
        progress_callback (callable): Optional progress_callback(current, total)
        cancel_flag (object): Optional object with a `.cancelled` attribute, checked per pixel
        wave_min (float): Minimum wavelength to fit. Defaults to min of target_catalog
        wave_max (float): Maximum wavelength to fit. Defaults to max of target_catalog
        excluded_wavelengths (set or list): Wavelengths to exclude from flux calculation
        continuum_params (dict): Overrides for fit_auto_continuum()'s defaults, applied
            identically to every pixel

    Returns:
        result (dict): 'flux_map', 'contam_flux_map' (2D arrays, erg/s/cm2 if cube_data.header
            supports the conversion, else cube units; NaN where no line was detected),
            'detection_map'/'contam_detection_map'
            (2D line-count arrays), 'wavelength', 'header', 'wave_range' (actually used),
            'flux_unit' ('erg/s/cm2' if the conversion succeeded)

    Raises:
        ValueError: if cube_data has no cube loaded
        RuntimeError: if extraction fails outright, or no pixel could be extracted. A
            run where only some pixels fail gives a warning with the first error instead.
    """

    if cube_data.cube is None:
        raise ValueError("No cube loaded")

    # Get cube dimensions
    n_wave, n_y, n_x = cube_data.cube.shape
    wavelength = cube_data.wavelength
    
    # Strip units from wavelength if it's an astropy Quantity (convert to plain numpy array)
    wavelength, wave_unit = extract_units(wavelength)
    
    # Calculate wavelength range from target catalog (not full spectrum) for efficiency
    if wave_min is None:
        wave_min = target_catalog['line_wave_um'].min()
    if wave_max is None:
        wave_max = target_catalog['line_wave_um'].max()

    sys.stdout.flush()
    
    # Create output maps
    flux_map = np.full((n_y, n_x), np.nan, dtype=np.float32)
    contam_flux_map = np.full((n_y, n_x), np.nan, dtype=np.float32)
    detection_map = np.full((n_y, n_x), 0, dtype=np.int32)
    contam_detection_map = np.full((n_y, n_x), 0, dtype=np.int32)
    wavelength_map = np.full((n_y, n_x), np.nan, dtype=np.float32)  # Track mean detected wavelength per pixel
    
    print(f"[OK] Creating flux map: {n_y}x{n_x} pixels, {wave_min:.6f} - {wave_max:.6f} um")
    sys.stdout.flush()

    start_time = time.time()
    
    issue_counts = IssueCounter()

    # Thread-safe pixel counter for per-pixel progress updates
    pixel_counter = {'count': 0, 'ok': 0, 'failed': 0, 'first_error': None, 'lock': Lock()}
    total_pixels = n_y * n_x
    
    # This code does not compute wave_boundaries here. Each pixel detects a different set
    # of lines, so extract_flux_from_spectrum builds its own boundaries per call.

    def process_row(y_idx):
        """
        Extract and fit every pixel's spectrum in one cube row (thread-pool worker unit).

        Args:
            y_idx (int): Row index in the cube's spatial y-axis

        Returns:
            row (tuple): (y_idx, row_fluxes, row_contam_fluxes, row_detections,
                row_contam_detections, row_wavelengths), each a length-n_x array except y_idx
        """
        row_fluxes = np.full(n_x, np.nan, dtype=np.float32)
        row_contam_fluxes = np.full(n_x, np.nan, dtype=np.float32)
        row_detections = np.full(n_x, 0, dtype=np.int32)
        row_contam_detections = np.full(n_x, 0, dtype=np.int32)
        row_wavelengths = np.full(n_x, np.nan, dtype=np.float32)  # Track mean detected wavelength per pixel

        # DIAGNOSTIC: Count successes and failures
        num_success = 0
        num_failures = 0
        num_skipped = 0
        
        for x_idx in range(n_x):
            # Check cancellation flag at each pixel
            if cancel_flag and cancel_flag.cancelled:
                print(f"    Row {y_idx}: Cancellation requested, stopping pixel processing")
                break
            
            # Update pixel counter for progress reporting
            with pixel_counter['lock']:
                pixel_counter['count'] += 1
            try:
                # Step 1: Extract spectrum from cube for this pixel [REUSED: data_loader.get_pixel_spectrum]
                spectrum_flux = cube_data.get_pixel_spectrum(x_idx, y_idx)
                
                if spectrum_flux is None or np.all(np.isnan(spectrum_flux)):
                    num_skipped += 1
                    continue  # Skip pixels with no data
                
                # Step 2: Extract flux [FUNCTION: extract_flux_from_spectrum]
                result = extract_flux_from_spectrum(
                    wavelength, spectrum_flux, target_catalog, contam_catalog,
                    wave_min=wave_min, wave_max=wave_max,
                    do_duplicate_removal=True,
                    excluded_wavelengths=excluded_wavelengths,
                    continuum_params=continuum_params,
                    header=cube_data.header, wave_unit=cube_data.wave_unit,
                    issue_counts=issue_counts
                )
                
                # Filter detected lines by wavelength range
                if result is not None and len(result['detected_lines']) > 0:
                    result['detected_lines'] = result['detected_lines'][
                        (result['detected_lines']['line'] >= wave_min) &
                        (result['detected_lines']['line'] <= wave_max)
                    ]
                if result is not None and len(result['detected_contam']) > 0:
                    result['detected_contam'] = result['detected_contam'][
                        (result['detected_contam']['line'] >= wave_min) &
                        (result['detected_contam']['line'] <= wave_max)
                    ]

                if result is not None:
                    # Step 3: Store results in maps
                    row_wavelengths[x_idx] = result.get('mean_detected_wavelength', np.nan)  # Store wavelength for conversion

                    # Count detected target lines
                    n_detected = len(result['detected_lines'][result['detected_lines']['disposition'] == 1])
                    row_detections[x_idx] = n_detected

                    # Count detected contaminating lines
                    n_contam_detected = len(result['detected_contam'][result['detected_contam']['disposition'] == 1]) \
                        if len(result['detected_contam']) > 0 else 0
                    row_contam_detections[x_idx] = n_contam_detected

                    # A pixel with no accepted line has no measured flux. It stays NaN,
                    # because a 0.0 would count as a real value in the statistics and the display.
                    if n_detected > 0:
                        row_fluxes[x_idx] = result['flux']
                    if n_contam_detected > 0:
                        row_contam_fluxes[x_idx] = result['contam_flux']

                    num_success += 1
                    with pixel_counter['lock']:
                        pixel_counter['ok'] += 1
                else:
                    num_failures += 1
            
            except Exception as e:
                # One bad pixel must not stop the map. The count and the first error go
                # to the caller after the loop, so a full-cube failure is one message.
                with pixel_counter['lock']:
                    pixel_counter['failed'] += 1
                    if pixel_counter['first_error'] is None:
                        pixel_counter['first_error'] = f"pixel ({x_idx}, {y_idx}): {type(e).__name__}: {e}"
                num_failures += 1
                continue
            
            # Print pixel-level progress inside row (every 10 pixels)
            if (x_idx + 1) % max(1, n_x // 5) == 0:
                print(f"    Row {y_idx}: {x_idx + 1}/{n_x} pixels...")
        
        return y_idx, row_fluxes, row_contam_fluxes, row_detections, row_contam_detections, row_wavelengths
    
    # Process rows in parallel
    if n_jobs is None:
        n_jobs = default_worker_count(4)
    try:
        with ThreadPoolExecutor(max_workers=n_jobs) as executor:
            futures = [executor.submit(process_row, y) for y in range(n_y)]
            
            for i, future in enumerate(as_completed(futures)):
                # Check if cancellation was requested
                if cancel_flag and cancel_flag.cancelled:
                    print("[WARNING] Extraction cancelled by user - stopping all remaining tasks")
                    # Cancel remaining futures
                    for f in futures:
                        f.cancel()
                    # Force shutdown immediately
                    executor.shutdown(wait=False)
                    break
                
                try:
                    y_idx, row_fluxes, row_contam_fluxes, row_detections, row_contam_detections, row_wavelengths = future.result()
                    flux_map[y_idx, :] = row_fluxes
                    contam_flux_map[y_idx, :] = row_contam_fluxes
                    detection_map[y_idx, :] = row_detections
                    contam_detection_map[y_idx, :] = row_contam_detections
                    wavelength_map[y_idx, :] = row_wavelengths
                except CancelledError:
                    # A row cancelled before it started has nothing to store.
                    pass

                # Report actual pixel progress after each row
                if progress_callback:
                    with pixel_counter['lock']:
                        pixels_done = pixel_counter['count']
                    progress_callback(pixels_done, total_pixels)
                    
                # Print progress EVERY row (not just 10%)
                with pixel_counter['lock']:
                    pixels_done = pixel_counter['count']
                percent = 100 * pixels_done / total_pixels
                elapsed = time.time() - start_time
                rate = pixels_done / elapsed if elapsed > 0 else 0
                eta_sec = (total_pixels - pixels_done) / rate if rate > 0 else 0
                print(f"    Row {i+1}/{n_y}: {percent:.1f}% ({pixels_done}/{total_pixels}) in {elapsed:.1f}s, ETA {eta_sec:.1f}s")
                sys.stdout.flush()
    except Exception as e:
        raise RuntimeError(f"Flux extraction failed: {e}") from e

    if pixel_counter['failed']:
        failure_message = (f"{pixel_counter['failed']} of {total_pixels} pixels failed during extraction. "
                           f"First failure at {pixel_counter['first_error']}")
        if pixel_counter['ok'] == 0:
            raise RuntimeError(failure_message)
        warnings.warn(failure_message)

    for key, count in issue_counts.counts.items():
        print(f"[WARN] {count} {ISSUE_DESCRIPTIONS[key]}")

    end_time = time.time()
    print(f"\n>>> Flux map creation complete ({end_time - start_time:.1f}s)")
    print(f"    Valid pixels: {np.sum(~np.isnan(flux_map))}/{n_y * n_x}")
    # A map with no detection is all NaN, and nanmean or nanmax would warn about it.
    if np.any(~np.isnan(flux_map)):
        print(f"    Mean flux: {np.nanmean(flux_map):.4e}")
        print(f"    Max flux: {np.nanmax(flux_map):.4e}")
    else:
        print("    Mean flux: none (no pixel has a detected line)")
    if np.any(~np.isnan(contam_flux_map)):
        print(f"    Mean contam flux: {np.nanmean(contam_flux_map):.4e}")
        print(f"    Max contam flux: {np.nanmax(contam_flux_map):.4e}")
    else:
        print("    Mean contam flux: none (no pixel has a detected contaminating line)")
    print(f"    Total contam flux (sum over valid pixels): {np.nansum(contam_flux_map):.4e}")
    print(f"    Pixels with a contam detection: {np.sum(contam_detection_map > 0)}/{n_y * n_x}")
    
    # get units
    header = cube_data.header
    resolved_wave_unit = get_wave_unit(header, cube_data.wave_unit)
    resolved_flux_unit = _resolve_flux_unit(None, header)
    test_cgs = None
    if header is not None:
        test_cgs = integrated_flux_to_cgs(1.0, resolved_flux_unit, wavelength=(wave_min + wave_max) / 2.0,
                                           header=header, wave_unit=resolved_wave_unit)
    flux_unit_output = CGS_FLUX_NAME if test_cgs is not None else (resolved_flux_unit or 'UNKNOWN')
    print(f"    Flux map units: {flux_unit_output}")

    return {
        'flux_map': flux_map,
        'contam_flux_map': contam_flux_map,
        'detection_map': detection_map,
        'contam_detection_map': contam_detection_map,
        'wavelength': wavelength,
        'header': cube_data.header,
        'wave_range': (wave_min, wave_max),
        'flux_unit': flux_unit_output
    }
