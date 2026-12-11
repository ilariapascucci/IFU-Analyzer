"""
IFU Analyzer API - Non-GUI programmatic interface

This module provides a clean API for using IFU analysis functions without the GUI.
All functions in this module work as pure Python functions and can be imported
and used in scripts, Jupyter notebooks, or other Python applications.

Main Categories:
1. Data Loading        - Load FITS cubes and extract spectra
2. Gaussian Fitting    - Fit spectral lines with Gaussian profiles
3. Flux Analysis       - Extract target-line fluxes with continuum handling
4. Rotational Diagram  - Analyze H2 rotational temperatures from molecular transitions
5. Unit Conversion     - Convert between wavelength/velocity/frequency units
6. Line Catalogs       - Query and filter spectral line databases

Worked examples of every function are in notebooks/api_tutorial.ipynb.
"""

import os
import time
import warnings

import numpy as np
from astropy import units as u
from astropy.io import fits

from .unit_converter import _string_to_astropy_unit


def _spectrum_and_header(spectrum, header):
    """Split a spectrum into plain numbers and the header to fit with.
    A spectrum that carries a unit (an astropy Quantity, like cube.spectrum) gives its own unit,
    and the header gets that unit as BUNIT. A spectrum in Jy is then never read as MJy/sr
    because it came with the header of a cube.

    Args:
        spectrum (array-like or Quantity): Flux values, with or without a unit.
        header (astropy.io.fits.Header or None): FITS header that the user gave.

    Returns:
        result (tuple): (values, header). values is a float array. header is the given header,
            a copy of it with BUNIT set to the unit of the spectrum, or (if none was given)
            a new header that holds only that unit. A spectrum with no unit leaves the header as it is.
    """
    values = _as_float_array(spectrum)
    unit = getattr(spectrum, "unit", None)
    if unit is None or unit == u.dimensionless_unscaled:
        return values, header
    if header is None:
        header = fits.Header()
    elif _string_to_astropy_unit(header.get("BUNIT")) == unit:
        return values, header
    else:
        header = header.copy()
    header["BUNIT"] = unit.to_string()
    return values, header


def _as_float_array(values):
    """Return a plain float ndarray, stripping astropy units if present.
    load_cube returns cube.wavelength as a Quantity; arithmetic on a united
    array can silently produce NaN, so every entry point normalizes through this.

    Args:
        values: Quantity, scalar, list, or array to convert.

    Returns:
        arr (numpy.ndarray): Float array with units stripped.
    """
    return np.asarray(getattr(values, "value", values), dtype=float)


# --- Data Loading API ---

from .data_loader import CubeData

def load_cube(filename):
    """
    Load a FITS data cube from file.

    This function handles multi-instrument FITS files (MUSE, MIRI, NIRSpec)
    with automatic instrument detection.

    Args:
        filename (str): Path to FITS file

    Returns:
        CubeData: Object containing cube data, wavelength, WCS, and metadata

    Raises:
        ValueError: If instrument cannot be detected or file is invalid
    """
    cube = CubeData()
    cube.load_from_file(filename)
    return cube


def load_spectrum(filename, x_column=None, y_column=None, error_column=None, wave_unit=None,
                  flux_unit=None, medium=None, instrument=None, grating=None):
    """
    Load one spectrum from a text file (txt or csv) or a 1D FITS table, for example a JWST x1d file.
    This is the same as the GUI's "Load Spectrum" button.

    The file has a wavelength column, a flux column and an optional flux error column. The separator can
    be a tab, a comma, a semicolon or white space. Lines that start with "#" are comments. A file that
    "Save Spectrum" wrote gives its own units, instrument and column names. Any other text file needs wave_unit.
    If it was saved with a Doppler shift, cube.shift_factor holds that shift, as the window does.
    A FITS table gives the unit of each column. For an x1d file the flux is FLUX in Jy, unless y_column is
    SURF_BRIGHT (MJy/sr). The error column and the flux unit then follow the flux column.
    The object has no cube. cube.spectrum, cube.wavelength, cube.header and cube.spectrum_error work as
    they do for a cube, so fit_auto_continuum and fit_gaussian take them in the same way.

    Args:
        filename (str): Path to the text file or the FITS file
        x_column (str or int): Name or index of the wavelength column. None uses the guess from the column names.
        y_column (str or int): Name or index of the flux column. None uses the guess.
        error_column (str, int or False): Name or index of the flux error column. None uses the guess.
            False means that no column is the error.
        wave_unit (str): 'um', 'nm' or 'Angstrom'. Needed if the file does not give it. nm is converted to um.
        flux_unit (str): Flux unit, for example 'Jy'. None uses the file's unit, or leaves it unknown.
        medium (str): 'air' or 'vacuum'. None uses the file's value, or leaves it unknown.
        instrument (str): 'MIRI', 'NIRSpec' or 'MUSE'. It gives the resolving power for the multi-Gaussian fit.
        grating (str): NIRSpec grating, for example 'G395H'. Needed for the resolving power of NIRSpec.

    Returns:
        CubeData: Object with spectrum, wavelength, wave_unit, flux_unit, header and spectrum_error.
        cube is None.

    Raises:
        ValueError: If a column or unit is not valid, wave_unit is missing, or fewer than 10 usable rows are left
        OSError: If the file cannot be opened
    """
    from .spectrum_file import column_flux_unit, default_settings, read_spectrum_file, suggest_error_column

    table = read_spectrum_file(filename)
    settings = default_settings(table)
    settings.pop("complete")

    def column_index(column):
        """Turn a column name or index into an index.

        Args:
            column (str or int): Column name, or index counted from 0

        Returns:
            index (int): Column index

        Raises:
            ValueError: If no column has this name
        """
        if isinstance(column, str):
            names = [name.lower() for name in table.column_names]
            if column.lower() not in names:
                raise ValueError(f"No column is named {column!r}. The columns are {table.column_names}.")
            return names.index(column.lower())
        return int(column)

    if x_column is not None:
        settings["x_index"] = column_index(x_column)
    if y_column is not None:
        settings["y_index"] = column_index(y_column)
        # A FITS table gives a unit for each column, so the unit and the error column follow the flux column.
        settings["flux_unit"] = column_flux_unit(table, settings["y_index"]) or settings["flux_unit"]
        paired = suggest_error_column(table, settings["y_index"])
        if paired is not None:
            settings["error_index"] = paired
    if error_column is False:
        settings["error_index"] = None
    elif error_column is not None:
        settings["error_index"] = column_index(error_column)

    if wave_unit is not None:
        settings["wave_unit"] = wave_unit
    elif "wave_unit" not in table.metadata:
        raise ValueError("The file does not give its wavelength unit. Give wave_unit: 'um', 'nm' or 'Angstrom'.")
    if flux_unit is not None:
        settings["flux_unit"] = flux_unit
    if medium is not None:
        settings["medium"] = medium
    if instrument is not None:
        settings["instrument"] = instrument
    if grating is not None:
        settings["grating"] = grating

    cube = CubeData()
    for note in cube.load_from_table(table, settings):
        warnings.warn(note)
    return cube


# --- Fit File API ---

def load_fit(filename, wavelength=None, spectrum=None):
    """
    Load a Gaussian fit file that "Save Fit" (or the save_path of fit_gaussian and fit_multi_gaussian) wrote.
    It gives the fit back as it was, with no new fit. This is the same as the GUI's "Load Fit"
    (single line) and "Load Fits" (multi-Gaussian) buttons.

    Args:
        filename (str): Path to the fit file
        wavelength (array-like): Wavelengths of the spectrum that the fit goes on. None uses the
            wavelengths in the file. Given wavelengths must be the wavelengths of the file.
        spectrum (array-like or Quantity): Flux of the spectrum. None uses the flux in the file. A Quantity gives
            its unit, which must be the unit of the file.

    Returns:
        dict: 'fit_type' ('single' or 'multi'), 'lines' (list of dicts with 'kind' ('line', 'contaminant' or
            'skipped'), 'line' (catalog data) and 'result' (GaussianFitResult), in the order of the file),
            'markers' (the fit markers of a single fit), 'tab', 'wave_unit', 'flux_unit', 'baseline_source',
            'wavelength', 'spectrum', 'fit' and 'baseline' (arrays), and 'notes' (warnings, may be empty).

    Raises:
        ValueError: If the file has no fit parameters (a file from an older version), the wavelengths
            are not the wavelengths of the file (a Doppler shift gives this error), or the flux unit of
            the spectrum is not the flux unit of the file.
        OSError: If the file cannot be opened
    """
    from .fit_file import read_fit_file, rebuild_fit

    fit_file = read_fit_file(filename)
    wl = fit_file.wavelength if wavelength is None else _as_float_array(wavelength)
    sp = fit_file.original if spectrum is None else _as_float_array(spectrum)
    unit = getattr(spectrum, "unit", None)
    rebuilt = rebuild_fit(fit_file, wl, sp, flux_unit=None if unit is None else unit.to_string())
    for note in rebuilt['notes']:
        warnings.warn(note)
    return {
        'fit_type': fit_file.fit_type, 'lines': rebuilt['entries'], 'markers': fit_file.markers,
        'tab': fit_file.tab, 'wave_unit': fit_file.wave_unit, 'flux_unit': fit_file.flux_unit,
        'baseline_source': fit_file.baseline_source, 'wavelength': wl, 'spectrum': sp,
        'fit': fit_file.fit, 'baseline': fit_file.baseline, 'notes': rebuilt['notes'],
    }


# --- Region Extraction API ---

def extract_pixel_spectrum(cube, x, y):
    """Extract the 1D spectrum at a single spatial pixel. This is the same
    lookup the GUI uses; prefer it over indexing cube.cube directly, since
    it always applies the correct (wavelength, y, x) axis order.

    Args:
        cube (CubeData): Loaded cube, as returned by load_cube()
        x (int): X pixel coordinate (0-based)
        y (int): Y pixel coordinate (0-based)

    Returns:
        astropy.units.Quantity: 1D spectrum at (x, y), same length as cube.wavelength. It is the flux
        of that pixel in Jy for a cube in MJy/sr (the cube value times the pixel solid angle), the same
        as the GUI shows, and the unit goes with the data.
    """
    raw = cube.get_pixel_spectrum(x, y)
    return None if raw is None else cube.with_spectrum_unit(cube.to_spectrum_units(raw))


def extract_region_spectrum(cube, mask):
    """Extract the summed spectrum over an arbitrary spatial region, the same
    sum the GUI shows for region selections (each reduces to a 2D
    boolean mask). A NaN pixel adds 0 to the sum instead of giving NaN.

    Args:
        cube (CubeData): Loaded cube, as returned by load_cube()
        mask (numpy.ndarray): 2D boolean array matching the cube's spatial
            shape (cube.cube.shape[1:]); True marks pixels inside the region

    Returns:
        astropy.units.Quantity: 1D summed spectrum of the masked pixels. It is a flux in Jy for a cube in MJy/sr
        (the sum times the pixel solid angle), the same as the GUI shows, and the unit goes with the data.
    """
    raw = cube.compute_region_spectrum(mask)
    return None if raw is None else cube.with_spectrum_unit(cube.to_spectrum_units(raw))


# --- Continuum Fitting API ---

from .flux_map_extractor import fit_auto_continuum as _fit_auto_continuum, automatic_lines, CALLER_LINES

def fit_auto_continuum(wavelength, flux, **kwargs):
    """Fit continuum to a spectrum using automatic peak detection: the same
    method the GUI uses, detecting emission peaks and fitting a smooth continuum
    through the remaining points. Mask absorption features with mask_ranges.

    Args:
        wavelength (array-like): Wavelength/frequency values
        flux (array-like): Flux values

    Keyword Args:
        window_size (int): Size of median filter window (default 51, must be odd)
        sigma_threshold (float): Prominence threshold in sigma (default 2.0)
        peak_width (int): Minimum width of peaks in pixels (default 1)
        peak_distance (int): Minimum distance between peaks (default 3)
        peak_exclusion (int): Pixels to exclude on each side of peak (default 3)
        iterations (int): Iterative clipping iterations (default 2)
        smoothing_factor (float): Spline smoothing divisor (default 5). A higher value follows the
            data more closely. The smoothing follows the noise of the spectrum, so it does not
            depend on the flux unit.
        mask_ranges (list): (low, high) wavelength pairs, in the unit of wavelength (default None).
            The points in these ranges are not used to fit the continuum. The continuum crosses
            a masked range as a smooth curve between its two sides. The same key works in the
            continuum_params of save_continuum_cubes, extract_flux and create_flux_map.

    Returns:
        array or Quantity: Fitted continuum values matching input wavelength array. If flux is an
        astropy Quantity (like cube.spectrum, which is in Jy), the continuum has the same unit, so
        spectrum - continuum works. A plain array in gives a plain array out.

    Raises:
        ValueError: if a masked range is not valid, or if fewer than 10 points are outside the masked ranges
    """
    continuum = _fit_auto_continuum(
        _as_float_array(wavelength), _as_float_array(flux), **kwargs
    )
    unit = getattr(flux, "unit", None)
    if unit is None or unit == u.dimensionless_unscaled:
        return continuum
    return continuum * unit


from .flux_map_extractor import (
    mask_file_lines as _mask_file_lines, read_mask_file as _read_mask_file,
    move_masks_to_axis as _move_masks_to_axis, merge_mask_ranges as _merge_mask_ranges,
)

def _mask_axis(cube, wave_unit, shift_factor):
    """Give the wavelength unit and the Doppler shift of the axis of a masks file. The window
    takes them from its spectrum, so the API does not guess the shift.

    Args:
        cube (CubeData): Loaded cube or spectrum, or None.
        wave_unit (str): Unit that the caller gave, or None.
        shift_factor (float): Shift factor that the caller gave, or None.

    Returns:
        axis (tuple): (wave_unit, shift_factor)

    Raises:
        ValueError: Neither cube nor shift_factor is given.
    """
    if cube is None and shift_factor is None:
        raise ValueError("Give cube, or shift_factor (1.0 if the wavelengths are not shifted).")
    if cube is not None:
        wave_unit = cube.wave_unit if wave_unit is None else wave_unit
        shift_factor = getattr(cube, 'shift_factor', 1.0) if shift_factor is None else shift_factor
    return wave_unit, float(shift_factor)


def save_continuum_masks(filename, mask_ranges, wave_unit=None, shift_factor=None, cube=None):
    """Save masked wavelength ranges of the automatic continuum to a tab-separated text file.
    This is the same file as the GUI's Save Masks button writes. The file gives the wavelength unit
    and the Doppler shift factor, so load_continuum_masks can put the ranges on the right axis.

    Args:
        filename (str): Path of the text file to write
        mask_ranges (list): (low, high) wavelength pairs, in wave_unit
        wave_unit (str, optional): Wavelength unit of the pairs, for example 'um' or 'Angstrom'.
            None uses the unit of cube. Without cube it writes "Unknown", and a load then cannot convert units.
        shift_factor (float, optional): Doppler shift factor of the wavelength axis. It is 1.0 if the axis is
            not shifted. A Doppler shift of v km/s in the GUI gives a factor of 1 / (1 + v/c).
        cube (CubeData, optional): The cube or spectrum of the ranges. It gives the unit and the shift, as the
            window takes them from its spectrum. Give cube or shift_factor

    Returns:
        None

    Raises:
        ValueError: if a masked range is not valid, or neither cube nor shift_factor is given
        OSError: if the file cannot be written
    """
    wave_unit, shift_factor = _mask_axis(cube, wave_unit, shift_factor)
    lines = _mask_file_lines(mask_ranges, wave_unit, shift_factor)
    with open(filename, "w") as f:
        f.write("\n".join(lines) + "\n")


def load_continuum_masks(filename, wave_unit=None, shift_factor=None, cube=None):
    """Load masked wavelength ranges from a text file that save_continuum_masks or the GUI wrote.
    The ranges are moved onto the axis you give. If the file was saved in another unit, or with
    another Doppler shift, the ranges stay on the same part of the spectrum.

    Args:
        filename (str): Path of the masks file
        wave_unit (str, optional): Wavelength unit of the spectrum that you use the ranges on, for
            example 'um'. None uses the unit of cube, or keeps the unit of the file.
        shift_factor (float, optional): Doppler shift factor of the wavelength axis of that spectrum.
            It is 1.0 if the axis is not shifted. A file that gives no shift factor is not moved.
        cube (CubeData, optional): The cube or spectrum that you use the ranges on. It gives the unit and the
            shift, as the window takes them from its spectrum. Give cube or shift_factor

    Returns:
        list: Sorted (low, high) tuples of float on your axis, ready for mask_ranges in fit_auto_continuum.

    Raises:
        OSError: if the file cannot be opened
        ValueError: if the file has no range or a bad line, if its unit is not the same kind of
            unit as wave_unit, or neither cube nor shift_factor is given
    """
    wave_unit, shift_factor = _mask_axis(cube, wave_unit, shift_factor)
    ranges, file_unit, file_shift = _read_mask_file(filename)
    moved = _move_masks_to_axis(ranges, file_unit, file_shift,
                                file_unit if wave_unit is None else wave_unit, shift_factor)
    return _merge_mask_ranges(moved)


from .fit_file import check_same_flux_unit as _check_same_flux_unit
from .custom_continuum import (
    snap_points as _snap_points,
    skipped_lines_text as _skipped_lines_text,
    spline_continuum as _spline_continuum,
    write_points_file as _write_points_file,
    read_points_file as _read_points_file,
)

def select_continuum_points(wavelength, flux, wavelengths):
    """Find the points of a custom continuum at some wavelengths, as clicks in the GUI do. A click
    in the GUI gives the sample of the spectrum that is nearest to the click, with the flux of that
    sample. This function gives the same points for the wavelengths that you choose.

    Args:
        wavelength (array-like): Wavelength values of the spectrum. Quantities are accepted; their
            units are stripped.
        flux (array-like or Quantity): The spectrum, with the same length as wavelength. The numbers
            of a Quantity are used in its own unit, so the points are in that unit.
        wavelengths (array-like): The wavelengths where you would click, in the unit of ``wavelength``.

    Returns:
        list: (wavelength, flux) tuples of float, one for each wavelength you gave, ready for
        fit_custom_continuum and save_continuum_points.

    Raises:
        ValueError: if wavelength and flux have different shapes, or the nearest sample has no flux
    """
    return _snap_points(_as_float_array(wavelength), _as_float_array(flux), wavelengths)


def fit_custom_continuum(wavelength, flux, points):
    """Fit a custom continuum through points that you give. This is the "Select Points" and
    "Fit Continuum" tools of the GUI for one spectrum. The continuum is a natural cubic spline
    through the points. It is not fitted to the flux, so the flux is used only for its unit.
    The points of the GUI are samples of the spectrum. To get the same points from wavelengths,
    use select_continuum_points.

    Args:
        wavelength (array-like): Wavelength values where the continuum is evaluated, in the unit
            of the spectrum axis. Astropy Quantities are accepted; their units are stripped.
        flux (array-like or Quantity): The spectrum, with the same length as wavelength. Only its unit
            is used.
        points (array-like): (wavelength, flux) pairs, at least 3. The wavelength is in the unit of
            ``wavelength``. The flux is in the unit of ``flux``. In the GUI, you click these points on
            the spectrum.

    Returns:
        array or Quantity: Continuum values, one for each wavelength value. If flux is an astropy
        Quantity (like cube.spectrum, which is in Jy), the continuum has the same unit, so
        spectrum - continuum works. A plain array in gives a plain array out. The spline goes
        beyond the first and the last point, as in the GUI.

    Raises:
        ValueError: if there are fewer than 3 points, a value is not finite, two points have the same
            wavelength, or flux and wavelength do not have the same length
    """
    wl = _as_float_array(wavelength)
    if np.shape(flux) != wl.shape:
        raise ValueError(f"flux has the shape {np.shape(flux)}, but wavelength has the shape {wl.shape}.")
    continuum = _spline_continuum(wl, points)
    unit = getattr(flux, "unit", None)
    if unit is None or unit == u.dimensionless_unscaled:
        return continuum
    return continuum * unit


def save_continuum_points(filename, points, flux_unit=None):
    """Save the points of a custom continuum to a text file. This is the same file as the GUI's
    Save Points button writes. The file gives the flux unit, so a load can check it.

    Args:
        filename (str): Path of the text file to write
        points (array-like): (wavelength, flux) pairs, in the unit of the spectrum axis and of the spectrum
        flux_unit (str or astropy unit, optional): Flux unit of the points, for example 'Jy' or
            cube.spectrum.unit. None writes "Unknown", and a load then cannot check the unit.

    Returns:
        None

    Raises:
        ValueError: if there is no point, or a value is not finite
        OSError: if the file cannot be written
    """
    unit_text = flux_unit if flux_unit is None or isinstance(flux_unit, str) else flux_unit.to_string()
    _write_points_file(filename, points, unit_text)


def load_continuum_points(filename, flux_unit=None):
    """Load the points of a custom continuum from a text file that save_continuum_points or the
    GUI wrote. The points are in the unit that the file gives. They are not converted.

    Args:
        filename (str): Path of the points file
        flux_unit (str or astropy unit, optional): Flux unit of the spectrum that you use the points
            on, for example cube.spectrum.unit. If the file states another unit, this function
            raises an error. If the file states no unit, a warning is raised. None does not check.

    Returns:
        list: (wavelength, flux) tuples of float, ready for fit_custom_continuum. A line that is not
        'wavelength, flux' is skipped, and a warning lists the skipped lines, as the GUI does.

    Raises:
        OSError: if the file cannot be opened
        ValueError: if the file has no valid point, or its flux unit is not the unit of the spectrum
    """
    points, file_unit, skipped = _read_points_file(filename)
    if skipped:
        warnings.warn(f"{filename}: " + _skipped_lines_text(skipped))
    if flux_unit is not None:
        unit_text = flux_unit if isinstance(flux_unit, str) else flux_unit.to_string()
        _check_same_flux_unit(file_unit, unit_text, what="points file")
        if file_unit is None:
            warnings.warn(f"{filename} does not give its flux unit. The points are used as {unit_text}.")
    return points


from .flux_map_extractor import NONE_LINES as _NONE_LINES, custom_lines as _custom_lines
from .spectrum_file import (
    plotted_description as _plotted_description,
    spectrum_header_lines as _spectrum_header_lines,
    write_spectrum_file as _write_spectrum_file,
)

def save_spectrum(filename, cube, spectrum=None, wavelength=None, continuum=None, error=None, spaxels=None,
                  continuum_params=None, continuum_points=None, subtract_continuum=False, divisor=1.0,
                  shift_factor=None, tab='full'):
    """Save a spectrum to a tab-separated text file. This is the same file as the GUI's Save Spectrum
    button writes. The columns are wavelength, original, continuum, subtracted and plotted, and error if
    you give one. The header gives the units, the instrument, the continuum and how the plotted column was
    made. load_spectrum and the GUI can read the file again.

    Args:
        filename (str): Path of the text file to write
        cube (CubeData): The cube that the spectrum comes from, as load_cube returns it. It gives the
            wavelength unit, the instrument, the source file and the header.
        spectrum (array-like or Quantity, optional): Flux values, for example from extract_region_spectrum.
            None uses cube.spectrum, the sum of the whole cube. A Quantity gives its own flux unit.
        wavelength (array-like, optional): Wavelength values of the spectrum, in the unit of cube.wave_unit.
            None uses cube.wavelength. Give it if you shifted or cut the spectrum.
        continuum (array-like or Quantity, optional): The fitted continuum, with the same length as the
            spectrum. None writes NaN in the continuum and subtracted columns.
        error (array-like, optional): Flux error of each point, in the unit of the spectrum. It adds an
            error column.
        spaxels (str, optional): Sentence for the header that says which spaxels the spectrum sums over,
            for example "sum over 120 spaxels in the selected region". None writes the whole cube for the
            default spectrum, and "not recorded" for a spectrum that you give.
        continuum_params (dict, optional): The keyword arguments that you gave to fit_auto_continuum, for the
            header, for example {'sigma_threshold': 2.0}. Use {} for the default settings.
        continuum_points (list, optional): The (wavelength, flux) points that you gave to
            fit_custom_continuum, for the header. Give only one of continuum_params and continuum_points.
            With neither, the header says that the caller supplied the continuum.
        subtract_continuum (bool, optional): True to subtract the continuum in the plotted column, as the
            GUI does when Subtract Continuum is on. It needs a continuum.
        divisor (float, optional): The number that the plotted column is divided by. 1.0 does not
            normalize. The GUI divides by the peak of the spectrum when Normalize is on.
        shift_factor (float, optional): Doppler shift factor of the wavelength axis, for the header. None uses
            the shift of the cube (cube.shift_factor, which apply_doppler_shift changes), 1.0 if there is none.
        tab (str, optional): The spectrum tab that the file says it comes from: 'full', 'left' or 'right'.

    Returns:
        None

    Raises:
        ValueError: if the arrays have different lengths, subtract_continuum has no continuum, the divisor
            is not a positive number, tab is not 'full', 'left' or 'right', or both continuum_params and
            continuum_points are given
        OSError: if the file cannot be written
    """
    if tab not in ('full', 'left', 'right'):
        raise ValueError(f"tab must be 'full', 'left' or 'right', not {tab!r}.")
    if continuum_params is not None and continuum_points is not None:
        raise ValueError("Give only one of continuum_params and continuum_points.")
    if not np.isfinite(divisor) or divisor <= 0:
        raise ValueError(f"divisor must be a positive number, not {divisor}.")
    default_spectrum = spectrum is None
    if default_spectrum:
        spectrum = cube.spectrum
    wl = _as_float_array(cube.wavelength if wavelength is None else wavelength)
    original = _as_float_array(spectrum)
    unit = getattr(spectrum, "unit", None)
    flux_unit = unit.to_string() if unit is not None else (getattr(cube, 'spectrum_flux_unit', '') or 'Unknown')
    if continuum is not None:
        if unit is not None and getattr(continuum, "unit", None) is not None:
            continuum = continuum.to(unit)
        continuum = _as_float_array(continuum)
    if error is not None:
        error = _as_float_array(error)
    for name, values in (("wavelength", wl), ("continuum", continuum), ("error", error)):
        if values is not None and values.shape != original.shape:
            raise ValueError(f"{name} has the shape {values.shape}, but the spectrum has the shape {original.shape}.")
    if subtract_continuum and continuum is None:
        raise ValueError("subtract_continuum needs a continuum.")

    if shift_factor is None:
        shift_factor = getattr(cube, 'shift_factor', 1.0)
    trace = original - continuum if subtract_continuum else original
    plotted = trace / divisor
    plotted_text = _plotted_description(subtract_continuum, divisor, "given by the caller", False)

    if continuum is None:
        continuum_lines = _NONE_LINES
    elif continuum_points is not None:
        continuum_lines = _custom_lines(continuum_points)
    elif continuum_params is not None:
        continuum_lines = automatic_lines(continuum_params)
    else:
        continuum_lines = CALLER_LINES
    if spaxels is None:
        if default_spectrum and cube.cube is not None:
            n_y, n_x = [n for i, n in enumerate(cube.cube.shape) if i != cube.spec_axis]
            spaxels = f"sum over all {n_y} x {n_x} spaxels"
        else:
            spaxels = "the whole spectrum of the file" if default_spectrum else "not recorded"

    header_lines = _spectrum_header_lines(
        tab, spaxels, getattr(cube, 'wave_unit', None) or "Unknown", flux_unit, plotted_text, divisor,
        shift_factor, continuum_lines, has_error=error is not None, header=getattr(cube, 'header', None),
        instrument=getattr(cube, 'instrument', None), filename=getattr(cube, 'filename', None))
    _write_spectrum_file(filename, header_lines, wl, original, continuum, plotted, error)
    print(f"[OK] Saved the spectrum to {filename}")


from .continuum_cube import export_continuum_cubes as _export_continuum_cubes_internal

def save_continuum_cubes(cube_data, continuum_path, contsub_path, continuum_params=None,
                         anchor_wavelengths=None, n_jobs=None, region_mask=None):
    """Fit the continuum at every pixel, then save two cubes: the continuum
    and the continuum-subtracted (line-only) cube. The same as the GUI's
    Save Continuum Cubes button. The two cubes always sum to the original.

    Two methods: automatic (the default), or anchor_wavelengths, the same
    wavelengths you would click in the GUI's Custom Continuum tool. With
    anchors, each pixel gets a cubic spline through its own flux at the
    anchors (median of +/- 7 instrumental sigma, clipped at 3 sigma), held
    flat beyond the first and last anchor. Scripts that call this need an
    ``if __name__ == "__main__":`` guard on Windows/macOS.

    Args:
        cube_data (CubeData): Loaded cube from load_cube()
        continuum_path (str): Output FITS path of the continuum cube
        contsub_path (str): Output FITS path of the continuum-subtracted cube
        continuum_params (dict, optional): Override the fit_auto_continuum() keyword
            arguments (window_size, sigma_threshold, peak_width, peak_distance,
            peak_exclusion, iterations, smoothing_factor). The same values
            apply to every pixel. If None, uses the defaults. Not allowed
            together with anchor_wavelengths.
        anchor_wavelengths (array-like, optional): At least 3 wavelengths, in the
            units of cube_data.wavelength. If given, uses the anchor method
            instead of the automatic one.
        n_jobs (int, optional): Number of worker processes (default: auto-detect
            CPUs, capped by available memory)
        region_mask (array-like, optional): Boolean mask of the image, as the Left or
            Right tab gives it. Only its pixels are fitted, and the others are NaN.

    Returns:
        int: Number of pixels that have data but got no continuum (automatic: too
            few valid points; anchors: fewer than 3 valid anchors). They are
            NaN in both cubes.
    """
    return _export_continuum_cubes_internal(
        cube_data, continuum_path, contsub_path,
        continuum_params=continuum_params, anchor_wavelengths=anchor_wavelengths, n_jobs=n_jobs,
        region_mask=region_mask,
    )


# --- Gaussian Fitting API ---

from .gaussian_fitter import (
    DEFAULT_DETECTION_SIGMA,
    GaussianFitResult,
    velocity_shift_reason,
    gaussian_map_velocity as _gaussian_map_velocity,
    MIN_NOISE_POINTS,
    fit_gaussian_to_line,
    fit_gaussians_per_pixel as _fit_gaussians_per_pixel_internal,
    mask_map_results as _mask_map_results,
    write_residual_cube_fits as _write_residual_cube_fits,
    save_gaussian_fit as _save_gaussian_fit_internal,
)
from .flux_map_extractor import (
    fit_hitran_lines_collective as _fit_hitran_lines_internal,
    save_gaussian_parameters as _save_gaussian_parameters_internal,
)
from .line_catalog import (
    fetch_hitran_data, multiple_species_message as _multiple_species_message,
    nearest_line_in_range as _nearest_line_in_range,
)
from .fit_file import fit_header_lines as _fit_header_lines, single_fit_lines as _single_fit_lines
from .unit_converter import clean_wave_unit as _clean_wave_unit, wave_range_um as _wave_range_um
from .utils import detect_instrument_from_header as _detect_instrument_from_header
from .flux_map_extractor import contaminants_in_range as _contaminants_in_range
from .result_text import (
    BASELINE_FITTED, BASELINE_STRAIGHT, gaussian_fit_report as _gaussian_fit_report,
    multi_gaussian_fit_report as _multi_gaussian_fit_report, rotational_diagram_text as _rotational_diagram_text,
    region_note as _region_note,
    region_result_text as _region_result_text, pixel_result_text as _pixel_result_text,
    gaussian_map_statistics_text as _gaussian_map_statistics_text, flux_map_statistics_text as _flux_map_statistics_text,
    rot_diagram_map_statistics_text as _rot_diagram_map_statistics_text,
    line_flux_map_statistics_text as _line_flux_map_statistics_text, pixel_fit_text as _pixel_fit_text,
)

def _continuum_header_lines(continuum_params, continuum_points):
    """Make the lines of a saved file that say how a given continuum was made.
    These are the words that the window writes for Fit Continuum and the custom continuum.

    Args:
        continuum_params (dict): The settings given to fit_auto_continuum, or None.
        continuum_points (list): The points given to fit_custom_continuum, or None.

    Returns:
        lines (list): The lines of text, without "#".

    Raises:
        ValueError: Both are given.
    """
    if continuum_params is not None and continuum_points is not None:
        raise ValueError("Give only one of continuum_params and continuum_points.")
    if continuum_points is not None:
        return _custom_lines(continuum_points)
    if continuum_params is not None:
        return automatic_lines(continuum_params)
    return list(CALLER_LINES)


def _fit_file_header(header, wave_unit, tab, extra_lines, shift_factor):
    """Make the units and comment lines of a fit or parameter file, as the window writes them.
    The instrument comes from the header, and the tab is the spectrum that was fitted.

    Args:
        header (astropy.io.fits.Header): Header of the spectrum, or None.
        wave_unit (str): Wavelength unit, or None.
        tab (str): 'full', 'left' or 'right'.
        extra_lines (list): Lines about the fit, without "#".
        shift_factor (float): Doppler shift factor of the fitted wavelengths.

    Returns:
        arguments (dict): The keyword arguments wave_unit, flux_unit and header_lines of the writers.
    """
    instrument = None if header is None else _detect_instrument_from_header(header)
    return {"wave_unit": _clean_wave_unit(wave_unit) if wave_unit else None,
            "flux_unit": header.get("BUNIT") if header is not None else None,
            "header_lines": _fit_header_lines(instrument, tab, extra_lines, shift_factor)}


def _check_shift_factor(shift_factor):
    """Check a Doppler shift factor before it goes into a file.

    Args:
        shift_factor (float): The factor, for example cube.shift_factor.

    Returns:
        None

    Raises:
        ValueError: The factor is not a positive number.
    """
    if not (np.isfinite(shift_factor) and shift_factor > 0):
        raise ValueError(f"shift_factor must be a positive number, not {shift_factor!r}.")


def _check_tab(tab):
    """Check the name of a spectrum tab.
    The window has the tabs Full, Left Region and Right Region.

    Args:
        tab (str): The name.

    Returns:
        None

    Raises:
        ValueError: The name is not 'full', 'left' or 'right'.
    """
    if tab not in ("full", "left", "right"):
        raise ValueError(f"tab must be 'full', 'left' or 'right', not {tab!r}.")


def fit_gaussian(wavelength, spectrum, x1, x2, line_name=None, peak_x=None,
             header=None, wave_unit=None, save_path=None, parameters_path=None,
             continuum=None, noise_min=None, noise_max=None, continuum_params=None,
             continuum_points=None, tab='full', shift_factor=1.0):
    """Fit a Gaussian to an emission line in a spectrum, as Fit Gaussian does.
    x1, peak_x and x2 are the Fit Left, Peak and Fit Right markers of the window,
    and all three are necessary.

    Args:
        wavelength (array-like): Wavelength/frequency values. Astropy
            Quantities are accepted; their units are stripped.
        spectrum (array-like or Quantity): Flux values. A Quantity (like ``cube.spectrum``,
            which is in Jy for a cube in MJy/sr) gives its own unit, and that unit is used
            instead of the ``BUNIT`` of ``header``.
        x1 (float): Left boundary of the fitting region.
        x2 (float): Right boundary of the fitting region.
        line_name (str, optional): Descriptive label for the line. Not stored
            on the result; it exists for readability at the call site.
        peak_x (float): The Peak marker, the start value of the line center. It is necessary,
            as in the window.
        header (optional): FITS header used for unit conversion. Pass
            ``cube.header`` to match what the GUI produces.
        wave_unit (str, optional): Spectral axis unit, e.g. ``cube.wave_unit``.
        save_path (str, optional): If given, write a tab-separated text file with
            the columns wavelength, original spectrum, fit and original minus fit (the GUI's "Save Fit"
            file). The fit is NaN outside ``x1`` to ``x2``. Nothing is written, and a
            warning is raised, if the fit failed.
        parameters_path (str, optional): If given, write a tab-separated text file
            with the fitted parameters (the GUI's "Save Parameters" file). The same
            rule applies if the fit failed.
        continuum (array-like, optional): Pre-fitted continuum, same length as
            ``wavelength``. When given, it is the baseline of the fit, as in the GUI
            when a continuum is fitted for the spectrum. If None (default), the
            baseline is the straight line between the flux values at ``x1`` and ``x2``.
            The fit fails if the continuum has no value where the flux has data.
        noise_min (float, optional): One edge of a line-free noise region, in the unit of
            ``wavelength``. These are the "Noise Left" and "Noise Right" markers of the GUI.
            In a single-line fit, the noise region does not change the fitted numbers. The
            GUI uses it for the display of the normalized residual, and the Save Fit file
            records it. With only one of ``noise_min`` and ``noise_max``, no noise region is
            used and a warning says so, as the window drops a single noise marker. The two
            values can be in any order.
        noise_max (float, optional): The other edge of the noise region.
        continuum_params (dict, optional): The settings that made ``continuum`` with fit_auto_continuum,
            for the saved files. Use {} for the default settings.
        continuum_points (list, optional): The points that made ``continuum`` with fit_custom_continuum,
            for the saved files.
        tab (str): The spectrum that this is, for the saved files: 'full', 'left' or 'right'.
        shift_factor (float): The Doppler shift of ``wavelength``, for the saved files. Give
            ``cube.shift_factor`` after apply_doppler_shift. The window records it by itself.

    Returns:
        GaussianFitResult: Object with ``amplitude``, ``center``, ``sigma``,
        ``fwhm``, ``area``, ``area_unit``, ``area_native``, ``equivalent_width``,
        ``baseline_slope``, ``baseline_intercept``, ``baseline_source`` (the words of the report: "fitted continuum"
        or "straight line between the window edges"), ``r_squared``, ``success`` and ``message``.
        ``equivalent_width`` is the "Equivalent Width" of the GUI: ``area_native`` divided by the
        mean baseline of the fit, in the unit of ``wavelength``. It is NaN if the fit failed or the
        mean baseline is not above 0.
        ``fit_window``, ``peak_marker`` and ``noise_window`` keep the markers of the fit, and
        ``fit_gaussian_map(cube, fit)`` uses them.
        A window with fewer than 5 finite points gives ``success`` False, as in the GUI.

        ``area`` is in erg/s/cm^2 when the spectrum is in Jy (``header`` is not needed), or
        when it is in MJy/sr and ``header`` is supplied (MIRI, NIRSpec); otherwise it
        stays in flux*wavelength units.
        Check ``area_unit`` rather than assuming; it always states which.
        ``area_native`` is the unconverted value, which is what you want when
        dividing by a continuum measured in the cube's own units.

    Raises:
        ValueError: If ``peak_x`` is not given, no wavelength samples lie between ``x1`` and ``x2``,
            every flux value in that window is NaN, the noise region has fewer than 4 finite points,
            both continuum_params and continuum_points are given, tab is not known, or shift_factor
            is not a positive number.
    """
    wl = _as_float_array(wavelength)
    fl, header = _spectrum_and_header(spectrum, header)

    # Boundaries are not reordered for you -- the GUI rejects a mis-ordered
    # selection, and this must behave the same way.
    if x1 >= x2:
        raise ValueError(
            f"x1 ({x1}) must be less than x2 ({x2})."
        )

    if peak_x is None:
        raise ValueError("Give peak_x, the Peak marker. The window needs Fit Left, Peak and Fit Right.")
    _check_tab(tab)
    _check_shift_factor(shift_factor)
    in_window = (wl >= x1) & (wl <= x2)
    if not np.any(in_window):
        raise ValueError(
            f"No wavelength samples between {x1} and {x2}. "
            f"Spectrum covers {wl.min():.4f} to {wl.max():.4f}."
        )
    if np.all(np.isnan(fl[in_window])):
        raise ValueError(f"All flux values between {x1} and {x2} are NaN.")
    peak_x = float(peak_x)

    # The window drops a single noise marker. Here a warning says so.
    if (noise_min is None) != (noise_max is None):
        warnings.warn("Only one noise edge was given, so no noise region is used, as in the window.")
        noise_min = noise_max = None
    if noise_min is not None:
        noise_min, noise_max = min(noise_min, noise_max), max(noise_min, noise_max)
        n_noise = np.count_nonzero((wl >= noise_min) & (wl <= noise_max) & np.isfinite(fl))
        if n_noise < MIN_NOISE_POINTS:
            raise ValueError(
                f"Only {n_noise} finite point(s) between noise_min and noise_max. "
                f"The fit needs at least {MIN_NOISE_POINTS}. Move them further apart."
            )

    result = fit_gaussian_to_line(x1, x2, wl, fl, peak_x=peak_x,
                                  noise_min=noise_min, noise_max=noise_max,
                                  header=header, wave_unit=wave_unit,
                                  continuum=None if continuum is None else _as_float_array(continuum))
    result.baseline_source = BASELINE_FITTED if continuum is not None else BASELINE_STRAIGHT

    if save_path is not None or parameters_path is not None:
        if not result.success:
            warnings.warn(f"The fit failed ({result.message}), so no file was written")
        else:
            baseline_text = BASELINE_FITTED if continuum is not None else BASELINE_STRAIGHT
            continuum_lines = (_continuum_header_lines(continuum_params, continuum_points)
                               if continuum is not None else [])
            file_header = _fit_file_header(header, wave_unit, tab,
                                           _single_fit_lines(result, baseline_text, continuum_lines), shift_factor)
            entries = [{'kind': 'line', 'line': {}, 'result': result}]
            if save_path is not None:
                _save_gaussian_fit_internal(save_path, wl, fl, [], entries=entries, fit_type='single',
                                            markers={'fit_left': x1, 'peak': peak_x, 'fit_right': x2,
                                                     'noise_left': noise_min, 'noise_right': noise_max},
                                            **file_header)
                print(f"[OK] Saved the fit to {save_path}")
            if parameters_path is not None:
                _save_gaussian_parameters_internal(parameters_path, entries, **file_header)
                print(f"[OK] Saved the parameters to {parameters_path}")
    return result


class LineFits(list):
    """The result of fit_multi_gaussian: a list with one dict for each requested line.
    The attribute ``contaminants`` has the contaminating lines that were fit together with them,
    as {'line', 'result'} dicts. plot() draws them in grey, as the main window does.
    """

    contaminants = ()
    contam_loaded = False


def fit_multi_gaussian(wavelength, spectrum, molecule=None, wavelength_min=None, wavelength_max=None,
                     isotopologue=1, v_upper=None, v_lower=None,
                     header=None, wave_unit=None, continuum=None, contam_catalog=None,
                     save_path=None, parameters_path=None, excluded_wavelengths=None, lines=None,
                     mask_ranges=None, continuum_params=None, continuum_points=None, tab='full',
                     shift_factor=1.0):
    """Fit many lines together, as Multi-Gauss does. The lines come from HITRAN (molecule) or
    from a list that you give (lines). Every line and any contaminant in its chunk fit at the same
    time, so they do not claim the same flux twice.

    Args:
        wavelength (array-like): Wavelength/frequency values
        spectrum (array-like): Flux values
        molecule (str, optional): HITRAN molecule name, for example 'CO', 'H2O' or 'CH4'. Give molecule
            or lines
        wavelength_min (float, optional): Lower end in um, the λ min box. It sets the HITRAN search and
            which contaminating lines are near the range. With molecule, None uses the start of the
            spectrum. With lines, it is necessary
        wavelength_max (float, optional): Upper end in um, the λ max box. As wavelength_min
        isotopologue (int): Isotopologue number (default 1 for main isotope)
        v_upper (int, optional): Filter by upper vibrational level (e.g., 1 for v=1)
        v_lower (int, optional): Filter by lower vibrational level (e.g., 0 for v=0)
        header: FITS header. Required whenever any line is actually found -- each
            line's fit width comes from the instrument's real spectral resolution at
            that wavelength (MIRI/NIRSpec only), not a guess, so a missing header
            raises ValueError rather than silently fitting with the wrong width.
            Also used for the erg/s/cm2 conversion.
        wave_unit: Wavelength unit string, needed alongside header for the conversion.
        continuum (array-like, optional): Pre-fitted continuum, same length as
            wavelength, subtracted before fitting each line. If None, one is fitted
            automatically via ``fit_auto_continuum()`` -- the same fallback the GUI uses
            when you have not run Automatic Continuum interactively first.
        contam_catalog (pd.DataFrame, optional): Non-target lines (a 'line_wave_um'
            column, as ``load_contaminating_lines`` gives them) with their own components in
            the fit. As in the window, only the lines in the range, or within 4 line sigmas of
            it, are used. None (default) skips this.
        save_path (str, optional): If given, write a tab-separated text file with
            the columns wavelength, original spectrum, fit and original minus fit (the GUI's "Save Fit"
            file). The fit includes the contaminant lines and is NaN where no line
            was fitted. Nothing is written, and a warning is raised, if no line fit
            succeeded.
        parameters_path (str, optional): If given, write a tab-separated text file
            with one row for each line: the fitted parameters, the catalog data, and
            a flag for an unreliable area error (the GUI's "Save Parameters" file).
            Lines that could not be fit are listed as ``skipped`` with the reason.
            The same rule applies if no line fit succeeded.
        excluded_wavelengths (list, optional): Wavelengths in um of lines to leave out. The lines are not fitted,
            as when you click a plotted line to deselect it before Multi-Gauss in the GUI. The GUI does not
            deselect a line of a finished fit: you deselect the line and fit again. A line within 0.001 um of a
            value is left out.
        lines (list, optional): The lines to fit, of one species, for example from import_lines (Import
            Lines) or fetch_hitran_lines. Give lines or molecule
        mask_ranges (list, optional): Masked ranges for the automatic continuum, used when continuum is
            None, as the window uses the masks of the tab
        continuum_params (dict, optional): The settings that made ``continuum``, for the saved files
        continuum_points (list, optional): The points that made a custom ``continuum``, for the saved files
        tab (str): The spectrum that this is, for the saved files: 'full', 'left' or 'right'
        shift_factor (float): The Doppler shift of ``wavelength``, for the saved files. Give
            ``cube.shift_factor`` after apply_doppler_shift

    Returns:
        list: List of dicts with fit results for each line (the attribute ``contaminants`` has the
            contaminating lines that were fit with them, for plot):

            - wavelength: Fitted line center wavelength
            - species: Molecule name
            - transition: Transition description
            - line: The catalog row of the line (its catalog wavelength, A coefficient, upper energy)
            - amplitude: Peak height above the local continuum
            - sigma: Gaussian sigma width
            - fwhm: Full width at half maximum
            - area: Integrated line flux, in the units given by ``area_unit``
            - area_native: Integrated line flux before any CGS conversion
            - area_unit: Units of ``area`` -- ``'erg/s/cm^2'`` only when header/wave_unit
              let it convert; always check this rather than assuming
            - r_squared: Fit quality
            - success: Whether fit succeeded
            - message: Status message
            - result: The GaussianFitResult of the line, with the fitted curve. plot() uses it

    Raises:
        ValueError: if lines is given without wavelength_min and wavelength_max
        RuntimeError: if the HITRAN fetch fails, or HITRAN does not know the molecule
        ValueError: if molecule and lines are both given or both missing, the lines have more than one
            species, a wavelength of excluded_wavelengths has no line within 0.001 um, the list leaves out
            every line, mask_ranges is given with continuum, continuum_params or continuum_points is
            given without continuum, or shift_factor is not a positive number
    """
    if (molecule is None) == (lines is None):
        raise ValueError("Give molecule (as Fetch HITRAN) or lines (as Import Lines), and not both.")
    if continuum is not None and mask_ranges is not None:
        raise ValueError("mask_ranges is for the automatic continuum. Do not give it with continuum.")
    if continuum is None and (continuum_params is not None or continuum_points is not None):
        raise ValueError("continuum_params and continuum_points describe a continuum. Give continuum too.")
    _check_tab(tab)
    _check_shift_factor(shift_factor)
    wl = _as_float_array(wavelength)
    sp, header = _spectrum_and_header(spectrum, header)

    # With your own lines the range is not known here. With molecule, the boxes start at the whole spectrum.
    if lines is not None:
        _require_range(wavelength_min, wavelength_max)
    if wavelength_min is None or wavelength_max is None:
        whole = (_wave_range_um(wl, wave_unit) if wave_unit else None) or (float(np.nanmin(wl)), float(np.nanmax(wl)))
        wavelength_min = whole[0] if wavelength_min is None else wavelength_min
        wavelength_max = whole[1] if wavelength_max is None else wavelength_max

    if lines is None:
        rows, fetch_meta = fetch_hitran_data(
            wavelength_min, wavelength_max,
            molecule, isotopologue,
            v_upper=v_upper,
            v_lower=v_lower
        )
        if not rows and fetch_meta.get('message'):
            raise RuntimeError(f"Could not get {molecule} lines from HITRAN: {fetch_meta['message']}")
        if not rows:
            warnings.warn(
                f"No HITRAN lines found for {molecule} in range {wavelength_min:.6f}-{wavelength_max:.6f} um")
            return []
        if fetch_meta.get('missing_isotopologues'):
            warnings.warn(fetch_meta['message'])
        hitran_lines = [dict(row, source='HITRAN') for row in rows]
    else:
        hitran_lines = [dict(row) for row in lines]
        if not hitran_lines:
            raise ValueError("lines is empty, so there is nothing to fit.")
        message = _multiple_species_message(hitran_lines, wavelength_min, wavelength_max)
        if message:
            raise ValueError(message)
        molecule = hitran_lines[0].get('species', 'Unknown')

    # A deselected line is not fitted: the GUI fits only the lines that are still plotted
    left_out = find_excluded_lines([row_wavelength(line) for line in hitran_lines], excluded_wavelengths)
    if left_out:
        hitran_lines = [line for index, line in enumerate(hitran_lines) if index not in left_out]
        if not hitran_lines:
            raise ValueError("excluded_wavelengths leaves out every line, so there is nothing to fit.")

    if continuum is None:
        mask_params = {'mask_ranges': list(mask_ranges)} if mask_ranges else None
        continuum_arr = _fit_auto_continuum(wl, sp, **(mask_params or {}))
        continuum_lines = automatic_lines(mask_params, default=True)
    else:
        continuum_arr = _as_float_array(continuum)
        continuum_lines = _continuum_header_lines(continuum_params, continuum_points)

    contam_catalog = _contaminants_in_range(contam_catalog, wavelength_min, wavelength_max, wl, header, wave_unit)

    # Contaminant fits (if given) aren't surfaced; they only keep requested
    # lines' amplitudes honest. Center/sigma are free within a bound, not fixed.
    start_time = time.time()
    fit_pairs, contam_pairs, _ = _fit_hitran_lines_internal(
        wl, sp, hitran_lines, continuum_arr,
        header=header, wave_unit=wave_unit,
        contam_lines=contam_catalog)

    n_fitted = sum(1 for _line, result in fit_pairs if result.success)
    print(f"[OK] Fitted {n_fitted} of {len(fit_pairs)} {molecule} lines between "
          f"{wavelength_min:.6f} and {wavelength_max:.6f} um in {time.time() - start_time:.1f} s")

    if save_path is not None or parameters_path is not None:
        if n_fitted == 0:
            warnings.warn(f"No {molecule} line fit succeeded, so no file was written")
        else:
            file_header = _fit_file_header(header, wave_unit, tab, continuum_lines, shift_factor)
            # The order of the window: fitted lines along the spectrum, then the lines that could not be fit.
            entries = (
                [{'kind': 'line', 'line': line, 'result': result} for line, result in fit_pairs if result.success]
                + [{'kind': 'contaminant', 'line': line, 'result': result} for line, result in contam_pairs]
            )
            entries.sort(key=lambda entry: entry['result'].center)
            entries += [{'kind': 'skipped', 'line': line, 'result': result}
                        for line, result in fit_pairs if not result.success]
            if save_path is not None:
                _save_gaussian_fit_internal(save_path, wl, sp, [], entries=entries, fit_type='multi', **file_header)
                print(f"[OK] Saved the fit to {save_path}")
            if parameters_path is not None:
                _save_gaussian_parameters_internal(parameters_path, entries, **file_header)
                print(f"[OK] Saved the parameters to {parameters_path}")

    fits = LineFits(
        {
            'wavelength': result.center if result.success else (line.get('lambda_micron') or line.get('wavelength')),
            'species': line.get('species', 'Unknown'),
            'transition': line.get('transition', 'N/A'),
            'line': line,
            'amplitude': result.amplitude,
            'sigma': result.sigma,
            'fwhm': result.fwhm,
            'area': result.area,
            'area_native': result.area_native,
            'area_unit': result.area_unit,
            'r_squared': result.r_squared,
            'success': result.success,
            'message': result.message,
            'result': result,
        }
        for line, result in fit_pairs
    )
    fits.contaminants = [{'line': line, 'result': result} for line, result in contam_pairs]
    fits.contam_loaded = contam_catalog is not None and len(contam_catalog) > 0
    return fits


def fit_report(fit, cube=None, wave_unit=None, flux_unit=None):
    """Give the text of the Gaussian Fit Results window: the same report that the window shows after Fit Gaussian,
    Multi-Gauss or Load Fit. For one line it lists the markers that were given, the fitted parameters, the area and
    equivalent width, the baseline and the fit quality. For a multi-Gaussian fit it lists every line and
    contaminating line with its numbers, and the totals.

    Args:
        fit (GaussianFitResult, list or dict): The result of fit_gaussian, the result of fit_multi_gaussian, or the
            result of load_fit (of a single or a multi-Gaussian fit file)
        cube (CubeData, optional): The cube or spectrum that the fit was made on. It gives the units of the report
        wave_unit (str, optional): Wavelength unit, for example 'um'. Use it instead of cube, or to replace the unit
            of a loaded fit
        flux_unit (str, optional): Flux unit of the spectrum, for example 'Jy'. Same use as wave_unit

    Returns:
        str: The report, with line breaks

    Raises:
        ValueError: if the fit failed, the units are not known (give cube, or wave_unit and flux_unit), or the fit
            does not say what its baseline was or what its catalog lines are
    """
    if isinstance(fit, dict) and 'fit_type' in fit:
        entries = fit['lines']
        loaded = fit
    else:
        entries, loaded = None, None
    if wave_unit is None:
        wave_unit = getattr(cube, 'wave_unit', None) or (loaded or {}).get('wave_unit')
    if flux_unit is None:
        flux_unit = getattr(cube, 'spectrum_flux_unit', None) or (loaded or {}).get('flux_unit')
    if not wave_unit or not flux_unit:
        raise ValueError("The units of the report are not known. Give cube=, or wave_unit= and flux_unit=.")

    if loaded is not None and loaded['fit_type'] == 'single' or isinstance(fit, GaussianFitResult):
        if loaded is not None:
            result = entries[0]['result']
            markers = {name: value for name, value in (loaded.get('markers') or {}).items() if value is not None}
            baseline_source = loaded.get('baseline_source') or "loaded from the fit file"
        else:
            result, markers, baseline_source = fit, _markers_of_fit(fit), fit.baseline_source
            if baseline_source is None:
                raise ValueError("This fit does not say what its baseline was. Make it with fit_gaussian or load_fit.")
        if not result.success:
            raise ValueError(f"The fit failed ({result.message}), so there is nothing to report.")
        return _gaussian_fit_report(result, wave_unit, flux_unit, markers, baseline_source)

    if loaded is not None:
        fit_results = [entry for entry in entries if entry['kind'] == 'line']
        contam_results = [entry for entry in entries if entry['kind'] == 'contaminant']
        failed_results = [entry for entry in entries if entry['kind'] == 'skipped']
        contam_loaded = bool(contam_results)
    else:
        if not isinstance(fit, list) or any(not isinstance(row, dict) or 'result' not in row for row in fit):
            raise ValueError("fit must be the result of fit_gaussian, fit_multi_gaussian or load_fit.")
        if any('line' not in row for row in fit):
            raise ValueError("This list has no catalog rows ('line'). Make it with fit_multi_gaussian.")
        fit_results = [{'line': row['line'], 'result': row['result']} for row in fit if row['success']]
        failed_results = [{'line': row['line'], 'result': row['result']} for row in fit if not row['success']]
        contam_results = list(getattr(fit, 'contaminants', ()))
        contam_loaded = getattr(fit, 'contam_loaded', False)
    return _multi_gaussian_fit_report(fit_results, contam_results, wave_unit, flux_unit, None, failed_results,
                                      contam_loaded)


def diagram_report(result, dist_pc, r_au=None, pixel=None):
    """Give the text of a rotational diagram fit, the same text that the windows of the rotational diagram show. For
    the result of run_fit, it is the Rotational Diagram Results window of Run Fit. For the
    result of fit_summed_spectrum, it is the block of the summed spectrum that the map statistics start with. For
    the result of fit_map_pixel, it is the text of the window of one pixel.

    Args:
        result (dict): The result of run_fit, fit_summed_spectrum or fit_map_pixel
        dist_pc (float): Distance in parsecs, the value that you gave to the fit
        r_au (float, optional): Emitting radius in au, the value that you gave to the fit. None says "not set"
        pixel (tuple, optional): (x, y) pixel of a result of fit_map_pixel

    Returns:
        str: The text, with line breaks

    Raises:
        ValueError: if the result is not one of these results, or a pixel fit has no pixel=(x, y)
    """
    if not isinstance(result, dict):
        raise ValueError("result must be the result of run_fit, fit_summed_spectrum or fit_map_pixel.")
    if 'n_pixels' in result and 'status' in result:
        return _region_result_text(result, r_au, dist_pc)
    if 'n_lines' in result and 'status' in result and 'results' in result:
        if pixel is None:
            raise ValueError("The fit of a pixel needs pixel=(x, y).")
        return _pixel_result_text(pixel[0], pixel[1], result, r_au, dist_pc)
    if '1T' in result or '2T' in result:
        return _rotational_diagram_text(result, r_au, dist_pc, region=result.get('region'))
    raise ValueError("result must be the result of run_fit, fit_summed_spectrum or fit_map_pixel.")


def _map_window(maps, window):
    """Give the fit window of a Gaussian map: the one that the caller gave, or the one that the map keeps.

    Args:
        maps (dict): Result of fit_gaussian_map.
        window (tuple): (low, high) given by the caller, or None.

    Returns:
        tuple: The (low, high) fit window.

    Raises:
        ValueError: if the caller gave none and the map does not keep one.
    """
    window = window if window is not None else maps.get('fit_window')
    if window is None:
        raise ValueError("This map does not keep its fit window. Give window=(low, high).")
    return window


def _gaussian_map_units(cube, window):
    """Give the unit label and the default colormap of every parameter of a Gaussian map, for the cube it was fitted on.

    Args:
        cube (CubeData): The cube that the map was fitted on.
        window (tuple): (low, high) fit window, for the unit of the area.

    Returns:
        dict: parameter name -> (unit label, colormap), see gaussian_map_parameter_units.
    """
    from .visualization import gaussian_map_parameter_units
    return gaussian_map_parameter_units(
        getattr(cube, 'flux_unit', None) or 'unknown unit', cube.wave_unit, getattr(cube, 'header', None),
        (min(window) + max(window)) / 2.0)


def _line_map_choice(result, line):
    """Pick the flux map of one line of a Calculate Maps or Convolve Maps result.

    Args:
        result (dict): Result of calculate_maps, convolve_maps or run_map.
        line (float or int): Wavelength of the line in um (the nearest line is used), or its index.

    Returns:
        tuple: (index, maps, lines). maps are the flux maps and lines the kept lines, both in the same order.

    Raises:
        ValueError: if the result has no line maps, or no line is within 0.01 um of the wavelength.
    """
    # A Convolve Maps result also keeps the original maps. It has a common grid (dst_wcs): then the maps are the convolved ones.
    maps = (result.get('line_flux_maps') if result.get('dst_wcs') is not None
            else result.get('original_flux_maps') or result.get('line_flux_maps'))
    lines = result.get('kept_lines')
    if not maps or not lines:
        raise ValueError("This result has no line maps.")
    if isinstance(line, (int, np.integer)) and not isinstance(line, bool):
        index = int(line)
    else:
        wavelengths = np.array([row['wavelength'] for row in lines], dtype=float)
        index = int(np.argmin(np.abs(wavelengths - float(line))))
        if abs(wavelengths[index] - float(line)) > 0.01:
            raise ValueError(f"No line within 0.01 um of {float(line):.4f} um. The lines are: "
                             + ", ".join(f"{w:.4f}" for w in wavelengths))
    return index, maps, lines


def _flux_map_species(result, species):
    """Give the species of the target lines of a flux map, for the title and the statistics.

    Args:
        result (dict): Result of create_flux_map.
        species (str): The species that the caller gave, or None to use the one that the map keeps.

    Returns:
        str: The species, for example 'CO'.

    Raises:
        ValueError: if the caller gave none and the map does not keep one.
    """
    name = species or result.get('species')
    if not name:
        raise ValueError("The flux map does not say its species. Give species=, for example 'CO'.")
    return name


def _gaussian_map_data(maps, name, cube, rest_line, rest_wavelength, rest_species, systemic_velocity):
    """Give the 2D array of one parameter of a Gaussian map, as the Statistics window of the map reads it.

    Args:
        maps (dict): Result of fit_gaussian_map.
        name (str): The name in the Parameter box of the window, a value of _GAUSSIAN_MAP_NAMES.
        cube (CubeData): The cube that the map was fitted on.
        rest_line (dict): For the velocity map: a row of find_rest_lines, or None.
        rest_wavelength (float): For the velocity map: rest wavelength in um (vacuum), or None.
        rest_species (str): For the velocity map: species of the rest line, or None.
        systemic_velocity (float): For the velocity map: systemic velocity in km/s.

    Returns:
        result (tuple): (data, rest, rest_label, reason). data is the array, or None. For the velocity map, rest is
        the rest wavelength in the unit of the cube and rest_label names the line. reason is the sentence that says
        why the velocity map is not available, or None.
    """
    from .gaussian_fitter import fit_status_map, STATUS_NO_DATA

    if name == 'Velocity':
        shift_reason = velocity_shift_reason(maps)
        if shift_reason is not None:
            return None, None, "", shift_reason
        if rest_line is None and rest_wavelength is None:
            return None, None, "", "No rest line was chosen."
        wavelength = float(rest_line['wavelength']) if rest_line is not None else float(rest_wavelength)
        if rest_line is not None:
            label = (f"{rest_line.get('species', '')} {rest_line.get('transition') or 'N/A'}, "
                     f"{wavelength:.6f} um vacuum, {rest_line.get('source', '')}")
        else:
            label = f"{rest_species}, {wavelength:.6f} um vacuum" if rest_species else f"{wavelength:.6f} um vacuum"
        try:
            velocity, rest, _medium = _gaussian_map_velocity(maps, wavelength, cube.wave_unit,
                                                             getattr(cube, 'header', None), systemic_velocity)
        except ValueError as error:
            return None, None, label, str(error)
        return velocity, rest, label, None
    if name == 'Area (AUC)':
        return maps['area'], None, "", None
    if name == 'Area Error':
        return maps['area_error'], None, "", None
    if name == 'Amplitude':
        return maps['amplitude'], None, "", None
    if name == 'Continuum':
        return maps['continuum'], None, "", None
    if name == 'Center':
        return maps['center'], None, "", None
    if name == 'Sigma':
        return maps['sigma'], None, "", None
    if name == 'FWHM':
        return maps['fwhm'], None, "", None
    if name == 'chi2 (fit quality)':
        return maps['chi2'], None, "", None
    if name == 'Fit Status':
        return np.nan_to_num(fit_status_map(maps), nan=float(STATUS_NO_DATA)), None, "", None
    if name == 'Success Mask':
        return maps['is_detection'].astype(float), None, "", None
    residuals = maps.get('residuals_cube')
    return (residuals[residuals.shape[0] // 2] if residuals is not None else None), None, "", None


def map_statistics(result, what=None, cube=None, window=None, species=None, rest_line=None, rest_wavelength=None,
                   rest_species=None, systemic_velocity=0.0):
    """Give the text of the Show Statistics window of a map: the numbers of the whole map, in the same layout as the
    window. What it describes depends on the first argument:

    * the result of fit_gaussian_map, with ``what`` = a parameter, as in plot (needs ``cube=``): how many pixels were
      fit, how many are detections and upper limits, and the numbers of the parameter. For 'velocity' give the rest
      line with ``rest_line`` (a row of find_rest_lines) or ``rest_wavelength``
    * the result of create_flux_map: the flux, the lines detected and the contaminating lines
    * the result of run_map: the fit of the summed spectrum, the spread of the
      temperature and the column density, and the number of pixels of each status
    * the result of calculate_maps, convolve_maps or run_map, with ``what`` = the wavelength of a line (the nearest
      line is used) or its index: the numbers of the flux map of that line

    Args:
        result (dict): The map result, see above
        what (str, float or int, optional): The parameter of a Gaussian map, or the line of a line map
        cube (CubeData, optional): For a Gaussian map: the cube that it was fitted on, for the units
        window (tuple, optional): For a Gaussian map: (low, high) fit window. None uses the one that the map keeps
        species (str, optional): For a flux map: species of the target lines. Needed if the result does not keep it
        rest_line (dict, optional): For the velocity map: the row of find_rest_lines that sets zero velocity
        rest_wavelength (float, optional): For the velocity map: rest wavelength in um (vacuum), in place of rest_line
        rest_species (str, optional): For the velocity map with rest_wavelength: species of the line, for the text
        systemic_velocity (float): For the velocity map: systemic velocity in km/s that the map removes

    Returns:
        str: The text, with line breaks

    Raises:
        ValueError: if the result is not one of these results, a parameter or a line is not known, or an argument
            that the map needs is missing (the cube of a Gaussian map, or the species of a flux map that does not
            keep it)
    """
    if not isinstance(result, dict):
        raise ValueError("result must be the result of fit_gaussian_map, create_flux_map, run_map or calculate_maps.")
    if 'is_detection' in result and 'amplitude' in result:
        if what not in _GAUSSIAN_MAP_NAMES:
            raise ValueError(f"Unknown parameter '{what}'. Use one of: {', '.join(_GAUSSIAN_MAP_NAMES)}.")
        if cube is None:
            raise ValueError("The statistics of a Gaussian map need cube=, the cube that it was fitted on, for the units.")
        window = _map_window(result, window)
        name = _GAUSSIAN_MAP_NAMES[what]
        units = _gaussian_map_units(cube, window)
        data, rest, rest_label, reason = _gaussian_map_data(result, name, cube, rest_line, rest_wavelength,
                                                            rest_species, systemic_velocity)
        return _gaussian_map_statistics_text(name, data, result, {} if name == 'Residuals' else units, cube.wave_unit,
                                             rest, rest_label, systemic_velocity, reason)
    if 'flux_map' in result and 'detection_map' in result:
        from .unit_converter import flux_map_units
        label = flux_map_units(result.get('flux_unit'), result.get('header'))['flux_unit_label']
        return _flux_map_statistics_text(_flux_map_species(result, species), label, result['flux_map'],
                                         result['detection_map'], result.get('contam_flux_map'),
                                         result.get('contam_detection_map'))
    if 'T' in result and 'status' in result:
        return _rot_diagram_map_statistics_text(result, result.get('r_au'), result['dist_pc'], result.get('min_lines', 3))
    if 'kept_lines' in result and what is not None:
        index, maps, lines = _line_map_choice(result, what)
        line = lines[index]
        return _line_flux_map_statistics_text(result.get('molecule') or line['species'], line['wavelength'], maps[index])
    raise ValueError("result must be the result of fit_gaussian_map, create_flux_map, run_map or calculate_maps.")


def pixel_report(maps, cube, pixel, window=None, noise_window=None):
    """Give the text of the window of one pixel of a Gaussian map, the window that opens when you click a pixel of the
    map: the status of the pixel, the fit parameters, the area, the fit quality, the noise and the fit window.
    Nothing is fitted again. The numbers are the ones that the map stored.

    For the result of create_flux_map, it gives the header of the window of a clicked pixel: the pixel, its flux
    and the number of lines detected.

    Args:
        maps (dict): Result of fit_gaussian_map or create_flux_map
        cube (CubeData): The cube that the map was fitted on
        pixel (tuple): (x, y) pixel
        window (tuple, optional): (low, high) fit window. None uses the one that the map keeps
        noise_window (tuple, optional): (low, high) noise region of the fit, for the noise level. None uses the one
            that the map keeps

    Returns:
        str: The status line, an empty line, and the panel of the numbers

    Raises:
        ValueError: if the pixel is outside the map, or the map does not keep its fit window or its noise region and
            you did not give them
    """
    if 'flux_map' in maps:
        from .result_text import flux_pixel_summary
        from .unit_converter import flux_map_units
        x, y = _flux_pixel(maps, cube, pixel)
        units = flux_map_units(maps.get('flux_unit') or '', maps.get('header'))
        return " | ".join(flux_pixel_summary(x, y, maps.get('species'), maps['flux_map'][y, x],
                                             units['flux_unit_label'], maps['detection_map'][y, x]))
    from matplotlib.figure import Figure
    from .gaussian_fitter import compute_line_free_noise_std, MIN_NOISE_POINTS
    from .unit_converter import gaussian_map_unit_labels
    from .visualization import draw_pixel_fit

    window = _map_window(maps, window)
    x, y = pixel
    ny, nx = maps['is_detection'].shape
    if not (0 <= x < nx and 0 <= y < ny):
        raise ValueError(f"Pixel ({x}, {y}) is outside the map, which has {nx} x {ny} pixels.")
    lam_min, lam_max = min(window), max(window)
    wavelength = _as_float_array(cube.wavelength)
    flux_unit = getattr(cube, 'flux_unit', '') or ''
    drawn = draw_pixel_fit(Figure(), cube.cube, cube.wavelength, lam_min, lam_max, maps, y, x,
                           cube.spectrum_flux_unit, cube.wave_unit, cube.spectrum_scale)

    # The noise of the line-free region, found with the estimator that the fit used.
    noise = noise_window if noise_window is not None else maps.get('noise_window')
    if noise is None:
        raise ValueError("This map does not keep its noise region. Give noise_window=(low, high), the noise region "
                         "of the fit.")
    in_noise = (wavelength >= min(noise)) & (wavelength <= max(noise))
    if np.count_nonzero(in_noise) < MIN_NOISE_POINTS:
        raise ValueError(f"Only {int(np.count_nonzero(in_noise))} wavelength sample(s) in the noise region. "
                         f"The noise level needs at least {MIN_NOISE_POINTS}.")
    noise_std = compute_line_free_noise_std(wavelength[in_noise], cube.cube[in_noise, y, x])
    labels = gaussian_map_unit_labels(flux_unit, cube.wave_unit, header=getattr(cube, 'header', None),
                                      wavelength=(lam_min + lam_max) / 2.0)
    status_line, panel = _pixel_fit_text(
        drawn['status'], y, x, drawn['amplitude'], drawn['center'], drawn['sigma'], drawn['area'], drawn['chi2_red'],
        drawn['y_data'], drawn['y_corrected'], drawn['residuals'], drawn['has_curve'], maps, labels['wave'],
        cube.spectrum_flux_unit or 'flux units', labels['area'],
        maps.get('fac_above_stdres', DEFAULT_DETECTION_SIGMA), noise_std * cube.spectrum_scale, lam_min, lam_max)
    return f"{status_line}\n\n{panel}"


def fit_gaussian_map(cube_data, fit=None, lam_min=None, lam_max=None, noise_min=None, noise_max=None,
                        n_jobs=None, lines=None, region_mask=None, **kwargs):
    """
    Fit a Gaussian to every spatial pixel's spectrum in a wavelength window.

    This is the Gaussian map of the GUI. The GUI takes the window and the noise region from the
    markers of the 1D fit (Fit Left, Fit Right, Noise Left and Noise Right). Here, pass the result
    of fit_gaussian as ``fit``, and the map uses the markers of that fit. Or give the four numbers.
    Iterative sigma-clipping outlier rejection is always enabled.

    Args:
        cube_data (CubeData): Loaded cube from load_cube()
        fit (GaussianFitResult, optional): Result of fit_gaussian (or of load_fit) with a noise region.
            The map uses its fit window and its noise region. Give either ``fit`` or the four numbers below
        lam_min (float, optional): Left edge of the fit window, in the wavelength unit of the cube
        lam_max (float, optional): Right edge of the fit window
        noise_min (float, optional): One edge of a line-free noise region. The GUI asks for it in a map
        noise_max (float, optional): The other edge of the noise region
        n_jobs (int, optional): Number of worker processes (default: auto-detect CPUs)
        lines (list, optional): The loaded lines, from fetch_hitran_lines or import_lines. As in the window,
            each fit starts at the line nearest to the middle of the fit window
        region_mask (numpy.ndarray, optional): 2D boolean mask of a region. The whole cube is fitted, and
            the maps are NaN (or False) outside the region, as the window shows a region
        **kwargs: ``progress_callback(done_pixels,
            total_pixels)`` reports the progress, and ``cancel_event`` (threading.Event) stops the fit

    Returns:
        dict: The 2D maps:

            - 'amplitude', 'amplitude_error': Peak height and its error, in the flux unit of the cube
            - 'continuum': Mean, over the fit window, of the baseline that the fit subtracted, in the flux
              unit of the cube
            - 'center', 'sigma', 'fwhm': In the wavelength unit of the cube
            - 'area', 'area_error': Integrated line flux and its error, in erg/s/cm2 when the header allows
              the conversion
            - 'chi2': The reduced chi-squared of the fit
            - 'is_detection', 'is_upper_limit', 'fit_failed': Boolean masks. 'fit_failed' marks
              the upper limits whose fit did not run

            And these values:

            - 'residuals_cube': (data - fit) / noise in the fit window
            - 'fit_window', 'noise_window': The (low, high) ranges of the fit
            - 'peak_marker': The Peak of ``fit``, or None when you gave the four numbers
            - 'center_limits': The lowest and highest center that a pixel fit may use
            - 'global_fit': The fit of the summed spectrum that gives the start values, or None
            - 'fac_above_stdres': The detection threshold, 3
            - 'wavelength_unit' and 'wave_shift_factor' (cube.shift_factor at the time of the fit). A map
              from a shifted cube has no velocity map

    Raises:
        TypeError: if ``fit`` is not the result of fit_gaussian, or an unknown argument is given
        ValueError: if ``fit`` is given together with one of the four numbers, the window or the noise region
            is missing, the noise region has fewer than 4 wavelength samples, the fit window has fewer than 5,
            the wavelengths of ``fit`` are not the wavelengths of the cube (a shift, or another spectrum),
            or region_mask has the wrong shape
    """
    if fit is not None:
        if not hasattr(fit, 'fit_window'):
            raise TypeError("fit must be the result of fit_gaussian. To give the window as numbers, "
                            "use lam_min=, lam_max=, noise_min= and noise_max=.")
        if any(value is not None for value in (lam_min, lam_max, noise_min, noise_max)):
            raise ValueError("Give a fit or the numbers lam_min, lam_max, noise_min and noise_max, not both.")
        if fit.fit_window is None:
            raise ValueError("This fit has no fit window. Make it with fit_gaussian, or load a single-line fit file.")
        lam_min, lam_max = fit.fit_window
        if fit.noise_window is not None:
            noise_min, noise_max = fit.noise_window

    if lam_min is None or lam_max is None:
        raise ValueError("A Gaussian map needs the fit window. Give a fit, or lam_min and lam_max.")
    # The GUI stops here too ("You MUST define a noise region for map fitting").
    if noise_min is None or noise_max is None:
        raise ValueError("A Gaussian map needs a noise region. Give noise_min and noise_max, or a fit "
                         "that was made with them.")

    wl = cube_data.wavelength
    if hasattr(wl, 'value'):
        wl = wl.value
    if fit is not None and len(fit.x_data) > 0 and not np.all(np.isin(np.asarray(fit.x_data, dtype=float), wl)):
        raise ValueError("The wavelengths of this fit are not the wavelengths of the cube. The cube was shifted "
                         "(apply_doppler_shift) after the fit, or the fit is from another spectrum. In the window, a "
                         "shift clears the fits, too. Make the fit again on this cube.")
    low, high = min(noise_min, noise_max), max(noise_min, noise_max)
    n_noise = int(np.count_nonzero((wl >= low) & (wl <= high)))
    if n_noise < MIN_NOISE_POINTS:
        raise ValueError(f"Only {n_noise} wavelength sample(s) in the noise region. The map fit needs at least "
                         f"{MIN_NOISE_POINTS}. Move the two edges of the noise region further apart.")
    unknown = set(kwargs) - {'progress_callback', 'cancel_event'}
    if unknown:
        raise TypeError(f"fit_gaussian_map has no argument {', '.join(sorted(unknown))}. "
                        "The detection threshold is 3 sigma, as in the window.")
    if lines is not None:
        kwargs['lambda_0'] = _nearest_line_in_range(lines, min(lam_min, lam_max), max(lam_min, lam_max))
    if region_mask is not None:
        region_mask = np.asarray(region_mask, dtype=bool)
        image_shape = tuple(n for i, n in enumerate(cube_data.cube.shape) if i != cube_data.spec_axis)
        if region_mask.shape != image_shape:
            raise ValueError(f"region_mask has the shape {region_mask.shape}, but the image has {image_shape}.")
    maps = _fit_gaussians_per_pixel_internal(
        cube=cube_data.cube,
        wavelength=wl,
        lam_min=lam_min,
        lam_max=lam_max,
        noise_min=low,
        noise_max=high,
        n_jobs=n_jobs,
        header=cube_data.header,
        wave_unit=cube_data.wave_unit,
        flux_unit=cube_data.header.get('BUNIT') if cube_data.header else None,
        **kwargs
    )
    if maps is None:
        return None
    if region_mask is not None:
        maps = _mask_map_results(maps, region_mask)
    # The noise region stays with the map, for the noise level in the window of a pixel.
    maps['noise_window'] = (low, high)
    # The Peak marker of the fit, for the line wavelength of the exported files.
    maps['peak_marker'] = getattr(fit, 'peak_marker', None)
    # The velocity map needs unshifted line centers, so the map keeps the shift that it was fitted with.
    maps['wave_shift_factor'] = getattr(cube_data, 'shift_factor', 1.0)
    return maps


from .line_catalog import (
    collect_rest_line_candidates as _collect_rest_line_candidates,
    load_line_list as _load_line_list,
    line_list_format as _line_list_format,
    line_list_species as _line_list_species,
    load_custom_line_catalog as _load_custom_line_catalog,
)


def import_lines(path, lam_min, lam_max, species=None):
    """Read detection lines from a file, as Import Lines does in the main window. The file is a
    CSV with the columns species and wavelength (um), a HITRAN .par file, or an LST .lst file.
    Give the result as ``lines`` to fit_multi_gaussian, create_flux_map or fit_gaussian_map.

    Args:
        path (str): Path of the line list
        lam_min (float): Lower end of the range in um, the λ min box
        lam_max (float): Upper end of the range in um, the λ max box
        species (str, optional): The species to read from a .par or .lst file. It is needed when the
            file has more than one

    Returns:
        list: The line dicts in the range

    Raises:
        ValueError: if no line is in the range, the range has more than one species, a .par or .lst file
            has more than one species and species is not given, or the file cannot be used
        OSError: if the file cannot be opened
    """
    try:
        kind = _line_list_format(path)
    except ValueError:
        kind = 'csv'
    if kind != 'csv':
        if species is None:
            names = _line_list_species(path)
            if len(names) != 1:
                raise ValueError(f"The file has these species: {', '.join(names)}. Give species.")
            species = names[0]
        rows = _load_line_list(path, lam_min, lam_max, species)
    else:
        rows = _load_custom_line_catalog(path)
    rows = [row for row in rows if lam_min <= row['wavelength'] <= lam_max]
    if not rows:
        raise ValueError(f"The file has no line within {lam_min:.6f}-{lam_max:.6f} um.")
    message = _multiple_species_message(rows, lam_min, lam_max)
    if message:
        raise ValueError(message)
    return rows


def find_rest_lines(molecule, lam_min, lam_max, line_list_path=None):
    """
    List the lines of one molecule that can set zero velocity, in a wavelength window.
    It reads HITRAN and the LST catalog, and every line stays in the list.
    Pass the 'wavelength' of the line you pick to create_velocity_map().

    Args:
        molecule (str): Molecule or atom name, for example 'CO', 'H2' or 'He I'
        lam_min (float): Lower end of the window, in um (vacuum)
        lam_max (float): Upper end of the window, in um (vacuum)
        line_list_path (str, optional): CSV file, HITRAN-format .par file (for example
            HITEMP), or LST .lst file with more lines of this molecule. Its lines have a
            'source' that starts with 'File'.

    Returns:
        list: Line dicts sorted by wavelength. 'wavelength' is in um (vacuum), and 'source'
            is 'HITRAN', 'LST' or 'File: <name>'.

    Raises:
        ValueError: if the window is not 0 < lam_min < lam_max, or line_list_path is not
            a readable line list of this molecule
    """
    rows, notes = _collect_rest_line_candidates(molecule, lam_min, lam_max)
    for note in notes:
        print(f"[WARN] {note}")
    if line_list_path is not None:
        rows = rows + _load_line_list(line_list_path, lam_min, lam_max, molecule)
    return sorted(rows, key=lambda row: row['wavelength'])


def create_velocity_map(cube_data, maps, rest_wavelength, systemic_velocity=0.0):
    """
    Make a Doppler velocity map from Gaussian map line centers and a rest wavelength.
    Zero velocity is the rest wavelength, in um (vacuum), as find_rest_lines() gives it.
    The function converts it to the air or vacuum wavelengths that the cube uses.

    Args:
        cube_data (CubeData): Loaded cube from load_cube()
        maps (dict): Result of fit_gaussian_map()
        rest_wavelength (float): Rest wavelength of the line, in um (vacuum)
        systemic_velocity (float, optional): Systemic velocity in km/s. The map is relative to it.
            This is the "Systemic velocity" box of the Velocity map in the GUI. Only this map changes.

    Returns:
        numpy.ndarray: Velocity map in km/s. A pixel without a fitted center is NaN.

    Raises:
        ValueError: if the cube header does not say if wavelengths are in air or in vacuum,
            the spectral axis is not a wavelength, or systemic_velocity is not a finite number
            greater than -c
    """
    velocity, _rest, _medium = _gaussian_map_velocity(maps, rest_wavelength, cube_data.wave_unit, cube_data.header,
                                                      systemic_velocity)
    return velocity


def export_residual_cube(cube_data, maps, out_path="residual_cube.fits"):
    """
    Save the residual cube of a Gaussian map to a FITS file. This is the "Residuals" export of the
    Gaussian map window. The residuals are the ones that the map kept when it fitted each pixel:
    (data - fit) / noise, inside the fit window. Nothing is fitted again.

    Args:
        cube_data (CubeData): Loaded cube that the map was fitted on. It gives the header.
        maps (dict): Result of fit_gaussian_map(). It must have 'residuals_cube'.
        out_path (str): Output FITS filename (default "residual_cube.fits")

    Returns:
        None: The FITS file is written to out_path. To use the residuals as an array, read
        maps['residuals_cube'].

    Raises:
        ValueError: if maps has no 'residuals_cube', for example a map that was cancelled
    """
    residuals = maps.get('residuals_cube') if maps is not None else None
    if residuals is None:
        raise ValueError("maps has no 'residuals_cube'. Pass the result of fit_gaussian_map().")
    _write_residual_cube_fits(residuals, out_path=out_path, header=cube_data.header,
                              instrument_hint=cube_data.instrument)


# --- CO Flux Extraction API ---

import pandas as pd
from .flux_map_extractor import (
    extract_flux_from_spectrum as _extract_flux_internal,
    create_flux_map as _create_flux_map_internal,
)
from .line_catalog import (
    load_target_lines_catalog, load_contaminating_lines_catalog, target_species_label,
    find_excluded_lines, row_wavelength, lines_to_catalog as _lines_to_catalog,
)
from .rotational_diagram_h2_fitter import compute_line_fluxes_collective as _compute_line_fluxes_collective

def extract_flux(wavelength, spectrum, target_catalog_path=None, contamination_catalog_path=None,
                     continuum_params=None,
                     header=None, wave_unit=None, excluded_wavelengths=None, lines=None,
                     wavelength_min=None, wavelength_max=None):
    """Extract total flux by fitting all target lines in a spectrum
    simultaneously with contaminating lines and continuum; the same
    algorithm as the GUI's Flux Map button, run on a single spectrum.

    Args:
        wavelength (array-like): Wavelength values in same units as catalog
        spectrum (array-like): Flux values
        target_catalog_path (str, optional): Path to the target lines. A .csv file is a custom line list with
            the columns species and wavelength (um), the same file that Import Lines reads. Any other file is
            an ECSV catalog with the columns species and line_wave_um. Give target_catalog_path or lines
        contamination_catalog_path (str, optional): Path to contaminant lines catalog (CSV with the
            columns species and wavelength). With header and wave_unit, only the lines in the range, or
            within 4 line sigmas of it, are used, as in the window
        continuum_params (dict, optional): Override the default continuum-fitting
            parameters (window_size, sigma_threshold, peak_width, peak_distance,
            peak_exclusion, iterations, smoothing_factor). If None, uses the defaults,
            which work well for typical spectra.
        header: FITS header. Required whenever any line is actually detected -- each
            line's fit width comes from the instrument's real spectral resolution at
            that wavelength (MIRI/NIRSpec only), not a guess, so a missing header
            raises ValueError as soon as a line is found rather than silently fitting
            with the wrong width. Also used to convert 'flux'/'contam_flux' to
            erg/s/cm2 -- 'flux_unit' in the result always tells you which you got.
        wave_unit (str, optional): Wavelength unit (e.g. 'um'). Used alongside
            header for the CGS conversion.
        excluded_wavelengths (list, optional): Wavelengths in um of target lines to leave out of the fit.
            This is the line that you click to deselect in the GUI. A target line within 0.001 um of a
            value is left out. A value with no line within 0.001 um raises ValueError.
        lines (list, optional): The target lines, for example from import_lines or fetch_hitran_lines
        wavelength_min (float): The λ min box, in um. It is necessary. Only the target lines in the range
            are fitted
        wavelength_max (float): The λ max box, in um. It is necessary

    Returns:
        dict: Results containing:
            - 'flux': Total flux, in erg/s/cm2 if header/wave_unit were given
              and the conversion is supported for this instrument, else in the units of the spectrum
            - 'contam_flux': Total flux attributed to contaminating lines, same units
            - 'flux_unit': unit of 'flux'/'contam_flux'
            - 'mean_continuum': Mean continuum level used for the fit, in the unit of the spectrum
            - 'detected_lines': DataFrame of individual detected line fits
            - 'residuals': DataFrame of fit residuals
            - 'continuum_curve': DataFrame of the fitted continuum vs wavelength

    Raises:
        ValueError: The range is not given, no target line is in it, target_catalog_path and lines are
            both given or both missing, or a value of excluded_wavelengths has no line near it
    """
    # A spectrum with a unit (like cube.spectrum) gives its own unit to the conversion
    spectrum, header = _spectrum_and_header(spectrum, header)

    _require_range(wavelength_min, wavelength_max)
    target_catalog = _target_catalog(target_catalog_path, lines)
    find_excluded_lines(list(target_catalog['line_wave_um']), excluded_wavelengths)  # raises if one matches no line
    in_range = target_catalog['line_wave_um'].astype(float).between(wavelength_min, wavelength_max)
    if not in_range.any():
        raise ValueError(f"No target line is within {wavelength_min:.6f}-{wavelength_max:.6f} um.")
    target_catalog = target_catalog[in_range].reset_index(drop=True)
    contam_catalog = None
    if contamination_catalog_path:
        contam_catalog = load_contaminating_lines_catalog(contamination_catalog_path)
        if header is not None and wave_unit:
            contam_catalog = _contaminants_in_range(contam_catalog, wavelength_min, wavelength_max,
                                                    _as_float_array(wavelength), header, wave_unit)

    # Call internal function
    result = _extract_flux_internal(
        wavelength, spectrum,
        target_catalog, contam_catalog,
        do_duplicate_removal=True,
        wave_min=wavelength_min, wave_max=wavelength_max,
        excluded_wavelengths=excluded_wavelengths,
        continuum_params=continuum_params,
        header=header, wave_unit=wave_unit,
    )

    lines = result['detected_lines']
    n_detected = int((lines['disposition'] == 1).sum()) if len(lines) else 0
    print(f"[OK] Extracted flux {result['flux']:.4e} {result['flux_unit']} from {n_detected} detected line(s), "
          f"contaminating flux {result['contam_flux']:.4e} {result['flux_unit']}")
    return result


def _require_range(wavelength_min, wavelength_max):
    """Check that a wavelength range is given. It is the range of the λ min and λ max boxes of the
    window, normally the one used to get the lines. The API does not guess it.

    Args:
        wavelength_min (float): Lower end in um, or None.
        wavelength_max (float): Upper end in um, or None.

    Returns:
        None

    Raises:
        ValueError: An end is missing, or the lower end is not below the upper end.
    """
    if wavelength_min is None or wavelength_max is None:
        raise ValueError("Give wavelength_min and wavelength_max in um: the λ min and λ max of the window, "
                         "normally the range that you used to get the lines.")
    if not wavelength_min < wavelength_max:
        raise ValueError(f"wavelength_min ({wavelength_min}) must be less than wavelength_max ({wavelength_max}).")


def _target_catalog(target_catalog_path, lines):
    """Make the table of target lines from a file or from line dicts.
    The window builds the same table from its plotted lines.

    Args:
        target_catalog_path (str): Path of a line list, or None.
        lines (list): Line dicts, or None.

    Returns:
        catalog (pandas.DataFrame): The lines, with the column line_wave_um.

    Raises:
        ValueError: Both or none are given.
    """
    if (target_catalog_path is None) == (lines is None):
        raise ValueError("Give the target lines: target_catalog_path or lines, and not both. "
                         "The window needs lines before Flux Map.")
    if lines is not None:
        return _lines_to_catalog(list(lines))
    return load_target_lines_catalog(target_catalog_path)


def create_flux_map(cube_data, target_catalog_path=None, contamination_catalog_path=None, n_jobs=None,
                        wavelength_min=None, wavelength_max=None, continuum_params=None,
                        excluded_wavelengths=None, lines=None):
    """Create a 2D map of target-line flux across the whole data cube, as Flux Map does.
    The continuum of each pixel is subtracted first, then every line is fitted together. The target
    lines come from a file or from line dicts.

    Args:
        cube_data (CubeData): Loaded cube from load_cube()
        target_catalog_path (str, optional): Path to the target lines. A .csv file is a custom line list
            with the columns species and wavelength (um), the same file that Import Lines reads. Any other
            file is an ECSV catalog with the columns species and line_wave_um. Give target_catalog_path or lines
        contamination_catalog_path (str, optional): Path to contaminant lines (CSV with the columns
            species and wavelength). Only the lines in the range, or within 4 line sigmas of it, are used
        n_jobs (int, optional): Number of worker threads. None uses the CPU cores, at most 4, as the GUI does.
        wavelength_min (float): The λ min box, in um. It is necessary. Only the target lines in the range
            are fitted
        wavelength_max (float): The λ max box, in um. It is necessary
        continuum_params (dict, optional): Override the default continuum-fitting
            parameters, applied identically to every pixel. If None, uses the defaults,
            which work well for typical spectra.
        excluded_wavelengths (list, optional): Wavelengths in um of target lines to leave out of the map.
            This is the line that you click to deselect in the GUI. A target line within 0.001 um of a
            value is left out. A value with no line within 0.001 um raises ValueError.
        lines (list, optional): The target lines, for example from fetch_hitran_lines or import_lines

    Returns:
        dict: Map data containing:
            - 'flux_map': 2D array of flux per pixel, in erg/s/cm2 if cube_data.header
              supports the conversion (see 'flux_unit'), else in the flux unit of the spectra.
              A pixel with no detected line is NaN
            - 'contam_flux_map': 2D array of contaminating-line flux per pixel, same units
              as 'flux_map'. A pixel with no detected contaminating line is NaN
            - 'detection_map': 2D array with number of detected target lines per pixel
            - 'contam_detection_map': 2D array with number of detected contaminating lines
              per pixel
            - 'wavelength': 1D wavelength array used for fitting
            - 'header': FITS header from the original cube
            - 'wave_range': (wavelength_min, wavelength_max) actually used for the fit
            - 'flux_unit': unit of 'flux_map'/'contam_flux_map'

    Raises:
        ValueError: if cube_data has no cube loaded, the range is not given, target_catalog_path and lines
            are both given or both missing, no target line is in the range, or a value of
            excluded_wavelengths has no line within 0.001 um
    """
    _require_range(wavelength_min, wavelength_max)
    target_catalog = _target_catalog(target_catalog_path, lines)
    find_excluded_lines(list(target_catalog['line_wave_um']), excluded_wavelengths)  # raises if one matches no line
    in_range = target_catalog['line_wave_um'].astype(float).between(wavelength_min, wavelength_max)
    if not in_range.any():
        raise ValueError(f"No target line is within {wavelength_min:.6f}-{wavelength_max:.6f} um.")
    target_catalog = target_catalog[in_range].reset_index(drop=True)

    # The contaminating lines work with any target lines, as in the GUI
    contam_catalog = None
    if contamination_catalog_path:
        contam_catalog = _contaminants_in_range(
            load_contaminating_lines_catalog(contamination_catalog_path), wavelength_min, wavelength_max,
            _as_float_array(cube_data.wavelength), cube_data.header, cube_data.wave_unit)

    result = _create_flux_map_internal(
        cube_data, target_catalog, contam_catalog,
        n_jobs=n_jobs,
        continuum_params=continuum_params,
        wave_min=wavelength_min, wave_max=wavelength_max,
        excluded_wavelengths=excluded_wavelengths,
    )
    result['species'] = target_species_label(target_catalog)
    # What a click on a pixel of the map needs, as the window keeps it.
    result['pixel_inputs'] = {'target_catalog': target_catalog, 'contam_catalog': contam_catalog,
                              'continuum_params': continuum_params,
                              'excluded_wavelengths': set(excluded_wavelengths or [])}
    return result


# --- Rotational Diagram API ---

from .rotational_diagram_h2_fitter import rotational_diagram as _rotational_diagram_h2
from .rotational_diagram_general_fitter import rotational_diagram as _rotational_diagram_general


def _rotational_diagram(fluxes, flux_errors, molecular_data=None, OPR=None, fit_opr=False, opr_grid=None,
                        fit1T=True, fit2T=False, R=None, dist=None, upper_limits=None,
                        progress_callback=None, molecule=None, isotopologue=1):
    """
    Fit a rotational diagram (1T and/or 2T) to a set of line fluxes. Dispatches to the
    H2-specific fitter (hardcoded partition function, OPR support) or the general
    HITRAN-based fitter (any molecule, e.g. CO) depending on `molecule`.
    R is optional. Without R, N is a total molecule count instead of a column density.

    Args:
        fluxes (dict): {J: flux_value}. J names the line. For H2, use the lower rotational level, the J
            of S(J), because the fit takes ortho or para from it (odd or even)
        flux_errors (dict): {J: flux_error}
        molecular_data (dict): 'wavelengths', 'Aul', 'Eu', 'gu' keys, each {J: value}. It is necessary
        OPR (float): Fixed ortho-para ratio (H2 only; ignored otherwise)
        fit_opr (bool): Grid-search OPR to minimize chi-squared (H2 only; ignored otherwise)
        opr_grid (array): OPR values to search (H2 only). Defaults to np.linspace(0.1, 3.0, 400)
        fit1T (bool): Report the 1T fit (always computed regardless, as 2T's own seed)
        fit2T (bool): Perform the 2T fit
        R (float): Emitting radius (AU), or None
        dist (float): Distance (pc). Required, no default is assumed
        upper_limits (dict): {J: True} for measurements marked as upper limits
        progress_callback (callable): (phase, current, total) -> None, for a GUI progress bar
        molecule (str): Species of the lines, for example 'H2' or 'CO'. It is necessary
        isotopologue (int): HITRAN isotopologue number for `molecule` (ignored for H2)

    Returns:
        results (dict): Fit results. "OPR"/"OPR_err"/"OPR_err_pos"/"OPR_err_neg" keys
            are present only when molecule == 'H2'

    Raises:
        ValueError: if molecular_data or molecule is not given, neither fit1T nor fit2T is True, a 2T fit has fewer
            than 5 lines, or Fit OPR has too few detections (3 for 1T, 5 for 2T)
    """
    # Without this, the fitters use the line data that an earlier call left behind.
    if molecular_data is None:
        raise ValueError("Give molecular_data: the wavelengths, Aul, Eu and gu of these lines.")
    if molecule is None:
        raise ValueError("Give molecule, for example 'H2' or 'CO'.")
    if molecule == 'H2':
        return _rotational_diagram_h2(
            fluxes, flux_errors, molecular_data=molecular_data, OPR=OPR, fit_opr=fit_opr,
            opr_grid=opr_grid, fit1T=fit1T, fit2T=fit2T, R=R, dist=dist,
            upper_limits=upper_limits, progress_callback=progress_callback,
        )
    return _rotational_diagram_general(
        fluxes, flux_errors, molecular_data=molecular_data, fit1T=fit1T, fit2T=fit2T,
        R=R, dist=dist, upper_limits=upper_limits, progress_callback=progress_callback,
        molecule=molecule, isotopologue=isotopologue,
    )


# --- Rotational Diagram Map API ---
# Run Fit and Run Map of the rotational diagram window, for one cube or several at different
# pixel scales (rotational_diagram_map.py). A line from the same cube repeats that cube in the pairs.

from .rotational_diagram_map import (
    fit_summed_spectrum as _rdm_fit_summed_spectrum,
    add_imported_maps as _add_imported_maps,
    fit_map_pixel as _rdm_fit_map_pixel,
    _line_keys as _rdm_line_keys, _build_molecular_data as _rdm_build_molecular_data,
    save_rotational_diagram_map_fits as _rdm_save_fits,
    STATUS_OK, STATUS_NO_DATA, STATUS_TOO_FEW_LINES, STATUS_FIT_FAILED,
)


def _molecule_of(lines, molecule):
    """Give the molecule of a set of lines, as the window takes it from the lines that it loads.
    It does not guess a molecule.

    Args:
        lines (list): Line dicts, with 'species' when it is known.
        molecule (str): The molecule that the caller gave, or None.

    Returns:
        molecule (str): The species of the lines, or the given molecule if the lines do not give one.

    Raises:
        ValueError: No molecule is given and the lines do not give exactly one, or the given
            molecule is not the species of the lines.
    """
    species = sorted({str(line.get('species') or '').strip() for line in lines} - {'', 'Unknown'})
    if len(species) == 1:
        if molecule is not None and molecule.upper() != species[0].upper():
            raise ValueError(f"molecule is {molecule!r}, but the lines are {species[0]!r}.")
        return species[0]
    if molecule is None and lines:
        found = f"more than one species ({', '.join(species)})" if species else "no species"
        raise ValueError(f"The lines have {found}. Give molecule, for example 'H2' or 'CO'.")
    return molecule


def load_contaminating_lines(path):
    """Read a file of contaminating lines. This is the Load Contaminating Lines button of the rotational diagram
    window. The file is a CSV with the columns species and wavelength (um), the same as the Contam. Lines button of
    the Flux Map reads. Give the result as ``contam_lines`` to calculate_fluxes and to the map functions.

    Args:
        path (str): Path of the CSV file

    Returns:
        pandas.DataFrame: The lines, with the column line_wave_um (and species)

    Raises:
        ValueError: if the file has no species or wavelength column, or no valid row
    """
    return load_contaminating_lines_catalog(path)


def calculate_fluxes(cubes, lines, contam_lines=None, region_masks=None, region_shape=None):
    """Calculate the flux of each line from the summed spectrum of the cube that covers it. This is the Calculate
    Fluxes button of the rotational diagram window. The lines of one cube are fitted together, so lines that blend
    do not count the same flux twice. The first cube whose wavelength range holds the line is used. The spectrum is
    the sum of all pixels, or of the pixels in a region.

    Args:
        cubes (CubeData or list): Loaded cube, or a list of them
        lines (list): Line dicts with 'wavelength' (um), as the rows of fetch_hitran_lines or load_line_fluxes
        contam_lines (pandas.DataFrame or str, optional): Contaminating lines, or the path of their file
            (see load_contaminating_lines). They get their own component in the fit
        region_masks (dict, optional): {CubeData: 2D boolean mask}. Only these pixels are summed for that cube, as with
            Import Region in the GUI. A cube that is not in the dict sums every pixel
        region_shape (str, optional): The shape of the region, for example "polygon" or "circle", as the window
            names it. Run Fit shows it in its text. None says "region"

    Returns:
        list: A copy of every line dict, with the keys 'flux' and 'flux_error' (erg/s/cm2), 'flux_error_percent',
        'upper_limit' (True when the line is below the detection threshold), 'flux_upper_limit' (the flux limit),
        'calculated' (True), 'region' (the shape of the region, "region", or "whole cube"), 'source_file',
        'instrument' and 'line_fit' (the fit, for save_line_fit). A line that
        could not be fitted gets none of these keys, and a warning says why

    Raises:
        ValueError: if no cube covers the wavelength of a line
    """
    if isinstance(contam_lines, (str, os.PathLike)):
        contam_lines = load_contaminating_lines(contam_lines)
    cubes = list(cubes) if isinstance(cubes, (list, tuple)) else [cubes]
    results = [dict(line) for line in lines]

    # Find each line's covering cube (first match wins).
    rows_by_cube = {}
    for row, line in enumerate(results):
        wavelength = line['wavelength']
        for index, cube in enumerate(cubes):
            axis = _as_float_array(cube.wavelength)
            if axis[0] <= wavelength <= axis[-1]:
                rows_by_cube.setdefault(index, []).append(row)
                break
        else:
            raise ValueError(f"No cube covers {wavelength:.6f} um (line {row + 1}).")

    for index, rows in rows_by_cube.items():
        cube = cubes[index]
        # Sum the cube's spectrum inside the region, if there is one.
        if cube.cube.ndim != 3:
            spectrum = cube.cube
        else:
            mask = region_masks.get(cube) if region_masks else None
            if mask is None:
                spectrum = np.nansum(cube.cube, axis=(1, 2))
            else:
                spectrum = np.nansum(np.where(mask[np.newaxis, :, :], cube.cube, np.nan), axis=(1, 2))
        wavelength = _as_float_array(cube.wavelength)
        if wavelength[0] > wavelength[-1]:
            wavelength = wavelength[::-1]
            spectrum = spectrum[::-1]
        has_region = cube.cube.ndim == 3 and bool(region_masks) and region_masks.get(cube) is not None
        region_name = (region_shape or "region") if has_region else "whole cube"
        group = _compute_line_fluxes_collective(
            wavelength, spectrum, [results[row]['wavelength'] for row in rows], cube.header,
            contam_lines=contam_lines)
        source = os.path.basename(cube.filename) if cube.filename else "?"
        for row, fit in zip(rows, group):
            if not fit["success"]:
                warnings.warn(f"{fit['message']} for line {results[row]['wavelength']:.6f}")
                continue
            flux, error = fit["flux_cgs"], fit["flux_error_cgs"]
            results[row].update({
                'flux': flux, 'flux_error': error,
                'flux_error_percent': (error / flux) * 100 if error is not None and flux > 0 else None,
                'upper_limit': bool(fit["is_upper_limit"]), 'flux_upper_limit': fit["F_ul_cgs"],
                'calculated': True, 'region': region_name, 'source_file': source, 'instrument': cube.instrument,
            })
            fit_data = _line_fit_data(results[row]['wavelength'], fit, wavelength, spectrum,
                                      cube.spectrum_flux_unit, cube.spectrum_scale)
            if fit_data is not None:
                results[row]['line_fit'] = fit_data
        n_upper = sum(1 for fit in group if fit.get("success") and fit.get("is_upper_limit"))
        n_failed = sum(1 for fit in group if not fit.get("success"))
        print(f"[OK] {source}: {len(group) - n_failed - n_upper} detection(s), {n_upper} upper limit(s), "
              f"{n_failed} failed line(s)")
    return results


def run_fit(lines, molecule=None, isotopologue=1, opr=None, fit_opr=False, opr_grid=None, dist_pc=None, r_au=None,
            fit2t=False):
    """Fit a rotational diagram to the line fluxes. This is the Run Fit button of the rotational diagram window.
    The lines come from calculate_fluxes (the Calculate Fluxes button), or from load_line_fluxes (Import from
    CSV). A line that is an upper limit is fitted as one: its flux is the flux limit, and the fit changes to the
    Bayesian censored regression. A line with no flux error is left out of the fit.

    Args:
        lines (list): Line dicts with 'flux', a flux error ('flux_error' or 'flux_error_percent'), 'upper_limit' and
            the HITRAN constants 'a_coeff', 'e_upper', 'Gp' (and 'j_lower', 'branch' for H2)
        molecule (str, optional): Species name; 'H2' uses the OPR-capable fitter. None takes it from the lines
        isotopologue (int): HITRAN isotopologue number, ignored for H2
        opr (float, optional): Fixed ortho-para ratio, H2 only
        fit_opr (bool): Fit the ortho-para ratio on a grid, H2 only. The window shows this as the Fit OPR box
        opr_grid (array, optional): OPR values to search. The window builds it from its Advanced boxes (minimum,
            maximum and number of steps). None gives the window default, numpy.linspace(0.1, 3.0, 400)
        dist_pc (float): Source distance in parsecs. Required, no default is assumed
        r_au (float, optional): Emitting region radius in AU. None reports N as a total molecule count
        fit2t (bool): Report the two-temperature fit instead of 1T

    Returns:
        dict: The fit: '1T' or '2T' (and 'OPR' for H2), and '_plot_data'. Draw it with plot. It has 'region' when
        calculate_fluxes measured the fluxes: the shape of the region, or "whole cube"

    Raises:
        ValueError: if a line has no flux, or no HITRAN constants, or two lines share a fit index, or dist_pc is missing.
            Also if the lines do not give one species and molecule is not given, or molecule is not their species.
            A 2T fit also needs at least 5 lines, and Fit OPR needs 3 detections for 1T and 5 for 2T
    """
    lines = list(lines)
    molecule = _molecule_of(lines, molecule)
    chosen = []
    for row, line in enumerate(lines, start=1):
        # Never fit a line with no real A_ul/E_u/g_u
        if not line.get('hitran_matched', True) and any(key not in line for key in ('a_coeff', 'e_upper', 'Gp')):
            raise ValueError(f"Line {row} has no HITRAN match and is missing A_ul/E_u/g_u. "
                             "Add them, or leave the line out.")
        is_upper_limit = bool(line.get('upper_limit'))
        # An upper limit is fitted with its flux limit. If it has none, with its flux.
        flux = line.get('flux_upper_limit') if is_upper_limit and line.get('flux_upper_limit') is not None \
            else line.get('flux')
        if flux is None:
            raise ValueError(f"Missing flux for line {row}.")
        error = line.get('flux_error')
        if error is None and line.get('flux_error_percent') is not None:
            error = flux * (line['flux_error_percent'] / 100.0)
        chosen.append((line, float(flux), None if error is None else float(error), is_upper_limit))
    if not chosen:
        raise ValueError("No lines were given.")

    # H2 keys by the line's own j_lower, so the ortho/para check is right for any line selection.
    keys = _rdm_line_keys([entry[0] for entry in chosen], molecule)
    fluxes, flux_errors, upper_limits = {}, {}, {}
    for key, (line, flux, error, is_upper_limit) in zip(keys, chosen):
        fluxes[key] = flux
        if error is not None:
            flux_errors[key] = error
        if is_upper_limit:
            upper_limits[key] = True
    molecular_data = _rdm_build_molecular_data([entry[0] for entry in chosen], keys, molecule)
    fit = _rotational_diagram(fluxes, flux_errors, molecular_data=molecular_data, OPR=opr, fit_opr=fit_opr,
                              opr_grid=opr_grid, fit1T=not fit2t, fit2T=fit2t, R=r_au, dist=dist_pc,
                              upper_limits=upper_limits, molecule=molecule, isotopologue=isotopologue)
    region = _region_note([(bool(line.get('calculated')) and 'region' in line, line.get('region')) for line in lines])
    if region:
        fit['region'] = region
    return fit


def fit_summed_spectrum(cubes_and_lines, imported_lines=None, molecule=None, isotopologue=1, opr=None,
            fit_opr=False, opr_grid=None, dist_pc=None, r_au=None, min_lines=None,
            contam_lines=None, region_masks=None,
            fit2t=False):
    """Fit one rotational diagram to the summed spectrum of each cube, one line per pair.
    This is the fit of the summed spectrum of the cubes in one call (each line fitted alone), and it is the
    "whole-cube summed spectrum" fit that Run Map shows. calculate_fluxes and run_fit are the two buttons. No convolution or reprojection is needed
    here, since every pixel of every cube is summed. A line can also come from a map that was made
    before (see load_line_map): the function sums that map, because there is nothing left to fit.

    Args:
        cubes_and_lines (list): (CubeData, line_dict) pairs, one per line. A line dict has
            'wavelength', 'a_coeff', 'e_upper', 'Gp', and 'branch'/'j_lower' for H2 S-branch
            lines (the rows of fetch_hitran_lines or load_line_fluxes). Lines from the same cube
            repeat that cube in the pairs. Can be empty when every line comes from a loaded map.
        imported_lines (list, optional): Line dicts from load_line_map
        molecule (str, optional): Species name; 'H2' uses the OPR-capable fitter. None takes it from the lines
        isotopologue (int): HITRAN isotopologue number, ignored for H2
        opr (float, optional): Fixed ortho-para ratio, H2 only
        fit_opr (bool): Grid-search OPR to minimize chi-squared, H2 only
        opr_grid (array, optional): OPR values to search, H2 only
        dist_pc (float): Source distance in parsecs. Required, no default is assumed
        r_au (float, optional): Emitting region radius in AU. None reports Ncol as a total
            molecule count instead of a column density
        min_lines (int, optional): Fewest detected lines needed before fitting. None gives 3 for 1T and 5 for 2T,
            as the window does
        contam_lines (pd.DataFrame, optional): Contaminating lines to give their own component in
            the fit, same format create_flux_map accepts
        region_masks (dict, optional): {CubeData: 2D boolean mask}. Only these pixels are summed for that
            cube, as with Import Region in the GUI. A cube that is not in the dict sums every pixel.
        fit2t (bool): Report the two-temperature fit instead of 1T

    Returns:
        dict: 'status' (int, one of STATUS_OK/STATUS_TOO_FEW_LINES/STATUS_FIT_FAILED),
            'n_lines', 'n_pixels' (total spaxels summed, across every cube), 'n_cubes',
            and on STATUS_OK also 'results'; otherwise 'reason'
    """
    cubes_and_lines = list(cubes_and_lines)
    molecule = _molecule_of([line for _, line in cubes_and_lines] + list(imported_lines or []), molecule)
    return _rdm_fit_summed_spectrum(cubes_and_lines, imported_lines, molecule=molecule,
                        isotopologue=isotopologue, opr=opr, fit_opr=fit_opr,
                        opr_grid=opr_grid, dist_pc=dist_pc, r_au=r_au,
                        min_lines=min_lines, contam_lines=contam_lines, region_masks=region_masks,
                        fit2t=fit2t)


def fit_map_pixel(result, x, y):
    """Fit one pixel of a map again, as a click on a pixel of the window does. It uses the line maps
    and the fit settings of the map, so the fit is the same as the one in the map.

    Args:
        result (dict): Output of run_map
        x (int): Spatial x index on the result's common grid
        y (int): Spatial y index on the result's common grid

    Returns:
        dict: 'status' (int, one of STATUS_OK/STATUS_NO_DATA/STATUS_TOO_FEW_LINES/STATUS_FIT_FAILED),
            'n_lines' (int), and on STATUS_OK also 'results' (with '1T' or '2T'); otherwise 'reason'

    Raises:
        ValueError: if `result` does not keep its fit settings
    """
    if 'fit_settings' not in result:
        raise ValueError("This result does not keep its fit settings. Make it with run_map.")
    return _rdm_fit_map_pixel(result, x, y, **result['fit_settings'])


def save_rotational_diagram_map_fits(result, output_path):
    """Write a rotational-diagram-map result to a multi-extension FITS file:
    one image HDU each for T, T_err, Ncol, Ncol_err, n_lines, and status --
    plus T2/T2_err/Ncol2/Ncol2_err when the result is a 2T fit.

    Args:
        result (dict): Output of run_map
        output_path (str): Destination FITS path

    Returns:
        None
    """
    _rdm_save_fits(result, output_path)


# --- Rotational Diagram Map API: the steps of Run Map, one at a time ---

from .rotational_diagram_map import (
    calculate_maps as _rdm_calculate_maps,
    run_map as _rdm_combine,
    build_imported_map_payload as _rdm_build_imported_payload,
)
from .convolve_reproject import (
    convolution_preview as _convolution_preview,
    batch_convolution as _batch_convolution,
    convolve_reproject_maps as _convolve_reproject_maps,
    save_convolved_maps as _save_convolved_maps,
)
from .rotational_diagram_map import _peek_header, _has_real_error
from .line_catalog import match_nearest_hitran_line as _match_nearest_hitran_line


def calculate_maps(cubes_and_lines, contam_lines=None, n_jobs=None,
                             progress_callback=None, cancel_flag=None, n_sigma=DEFAULT_DETECTION_SIGMA):
    """Fit each line at the original resolution of its own cube. This is the Calculate Maps button of the
    rotational-diagram window, and the first step of Run Map. The next step is convolve_maps.
    Scripts that call this need an ``if __name__ == "__main__":`` guard on Windows/macOS.

    Args:
        cubes_and_lines (list): (CubeData, line_dict) pairs, one per line. Lines from the same cube
            repeat that cube in the pairs
        contam_lines (pandas.DataFrame, optional): Contaminating lines, or None
        n_jobs (int, optional): Number of worker processes for each cube. None uses the CPU cores (at most 8).
            The available memory can lower any value, as in the GUI.
        progress_callback (callable, optional): progress_callback(done_pixels, total_pixels)
        cancel_flag (object, optional): Object with a `.cancelled` attribute
        n_sigma (float): Detection threshold in noise sigmas (default 3.0). This is the only step that
            applies a threshold. The later steps use the maps as they are.

    Returns:
        dict: 'kept_lines', 'dropped_lines', 'original_flux_maps', 'original_flux_error_maps',
        'original_fit_flux_maps', 'original_status_maps', 'original_ul_ceiling_maps' (lists of 2D arrays, one
        for each kept line), 'original_wcs', 'original_headers', 'original_shapes', 'original_pix_arcsec',
        'original_instrument' and 'cube_filenames'. Pass it to convolution_preview, convolve_maps
        or save_line_maps.

    Raises:
        ValueError: if no pair is given, a cube has no celestial WCS or pixel scale, or two cubes
            share no sky coverage
    """
    return _rdm_calculate_maps(cubes_and_lines, contam_lines=contam_lines, n_jobs=n_jobs,
                               progress_callback=progress_callback,
                               cancel_flag=cancel_flag, n_sigma=n_sigma)


def _with_loaded_maps(original_result, imported_lines):
    """Add the loaded maps to the result of calculate_maps, as Convolve Maps does in the window.

    Args:
        original_result (dict): Result of calculate_maps, or None when every line is a loaded map
        imported_lines (list): Line dicts from load_line_map, or None

    Returns:
        dict: The result with every line

    Raises:
        ValueError: if there is no result of calculate_maps and no loaded map
    """
    if imported_lines:
        return _add_imported_maps(original_result, list(imported_lines))
    if original_result is None:
        raise ValueError("Give the result of calculate_maps, or imported_lines.")
    return original_result


def convolution_preview(original_result, imported_lines=None):
    """Show what convolve_maps will do, without doing it. This is the table that the GUI shows
    before Convolve Maps and Run Map. The line with the longest wavelength is the reference.

    Args:
        original_result (dict): Result of calculate_maps, or None when every line is a loaded map
        imported_lines (list, optional): Line dicts from load_line_map (Load Maps)

    Returns:
        dict: 'worst_pix_arcsec' (pixel scale of the reference line), 'dst_shape' (shape of the output
        grid), 'per_cube' (one dict for each line: 'wavelength', 'instrument', 'filename',
        'original_pix_arcsec', 'sigma_arcsec', 'sigma_pix') and 'dropped_lines'

    Raises:
        ValueError: if a line is from an instrument that has no PSF formula (only MIRI and NIRSpec have one)
    """
    return _convolution_preview(_with_loaded_maps(original_result, imported_lines))


def convolve_maps(original_result, imported_lines=None):
    """Convolve every original line map to the resolution of the line with the longest wavelength, and
    reproject it onto the grid of that line. This is the Convolve Maps button of the rotational-diagram
    window, and the second step of Run Map. The error maps go through the same steps.

    Args:
        original_result (dict): Result of calculate_maps, or None when every line is a loaded map
        imported_lines (list, optional): Line dicts from load_line_map (Load Maps). They join the lines of
            the cubes here, as in the window

    Returns:
        dict: 'kept_lines', 'line_flux_maps', 'line_flux_error_maps' (the convolved maps, all on one grid),
        'dst_wcs', 'dst_shape', 'worst_pix_arcsec', 'reference_wavelength', and the original maps that
        went in. Pass it to run_map or save_line_maps.

    Raises:
        ValueError: if a line is from an instrument that has no PSF formula (only MIRI and NIRSpec have one)
    """
    return _convolve_reproject_maps(_with_loaded_maps(original_result, imported_lines))


def batch_convolution(paths, wavelengths_um=None):
    """Convolve 2D maps to the resolution of the map with the longest wavelength, and reproject every
    map onto the grid of that map. This is the Batch Convolution of the 2D viewer. The maps can be
    any 2D FITS maps of MIRI or NIRSpec lines, for example the Area export of a Gaussian map or a
    map of line intensity. A map is a flux per pixel (for example erg/s/cm2) or a surface brightness
    (for example MJy/sr). Each result keeps the unit of its map.
    A surface brightness is multiplied by the solid angle of the pixel before the convolution and
    divided by the solid angle of the output pixel after it.

    Args:
        paths (list): Paths of the 2D FITS maps, at least two.
        wavelengths_um (list or dict, optional): Line wavelength of each map, in um. A list has one value
            per path, in order, and None keeps the header value of that map. A dict has a path or a file
            name as key. A value that you give replaces the header value. A map needs a wavelength from
            its header (LINEWAVE, or LAMMIN and LAMMAX) or from this argument.

    Returns:
        dict: 'reference' (file name of the map with the longest wavelength), 'reference_wavelength_um',
        'dst_shape' and 'maps'. 'maps' has one dict for each input, in the order of paths, with
        'filename', 'wavelength_um', 'is_reference', 'image', 'coverage' (overlap fraction of each
        pixel), 'header', 'sigma_arcsec' (size of the kernel, 0 for the reference), 'input_total' and
        'output_total' (flux sums, so that you can check that flux is kept). Pass it to save_convolved_maps.

    Raises:
        ValueError: if fewer than two maps are given, a file cannot be read, two maps share no sky
            coverage, a map is not from MIRI or NIRSpec, a unit is neither a flux per pixel nor a
            surface brightness, a wavelength is missing, or a convolution gives no valid pixel
    """
    return _batch_convolution(paths, wavelengths_um=wavelengths_um)


def save_convolved_maps(result, out_path):
    """Save the maps of batch_convolution as FITS files. Each file is named ``matched_`` and the name of the
    input file. It has the image, and the overlap fraction of each pixel in the extension COVERAGE.
    This is the ZIP file that Batch Convolution of the 2D viewer writes.

    Args:
        result (dict): Result of batch_convolution
        out_path (str): Path of a ZIP file (a path that ends with .zip), or of a folder. A folder is
            made if it does not exist.

    Returns:
        list: The files that were written. For a ZIP file, the names of the files inside it.
    """
    return _save_convolved_maps(result, out_path)


def run_map(convolved_result, molecule=None, isotopologue=1, opr=None, fit_opr=False,
                      opr_grid=None, dist_pc=None, r_au=None, min_lines=None, region_fit=None,
                      progress_callback=None, cancel_flag=None, fit2t=False):
    """Fit a rotational diagram at every pixel of the convolved line maps. This is the last step of
    Run Map. It has no detection threshold of its own. The threshold was set in calculate_maps.

    Args:
        convolved_result (dict): Result of convolve_maps
        molecule (str, optional): Species name. 'H2' uses the fitter with the ortho-para ratio. None takes it
            from the lines.
        isotopologue (int): HITRAN isotopologue number, not used for H2
        opr (float, optional): Fixed ortho-para ratio, H2 only
        fit_opr (bool): Search the ortho-para ratio at every pixel, H2 only
        opr_grid (array, optional): Ratios to search, H2 only
        dist_pc (float): Distance in parsecs. Required, no default is assumed
        r_au (float, optional): Emitting radius in AU. A map does not use the value: with a radius,
            N is per cm^2 of the area of each pixel. None gives molecules per pixel.
        min_lines (int, optional): Fewest detected lines that a pixel needs for a fit. None gives 3 for 1T and 5 for 2T
        region_fit (dict, optional): Result of fit_summed_spectrum, to add the fit of the summed region
        progress_callback (callable, optional): progress_callback(done_pixels, total_pixels)
        cancel_flag (object, optional): Object with a `.cancelled` attribute
        fit2t (bool): Report the two-temperature fit instead of the one-temperature fit

    Returns:
        dict: The map: 'T', 'T_err', 'Ncol', 'Ncol_err', 'T2',
        'T2_err', 'Ncol2', 'Ncol2_err', 'n_lines', 'status', 'dst_wcs' and more. Save it with
        save_rotational_diagram_map_fits.
    """
    molecule = _molecule_of(convolved_result["kept_lines"], molecule)
    result = _rdm_combine(convolved_result, molecule=molecule, isotopologue=isotopologue, opr=opr,
                          fit_opr=fit_opr, opr_grid=opr_grid, dist_pc=dist_pc, r_au=r_au,
                          min_lines=min_lines, region_fit=region_fit, progress_callback=progress_callback,
                          cancel_flag=cancel_flag, fit2t=fit2t)
    return _keep_fit_settings(result, isotopologue, opr_grid, fit_opr)


def _keep_fit_settings(result, isotopologue, opr_grid, fit_opr):
    """Keep the settings of a map with it. fit_map_pixel uses them, as a click on a pixel
    of the window uses the settings of its map.

    Args:
        result (dict): The map result.
        isotopologue (int): Isotopologue number of the map fit.
        opr_grid (array): Ortho-para ratios that the map searched, or None.
        fit_opr (bool): The map searched the ortho-para ratio.

    Returns:
        result (dict): The same dict, with 'fit_settings'.
    """
    kept = {key: result[key] for key in ('molecule', 'opr', 'dist_pc', 'r_au', 'min_lines', 'fit2t')}
    result['fit_settings'] = {**kept, 'isotopologue': isotopologue, 'opr_grid': opr_grid, 'fit_opr': fit_opr}
    return result


def load_line_map(fits_path, species=None, wavelength=None, error_pct=None):
    """Read a flux map that was made before, for example by Export of the Gaussian map, as one line
    of a rotational diagram. This is the Load Maps (Import Map) button. The line has no cube. Its map
    goes into convolve_maps.

    The species and the wavelength come from the FITS header (the MOLECULE and LINEWAVE keywords) when
    it has them. A value that you give replaces the header value. The Einstein A, the upper energy and
    the statistical weight come from the header, or from the HITRAN line nearest to the wavelength.

    Args:
        fits_path (str): Path of the FITS file of the flux map
        species (str, optional): Species, for example 'H2'. Needed if the header has no MOLECULE keyword.
        wavelength (float, optional): Line wavelength in um. Needed if the header has no LINEWAVE keyword.
        error_pct (float, optional): Flat error in percent of the flux. Needed if the file has no error
            map (an ERR extension). It is not used if the file has one.

    Returns:
        dict: A line dict with 'wavelength', 'species', 'transition', 'hitran_matched' and 'imported_map'
        (the map, its error, its WCS and its pixel scale). If HITRAN has no match, 'hitran_matched' is
        False and the line has no A, E_u or g_u, so it is not fitted until you add them.

    Raises:
        ValueError: if the species, the wavelength or the error percent is needed and not given,
            or the file has no 2D image with a celestial WCS
    """
    found = _peek_header(fits_path)
    if species is None and found.get("MOLECULE"):
        species = str(found["MOLECULE"])
    if not species or not str(species).strip():
        raise ValueError(f"{fits_path} has no MOLECULE keyword. Give species, for example 'H2'.")
    species = str(species).strip().upper()
    if wavelength is None and found.get("LINEWAVE") is not None:
        try:
            wavelength = float(found["LINEWAVE"])
        except (TypeError, ValueError):
            wavelength = None
    if wavelength is None:
        raise ValueError(f"{fits_path} has no usable LINEWAVE keyword. Give wavelength, in um.")
    wavelength = float(wavelength)
    if _has_real_error(fits_path):
        error_pct = 0.0
    elif error_pct is None:
        raise ValueError(f"{fits_path} has no error map. Give error_pct, the flat error in percent of the flux.")
    payload = _rdm_build_imported_payload(fits_path, error_pct)

    if all(key in found for key in ("A_UL", "E_UPPER", "G_U", "TRANSITN")):
        best_match = {'a_coeff': found['A_UL'], 'e_upper': found['E_UPPER'], 'Gp': found['G_U'],
                      'transition': found['TRANSITN'], 'j_lower': found.get('JLOWER'),
                      'branch': found.get('BRANCH')}
    else:
        try:
            hitran_lines, _meta = fetch_hitran_data(
                wavelength - 0.01, wavelength + 0.01, molecule=species, isotopologue=1)
        except Exception as error:
            warnings.warn(f"Could not fetch HITRAN data for {species} at {wavelength:.6f} um: {error}")
            hitran_lines = []
        best_match = _match_nearest_hitran_line(hitran_lines, wavelength)

    if best_match:
        line = {'wavelength': wavelength, 'hitran_matched': True,
                'a_coeff': best_match.get('a_coeff', 0.0), 'e_upper': best_match.get('e_upper', 0.0),
                'Gp': best_match.get('Gp', 1.0), 'j_lower': best_match.get('j_lower'),
                'branch': best_match.get('branch'), 'transition': best_match.get('transition', 'User Data'),
                'species': species}
    else:
        warnings.warn(f"No HITRAN match for {species} at {wavelength:.6f} um. A_ul, E_u and g_u are blank, "
                      "so this line is not fitted until you add them.")
        line = {'wavelength': wavelength, 'hitran_matched': False, 'transition': 'NA', 'species': species}
    line['imported_map'] = payload
    return line


# --- Map Saving API: the FITS files of the Save and Export buttons ---

from .map_export import (
    save_gaussian_map as _save_gaussian_map,
    save_gaussian_maps as _save_gaussian_maps,
    save_flux_map as _save_flux_map,
    save_line_maps as _save_line_maps,
)


def _map_peak(maps, peak_wavelength):
    """Give the line wavelength for the files of a Gaussian map. The window writes its Peak marker,
    so the API does not use the middle of the fit window.

    Args:
        maps (dict): Result of fit_gaussian_map.
        peak_wavelength (float): Value that the caller gave, or None.

    Returns:
        peak (float): The peak wavelength.

    Raises:
        ValueError: Neither the caller nor the maps give it.
    """
    peak = maps.get('peak_marker') if peak_wavelength is None else peak_wavelength
    if peak is None:
        raise ValueError("Give peak_wavelength, the Peak marker. These maps were not made from a fit that has one.")
    return float(peak)


def save_gaussian_map(cube_data, maps, parameter, out_path, lam_min, lam_max, peak_wavelength=None,
                      rest_wavelength=None, rest_label=None, systemic_velocity=0.0, species=None):
    """Save one parameter of a Gaussian map to a FITS file. This is the Export button of the Gaussian map
    window. The header has the fit window, the unit and the keywords that the parameter needs
    (for example VSYS for the Velocity map).

    Args:
        cube_data (CubeData): Loaded cube that the map was fitted on
        maps (dict): Result of fit_gaussian_map()
        parameter (str): One of 'area', 'area_error', 'amplitude', 'continuum', 'center', 'velocity',
            'sigma', 'fwhm', 'chi2', 'fit_status', 'success_mask'
        out_path (str): Path of the FITS file to write
        lam_min (float): Start of the fit window, in the wavelength unit of the cube
        lam_max (float): End of the fit window, in the wavelength unit of the cube
        peak_wavelength (float, optional): The Peak marker of the window, the line wavelength of the file.
            None uses the Peak of the fit that made the maps. It is necessary when the maps have none
        rest_wavelength (float, optional): Rest wavelength in um (vacuum). The Velocity map needs it.
        rest_label (str, optional): Short text that names the rest line, for the header
        systemic_velocity (float): Systemic velocity in km/s that the Velocity map is relative to
        species (str, optional): Species of the line, for example 'H2'. For the Area map only. It adds the
            HITRAN constants of the nearest line, so load_line_map can read the file.

    Returns:
        None

    Raises:
        ValueError: if the parameter is not known, the Velocity map has no rest_wavelength, or there is
            no peak wavelength
    """
    peak_wavelength = _map_peak(maps, peak_wavelength)
    _save_gaussian_map(cube_data, maps, parameter, out_path, lam_min, lam_max, peak_wavelength=peak_wavelength,
                       rest_wavelength=rest_wavelength, rest_label=rest_label,
                       systemic_velocity=systemic_velocity, species=species)


def save_gaussian_maps(cube_data, maps, out_dir, lam_min, lam_max, parameters=None, peak_wavelength=None,
                       rest_wavelength=None, rest_label=None, systemic_velocity=0.0, species=None,
                       base_name=None):
    """Save several parameters of a Gaussian map, one FITS file for each, in one folder. The names are
    <cube name>_gaussian_<parameter>.fits. The Velocity map is left out when there is no rest_wavelength.

    Args:
        cube_data (CubeData): Loaded cube that the map was fitted on
        maps (dict): Result of fit_gaussian_map()
        out_dir (str): Folder for the files. It is made if it does not exist.
        lam_min (float): Start of the fit window, in the wavelength unit of the cube
        lam_max (float): End of the fit window, in the wavelength unit of the cube
        parameters (list, optional): Parameter names, see save_gaussian_map. None writes all of them.
        peak_wavelength, rest_wavelength, rest_label, systemic_velocity, species: See save_gaussian_map
        base_name (str, optional): First part of each file name. None uses the name of the cube file.

    Returns:
        list: The paths of the files that were written

    Raises:
        ValueError: if there is no peak wavelength
    """
    peak_wavelength = _map_peak(maps, peak_wavelength)
    return _save_gaussian_maps(cube_data, maps, out_dir, lam_min, lam_max, parameters=parameters,
                               peak_wavelength=peak_wavelength, rest_wavelength=rest_wavelength,
                               rest_label=rest_label, systemic_velocity=systemic_velocity,
                               species=species, base_name=base_name)


def save_flux_map(result, out_path, species=None, cube_data=None):
    """Save a Flux Map result to a FITS file. This is the Export button of the Flux Map window. The first
    image is the flux map. The extensions hold the detection counts and the contaminating lines.

    Args:
        result (dict): Result of create_flux_map()
        out_path (str): Path of the FITS file to write
        species (str, optional): Species of the target lines, for example 'CO'. None uses the species of the
            result, as the window does.
        cube_data (CubeData, optional): Loaded cube. It gives the instrument name if the header has none.

    Returns:
        None
    """
    _save_flux_map(result, out_path, species=species or result.get('species'), cube_data=cube_data)


def save_line_maps(result, output_path, molecule=None):
    """Save the flux map of every line of a rotational-diagram result. This is the Save Maps button of the
    rotational-diagram window. The original maps go in 'Flux Maps' and the convolved maps in 'Convolved Maps',
    each with a fits and a png folder. Each file is <species>_<flux or convolved>_<wavelength>um.

    Args:
        result (dict): Result of calculate_maps (original maps), convolve_maps (convolved maps)
            or run_map (both)
        output_path (str): A folder, or a path that ends in .zip to write one zip file
        molecule (str, optional): Species name for the file names and headers. None uses the one in the
            result, or the species of its lines.

    Returns:
        dict: {'Flux Maps': number of original maps written, 'Convolved Maps': number of convolved maps
        written}. A group that the result does not have is not in the dict.

    Raises:
        ValueError: if the result has no line maps, or molecule is not given and the lines do not give
            one species
    """
    molecule = molecule or result.get('molecule') or _molecule_of(result.get('kept_lines') or [], None)
    return _save_line_maps(result, output_path, molecule=molecule)


# --- Regions and Tables API: the region files and the CSV files of the GUI ---

from .table_export import (
    make_region_mask as _make_region_mask,
    save_region_file as _save_region_file,
    load_region_file as _load_region_file,
    save_line_fluxes_csv as _save_line_fluxes_csv,
    load_line_fluxes_csv as _load_line_fluxes_csv,
    save_rotational_fit_text as _save_rotational_fit_text,
    line_fit_data as _line_fit_data,
    save_line_fit_file as _save_line_fit_file,
    save_pixel_fit_file as _save_pixel_fit_file,
)
from .map_export import save_image_region as _save_image_region
from .unit_converter import doppler_velocity_to_wavelength_factor as _doppler_factor


def make_region_mask(shape, coords, target_shape, verts=None):
    """Make a boolean mask of a region from its shape and its pixel coordinates. The mask has True for the
    pixels that the region touches, the same as a region that you draw in the GUI. Use it as mask in
    extract_region_spectrum, or in the region_masks of fit_summed_spectrum.

    Args:
        shape (str): 'POINT', 'RECTANGLE', 'CIRCLE', 'ELLIPSE' or 'POLYGON'
        coords (tuple): (x, y) for 'POINT'. (xmin, xmax, ymin, ymax) in pixels for 'RECTANGLE', 'CIRCLE' and
            'ELLIPSE'. The circle and the ellipse fill that box. Not used for 'POLYGON'.
        target_shape (tuple): (height, width) of the image, for example cube.cube.shape[1:]
        verts (array-like, optional): (N, 2) polygon vertices as (x, y) pixels. Needed for 'POLYGON'.

    Returns:
        numpy.ndarray: 2D boolean array of shape target_shape

    Raises:
        ValueError: if the shape is not known, or a polygon has no vertices
    """
    return _make_region_mask(shape, coords, target_shape, verts=verts)


def save_region(path, shape, coords, cube_data, verts=None, source_desc=None):
    """Save a region to a text file, as RA and Dec sky coordinates. This is Save Region in the GUI.
    The file works on any image of the same field. Read it with load_region.

    Args:
        path (str): Path of the text file to write
        shape (str): 'POINT', 'RECTANGLE', 'CIRCLE', 'ELLIPSE' or 'POLYGON'
        coords (tuple): Pixel coordinates, see make_region_mask
        cube_data (CubeData or dict): Loaded cube, or a 2D image from load_image (Save Region of the 2D
            viewer). Its WCS turns the pixels into sky coordinates.
        verts (array-like, optional): (N, 2) polygon vertices as (x, y) pixels. Needed for 'POLYGON'.
        source_desc (str, optional): Note for the header of the file. None uses the name of the cube or image file.

    Returns:
        None

    Raises:
        ValueError: if the shape is not known, a polygon has no vertices, or the cube has no celestial WCS
    """
    _save_region_file(path, shape, coords, cube_data, verts=verts, source_desc=source_desc)


def load_region(path, cube_data):
    """Read a region file and turn it into a boolean mask on the pixel grid of a cube. This is Import Region
    in the GUI. The file can come from another image of the same field, because it holds sky coordinates.

    Args:
        path (str): Path of a region file that Save Region wrote
        cube_data (CubeData or dict): Loaded cube that the mask is for, or a 2D image from load_image

    Returns:
        numpy.ndarray: 2D boolean array, shape (ny, nx) of the cube or image. Use it as mask in
        extract_region_spectrum, or in the region_masks of fit_summed_spectrum.

    Raises:
        ValueError: if the file is not a region file, the cube has no celestial WCS, or the region
            is outside the cube
    """
    return _load_region_file(path, cube_data)


def save_line_fluxes(path, lines):
    """Save the line fluxes to a CSV file with the columns species, wavelength, flux, flux_error and
    upper_limit. This is Save Fluxes in the rotational-diagram window. Read it with load_line_fluxes.
    A line with no flux is not written.

    Args:
        path (str): Path of the CSV file to write
        lines (list): One dict for each line, with 'species', 'wavelength' (um), 'flux' and 'flux_error'
            (erg/s/cm2). A line with 'upper_limit' True is written as an upper limit.

    Returns:
        int: Number of lines written

    Raises:
        ValueError: if no line has a flux
    """
    return _save_line_fluxes_csv(path, lines)


def load_line_fluxes(path):
    """Read a CSV file of lines and add the HITRAN constants that the rotational diagram needs. This is
    Import from CSV in the rotational-diagram window. The file needs the columns species and wavelength
    (um). The columns flux, an error column and upper_limit are optional. Each line is matched to the
    nearest HITRAN line. A line with no match is flagged ('hitran_matched' False) and has no A, E_u and g_u.

    Args:
        path (str): Path of the CSV file

    Returns:
        list: One dict for each valid row. Each dict is a line for the (cube, line) pairs of
        fit_summed_spectrum and convolve_maps. A row with flux and flux_error
        also gives the fluxes for run_fit.

    Raises:
        ValueError: if the file is empty, has no species or wavelength column, or has no valid row
    """
    return _load_line_fluxes_csv(path)


def save_rotational_fit(path, results, header_text=None):
    """Save a rotational-diagram fit to a tab-separated text file: one row for each point of the diagram,
    then the fit line. This is Save Fit in the rotational-diagram window. The lines that start with "#" at
    the top hold the results.

    Args:
        path (str): Path of the text file to write
        results (dict): The 'results' of fit_summed_spectrum or fit_map_pixel, or the result of
            run_fit. It must have '_plot_data'.
        header_text (str, optional): Text for the "#" lines at the top. None writes the single numbers
            of the '1T' and '2T' entries.

    Returns:
        None

    Raises:
        ValueError: if results has no '_plot_data'
    """
    _save_rotational_fit_text(path, results, header_text=header_text)


# --- 2D Images API: the tools of the 2D viewer ---
from .fits_export import write_fits_product as _write_fits_product
from .unit_converter import sky_wcs_problem
from .table_export import (
    contour_line_arrays as _contour_line_arrays,
    contour_source_lines as _contour_source_lines,
    image_contour_segments as _image_contour_segments,
    read_contour_groups as _read_contour_groups,
    save_contour_file as _save_contour_file,
)
from .utils import (
    contour_levels as _contour_levels,
    check_levels_inside_data as _check_levels_inside_data,
    make_2d_wcs as _make_2d_wcs,
    read_2d_fits as _read_2d_fits,
    rotate_image_with_header as _rotate_image_with_header,
    shift_image_header as _shift_image_header,
    viewer_wcs as _viewer_wcs,
)


def load_image(filename, hdu_index=None):
    """Read one 2D image of a FITS file, with its header. This is Load 2D FITS in the 2D viewer.
    The first HDU with a 2D image is used, and the third axis keywords of JWST files are removed
    from its header.

    Args:
        filename (str): Path of the FITS file
        hdu_index (int, optional): Index of the HDU to read. None reads the first 2D image.

    Returns:
        dict: The keys 'image' (2D array), 'header' (astropy Header), 'coverage' (2D array from a
        COVERAGE extension of the same shape, or None), 'hdu_index' (int) and 'filename'.

    Raises:
        ValueError: if the file has no image data, holds a data cube and no 2D image, or the chosen
            HDU is not a 2D image
        OSError: if the file cannot be read as FITS
    """
    return dict(_read_2d_fits(filename, hdu_index=hdu_index), filename=str(filename))


def rotate_image(image, header, angle, clockwise=False):
    """Turn a 2D image and its WCS together, so the sky position of every pixel stays the same.
    This is the Rotate button of the 2D viewer. The array grows to hold the turned image, and the
    pixels outside the image are NaN. The new header records the total rotation, clockwise, in IFUAROT.
    A multiple of 90 degrees only moves the pixels. Other angles share each pixel by area: a flux
    per pixel (BUNIT) keeps its total, and other units get the mean by area.

    Args:
        image (numpy.ndarray): 2D array of pixel values, as load_image gives it
        header (astropy.io.fits.Header): Header of the image, with complete sky coordinates
        angle (float): Rotation in degrees from this image
        clockwise (bool): False, the default as in the window, turns the image counter-clockwise as drawn
            (origin='lower'). True turns it clockwise.

    Returns:
        tuple: (image, header). Both are new. An angle of 0 gives the inputs back without change.

    Raises:
        ValueError: if the header has no complete sky coordinates, or its IFUAROT is not a number
    """
    if angle == 0.0:
        return image, header
    # A positive angle turns the image clockwise as drawn, so counter-clockwise is negative.
    if not clockwise:
        angle = -angle
    return _rotate_image_with_header(image, header, angle)


def shift_image(header, ra_shift=0.0, dec_shift=0.0):
    """Move the sky coordinates of a 2D image, to correct a pointing offset of its instrument.
    This is the Shift button of the 2D viewer. The pixel values do not change, so the image has no
    argument here. The new header records the total shift in IFUASHRA and IFUASHDE.

    Args:
        header (astropy.io.fits.Header): Header of the image, with complete sky coordinates
        ra_shift (float): Move to the east in arcseconds, as an angle on the sky
        dec_shift (float): Move to the north in arcseconds

    Returns:
        astropy.io.fits.Header: A new header. Two shifts of 0 give the input back without change.

    Raises:
        ValueError: if the header has no complete sky coordinates, or a shift or the recorded
            shift is not a number
    """
    if ra_shift == 0.0 and dec_shift == 0.0:
        return header
    return _shift_image_header(header, ra_shift, dec_shift)


def save_image_fits(filename, image, header):
    """Save a 2D image and its header to a FITS file. This is Save FITS in the 2D viewer.
    An existing file is replaced.

    Args:
        filename (str): Path of the FITS file to write
        image (numpy.ndarray): 2D array of pixel values
        header (astropy.io.fits.Header): Header of the image

    Returns:
        None

    Raises:
        ValueError: if image does not have two axes
    """
    if np.ndim(image) != 2:
        raise ValueError(f"The image must have two axes. It has {np.ndim(image)}.")
    _write_fits_product(filename, image, header)


def save_slice(path, source, index=None, region=None):
    """Save a slice of a cube, or a 2D image, as the Save (disk) button beside it does. With a region,
    the pixels outside it are NaN. For a cube, give the slice number. For a 2D image, give the result
    of load_image.

    Args:
        path (str): Path of the FITS file to write
        source (CubeData or dict): Loaded cube, or a 2D image from load_image
        index (int, optional): Index of the slice along the spectral axis. Needed for a cube
        region (tuple, optional): (shape, coords) or (shape, coords, verts), see make_region_mask

    Returns:
        None

    Raises:
        ValueError: if a cube has no index, the index is outside the cube, or the region is not valid
        OSError: if the file cannot be written
    """
    is_image = isinstance(source, dict)
    if not is_image:
        if getattr(source, 'cube', None) is None:
            raise ValueError("A slice needs a loaded cube.")
        if index is None or not 0 <= index < source.cube.shape[0]:
            raise ValueError(f"Give the index of a slice, from 0 to {source.cube.shape[0] - 1}.")
    mask = None
    if region is not None:
        image_shape = source['image'].shape if is_image else source.cube.shape[1:]
        verts = region[2] if len(region) > 2 else None
        mask = _make_region_mask(region[0], region[1], image_shape, verts=verts)
    if is_image:
        _save_image_region(path, source['image'], source['header'], mask)
    else:
        source.export_slice_fits(index, path, mask=mask)


def save_pixel_fit(path, maps, cube, pixel):
    """Save the spectrum and the fit of one pixel of a Gaussian map to a text file. This is Save Fit in
    the window that opens when you click a pixel. The fit is NaN outside the fit window, and
    everywhere if the pixel has no fitted Gaussian.

    Args:
        path (str): Path of the text file to write
        maps (dict): Result of fit_gaussian_map
        cube (CubeData): The cube that the map was fitted on
        pixel (tuple): (x, y) pixel

    Returns:
        None

    Raises:
        ValueError: if the pixel is outside the map, or the map does not keep its fit window
        OSError: if the file cannot be written
    """
    from matplotlib.figure import Figure
    from .unit_converter import gaussian_map_unit_labels
    from .visualization import draw_pixel_fit

    lam_min, lam_max = _map_window(maps, None)
    x, y = pixel
    ny, nx = maps['is_detection'].shape
    if not (0 <= x < nx and 0 <= y < ny):
        raise ValueError(f"Pixel ({x}, {y}) is outside the map of {nx} x {ny} pixels.")
    flux_unit = cube.flux_unit or 'unknown unit'
    wave_unit = cube.wave_unit or 'um'
    labels = gaussian_map_unit_labels(flux_unit, wave_unit, header=cube.header,
                                      wavelength=(lam_min + lam_max) / 2.0)
    wavelength = _as_float_array(cube.wavelength)
    spectrum_unit = cube.spectrum_flux_unit or 'unknown unit'
    drawn = draw_pixel_fit(Figure(), cube.cube, wavelength, lam_min, lam_max, maps, y, x, spectrum_unit,
                           labels['wave'], cube.spectrum_scale)
    fit = np.full(len(wavelength), np.nan)
    fit[drawn['wave_mask']] = drawn['saved_fit']
    _save_pixel_fit_file(path, wavelength, cube.to_spectrum_units(cube.cube[:, y, x]), fit, x, y, lam_min, lam_max,
                         labels['wave'], spectrum_unit)


def save_line_fit(path, line):
    """Save the fit of one line of Calculate Fluxes to a text file. This is Save Fit in the fit view of
    a line in the rotational-diagram window.

    Args:
        path (str): Path of the text file to write
        line (dict): One line of the result of calculate_fluxes

    Returns:
        None

    Raises:
        ValueError: if the line has no fit
        OSError: if the file cannot be written
    """
    if not line.get('line_fit'):
        raise ValueError("This line has no fit. Use a line from calculate_fluxes that could be fitted.")
    _save_line_fit_file(path, line['line_fit'])


def _levels_text(levels):
    """Write contour levels as the text that the contour tools of the GUI read.

    Args:
        levels (str or list): Levels as text, or as a list of numbers and strings such as '50%'.

    Returns:
        str: Comma-separated levels.
    """
    return levels if isinstance(levels, str) else ", ".join(str(level) for level in levels)


def plot_contours(image, levels="3, 5, 10", sigma=None, ax=None, color="white", linewidth=1.0):
    """Find the contour lines of an image and draw them. This is Plot Contour in the 2D viewer.
    Without ax, the function draws the image and the lines in a new figure.

    A number N is a multiple of sigma: the median of the image plus N times sigma. A number with a
    % sign, for example '50%', is that percent of the largest finite pixel. The median and sigma
    come from a sigma-clipped fit of the image. Every level must be inside the range of the data.

    Args:
        image (numpy.ndarray): 2D array of pixel values
        levels (str or list): Levels, for example '3, 5, 50%' or [3, 5, '50%']
        sigma (float, optional): Sigma in the unit of the image. None measures it from the image.
        ax (matplotlib.axes.Axes, optional): Axes to draw the lines on. With None, the function makes a
            new figure and shows the image there first.
        color (str): Color of the lines
        linewidth (float): Width of the lines

    Returns:
        dict: 'levels' (the pixel values of the lines that were drawn, from low to high), 'segments'
        (one (level, vertices) tuple for each contour line, where vertices is an (N, 2) array of x
        and y; a level can have several lines) and 'ax' (the axes)

    Raises:
        ValueError: if a level or sigma is not a number, no level is given, a percent is not above 0,
            the image has no finite pixel, sigma is not above 0, or a level is outside the data range
    """
    pixel_levels = _contour_levels(image, _levels_text(levels), "" if sigma is None else str(sigma))
    _check_levels_inside_data(image, pixel_levels)
    segments = _image_contour_segments(image, pixel_levels)
    if ax is None:
        import matplotlib.pyplot as plt
        _, ax = plt.subplots()
        ax.imshow(image, origin="lower", cmap="gray")
    for _level, vertices in segments:
        ax.plot(vertices[:, 0], vertices[:, 1], color=color, linewidth=linewidth)
    return {"levels": [float(level) for level in pixel_levels], "segments": segments, "ax": ax}


def save_contours(filename, image, header, levels="3, 5, 10", sigma=None, image_name=None, on_header=None,
                  more_sets=None):
    """Find the contour lines of an image and save them to a text file. This is Plot Contour
    followed by Save Contour in the 2D viewer. Each row of the file has the level, the x and y pixel
    position, and the RA and Dec in degrees.

    The pixel positions are on the image that the lines are drawn on. That is this image, or the image
    of on_header, as with "Other Image (Match WCS)" in the viewer. Every level must be inside the
    range of the data. The RA and Dec let load_contours put the lines on any
    other image of the same field.

    Args:
        filename (str): Path of the text file to write
        image (numpy.ndarray): 2D array of pixel values, where the levels are measured
        header (astropy.io.fits.Header): Header of the image
        levels (str or list): Levels, see plot_contours
        sigma (float, optional): Sigma in the unit of the image. None measures it from the image.
        image_name (str, optional): Name of the image, for the header of the file. With None, the
            file has no lines about the image, its map name and the unit of the levels.
        on_header (astropy.io.fits.Header, optional): Header of another image. The lines are then
            drawn on the pixel grid of that image. Both headers need complete sky coordinates.
        more_sets (list, optional): More contour sets in the same file, as several Plot Contour runs on one
            panel give. Each is a dict with 'image' and 'header', and optionally 'levels', 'sigma' and
            'image_name'. They are drawn on the same pixel grid as the first set.

    Returns:
        None

    Raises:
        ValueError: if the levels are wrong (see plot_contours), or a level is outside the data range
        OSError: if the file cannot be written
    """
    target = header if on_header is None else on_header
    wcs, _ = _viewer_wcs(target)
    sets = [{"image": image, "header": header, "levels": levels, "sigma": sigma, "image_name": image_name,
             "other_grid": on_header is not None}]
    for entry in more_sets or []:
        sets.append(dict({"levels": "3, 5, 10", "sigma": None, "image_name": None}, **entry,
                         other_grid=entry["header"] is not target))
    groups = []
    for entry in sets:
        pixel_levels = _contour_levels(entry["image"], _levels_text(entry["levels"]),
                                       "" if entry["sigma"] is None else str(entry["sigma"]))
        _check_levels_inside_data(entry["image"], pixel_levels)
        if not entry["other_grid"]:
            segments = _image_contour_segments(entry["image"], pixel_levels)
        else:
            for name, side in (("header", entry["header"]), ("on_header", target)):
                problem = sky_wcs_problem(side)
                if problem is not None:
                    raise ValueError("A contour on another image needs complete sky coordinates in both images. "
                                     f"{name}: {problem}")
            segments = _image_contour_segments(entry["image"], pixel_levels, _make_2d_wcs(entry["header"]), wcs)
        groups.append((_contour_source_lines(entry["image_name"], entry["header"]), segments))
    has_sky = _save_contour_file(filename, groups, wcs)
    if not has_sky:
        warnings.warn("The RA and Dec columns are empty, because the image has no complete sky coordinates.")


def load_contours(filename, header=None):
    """Read a contour file and give its lines on the pixel grid of an image. This is Load Contour in
    the 2D viewer. The lines come from the RA and Dec in the file, so the file can come from another
    image of the same field.

    NaN separates two contour lines in x and y. Draw them with matplotlib: ax.plot(lines['x'], lines['y']).
    A file from an older version does not mark its lines, so there a jump of more than 5 pixels
    starts a new line.

    Args:
        filename (str): Path of a file that save_contours wrote
        header (astropy.io.fits.Header, optional): Header of the image that the lines go on. Without
            it, or if the file has no RA and Dec, the lines are at the saved pixel positions, and a
            warning says so.

    Returns:
        dict: The keys 'x' and 'y' (arrays of pixel positions), 'used_sky' (True if the positions
        come from RA and Dec) and 'segments' (one tuple for each contour line, as (level, vertices)
        tuples, where vertices is an (N, 2) array of x and y).

    Raises:
        OSError: if the file cannot be read
        ValueError: if the file has no contour rows
    """
    wcs = None if header is None else _viewer_wcs(header)[0]
    groups, used_sky = _read_contour_groups(filename, wcs)
    segments = [segment for _, group in groups for segment in group]
    x_plot, y_plot = _contour_line_arrays(segments)
    if not used_sky:
        warnings.warn("This contour file has no RA/Dec, or no header was given, so the lines are at their "
                      "saved pixel positions. They line up only if the image has the same pixel grid as "
                      "the image that the file came from.")
    return {"x": x_plot, "y": y_plot, "used_sky": used_sky, "segments": segments}


def superimpose(rows, figsize=(7, 6)):
    """Draw contours and colormap images over one base image and give the matplotlib figure. This is
    Produce in Batch Superimposition. Each row is one layer. Row 1 is the base image, and each next
    row goes on top. This function loads PyQt5 when you call it, but it opens no window.

    A row is a dict with the columns of the table as keys, or a SuperimpositionRow. Only 'source',
    the path of a 2D FITS file with sky coordinates, is needed. These keys are known:
    'mode' ('Image' or 'Contour', default 'Image'), 'cmap' (a matplotlib colormap, or 'Pure Red',
    'Pure Green', 'Pure Blue'; default 'magma' for row 1 and 'hot' for the others), 'scale' (a dict
    with 'scale', 'gamma', 'range_mode', 'vmin', 'vmax', 'p_lo', 'p_hi', see ScaleSettings), 'alpha'
    (0.1 to 1, default 1.0 for row 1 and 0.5 for the others), 'rotation' (degrees, clockwise; it turns the whole
    figure for row 1, and it must be 0 for every other row), 'ra_shift' and 'dec_shift' (arcseconds
    to the east and to the north, default 0; they must be 0 for row 1), and, for a Contour row, 'color',
    'line_style', 'thickness', 'levels' (default '3, 5, 10'), 'sigma' (text, default '' for
    automatic) and 'contour_alpha' (default 0.8). Every row after row 1 is placed on row 1 by its
    sky coordinates and its shift, and each image keeps its own pixel size.

    Args:
        rows (list): The rows, from the base image to the top layer
        figsize (tuple): Width and height of the figure in inches (default (7, 6), as in the GUI)

    Returns:
        matplotlib.figure.Figure: The figure. Use figure.savefig("name.png") to save it.

    Raises:
        ValueError: if there is no row, a row has no 'source' or an unknown key or mode, row 1 is
            not an Image row, a file has no 2D image or no sky
            coordinates, row 1 has a shift, a shift is not a finite number, a row after row 1 has a
            rotation, the levels are wrong or outside the data of their image, or a row has no
            sky area in common with the base
        OSError: if a file cannot be read as FITS
    """
    from matplotlib.figure import Figure
    from .scale_dialog import ScaleSettings
    from .superimposition_dialog import (
        BASE_CMAP, MODE_CONTOUR, MODE_IMAGE, SUPERIMPOSITION_CMAP, SuperimpositionRow,
        draw_superimposition, load_superimposition_image,
    )

    if not rows:
        raise ValueError("There is no row to draw.")
    built, images = [], {}
    for number, spec in enumerate(rows, start=1):
        if isinstance(spec, SuperimpositionRow):
            row = spec
        else:
            spec = dict(spec)
            if "source" not in spec:
                raise ValueError(f"Row {number} has no 'source', the path of a 2D FITS file.")
            spec.setdefault("mode", MODE_IMAGE)
            spec.setdefault("cmap", SUPERIMPOSITION_CMAP if number > 1 else BASE_CMAP)
            spec.setdefault("alpha", 0.5 if number > 1 else 1.0)
            if isinstance(spec.get("scale"), dict):
                spec["scale"] = ScaleSettings(**spec["scale"])
            try:
                row = SuperimpositionRow(**spec)
            except TypeError as error:
                raise ValueError(f"Row {number}: {error}")
        if row.mode not in (MODE_IMAGE, MODE_CONTOUR):
            raise ValueError(f"Row {number}: the mode must be '{MODE_IMAGE}' or '{MODE_CONTOUR}', not '{row.mode}'.")
        if row.source not in images:
            images[row.source] = load_superimposition_image(row.source)
        built.append(row)

    figure = Figure(figsize=figsize)
    draw_superimposition(figure, images, built)
    return figure


# --- Plotting API: the spectrum plot of the main window ---

_MARKER_ORDER = ('fit_left', 'peak', 'fit_right', 'noise_left', 'noise_right')


def _markers_of_fit(fit):
    """Give the markers that a single-line fit keeps, as {marker name: wavelength}.

    Args:
        fit (GaussianFitResult): Result of fit_gaussian or load_fit.

    Returns:
        dict: The markers that the fit has. Empty if it has none.
    """
    found = {}
    if getattr(fit, 'fit_window', None) is not None:
        found['fit_left'], found['fit_right'] = fit.fit_window
    if getattr(fit, 'peak_marker', None) is not None:
        found['peak'] = fit.peak_marker
    if getattr(fit, 'noise_window', None) is not None:
        found['noise_left'], found['noise_right'] = fit.noise_window
    return found


def _new_figure(figsize, default, layout=None):
    """Make a new pyplot figure for a plot of the API.

    Args:
        figsize (tuple): Size in inches given by the caller, or None.
        default (tuple): Size in inches that the window of the main application uses for this plot.
        layout (str): Layout engine name, for example 'tight', or None.

    Returns:
        matplotlib.figure.Figure: The new figure.
    """
    import matplotlib.pyplot as plt
    return plt.figure(figsize=figsize or default, layout=layout)


def _settle_tight_layout(figure):
    """Draw a figure that has the tight layout once, so its margins are the ones that the window shows.
    The window draws such a figure once when it updates the plot and again when it shows it, and each draw
    refines the margins a little. One draw here gives the same margins.

    Args:
        figure (matplotlib.figure.Figure): The figure of a plot.

    Returns:
        None
    """
    figure.canvas.draw()


def _needs_own_figure(kind, ax):
    """Raise an error if the caller gave axes to a plot that makes its own axes.

    Args:
        kind (str): Name of the plot, for the message.
        ax (matplotlib.axes.Axes): The axes that the caller gave, or None.

    Returns:
        None

    Raises:
        ValueError: if ax is not None.
    """
    if ax is not None:
        raise ValueError(f"{kind} has its own axes and colorbar, so ax cannot be used with it.")


def _region_parts(region):
    """Split a region description into its shape, coordinates and polygon vertices.

    Args:
        region (tuple): (shape, coords) or (shape, coords, verts), see plot.

    Returns:
        parts (tuple): (shape, coords, verts), with the shape in capitals and verts None when not given.

    Raises:
        ValueError: if the region is not a tuple of two or three items.
    """
    if not isinstance(region, (tuple, list)) or len(region) not in (2, 3):
        raise ValueError("A region is (shape, coords) or (shape, coords, verts).")
    shape, coords = str(region[0]).upper(), region[1]
    verts = region[2] if len(region) == 3 else None
    return shape, coords, verts


def slice_stats(cube_data, index, region=None):
    """Give the statistics of a slice, as the stats panel of a slice shows them: the minimum, maximum, mean, sum and
    standard deviation of the pixels, and the color range of the plot. With a region, the numbers are for the pixels
    of the region. With a 'POINT' region, they are for that one pixel.

    Args:
        cube_data (CubeData): Loaded cube from load_cube()
        index (int): Index of the slice along the spectral axis
        region (tuple, optional): (shape, coords) or (shape, coords, verts), see plot. None uses the whole slice

    Returns:
        dict: 'min', 'max', 'mean', 'sum' and 'std' (in the unit of the cube), 'spectrum_sum' (the sum in the unit
        of the spectra, which equals the region spectrum at this slice), 'n_pixels', 'unit' and 'text' (the text of
        the stats panel). For a 'POINT', the keys are 'x', 'y', 'value', 'unit' and 'text'

    Raises:
        ValueError: if the cube has no slices, the index is outside the cube, the region is not valid, or the region
            has no pixel in the slice
    """
    from .scale_dialog import (ScaleSettings, whole_image_stats_text, region_stats_lines, pixel_stats_lines,
                               stats_with_scaling)
    from .unit_converter import clean_flux_unit, slice_sum_text

    if getattr(cube_data, 'cube', None) is None:
        raise ValueError("Slice statistics need a loaded cube.")
    if not -cube_data.cube.shape[0] <= index < cube_data.cube.shape[0]:
        raise ValueError(f"The cube has {cube_data.cube.shape[0]} slices. Slice {index} is outside it.")
    image = cube_data.get_slice(index % cube_data.cube.shape[0])
    flux_unit = getattr(cube_data, 'flux_unit', '')
    unit = clean_flux_unit(flux_unit) if flux_unit else ""
    sum_text = lambda total: slice_sum_text(cube_data, total)
    whole = whole_image_stats_text(image, unit, ScaleSettings(), sum_text)
    if region is None:
        values = image
    else:
        shape, coords, verts = _region_parts(region)
        if shape == 'POINT':
            x, y = int(round(coords[0])), int(round(coords[1]))
            if not (0 <= y < image.shape[0] and 0 <= x < image.shape[1]):
                raise ValueError(f"The pixel ({x}, {y}) is outside the slice.")
            value = float(image[y, x])
            text = stats_with_scaling(pixel_stats_lines(x, y, value, unit), whole)
            return {'x': x, 'y': y, 'value': value, 'unit': unit, 'text': text}
        values = image[_make_region_mask(shape, coords, image.shape, verts=verts)]
        if values.size == 0:
            raise ValueError("The region has no pixel in this slice.")
    total = float(np.nansum(values))
    text = whole if region is None else stats_with_scaling(region_stats_lines(values, unit, sum_text), whole)
    return {'min': float(np.nanmin(values)), 'max': float(np.nanmax(values)), 'mean': float(np.nanmean(values)),
            'sum': total, 'std': float(np.nanstd(values)), 'spectrum_sum': total * cube_data.spectrum_scale,
            'n_pixels': int(values.size), 'unit': unit, 'text': text}


def _plot_slice(cube, index, side, cmap, ax, figsize, grid, region=None, scale=None):
    """Plot one slice of a cube with the drawing code of the slice panels of the main window.

    Args:
        cube (CubeData): Loaded cube.
        index (int): Index of the slice along the spectral axis.
        side (str): 'left' or 'right', the name in the title.
        cmap (str): Colormap name, or None for the default of the main window.
        ax (matplotlib.axes.Axes): Must be None. A slice needs its own axes.
        figsize (tuple): Size of the new figure, in inches, or None.
        grid (bool): True to show the RA/Dec grid. It needs complete sky coordinates in the header.
        region (tuple): A region to draw, see plot, or None.
        scale (ScaleSettings): Scale and color range, or None for Linear with an Auto range.

    Returns:
        matplotlib.axes.Axes: The axes with the slice.

    Raises:
        ValueError: if the first argument is not a cube, ax is given, or the index is outside the cube.
    """
    from .visualization import SlicePlotter, slice_title
    from .region_selector import region_patch
    from .unit_converter import clean_flux_unit
    from .utils import make_2d_wcs

    if getattr(cube, 'cube', None) is None:
        raise ValueError("A slice needs a loaded cube as the first argument.")
    _needs_own_figure("A slice", ax)
    if not -cube.cube.shape[0] <= index < cube.cube.shape[0]:
        raise ValueError(f"The cube has {cube.cube.shape[0]} slices. Slice {index} is outside it.")
    index = index % cube.cube.shape[0]
    wave = float(_as_float_array(cube.wavelength)[index])
    plotter = SlicePlotter(_new_figure(figsize, (4, 4)))
    plotter.set_wcs(make_2d_wcs(cube.header))
    flux_unit = getattr(cube, 'flux_unit', '')
    plotter.plot_slice(cube.get_slice(index), slice_title(side.capitalize(), index, wave, cube.wave_unit),
                       cmap=cmap, settings=scale, flux_unit=clean_flux_unit(flux_unit) if flux_unit else "")
    if grid and plotter.wcs is not None:
        plotter.set_grid(True)
    if region is not None:
        shape, coords, verts = _region_parts(region)
        if shape == 'POINT':
            plotter.update_pixel_marker(coords[0], coords[1])
        else:
            plotter.ax.add_patch(region_patch(shape, coords, verts))
    return plotter.ax


# Parameter names of the plots of a Gaussian map: the API name, and the name in the Parameter box of the window.
_GAUSSIAN_MAP_NAMES = {
    'area': 'Area (AUC)', 'area_error': 'Area Error', 'amplitude': 'Amplitude', 'continuum': 'Continuum',
    'center': 'Center', 'velocity': 'Velocity', 'sigma': 'Sigma', 'fwhm': 'FWHM', 'chi2': 'chi2 (fit quality)',
    'fit_status': 'Fit Status', 'success_mask': 'Success Mask', 'residuals': 'Residuals',
}


def _plot_gaussian_map(maps, parameter, cube, window, cmap, rest_wavelength, rest_species, systemic_velocity,
                       ax, figsize, scale=None):
    """Plot one parameter of a Gaussian map with the drawing code of the Gaussian map window.

    Args:
        maps (dict): Result of fit_gaussian_map.
        parameter (str): A key of _GAUSSIAN_MAP_NAMES.
        cube (CubeData): The cube that the map was fitted on, for the units.
        window (tuple): (low, high) fit window, or None to use the one that the map keeps.
        cmap (str): Colormap name, or None for the default colormap of the parameter.
        rest_wavelength (float): Rest wavelength in um (vacuum), for the velocity map.
        rest_species (str): Species of the rest line, for the title of the velocity map.
        systemic_velocity (float): Systemic velocity in km/s, for the velocity map.
        ax (matplotlib.axes.Axes): Must be None.
        figsize (tuple): Size of the new figure, in inches, or None.
        scale (ScaleSettings): Scale and color range, or None for Linear with an Auto range.

    Returns:
        matplotlib.axes.Axes: The axes with the map.

    Raises:
        ValueError: if the parameter is not known, no cube or window is given, the velocity map has no rest line,
            or a scale is given for a parameter that has none (the fit status and the success mask).
    """
    from .visualization import draw_gaussian_map, GAUSSIAN_MAP_CATEGORICAL

    _needs_own_figure("A Gaussian map", ax)
    if parameter not in _GAUSSIAN_MAP_NAMES:
        raise ValueError(f"Unknown parameter '{parameter}'. Use one of: {', '.join(_GAUSSIAN_MAP_NAMES)}.")
    if scale is not None and _GAUSSIAN_MAP_NAMES[parameter] in GAUSSIAN_MAP_CATEGORICAL:
        raise ValueError(f"The '{parameter}' map has fixed colors, so it has no scale.")
    if cube is None:
        raise ValueError("A Gaussian map needs cube=, the cube that it was fitted on, for the units.")
    window = _map_window(maps, window)
    velocity = None
    if parameter == 'velocity':
        if rest_wavelength is None:
            raise ValueError("The velocity map needs rest_wavelength= (um, vacuum), as the window asks for a rest line.")
        velocity = create_velocity_map(cube, maps, rest_wavelength, systemic_velocity)
    units = _gaussian_map_units(cube, window)
    figure = _new_figure(figsize, (8, 6), 'tight')
    axes = figure.add_subplot(111)
    draw_gaussian_map(figure, axes, maps, _GAUSSIAN_MAP_NAMES[parameter], units, cmap or "Default", scale,
                      velocity=velocity, rest_species=rest_species, systemic_velocity=systemic_velocity)
    _settle_tight_layout(figure)
    return axes


_FLUX_MAP_KINDS = ('flux', 'detection', 'contam_flux', 'contam_detection')


def _flux_pixel(result, cube, pixel):
    """Check a clicked pixel of a flux map, and give its position as whole numbers.

    Args:
        result (dict): Result of create_flux_map.
        cube (CubeData): The cube of the map.
        pixel (tuple): (x, y) pixel.

    Returns:
        tuple: (x, y) as int.

    Raises:
        ValueError: if the cube or the pixel is missing, or the pixel is outside the map.
    """
    if cube is None or pixel is None:
        raise ValueError("A pixel of a flux map needs cube= and pixel=(x, y).")
    x, y = int(pixel[0]), int(pixel[1])
    ny, nx = result['flux_map'].shape
    if not (0 <= x < nx and 0 <= y < ny):
        raise ValueError(f"Pixel ({x}, {y}) is outside the map, which has {nx} x {ny} pixels.")
    return x, y


def _plot_flux_pixel(result, cube, pixel, ax, figsize):
    """Plot the window of a clicked pixel of a flux map, with the drawing code of the window.

    Args:
        result (dict): Result of create_flux_map.
        cube (CubeData): The cube of the map.
        pixel (tuple): (x, y) pixel.
        ax (matplotlib.axes.Axes): Axes to draw on, or None.
        figsize (tuple): Size of the new figure, in inches, or None.

    Returns:
        matplotlib.axes.Axes: The axes with the plot.

    Raises:
        ValueError: if the pixel cannot be used or has no data, or the result keeps no line lists.
    """
    from .visualization import draw_flux_pixel_spectrum

    x, y = _flux_pixel(result, cube, pixel)
    inputs = result.get('pixel_inputs')
    if inputs is None:
        raise ValueError("This result keeps no line lists. Make it with create_flux_map.")
    spectrum = cube.get_pixel_spectrum(x, y)
    if spectrum is None or np.all(np.isnan(spectrum)):
        raise ValueError(f"Pixel ({x}, {y}) has no valid data.")
    wave_range = result.get('wave_range')
    fit = _extract_flux_internal(
        cube.wavelength, spectrum, inputs['target_catalog'], inputs['contam_catalog'],
        wave_min=wave_range[0] if wave_range else None, wave_max=wave_range[1] if wave_range else None,
        continuum_params=inputs['continuum_params'], header=cube.header, wave_unit=cube.wave_unit)
    if ax is None:
        ax = _new_figure(figsize, (10, 5)).add_subplot(111)
    draw_flux_pixel_spectrum(ax, cube, spectrum, fit, wave_range, inputs['excluded_wavelengths'],
                             result.get('species'), x, y)
    return ax


def _plot_flux_map(result, parameter, species, cmap, ax, figsize, scale=None):
    """Plot one map of a flux map result with the drawing code of the flux map window.

    Args:
        result (dict): Result of create_flux_map.
        parameter (str): 'flux', 'detection', 'contam_flux' or 'contam_detection'.
        species (str): Species of the target lines, for the title, or None to use the one that the map keeps.
        cmap (str): Colormap name, or None for 'viridis'.
        ax (matplotlib.axes.Axes): Must be None.
        figsize (tuple): Size of the new figure, in inches, or None.
        scale (ScaleSettings): Scale and color range of a flux map, or None for Linear with an Auto range.

    Returns:
        matplotlib.axes.Axes: The axes with the map.

    Raises:
        ValueError: if the parameter is not known, the result has no contaminating-line maps, or a scale is given
            for a map of line counts.
    """
    from .visualization import flux_map_view, draw_flux_map
    from .unit_converter import flux_map_units

    _needs_own_figure("A flux map", ax)
    if parameter not in _FLUX_MAP_KINDS:
        raise ValueError(f"Unknown parameter '{parameter}'. Use one of: {', '.join(_FLUX_MAP_KINDS)}.")
    if parameter.startswith('contam') and result.get('contam_flux_map') is None:
        raise ValueError("This flux map has no contaminating-line maps. Give a contamination catalog to create_flux_map.")
    label = flux_map_units(result.get('flux_unit'), result.get('header'))['flux_unit_label']
    view = flux_map_view(parameter, result['flux_map'], result['detection_map'], result.get('contam_flux_map'),
                         result.get('contam_detection_map'), _flux_map_species(result, species), label)
    if scale is not None and not view[3]:
        raise ValueError(f"The '{parameter}' map counts lines, so it has no scale.")
    figure = _new_figure(figsize, (7, 6), 'tight')
    axes = draw_flux_map(figure, view, cmap or 'viridis', scale)
    _settle_tight_layout(figure)
    return axes


_ROT_MAP_NAMES = ('temperature', 'temperature_error', 'column_density', 'column_density_error', 'lines_used',
                  'fit_mask')


def _plot_rot_diagram_map(result, parameter, cmap, ax, figsize, scale=None):
    """Plot one parameter of a rotational diagram map with the drawing code of the map window.

    Args:
        result (dict): Result of run_map.
        parameter (str): One of _ROT_MAP_NAMES.
        cmap (str): Colormap name, or None for 'inferno'.
        ax (matplotlib.axes.Axes): Must be None.
        figsize (tuple): Size of the new figure, in inches, or None.
        scale (ScaleSettings or tuple): Scale and color range, or None for Linear with an Auto range. For a 2T
            map with two panels, a pair (scale of T1, scale of T2). One value is the scale of the T1 panel.

    Returns:
        matplotlib.axes.Axes: The axes of the map (the left one, for a 2T fit).

    Raises:
        ValueError: if the parameter is not known, or a scale is given for the lines used or the fit mask.
    """
    from .visualization import draw_rot_diagram_map, ROT_DIAGRAM_MAP_PARAMS, ROT_DIAGRAM_CATEGORICAL_KEYS

    _needs_own_figure("A rotational diagram map", ax)
    if parameter not in _ROT_MAP_NAMES:
        raise ValueError(f"Unknown parameter '{parameter}'. Use one of: {', '.join(_ROT_MAP_NAMES)}.")
    index = _ROT_MAP_NAMES.index(parameter)
    scale_t1, scale_t2 = scale if isinstance(scale, tuple) else (scale, None)
    if (scale_t1 is not None or scale_t2 is not None) and ROT_DIAGRAM_MAP_PARAMS[index][1] in ROT_DIAGRAM_CATEGORICAL_KEYS:
        raise ValueError(f"The '{parameter}' map counts or flags pixels, so it has no scale.")
    has_two_panels = result.get('fit2t', False) and ROT_DIAGRAM_MAP_PARAMS[index][2] is not None
    if isinstance(scale, tuple) and not has_two_panels:
        raise ValueError(f"The '{parameter}' map has one panel, so give one scale, not a pair.")
    figure = _new_figure(figsize, (12, 6) if result.get('fit2t') else (7, 6))
    left, _right = draw_rot_diagram_map(figure, result, index, cmap or 'inferno', result.get('r_au'),
                                        scale_t1, scale_t2)
    return left if left is not None else figure.axes[0]


def _plot_line_map(result, line, cmap, ax, figsize, scale=None):
    """Plot the flux map of one line of a Calculate Maps or Convolve Maps result, as the PNG of Save Maps.

    Args:
        result (dict): Result of calculate_maps, convolve_maps or run_map.
        line (float or int): Wavelength of the line in um (the nearest line is used), or its index.
        cmap (str): Colormap name, or None for 'inferno'.
        ax (matplotlib.axes.Axes): Must be None.
        figsize (tuple): Size of the new figure, in inches, or None.
        scale (ScaleSettings): Scale and color range, or None for Linear with an Auto range.

    Returns:
        matplotlib.axes.Axes: The axes with the map.

    Raises:
        ValueError: if the result has no line maps or no line is near the wavelength.
    """
    from .visualization import draw_line_flux_map

    _needs_own_figure("A line map", ax)
    index, maps, lines = _line_map_choice(result, line)
    figure = _new_figure(figsize, (7, 5.5))
    return draw_line_flux_map(figure, maps[index], lines[index]['wavelength'], cmap, scale)


def _plot_pixel_fit(maps, cube, pixel, window, ax, figsize):
    """Plot the stored fit of one pixel of a Gaussian map, as the window of a click on the map does.

    Args:
        maps (dict): Result of fit_gaussian_map.
        cube (CubeData): The cube that the map was fitted on.
        pixel (tuple): (x, y) pixel.
        window (tuple): (low, high) fit window, or None to use the one that the map keeps.
        ax (matplotlib.axes.Axes): Must be None.
        figsize (tuple): Size of the new figure, in inches, or None.

    Returns:
        matplotlib.axes.Axes: The axes with the plot.

    Raises:
        ValueError: if no cube, pixel or window is given.
    """
    from .visualization import draw_pixel_fit

    _needs_own_figure("The fit of a pixel", ax)
    if cube is None or pixel is None:
        raise ValueError("The fit of a pixel needs cube= and pixel=(x, y).")
    window = _map_window(maps, window)
    figure = _new_figure(figsize, (8, 6), 'tight')
    x, y = pixel
    draw_pixel_fit(figure, cube.cube, cube.wavelength, window[0], window[1], maps, y, x,
                   cube.spectrum_flux_unit, cube.wave_unit, cube.spectrum_scale)
    _settle_tight_layout(figure)
    return figure.axes[0]


def _plot_diagram(result, highlight, ax, figsize):
    """Plot the rotational diagram of a fit with the drawing code of the fit windows.

    Args:
        result (dict): Result of run_fit (the style of the Run Fit window), of fit_summed_spectrum (the same
            style), or of fit_map_pixel (the style of the window of a pixel of the map).
        highlight (str): 'T1' or 'T2' to bold that component of a pixel fit, or None.
        ax (matplotlib.axes.Axes): Must be None.
        figsize (tuple): Size of the new figure, in inches, or None.

    Returns:
        matplotlib.axes.Axes: The axes with the diagram.

    Raises:
        ValueError: if the result has no fit to draw.
    """
    from .visualization import draw_rot_diagram, plot_rot_diagram

    _needs_own_figure("A rotational diagram", ax)
    if '_plot_data' in result:
        plot_data, pixel_style = result['_plot_data'], False
    elif isinstance(result.get('results'), dict) and '_plot_data' in result['results']:
        plot_data, pixel_style = result['results']['_plot_data'], 'n_pixels' not in result
    else:
        raise ValueError("This result has no fit to draw. Check its 'status'.")
    if pixel_style:
        figure = _new_figure(figsize, (6.5, 5))
        axes = figure.add_subplot(111)
        plot_rot_diagram(axes, plot_data, highlight=highlight)
        figure.set_layout_engine("tight")
        return axes
    figure = _new_figure(figsize, (6, 5))
    return draw_rot_diagram(figure, plot_data)


def _checked_scale(scale, allow_pair=False):
    """Check the scale argument of plot and turn it into ScaleSettings.

    Args:
        scale (ScaleSettings, dict, tuple or None): The scale argument of plot.
        allow_pair (bool): True for a rotational diagram map, which can have one scale for each of its two panels.

    Returns:
        ScaleSettings or tuple: The checked settings (a pair of them if a pair was given), or None.

    Raises:
        TypeError: if a scale is not a ScaleSettings, a dict or None.
        ValueError: if a setting is wrong (see scale_settings_from), or a pair is given where it is not allowed.
    """
    from .scale_dialog import scale_settings_from
    if isinstance(scale, (tuple, list)):
        if not allow_pair or len(scale) != 2:
            raise ValueError("Give one scale. Only a rotational diagram map with two panels takes a pair: "
                             "(scale of T1, scale of T2).")
        return tuple(scale_settings_from(item) for item in scale)
    return scale_settings_from(scale)


def plot(data, what=None, *, continuum=None, fit=None, markers=None, xlim=None, ax=None, wave_unit='um',
         figsize=None, slice=None, side='left', cmap=None, scale=None, grid=True, region=None, cube=None, pixel=None,
         window=None, rest_wavelength=None, rest_species=None, systemic_velocity=0.0, species=None, highlight=None,
         normalize=False, subtract_continuum=False, lines=None, contam_lines=None, error_bars=False,
         self_normalize=False):
    """Plot a result the way the main application does, with the same drawing code, so the plot is the
    same as in the window. What is drawn depends on the first argument:

    * a loaded cube: its spectrum (with ``continuum``, ``fit`` and ``markers``), or with ``slice=`` one slice (with
      ``region=`` a region drawn on it)
    * wavelengths and ``what`` = the flux: a spectrum, with the same overlays
    * the result of fit_gaussian_map, with ``what`` = 'area', 'area_error', 'amplitude', 'continuum', 'center',
      'velocity', 'sigma', 'fwhm', 'chi2', 'fit_status', 'success_mask' or 'residuals' (needs ``cube=``), or
      ``what='fit'`` with ``pixel=(x, y)``: the stored fit of one pixel, as a click on the map shows it
    * the result of create_flux_map, with ``what`` = 'flux', 'detection', 'contam_flux' or 'contam_detection', or
      ``what='pixel'`` with ``cube=`` and ``pixel=(x, y)``: the spectrum window of a clicked pixel
    * the result of run_map, with ``what`` = 'temperature',
      'temperature_error', 'column_density', 'column_density_error', 'lines_used' or 'fit_mask'
    * the result of calculate_maps, convolve_maps or run_map, with ``what`` = the wavelength of a line (the nearest
      line is used) or its index: the flux map of that line, as the PNG of Save Maps
    * the result of run_fit, fit_summed_spectrum or fit_map_pixel: the rotational diagram of the fit

    This function loads PyQt5 when you call it, but it opens no window.

    Args:
        data (CubeData, array-like or dict): What to plot, see above
        what (array-like, str, float or int, optional): The flux of a spectrum, the parameter of a map, or the
            line of a line map. See above
        continuum (array-like, optional): Continuum of a spectrum, same length as the wavelengths
        fit (GaussianFitResult or list, optional): For a spectrum: the result of fit_gaussian or load_fit, or the
            result of fit_multi_gaussian (the multi-Gaussian fit, with its contaminating lines)
        markers (dict or bool, optional): For a spectrum: {marker name: wavelength} with the names 'fit_left',
            'peak', 'fit_right', 'noise_left' and 'noise_right'. None draws the markers that a single-line fit
            keeps. False draws none
        xlim (tuple, optional): For a spectrum: (low, high) wavelength range to show. The flux axis fits the data
        ax (matplotlib.axes.Axes, optional): For a spectrum: axes to draw on. None makes a new figure. The other
            plots have their own axes and colorbar, so they cannot use it
        wave_unit (str): Unit of the wavelengths of a spectrum that is not a cube, for example 'um'
        figsize (tuple, optional): Size of the new figure, in inches. None uses the size that the window uses
        slice (int, optional): Index of a slice of the cube to plot, instead of the spectrum
        side (str): 'left' or 'right': the name that the title of a slice shows
        cmap (str, optional): Colormap. None uses the default of the plot in the window
        scale (ScaleSettings or dict, optional): The Scale tool of the window, for a slice or a map. A dict has the
            keys of ScaleSettings: 'scale' ('Linear', 'Log' or 'Power'), 'gamma' (above 0, for 'Power'),
            'range_mode' ('absolute' or 'percentile'), 'vmin' and 'vmax' (None is the minimum or maximum of the
            image), 'p_lo' and 'p_hi' (the percentiles, default 2 and 98). None is Linear with an Auto range. A map
            of flags or counts (fit_status, success_mask, detection, lines_used, fit_mask) has fixed colors, so a
            scale for it raises an error. A rotational diagram map with two panels also takes a pair
            (scale of T1, scale of T2)
        grid (bool): Show the RA/Dec grid on a slice. The main window starts with the grid on
        region (tuple, optional): A region to draw on a slice, as the main window draws a selection: (shape, coords)
            or (shape, coords, verts). Shape is 'RECTANGLE', 'CIRCLE', 'ELLIPSE' (coords = (xmin, xmax, ymin, ymax)),
            'POLYGON' (coords = None, verts = (N, 2) pixel vertices) or 'POINT' (coords = (x, y)). See make_region_mask
        cube (CubeData, optional): For a Gaussian map: the cube it was fitted on, for the units and the pixel spectrum
        pixel (tuple, optional): (x, y) pixel of a Gaussian map, with ``what='fit'``
        window (tuple, optional): (low, high) fit window of a Gaussian map. None uses the one that the map keeps
        rest_wavelength (float, optional): Rest wavelength in um (vacuum) for the velocity map
        rest_species (str, optional): Species of the rest line, for the title of the velocity map
        systemic_velocity (float): Systemic velocity in km/s, for the velocity map
        species (str, optional): Species of the target lines of a flux map, for the title
        highlight (str, optional): 'T1' or 'T2': bold that component in the diagram of a pixel fit
        normalize (bool): For a spectrum: the Normalize check box. The spectrum, the continuum and the fit curves are
            divided by the peak of the full spectrum (the largest finite value). With a cube as data, that is the peak
            of cube.spectrum, also when ``what`` is the spectrum of a region. With wavelengths as data, it is the peak
            of the flux that you give. A peak of 0 or below leaves them as they are, and a warning says so.
            A region spectrum on a cube also keeps the y-range of the full spectrum, as in the window, unless
            ``self_normalize``, ``subtract_continuum`` or ``xlim`` is given
        subtract_continuum (bool): For a spectrum: the Subtract Continuum button. The plot shows the spectrum minus
            ``continuum``, with the zero line, and the fit curves minus the continuum. Needs ``continuum``
        lines (list, optional): For a spectrum: the lines that Show Lines draws, as dashed vertical lines with the
            species name. The rows of fetch_hitran_lines, find_rest_lines or load_line_fluxes work
        contam_lines (pandas.DataFrame or str, optional): For a spectrum: contaminating lines to draw in black, as the
            window draws them after Contam. Lines. A DataFrame from load_contaminating_lines, or the path of the file
        error_bars (bool): For a spectrum: the Error bars check box. Draws the flux error of data that has one, for
            example the result of load_spectrum of a file with an error column. Raises an error if there is none
        self_normalize (bool): For a spectrum: the Self-Normalize check boxes. The spectrum is divided by its own
            peak, after the continuum subtraction if that is on. It replaces ``normalize``

    Returns:
        matplotlib.axes.Axes: The axes with the plot (the left panel for a 2T map)

    Raises:
        ValueError: if the data cannot be plotted, a parameter is not known, or an argument that the plot needs
            is missing
    """
    from types import SimpleNamespace
    from .visualization import (SpectrumPlotter, draw_marker, draw_continuum, draw_zero_level, draw_multi_gaussian_fits,
                                draw_spectrum_legend, draw_line_markers, draw_error_bars, spectrum_peak, spectrum_label,
                                normalization_divisor, spectrum_overlay_converter, spectrum_axis_label)

    is_rot_map = isinstance(data, dict) and 'T' in data and 'status' in data
    is_image = (isinstance(data, dict) and ('is_detection' in data or 'flux_map' in data or 'kept_lines' in data
                                            or is_rot_map)) or slice is not None
    if scale is not None and not is_image:
        raise ValueError("A scale is for a slice or a map. A spectrum and a diagram have no color scale.")
    uses_spectrum_options = (normalize or self_normalize or subtract_continuum or lines is not None
                             or contam_lines is not None or error_bars)
    if uses_spectrum_options and (is_image or (isinstance(data, dict))):
        raise ValueError("normalize, self_normalize, subtract_continuum, lines, contam_lines and error_bars are "
                         "for a spectrum.")
    scale = _checked_scale(scale, allow_pair=is_rot_map)

    if isinstance(data, dict):
        if 'is_detection' in data and 'amplitude' in data:
            if what == 'fit':
                if scale is not None:
                    raise ValueError("The fit of a pixel is a spectrum, so it has no scale.")
                return _plot_pixel_fit(data, cube, pixel, window, ax, figsize)
            return _plot_gaussian_map(data, what, cube, window, cmap, rest_wavelength, rest_species,
                                      systemic_velocity, ax, figsize, scale)
        if 'flux_map' in data and 'detection_map' in data:
            if what == 'pixel':
                if scale is not None:
                    raise ValueError("The spectrum of a pixel has no scale.")
                return _plot_flux_pixel(data, cube, pixel, ax, figsize)
            return _plot_flux_map(data, what, species, cmap, ax, figsize, scale)
        if 'kept_lines' in data and isinstance(what, (int, float, np.number)) and not isinstance(what, bool):
            return _plot_line_map(data, what, cmap, ax, figsize, scale)
        if is_rot_map:
            return _plot_rot_diagram_map(data, what, cmap, ax, figsize, scale)
        if 'kept_lines' in data and ('original_flux_maps' in data or 'line_flux_maps' in data):
            return _plot_line_map(data, what, cmap, ax, figsize, scale)
        if '_plot_data' in data or isinstance(data.get('results'), dict):
            return _plot_diagram(data, highlight, ax, figsize)
        raise ValueError("This result cannot be plotted. See the documentation of plot for the results it knows.")

    if hasattr(data, 'spectrum') and hasattr(data, 'wavelength'):
        cube_data = data
        if slice is not None:
            return _plot_slice(cube_data, slice, side, cmap, ax, figsize, grid, region, scale)
        wavelength, wave_unit = cube_data.wavelength, cube_data.wave_unit
        flux = cube_data.spectrum if what is None else what
        unit_source = cube_data
    else:
        if what is None:
            raise ValueError("Give the flux, or give a loaded cube.")
        wavelength, flux = data, what
        unit = getattr(flux, 'unit', None)
        unit_source = SimpleNamespace(spectrum_flux_unit='' if unit is None else unit.to_string(), flux_unit='',
                                      wave_unit=wave_unit)
    wl = _as_float_array(wavelength)
    values = _as_float_array(flux)
    if len(wl) != len(values):
        raise ValueError(f"The wavelengths ({len(wl)}) and the flux ({len(values)}) have different lengths.")

    if ax is None:
        figure = _new_figure(figsize, (10, 4))
    else:
        figure = ax.figure
    continuum_values = None if continuum is None else _as_float_array(continuum)
    if continuum_values is not None and len(continuum_values) != len(wl):
        raise ValueError(f"The wavelengths ({len(wl)}) and the continuum ({len(continuum_values)}) have different lengths.")
    if subtract_continuum and continuum_values is None:
        raise ValueError("subtract_continuum needs the continuum. Give continuum=.")
    # The same rules as the window: subtract the continuum, then divide.
    trace = values - continuum_values if subtract_continuum else values
    # The full spectrum of the cube, when another spectrum of that cube is plotted. It is the Full tab.
    full = None
    if hasattr(data, 'spectrum') and what is not None:
        full = data.spectrum
        unit = getattr(what, 'unit', None)
        if unit is not None and unit != u.dimensionless_unscaled:
            full = full.to(unit)
        full = _as_float_array(full)
    peak = None
    if self_normalize:
        peak = spectrum_peak(trace)
    elif normalize:
        # Normalize uses the full spectrum, so a region of a cube stays on the scale of the whole cube.
        peak = spectrum_peak(values if full is None else full)
    if (normalize or self_normalize) and (peak is None or peak <= 0):
        warnings.warn("The peak of the spectrum is 0 or below, so the spectrum cannot be divided by it. "
                      "The plot is not normalized.")
    divisor = normalization_divisor(peak) if (normalize or self_normalize) else 1.0
    shown = trace / divisor
    error_values = None
    if error_bars:
        error = getattr(unit_source, 'spectrum_error', None)
        if error is None:
            raise ValueError("error_bars needs data that has a flux error, for example the result of load_spectrum "
                             "of a file with an error column.")
        error_values = _as_float_array(error)
        if len(error_values) != len(wl):
            raise ValueError(f"The wavelengths ({len(wl)}) and the flux error ({len(error_values)}) have different lengths.")
    line_rows = list(lines or [])
    if contam_lines is not None:
        from .line_catalog import contaminating_line_rows
        line_rows += contaminating_line_rows(load_contaminating_lines(contam_lines)
                                             if isinstance(contam_lines, (str, os.PathLike)) else contam_lines)
    for number, row in enumerate(line_rows, start=1):
        if 'species' not in row or (row.get('lambda_micron') or row.get('wavelength')) is None:
            raise ValueError(f"Line {number} needs 'species' and 'wavelength'.")

    plotter = SpectrumPlotter(figure, wl, wave_unit, ax=ax)
    plotter.cube_data = unit_source
    plotter.plot_spectrum(shown)
    axes = plotter.ax
    divided = (normalize or self_normalize) and peak is not None and peak > 0
    axes.set_ylabel(spectrum_axis_label(unit_source, [("Total Spectrum", divided)]))
    # The same label as the window. It says if the spectrum is shifted or has its continuum subtracted.
    shift_factor = getattr(data, 'shift_factor', 1.0) if hasattr(data, 'spectrum') else 1.0
    plotter.global_line.set_label(spectrum_label("Total Spectrum", shift_factor, subtract_continuum))

    handles = [plotter.global_line]
    if continuum_values is not None:
        if subtract_continuum:
            handles.append(draw_zero_level(axes))
        else:
            handles.append(draw_continuum(axes, wl, continuum_values / divisor))
    if error_values is not None:
        draw_error_bars(axes, wl, shown, error_values / divisor)
    to_display = spectrum_overlay_converter(wl, continuum_values if subtract_continuum else None, divisor)

    if markers is None and fit is not None and not isinstance(fit, list):
        markers = _markers_of_fit(fit)
    if markers:
        for name in _MARKER_ORDER:
            if name in markers:
                handles.append(draw_marker(axes, name, markers[name]))

    if fit is not None:
        if isinstance(fit, list):
            targets = [{'line': {'species': row.get('species'), 'transition': row.get('transition')}, 'result': row['result']}
                       for row in fit if row.get('success')]
            handles += draw_multi_gaussian_fits(axes, targets, list(getattr(fit, 'contaminants', ())), to_display)
        else:
            plotter.plot_gaussian_fit(fit, to_display)
            handles += plotter.gauss_fit_artists
    if line_rows:
        draw_line_markers(axes, line_rows, wave_unit)
    draw_spectrum_legend(axes, handles)

    # As on a region tab of the window: the y-range is that of the full spectrum, so the two compare.
    # Self-Normalize and a continuum subtraction fit the axis to the plotted spectrum instead.
    if full is not None and not self_normalize and not subtract_continuum and np.isfinite(full).any():
        low, high = float(np.nanmin(full / divisor)), float(np.nanmax(full / divisor))
        margin = (high - low) * 0.05 if high > low else (abs(low) * 0.05 or 1.0)
        axes.set_ylim(low - margin, high + margin)

    if xlim is not None:
        axes.set_xlim(*xlim)
        in_range = (wl >= min(xlim)) & (wl <= max(xlim)) & np.isfinite(shown)
        if in_range.any():
            low, high = float(shown[in_range].min()), float(shown[in_range].max())
            margin = 0.05 * (high - low if high > low else 1.0)
            axes.set_ylim(low - margin, high + margin)
    return axes


def doppler_shift_factor(velocity):
    """Give the number that moves observed wavelengths to rest wavelengths for a systemic velocity.
    This is the multiplicative Doppler shift of the GUI: rest = observed / (1 + v/c).
    The number alone does not change a cube. apply_doppler_shift does that, as Apply Shift does in the window.

    Args:
        velocity (float): Systemic velocity in km/s. Positive means moving away (redshift).

    Returns:
        float: The factor. Multiply the wavelengths by it.
    """
    return _doppler_factor(velocity)


def apply_doppler_shift(cube, velocity):
    """Move the wavelengths of a cube (or of a loaded spectrum) to the rest frame of a source that moves at a velocity.
    This is Preview Shift followed by Apply Shift of the Full spectrum in the main window. The wavelengths of the cube
    change, so every function that you call after it works on the shifted wavelengths, as it does in the window. A
    shift on top of a shift adds to it. The fits, the Gaussian maps and the continuum masks that you made before
    are on the old wavelengths. The window clears them, and here you make them again. fit_gaussian_map refuses a fit
    from before the shift.

    Args:
        cube (CubeData): Loaded cube from load_cube, or a spectrum from load_spectrum
        velocity (float): Systemic velocity in km/s. Positive means moving away (redshift)

    Returns:
        float: The number that the original wavelengths are multiplied by now. It is also cube.shift_factor

    Raises:
        ValueError: if the cube has no spectrum, the axis is a velocity, or the velocity is not a finite number
            greater than minus the speed of light
    """
    return cube.apply_doppler_shift(velocity)


def revert_doppler_shift(cube):
    """Put the wavelengths of a cube back to the original ones. This is Apply Shift of the Full spectrum when it undoes
    the shift in the main window. It is not a step back: every shift is undone. Nothing happens if there is no shift.
    The window clears the fits when you do this. Here the fits stay on the shifted wavelengths, so make them again.

    Args:
        cube (CubeData): Loaded cube from load_cube, or a spectrum from load_spectrum

    Returns:
        None
    """
    cube.revert_doppler_shift()


def fetch_hitran_lines(lam_min, lam_max, molecule, isotopologue=1, v_upper=None,
                       v_lower=None, transition=None):
    """Get the lines of one molecule from HITRAN, or from the local copy when there is one. This is
    Fetch HITRAN in the GUI. Each line is a dict with 'wavelength' (um, vacuum), 'a_coeff', 'e_upper',
    'Gp', 'transition' and more.

    Args:
        lam_min (float): Start of the wavelength range in um
        lam_max (float): End of the wavelength range in um
        molecule (str): Molecule name, for example 'H2' or 'CO'
        isotopologue (int): HITRAN isotopologue number (default 1). None gives all of them.
        v_upper (int, optional): Keep only lines with this upper vibrational level
        v_lower (int, optional): Keep only lines with this lower vibrational level
        transition (dict, optional): The transition filter of Fetch HITRAN, for example {'upper': '0 0 1',
            'lower': '0 0 0'} for H2O. The names are the fields of the molecule in the filter box

    Returns:
        list: The line dicts, sorted by wavelength. Empty if HITRAN has no line in the range.

    Raises:
        RuntimeError: if the lines could not be fetched (for example, no network and no local copy)
    """
    rows, meta = fetch_hitran_data(lam_min, lam_max, molecule, isotopologue=isotopologue,
                                   v_upper=v_upper, v_lower=v_lower)
    if meta.get('error'):
        raise RuntimeError(f"Could not get {molecule} lines from HITRAN: {meta.get('message', 'unknown error')}")
    if meta.get('missing_isotopologues'):
        warnings.warn(meta['message'])
    if transition:
        from .molecule_transition_filters import filter_hitran_by_transition

        rows = filter_hitran_by_transition(rows, molecule, transition)
    return [dict(row, source='HITRAN') for row in rows]


# --- Unit Conversion API: no wrapper functions here, use astropy.units
# directly, e.g. (2.293*u.um).to(u.Hz, equivalencies=u.brightness_temperature(...)). ---
__all__ = [
    # Data Loading
    'load_cube',
    'load_spectrum',
    'load_fit',
    # Region Extraction
    'extract_pixel_spectrum',
    'extract_region_spectrum',
    'save_spectrum',
    # Continuum
    'fit_auto_continuum',
    'select_continuum_points',
    'fit_custom_continuum',
    'save_continuum_points',
    'load_continuum_points',
    'save_continuum_masks',
    'load_continuum_masks',
    'save_continuum_cubes',
    # Gaussian Fitting
    'fit_gaussian',
    'fit_multi_gaussian',
    'fit_report',
    'diagram_report',
    'map_statistics',
    'pixel_report',
    'fit_gaussian_map',
    'find_rest_lines',
    'create_velocity_map',
    'export_residual_cube',
    # Flux
    'extract_flux',
    'create_flux_map',
    # Rotational Diagram
    # Rotational Diagram Map
    'calculate_fluxes',
    'run_fit',
    'load_contaminating_lines',
    'fit_summed_spectrum',
    'fit_map_pixel',
    'save_rotational_diagram_map_fits',
    # Rotational Diagram Map, one step at a time
    'calculate_maps',
    'convolution_preview',
    'convolve_maps',
    'save_convolved_maps',
    'run_map',
    'load_line_map',
    # Map Saving
    'save_gaussian_map',
    'save_gaussian_maps',
    'save_flux_map',
    'save_line_maps',
    # Regions and Tables
    'make_region_mask',
    'save_region',
    'load_region',
    'save_line_fluxes',
    'load_line_fluxes',
    'save_rotational_fit',
    # 2D Images
    'load_image',
    'rotate_image',
    'shift_image',
    'save_image_fits',
    'plot_contours',
    'save_contours',
    'load_contours',
    'superimpose',
    'batch_convolution',
    # Helpers
    'plot',
    'slice_stats',
    'doppler_shift_factor',
    'apply_doppler_shift',
    'revert_doppler_shift',
    'fetch_hitran_lines',
    'import_lines',
    'save_slice',
    'save_pixel_fit',
    'save_line_fit',
    'STATUS_OK',
    'STATUS_NO_DATA',
    'STATUS_TOO_FEW_LINES',
    'STATUS_FIT_FAILED',
]
