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

Example Usage
=============

Basic data loading and spectrum extraction:
    >>> from cube_explorer.api import load_cube
    >>> cube = load_cube("my_data.fits")
    >>> spectrum = cube.spectrum

Gaussian line fitting:
    >>> from cube_explorer.api import fit_gaussian
    >>> result = fit_gaussian(
    ...     wavelength=cube.wavelength,
    ...     spectrum=spectrum,
    ...     x1=2.292, x2=2.300
    ... )
    >>> print(f"Line center: {result.center} um")
    >>> print(f"FWHM: {result.fwhm} um")

Flux extraction:
    >>> from cube_explorer.api import extract_flux
    >>> flux_result = extract_flux(
    ...     wavelength=cube.wavelength,
    ...     spectrum=spectrum,
    ...     target_catalog_path="path/to/CO_catalog.ecsv"
    ... )
    >>> print(f"Total flux: {flux_result['flux']} erg/s/cm^2")

Rotational diagram analysis (H2):
    Needs at least 5 lines to meaningfully constrain a 2-temperature fit (4 free
    parameters) -- fewer than that and fit2T=True is technically callable but gives
    degenerate, meaningless uncertainties. molecular_data below is the standard H2
    v=0->0 S(1)-S(7) pure-rotational set (5.5-17 um), matching data/H2_lines.csv:

    >>> from cube_explorer.api import rotational_diagram
    >>> molecular_data = {
    ...     'wavelengths': {1: 17.034846, 2: 12.278612, 3: 9.664911, 4: 8.025041,
    ...                     5: 6.909509, 6: 6.108564, 7: 5.511183},
    ...     'Aul': {1: 4.758e-10, 2: 2.753e-9, 3: 9.83e-9, 4: 2.641e-8,
    ...             5: 5.876e-8, 6: 1.141e-7, 7: 2.0e-7},
    ...     'Eu': {1: 1015.947, 2: 1683.068, 3: 2505.873, 4: 3477.452,
    ...            5: 4589.958, 6: 5834.798, 7: 7202.827},
    ...     'gu': {1: 7, 2: 9, 3: 11, 4: 13, 5: 15, 6: 17, 7: 19},  # bare 2*J_upper+1;
    ...         # apply_OPR() applies the ortho/para nuclear-spin weighting on top of this
    ... }
    >>> result = rotational_diagram(
    ...     fluxes={1: 178e-16, 2: 55.9e-16, 3: 122e-16, 4: 28.4e-16,
    ...             5: 72.3e-16, 6: 14.4e-16, 7: 22.2e-16},
    ...     flux_errors={1: 9e-16, 2: 3.2e-16, 3: 6.3e-16, 4: 2.4e-16,
    ...                  5: 4e-16, 6: 3.2e-16, 7: 3.8e-16},
    ...     molecular_data=molecular_data,
    ...     R=8.5,     # AU
    ...     dist=71.5, # pc
    ...     fit2T=True
    ... )
    >>> print(f"1T Temperature: {result['1T']['T']:.1f} K")
    >>> print(f"2T Temperatures: {result['2T']['T1']:.1f} K, {result['2T']['T2']:.1f} K")
    1T Temperature: 535.6 K
    2T Temperatures: 273.4 K, 863.4 K

Unit conversion (using astropy):
    >>> import astropy.units as u
    >>> wavelength = 2.293 * u.um
    >>> frequency = wavelength.to(u.Hz, equivalencies=u.spectral_density(wavelength))
    >>> print(f"Frequency: {frequency}")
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

    Example:
        >>> cube = load_cube("Level3_ch1-long_s3d.fits")
        >>> print(cube.instrument)  # "MIRI"
        >>> print(cube.wavelength.shape)  # (1000,)
        >>> print(cube.cube.shape)  # (1000, 512, 512)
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

    Example:
        >>> spec = load_spectrum("my_spectrum.csv", wave_unit="um", flux_unit="Jy")
        >>> result = fit_gaussian(spec.wavelength, spec.spectrum, x1=6.90, x2=6.92)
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

    Example:
        >>> fit = load_fit("gaussian_fit.txt")
        >>> print(fit['lines'][0]['result'].center)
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

    Example:
        >>> cube = load_cube("data.fits")
        >>> spectrum = extract_pixel_spectrum(cube, x=20, y=25)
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

    Example:
        >>> cube = load_cube("data.fits")
        >>> mask = np.zeros(cube.cube.shape[1:], dtype=bool)
        >>> mask[15:35, 10:30] = True  # a rectangular region, [y, x] order
        >>> spectrum = extract_region_spectrum(cube, mask)
    """
    raw = cube.compute_region_spectrum(mask)
    return None if raw is None else cube.with_spectrum_unit(cube.to_spectrum_units(raw))


# --- Continuum Fitting API ---

from .flux_map_extractor import fit_auto_continuum as _fit_auto_continuum, automatic_lines, CALLER_LINES

def fit_auto_continuum(wavelength, flux, **kwargs):
    """Fit continuum to a spectrum using automatic peak detection: the same
    method the GUI uses, detecting emission/absorption peaks and fitting a
    smooth continuum through the remaining points.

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

    Example:
        >>> wavelength = cube.wavelength
        >>> spectrum = cube.spectrum
        >>> continuum = fit_auto_continuum(wavelength, spectrum, sigma_threshold=2.0)
        >>> line_only = spectrum - continuum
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

def save_continuum_masks(filename, mask_ranges, wave_unit=None, shift_factor=1.0):
    """Save masked wavelength ranges of the automatic continuum to a tab-separated text file.
    This is the same file as the GUI's Save Masks button writes. The file gives the wavelength unit
    and the Doppler shift factor, so load_continuum_masks can put the ranges on the right axis.

    Args:
        filename (str): Path of the text file to write
        mask_ranges (list): (low, high) wavelength pairs, in wave_unit
        wave_unit (str, optional): Wavelength unit of the pairs, for example 'um' or 'Angstrom'.
            None writes "Unknown", and a load then cannot convert units.
        shift_factor (float, optional): Doppler shift factor of the wavelength axis (cube.shift_factor). It is 1.0 if the
            axis is not shifted. A Doppler shift of v km/s in the GUI gives a factor of 1 / (1 + v/c).

    Returns:
        None

    Raises:
        ValueError: if a masked range is not valid
        OSError: if the file cannot be written

    Example:
        >>> save_continuum_masks("masks.txt", [(6.90, 6.93), (7.10, 7.15)], wave_unit="um")
    """
    lines = _mask_file_lines(mask_ranges, wave_unit, float(shift_factor))
    with open(filename, "w") as f:
        f.write("\n".join(lines) + "\n")


def load_continuum_masks(filename, wave_unit=None, shift_factor=1.0):
    """Load masked wavelength ranges from a text file that save_continuum_masks or the GUI wrote.
    The ranges are moved onto the axis you give. If the file was saved in another unit, or with
    another Doppler shift, the ranges stay on the same part of the spectrum.

    Args:
        filename (str): Path of the masks file
        wave_unit (str, optional): Wavelength unit of the spectrum that you use the ranges on, for
            example 'um'. None keeps the unit of the file.
        shift_factor (float, optional): Doppler shift factor of the wavelength axis of that spectrum.
            It is 1.0 if the axis is not shifted. A file that gives no shift factor is not moved.

    Returns:
        list: Sorted (low, high) tuples of float on your axis, ready for mask_ranges in fit_auto_continuum.

    Raises:
        OSError: if the file cannot be opened
        ValueError: if the file has no range or a bad line, or if its unit is not the same kind of
            unit as wave_unit

    Example:
        >>> masks = load_continuum_masks("masks.txt", wave_unit="um")
        >>> continuum = fit_auto_continuum(cube.wavelength, cube.spectrum, mask_ranges=masks)
    """
    ranges, file_unit, file_shift = _read_mask_file(filename)
    moved = _move_masks_to_axis(ranges, file_unit, file_shift,
                                file_unit if wave_unit is None else wave_unit, float(shift_factor))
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

    Example:
        >>> points = select_continuum_points(cube.wavelength, cube.spectrum, [6.80, 6.88, 6.97, 7.10])
        >>> continuum = fit_custom_continuum(cube.wavelength, cube.spectrum, points)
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

    Example:
        >>> points = [(6.80, 0.0012), (6.88, 0.0013), (6.97, 0.0013), (7.10, 0.0015)]
        >>> continuum = fit_custom_continuum(cube.wavelength, cube.spectrum, points)
        >>> line_only = cube.spectrum - continuum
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

    Example:
        >>> save_continuum_points("points.txt", points, flux_unit=cube.spectrum.unit)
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

    Example:
        >>> points = load_continuum_points("points.txt", flux_unit=cube.spectrum.unit)
        >>> continuum = fit_custom_continuum(cube.wavelength, cube.spectrum, points)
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

    Example:
        >>> continuum = fit_auto_continuum(cube.wavelength, cube.spectrum)
        >>> save_spectrum("spectrum.txt", cube, continuum=continuum, continuum_params={},
        ...               subtract_continuum=True)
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
        continuum_lines = automatic_lines(continuum_params, default=not continuum_params)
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
                         anchor_wavelengths=None, n_jobs=None):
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

    Returns:
        int: Number of pixels that have data but got no continuum (automatic: too
            few valid points; anchors: fewer than 3 valid anchors). They are
            NaN in both cubes.

    Example:
        >>> cube = load_cube("data.fits")
        >>> n_failed = save_continuum_cubes(cube, "cube_continuum.fits", "cube_contsub.fits")
        >>> n_failed = save_continuum_cubes(
        ...     cube, "cube_continuum.fits", "cube_contsub.fits",
        ...     anchor_wavelengths=[6.55, 6.70, 6.95, 7.20, 7.35])
    """
    return _export_continuum_cubes_internal(
        cube_data, continuum_path, contsub_path,
        continuum_params=continuum_params, anchor_wavelengths=anchor_wavelengths, n_jobs=n_jobs,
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
    write_residual_cube_fits as _write_residual_cube_fits,
    save_gaussian_fit as _save_gaussian_fit_internal,
)
from .flux_map_extractor import (
    fit_hitran_lines_collective as _fit_hitran_lines_internal,
    save_gaussian_parameters as _save_gaussian_parameters_internal,
)
from .line_catalog import fetch_hitran_data
from .result_text import (
    BASELINE_FITTED, BASELINE_STRAIGHT, gaussian_fit_report as _gaussian_fit_report,
    multi_gaussian_fit_report as _multi_gaussian_fit_report, rotational_diagram_text as _rotational_diagram_text,
    region_result_text as _region_result_text, pixel_result_text as _pixel_result_text,
    gaussian_map_statistics_text as _gaussian_map_statistics_text, flux_map_statistics_text as _flux_map_statistics_text,
    rot_diagram_map_statistics_text as _rot_diagram_map_statistics_text,
    line_flux_map_statistics_text as _line_flux_map_statistics_text, pixel_fit_text as _pixel_fit_text,
)

def fit_gaussian(wavelength, spectrum, x1, x2, line_name=None, peak_x=None,
             header=None, wave_unit=None, save_path=None, parameters_path=None,
             continuum=None, noise_min=None, noise_max=None):
    """Fit a Gaussian to an emission line in a spectrum. The fitter needs a
    starting guess for the line center; here it defaults to the brightest
    sample between x1 and x2, or pass peak_x explicitly.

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
        peak_x (float, optional): Initial guess for the line center. Defaults
            to the brightest wavelength between ``x1`` and ``x2``.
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
            records it. Give both ``noise_min`` and ``noise_max``, or neither. The two
            values can be in any order.
        noise_max (float, optional): The other edge of the noise region.

    Returns:
        GaussianFitResult: Object with ``amplitude``, ``center``, ``sigma``,
        ``fwhm``, ``area``, ``area_unit``, ``area_native``, ``equivalent_width``,
        ``baseline_slope``, ``baseline_intercept``, ``baseline_source`` (the words of the report: "fitted continuum"
        or "straight line between the window edges"), ``r_squared``, ``success`` and ``message``.
        ``equivalent_width`` is the "Equivalent Width" of the GUI: ``area_native`` divided by the
        mean baseline of the fit, in the unit of ``wavelength``. It is 0.0 if the fit failed.
        ``fit_window``, ``peak_marker`` and ``noise_window`` keep the markers of the fit, and
        ``fit_gaussian_map(cube, fit)`` uses them.

        ``area`` is in erg/s/cm^2 when the spectrum is in Jy (``header`` is not needed), or
        when it is in MJy/sr and ``header`` is supplied (MIRI, NIRSpec); otherwise it
        stays in flux*wavelength units.
        Check ``area_unit`` rather than assuming; it always states which.
        ``area_native`` is the unconverted value, which is what you want when
        dividing by a continuum measured in the cube's own units.

    Raises:
        ValueError: If no wavelength samples lie between ``x1`` and ``x2``, or
            if every flux value in that window is NaN, or if only one of ``noise_min`` and
            ``noise_max`` is given, or if the noise region has fewer than 4 finite points.

    Example:
        >>> result = fit_gaussian(
        ...     wavelength=cube.wavelength,
        ...     spectrum=cube.spectrum,
        ...     x1=6.90,
        ...     x2=6.95,
        ...     line_name="H2 S(5)"
        ... )
        >>> if result.success:
        ...     print(f"Line center: {result.center} um")
        ...     print(f"FWHM: {result.fwhm:.6f} um")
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
        in_window = (wl >= x1) & (wl <= x2)
        if not np.any(in_window):
            raise ValueError(
                f"No wavelength samples between {x1} and {x2}. "
                f"Spectrum covers {wl.min():.4f} to {wl.max():.4f}."
            )
        window_flux = fl[in_window]
        if np.all(np.isnan(window_flux)):
            raise ValueError(
                f"All flux values between {x1} and {x2} are NaN."
            )
        peak_x = float(wl[in_window][np.nanargmax(window_flux)])

    # The GUI ignores a lone noise marker. Here it is an error, so a typo does not change the fit silently.
    if (noise_min is None) != (noise_max is None):
        raise ValueError("Give both noise_min and noise_max, or neither.")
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
            flux_unit = header.get('BUNIT') if header is not None else None
            baseline_text = BASELINE_FITTED if continuum is not None else BASELINE_STRAIGHT
            header_lines = [f"Fit window: {x1:.6f} - {x2:.6f}", f"Baseline: {baseline_text}"]
            if continuum is not None:
                # Only the array is given here, so the settings that made it are not known.
                header_lines += CALLER_LINES
            if save_path is not None:
                _save_gaussian_fit_internal(save_path, wl, fl, [result], wave_unit=wave_unit,
                                            flux_unit=flux_unit, header_lines=header_lines, fit_type='single',
                                            markers={'fit_left': x1, 'peak': peak_x, 'fit_right': x2,
                                                     'noise_left': noise_min, 'noise_right': noise_max})
                print(f"[OK] Saved the fit to {save_path}")
            if parameters_path is not None:
                _save_gaussian_parameters_internal(
                    parameters_path, [{'kind': 'line', 'line': {}, 'result': result}],
                    wave_unit=wave_unit, flux_unit=flux_unit, header_lines=header_lines)
                print(f"[OK] Saved the parameters to {parameters_path}")
    return result


class LineFits(list):
    """The result of fit_multi_gaussian: a list with one dict for each requested line.
    The attribute ``contaminants`` has the contaminating lines that were fit together with them,
    as {'line', 'result'} dicts. plot() draws them in grey, as the main window does.
    """

    contaminants = ()
    contam_loaded = False


def fit_multi_gaussian(wavelength, spectrum, molecule, wavelength_min=None, wavelength_max=None,
                     isotopologue=1, refresh_cache=False, v_upper=None, v_lower=None,
                     header=None, wave_unit=None, continuum=None, contam_catalog=None,
                     save_path=None, parameters_path=None, excluded_wavelengths=None):
    """Fit HITRAN spectral lines automatically using database lookup. Same
    algorithm as the GUI's Multi-Gaussian Fit: every requested line and any
    contaminant sharing its chunk fit simultaneously, so they don't double-claim flux.

    Args:
        wavelength (array-like): Wavelength/frequency values
        spectrum (array-like): Flux values
        molecule (str): Molecule name (e.g., 'CO', 'H2O', 'CH4', '[Fe II]')
        wavelength_min (float, optional): Minimum wavelength to search. If None, uses spectrum min.
        wavelength_max (float, optional): Maximum wavelength to search. If None, uses spectrum max.
        isotopologue (int): Isotopologue number (default 1 for main isotope)
        refresh_cache (bool): Force refresh HITRAN cache (default False)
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
            column, same format as ``load_contaminating_lines_catalog()``) to give their
            own component in the fit so they don't distort a nearby requested line's
            amplitude -- the same optional catalog ``extract_flux``/Flux Map
            already supports. None (default) skips this.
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
        RuntimeError: if the HITRAN fetch fails, or HITRAN does not know the molecule
        ValueError: if a wavelength of excluded_wavelengths has no line within 0.001 um, or the list leaves
            out every line

    Example:
        >>> # Fit CO v=1->0 lines only
        >>> results = fit_multi_gaussian(
        ...     wavelength=cube.wavelength,
        ...     spectrum=spectrum,
        ...     molecule='CO',
        ...     wavelength_min=4.7,
        ...     wavelength_max=4.8,
        ...     v_upper=1,
        ...     v_lower=0,
        ...     header=cube.header,
        ...     wave_unit=cube.wave_unit,
        ... )
        >>> detected = [r for r in results if r['success']]
        >>> print(f"Detected {len(detected)} CO v=1->0 lines")
    """
    wl = _as_float_array(wavelength)
    sp, header = _spectrum_and_header(spectrum, header)

    # Use spectrum edges if not provided
    if wavelength_min is None:
        wavelength_min = float(np.nanmin(wl))
    if wavelength_max is None:
        wavelength_max = float(np.nanmax(wl))

    # Fetch HITRAN data for this molecule
    hitran_lines, fetch_meta = fetch_hitran_data(
        wavelength_min, wavelength_max,
        molecule, isotopologue,
        refresh_cache=refresh_cache,
        v_upper=v_upper,
        v_lower=v_lower
    )

    if not hitran_lines and fetch_meta.get('message'):
        raise RuntimeError(f"Could not get {molecule} lines from HITRAN: {fetch_meta['message']}")
    if not hitran_lines:
        warnings.warn(
            f"No HITRAN lines found for {molecule} in range {wavelength_min:.6f}-{wavelength_max:.6f} um")
        return []

    # A deselected line is not fitted: the GUI fits only the lines that are still plotted
    left_out = find_excluded_lines([row_wavelength(line) for line in hitran_lines], excluded_wavelengths)
    if left_out:
        hitran_lines = [line for index, line in enumerate(hitran_lines) if index not in left_out]
        if not hitran_lines:
            raise ValueError("excluded_wavelengths leaves out every line, so there is nothing to fit.")

    if continuum is None:
        continuum_arr = fit_auto_continuum(wl, sp)
        continuum_lines = automatic_lines(default=True)
    else:
        continuum_arr = _as_float_array(continuum)
        continuum_lines = list(CALLER_LINES)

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
            flux_unit = header.get('BUNIT') if header is not None else None
            if save_path is not None:
                _save_gaussian_fit_internal(
                    save_path, wl, sp, [], wave_unit=wave_unit, flux_unit=flux_unit, fit_type='multi',
                    header_lines=continuum_lines,
                    entries=([{'kind': 'line', 'line': line, 'result': result}
                              for line, result in fit_pairs if result.success]
                             + [{'kind': 'contaminant', 'line': line, 'result': result}
                                for line, result in contam_pairs]
                             + [{'kind': 'skipped', 'line': line, 'result': result}
                                for line, result in fit_pairs if not result.success]))
                print(f"[OK] Saved the fit to {save_path}")
            if parameters_path is not None:
                entries = (
                    [{'kind': 'line', 'line': line, 'result': result}
                     for line, result in fit_pairs if result.success]
                    + [{'kind': 'contaminant', 'line': line, 'result': result}
                       for line, result in contam_pairs]
                )
                entries.sort(key=lambda entry: entry['result'].center)
                entries += [{'kind': 'skipped', 'line': line, 'result': result}
                            for line, result in fit_pairs if not result.success]
                _save_gaussian_parameters_internal(
                    parameters_path, entries, wave_unit=wave_unit, flux_unit=flux_unit,
                    header_lines=continuum_lines)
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

    Example:
        >>> fit = fit_gaussian(cube.wavelength, cube.spectrum, 6.89, 6.93, noise_min=6.95, noise_max=7.05)
        >>> print(fit_report(fit, cube))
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
    the result of rotational_diagram or run_fit, it is the Rotational Diagram Results window of Run Fit. For the
    result of fit_summed_spectrum, it is the block of the summed spectrum that the map statistics start with. For
    the result of fit_map_pixel, it is the text of the window of one pixel.

    Args:
        result (dict): The result of rotational_diagram, run_fit, fit_summed_spectrum or fit_map_pixel
        dist_pc (float): Distance in parsecs, the value that you gave to the fit
        r_au (float, optional): Emitting radius in au, the value that you gave to the fit. None says "not set"
        pixel (tuple, optional): (x, y) pixel of a result of fit_map_pixel

    Returns:
        str: The text, with line breaks

    Raises:
        ValueError: if the result is not one of these results, or a pixel fit has no pixel=(x, y)

    Example:
        >>> fit = run_fit(lines, dist_pc=140.0, r_au=17.5)
        >>> print(diagram_report(fit, dist_pc=140.0, r_au=17.5))
    """
    if not isinstance(result, dict):
        raise ValueError("result must be the result of rotational_diagram, run_fit, fit_summed_spectrum or fit_map_pixel.")
    if 'n_pixels' in result and 'status' in result:
        return _region_result_text(result, r_au, dist_pc)
    if 'n_lines' in result and 'status' in result and 'results' in result:
        if pixel is None:
            raise ValueError("The fit of a pixel needs pixel=(x, y).")
        return _pixel_result_text(pixel[0], pixel[1], result, r_au, dist_pc)
    if '1T' in result or '2T' in result:
        return _rotational_diagram_text(result, r_au, dist_pc)
    raise ValueError("result must be the result of rotational_diagram, run_fit, fit_summed_spectrum or fit_map_pixel.")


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
        return maps['r_squared'], None, "", None
    if name == 'Fit Status':
        return np.nan_to_num(fit_status_map(maps), nan=float(STATUS_NO_DATA)), None, "", None
    if name == 'Success Mask':
        return maps['success'].astype(float), None, "", None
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
    * the result of run_map or create_rotational_diagram_map: the fit of the summed spectrum, the spread of the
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

    Example:
        >>> maps = fit_gaussian_map(cube, fit)
        >>> print(map_statistics(maps, 'area', cube=cube))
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

    Args:
        maps (dict): Result of fit_gaussian_map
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

    Example:
        >>> maps = fit_gaussian_map(cube, fit)
        >>> print(pixel_report(maps, cube, (16, 12)))
    """
    from matplotlib.figure import Figure
    from .gaussian_fitter import compute_line_free_noise_std, MIN_NOISE_POINTS
    from .unit_converter import gaussian_map_unit_labels
    from .visualization import draw_pixel_fit

    window = _map_window(maps, window)
    x, y = pixel
    ny, nx = maps['success'].shape
    if not (0 <= x < nx and 0 <= y < ny):
        raise ValueError(f"Pixel ({x}, {y}) is outside the map, which has {nx} x {ny} pixels.")
    lam_min, lam_max = min(window), max(window)
    wavelength = _as_float_array(cube.wavelength)
    flux_unit = getattr(cube, 'flux_unit', '') or ''
    drawn = draw_pixel_fit(Figure(), cube.cube, cube.wavelength, lam_min, lam_max, maps, y, x, flux_unit, cube.wave_unit)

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
        flux_unit or 'flux units', labels['area'], maps.get('fac_above_stdres', DEFAULT_DETECTION_SIGMA), noise_std,
        lam_min, lam_max)
    return f"{status_line}\n\n{panel}"


def fit_gaussian_map(cube_data, fit=None, lam_min=None, lam_max=None, noise_min=None, noise_max=None,
                        n_jobs=None, **kwargs):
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
        **kwargs: Passed through to fit_gaussians_per_pixel (e.g. fac_above_stdres,
            lambda_0, progress_callback). ``lambda_0`` is the rest wavelength that seeds the fit; the GUI
            uses the nearest line of the HITRAN lines that you loaded

    Returns:
        dict: 2D parameter maps - 'amplitude', 'continuum', 'center', 'sigma', 'fwhm', 'area',
            'r_squared', 'success', 'is_detection', 'is_upper_limit'. 'continuum' is the mean, over the fit
            window, of the baseline that the fit subtracted, in the flux unit of the cube. The result also keeps
            'fit_window' and 'noise_window' (the (low, high) ranges that it was fitted with) and 'wave_shift_factor'
            (cube.shift_factor when it was fitted). A map from a shifted cube has no velocity map

    Raises:
        TypeError: if ``fit`` is not the result of fit_gaussian
        ValueError: if ``fit`` is given together with one of the four numbers, the window or the noise region
            is missing, the noise region has fewer than 4 wavelength samples, or the wavelengths of ``fit`` are not
            the wavelengths of the cube (the cube was shifted after the fit, or the fit is from another spectrum)

    Example:
        >>> cube = load_cube("data.fits")
        >>> fit = fit_gaussian(cube.wavelength, cube.spectrum, 4.65, 4.70, noise_min=4.72, noise_max=4.78)
        >>> maps = fit_gaussian_map(cube, fit)
        >>> print(f"Detections: {maps['is_detection'].sum()}")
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
    # The noise region stays with the map, for the noise level in the window of a pixel.
    maps['noise_window'] = (low, high)
    # The velocity map needs unshifted line centers, so the map keeps the shift that it was fitted with.
    maps['wave_shift_factor'] = getattr(cube_data, 'shift_factor', 1.0)
    return maps


from .line_catalog import (
    collect_rest_line_candidates as _collect_rest_line_candidates,
    load_line_list as _load_line_list,
)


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

    Example:
        >>> cube = load_cube("data.fits")
        >>> fit = fit_gaussian(cube.wavelength, cube.spectrum, 4.65, 4.70, noise_min=4.72, noise_max=4.78)
        >>> maps = fit_gaussian_map(cube, fit)
        >>> export_residual_cube(cube, maps, out_path="residual.fits")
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
    find_excluded_lines, row_wavelength,
)
from .rotational_diagram_h2_fitter import compute_line_fluxes_collective as _compute_line_fluxes_collective

def extract_flux(wavelength, spectrum, target_catalog_path, contamination_catalog_path=None,
                     continuum_params=None,
                     header=None, wave_unit=None, excluded_wavelengths=None):
    """Extract total flux by fitting all target lines in a spectrum
    simultaneously with contaminating lines and continuum; the same
    algorithm as the GUI's Flux Map button, run on a single spectrum.

    Args:
        wavelength (array-like): Wavelength values in same units as catalog
        spectrum (array-like): Flux values
        target_catalog_path (str): Path to the target lines. A .csv file is a custom line list with the
            columns species and wavelength (um), the same file that Import from CSV reads in the GUI.
            Any other file is an ECSV catalog with the columns species and line_wave_um.
        contamination_catalog_path (str, optional): Path to contaminant lines catalog (CSV with the
            columns species and wavelength)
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

    Returns:
        dict: Results containing:
            - 'flux': Total flux, in erg/s/cm2 if header/wave_unit were given
              and the conversion is supported for this instrument, else cube units
            - 'contam_flux': Total flux attributed to contaminating lines, same units
            - 'flux_unit': unit of 'flux'/'contam_flux'
            - 'mean_continuum': Mean continuum level used for the fit (cube units)
            - 'detected_lines': DataFrame of individual detected line fits
            - 'residuals': DataFrame of fit residuals
            - 'continuum_curve': DataFrame of the fitted continuum vs wavelength

    Example:
        >>> result = extract_flux(
        ...     wavelength=cube.wavelength,
        ...     spectrum=cube.spectrum,
        ...     target_catalog_path="CO/CO_comprehensive_linelist_with_g.ecsv",
        ...     header=cube.header,
        ...     wave_unit=cube.wave_unit,
        ... )
        >>> print(f"Total flux: {result['flux']:.4e} {result['flux_unit']}")
        >>> print(f"Detected {len(result['detected_lines'])} lines")
    """
    # A spectrum with a unit (like cube.spectrum) gives its own unit to the conversion
    spectrum, header = _spectrum_and_header(spectrum, header)

    # Load catalogs from files
    target_catalog = load_target_lines_catalog(target_catalog_path)
    find_excluded_lines(list(target_catalog['line_wave_um']), excluded_wavelengths)  # raises if one matches no line
    contam_catalog = None
    if contamination_catalog_path:
        contam_catalog = load_contaminating_lines_catalog(contamination_catalog_path)

    # Call internal function
    result = _extract_flux_internal(
        wavelength, spectrum,
        target_catalog, contam_catalog,
        do_duplicate_removal=True,
        excluded_wavelengths=excluded_wavelengths,
        continuum_params=continuum_params,
        header=header, wave_unit=wave_unit,
    )

    lines = result['detected_lines']
    n_detected = int((lines['disposition'] == 1).sum()) if len(lines) else 0
    print(f"[OK] Extracted flux {result['flux']:.4e} {result['flux_unit']} from {n_detected} detected line(s), "
          f"contaminating flux {result['contam_flux']:.4e} {result['flux_unit']}")
    return result


def create_flux_map(cube_data, target_catalog_path=None, contamination_catalog_path=None, n_jobs=None,
                        wavelength_min=None, wavelength_max=None, continuum_params=None,
                        excluded_wavelengths=None):
    """Create a 2D map of target-line flux across the entire data cube:
    HITRAN CO by default, or a custom target_catalog_path. Same algorithm
    as the GUI's Flux Map button (continuum subtraction, then per-pixel fit).

    Args:
        cube_data (CubeData): Loaded cube from load_cube()
        target_catalog_path (str, optional): Path to the target lines. A .csv file is a custom line list
            with the columns species and wavelength (um), the same file that Import from CSV reads in
            the GUI. Any other file is an ECSV catalog with the columns species and line_wave_um.
            If None, automatically fetches CO from HITRAN.
        contamination_catalog_path (str, optional): Path to contaminant lines (CSV with the columns
            species and wavelength). It works with a target_catalog_path and with the HITRAN CO default.
        n_jobs (int, optional): Number of worker threads. None uses the CPU cores, at most 4, as the GUI does.
        wavelength_min (float, optional): Min wavelength to fit, and for the HITRAN
            search when target_catalog_path is None (auto-detect if None)
        wavelength_max (float, optional): Max wavelength to fit, and for the HITRAN
            search when target_catalog_path is None (auto-detect if None)
        continuum_params (dict, optional): Override the default continuum-fitting
            parameters, applied identically to every pixel. If None, uses the defaults,
            which work well for typical spectra.
        excluded_wavelengths (list, optional): Wavelengths in um of target lines to leave out of the map.
            This is the line that you click to deselect in the GUI. A target line within 0.001 um of a
            value is left out. A value with no line within 0.001 um raises ValueError.

    Returns:
        dict: Map data containing:
            - 'flux_map': 2D array of flux per pixel, in erg/s/cm2 if cube_data.header
              supports the conversion (see 'flux_unit'), else the cube's cube flux unit.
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
        RuntimeError: if the CO line list for the cube's wavelength range cannot be
            fetched from HITRAN
        ValueError: if cube_data has no cube loaded, or a value of excluded_wavelengths has no line within 0.001 um

    Example:
        >>> cube = load_cube("data.fits")
        >>> flux_map_result = create_flux_map(cube)
        >>> print(f"Map shape: {flux_map_result['flux_map'].shape}, unit: {flux_map_result['flux_unit']}")
    """
    # If no catalog provided, fetch CO from HITRAN automatically (the default target species --
    # pass target_catalog_path for any other species)
    if target_catalog_path is None:
        print("  Fetching CO data from HITRAN...")

        # Extract wavelength range, handling Quantity objects
        wl = cube_data.wavelength
        if hasattr(wl, 'value'):
            wl = wl.value

        wavelength_min = float(np.nanmin(wl)) if wavelength_min is None else wavelength_min
        wavelength_max = float(np.nanmax(wl)) if wavelength_max is None else wavelength_max

        hitran_lines, fetch_meta = fetch_hitran_data(
            wavelength_min, wavelength_max,
            'CO', isotopologue=1,
            refresh_cache=False
        )
        if not hitran_lines:
            reason = fetch_meta.get('message') or 'HITRAN has no CO line in this range'
            raise RuntimeError(
                f"Could not get CO lines from HITRAN for {wavelength_min:.6f}-{wavelength_max:.6f} um: {reason}")
        # flux_map_extractor expects a DataFrame with a 'line_wave_um' column;
        # fetch_hitran_data returns a list of dicts with 'wavelength' instead
        target_catalog = pd.DataFrame(hitran_lines).rename(columns={'wavelength': 'line_wave_um'})
    else:
        target_catalog = load_target_lines_catalog(target_catalog_path)
    find_excluded_lines(list(target_catalog['line_wave_um']), excluded_wavelengths)  # raises if one matches no line

    # The contaminating lines work with any target lines, as in the GUI
    contam_catalog = None
    if contamination_catalog_path:
        contam_catalog = load_contaminating_lines_catalog(contamination_catalog_path)

    result = _create_flux_map_internal(
        cube_data, target_catalog, contam_catalog,
        n_jobs=n_jobs,
        continuum_params=continuum_params,
        wave_min=wavelength_min, wave_max=wavelength_max,
        excluded_wavelengths=excluded_wavelengths,
    )
    result['species'] = target_species_label(target_catalog)
    return result


# --- Rotational Diagram API ---

from .rotational_diagram_h2_fitter import rotational_diagram as _rotational_diagram_h2
from .rotational_diagram_general_fitter import rotational_diagram as _rotational_diagram_general


def rotational_diagram(fluxes, flux_errors, molecular_data=None, OPR=None, fit_opr=False, opr_grid=None,
                        fit1T=True, fit2T=False, R=None, dist=None, upper_limits=None,
                        progress_callback=None, molecule='H2', isotopologue=1):
    """
    Fit a rotational diagram (1T and/or 2T) to a set of line fluxes. Dispatches to the
    H2-specific fitter (hardcoded partition function, OPR support) or the general
    HITRAN-based fitter (any molecule, e.g. CO) depending on `molecule`.
    R is optional. Without R, N is a total molecule count instead of a column density.

    Args:
        fluxes (dict): {J: flux_value}, J is the upper rotational level
        flux_errors (dict): {J: flux_error}
        molecular_data (dict): 'wavelengths', 'Aul', 'Eu', 'gu' keys, each {J: value}
        OPR (float): Fixed ortho-para ratio (H2 only; ignored otherwise)
        fit_opr (bool): Grid-search OPR to minimize chi-squared (H2 only; ignored otherwise)
        opr_grid (array): OPR values to search (H2 only). Defaults to np.linspace(0.1, 3.0, 400)
        fit1T (bool): Report the 1T fit (always computed regardless, as 2T's own seed)
        fit2T (bool): Perform the 2T fit
        R (float): Emitting radius (AU), or None
        dist (float): Distance (pc). Required, no default is assumed
        upper_limits (dict): {J: True} for measurements marked as upper limits
        progress_callback (callable): (phase, current, total) -> None, for a GUI progress bar
        molecule (str): Species being fit, per get_available_molecules()
        isotopologue (int): HITRAN isotopologue number for `molecule` (ignored for H2)

    Returns:
        results (dict): Fit results. "OPR"/"OPR_err"/"OPR_err_pos"/"OPR_err_neg" keys
            are present only when molecule == 'H2'

    Raises:
        ValueError: if neither fit1T nor fit2T is True
    """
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
    create_rotational_diagram_map as _rdm_create_map,
    fit_map_pixel as _rdm_fit_map_pixel,
    _line_keys as _rdm_line_keys, _build_molecular_data as _rdm_build_molecular_data,
    save_rotational_diagram_map_fits as _rdm_save_fits,
    STATUS_OK, STATUS_NO_DATA, STATUS_TOO_FEW_LINES, STATUS_FIT_FAILED,
)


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

    Example:
        >>> contam = load_contaminating_lines("H2_ContaminatingLines.csv")
    """
    return load_contaminating_lines_catalog(path)


def calculate_fluxes(cubes, lines, contam_lines=None, region_masks=None):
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

    Returns:
        list: A copy of every line dict, with the keys 'flux' and 'flux_error' (erg/s/cm2), 'flux_error_percent',
        'upper_limit' (True when the line is below the detection threshold), 'flux_upper_limit' (the flux limit),
        'calculated' (True), 'source_file' and 'instrument'. A line that could not be fitted gets none of these keys,
        and a warning says why

    Raises:
        ValueError: if no cube covers the wavelength of a line

    Example:
        >>> lines = fetch_hitran_lines(6.0, 7.0, "H2")
        >>> lines = calculate_fluxes(cubes, lines)
        >>> fit = run_fit(lines, dist_pc=140.0)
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
                'calculated': True, 'source_file': source, 'instrument': cube.instrument,
            })
        n_upper = sum(1 for fit in group if fit.get("success") and fit.get("is_upper_limit"))
        n_failed = sum(1 for fit in group if not fit.get("success"))
        print(f"[OK] {source}: {len(group) - n_failed - n_upper} detection(s), {n_upper} upper limit(s), "
              f"{n_failed} failed line(s)")
    return results


def run_fit(lines, molecule='H2', isotopologue=1, opr=None, fit_opr=False, opr_grid=None, dist_pc=None, r_au=None,
            fit2t=False):
    """Fit a rotational diagram to the line fluxes. This is the Run Fit button of the rotational diagram window.
    The lines come from calculate_fluxes (the Calculate Fluxes button), or from load_line_fluxes (Import from
    CSV). A line that is an upper limit is fitted as one: its flux is the flux limit, and the fit changes to the
    Bayesian censored regression. A line with no flux error is left out of the fit.

    Args:
        lines (list): Line dicts with 'flux', a flux error ('flux_error' or 'flux_error_percent'), 'upper_limit' and
            the HITRAN constants 'a_coeff', 'e_upper', 'Gp' (and 'j_lower', 'branch' for H2)
        molecule (str): Species name; 'H2' uses the OPR-capable fitter
        isotopologue (int): HITRAN isotopologue number, ignored for H2
        opr (float, optional): Fixed ortho-para ratio, H2 only
        fit_opr (bool): Fit the ortho-para ratio on a grid, H2 only. The window shows this as the Fit OPR box
        opr_grid (array, optional): OPR values to search. The window builds it from its Advanced boxes (minimum,
            maximum and number of steps). None gives the window default, numpy.linspace(0.1, 3.0, 400)
        dist_pc (float): Source distance in parsecs. Required, no default is assumed
        r_au (float, optional): Emitting region radius in AU. None reports N as a total molecule count
        fit2t (bool): Report the two-temperature fit instead of 1T

    Returns:
        dict: The result of rotational_diagram: '1T' or '2T' (and 'OPR' for H2), and '_plot_data'. Draw it with plot

    Raises:
        ValueError: if a line has no flux, or no HITRAN constants, or two lines share a fit index, or dist_pc is missing

    Example:
        >>> lines = calculate_fluxes(cube, fetch_hitran_lines(6.0, 7.0, "H2"))
        >>> fit = run_fit(lines, dist_pc=140.0, r_au=17.5)
        >>> ax = plot(fit)
    """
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
    return rotational_diagram(fluxes, flux_errors, molecular_data=molecular_data, OPR=opr, fit_opr=fit_opr,
                              opr_grid=opr_grid, fit1T=not fit2t, fit2T=fit2t, R=r_au, dist=dist_pc,
                              upper_limits=upper_limits, molecule=molecule, isotopologue=isotopologue)


def fit_summed_spectrum(cubes_and_lines, imported_lines=None, molecule='H2', isotopologue=1, opr=None,
            fit_opr=False, opr_grid=None, dist_pc=None, r_au=None, min_lines=None,
            dedup_tol_um=1e-5, contam_lines=None, region_masks=None, imported_region_masks=None,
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
        molecule (str): Species name; 'H2' uses the OPR-capable fitter
        isotopologue (int): HITRAN isotopologue number, ignored for H2
        opr (float, optional): Fixed ortho-para ratio, H2 only
        fit_opr (bool): Grid-search OPR to minimize chi-squared, H2 only
        opr_grid (array, optional): OPR values to search, H2 only
        dist_pc (float): Source distance in parsecs. Required, no default is assumed
        r_au (float, optional): Emitting region radius in AU. None reports Ncol as a total
            molecule count instead of a column density
        min_lines (int, optional): Fewest detected lines needed before fitting. None gives 3 for 1T and 5 for 2T,
            as the window does
        dedup_tol_um (float): Co-located-line merge tolerance in microns
        contam_lines (pd.DataFrame, optional): Contaminating lines to give their own component in
            the fit, same format create_flux_map accepts
        region_masks (dict, optional): {CubeData: 2D boolean mask}. Only these pixels are summed for that
            cube, as with Import Region in the GUI. A cube that is not in the dict sums every pixel.
        imported_region_masks (dict, optional): {id(line): 2D boolean mask} for a loaded map. A line
            that is not in the dict sums its whole map.
        fit2t (bool): Report the two-temperature fit instead of 1T

    Returns:
        dict: 'status' (int, one of STATUS_OK/STATUS_TOO_FEW_LINES/STATUS_FIT_FAILED),
            'n_lines', 'n_pixels' (total spaxels summed, across every cube), 'n_cubes',
            and on STATUS_OK also 'results'; otherwise 'reason'

    Example:
        >>> cubes_and_lines = [(load_cube("h2_s1.fits"), {"wavelength": 17.034846}),
        ...                    (load_cube("h2_s2.fits"), {"wavelength": 12.278612})]
        >>> result = fit_summed_spectrum(cubes_and_lines, dist_pc=140.0)
    """
    return _rdm_fit_summed_spectrum(cubes_and_lines, imported_lines, molecule=molecule,
                        isotopologue=isotopologue, opr=opr, fit_opr=fit_opr,
                        opr_grid=opr_grid, dist_pc=dist_pc, r_au=r_au,
                        min_lines=min_lines, dedup_tol_um=dedup_tol_um,
                        contam_lines=contam_lines, region_masks=region_masks,
                        imported_region_masks=imported_region_masks, fit2t=fit2t)


def create_rotational_diagram_map(cubes_and_lines, imported_lines=None, molecule='H2', isotopologue=1,
                                  opr=None, fit_opr=False, opr_grid=None, dist_pc=None, r_au=None,
                                  min_lines=None, dedup_tol_um=1e-5, n_jobs=None, contam_lines=None,
                                  region_fit=None, progress_callback=None, cancel_flag=None,
                                  region_masks=None, imported_region_masks=None,
                                  n_sigma=DEFAULT_DETECTION_SIGMA, fit2t=False):
    """Fit a rotational diagram at every pixel: Calculate Maps, Convolve Maps and Run Map in one call.
    Each line is fit on the grid of its own cube (calculate_maps), every map is convolved onto the grid
    of the line with the longest wavelength (convolve_maps), and a diagram is fit at every pixel (run_map).
    A line can also come from a map that was made before (see load_line_map).
    Scripts that call this need an ``if __name__ == "__main__":`` guard on Windows/macOS.

    Args:
        cubes_and_lines (list): (CubeData, line_dict) pairs, one per line. Lines from the same cube
            repeat that cube in the pairs. Can be empty when every line comes from a loaded map.
        imported_lines (list, optional): Line dicts from load_line_map
        molecule (str): Species name; 'H2' uses the OPR-capable fitter
        isotopologue (int): HITRAN isotopologue number, ignored for H2
        opr (float, optional): Fixed ortho-para ratio, H2 only
        fit_opr (bool): Grid-search OPR at every pixel, H2 only
        opr_grid (array, optional): OPR values to search, H2 only
        dist_pc (float): Source distance in parsecs. Required, no default is assumed
        r_au (float, optional): Emitting region radius in AU. A map does not use the value: with a
            radius, N is per cm^2 of each pixel's own area. Without one, N is molecules per pixel
        min_lines (int, optional): Fewest lines a pixel needs. None gives 3 for 1T and 5 for 2T (a 2T fit has
            4 free parameters), as the window does
        dedup_tol_um (float): Co-located-line merge tolerance in microns
        n_jobs (int, optional): Worker processes for each cube's extraction on its own grid. None uses the
            CPU cores (at most 8). The available memory can lower any value, as in the GUI.
        contam_lines (pd.DataFrame, optional): Contaminating lines, same format create_flux_map accepts
        region_fit (dict, optional): Result of fit_summed_spectrum, to add the fit of the summed region. None runs it here
        progress_callback (callable, optional): progress_callback(done_units, total_units),
            spanning every extraction plus the final per-pixel fit
        cancel_flag (object, optional): Object with a `.cancelled` attribute
        region_masks (dict, optional): {CubeData: 2D boolean mask}. Only these pixels are fitted for that
            cube, and only these pixels are summed for region_fit.
        imported_region_masks (dict, optional): {id(line): 2D boolean mask} for a loaded map
        n_sigma (float): Detection threshold in noise sigmas, 3.0 by default. Applies
            to the fits of the cube lines only; the convolved maps get no second test, and a loaded
            map is used as it is

    Returns:
        dict: 'T', 'T_err' (2D float32, K), 'Ncol', 'Ncol_err' (2D float64, cm^-2, or molecules if r_au is None) --
            component 1; 'T2', 'T2_err', 'Ncol2', 'Ncol2_err' (2T's T2 component,
            all-NaN when fit2t is False); 'fit2t', 'n_lines' (2D int), 'status' (2D
            int, one of STATUS_OK/STATUS_NO_DATA/STATUS_TOO_FEW_LINES/STATUS_FIT_FAILED), 'region_fit' (the
            summed-spectrum fit, same as the return of fit_summed_spectrum), plus 'dst_wcs'
            (the new common-grid WCS), 'molecule', 'dist_pc', 'r_au', 'opr',
            'min_lines', 't_cap', 'worst_pix_arcsec', 'kept_lines', 'dropped_lines'

    Raises:
        ValueError: if no line is given, a map has no celestial WCS or pixel scale, or two inputs
            share no sky coverage

    Example:
        >>> cubes_and_lines = [(load_cube("h2_s1.fits"), {"wavelength": 17.034846}),
        ...                    (load_cube("h2_s2.fits"), {"wavelength": 12.278612})]
        >>> result = create_rotational_diagram_map(cubes_and_lines, dist_pc=140.0)
        >>> print(f"Common grid: {result['T'].shape}, worst pixel scale: "
        ...       f"{result['worst_pix_arcsec']:.4f} arcsec")
    """
    return _rdm_create_map(cubes_and_lines, imported_lines, molecule=molecule,
                           isotopologue=isotopologue, opr=opr, fit_opr=fit_opr,
                           opr_grid=opr_grid, dist_pc=dist_pc, r_au=r_au,
                           min_lines=min_lines, dedup_tol_um=dedup_tol_um,
                           n_jobs=n_jobs, contam_lines=contam_lines, region_fit=region_fit,
                           progress_callback=progress_callback, cancel_flag=cancel_flag,
                           region_masks=region_masks, imported_region_masks=imported_region_masks,
                           n_sigma=n_sigma, fit2t=fit2t)


def fit_map_pixel(result, x, y, molecule='H2', isotopologue=1, opr=None, fit_opr=False,
                     opr_grid=None, dist_pc=None, r_au=None, min_lines=None, fit2t=False):
    """Re-fit one pixel of a create_rotational_diagram_map result.
    Uses its cached per-line maps instead of redoing the convolution.

    Args:
        result (dict): Output of create_rotational_diagram_map
        x (int): Spatial x index on the result's common grid
        y (int): Spatial y index on the result's common grid
        molecule (str): Species name; 'H2' uses the OPR-capable fitter
        isotopologue (int): HITRAN isotopologue number, ignored for H2
        opr (float, optional): Fixed ortho-para ratio, H2 only
        fit_opr (bool): Grid-search OPR, H2 only
        opr_grid (array, optional): OPR values to search, H2 only
        dist_pc (float): Source distance in parsecs. Required, no default is assumed
        r_au (float, optional): Emitting region radius in AU. With a radius, N is per cm^2 of that
            pixel's own area. Without one, N is molecules per pixel
        min_lines (int, optional): Fewest detected lines needed before fitting. None gives 3 for 1T and 5 for 2T
        fit2t (bool): Report the two-temperature fit instead of 1T

    Returns:
        dict: 'status' (int, one of STATUS_OK/STATUS_NO_DATA/STATUS_TOO_FEW_LINES/STATUS_FIT_FAILED),
            'n_lines' (int), and on STATUS_OK also 'results' (with '1T' or '2T'); otherwise 'reason'

    Raises:
        KeyError: if `result` has no cached per-line maps (predates this
            function, or came from a different map type)

    Example:
        >>> result = create_rotational_diagram_map(cubes_and_lines)
        >>> refit = fit_map_pixel(result, 10, 15, fit_opr=True)
    """
    return _rdm_fit_map_pixel(result, x, y, molecule=molecule, isotopologue=isotopologue,
                                opr=opr, fit_opr=fit_opr, opr_grid=opr_grid,
                                dist_pc=dist_pc, r_au=r_au, min_lines=min_lines, fit2t=fit2t)


def save_rotational_diagram_map_fits(result, output_path):
    """Write a rotational-diagram-map result to a multi-extension FITS file:
    one image HDU each for T, T_err, Ncol, Ncol_err, n_lines, and status --
    plus T2/T2_err/Ncol2/Ncol2_err when the result is a 2T fit.

    Args:
        result (dict): Output of create_rotational_diagram_map, run_map or
            create_rotational_diagram_map
        output_path (str): Destination FITS path

    Returns:
        None

    Example:
        >>> result = create_rotational_diagram_map(cubes_and_lines, dist_pc=140.0)
        >>> save_rotational_diagram_map_fits(result, "rot_diag_map.fits")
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


def calculate_maps(cubes_and_lines, contam_lines=None, n_jobs=None, dedup_tol_um=1e-5,
                             progress_callback=None, cancel_flag=None, region_masks=None, n_sigma=DEFAULT_DETECTION_SIGMA):
    """Fit each line at the original resolution of its own cube. This is the Calculate Maps button of the
    rotational-diagram window, and the first step of Run Map. The next step is convolve_maps.
    Scripts that call this need an ``if __name__ == "__main__":`` guard on Windows/macOS.

    Args:
        cubes_and_lines (list): (CubeData, line_dict) pairs, one per input cube
        contam_lines (pandas.DataFrame, optional): Contaminating lines, or None
        n_jobs (int, optional): Number of worker processes for each cube. None uses the CPU cores (at most 8).
            The available memory can lower any value, as in the GUI.
        dedup_tol_um (float): Co-located-line merge tolerance in microns
        progress_callback (callable, optional): progress_callback(done_pixels, total_pixels)
        cancel_flag (object, optional): Object with a `.cancelled` attribute
        region_masks (dict, optional): {CubeData: 2D boolean mask}. Only the pixels in the mask are fitted
            for that cube. A cube that is not in the dict is fitted at every pixel.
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

    Example:
        >>> calculated = calculate_maps([(load_cube("s1.fits"), {"wavelength": 17.0348, ...}),
        ...                                    (load_cube("s2.fits"), {"wavelength": 12.2786, ...})])
        >>> save_line_maps(calculated, "original_maps")
    """
    return _rdm_calculate_maps(cubes_and_lines, contam_lines=contam_lines, n_jobs=n_jobs,
                               dedup_tol_um=dedup_tol_um, progress_callback=progress_callback,
                               cancel_flag=cancel_flag, region_masks=region_masks, n_sigma=n_sigma)


def convolution_preview(original_result):
    """Show what convolve_maps will do, without doing it. This is the table that the GUI shows
    before Convolve Maps and Run Map. The line with the longest wavelength is the reference.

    Args:
        original_result (dict): Result of calculate_maps

    Returns:
        dict: 'worst_pix_arcsec' (pixel scale of the reference line), 'dst_shape' (shape of the output
        grid), 'per_cube' (one dict for each line: 'wavelength', 'instrument', 'filename',
        'original_pix_arcsec', 'sigma_arcsec', 'sigma_pix') and 'dropped_lines'

    Raises:
        ValueError: if a line is from an instrument that has no PSF formula (only MIRI and NIRSpec have one)
    """
    return _convolution_preview(original_result)


def convolve_maps(original_result):
    """Convolve every original line map to the resolution of the line with the longest wavelength, and
    reproject it onto the grid of that line. This is the Convolve Maps button of the rotational-diagram
    window, and the second step of Run Map. The error maps go through the same steps.

    Args:
        original_result (dict): Result of calculate_maps (or of merge of imported maps, see
            create_rotational_diagram_map)

    Returns:
        dict: 'kept_lines', 'line_flux_maps', 'line_flux_error_maps' (the convolved maps, all on one grid),
        'dst_wcs', 'dst_shape', 'worst_pix_arcsec', 'reference_wavelength', and the original maps that
        went in. Pass it to run_map or save_line_maps.

    Raises:
        ValueError: if a line is from an instrument that has no PSF formula (only MIRI and NIRSpec have one)

    Example:
        >>> convolved = convolve_maps(calculated)
        >>> save_line_maps(convolved, "convolved_maps.zip")
    """
    return _convolve_reproject_maps(original_result)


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

    Example:
        >>> result = batch_convolution(["s7_area.fits", "s1_area.fits"])
        >>> save_convolved_maps(result, "convolved_maps.zip")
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

    Example:
        >>> save_convolved_maps(batch_convolution(["a.fits", "b.fits"]), "convolved_maps")
    """
    return _save_convolved_maps(result, out_path)


def run_map(convolved_result, molecule='H2', isotopologue=1, opr=None, fit_opr=False,
                      opr_grid=None, dist_pc=None, r_au=None, min_lines=None, region_fit=None,
                      progress_callback=None, cancel_flag=None, fit2t=False):
    """Fit a rotational diagram at every pixel of the convolved line maps. This is the last step of
    Run Map. It has no detection threshold of its own. The threshold was set in calculate_maps.

    Args:
        convolved_result (dict): Result of convolve_maps
        molecule (str): Species name. 'H2' uses the fitter with the ortho-para ratio.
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
        dict: The same as create_rotational_diagram_map: 'T', 'T_err', 'Ncol', 'Ncol_err', 'T2',
        'T2_err', 'Ncol2', 'Ncol2_err', 'n_lines', 'status', 'dst_wcs' and more. Save it with
        save_rotational_diagram_map_fits.
    """
    return _rdm_combine(convolved_result, molecule=molecule, isotopologue=isotopologue, opr=opr,
                        fit_opr=fit_opr, opr_grid=opr_grid, dist_pc=dist_pc, r_au=r_au,
                        min_lines=min_lines, region_fit=region_fit, progress_callback=progress_callback,
                        cancel_flag=cancel_flag, fit2t=fit2t)


def load_line_map(fits_path, species=None, wavelength=None, error_pct=None):
    """Read a flux map that was made before, for example by Export of the Gaussian map, as one line
    of a rotational diagram. This is the Load Maps (Import Map) button. The line has no cube. Its map
    goes straight into create_rotational_diagram_map.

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

    Example:
        >>> line = load_line_map("s1_gaussian_area_map.fits", error_pct=20.0)
        >>> result = create_rotational_diagram_map([(cube, other_line)], [line])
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
        peak_wavelength (float, optional): Wavelength of the line peak. None uses the middle of the window.
        rest_wavelength (float, optional): Rest wavelength in um (vacuum). The Velocity map needs it.
        rest_label (str, optional): Short text that names the rest line, for the header
        systemic_velocity (float): Systemic velocity in km/s that the Velocity map is relative to
        species (str, optional): Species of the line, for example 'H2'. For the Area map only. It adds the
            HITRAN constants of the nearest line, so load_line_map can read the file.

    Returns:
        None

    Raises:
        ValueError: if the parameter is not known, or the Velocity map has no rest_wavelength

    Example:
        >>> fit = fit_gaussian(cube.wavelength, cube.spectrum, 17.02, 17.05, noise_min=17.06, noise_max=17.12)
        >>> maps = fit_gaussian_map(cube, fit, lambda_0=17.0348)
        >>> save_gaussian_map(cube, maps, 'area', 's1_area.fits', 17.02, 17.05,
        ...                   peak_wavelength=17.0348, species='H2')
    """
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
    """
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
        species (str, optional): Species of the target lines, for example 'CO'. None writes 'Target'.
        cube_data (CubeData, optional): Loaded cube. It gives the instrument name if the header has none.

    Returns:
        None

    Example:
        >>> flux = create_flux_map(cube, target_catalog_path="co_lines.ecsv")
        >>> save_flux_map(flux, "co_flux_map.fits", species="CO", cube_data=cube)
    """
    _save_flux_map(result, out_path, species=species, cube_data=cube_data)


def save_line_maps(result, output_path, molecule=None):
    """Save the flux map of every line of a rotational-diagram result. This is the Save Maps button of the
    rotational-diagram window, without the PNG files. The original maps go in 'Flux Maps/fits' and the
    convolved maps in 'Convolved Maps/fits'. Each file is <species>_<flux or convolved>_<wavelength>um.fits.

    Args:
        result (dict): Result of calculate_maps (original maps), convolve_maps (convolved maps)
            or create_rotational_diagram_map (both)
        output_path (str): A folder, or a path that ends in .zip to write one zip file
        molecule (str, optional): Species name for the file names and headers. None uses the one in the
            result, or 'H2'.

    Returns:
        dict: {'Flux Maps': number of original maps written, 'Convolved Maps': number of convolved maps
        written}. A group that the result does not have is not in the dict.

    Raises:
        ValueError: if the result has no line maps

    Example:
        >>> calculated = calculate_maps(cubes_and_lines)
        >>> convolved = convolve_maps(calculated)
        >>> save_line_maps(convolved, "convolved_maps.zip")
    """
    return _save_line_maps(result, output_path, molecule=molecule)


# --- Regions and Tables API: the region files and the CSV files of the GUI ---

from .table_export import (
    make_region_mask as _make_region_mask,
    save_region_file as _save_region_file,
    load_region_file as _load_region_file,
    save_line_fluxes_csv as _save_line_fluxes_csv,
    load_line_fluxes_csv as _load_line_fluxes_csv,
    save_rotational_fit_csv as _save_rotational_fit_csv,
)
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

    Example:
        >>> mask = make_region_mask('CIRCLE', (20, 30, 15, 25), cube.cube.shape[1:])
        >>> spectrum = extract_region_spectrum(cube, mask)
    """
    return _make_region_mask(shape, coords, target_shape, verts=verts)


def save_region(path, shape, coords, cube_data, verts=None, source_desc=None):
    """Save a region to a text file, as RA and Dec sky coordinates. This is Save Region in the GUI.
    The file works on any image of the same field. Read it with load_region.

    Args:
        path (str): Path of the text file to write
        shape (str): 'POINT', 'RECTANGLE', 'CIRCLE', 'ELLIPSE' or 'POLYGON'
        coords (tuple): Pixel coordinates, see make_region_mask
        cube_data (CubeData): Loaded cube. Its WCS turns the pixels into sky coordinates.
        verts (array-like, optional): (N, 2) polygon vertices as (x, y) pixels. Needed for 'POLYGON'.
        source_desc (str, optional): Note for the header of the file. None uses the name of the cube file.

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
        cube_data (CubeData): Loaded cube that the mask is for

    Returns:
        numpy.ndarray: 2D boolean array, shape (ny, nx) of the cube. Use it as mask in
        extract_region_spectrum, or in the region_masks of fit_summed_spectrum.

    Raises:
        ValueError: if the file is not a region file, the cube has no celestial WCS, or the region
            is outside the cube

    Example:
        >>> mask = load_region("my_region.txt", cube)
        >>> spectrum = extract_region_spectrum(cube, mask)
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
        fit_summed_spectrum and create_rotational_diagram_map. A row with flux and flux_error
        also gives the fluxes for rotational_diagram.

    Raises:
        ValueError: if the file is empty, has no species or wavelength column, or has no valid row

    Example:
        >>> lines = load_line_fluxes("H2_lines.csv")
        >>> result = fit_summed_spectrum([(cube, line) for line in lines], dist_pc=140.0)
    """
    return _load_line_fluxes_csv(path)


def save_rotational_fit(path, results, header_text=None):
    """Save a rotational-diagram fit to a CSV file: one row for each point of the diagram, then the fit
    line. This is Save Fit in the rotational-diagram window. The lines that start with "#" at the top
    hold the results.

    Args:
        path (str): Path of the CSV file to write
        results (dict): The 'results' of fit_summed_spectrum or fit_map_pixel, or the result of
            rotational_diagram. It must have '_plot_data'.
        header_text (str, optional): Text for the "#" lines at the top. None writes the single numbers
            of the '1T' and '2T' entries.

    Returns:
        None

    Raises:
        ValueError: if results has no '_plot_data'

    Example:
        >>> fit = fit_summed_spectrum([(cube, line) for line in lines], dist_pc=140.0)
        >>> save_rotational_fit("fit.csv", fit['results'])
    """
    _save_rotational_fit_csv(path, results, header_text=header_text)


# --- 2D Images API: the tools of the 2D viewer ---
from .fits_export import write_fits_product as _write_fits_product
from .unit_converter import sky_wcs_problem
from .table_export import (
    contour_line_arrays as _contour_line_arrays,
    image_contour_segments as _image_contour_segments,
    read_contour_segments as _read_contour_segments,
    save_contour_file as _save_contour_file,
)
from .utils import (
    contour_levels as _contour_levels,
    levels_inside_data as _levels_inside_data,
    make_2d_wcs as _make_2d_wcs,
    read_2d_fits as _read_2d_fits,
    rotate_image_with_header as _rotate_image_with_header,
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
        COVERAGE extension of the same shape, or None) and 'hdu_index' (int).

    Raises:
        ValueError: if the file has no image data, holds a data cube and no 2D image, or the chosen
            HDU is not a 2D image
        OSError: if the file cannot be read as FITS

    Example:
        >>> found = load_image("map.fits")
        >>> found['image'].shape
    """
    return _read_2d_fits(filename, hdu_index=hdu_index)


def rotate_image(image, header, angle, clockwise=True):
    """Turn a 2D image and its WCS together, so the sky position of every pixel stays the same.
    This is the Rotate button of the 2D viewer. The array grows to hold the turned image, and
    the new pixels are NaN.

    Args:
        image (numpy.ndarray): 2D array of pixel values, as load_image gives it
        header (astropy.io.fits.Header): Header of the image, with complete sky coordinates
        angle (float): Rotation in degrees from this image
        clockwise (bool): True turns the image clockwise as drawn (origin='lower'). False turns it
            counter-clockwise.

    Returns:
        tuple: (image, header). Both are new. An angle of 0 gives the inputs back without change.

    Raises:
        ValueError: if the header has no complete sky coordinates

    Example:
        >>> found = load_image("map.fits")
        >>> image, header = rotate_image(found['image'], found['header'], 30.0, clockwise=False)
    """
    if angle == 0.0:
        return image, header
    # A positive angle turns the image clockwise as drawn, so counter-clockwise is negative.
    if not clockwise:
        angle = -angle
    return _rotate_image_with_header(image, header, angle)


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

    Example:
        >>> image, header = rotate_image(found['image'], found['header'], 30.0)
        >>> save_image_fits("map_rotated.fits", image, header)
    """
    if np.ndim(image) != 2:
        raise ValueError(f"The image must have two axes. It has {np.ndim(image)}.")
    _write_fits_product(filename, image, header)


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
    come from a sigma-clipped fit of the image. A level outside the range of the data has no line,
    and a warning names it.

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
        (the lines with their levels, a list of (level, vertices) tuples, where vertices is an (N, 2)
        array of x and y) and 'ax' (the axes)

    Raises:
        ValueError: if a level or sigma is not a number, no level is given, a percent is not above 0,
            the image has no finite pixel, sigma is not above 0, or every level is outside the data range

    Example:
        >>> found = load_image("map.fits")
        >>> contours = plot_contours(found['image'], "3, 5, 50%")
        >>> print(contours['levels'])
    """
    pixel_levels = _contour_levels(image, _levels_text(levels), "" if sigma is None else str(sigma))
    inside, skipped = _levels_inside_data(image, pixel_levels)
    if not inside:
        raise ValueError("Every level is outside the data range of the source image.")
    if skipped:
        warnings.warn(f"No contour is drawn at {skipped}. The level is outside the data range of the source image.")
    segments = _image_contour_segments(image, inside)
    if ax is None:
        import matplotlib.pyplot as plt
        _, ax = plt.subplots()
        ax.imshow(image, origin="lower", cmap="gray")
    for _level, vertices in segments:
        ax.plot(vertices[:, 0], vertices[:, 1], color=color, linewidth=linewidth)
    return {"levels": [float(level) for level in inside], "segments": segments, "ax": ax}


def save_contours(filename, image, header, levels="3, 5, 10", sigma=None, image_name=None, on_header=None):
    """Find the contour lines of an image and save them to a text file. This is Plot WCS Contour
    followed by Save Contour in the 2D viewer. Each row of the file has the level, the x and y pixel
    position, and the RA and Dec in degrees.

    The pixel positions are on the image that the lines are drawn on. That is this image, or the image
    of on_header, as with "Other Image (Match WCS)" in the viewer. A level outside the range of the
    data has no line, and a warning names it. The RA and Dec let load_contours put the lines on any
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

    Returns:
        None

    Raises:
        ValueError: if the levels are wrong (see plot_contours), or every level is outside the data range
        OSError: if the file cannot be written

    Example:
        >>> found = load_image("map.fits")
        >>> save_contours("map_contours.txt", found['image'], found['header'], "3, 5, 10", image_name="map.fits")
    """
    pixel_levels = _contour_levels(image, _levels_text(levels), "" if sigma is None else str(sigma))
    inside, skipped = _levels_inside_data(image, pixel_levels)
    if not inside:
        raise ValueError("Every level is outside the data range of the source image.")
    if skipped:
        warnings.warn(f"No contour is drawn at {skipped}. The level is outside the data range of the source image.")
    wcs, _ = _viewer_wcs(header if on_header is None else on_header)
    if on_header is None:
        segments = _image_contour_segments(image, inside)
    else:
        for name, side in (("header", header), ("on_header", on_header)):
            problem = sky_wcs_problem(side)
            if problem is not None:
                raise ValueError(f"A contour on another image needs complete sky coordinates in both images. {name}: {problem}")
        segments = _image_contour_segments(image, inside, _make_2d_wcs(header), wcs)
    has_sky = _save_contour_file(filename, segments, wcs, image_name, header)
    if not has_sky:
        warnings.warn("The RA and Dec columns are empty, because the image has no complete sky coordinates.")


def load_contours(filename, header=None):
    """Read a contour file and give its lines on the pixel grid of an image. This is Load Contour in
    the 2D viewer. The lines come from the RA and Dec in the file, so the file can come from another
    image of the same field.

    A jump of more than 5 pixels between two points starts a new line, and the arrays have NaN there.
    Draw the lines with matplotlib: ax.plot(lines['x'], lines['y']).

    Args:
        filename (str): Path of a file that save_contours wrote
        header (astropy.io.fits.Header, optional): Header of the image that the lines go on. Without
            it, or if the file has no RA and Dec, the lines are at the saved pixel positions, and a
            warning says so.

    Returns:
        dict: The keys 'x' and 'y' (arrays of pixel positions), 'used_sky' (True if the positions
        come from RA and Dec) and 'segments' (the lines with their levels, a list of (level, vertices)
        tuples, where vertices is an (N, 2) array of x and y).

    Raises:
        OSError: if the file cannot be read
        ValueError: if the file has no contour rows

    Example:
        >>> found = load_image("other_map.fits")
        >>> lines = load_contours("map_contours.txt", found['header'])
    """
    wcs = None if header is None else _viewer_wcs(header)[0]
    segments, used_sky = _read_contour_segments(filename, wcs)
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
    (0.1 to 1, default 1.0 for row 1 and 0.5 for the others; a figure of one row is drawn opaque), 'rotation' (degrees, clockwise; it turns the whole figure for row 1,
    and a note says that it is not used for other rows), and, for a Contour row, 'color',
    'line_style', 'thickness', 'levels' (default '3, 5, 10'), 'sigma' (text, default '' for
    automatic) and 'contour_alpha' (default 0.8). One Contour row alone is drawn on the grid of its
    own file, with no base image.

    Args:
        rows (list): The rows, from the base image to the top layer
        figsize (tuple): Width and height of the figure in inches (default (7, 6), as in the GUI)

    Returns:
        matplotlib.figure.Figure: The figure. Use figure.savefig("name.png") to save it. A warning
        gives each note that the GUI shows, for example a level outside the data range.

    Raises:
        ValueError: if there is no row, a row has no 'source' or an unknown key or mode, row 1 is
            not an Image row (unless it is the only row), a file has no 2D image or no sky
            coordinates, the levels are wrong, or an Image row has no sky area in common with the base
        OSError: if a file cannot be read as FITS

    Example:
        >>> figure = superimpose([
        ...     {'source': "miri_map.fits", 'cmap': 'magma'},
        ...     {'source': "nirspec_map.fits", 'mode': 'Contour', 'color': 'cyan', 'levels': '3, 50%'},
        ... ])
        >>> figure.savefig("superimposed.png", dpi=200)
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
    for note in draw_superimposition(figure, images, built):
        warnings.warn(note)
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

    Example:
        >>> stats = slice_stats(cube, 700, region=('CIRCLE', (10, 24, 8, 22)))
        >>> print(stats['text'])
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
        result (dict): Result of run_map or create_rotational_diagram_map.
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
                   getattr(cube, 'flux_unit', '') or '', cube.wave_unit)
    _settle_tight_layout(figure)
    return figure.axes[0]


def _plot_diagram(result, highlight, ax, figsize):
    """Plot the rotational diagram of a fit with the drawing code of the fit windows.

    Args:
        result (dict): Result of rotational_diagram (the style of the Run Fit window), of fit_summed_spectrum (the same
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
         normalize=False, subtract_continuum=False, lines=None, contam_lines=None, error_bars=False):
    """Plot a result the way the main application does, with the same drawing code, so the plot is the
    same as in the window. What is drawn depends on the first argument:

    * a loaded cube: its spectrum (with ``continuum``, ``fit`` and ``markers``), or with ``slice=`` one slice (with
      ``region=`` a region drawn on it)
    * wavelengths and ``what`` = the flux: a spectrum, with the same overlays
    * the result of fit_gaussian_map, with ``what`` = 'area', 'area_error', 'amplitude', 'continuum', 'center',
      'velocity', 'sigma', 'fwhm', 'chi2', 'fit_status', 'success_mask' or 'residuals' (needs ``cube=``), or
      ``what='fit'`` with ``pixel=(x, y)``: the stored fit of one pixel, as a click on the map shows it
    * the result of create_flux_map, with ``what`` = 'flux', 'detection', 'contam_flux' or 'contam_detection'
    * the result of run_map or create_rotational_diagram_map, with ``what`` = 'temperature',
      'temperature_error', 'column_density', 'column_density_error', 'lines_used' or 'fit_mask'
    * the result of calculate_maps, convolve_maps or run_map, with ``what`` = the wavelength of a line (the nearest
      line is used) or its index: the flux map of that line, as the PNG of Save Maps
    * the result of rotational_diagram, fit_summed_spectrum or fit_map_pixel: the rotational diagram of the fit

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
            divided by the peak of the spectrum (the largest finite value). A peak of 0 or below leaves them as they are,
            and a warning says so
        subtract_continuum (bool): For a spectrum: the Subtract Continuum button. The plot shows the spectrum minus
            ``continuum``, with the zero line, and the fit curves minus the continuum. Needs ``continuum``
        lines (list, optional): For a spectrum: the lines that Show Lines draws, as dashed vertical lines with the
            species name. The rows of fetch_hitran_lines, find_rest_lines or load_line_fluxes work
        contam_lines (pandas.DataFrame or str, optional): For a spectrum: contaminating lines to draw in black, as the
            window draws them after Contam. Lines. A DataFrame from load_contaminating_lines, or the path of the file
        error_bars (bool): For a spectrum: the Error bars check box. Draws the flux error of data that has one, for
            example the result of load_spectrum of a file with an error column. Raises an error if there is none

    Returns:
        matplotlib.axes.Axes: The axes with the plot (the left panel for a 2T map)

    Raises:
        ValueError: if the data cannot be plotted, a parameter is not known, or an argument that the plot needs
            is missing

    Example:
        >>> fit = fit_gaussian(cube.wavelength, cube.spectrum, 6.89, 6.93, noise_min=6.95, noise_max=7.05)
        >>> ax = plot(cube, continuum=fit_auto_continuum(cube.wavelength, cube.spectrum), fit=fit)
        >>> maps = fit_gaussian_map(cube, fit)
        >>> ax = plot(maps, 'area', cube=cube)
    """
    from types import SimpleNamespace
    from .visualization import (SpectrumPlotter, draw_marker, draw_continuum, draw_zero_level, draw_multi_gaussian_fits,
                                draw_spectrum_legend, draw_line_markers, draw_error_bars, spectrum_peak,
                                normalization_divisor, spectrum_overlay_converter)

    is_rot_map = isinstance(data, dict) and 'T' in data and 'status' in data
    is_image = (isinstance(data, dict) and ('is_detection' in data or 'flux_map' in data or 'kept_lines' in data
                                            or is_rot_map)) or slice is not None
    if scale is not None and not is_image:
        raise ValueError("A scale is for a slice or a map. A spectrum and a diagram have no color scale.")
    uses_spectrum_options = (normalize or subtract_continuum or lines is not None or contam_lines is not None
                             or error_bars)
    if uses_spectrum_options and (is_image or (isinstance(data, dict))):
        raise ValueError("normalize, subtract_continuum, lines, contam_lines and error_bars are for a spectrum.")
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
    # The same rules as the window: subtract the continuum, then divide by the peak of the spectrum.
    peak = spectrum_peak(values) if normalize else None
    if normalize and (peak is None or peak <= 0):
        warnings.warn("The peak of the spectrum is 0 or below, so the spectrum cannot be divided by it. "
                      "The plot is not normalized.")
    divisor = normalization_divisor(peak) if normalize else 1.0
    shown = (values - continuum_values if subtract_continuum else values) / divisor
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

    Args:
        velocity (float): Systemic velocity in km/s. Positive means moving away (redshift).

    Returns:
        float: The factor. Multiply the wavelengths by it.

    Example:
        >>> rest_wavelength = cube.wavelength * doppler_shift_factor(17.5)

    The number alone does not change a cube. apply_doppler_shift does that, as Apply Shift does in the window.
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

    Example:
        >>> apply_doppler_shift(cube, 17.7)
        >>> fit = fit_gaussian(cube.wavelength, cube.spectrum, 6.89, 6.93)
        >>> revert_doppler_shift(cube)
    """
    return cube.apply_doppler_shift(velocity)


def revert_doppler_shift(cube):
    """Put the wavelengths of a cube back to the original ones. This is Apply Shift of the Full spectrum when it undoes
    the shift in the main window. It is not a step back: every shift is undone. Nothing happens if there is no shift.
    The fits that you made on the shifted wavelengths are on the shifted axis, as in the window.

    Args:
        cube (CubeData): Loaded cube from load_cube, or a spectrum from load_spectrum

    Returns:
        None

    Example:
        >>> revert_doppler_shift(cube)
        >>> print(cube.shift_factor)
        1.0
    """
    cube.revert_doppler_shift()


def fetch_hitran_lines(lam_min, lam_max, molecule, isotopologue=1, refresh_cache=False, v_upper=None,
                       v_lower=None):
    """Get the lines of one molecule from HITRAN, or from the local copy when there is one. This is
    Fetch HITRAN in the GUI. Each line is a dict with 'wavelength' (um, vacuum), 'a_coeff', 'e_upper',
    'Gp', 'transition' and more.

    Args:
        lam_min (float): Start of the wavelength range in um
        lam_max (float): End of the wavelength range in um
        molecule (str): Molecule name, for example 'H2' or 'CO'
        isotopologue (int): HITRAN isotopologue number (default 1). None gives all of them.
        refresh_cache (bool): True fetches the lines again, even if a copy is stored
        v_upper (int, optional): Keep only lines with this upper vibrational level
        v_lower (int, optional): Keep only lines with this lower vibrational level

    Returns:
        list: The line dicts, sorted by wavelength. Empty if HITRAN has no line in the range.

    Raises:
        RuntimeError: if the lines could not be fetched (for example, no network and no local copy)

    Example:
        >>> lines = fetch_hitran_lines(4.6, 5.3, 'CO', v_upper=1, v_lower=0)
    """
    rows, meta = fetch_hitran_data(lam_min, lam_max, molecule, isotopologue=isotopologue,
                                   refresh_cache=refresh_cache, v_upper=v_upper, v_lower=v_lower)
    if meta.get('error'):
        raise RuntimeError(f"Could not get {molecule} lines from HITRAN: {meta.get('message', 'unknown error')}")
    return rows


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
    'rotational_diagram',
    # Rotational Diagram Map
    'calculate_fluxes',
    'run_fit',
    'load_contaminating_lines',
    'fit_summed_spectrum',
    'create_rotational_diagram_map',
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
    'STATUS_OK',
    'STATUS_NO_DATA',
    'STATUS_TOO_FEW_LINES',
    'STATUS_FIT_FAILED',
]
