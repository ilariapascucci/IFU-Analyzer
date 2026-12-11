"""
Regions, contours and rotational-diagram tables, read and written with no GUI.
The region files are the ones that "Save Region" and "Import Region" use in the GUI.
The contour files are the ones that "Save Contour" and "Load Contour" use in the 2D viewer.
The CSV files are the ones that "Save Fluxes", "Import from CSV" and "Save Fit" use in the
rotational-diagram window.
"""

import csv
import os
import warnings

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord

from . import region_io
from .convolve_reproject import map_description
from .flux_map_extractor import DISPLAY_CROP_SIGMA_MULTIPLIER
from .gaussian_fitter import save_spectrum_and_fit
from .unit_converter import cgs_flux_label
from .line_catalog import fetch_hitran_data, match_nearest_hitran_line
from .region_selector import mask_from_saved_region, mask_from_shape_coords
from .rotational_diagram_h2_fitter import model_1T, model_2T
from .utils import make_2d_wcs, viewer_wcs


def _region_target(cube_data):
    """
    Give the header, image shape and file name that a region is placed on. This is a cube, or a 2D
    image as load_image gives it, for the 2D viewer.

    Args:
        cube_data (CubeData or dict): Loaded cube, or a dict with 'image' and 'header'

    Returns:
        target (tuple): (header, (height, width), filename or None)
    """
    if isinstance(cube_data, dict):
        return cube_data["header"], tuple(cube_data["image"].shape), cube_data.get("filename")
    return cube_data.header, (cube_data.cube.shape[1], cube_data.cube.shape[2]), getattr(cube_data, "filename", None)


def _celestial_wcs(cube_data):
    """
    Give the 2D celestial WCS of a cube or a 2D image.

    Args:
        cube_data (CubeData or dict): Loaded cube, or a 2D image as load_image gives it

    Returns:
        wcs2d (astropy.wcs.WCS): The 2D celestial WCS

    Raises:
        ValueError: if the cube header has no usable celestial WCS
    """
    header, _shape, filename = _region_target(cube_data)
    # The 2D viewer places regions with the WCS that it shows the image with.
    wcs2d = viewer_wcs(header)[0] if isinstance(cube_data, dict) else make_2d_wcs(header)
    if wcs2d is None or not getattr(wcs2d, "has_celestial", False):
        name = filename or "This cube"
        raise ValueError(f"{name} has no usable celestial WCS, so a region cannot be placed on it.")
    return wcs2d


def make_region_mask(shape, coords, target_shape, verts=None):
    """
    Build a boolean mask of a region from its shape and its pixel coordinates.
    The mask has True for the pixels that the region touches, the same as a region drawn in the GUI.

    Args:
        shape (str): "POINT", "RECTANGLE", "CIRCLE", "ELLIPSE" or "POLYGON"
        coords (tuple): (x, y) for "POINT". (xmin, xmax, ymin, ymax) in pixels for "RECTANGLE",
            "CIRCLE" and "ELLIPSE", where the circle and the ellipse fill that box. Not used for "POLYGON".
        target_shape (tuple): (height, width) of the image
        verts (array-like): (N, 2) polygon vertices as (x, y) pixels. Needed for "POLYGON".

    Returns:
        mask (numpy.ndarray): 2D boolean array of shape target_shape

    Raises:
        ValueError: if the shape is not known, or a polygon has no vertices
    """
    shape = str(shape).upper()
    if shape not in ("POINT", "RECTANGLE", "CIRCLE", "ELLIPSE", "POLYGON"):
        raise ValueError(f"Unknown region shape '{shape}'. Use POINT, RECTANGLE, CIRCLE, ELLIPSE or POLYGON.")
    if shape == "POLYGON" and verts is None:
        raise ValueError("A POLYGON region needs verts, the (x, y) pixel vertices.")
    return mask_from_shape_coords(shape, coords, verts, tuple(target_shape))


def save_region_file(path, shape, coords, cube_data, verts=None, source_desc=None):
    """
    Save a region to a text file, as RA and Dec sky coordinates.
    This is the file that Save Region writes in the GUI. Load it again with load_region_file,
    on this cube or on another image of the same field.

    Args:
        path (str): Path of the text file to write
        shape (str): "POINT", "RECTANGLE", "CIRCLE", "ELLIPSE" or "POLYGON"
        coords (tuple): Pixel coordinates, see make_region_mask
        cube_data (CubeData): Loaded cube. Its WCS turns the pixels into sky coordinates.
        verts (array-like): (N, 2) polygon vertices as (x, y) pixels. Needed for "POLYGON".
        source_desc (str): Note for the header of the file. None uses the name of the cube file.

    Returns:
        None

    Raises:
        ValueError: if the shape is not known, a polygon has no vertices, or the cube has no celestial WCS
        OSError: if the file cannot be written
    """
    shape = str(shape).upper()
    result = region_io.region_shape_to_sky(shape, coords, _celestial_wcs(cube_data),
                                           lasso_verts=None if verts is None else np.asarray(verts, dtype=float))
    if source_desc is None:
        source_desc = os.path.basename(_region_target(cube_data)[2] or "")
    region_io.write_region_wcs_txt(
        path, shape, source_desc, result["pixel_points"], result["sky_points"],
        result.get("sky_center"), result.get("sky_axis_x"), result.get("sky_axis_y"))


def load_region_file(path, cube_data):
    """
    Read a region file and turn it into a boolean mask on the pixel grid of a cube.
    This is Import Region in the GUI. The file can come from any image of the same field,
    because it holds sky coordinates.

    Args:
        path (str): Path of a region file that Save Region wrote
        cube_data (CubeData): Loaded cube that the mask is for

    Returns:
        mask (numpy.ndarray): 2D boolean array, shape (ny, nx) of the cube. Use it as mask in
            extract_region_spectrum, or in the region_masks of fit_summed_spectrum.

    Raises:
        ValueError: if the file is not a region file, the cube has no celestial WCS, or the region
            is outside the cube
        OSError: if the file cannot be opened
    """
    saved = region_io.read_region_wcs_txt(path)
    target_shape = _region_target(cube_data)[1]
    return mask_from_saved_region(saved, _celestial_wcs(cube_data), target_shape)


def line_fit_data(wavelength_um, result, full_wavelength, full_spectrum, bunit, scale=1.0):
    """
    Collect what the fit view of one line needs, from the result of Calculate Fluxes.
    The window and calculate_fluxes both use this function.

    Args:
        wavelength_um (float): Rest wavelength of the line
        result (dict): The result of the line from compute_line_fluxes_collective
        full_wavelength (array): Wavelengths of the spectrum that the fit was made on
        full_spectrum (array): That spectrum, in the unit of the cube
        bunit (str): Unit that the view shows, CubeData.spectrum_flux_unit
        scale (float): The number that turns cube values into bunit, CubeData.spectrum_scale

    Returns:
        data (dict): The fit of the line, or None if the result has no curve
    """
    if any(result.get(key) is None for key in ("x_data", "y_data", "baseline", "y_fit")):
        return None
    keys = ("x_data", "y_data", "baseline", "y_fit", "y_fit_own", "center", "sigma", "fwhm", "r_squared",
            "amplitude", "flux_cgs", "flux_error_cgs", "is_upper_limit")
    data = {key: result.get(key) for key in keys}
    # The flux of the line is already in erg/s/cm2. The curves and the amplitude are spectrum values.
    for key in ("y_data", "baseline", "y_fit", "y_fit_own", "amplitude"):
        if data[key] is not None:
            data[key] = np.asarray(data[key], dtype=float) * scale
    if full_spectrum is not None:
        full_spectrum = np.asarray(full_spectrum, dtype=float) * scale
    data.update(wavelength=wavelength_um, full_wavelength=full_wavelength, full_spectrum=full_spectrum, bunit=bunit)
    return data


def save_line_fit_file(path, data):
    """
    Save the fit of one line of Calculate Fluxes to a text file. This is Save Fit in the fit view of a
    line in the rotational-diagram window.

    Args:
        path (str): Path of the text file to write
        data (dict): The fit of the line, from line_fit_data

    Returns:
        None

    Raises:
        OSError: if the file cannot be written
    """
    x = np.asarray(data["x_data"])
    y_fit_own = data.get("y_fit_own")
    model = data["y_fit"] if y_fit_own is None else y_fit_own
    y_fit = np.asarray(model, dtype=float) + np.asarray(data["baseline"])
    crop_half_width = DISPLAY_CROP_SIGMA_MULTIPLIER * abs(data["sigma"])
    low = max(float(x.min()), data["center"] - crop_half_width)
    high = min(float(x.max()), data["center"] + crop_half_width)

    if data.get("full_wavelength") is not None and data.get("full_spectrum") is not None:
        wavelength = np.asarray(data["full_wavelength"], dtype=float)
        spectrum = np.asarray(data["full_spectrum"], dtype=float)
        fit = np.full(len(wavelength), np.nan)
        inside = (wavelength >= low) & (wavelength <= high)
        fit[inside] = np.interp(wavelength[inside], x, y_fit)
        coverage = "Full spectrum. The fit is NaN outside its own window."
    else:
        wavelength = x
        spectrum = np.asarray(data["y_data"], dtype=float)
        fit = np.where((x >= low) & (x <= high), y_fit, np.nan)
        coverage = "Fit window only. This line has no full spectrum."

    header = [f"Line: {data['wavelength']:.6f} um"]
    if data.get("flux_cgs") is not None:
        flux_line = f"Flux: {data['flux_cgs']:.3e}"
        if data.get("flux_error_cgs") is not None:
            flux_line += f" +/- {data['flux_error_cgs']:.3e}"
        header.append(flux_line + f" {cgs_flux_label()}" + (" (upper limit)" if data.get("is_upper_limit") else ""))
    if data.get("r_squared") is not None:
        header.append(f"R2: {data['r_squared']:.4f}")
    if data.get("fwhm") is not None:
        header.append(f"FWHM: {data['fwhm']:.4g} um")
    header.append(f"Curve: this line's own Gaussian, within {DISPLAY_CROP_SIGMA_MULTIPLIER:g} sigma of its center")
    header.append(coverage)
    save_spectrum_and_fit(path, wavelength, spectrum, fit, "Line fit export from IFU Analyzer (Calculate Fluxes)",
                          wave_unit="um", flux_unit=data.get("bunit"), header_lines=header)


def save_pixel_fit_file(path, wavelength, spectrum, fit, x, y, lam_min, lam_max, wave_unit, flux_unit):
    """
    Save the spectrum and the fit of one pixel of a Gaussian map to a text file. This is Save Fit in the
    window of a pixel.

    Args:
        path (str): Path of the text file to write
        wavelength (array): Wavelengths of the cube
        spectrum (array): Spectrum of the pixel, in flux_unit
        fit (array): The fit on the same wavelengths, NaN where there is none
        x (int): Pixel x
        y (int): Pixel y
        lam_min (float): Lower end of the fit window
        lam_max (float): Upper end of the fit window
        wave_unit (str): Wavelength unit text
        flux_unit (str): Flux unit text

    Returns:
        None

    Raises:
        OSError: if the file cannot be written
    """
    save_spectrum_and_fit(path, wavelength, spectrum, fit, "Pixel Gaussian fit export from IFU Analyzer",
                          wave_unit=wave_unit, flux_unit=flux_unit,
                          header_lines=[f"Pixel: x={x}, y={y}", f"Fit window: {lam_min:.6f} - {lam_max:.6f}"])


_FLUX_COLUMNS = ["species", "wavelength", "flux", "flux_error", "upper_limit"]


def save_line_fluxes_csv(path, lines):
    """
    Save the line fluxes to a CSV file with the columns species, wavelength, flux, flux_error, upper_limit.
    This is the file that Save Fluxes writes in the GUI. load_line_fluxes_csv reads it again.
    A line with no flux is not written.

    Args:
        path (str): Path of the CSV file to write
        lines (list): One dict for each line, with 'species', 'wavelength' (um), 'flux' and 'flux_error'
            (erg/s/cm2). A line with 'upper_limit' True is written as an upper limit. The 'flux_error'
            of an upper limit is written too.

    Returns:
        count (int): Number of lines written

    Raises:
        ValueError: if no line has a flux
        OSError: if the file cannot be written
    """
    rows = []
    for line in lines:
        if line.get("flux") is None:
            continue
        error = line.get("flux_error")
        rows.append({
            "species": line.get("species", "Unknown"),
            "wavelength": line["wavelength"],
            "flux": repr(float(line["flux"])),
            "flux_error": "" if error is None else repr(float(error)),
            "upper_limit": "1" if line.get("upper_limit") else "0",
        })
    if not rows:
        raise ValueError("No line has a flux, so there is nothing to save.")
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=_FLUX_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def load_line_fluxes_csv(path):
    """
    Read a CSV file of lines, and add the HITRAN constants that the rotational diagram needs.
    This is Import from CSV in the GUI. The file needs the columns species and wavelength (um).
    The columns flux, an error column (any name with "error") and upper_limit are optional.
    Each line is matched to the nearest HITRAN line. A line with no match has no A, E_u and g_u.

    Args:
        path (str): Path of the CSV file

    Returns:
        lines (list): One dict for each valid row, in the order of the file: 'species', 'wavelength',
            'hitran_matched', 'transition', and, when HITRAN matched, 'a_coeff', 'e_upper', 'Gp',
            'j_lower', 'branch'. Also 'flux', 'flux_error' and 'upper_limit' when the file gives them.
            Each dict is a line for the (cube, line) pairs of fit_summed_spectrum and calculate_maps.

    Raises:
        ValueError: if the file is empty, has no species or wavelength column, has no valid row,
            or has an upper_limit value that is not 1, 0, true, false, yes or no
        OSError: if the file cannot be opened
    """
    csv_data = []
    with open(path, "r") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames is None:
            raise ValueError("The CSV file is empty.")
        columns = {col.strip().lower(): col.strip() for col in reader.fieldnames if col}
        if not {"species", "wavelength"}.issubset(columns):
            missing = {"species", "wavelength"} - set(columns)
            raise ValueError(f"The CSV file must have 'species' and 'wavelength' columns. Missing: {', '.join(sorted(missing))}")
        flux_col = columns.get("flux")
        error_col = next((actual for lower, actual in columns.items() if "error" in lower and lower != "wavelength"), None)
        upper_limit_col = columns.get("upper_limit")
        problems = []
        for row_dict in reader:
            number = reader.line_num
            try:
                row = {"species": (row_dict.get(columns["species"]) or "").strip().upper(),
                       "wavelength": float((row_dict.get(columns["wavelength"]) or "").strip())}
            except (ValueError, TypeError):
                problems.append(f"line {number}: the species or the wavelength is not valid, so the row was skipped")
                continue
            for key, column in (("flux", flux_col), ("flux_error", error_col)):
                text = (row_dict.get(column) or "").strip() if column else ""
                if text:
                    try:
                        row[key] = float(text)
                    except ValueError:
                        problems.append(f"line {number}: {key} '{text}' is not a number, so the row has no {key}")
            if upper_limit_col:
                token = (row_dict.get(upper_limit_col) or "").strip().lower()
                if token not in ("", "0", "false", "no", "1", "true", "yes"):
                    raise ValueError(f"Line {number}: upper_limit is '{token}'. Use 1, 0, true, false, yes or no.")
                row["upper_limit"] = token in ("1", "true", "yes")
            csv_data.append(row)
    if problems:
        shown = "; ".join(problems[:5]) + (" ..." if len(problems) > 5 else "")
        warnings.warn(f"{os.path.basename(path)}: {len(problems)} problem(s) in the CSV file. {shown}")
    if not csv_data:
        raise ValueError("The CSV file has no valid row.")

    wavelengths = [row["wavelength"] for row in csv_data]
    cache, failed = {}, {}
    for species in sorted({row["species"] for row in csv_data}):
        try:
            hitran_lines, meta = fetch_hitran_data(min(wavelengths) - 0.1, max(wavelengths) + 0.1,
                                                   molecule=species, isotopologue=1)
            cache[species] = hitran_lines
            if meta.get("error"):
                failed[species] = meta.get("message", "unknown error")
        except Exception as error:
            cache[species], failed[species] = [], str(error)

    lines = []
    for row in csv_data:
        best = match_nearest_hitran_line(cache.get(row["species"], []), row["wavelength"])
        if best:
            line = {"wavelength": row["wavelength"], "hitran_matched": True,
                    "a_coeff": best.get("a_coeff", 0.0), "e_upper": best.get("e_upper", 0.0),
                    "Gp": best.get("Gp", 1.0), "j_lower": best.get("j_lower"), "branch": best.get("branch"),
                    "transition": best.get("transition", "User Data"), "species": row["species"]}
        else:
            reason = f" ({failed[row['species']]})" if row["species"] in failed else ""
            warnings.warn(f"No HITRAN match for {row['species']} at {row['wavelength']:.6f} um{reason}. "
                          "A_ul, E_u and g_u are blank, so this line is not fitted until you add them.")
            line = {"wavelength": row["wavelength"], "hitran_matched": False, "transition": "NA",
                    "species": row["species"]}
        for key in ("flux", "flux_error", "upper_limit"):
            if key in row:
                line[key] = row[key]
        lines.append(line)
    return lines


def _fit_line_table(plot_data):
    """
    Give the fit line of a diagram on 200 energies, from the lowest to the highest E_u.
    A 1T fit has one model column. A 2T fit has the two components and the combined model.

    Args:
        plot_data (dict): The '_plot_data' of a fit (E_arr, popt1, popt2)

    Returns:
        table (tuple): (header, columns), or None if the diagram has no line to draw
    """
    e_arr = np.asarray(plot_data["E_arr"], dtype=float)
    popt1, popt2 = plot_data.get("popt1"), plot_data.get("popt2")
    if len(e_arr) < 2 or (popt1 is None and popt2 is None):
        return None
    ln10 = np.log(10)
    e_fit = np.linspace(np.min(e_arr), np.max(e_arr), 200)
    if popt2 is not None:
        a1, t1, a2, t2 = popt2
        return (["E_u_K", "log10_T1_component", "log10_T2_component", "log10_2T_model"],
                [e_fit, (a1 - e_fit / t1) / ln10, (a2 - e_fit / t2) / ln10, model_2T(e_fit, *popt2) / ln10])
    return ["E_u_K", "log10_1T_model"], [e_fit, model_1T(e_fit, *popt1) / ln10]


def save_rotational_fit_text(path, results, header_text=None):
    """
    Save a rotational-diagram fit to a tab-separated text file: one row for each point of the diagram, then
    the fit line. This is Save Fit in the rotational-diagram window. The lines that start with "#" at the top
    hold the results. In the GUI they are the text of the results window. A missing value is NaN.

    Args:
        path (str): Path of the text file to write
        results (dict): The 'results' of fit_summed_spectrum or fit_map_pixel (or the result of rotational_diagram).
            It must have '_plot_data'.
        header_text (str): Text for the "#" lines at the top. None writes the single numbers of the
            "1T" and "2T" entries of results.

    Returns:
        None

    Raises:
        ValueError: if results has no '_plot_data'
        OSError: if the file cannot be written
    """
    if "_plot_data" not in results:
        raise ValueError("The fit has no '_plot_data', so there are no points to save.")
    plot_data = results["_plot_data"]
    if header_text is None:
        header_lines = ["Rotational diagram fit"]
        for key in ("1T", "2T"):
            for name, value in (results.get(key) or {}).items():
                if isinstance(value, (int, float, np.integer, np.floating)) and not isinstance(value, bool):
                    header_lines.append(f"{key} {name} = {float(value):.6g}")
    else:
        header_lines = header_text.strip("\n").splitlines()

    ln10 = np.log(10)
    e_arr = np.asarray(plot_data["E_arr"], dtype=float)
    y_log = np.asarray(plot_data["y_arr"], dtype=float) / ln10
    y_err = np.asarray(plot_data["y_err"], dtype=float) / ln10
    is_ul = np.asarray(plot_data.get("is_ul_mask", np.zeros(len(e_arr), dtype=bool)), dtype=bool)
    wave_arr = plot_data.get("wave_arr")
    with open(path, "w", newline="", encoding="utf-8") as f:
        for line in header_lines:
            f.write(f"# {line}".rstrip() + "\n")
        f.write("\t".join(["wavelength_um", "E_u_K", "log10_Nu_over_gu", "log10_Nu_over_gu_error",
                           "upper_limit"]) + "\n")
        for i in range(len(e_arr)):
            f.write("\t".join([
                "NaN" if wave_arr is None else f"{float(wave_arr[i]):.6f}",
                f"{e_arr[i]:.1f}", f"{y_log[i]:.4f}", "NaN" if is_ul[i] else f"{y_err[i]:.4f}",
                str(int(is_ul[i]))]) + "\n")
        table = _fit_line_table(plot_data)
        if table is not None:
            f.write("\n# Fit line, as plotted: 200 energies from the lowest to the highest E_u\n")
            f.write("\t".join(table[0]) + "\n")
            for row in zip(*table[1]):
                f.write("\t".join([f"{row[0]:.1f}"] + [f"{value:.4f}" for value in row[1:]]) + "\n")


def contour_segments(cset):
    """Read the lines of a matplotlib contour set, as the vertices of each line.

    A level can have several separate lines. Each line is one tuple, in the order of the levels.
    A level with no line is left out.

    Args:
        cset (matplotlib.contour.QuadContourSet): Contour set made by ax.contour.

    Returns:
        segments (list): One (level, vertices) tuple for each line. level is a float and vertices is
            an (N, 2) array of (x, y) pixel positions.
    """
    return [(float(level), line) for level, lines in zip(cset.levels, cset.allsegs) for line in lines if len(line)]


def image_contour_segments(image, levels, source_wcs=None, target_wcs=None):
    """Find the contour lines of an image with no plot window.

    The lines are the ones that the 2D viewer draws, because the same matplotlib call finds them.
    Without WCS, the vertices are pixel positions in the image. With both WCS, the lines go through
    the sky onto the pixel grid of the target, as a contour from the other image does in the viewer.

    Args:
        image (numpy.ndarray): 2D array of pixel values.
        levels (list): Pixel values where the lines are drawn. Each one must be between the
            lowest and the highest finite pixel.
        source_wcs (astropy.wcs.WCS): 2D WCS of image, or None.
        target_wcs (astropy.wcs.WCS): 2D WCS of the image that the lines go on, or None.

    Returns:
        segments (list): The (level, vertices) tuples of contour_segments.
    """
    from matplotlib.figure import Figure
    if source_wcs is None or target_wcs is None:
        return contour_segments(Figure().add_subplot(111).contour(image, levels=levels))
    ax = Figure().add_subplot(111, projection=target_wcs)
    return contour_segments(ax.contour(image, levels=levels, transform=ax.get_transform(source_wcs)))


# A file with this line marks where each contour line ends. Older files do not have it.
_CONTOUR_BREAK_NOTE = "# A blank line separates two contour lines."


def contour_source_lines(image_name, header=None):
    """Make the header lines of a contour file that say which image the levels come from.
    These are the lines "# Image:", "# Map:" and "# Level unit:".

    Args:
        image_name (str): Name of the image that the levels come from. None gives no lines.
        header (astropy.io.fits.Header): Header of that image, for the map name and the unit
            of the levels, or None.

    Returns:
        lines (list): The lines, each without a line break at the end.
    """
    if not image_name:
        return []
    lines = [f"# Image: {image_name}"]
    description = map_description(header, True) if header is not None else ''
    if description:
        lines.append(f"# Map: {description}")
    unit = str(header.get('BUNIT', '')).strip() if header is not None else ''
    if unit:
        lines.append(f"# Level unit: {unit}")
    return lines


def save_contour_file(path, groups, wcs):
    """Save contour lines to a text file, as pixel positions and as RA and Dec in degrees.

    This is the file that Save Contour writes in the 2D viewer. The pixel positions are positions
    on the image that the lines are drawn on, so the wcs must be the WCS of that image. A blank
    line separates two contour lines. If all groups have the same source lines, they are written
    once at the top. If not, each group has its own source lines before its rows.

    Args:
        path (str): Path of the text file to write.
        groups (list): (source_lines, segments) tuples. source_lines comes from
            contour_source_lines, and segments from contour_segments.
        wcs (astropy.wcs.WCS): WCS of the image that the lines are drawn on, or None.

    Returns:
        has_sky (bool): True if the file has RA and Dec. False if the columns are empty, because the
            WCS has no sky coordinates or cannot give them.

    Raises:
        OSError: The file cannot be written.
    """
    # A group with no rows would give its source lines to the group below.
    groups = [group for group in groups if group[1]]
    shared = len({tuple(source_lines) for source_lines, _ in groups}) == 1
    rows = ["# IFU Analyzer 2D - Contour Export\n"]
    if shared:
        rows.extend(f"{line}\n" for line in groups[0][0])
    column_line = "# level, x_pixel, y_pixel, RA_deg, Dec_deg\n"
    rows += [f"{_CONTOUR_BREAK_NOTE}\n", column_line]

    has_sky = wcs is not None and wcs.has_celestial
    for source_lines, segments in groups:
        for number, (level, vertices) in enumerate(segments):
            if rows[-1] != column_line:
                rows.append("\n")
            if number == 0 and not shared:
                # A group with no known image says so, or its rows would join the group above.
                rows.extend(f"{line}\n" for line in source_lines or ["# Image: unknown"])
            x_pix, y_pix = vertices[:, 0], vertices[:, 1]
            ra = dec = None
            if has_sky:
                try:
                    sky = wcs.pixel_to_world(x_pix, y_pix)
                    ra, dec = sky.ra.deg, sky.dec.deg
                except Exception:
                    has_sky = False
            for index, (x, y) in enumerate(zip(x_pix, y_pix)):
                ra_str = dec_str = ''
                if ra is not None:
                    ra_str = f"{ra[index]:.8f}"
                    dec_str = f"{dec[index]:.8f}"
                rows.append(f"{level:.6e}, {x:.4f}, {y:.4f}, {ra_str}, {dec_str}\n")

    with open(path, 'w', encoding='utf-8') as f:
        f.writelines(rows)
    return has_sky


def _read_contour_rows(path, wcs):
    """Read the rows of a contour file, with the positions in the pixel grid of another image.

    The RA and Dec of the file are turned into pixel positions with the WCS. A file with no RA
    and Dec, or no WCS, gives the saved pixel positions. The Load Contour of the 2D viewer and
    the API use this function.

    Args:
        path (str): Path of a file that save_contour_file wrote.
        wcs (astropy.wcs.WCS): WCS of the image that the lines go on, or None.

    Returns:
        rows (tuple): (levels, x_pts, y_pts, use_sky). The first three are arrays with one value for
            each row of the file. use_sky is True if the positions come from RA and Dec.

    Raises:
        ValueError: The file has no rows with a level, an x and a y position.
        OSError: The file cannot be read.
    """
    data = np.genfromtxt(path, delimiter=',', comments='#')
    if data.ndim == 1: data = data.reshape(1, -1)
    if data.shape[1] < 3:
        raise ValueError("This is not a contour file. It has no rows with a level, an x and a y position.")

    x_pix_saved = data[:, 1]
    y_pix_saved = data[:, 2]

    # Prefer RA/Dec converted into this panel's pixel grid so the
    # contour aligns across different images; else fall back to raw pixels.
    use_sky = data.shape[1] >= 5 and wcs is not None
    if use_sky:
        ra_pts = data[:, 3]
        dec_pts = data[:, 4]
        use_sky = bool(np.all(np.isfinite(ra_pts)) and np.all(np.isfinite(dec_pts)))

    if use_sky:
        sky = SkyCoord(ra=ra_pts * u.deg, dec=dec_pts * u.deg, frame='icrs')
        x_pts, y_pts = wcs.world_to_pixel(sky)
        x_pts = np.asarray(x_pts, dtype=float)
        y_pts = np.asarray(y_pts, dtype=float)
    else:
        x_pts, y_pts = x_pix_saved, y_pix_saved
    return data[:, 0], x_pts, y_pts, use_sky


def read_contour_file(path, wcs):
    """Read a contour file and give its lines in the pixel positions of another image.

    This is Load Contour in the 2D viewer. The RA and Dec of the file are turned into pixel
    positions with the WCS. A file with no RA and Dec, or no WCS, gives the saved pixel positions.
    The lines are the ones of read_contour_groups.

    Args:
        path (str): Path of a file that save_contour_file wrote.
        wcs (astropy.wcs.WCS): WCS of the image that the lines go on, or None.

    Returns:
        x_plot (numpy.ndarray): x pixel positions, with NaN between the lines.
        y_plot (numpy.ndarray): y pixel positions, with NaN between the lines.
        used_sky (bool): True if the positions come from RA and Dec. False if they are the saved pixel
            positions, which are right only if the image has the same pixel grid as the image that
            the file came from.

    Raises:
        ValueError: The file has no rows with a level, an x and a y position.
        OSError: The file cannot be read.
    """
    groups, use_sky = read_contour_groups(path, wcs)
    x_plot, y_plot = contour_line_arrays([segment for _, segments in groups for segment in segments])
    return x_plot, y_plot, use_sky


def contour_line_arrays(segments):
    """Join the lines of a contour into one pair of arrays for plotting. NaN separates two lines,
    so no stroke goes from one line to the next.

    Args:
        segments (list): The (level, vertices) tuples of contour_segments, or of one group of
            read_contour_groups.

    Returns:
        x_plot (numpy.ndarray): x pixel positions, with NaN between the lines.
        y_plot (numpy.ndarray): y pixel positions, with NaN between the lines.
    """
    parts = []
    for _, points in segments:
        parts += [points, np.full((1, 2), np.nan)]
    vertices = np.concatenate(parts[:-1])
    return vertices[:, 0], vertices[:, 1]


def read_contour_groups(path, wcs):
    """Read a contour file and give its lines with their levels and their source lines.
    A group is the rows after one set of "# Image:", "# Map:" and "# Level unit:" lines. A segment
    is one contour line. A new level or a blank line starts a new one. An older file does not
    mark its lines, so there a jump of more than 5 pixels also starts a new line.

    Args:
        path (str): Path of a file that save_contour_file wrote.
        wcs (astropy.wcs.WCS): WCS of the image that the lines go on, or None.

    Returns:
        groups (list): (source_lines, segments) tuples, which save_contour_file can write again.
            The vertices are (N, 2) arrays of (x, y) pixel positions.
        used_sky (bool): True if the positions come from RA and Dec. See read_contour_file.

    Raises:
        ValueError: The file has no rows with a level, an x and a y position.
        OSError: The file cannot be read.
    """
    levels, x_pts, y_pts, use_sky = _read_contour_rows(path, wcs)

    # The row numbers where groups and lines start. genfromtxt skips empty and comment lines.
    starts, labels, row_count = [0], [[]], 0
    breaks, marked = set(), False
    with open(path, encoding='utf-8', errors='replace') as f:
        for line in f:
            if line.startswith(("# Image:", "# Map:", "# Level unit:")):
                if row_count > starts[-1]:
                    starts.append(row_count)
                    labels.append([])
                labels[-1].append(line.rstrip("\r\n"))
            elif line.rstrip() == _CONTOUR_BREAK_NOTE:
                marked = True
            elif not line.strip():
                breaks.add(row_count)
            elif line.split('#', 1)[0].strip():
                row_count += 1

    groups = []
    for source_lines, first, last in zip(labels, starts, starts[1:] + [len(levels)]):
        part = levels[first:last]
        if part.size == 0:
            continue
        # A NaN level (no number in the file) is equal to the NaN level next to it.
        same_level = (part[1:] == part[:-1]) | (np.isnan(part[1:]) & np.isnan(part[:-1]))
        if marked:
            new_line = np.array([row in breaks for row in range(first + 1, last)], dtype=bool)
        else:
            new_line = np.hypot(np.diff(x_pts[first:last]), np.diff(y_pts[first:last])) > 5.0
        bounds = first + np.concatenate(([0], np.where(~same_level | new_line)[0] + 1, [len(part)]))
        segments = [(float(levels[start]), np.column_stack((x_pts[start:stop], y_pts[start:stop])))
                    for start, stop in zip(bounds[:-1], bounds[1:])]
        groups.append((source_lines, segments))
    return groups, use_sky
