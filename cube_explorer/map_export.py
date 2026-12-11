"""
Write maps to FITS files, with no GUI.
The Gaussian map, the Flux Map and the rotational-diagram line maps each have a Save or Export
button in the GUI. The functions here write the same files with the same header keywords.
"""

import io
import os
import zipfile

import astropy.units as u
import numpy as np

from .fits_export import (_LINE_KEYWORDS, _ascii_safe, build_2d_export_header, build_line_map_header, set_instrument_keywords,
                          write_fits_product)
from .convolve_reproject import map_description
from .gaussian_fitter import fit_status_map, gaussian_map_velocity
from .line_catalog import fetch_hitran_data, match_nearest_hitran_line
from .unit_converter import CGS_FLUX_NAME, gaussian_map_unit_labels

# parameter -> (name in the GUI list, key in the maps dict, file name part)
GAUSSIAN_MAP_PARAMETERS = {
    "area": ("Area (AUC)", "area", "area_map"),
    "area_error": ("Area Error", "area_error", "area_error_map"),
    "amplitude": ("Amplitude", "amplitude", "amplitude_map"),
    "continuum": ("Continuum", "continuum", "continuum_map"),
    "center": ("Center", "center", "center_map"),
    "velocity": ("Velocity", None, "velocity_map"),
    "sigma": ("Sigma", "sigma", "sigma_map"),
    "fwhm": ("FWHM", "fwhm", "fwhm_map"),
    "chi2": ("chi2 (fit quality)", "chi2", "chi2_map"),
    "fit_status": ("Fit Status", None, "fit_status"),
    "success_mask": ("Success Mask", "is_detection", "success_mask"),
}

# The unit text of the maps that have no unit of a flux or a wavelength
_FIXED_UNITS = {
    "velocity": "km/s",
    "chi2": "dimensionless",
    "fit_status": "0=no data, 1=upper limit, 2=detection",
    "success_mask": "1=yes, 0=no",
}


def _gaussian_map_data(maps, parameter):
    """
    Give the 2D array of one Gaussian map parameter, except the Velocity map (gaussian_map_velocity builds that).
    Fit Status and Success Mask are turned into numbers.

    Args:
        maps (dict): Result of fit_gaussian_map()
        parameter (str): A key of GAUSSIAN_MAP_PARAMETERS

    Returns:
        data (numpy.ndarray): The 2D array
    """
    if parameter == "fit_status":
        return fit_status_map(maps)
    if parameter == "success_mask":
        return np.asarray(maps["is_detection"]).astype(float)
    return maps[GAUSSIAN_MAP_PARAMETERS[parameter][1]]


def _gaussian_map_unit(cube_data, parameter, lam_min, lam_max):
    """
    Give the unit text that the GUI writes in BUNIT for one Gaussian map parameter.

    Args:
        cube_data (CubeData): Loaded cube that the map was fitted on
        parameter (str): A key of GAUSSIAN_MAP_PARAMETERS
        lam_min (float): Start of the fit window, in the wavelength unit of the cube
        lam_max (float): End of the fit window, in the wavelength unit of the cube

    Returns:
        unit (str): The unit text, with only ASCII characters
    """
    if parameter in _FIXED_UNITS:
        return _FIXED_UNITS[parameter]
    flux_unit = getattr(cube_data, "flux_unit", "") or "unknown unit"
    labels = gaussian_map_unit_labels(flux_unit, cube_data.wave_unit, header=cube_data.header,
                                      wavelength=(lam_min + lam_max) / 2.0)
    if parameter in ("area", "area_error"):
        return _ascii_safe(labels["area"])
    if parameter in ("amplitude", "continuum"):
        return _ascii_safe(flux_unit)
    return _ascii_safe(labels["wave"])


def save_gaussian_map(cube_data, maps, parameter, out_path, lam_min, lam_max, peak_wavelength=None,
                      rest_wavelength=None, rest_label=None, systemic_velocity=0.0, species=None):
    """
    Save one parameter of a Gaussian map to a FITS file.
    This is the file that the Export button of the Gaussian map window writes.
    The header has the fit window, the unit, and the keywords that each parameter needs.

    Args:
        cube_data (CubeData): Loaded cube that the map was fitted on
        maps (dict): Result of fit_gaussian_map()
        parameter (str): One of "area", "area_error", "amplitude", "continuum", "center",
            "velocity", "sigma", "fwhm", "chi2", "fit_status", "success_mask"
        out_path (str): Path of the FITS file to write
        lam_min (float): Start of the fit window, in the wavelength unit of the cube
        lam_max (float): End of the fit window, in the wavelength unit of the cube
        peak_wavelength (float): Wavelength of the line peak. None uses the middle of the window.
        rest_wavelength (float): Rest wavelength in um (vacuum). The Velocity map needs it.
        rest_label (str): Short text that names the rest line, for the header. None writes the wavelength.
        systemic_velocity (float): Systemic velocity in km/s that the Velocity map is relative to
        species (str): Species of the line, for example "H2". For the Area map only. It adds the HITRAN
            constants of the nearest line to the header, so the rotational diagram can read the map.

    Returns:
        None

    Raises:
        ValueError: if the parameter is not known, or the Velocity map cannot be made (no rest wavelength, the
            header does not say air or vacuum, or the map was fitted on a shifted spectrum)
        OSError: if the file cannot be written
    """
    if parameter not in GAUSSIAN_MAP_PARAMETERS:
        raise ValueError(f"Unknown parameter '{parameter}'. Use one of: {', '.join(GAUSSIAN_MAP_PARAMETERS)}.")
    param_name = GAUSSIAN_MAP_PARAMETERS[parameter][0]
    if parameter == "velocity":
        if rest_wavelength is None:
            raise ValueError("The Velocity map needs rest_wavelength, in um (vacuum).")
        data, rest, medium = gaussian_map_velocity(maps, rest_wavelength, cube_data.wave_unit, cube_data.header,
                                                   systemic_velocity)
    else:
        data = _gaussian_map_data(maps, parameter)
    lam_min, lam_max = min(lam_min, lam_max), max(lam_min, lam_max)
    bunit = _gaussian_map_unit(cube_data, parameter, lam_min, lam_max)

    source_header = cube_data.header
    object_label = (source_header.get("OBJECT", "Unknown") if source_header is not None else "Unknown") \
        + f" ({param_name})"
    line_wave = peak_wavelength if peak_wavelength is not None else (lam_min + lam_max) / 2.0
    extra = {
        "BUNIT": bunit,
        "OBJECT": object_label,
        "PARAM": param_name,
        "LAMMIN": (lam_min, "Minimum wavelength of fit"),
        "LAMMAX": (lam_max, "Maximum wavelength of fit"),
        "NSUCC": (int(np.sum(maps["is_detection"])), "Number of successful fits"),
        "NTOTAL": (int(np.asarray(maps["is_detection"]).size), "Total number of pixels"),
    }
    if parameter == "continuum":
        extra["CONTMETH"] = "Mean of the baseline over the fit window"
    if parameter == "velocity":
        label = rest_label if rest_label is not None else f"{rest_wavelength:.6f} um vacuum"
        extra["VREFWAV"] = (rest, "Rest wavelength that sets zero velocity")
        extra["VREFUNIT"] = (_ascii_safe(str(cube_data.wave_unit)), "Unit of VREFWAV")
        extra["VREFMED"] = (medium, "Medium of VREFWAV: air or vacuum")
        extra["VREFLINE"] = (_ascii_safe(label)[:68], "Rest line")
        extra["VSYS"] = (float(systemic_velocity), "Systemic velocity removed from map (km/s)")

    is_area = parameter == "area"
    species_text = species.strip().upper() if (is_area and species) else ""
    if species_text:
        try:
            hitran_lines, _meta = fetch_hitran_data(
                line_wave - 0.01, line_wave + 0.01, molecule=species_text, isotopologue=1)
        except Exception:
            hitran_lines = []
        best_match = match_nearest_hitran_line(hitran_lines, line_wave)
        if best_match:
            extra["A_UL"] = (best_match.get("a_coeff", 0.0), "Einstein A coefficient (1/s)")
            extra["E_UPPER"] = (best_match.get("e_upper", 0.0), "Upper state energy (K)")
            extra["G_U"] = (best_match.get("Gp", 1.0), "Upper state statistical weight")
            extra["TRANSITN"] = best_match.get("transition", "User Data")
            if best_match.get("j_lower") is not None:
                extra["JLOWER"] = int(best_match["j_lower"])
            if best_match.get("branch"):
                extra["BRANCH"] = best_match["branch"]

    # The fit of the summed spectrum is a point fit. The rotational diagram can show it.
    global_fit = maps.get("global_fit") if is_area else None
    if global_fit:
        for key, name, comment in (
                ("area", "GFITAREA", "Global fit area (flux)"),
                ("area_error", "GFITAERR", "Global fit area error"),
                ("r_squared", "GFITR2", "Global fit R-squared"),
                ("amplitude", "GFITAMP", "Global fit amplitude"),
                ("center", "GFITCTR", "Global fit center (um)"),
                ("sigma", "GFITSIG", "Global fit sigma (um)")):
            if global_fit.get(key) is not None:
                extra[name] = (float(global_fit[key]), comment)

    err_map = maps.get("area_error") if is_area else None
    out_header, extensions = build_line_map_header(
        source_header, data.shape, wavelength=line_wave,
        molecule=species_text if species_text else None,
        flux_map=data if is_area else None, error_map=err_map,
        src_filename=(getattr(cube_data, "filename", None) or "UNKNOWN") if is_area else None,
        fit_method="Single-Gaussian fit" if is_area else None, extra=extra,
    )
    if global_fit and global_fit.get("x_data") is not None:
        extensions = list(extensions) + [
            ("SPECX", np.asarray(global_fit["x_data"], dtype=np.float32), None),
            ("SPECY", np.asarray(global_fit["y_data"], dtype=np.float32), None),
            ("SPECBASE", np.asarray(global_fit["baseline"], dtype=np.float32), None),
        ]
    set_instrument_keywords(out_header, cube_data.instrument)
    out_header["COMMENT"] = f"{param_name}: {bunit}"
    out_header["COMMENT"] = f"Gaussian fit parameter: {param_name}"
    write_fits_product(out_path, data, out_header, extensions=extensions or None)


def save_gaussian_maps(cube_data, maps, out_dir, lam_min, lam_max, parameters=None, peak_wavelength=None,
                       rest_wavelength=None, rest_label=None, systemic_velocity=0.0, species=None,
                       base_name=None):
    """
    Save several parameters of a Gaussian map, one FITS file for each.
    The file names are the ones that the Export button suggests: <cube name>_gaussian_<parameter>.fits.
    The Velocity map is left out when there is no rest_wavelength, unless you ask for it by name.

    Args:
        cube_data (CubeData): Loaded cube that the map was fitted on
        maps (dict): Result of fit_gaussian_map()
        out_dir (str): Folder for the files. It is made if it does not exist.
        lam_min (float): Start of the fit window, in the wavelength unit of the cube
        lam_max (float): End of the fit window, in the wavelength unit of the cube
        parameters (list): Parameter names, see save_gaussian_map. None writes all of them.
        peak_wavelength (float): Wavelength of the line peak. None uses the middle of the window.
        rest_wavelength (float): Rest wavelength in um (vacuum), for the Velocity map
        rest_label (str): Short text that names the rest line, for the header
        systemic_velocity (float): Systemic velocity in km/s that the Velocity map is relative to
        species (str): Species of the line, for the Area map. See save_gaussian_map.
        base_name (str): First part of each file name. None uses the name of the cube file.

    Returns:
        paths (list): The paths of the files that were written

    Raises:
        ValueError: if a parameter is not known, or you ask for the Velocity map without rest_wavelength
        OSError: if a file cannot be written
    """
    if parameters is None:
        parameters = [p for p in GAUSSIAN_MAP_PARAMETERS if p != "velocity" or rest_wavelength is not None]
    if base_name is None:
        filename = getattr(cube_data, "filename", None)
        base_name = os.path.splitext(os.path.basename(filename))[0] if filename else "gaussian"
    os.makedirs(out_dir, exist_ok=True)
    paths = []
    for parameter in parameters:
        if parameter not in GAUSSIAN_MAP_PARAMETERS:
            raise ValueError(f"Unknown parameter '{parameter}'. Use one of: {', '.join(GAUSSIAN_MAP_PARAMETERS)}.")
        path = os.path.join(out_dir, f"{base_name}_gaussian_{GAUSSIAN_MAP_PARAMETERS[parameter][2]}.fits")
        save_gaussian_map(cube_data, maps, parameter, path, lam_min, lam_max, peak_wavelength=peak_wavelength,
                          rest_wavelength=rest_wavelength, rest_label=rest_label,
                          systemic_velocity=systemic_velocity, species=species)
        paths.append(path)
    return paths


def save_flux_map(result, out_path, species=None, cube_data=None):
    """
    Save a Flux Map result to a FITS file.
    This is the file that the Export button of the Flux Map window writes.
    The first image is the flux map. The extensions hold the detection counts and the contaminating lines.

    Args:
        result (dict): Result of create_flux_map()
        out_path (str): Path of the FITS file to write
        species (str): Species of the target lines, for example "CO". None writes "Target".
        cube_data (CubeData): Loaded cube. It gives the instrument name when the header has none.

    Returns:
        None

    Raises:
        OSError: if the file cannot be written
    """
    flux_map = np.asarray(result["flux_map"])
    header = result.get("header")
    shape = flux_map.shape
    species_label = species.strip() if species and species.strip() else "Target"

    flux_unit = result.get("flux_unit")
    if flux_unit:
        unit_str = flux_unit
    else:
        bunit = header.get("BUNIT") if header else None
        if bunit:
            try:
                bunit = str(u.Unit(bunit))
            except (ValueError, TypeError):
                pass
            unit_str = f"{bunit} um"
        else:
            # The unit is not known. It is flagged as UNKNOWN, as the extractor does, and not guessed.
            unit_str = "UNKNOWN"

    primary_extra = {
        "DESC": f"{species_label} rovibrational flux: Integrated area under target line gaussians",
    }
    wave_range = result.get("wave_range")
    if wave_range:
        primary_extra["WAVEMIN"] = (wave_range[0], "Min wavelength used (um)")
        primary_extra["WAVEMAX"] = (wave_range[1], "Max wavelength used (um)")
    primary_header, _ = build_line_map_header(
        header, shape, molecule=species_label, extra={**primary_extra, "BUNIT": unit_str})
    if "INSTRUME" not in primary_header and cube_data is not None and getattr(cube_data, "instrument", None):
        primary_header["INSTRUME"] = cube_data.instrument

    extensions = [(
        "DETECTION", np.asarray(result["detection_map"]).astype(np.int32),
        build_2d_export_header(header, shape, extra={
            "BUNIT": "count", "DESC": "Number of target lines detected per pixel"}),
    )]
    if result.get("contam_flux_map") is not None:
        extensions.append((
            "CONTAM_FLUX", np.asarray(result["contam_flux_map"]).astype(np.float32),
            build_2d_export_header(header, shape, extra={
                "BUNIT": unit_str,
                "DESC": "Contaminating-line flux: integrated area under non-target line gaussians"}),
        ))
    if result.get("contam_detection_map") is not None:
        extensions.append((
            "CONTAM_DETECTION", np.asarray(result["contam_detection_map"]).astype(np.int32),
            build_2d_export_header(header, shape, extra={
                "BUNIT": "count", "DESC": "Number of contaminating lines detected per pixel"}),
        ))
    write_fits_product(out_path, flux_map.astype(np.float32), primary_header,
                       extensions=extensions, output_verify="warn")


def _line_map_groups(result, molecule):
    """
    Collect the per-line flux maps of a rotational-diagram result, as the Save Maps button collects them.
    A result can hold the original maps (each line on its own grid), the convolved maps (all lines on
    one common grid), or both.

    Args:
        result (dict): Result of calculate_maps, convolve_maps,
            or run_map
        molecule (str): Species name for the file names and headers. None uses result["molecule"], or "H2".

    Returns:
        groups (list): (folder, tag, entries) tuples. Each entry is a dict with wavelength, flux_map,
            flux_error_map, header, identity_header, source_filename and molecule.
    """
    molecule = molecule or result.get("molecule", "H2")
    kept_lines = result.get("kept_lines") or []
    groups = []

    original_maps = result.get("original_flux_maps")
    single_cube = original_maps is None and result.get("line_flux_maps") and result.get("dst_wcs") is None
    if single_cube:
        original_maps = result["line_flux_maps"]
    if kept_lines and original_maps:
        wcses = result.get("original_wcs")
        err_maps = (result.get("original_flux_error_maps") if not single_cube
                    else result.get("line_flux_error_maps")) or []
        entries = []
        for i, line in enumerate(kept_lines):
            if wcses is not None:
                header = wcses[i].to_header() if wcses[i] is not None else None
                identity_header = result.get("original_headers")[i] if result.get("original_headers") else None
                source_filename = result.get("cube_filenames")[i] if result.get("cube_filenames") else None
            else:
                header = result.get("header")
                identity_header = header
                source_filename = result.get("cube_filename")
            entries.append({"wavelength": line["wavelength"], "flux_map": original_maps[i],
                            "flux_error_map": err_maps[i] if i < len(err_maps) else None,
                            "header": header, "identity_header": identity_header,
                            "source_filename": source_filename, "molecule": molecule})
        groups.append(("Flux Maps", "flux", entries))

    convolved_maps = result.get("line_flux_maps")
    dst_wcs = result.get("dst_wcs")
    if kept_lines and convolved_maps and dst_wcs is not None:
        err_maps = result.get("line_flux_error_maps") or []
        # No cube owns the common grid, so the cube with the coarsest pixels gives the identity keywords.
        identity_header, identity_filename = None, None
        if result.get("original_headers") and result.get("original_pix_arcsec"):
            worst = int(np.argmax(result["original_pix_arcsec"]))
            identity_header = result["original_headers"][worst]
            if result.get("cube_filenames"):
                identity_filename = result["cube_filenames"][worst]
        source_header = dst_wcs.to_header()
        entries = [{"wavelength": line["wavelength"], "flux_map": convolved_maps[i],
                    "flux_error_map": err_maps[i] if i < len(err_maps) else None,
                    "header": source_header, "identity_header": identity_header,
                    "source_filename": identity_filename, "molecule": molecule}
                   for i, line in enumerate(kept_lines)]
        groups.append(("Convolved Maps", "convolved", entries))
    return groups


def _line_map_fits_bytes(entry):
    """
    Build the FITS file of one line map in memory, with the header of the Save Maps button.

    Args:
        entry (dict): One entry of _line_map_groups

    Returns:
        data (bytes): The raw bytes of the FITS file
    """
    flux_map = entry["flux_map"]
    header, extensions = build_line_map_header(
        entry.get("header"), flux_map.shape, wavelength=entry["wavelength"],
        molecule=entry["molecule"], flux_map=flux_map, error_map=entry.get("flux_error_map"),
        src_filename=entry.get("source_filename") or "UNKNOWN", fit_method="Multi-Gaussian fit",
        identity_header=entry.get("identity_header"),
        extra={"BUNIT": CGS_FLUX_NAME,
               "DESC": f"Flux map: {entry['molecule']} line at {entry['wavelength']:.4f} um"},
    )
    buffer = io.BytesIO()
    write_fits_product(buffer, np.asarray(flux_map, dtype=np.float32), header, extensions=extensions)
    return buffer.getvalue()


def save_image_region(path, image, header, mask=None):
    """
    Save a 2D image to a FITS file, as the Save (disk) button of a 2D viewer panel does. Pixels
    outside a region become NaN.

    Args:
        path (str): Path of the FITS file to write
        image (numpy.ndarray): 2D array of pixel values
        header (astropy.io.fits.Header): Header of the image
        mask (numpy.ndarray): Boolean mask of the region, or None for the whole image

    Returns:
        None

    Raises:
        OSError: if the file cannot be written
    """
    image = np.asarray(image)
    out_dtype = image.dtype if np.issubdtype(image.dtype, np.floating) else np.float32
    out_image = image.astype(out_dtype, copy=True)
    if mask is not None:
        out_image[~mask] = np.nan
    source_desc = map_description(header, True) if header is not None else ""
    desc = f"Slice of {source_desc}" if source_desc else "Slice"
    extra = {"DESC": desc + (" (region only)" if mask is not None else "")}
    for keyword in ("BUNIT",) + _LINE_KEYWORDS:
        if header is not None and keyword in header:
            extra[keyword] = header[keyword]
    write_fits_product(path, out_image, build_2d_export_header(header, out_image.shape, extra=extra))


def _line_map_png_bytes(entry):
    """
    Draw one line map as a PNG, as Save Maps does for a map with the default colormap and scale.

    Args:
        entry (dict): One entry of _line_map_groups

    Returns:
        data (bytes): The raw bytes of the PNG file
    """
    from matplotlib.figure import Figure
    from .visualization import draw_line_flux_map

    figure = Figure(figsize=(7, 5.5))
    draw_line_flux_map(figure, entry["flux_map"], entry["wavelength"], None, None)
    buffer = io.BytesIO()
    figure.savefig(buffer, format="png", dpi=150)
    return buffer.getvalue()


def save_line_maps(result, output_path, molecule=None):
    """
    Save the flux map of every line in a rotational-diagram result.
    This is the Save Maps button of the rotational-diagram window. The original maps go in
    "Flux Maps" and the convolved maps in "Convolved Maps", each with a fits and a png folder.
    Each file is named <species>_<flux or convolved>_<wavelength>um.

    Args:
        result (dict): Result of calculate_maps (original maps), convolve_maps
            (convolved maps), or run_map (both)
        output_path (str): A folder, or a path that ends in .zip to write one zip file.
            The folder is made if it does not exist.
        molecule (str): Species name for the file names and headers. None uses the one in the result, or "H2".

    Returns:
        counts (dict): {"Flux Maps": number of original maps written, "Convolved Maps": number of
            convolved maps written}. A group that the result does not have is not in the dict.

    Raises:
        ValueError: if the result has no line maps
        OSError: if a file cannot be written
    """
    groups = _line_map_groups(result, molecule)
    if not groups:
        raise ValueError("The result has no per-line flux maps to save.")
    use_zip = str(output_path).lower().endswith(".zip")
    counts = {}
    archive = zipfile.ZipFile(output_path, "w", zipfile.ZIP_DEFLATED) if use_zip else None
    try:
        for folder, tag, entries in groups:
            for entry in sorted(entries, key=lambda e: e["wavelength"]):
                stem = f"{entry['molecule']}_{tag}_{entry['wavelength']:.4f}um"
                files = ((f"{folder}/fits/{stem}.fits", _line_map_fits_bytes(entry)),
                         (f"{folder}/png/{stem}.png", _line_map_png_bytes(entry)))
                for relative, data in files:
                    if use_zip:
                        archive.writestr(relative, data)
                    else:
                        path = os.path.join(output_path, *relative.split("/"))
                        os.makedirs(os.path.dirname(path), exist_ok=True)
                        with open(path, "wb") as f:
                            f.write(data)
            counts[folder] = len(entries)
    finally:
        if archive is not None:
            archive.close()
    return counts
