"""
The texts of the results windows: the report of a Gaussian fit, the Run Fit text of a rotational diagram, and the
Show Statistics text of each map window. The windows of the main application show these texts, and the API gives
the same texts. This file has no Qt code.
"""

import numpy as np
from astropy.stats import gaussian_sigma_to_fwhm

from .flux_map_extractor import unreliable_area_error_reason
from .gaussian_fitter import STATUS_DETECTION, STATUS_UPPER_LIMIT
from .rotational_diagram_map import STATUS_OK, STATUS_NO_DATA, STATUS_TOO_FEW_LINES, STATUS_FIT_FAILED
from .unit_converter import cgs_flux_label, clean_flux_unit, clean_wave_unit, column_unit

# What the baseline of a single-line fit was. The report and the saved file show these words.
BASELINE_FITTED = "fitted continuum"
BASELINE_STRAIGHT = "straight line between the window edges"


def gaussian_fit_report(result, wave_unit, flux_unit, markers, baseline_source):
    """Build the text of the single-line Gaussian Fit Results window: the markers that were given, the fitted
    parameters, the integrated quantities, the baseline and the fit quality.

    Args:
        result (GaussianFitResult): The fit.
        wave_unit (str): Wavelength unit of the spectrum, for example 'um'.
        flux_unit (str): Flux unit of the spectrum, for example 'Jy'.
        markers (dict): The wavelengths that were given, with the keys 'fit_left', 'peak', 'fit_right',
            'noise_left' and 'noise_right'. A marker that was not given is None or not in the dict.
        baseline_source (str): What the baseline of the fit was, for example 'fitted continuum'.

    Returns:
        text (str): The report, with line breaks.
    """
    wave_unit = clean_wave_unit(wave_unit)
    flux_unit = clean_flux_unit(flux_unit)

    axis_name = "Velocity" if "km/s" in wave_unit or "m/s" in wave_unit else ("Wavelength" if wave_unit in ["Å", "µm", "nm"] else "Spectral axis")

    # The fitter knows whether the CGS conversion actually ran, so take the
    # unit from the result rather than deriving it from the cube's units.
    area_unit = result.area_unit or f"{flux_unit}·{wave_unit}"

    slope_unit = f"{flux_unit}/{wave_unit}" if wave_unit not in flux_unit else flux_unit

    # Echo back the boundaries the user clicked so the fitted values can be
    # compared against what was actually asked for.
    def _fmt_input(val):
        """Format a boundary value with its wave unit, or 'not set'.

        Args:
            val (float): Boundary value, or None.

        Returns:
            text (str): Formatted value string.
        """
        return f"{val:.6f} {wave_unit}" if val is not None else "not set"

    left_x = markers.get('fit_left')
    peak_x = markers.get('peak')
    right_x = markers.get('fit_right')
    noise_left_x = markers.get('noise_left')
    noise_right_x = markers.get('noise_right')

    # Noise is always optional and never feeds the fit itself -- only the
    # normalized-residual display below -- so just report the point count.
    n_points = len(result.x_data)
    if noise_left_x is not None and noise_right_x is not None:
        noise_text = (f"{_fmt_input(min(noise_left_x, noise_right_x))} - "
                      f"{_fmt_input(max(noise_left_x, noise_right_x))} "
                      f"({n_points} points in fit window)")
    else:
        noise_text = f"not set ({n_points} points in fit window)"

    user_input_text = f"""USER INPUT:
  Fit Left:              {_fmt_input(left_x)}
  Peak:                  {_fmt_input(peak_x)}
  Fit Right:             {_fmt_input(right_x)}
  Noise region:          {noise_text}"""

    equivalent_width = result.equivalent_width
    if np.isfinite(equivalent_width):
        width_text = f"{equivalent_width:.4e} {wave_unit}"
    elif result.success:
        width_text = "not defined (the baseline is not above 0)"
    else:
        width_text = "not defined (the fit failed)"

    return f"""GAUSSIAN FIT RESULTS
{'='*60}
{user_input_text}

FITTED PARAMETERS:
  Center ({axis_name}):  {result.center:.6f} {wave_unit}
  Amplitude:             {result.amplitude:.4e} {flux_unit}
  Sigma (σ):             {result.sigma:.6g} {wave_unit}
  FWHM:                  {result.fwhm:.6g} {wave_unit}

INTEGRATED QUANTITIES:
  Gaussian Area:         {result.area:.4e} {area_unit}
  Equivalent Width:      {width_text}

BASELINE:
  Source:                {baseline_source}
  Slope:                 {result.baseline_slope:.4e} {slope_unit}
  Left endpoint:         {result.baseline_intercept:.4e} {flux_unit}

FIT QUALITY:
  R² (coefficient):      {result.r_squared:.4f}
  Data points:           {len(result.x_data)}

STATUS: {result.message}
{'='*60}"""


def multi_gaussian_fit_report(fit_results, contam_results, wave_unit, flux_unit, velocity_shift_kms=None,
                              failed_results=None, contam_loaded=False):
    """Build the text of the Multi-Gaussian Fit Results window: the lines that could not be fit, each fitted line
    (a contaminating line too) with its numbers, and the totals.

    Args:
        fit_results (list): {'line', 'result'} dicts for the lines that were fit.
        contam_results (list): {'line', 'result'} dicts for the contaminating lines that were fit, or None.
        wave_unit (str): Wavelength unit of the spectrum, for example 'um'.
        flux_unit (str): Flux unit of the spectrum, for example 'Jy'.
        velocity_shift_kms (float): Applied velocity shift in km/s, or None.
        failed_results (list): {'line', 'result'} dicts for the lines that could not be fit, or None.
        contam_loaded (bool): True if a contaminating-line catalog was used. The note about lines with a low R²
            is shown only if it was not.

    Returns:
        text (str): The report, with line breaks.
    """
    wave_unit = clean_wave_unit(wave_unit)
    flux_unit = clean_flux_unit(flux_unit)
    fallback_area_unit = f"{flux_unit}·{wave_unit}"
    failed_results = failed_results or []

    header_line = f"Successfully fitted {len(fit_results)} lines"
    if failed_results:
        header_line += f" ({len(failed_results)} requested line(s) could not be fit -- see below)"
    results_text = f"MULTI-GAUSSIAN FIT RESULTS\n{'='*70}\n{header_line}\n"
    if velocity_shift_kms is not None:
        results_text += (f"Applied a {velocity_shift_kms:+.2f} km/s wavelength shift to every line's "
                          f"fixed center (estimated from these lines' own peaks) -- "
                          f"'Center (λ)' below reflects this, 'Line λ (catalog)' does not.\n")

    if failed_results:
        results_text += f"\nSKIPPED / FAILED LINES:\n{'='*70}\n"
        for idx, fail_info in enumerate(failed_results, 1):
            result, line = fail_info['result'], fail_info['line']
            wl = line.get('lambda_micron', line.get('wavelength'))
            wl_text = f"{wl:.6f} {wave_unit}" if wl is not None else "N/A"
            results_text += f"{idx}. {line.get('species', 'Unknown')} @ {wl_text}: {result.message}\n"

    results_text += f"\nFITTED LINES (target and contaminant, by wavelength):\n{'='*70}\n"

    # Interleaved by wavelength so the listing matches spectrum order;
    # Line N / Contam N number within their own kind, not globally.
    merged_entries = (
        [('line', idx, fit_info) for idx, fit_info in enumerate(fit_results, 1)]
        + [('contam', idx, contam_info) for idx, contam_info in enumerate(contam_results or [], 1)]
    )
    merged_entries.sort(key=lambda e: e[2]['result'].center)

    for kind, idx, info in merged_entries:
        result, line = info['result'], info['line']
        area_err_text = f" ± {result.area_error:.4e}" if result.area_error is not None else ""
        reason = unreliable_area_error_reason(result)
        if reason == 'bound':
            reliability_tag = "  [FLAG: sigma pinned at fit bound]"
        elif reason == 'blend':
            reliability_tag = "  [FLAG: error exceeds area]"
        else:
            reliability_tag = ""

        if kind == 'contam':
            results_text += (
                f"Contam {idx}: {line.get('species', 'Contaminant')} (not one of the "
                f"{len(fit_results)} target lines; shown in grey on the plot)\n"
                f"  Center (λ):            {result.center:.6f} {wave_unit}\n"
                f"  Amplitude:             {result.amplitude:.4e} {flux_unit}\n"
                f"  Integrated Area:       {result.area:.4e}{area_err_text} "
                f"{result.area_unit or fallback_area_unit}{reliability_tag}\n"
                f"  {'─'*60}\n"
            )
            continue

        # Catalog identification -- present for HITRAN-sourced lines, absent for
        # custom .lst catalogs, so each is only shown when the line dict has it.
        catalog_wave = line.get('lambda_micron', line.get('wavelength'))
        catalog_wave_text = f"{catalog_wave:.6f} {wave_unit}" if catalog_wave is not None else "N/A"
        transition_text = line.get('transition') or "N/A"
        a_coeff = line.get('a_coeff')
        a_coeff_text = f"{a_coeff:.4e} s⁻¹" if a_coeff is not None else "N/A"
        e_upper = line.get('e_upper')
        e_upper_text = f"{e_upper:.2f} K" if e_upper is not None else "N/A"

        results_text += f"""Line {idx}: {line.get('species', 'Unknown')}
  Line λ (catalog):      {catalog_wave_text}
  Transition:            {transition_text}
  A coeff:               {a_coeff_text}
  E_upper:               {e_upper_text}
  Center (λ):            {result.center:.6f} {wave_unit}
  Amplitude:             {result.amplitude:.4e} {flux_unit}
  Sigma (σ):             {result.sigma:.6g} {wave_unit}
  FWHM:                  {result.fwhm:.6g} {wave_unit}
  Integrated Area:       {result.area:.4e}{area_err_text} {result.area_unit or fallback_area_unit}{reliability_tag}
  R²:                    {result.r_squared:.4f}\n  {'─'*60}\n"""

    def _sum_area(results_list):
        """Sum area across results only if they share one area_unit;
        refuses to sum mismatched units rather than guessing.

        Args:
            results_list (list): {'line', 'result'} dicts to sum.

        Returns:
            result (tuple): (total, unit_text) if all results share a
                unit; (None, note) explaining why not, otherwise.
        """
        if not results_list:
            return 0.0, fallback_area_unit
        units = {r['result'].area_unit or fallback_area_unit for r in results_list}
        if len(units) == 1:
            return sum(r['result'].area for r in results_list), units.pop()
        return None, f"cannot sum -- mixed units across lines ({', '.join(sorted(units))})"

    total_flux, total_flux_unit = _sum_area(fit_results)
    r2_values = [fit_info['result'].r_squared for fit_info in fit_results]
    mean_r2 = np.mean(r2_values) if r2_values else float('nan')
    n_good = sum(1 for r2 in r2_values if r2 >= 0.5)

    # Quadrature sum over reliable lines' area_error only; an unreliable
    # line's area still counts in total_flux, just not its error.
    reliable_fits = [fit_info for fit_info in fit_results if unreliable_area_error_reason(fit_info['result']) is None]
    area_errors = [fit_info['result'].area_error for fit_info in reliable_fits]
    total_flux_error = (float(np.sqrt(sum(e ** 2 for e in area_errors)))
                         if total_flux is not None and area_errors and all(e is not None for e in area_errors)
                         else None)

    results_text += f"\nOVERALL:\n  Total lines fitted:    {len(fit_results)}\n"
    if total_flux is not None:
        err_text = f" ± {total_flux_error:.4e}" if total_flux_error is not None else ""
        results_text += f"  Total Integrated Flux: {total_flux:.4e}{err_text} {total_flux_unit}\n"
    else:
        results_text += f"  Total Integrated Flux: {total_flux_unit}\n"
    results_text += f"  Mean R²:               {mean_r2:.4f}\n"
    results_text += f"  Lines with R² >= 0.5:  {n_good}/{len(fit_results)}\n"

    if contam_results:
        total_contam_flux, total_contam_flux_unit = _sum_area(contam_results)
        if total_contam_flux is not None:
            results_text += f"  Total Contaminant Flux: {total_contam_flux:.4e} {total_contam_flux_unit}\n"
        else:
            results_text += f"  Total Contaminant Flux: {total_contam_flux_unit}\n"

    poor_fits = [fit_info for fit_info in fit_results if fit_info['result'].r_squared < 0.5]
    if poor_fits and not contam_loaded:
        results_text += (
            f"\nNOTE: {len(poor_fits)} line(s) have R² < 0.5. If any of these overlap a "
            f"real feature from another species (not in this line list), it has no "
            f"template of its own and can distort nearby lines' amplitudes. Load one via "
            f"the \"Contam. Lines\" button, then run Multi-Gaussian Fit again.\n"
        )
    return results_text


# ---------------- Rotational diagram: the Run Fit text, the text of a region and of a pixel ----------------

def input_lines(r_au, dist_pc, per_pixel=False):
    """
    The emitting radius and distance lines of a results text, the Run Fit wording.
    A fit of one pixel divides by the area of that pixel, so it names the pixel and not a radius.

    Args:
        r_au (float): Emitting radius in au, or None if the user left it empty
        dist_pc (float): Distance in pc
        per_pixel (bool): True for the fit of one pixel of a map

    Returns:
        lines (str): "Emitting radius = ... au" or "Emitting area = one pixel", and "Distance = ... pc", one per line
    """
    if per_pixel and r_au is not None:
        emitting = "Emitting area = one pixel"
    else:
        emitting = f"Emitting radius = {'not set' if r_au is None else f'{r_au:g} au'}"
    return f"{emitting}{chr(10)}Distance = {dist_pc:g} pc{chr(10)}"


def _opr_line(results):
    """
    One text line describing the OPR the fit used, the Run Fit wording.

    Args:
        results (dict): A rotational_diagram result dict

    Returns:
        line (str): "OPR = 3.00 (fixed)", "OPR = ... (fitted)", or "" for non-H2
    """
    if "OPR" not in results:
        return ""
    if "OPR_err" in results:
        return f"OPR = {results['OPR']:.3f} ± {results['OPR_err']:.3f} (fitted)\n"
    return f"OPR = {results['OPR']:.2f} (fixed)\n"


def _fit_block(results, r_au, dist_pc, per_pixel=False):
    """
    The "--- 1T FIT ---" or "--- 2T FIT ---" block, formatted like Run Fit's
    show_results -- whichever of '1T'/'2T' is present in `results`.

    Args:
        results (dict): A rotational_diagram result dict with a '1T' or '2T' entry
        r_au (float): Emitting radius in au, or None
        dist_pc (float): Distance in pc
        per_pixel (bool): True for the fit of one pixel of a map

    Returns:
        text (str): The radius, distance and OPR lines plus the fit's temperature(s) and column density(s)
    """
    unit = column_unit(r_au)
    text = input_lines(r_au, dist_pc, per_pixel) + _opr_line(results)
    if "1T" in results:
        r1 = results["1T"]
        text += (
            "\n--- 1T FIT ---\n"
            + f"T = {r1['T']:.1f} ± {r1['dT']:.1f} K\n"
            + f"Ncol = {r1['Ncol']:.2e} ± {r1['dNcol']:.2e} {unit}\n"
        )
    if "2T" in results:
        r2 = results["2T"]
        text += (
            "\n--- 2T FIT ---\n"
            + f"T1 = {r2['T1']:.1f} ± {r2.get('dT1', float('nan')):.1f} K\n"
            + f"T2 = {r2['T2']:.1f} ± {r2.get('dT2', float('nan')):.1f} K\n"
            + f"Ncol1 = {r2['Ncol1']:.2e} ± {r2.get('dNcol1', float('nan')):.2e} {unit}\n"
            + f"Ncol2 = {r2['Ncol2']:.2e} ± {r2.get('dNcol2', float('nan')):.2e} {unit}\n"
        )
    return text


def region_result_text(region, r_au, dist_pc):
    """
    Run-Fit-style block for the whole-cube summed spectrum.

    Args:
        region (dict): The 'region_fit' entry of a map result, or None
        r_au (float): Emitting radius in au, or None
        dist_pc (float): Distance in pc

    Returns:
        text (str): The header, 1T block, and spaxel count, or a short note
    """
    bar = "=" * 50
    spectrum_words = {"region": "summed spectrum inside the region",
                      "region on some inputs": "summed spectrum, inside the region for some inputs"}
    spectrum = spectrum_words.get(region.get("region") if region else None, "whole-cube summed spectrum")
    head = (f"{bar}\nROTATIONAL DIAGRAM ANALYSIS RESULTS\n"
            f"({spectrum} -- same as Run Fit)\n{bar}\n\n")
    if not region or region.get("status") != STATUS_OK:
        reason = region.get("reason", "no data") if region else "not available"
        return head + f"No region fit: {reason}\n{bar}\n"
    tail = f"\nSpaxels summed: {region.get('n_pixels', 0)}"
    if region.get("n_cubes"):
        tail += f" (across {region['n_cubes']} cubes)"
    return head + _fit_block(region["results"], r_au, dist_pc) + tail + f"\n{bar}\n"


def pixel_result_text(x, y, out, r_au, dist_pc):
    """
    Format one pixel's fit like the Run Fit results panel.

    Args:
        x (int): Spatial x index
        y (int): Spatial y index
        out (dict): fit_map_pixel output
        r_au (float): Emitting radius in au, or None
        dist_pc (float): Distance in pc

    Returns:
        text (str): Multi-line summary
    """
    bar = "=" * 50
    head = f"{bar}\nROTATIONAL DIAGRAM ANALYSIS RESULTS -- PIXEL ({x}, {y})\n{bar}\n\n"
    if out.get("status") != STATUS_OK:
        return head + f"No fit: {out.get('reason', 'n/a')}\nLines used: {out.get('n_lines', 0)}\n{bar}\n"
    return head + _fit_block(out["results"], r_au, dist_pc, per_pixel=True) + f"\nLines used: {out['n_lines']}\n{bar}\n"


def region_note(used_lines):
    """Say which region the fluxes of a Run Fit came from. Only a flux that Calculate Fluxes measured
    depends on a region. A flux that was typed or imported does not, so it is not named.

    Args:
        used_lines (list): One (calculated, region) tuple for each line in the fit. calculated is True for a flux
            from Calculate Fluxes. region is the name of the region that this flux used, for example "polygon",
            or "whole cube".

    Returns:
        note (str): For example "polygon", or "whole cube". It adds " (calculated lines only)" when some
            lines have a flux that was not calculated. None if no line has a calculated flux.
    """
    calculated = [region for is_calculated, region in used_lines if is_calculated]
    if not calculated:
        return None
    names = sorted(set(calculated))
    note = names[0] if len(names) == 1 else "different regions"
    if len(calculated) < len(used_lines):
        note += " (calculated lines only)"
    return note


def rotational_diagram_text(results, r_au, dist_pc, region=None):
    """Build the text of the Rotational Diagram Results window that Run Fit opens: the radius and distance, the
    region, the OPR, and the temperature and column density of the 1T and 2T fits.

    Args:
        results (dict): The result of rotational_diagram (or of run_fit).
        r_au (float): Emitting radius in au, or None if there is none.
        dist_pc (float): Distance in pc.
        region (str, optional): The region of the fluxes (see region_note). None shows no region line.

    Returns:
        results_text (str): The text, with line breaks.
    """
    results_text = "\n" + "="*50 + "\n"
    results_text += "ROTATIONAL DIAGRAM ANALYSIS RESULTS\n"
    results_text += "="*50 + "\n\n"
    results_text += input_lines(r_au, dist_pc)
    if region:
        results_text += f"Region = {region}\n"
    unit = column_unit(r_au)
    if "OPR" not in results:
        results_text += "\n"

    if "OPR" in results:
        if "OPR_err" in results:
            results_text += f"Best-fit OPR = {results['OPR']:.3f}\n"
            results_text += (
                f"OPR 1σ error: -{results['OPR_err_neg']:.4f} / "
                f"+{results['OPR_err_pos']:.4f} (symm ≈ {results['OPR_err']:.4f})\n"
            )
            results_text += f"OPR = {results['OPR']:.3f} ± {results['OPR_err']:.3f} (fitted)\n\n"
        else:
            results_text += f"OPR = {results['OPR']:.2f} (fixed)\n\n"

    def _convergence_note(fit_dict):
        """Return the raw PyMC diagnostic numbers (divergences, max r_hat) for
        an upper-limit-barrier fit.

        Args:
            fit_dict (dict): One fit's result dict.

        Returns:
            note (str): Formatted diagnostic line, or '' if not a PyMC fit.
        """
        n_div = fit_dict.get("n_divergences")
        if n_div is None:
            return ""
        return f"[PyMC: {n_div} divergence(s), max r_hat = {fit_dict.get('max_r_hat', float('nan')):.3f}]\n"

    if "1T" in results:
        r1t = results["1T"]
        results_text += "--- 1T FIT ---\n"
        results_text += f"T = {r1t['T']:.1f} ± {r1t['dT']:.1f} K\n"
        results_text += f"Ncol = {r1t['Ncol']:.2e} ± {r1t['dNcol']:.2e} {unit}\n"
        results_text += _convergence_note(r1t)
        results_text += "\n"

    if "2T" in results:
        r2t = results["2T"]
        results_text += "--- 2T FIT ---\n"
        results_text += f"T1 = {r2t['T1']:.1f} ± {r2t.get('dT1', float('nan')):.1f} K\n"
        results_text += f"T2 = {r2t['T2']:.1f} ± {r2t.get('dT2', float('nan')):.1f} K\n"
        results_text += f"N1 = {r2t['Ncol1']:.2e} ± {r2t.get('dNcol1', float('nan')):.2e} {unit}\n"
        results_text += f"N2 = {r2t['Ncol2']:.2e} ± {r2t.get('dNcol2', float('nan')):.2e} {unit}\n"
        results_text += _convergence_note(r2t)

    results_text += "="*50 + "\n"
    return results_text


# ---------------- The Show Statistics texts of the map windows ----------------

def flux_pixel_summary(x, y, species_label, flux_value, flux_unit_label, n_lines):
    """Give the header of the window of a clicked pixel of a flux map.

    Args:
        x (int): Pixel x.
        y (int): Pixel y.
        species_label (str): Species of the target lines.
        flux_value (float): Flux of the pixel in the map.
        flux_unit_label (str): Unit of the flux.
        n_lines (int): Number of lines detected in the pixel.

    Returns:
        tuple: (head, details). The window shows head in bold, then details.
    """
    return (f"Pixel ({x}, {y})",
            f"{species_label} Flux: {flux_value:.4e} {flux_unit_label} | Lines Detected: {n_lines}")


def flux_map_statistics_text(species_label, flux_unit_label, flux_map, detection_map, contam_flux_map=None,
                             contam_detection_map=None):
    """Build the text of the Statistics window of a flux map: the flux, the number of lines detected, and the same
    two for the contaminating lines if the map has them.

    Args:
        species_label (str): Species of the target lines, for example 'CO'.
        flux_unit_label (str): Unit of the flux, as the plots show it.
        flux_map (numpy.ndarray): 2D map of the integrated target-line flux.
        detection_map (numpy.ndarray): 2D map of the number of detected target lines.
        contam_flux_map (numpy.ndarray): 2D map of the contaminating-line flux, or None.
        contam_detection_map (numpy.ndarray): 2D map of the number of detected contaminating lines, or None.

    Returns:
        stats (str): The text, with line breaks.
    """
    stats = f"{species_label.upper()} FLUX MAP STATISTICS\n" + "="*50 + "\n\n"

    # Flux statistics with correct units
    flux_valid = flux_map[~np.isnan(flux_map)]
    if len(flux_valid) > 0:
        stats += f"{species_label.upper()} FLUX ({flux_unit_label}):\n"
        stats += f"  Count: {len(flux_valid):,}\n"
        stats += f"  Sum:   {np.sum(flux_valid):.4e}\n"
        stats += f"  Mean:  {np.mean(flux_valid):.4e}\n"
        stats += f"  Std:   {np.std(flux_valid):.4e}\n"
        stats += f"  Min/Max: {np.min(flux_valid):.4e} / {np.max(flux_valid):.4e}\n\n"

    # Detection statistics (unitless count)
    detection_valid = detection_map[detection_map > 0]
    if len(detection_valid) > 0:
        stats += f"DETECTION COUNT (lines/pixel):\n"
        stats += f"  Pixels with lines: {len(detection_valid):,}\n"
        stats += f"  Sum:   {np.sum(detection_valid):.0f}\n"
        stats += f"  Mean:  {np.mean(detection_valid):.2f}\n"
        stats += f"  Min/Max: {np.min(detection_valid)} / {np.max(detection_valid)}\n\n"

    # Contaminant flux statistics (only if this map has one)
    if contam_flux_map is not None:
        contam_valid = contam_flux_map[~np.isnan(contam_flux_map)]
        if len(contam_valid) > 0:
            stats += f"CONTAM FLUX ({flux_unit_label}):\n"
            stats += f"  Count: {len(contam_valid):,}\n"
            stats += f"  Sum:   {np.sum(contam_valid):.4e}\n"
            stats += f"  Mean:  {np.mean(contam_valid):.4e}\n"
            stats += f"  Std:   {np.std(contam_valid):.4e}\n"
            stats += f"  Min/Max: {np.min(contam_valid):.4e} / {np.max(contam_valid):.4e}\n\n"

    # Contaminant detection-count statistics (only if this map has one)
    if contam_detection_map is not None:
        contam_detection_valid = contam_detection_map[contam_detection_map > 0]
        if len(contam_detection_valid) > 0:
            stats += f"CONTAM DETECTION COUNT (lines/pixel):\n"
            stats += f"  Pixels with contam lines: {len(contam_detection_valid):,}\n"
            stats += f"  Sum:   {np.sum(contam_detection_valid):.0f}\n"
            stats += f"  Mean:  {np.mean(contam_detection_valid):.2f}\n"
            stats += f"  Min/Max: {np.min(contam_detection_valid)} / {np.max(contam_detection_valid)}\n"
    return stats


def gaussian_map_statistics_text(param_name, data, results, units, wave_unit, rest=None, rest_label="",
                                 systemic_velocity=0.0, velocity_reason=None):
    """Build the text of the Statistics window of a Gaussian map for one parameter: how many pixels were fit, how many
    are detections and upper limits, and the numbers of the parameter with its unit.

    Args:
        param_name (str): The name in the Parameter box of the window, for example 'Area (AUC)' or 'Velocity'.
        data (numpy.ndarray): The 2D array of the parameter, or None if it is not available.
        results (dict): The Gaussian map result.
        units (dict): The result of gaussian_map_parameter_units: parameter -> (unit label, colormap).
        wave_unit (str): Wavelength unit of the cube, for the limits of the line center.
        rest (float): For 'Velocity': the rest wavelength in the unit of the cube, or None if there is none.
        rest_label (str): For 'Velocity': the text that names the rest line.
        systemic_velocity (float): For 'Velocity': the systemic velocity in km/s that the map removes.
        velocity_reason (str): For 'Velocity': the sentence that says why there is no map, or None.

    Returns:
        text (str): The text, with line breaks.
    """
    n_detections = np.sum(results['is_detection'])
    n_upper_limits = np.sum(results['is_upper_limit'])
    n_failed = np.sum(results['fit_failed'])
    n_total = results['is_detection'].size
    upper_text = f"Upper limits: {n_upper_limits:,}"
    if n_failed:
        upper_text += f" ({n_failed:,} from fits that never ran)"

    # A center at the end of the allowed range was set by that limit, not measured freely.
    limit_lines = []
    limits = results.get('center_limits')
    if limits is not None:
        detection = np.asarray(results['is_detection'], dtype=bool)
        center = np.asarray(results['center'], dtype=float)
        tolerance = 0.01 * (limits[1] - limits[0])
        at_limit = detection & ((center <= limits[0] + tolerance) | (center >= limits[1] - tolerance))
        limit_lines.append(f"    of which line center at the fit limit "
                           f"({limits[0]:.4f} to {limits[1]:.4f} {wave_unit}): {int(at_limit.sum()):,}")

    lines = [
        f"{param_name.upper()} STATISTICS", "=" * 50, "",
        "PIXEL TYPES:",
        f"  Successfully fit: {n_detections:,} / {n_total:,} ({100*n_detections/n_total:.1f}%)",
        f"  Detections:       {n_detections:,}",
        *limit_lines,
        f"  {upper_text}",
        f"  No data:          {n_total - n_detections - n_upper_limits:,}",
        "",
    ]

    # Same labels the colorbar uses; pull out the bracketed unit. Residuals
    # has no entry (it is not a plotted parameter), so state its units directly.
    if param_name == "Residuals":
        unit_text = "normalized: (data - fit) / noise, dimensionless"
    else:
        unit_label, _ = units[param_name]
        unit_text = unit_label[unit_label.index('[') + 1: unit_label.rindex(']')]
    lines.append(f"{param_name.upper()} VALUES:")
    lines.append(f"  Units:   {unit_text}")
    if param_name == "Continuum":
        lines.append("  Value:   the mean, over the fit window, of the baseline that the fit subtracted.")
        lines.append("  Baseline: a straight line between the first and the last point of the fit window.")
        lines.append("  Every pixel with data has a value, also a pixel with no line.")
    if param_name == "Velocity":
        if rest is not None:
            lines.append(f"  Zero velocity: {rest:.6f} {wave_unit} ({rest_label})")
        lines.append(f"  Systemic velocity removed from this map: {systemic_velocity:+.2f} km/s")
    if data is None:
        lines.append("  (not available for this fit)" if param_name != "Velocity"
                     else f"  ({velocity_reason})")
    else:
        valid = data[np.isfinite(data)]
        if len(valid) == 0:
            lines.append("  No valid (non-NaN) pixels in this map.")
        else:
            lines += [
                f"  Count:   {len(valid):,} / {data.size:,} valid ({100*len(valid)/data.size:.1f}%)",
                f"  Min/Max: {np.min(valid):.4e} / {np.max(valid):.4e}",
                f"  Mean:    {np.mean(valid):.4e}",
                f"  Median:  {np.median(valid):.4e}",
                f"  Std:     {np.std(valid):.4e}",
            ]
            if param_name == "Area (AUC)":
                # Area is the only field upper limits also populate, so it
                # is the only map where the two sums can differ.
                det_mask = results.get('is_detection')
                if det_mask is not None and det_mask.shape == data.shape:
                    det_sum = np.nansum(np.where(det_mask, data, np.nan))
                    lines.append(f"  Sum (detections only):           {det_sum:.4e}")
                lines.append(f"  Sum (detections + upper limits): {np.nansum(data):.4e}")
            elif param_name != "Residuals":
                # Summing normalized residuals isn't meaningful (they cancel near zero).
                lines.append(f"  Sum:     {np.sum(valid):.4e}")
    return "\n".join(lines)


def rot_diagram_map_statistics_text(result, r_au, dist_pc, min_lines):
    """Build the text of the Statistics window of a rotational diagram map: the fit of the summed spectrum, the
    spread of the temperature and the column density over the fitted pixels, and how many pixels have each status.

    Args:
        result (dict): The result of run_map.
        r_au (float): Emitting radius in au, or None.
        dist_pc (float): Distance in pc.
        min_lines (int): The fewest detected lines that a pixel needs.

    Returns:
        text (str): The text, with line breaks.
    """
    status = result["status"]
    fit2t = result.get("fit2t", False)
    ok = status == STATUS_OK
    total = status.size
    n_ok = int(ok.sum())
    t_cap = result.get("t_cap", 3000.0)

    # Region fit first, Run-Fit style, then the per-pixel spread.
    lines = region_result_text(result.get("region_fit"), r_au, dist_pc).splitlines() + [""]
    lines += ["PER-PIXEL SPREAD", "=" * 50, ""]

    def _block(name, arr, fmt):
        """Format one parameter's median/min/max/std over the fitted pixels.

        Args:
            name (str): Section heading to print.
            arr (ndarray): Per-pixel values for this parameter.
            fmt (str): Format spec applied to each printed number.

        Returns:
            lines (list): Text lines for this section, including a trailing blank line.
        """
        # Upcast from float32: Ncol's ~1e17-1e21 range overflows float32
        # during std's internal squaring, wrongly reporting inf.
        vals = arr[ok].astype(np.float64)
        vals = vals[np.isfinite(vals)]
        if not vals.size:
            return [f"{name}:", "  (no fitted pixels)", ""]
        return [
            f"{name}:",
            f"  Median:  {format(np.median(vals), fmt)}",
            f"  Min/Max: {format(np.min(vals), fmt)} / {format(np.max(vals), fmt)}",
            f"  Std:     {format(np.std(vals), fmt)}",
            "",
        ]

    t1_label = "TEMPERATURE T1 (K)" if fit2t else "TEMPERATURE (K)"
    unit = column_unit(r_au)
    ncol1_label = f"COLUMN DENSITY N_u T1 ({unit})" if fit2t else f"COLUMN DENSITY N_u ({unit})"
    lines += _block(t1_label, result["T"], ".1f")
    lines += _block(ncol1_label, result["Ncol"], ".3e")
    if fit2t:
        lines += _block("TEMPERATURE T2 (K)", result["T2"], ".1f")
        lines += _block(f"COLUMN DENSITY N_u T2 ({unit})", result["Ncol2"], ".3e")
    lines += _block("LINES USED PER FITTED PIXEL", result["n_lines"].astype(float), ".1f")

    n_ceiling = int(np.sum(ok & (result["T"] >= 0.99 * t_cap)))
    if fit2t:
        n_ceiling += int(np.sum(ok & (result["T2"] >= 0.99 * t_cap)))
    lines += ["PIXEL STATUS:", f"  Fitted:     {n_ok:,} ({100 * n_ok / total:.1f}%)"]
    lines.append(f"    of which T at the highest value that the fit allows (≥ {t_cap:.0f} K): {n_ceiling:,}")
    lines.append(f"  Not fitted: {total - n_ok:,}")
    lines.append(f"    no data: {int(np.sum(status == STATUS_NO_DATA)):,}")
    lines.append(f"    too few lines (< {min_lines} detections): {int(np.sum(status == STATUS_TOO_FEW_LINES)):,}")
    lines.append(f"    fit failed: {int(np.sum(status == STATUS_FIT_FAILED)):,}")
    return "\n".join(lines)


def line_flux_map_statistics_text(molecule, wavelength, flux_map):
    """Build the text of the Statistics window of the flux map of one line: the number, sum, mean, standard deviation,
    minimum and maximum of the pixels that have a value.

    Args:
        molecule (str): Species of the line, for the title.
        wavelength (float): Wavelength of the line in um, for the title.
        flux_map (numpy.ndarray): 2D map of the flux of the line, in erg/s/cm2.

    Returns:
        stats (str): The text, with line breaks.
    """
    data = np.asarray(flux_map, dtype=float)
    finite = data[np.isfinite(data)]
    pct = 100 * finite.size / data.size if data.size else 0.0
    stats = f"{molecule.upper()} FLUX @ {wavelength:.6f} um\n" + "=" * 45 + "\n\n"
    if finite.size > 0:
        stats += f"FLUX ({cgs_flux_label()}):\n"
        stats += f"  Count: {finite.size:,}/{data.size:,} ({pct:.1f}%)\n"
        stats += f"  Sum:   {np.sum(finite):.4e}\n"
        stats += f"  Mean:  {np.mean(finite):.4e}\n"
        stats += f"  Std:   {np.std(finite):.4e}\n"
        stats += f"  Min/Max: {np.min(finite):.4e} / {np.max(finite):.4e}\n"
    else:
        stats += "No valid pixels.\n"
    return stats


# ---------------- The pixel fit window of a Gaussian map ----------------

def pixel_fit_text(status, row, col, amplitude, center, sigma, area, chi2_red, y_data, y_corrected, residuals,
                   has_curve, fit_results, wave_unit, flux_unit, area_unit, fac_above_stdres, noise_std,
                   lam_min, lam_max):
    """Build the two texts of the window of one pixel of a Gaussian map: the status line, and the panel with the
    fit parameters, the integrated area, the fit quality, the noise and the fit window.

    Args:
        status (int): Fit status of the pixel (STATUS_DETECTION, STATUS_UPPER_LIMIT or no data).
        row (int): Pixel row (y).
        col (int): Pixel column (x).
        amplitude (float): Fitted amplitude, or NaN.
        center (float): Fitted center, or NaN.
        sigma (float): Fitted sigma, or NaN.
        area (float): Fitted area, or the limit of an upper limit.
        chi2_red (float): Reduced chi-squared that the map stores for the pixel.
        y_data (numpy.ndarray): Flux in the fit window.
        y_corrected (numpy.ndarray): The flux minus the baseline.
        residuals (numpy.ndarray): Data minus model, or NaN.
        has_curve (bool): True if there is a fitted curve to report against.
        fit_results (dict): The Gaussian map result, for the 'fit_failed' flag of the pixel.
        wave_unit (str): Wavelength unit.
        flux_unit (str): Flux unit.
        area_unit (str): Unit of the area.
        fac_above_stdres (float): Detection threshold in units of the noise.
        noise_std (float): Noise of the line-free region, or None.
        lam_min (float): Low edge of the fit window.
        lam_max (float): High edge of the fit window.

    Returns:
        texts (tuple): (status line, panel text), both str.
    """
    if status == STATUS_DETECTION:
        status_text = "DETECTION - fitted, and passed the detection test"
    elif status == STATUS_UPPER_LIMIT:
        # Why it is a limit: a fit that converged on something too weak, or no fit
        # at all. Both store the same kind of number in 'area'.
        failed = fit_results.get('fit_failed')
        reason = ("the fit never ran here" if failed is not None and failed[row, col]
                  else "too weak to call a detection")
        status_text = (f"UPPER LIMIT - {reason}; "
                       f"area holds a {fac_above_stdres:g}σ limit")
    else:
        status_text = "NO DATA - the spectrum here is entirely NaN (outside the FOV)"
    status_line = f"Pixel (x={col}, y={row})   |   {status_text}"

    def fmt(val, spec=".6e"):
        """Format a value, or return "NaN" if it is missing or non-finite.

        Args:
            val (float): Value to format.
            spec (str): Format spec string to apply.

        Returns:
            text (str): Formatted value, or "NaN".
        """
        if val is None or not np.isfinite(val):
            return "NaN"
        return format(val, spec)

    n_finite = int(np.count_nonzero(np.isfinite(y_data)))
    fwhm = gaussian_sigma_to_fwhm * sigma if np.isfinite(sigma) else np.nan
    lines = [
        "FIT PARAMETERS",
        "-" * 32,
        f" Center     {fmt(center, '.6f')} {wave_unit}",
        f" Amplitude  {fmt(amplitude)}",
        f"            {flux_unit}",
        f" Sigma      {fmt(sigma, '.6f')} {wave_unit}",
        f" FWHM       {fmt(fwhm, '.6f')} {wave_unit}",
        "",
        "INTEGRATED",
        "-" * 32,
        f" Area       {fmt(area)}",
        f"            {area_unit}",
    ]
    if status == STATUS_UPPER_LIMIT:
        lines.append(f"            ({fac_above_stdres:g}σ upper limit)")

    lines += [
        "",
        "FIT QUALITY",
        "-" * 32,
        f" chi2_red   {fmt(chi2_red, '.4f')}",
        f" Points     {n_finite} finite / {len(y_data)}",
    ]

    # R^2 (recomputed here) and reduced chi2 (from the map) answer different
    # questions, so both are shown rather than one standing in for the other.
    if has_curve:
        ss_res = np.nansum(residuals ** 2)
        ss_tot = np.nansum((y_corrected - np.nanmean(y_corrected)) ** 2)
        r_squared = 1 - (ss_res / ss_tot) if ss_tot > 0 else np.nan
        lines.append(f" R^2        {fmt(r_squared, '.4f')}")

    # fac_above_stdres is hardcoded to 3.0 at every GUI call site, so the raw
    # 1-sigma noise is always this same number divided by 3 -- show one line.
    noise_level = (fac_above_stdres * noise_std if noise_std is not None else np.nan)
    lines += [
        "",
        "NOISE",
        "-" * 32,
        f" {fac_above_stdres:g}σ level   {fmt(noise_level)}",
        "",
        "FIT WINDOW",
        "-" * 32,
        f" {lam_min:.6f} - {lam_max:.6f} {wave_unit}",
    ]
    return status_line, "\n".join(lines)
