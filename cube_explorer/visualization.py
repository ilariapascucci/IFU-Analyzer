"""
Visualization functions for spectrum and slice plotting

Supports both raw numeric arrays and astropy Quantity objects for wavelength.
Quantities are automatically handled for proper plotting and display.

NOTE: This module works with pure matplotlib Figure objects and does not require Qt.
It creates Figure objects that can be embedded in Qt GUIs or saved to disk.
"""

import numpy as np
import astropy.units as u
from matplotlib.axes import Axes
from matplotlib.figure import SubplotParams
from mpl_toolkits.axes_grid1 import make_axes_locatable
from astropy.units import Quantity

from .scale_dialog import ScaleSettings, build_norm
from .unit_converter import column_unit


def grid_step_arcsec(wcs, nx, ny):
    """Pick one grid step for both the RA and Dec axes.

    The step is 1, 2 or 5 times a power of 10 arcsec. It puts about 5 lines
    across the smaller side of the image on the sky.

    Args:
        wcs (astropy.wcs.WCS): Celestial WCS of the image.
        nx (int): Image width, in pixels.
        ny (int): Image height, in pixels.

    Returns:
        step (float): Grid step, in arcsec.
    """
    corners = wcs.pixel_to_world(np.array([-0.5, nx - 0.5, nx - 0.5, -0.5]),
                                 np.array([-0.5, -0.5, ny - 0.5, ny - 0.5]))
    center = wcs.pixel_to_world((nx - 1) / 2, (ny - 1) / 2)
    d_ra = ((corners.ra.deg - center.ra.deg + 180) % 360 - 180) * np.cos(center.dec.rad) * 3600
    d_dec = (corners.dec.deg - center.dec.deg) * 3600
    target = min(np.ptp(d_ra), np.ptp(d_dec)) / 5
    power_of_ten = 10 ** np.floor(np.log10(target))
    return float(power_of_ten * min((1, 2, 5, 10), key=lambda m: abs(m - target / power_of_ten)))


def apply_wcs_grid(ax, image_shape, grid=True):
    """Draw the RA and Dec grid, tick labels and axis labels on a WCS axes.

    The grid lines are white. RA and Dec use the same step. Each label sits on
    the edge along which its coordinate changes fastest.

    Args:
        ax (astropy.visualization.wcsaxes.WCSAxes): Axes made with a celestial WCS.
        image_shape (tuple): Image height and width in pixels, as (ny, nx).
        grid (bool): True to draw the white grid lines. False to draw only the ticks and labels.

    Returns:
        None

    Raises:
        Exception: The error from astropy when the WCS cannot make the grid.
    """
    ax.set_axis_on()
    if grid:
        ax.coords.grid(color='white', alpha=0.5, linestyle='solid')

    try:
        ra  = ax.coords['ra']
        dec = ax.coords['dec']
    except (KeyError, TypeError):
        ra, dec = ax.coords[0], ax.coords[1]

    # RA is written as an angle, like Dec, with the same step on both axes,
    # so the labels step by the same amount (1.0" and 1.0", not 0.1 s and 1.0").
    ny, nx = image_shape
    step = grid_step_arcsec(ax.wcs, nx, ny)
    label_format = 'dd:mm:ss.s' if step < 1 else 'dd:mm:ss'
    ra.set_format_unit(u.deg)
    ra.set_major_formatter(label_format)
    dec.set_major_formatter(label_format)
    ra.set_ticks(spacing=step * u.arcsec)
    dec.set_ticks(spacing=step * u.arcsec)

    # RA goes on the bottom edge when it changes fastest along x.
    # A rotated image has RA changing along y, so RA goes left.
    cx, cy = (nx - 1) / 2, (ny - 1) / 2
    center = ax.wcs.pixel_to_world(cx, cy)
    ra_step_x = abs(center.spherical_offsets_to(ax.wcs.pixel_to_world(cx + 1, cy))[0].arcsec)
    ra_step_y = abs(center.spherical_offsets_to(ax.wcs.pixel_to_world(cx, cy + 1))[0].arcsec)
    ra_side, dec_side = ('b', 'l') if ra_step_x >= ra_step_y else ('l', 'b')

    ra.set_axislabel('RA',   minpad=0.5)
    dec.set_axislabel('Dec', minpad=0.5)
    ra.set_ticklabel_position(ra_side)
    dec.set_ticklabel_position(dec_side)
    ra.set_axislabel_position(ra_side)
    dec.set_axislabel_position(dec_side)
    ra.set_ticks_visible(True)
    dec.set_ticks_visible(True)
    ra.set_ticklabel_visible(True)
    dec.set_ticklabel_visible(True)

    ra.set_ticklabel(color='black', size=7, rotation='vertical', pad=2)
    dec.set_ticklabel(color='black', size=7)
    ra.set_ticks(color='black', width=1)
    dec.set_ticks(color='black', width=1)
    ra.set_axislabel('RA',  color='black', size=8)
    dec.set_axislabel('Dec', color='black', size=8)


def hide_wcs_grid(ax):
    """Remove the grid, the tick marks and all labels from a WCS axes.

    The image and the frame stay. Only the sky-coordinate decoration goes.

    Args:
        ax (astropy.visualization.wcsaxes.WCSAxes): Axes made with a celestial WCS.

    Returns:
        None
    """
    ax.coords.grid(False)
    for index in range(2):
        coord = ax.coords[index]
        coord.set_ticks_visible(False)
        coord.set_ticklabel_visible(False)
        coord.set_axislabel('')


def format_sky_position(wcs, x, y):
    """Write the RA and Dec of a pixel as two text lines for the cursor readout.

    RA is in hours, minutes and seconds. Dec is in degrees, arcminutes and
    arcseconds. The text is empty when the WCS has no sky coordinates.

    Args:
        wcs (astropy.wcs.WCS): WCS of the image, or None.
        x (float): Pixel x coordinate.
        y (float): Pixel y coordinate.

    Returns:
        text (str): "RA: ...\\nDec: ...\\n", or "" when no position is available.
    """
    if wcs is None or not wcs.has_celestial:
        return ""
    try:
        wcs2d = wcs.celestial if wcs.pixel_n_dim > 2 else wcs
        world = wcs2d.pixel_to_world(x, y)
        ra = world.ra.to_string(unit='hour', sep='hms', precision=2, pad=True)
        dec = world.dec.to_string(unit='deg', sep='dms', precision=1, alwayssign=True, pad=True)
        return f"RA: {ra}\nDec: {dec}\n"
    except Exception:
        return ""


def _extract_wavelength_values(wavelength):
    """
    Extract numeric values from wavelength array, handling both Quantity and raw arrays.
    
    Args:
        wavelength: Wavelength array (Quantity or numpy array)
    
    Returns:
        numpy array of wavelength values (units stripped if Quantity)
    """
    if isinstance(wavelength, Quantity):
        return wavelength.value
    else:
        return wavelength


# The groups that the Show menu of the spectrum can hide, with their lines and their legend entries.
# An artist is in a group by its show_group attribute, or because its label starts with a group text.
LEGEND_GROUPS = {
    "Continuum": ("Continuum",),
    "Zero line": ("Zero Level",),
    "Slice markers": ("Left slice", "Right slice"),
    "Fit markers": ("Fit Left", "Peak", "Fit Right"),
    "Noise region": ("Noise Left", "Noise Right"),
    "Gaussian fits": ("Baseline", "Gaussian Fit", "Integrated Area"),
    "Contaminants": ("Contaminant",),
    "Shift preview": ("Preview",),
}
LEGEND_BOX = "Legend box"


def hidden_groups_of(ax):
    """Give the groups that the user hid on this plot. A window keeps its own set on its figure,
    so one window does not change another. A figure with no set hides nothing.

    Args:
        ax (matplotlib.axes.Axes): The spectrum axes.

    Returns:
        hidden (set): Group names, and LEGEND_BOX if the legend box is off.
    """
    return getattr(ax.figure, "hidden_groups", set())


def legend_group_of(label):
    """Give the group of one legend label.

    Args:
        label (str): The label of the plotted artist.

    Returns:
        group (str): The group name, or None if the label is in no group.
    """
    for group, prefixes in LEGEND_GROUPS.items():
        if label.startswith(prefixes):
            return group
    return None


def show_group_of(artist):
    """Give the group of one artist. An artist with no legend entry names its group in show_group.

    Args:
        artist (matplotlib.artist.Artist): An artist of the spectrum axes.

    Returns:
        group (str): The group name, or None if the artist is in no group.
    """
    group = getattr(artist, "show_group", None)
    return group if group is not None else legend_group_of(str(artist.get_label()))


def hide_hidden_groups(ax):
    """Hide every artist of the groups that the user hid. It never shows an artist.

    Args:
        ax (matplotlib.axes.Axes): The spectrum axes.

    Returns:
        None
    """
    hidden = hidden_groups_of(ax)
    if not hidden:
        return
    for artist in ax.get_children():
        if show_group_of(artist) in hidden:
            artist.set_visible(False)


def draw_spectrum_legend(ax, handles=None):
    """Hide the hidden groups, then draw the spectrum legend from the artists that are visible.
    With no handles, every labelled artist on the axes is a candidate.

    Args:
        ax (matplotlib.axes.Axes): The spectrum axes.
        handles (list): The artists to list. None uses every labelled artist on ax.

    Returns:
        None
    """
    hide_hidden_groups(ax)
    if handles is None:
        handles = ax.get_legend_handles_labels()[0]
    shown = []
    for artist in handles:
        label = artist.get_label()
        if not label or label.startswith('_') or not artist.get_visible():
            continue
        shown.append(artist)
    if shown and LEGEND_BOX not in hidden_groups_of(ax):
        ax.legend(handles=shown, loc='upper right', fontsize=8)
    elif ax.get_legend() is not None:
        ax.get_legend().remove()


def spectrum_label(name, shift_factor=1.0, subtracted=False):
    """Make the legend label of a spectrum, which says what was done to it.

    Args:
        name (str): 'Total Spectrum' for the full spectrum, 'Left' or 'Right' for a region.
        shift_factor (float): The number that the wavelengths were multiplied by, 1.0 if not shifted.
        subtracted (bool): True if the plot shows the spectrum with the continuum subtracted.

    Returns:
        label (str): For example 'Shifted Spectrum (+50.0 km/s, continuum subtracted)'.
    """
    from .unit_converter import doppler_factor_to_velocity

    notes = []
    if shift_factor != 1.0:
        velocity = f"{doppler_factor_to_velocity(shift_factor):+.1f} km/s"
        if name == "Total Spectrum":
            name = "Shifted Spectrum"
            notes.append(velocity)
        else:
            notes.append(f"shifted {velocity}")
    if subtracted:
        notes.append("continuum subtracted")
    return f"{name} ({', '.join(notes)})" if notes else name


# Styles of the lines on the spectrum plot. The main window and the API draw the same lines from these.
MARKER_STYLES = {
    'fit_left': dict(color='green', linestyle='--', linewidth=1.5, label='Fit Left', alpha=0.7),
    'peak': dict(color='red', linestyle=':', linewidth=1.0, label='Peak', alpha=0.8),
    'fit_right': dict(color='purple', linestyle='--', linewidth=1.5, label='Fit Right', alpha=0.7),
    'noise_left': dict(color='orange', linestyle='--', linewidth=1.3, label='Noise Left', alpha=0.7),
    'noise_right': dict(color='sienna', linestyle='--', linewidth=1.3, label='Noise Right', alpha=0.7),
}
CONTINUUM_STYLE = dict(color='orange', linewidth=2, linestyle='-', label='Continuum', zorder=10)
ZERO_LEVEL_STYLE = dict(color='lightgrey', linestyle=':', linewidth=1.5, alpha=0.8, label='Zero Level', zorder=3)


def draw_marker(ax, name, x):
    """Draw one marker of a single-line fit as a vertical line.

    Args:
        ax (matplotlib.axes.Axes): The spectrum axes.
        name (str): 'fit_left', 'peak', 'fit_right', 'noise_left' or 'noise_right'.
        x (float): Wavelength of the marker, in the unit of the axis.

    Returns:
        line (matplotlib.lines.Line2D): The line that was drawn.
    """
    return ax.axvline(x, **MARKER_STYLES[name])


def draw_continuum(ax, x=(), y=()):
    """Draw the fitted continuum as a line. Without data, it gives an empty line that can be filled later.

    Args:
        ax (matplotlib.axes.Axes): The spectrum axes.
        x (array): Wavelengths of the continuum, or empty.
        y (array): Continuum values, or empty.

    Returns:
        line (matplotlib.lines.Line2D): The line that was drawn.
    """
    return ax.plot(x, y, **CONTINUUM_STYLE)[0]


def draw_zero_level(ax):
    """Draw the line at zero flux that shows after a continuum is subtracted.

    Args:
        ax (matplotlib.axes.Axes): The spectrum axes.

    Returns:
        line (matplotlib.lines.Line2D): The line that was drawn.
    """
    return ax.axhline(0, **ZERO_LEVEL_STYLE)


def spectrum_peak(values):
    """Find the largest finite value of a spectrum. The Normalize check box divides by this number.

    Args:
        values (array): Flux values of the spectrum, or None.

    Returns:
        peak (float): The largest finite value, or None if there is none.
    """
    if values is None:
        return None
    flux = np.asarray(values, dtype=float)
    finite = flux[np.isfinite(flux)]
    if finite.size == 0:
        return None
    return float(finite.max())


def normalization_divisor(peak):
    """Give the number that Normalize divides by. A peak of 0 or below is no good to divide by: it would flip every
    sign. Then the divisor is 1.0, which leaves the values as they are.

    Args:
        peak (float): The peak of the spectrum, or None.

    Returns:
        divisor (float): The peak, or 1.0 if the peak is None, 0 or below.
    """
    return peak if peak and peak > 0 else 1.0


def spectrum_axis_label(data, normalized=()):
    """Give the y-axis label of a spectrum plot. A normalized spectrum has no unit, so the label does not give one.

    Args:
        data (object): The cube or spectrum that is plotted. Its spectrum unit goes in the label.
        normalized (sequence): (name, is_normalized) for each spectrum on the plot.

    Returns:
        label (str): The label of the y-axis.
    """
    unit = getattr(data, 'spectrum_flux_unit', '') or getattr(data, 'flux_unit', '')
    # A missing unit is not guessed: a wavelength in micron can go with Jy or with MJy/sr.
    label = "Flux [units unknown]"
    if unit:
        from .unit_converter import clean_flux_unit
        label = f"Flux [{clean_flux_unit(unit)}]"
    names = [name for name, is_normalized in normalized if is_normalized]
    if not names:
        return label
    if len(names) == len(normalized):
        return "Normalized flux"
    # Self-Normalize on an overlay: the plot has spectra with and without a unit.
    return f"{label} ({', '.join(names)}: normalized)"


def spectrum_overlay_converter(grid, continuum, divisor):
    """Build the function that moves a curve in raw flux to the units of the plotted spectrum: it subtracts the
    continuum if the plot shows the spectrum with the continuum subtracted, and then divides by the divisor of
    Normalize. The fit curves of the plot use it.

    Args:
        grid (numpy.ndarray): Wavelengths of the continuum.
        continuum (numpy.ndarray): The continuum to subtract, or None for no subtraction.
        divisor (float): The number to divide by, 1.0 for no normalization.

    Returns:
        convert (callable): Function (x, y) that gives y in the units of the plotted spectrum.
    """
    def convert(x, y):
        """Convert one raw-flux curve to the units of the plotted spectrum.

        Args:
            x (numpy.ndarray): Wavelengths of the curve, on the wavelength axis of the plot.
            y (numpy.ndarray): Raw flux values of the curve.

        Returns:
            y (numpy.ndarray): The curve in the units of the plotted spectrum.
        """
        y = np.asarray(y, dtype=float)
        if continuum is not None:
            y = y - np.interp(x, grid, continuum)
        return y / divisor
    return convert


def draw_line_markers(ax, rows, wave_unit):
    """Draw each line of a list as a dashed vertical line with its species name above the plot. Lines of the
    detection list are dark red with orange text. Contaminating lines are black.

    Args:
        ax (matplotlib.axes.Axes): The spectrum axes.
        rows (list): Line rows (dicts with 'species' and 'wavelength' or 'lambda_micron'). A row can give its own
            'wavelength_unit' (default 'µm') and 'source' ('Contaminant' for a contaminating line).
        wave_unit (str): Wavelength unit of the axis. A row in another unit is converted to it.

    Returns:
        artists (list): The lines and the texts that were drawn. Each line keeps its row as row_data.
    """
    import warnings
    from .line_catalog import row_wavelength
    from .unit_converter import convert_wavelength, are_units_compatible

    artists = []
    for row in rows:
        wavelength = row_wavelength(row)
        source_unit = row.get('wavelength_unit', 'µm')
        try:
            if wave_unit != source_unit and are_units_compatible(source_unit, wave_unit):
                wavelength = convert_wavelength(wavelength, source_unit, wave_unit)
        except Exception as error:
            warnings.warn(f"The wavelength of {row.get('species', 'a line')} could not be converted from "
                          f"{source_unit} to {wave_unit}. It is drawn at {wavelength} without a conversion ({error}).")

        is_contam = row.get('source') == 'Contaminant'
        line_color = "black" if is_contam else "darkred"
        line_alpha = 0.7 if is_contam else 0.6
        text_color = "black" if is_contam else "orange"

        line = ax.axvline(wavelength, color=line_color, linestyle="--", alpha=line_alpha, picker=5)
        # The row stays on the line, for the hover text of the window.
        line.row_data = row
        # The text is placed in (x of the data, y of the axes), so it stays at the top edge if the y limits change.
        text = ax.text(wavelength, 1.01, row["species"], transform=ax.get_xaxis_transform(),
                       rotation=90, va="bottom", ha="center", fontsize=7, color=text_color)
        if is_contam:
            line.show_group = text.show_group = "Contaminants"
        artists.extend([line, text])
    return artists


def draw_error_bars(ax, x, y, error):
    """Draw the flux error of a loaded spectrum as black dots with vertical lines.

    Args:
        ax (matplotlib.axes.Axes): The spectrum axes.
        x (numpy.ndarray): Wavelengths of the dots.
        y (numpy.ndarray): Flux values of the dots, in the units of the plotted spectrum.
        error (numpy.ndarray): Flux error of each dot, in the same units.

    Returns:
        container (matplotlib.container.ErrorbarContainer): The dots and the lines.
    """
    return ax.errorbar(x, y, yerr=error, fmt='o', markersize=3, color='black', elinewidth=1.2, capsize=2,
                       alpha=1.0, zorder=3)


def draw_multi_gaussian_fits(ax, fit_results, contam_results=None, to_display=None):
    """Draw the curves of a multi-Gaussian fit on the spectrum. Each group of lines that the fit solved together
    gets one baseline, one fitted curve and one filled area. A contaminant gets its own grey curve.

    Args:
        ax (matplotlib.axes.Axes): The spectrum axes.
        fit_results (list): {'line', 'result'} dicts for the target lines.
        contam_results (list): {'line', 'result'} dicts for the contaminants, or None.
        to_display (callable): Function (x, y) that converts a curve in raw flux to the unit of the plotted
            spectrum. None draws the curves in raw flux.

    Returns:
        artists (list): Every line and area that was drawn.
    """
    from .flux_map_extractor import DISPLAY_CROP_SIGMA_MULTIPLIER, gaussian
    if to_display is None:
        to_display = lambda x, y: np.asarray(y, dtype=float)
    artists = []

    # Own Gaussian only (not the chunk sum, so neighbors don't bleed in), on
    # a fine grid, cropped to DISPLAY_CROP_SIGMA_MULTIPLIER.
    def _own_curve(result):
        """Build one line's own baseline/fit curve on a fine x-grid.

        Args:
            result (GaussianFitResult): The line's fit result.

        Returns:
            curve (tuple): (x_fine, base_fine, fit_fine) arrays.
        """
        x_data = result.x_data
        model = result.y_fit_own if result.y_fit_own is not None else result.y_fit
        y_abs = np.asarray(model) + result.baseline
        own_gaussian = gaussian(x_data, result.amplitude, result.center, result.sigma)
        base_abs = y_abs - own_gaussian
        half_width = DISPLAY_CROP_SIGMA_MULTIPLIER * abs(result.sigma)
        lo = max(x_data.min(), result.center - half_width)
        hi = min(x_data.max(), result.center + half_width)
        if hi <= lo:
            return x_data, to_display(x_data, base_abs), to_display(x_data, y_abs)
        x_fine = np.linspace(lo, hi, 150)
        base_fine = np.interp(x_fine, x_data, base_abs)
        fit_fine = base_fine + gaussian(x_fine, result.amplitude, result.center, result.sigma)
        return x_fine, to_display(x_fine, base_fine), to_display(x_fine, fit_fine)

    # Continuum plus every Gaussian curve_fit solved for at once, not just this
    # line's own. Lines sharing an extent give the same curve -- draw it once.
    def _chunk_curve(result):
        """Build the joint chunk curve (all lines the fit solved together).

        Args:
            result (GaussianFitResult): Any line's fit result sharing the chunk.

        Returns:
            curve (tuple): (x_data, base_abs, fit_abs) arrays.
        """
        x_data = result.x_data
        # The drawn baseline is the one that the fit used: the continuum plus the local line.
        fit_abs = np.asarray(result.y_fit) + result.baseline
        base_abs = np.asarray(result.fitted_baseline)
        return x_data, to_display(x_data, base_abs), to_display(x_data, fit_abs)

    # Always the real joint chunk curve here (never the per-line crop) -- lines
    # sharing an extent are deduped so the same curve isn't drawn/stacked twice.
    seen_extents = set()
    idx = 0
    for fit_info in fit_results:
        result = fit_info['result']
        extent_key = (round(float(result.x_data[0]), 6), round(float(result.x_data[-1]), 6))
        if extent_key in seen_extents:
            continue
        seen_extents.add(extent_key)
        x_local, base_local, fit_local = _chunk_curve(result)
        baseline_line, = ax.plot(x_local, base_local, 'k--', linewidth=2, alpha=0.7,
                                 label='Baseline' if idx == 0 else '', zorder=10)
        gauss_line, = ax.plot(x_local, fit_local, 'r-', linewidth=3, alpha=0.9,
                              label='Gaussian Fit' if idx == 0 else '', zorder=11)
        fill = ax.fill_between(x_local, base_local, fit_local, color='red', alpha=0.2, zorder=9)
        # Only the first curves have a label, so each one names its group.
        baseline_line.show_group = gauss_line.show_group = fill.show_group = "Gaussian fits"
        artists.extend([baseline_line, gauss_line, fill])
        idx += 1

    # Contaminants get their own color: drawing them in red alongside real
    # hits would look like an extra, unreported detection.
    seen_species = set()
    for contam_info in (contam_results or []):
        result = contam_info['result']
        species = contam_info['line'].get('species', 'Contaminant')
        label = f"Contaminant ({species})" if species not in seen_species else ''
        seen_species.add(species)
        x_local, base_local, fit_local = _own_curve(result)
        # Outline only, no fill, so it doesn't compete with the red fill;
        # grey mirrors the marker this contaminant used before fitting.
        contam_line, = ax.plot(x_local, fit_local, color='dimgray', linewidth=2, alpha=1.0, label=label, zorder=12)
        contam_line.show_group = "Contaminants"
        artists.append(contam_line)
    return artists


class SpectrumPlotter:
    """
    Handles plotting and updating of spectral data visualization.

    This class manages the spectrum display including:
    - Main spectrum plot
    - Region selection overlays
    - Wavelength/velocity slice indicators
    - Legend and axis labels

    Attributes:
        fig (matplotlib.figure.Figure): Figure container for plots
        ax (matplotlib.axes.Axes): Axes for spectrum plotting
        wavelength (numpy.ndarray): Wavelength/velocity values
        wave_unit (str): Unit for spectral axis (Å, µm, or km/s)
        original_spectrum_plotted (bool): Track if main spectrum is plotted
        vline_left (matplotlib.lines.Line2D): Left slice indicator line
        vline_right (matplotlib.lines.Line2D): Right slice indicator line
    """

    def __init__(self, figure, wavelength=None, wave_unit="", ax=None):
        """Initialize the spectrum plotter.

        Args:
            figure (matplotlib.figure.Figure): Figure to plot on.
            wavelength (numpy.ndarray): Wavelength/velocity values, or None.
            wave_unit (str): Unit for spectral axis (Angstrom, micron, km/s).
            ax (matplotlib.axes.Axes): Axes to plot on. None adds one axes to the figure.

        Returns:
            None
        """
        self.fig = figure
        self.ax = ax if ax is not None else self.fig.add_subplot(111)
        self.wavelength = wavelength
        self.wave_unit = wave_unit
        self.original_spectrum_plotted = False
        self.vline_left = None
        self.vline_right = None
        self.cube_data = None  # Will be set later
        self.global_line = None
        self.fig.canvas.mpl_connect('resize_event', self._on_resize)

    def _on_resize(self, event):
        """Fit the margins to the labels again after the canvas changes size.

        Args:
            event (matplotlib.backend_bases.ResizeEvent): Resize event of the canvas.

        Returns:
            None
        """
        self.fig.tight_layout()

    def plot_spectrum(self, spectrum, ax=None):
        """Plot the main integrated spectrum: sets up the x-axis
        (wavelength/velocity, or index if unavailable), plots the data,
        adds axis labels, and creates hidden slice indicator lines.

        Args:
            spectrum (numpy.ndarray): 1D array of spectral values.
            ax: Unused; kept for backward compatibility.

        Returns:
            ax (matplotlib.axes.Axes): The axes the spectrum was plotted on.
        """


        if spectrum is None:
            print("Warning: Cannot plot spectrum - data is None")
            return
            
        self.ax.clear()
        # Reset axis limits and ticks to clear old data artifacts
        self.ax.set_xlim(auto=True)
        self.ax.set_ylim(auto=True)


        try:
            # X-axis values - extract from Quantity if needed
            if self.wavelength is not None and len(self.wavelength) == len(spectrum):
                x = _extract_wavelength_values(self.wavelength)
            else:
                x = np.arange(len(spectrum))

            # Reset line registries
            self.vline_left = None
            self.vline_right = None

            # Use raw spectrum data (no automatic normalization)
            # Normalization is now controlled by user via Normalize button
            y = np.asarray(spectrum).astype(np.float32)

            # Plot main spectrum as steps (discrete wavelength bins)
            self.global_line, = self.ax.step(x, y, where='mid', color='blue', label='Total Spectrum', zorder=1)

            # Axis labels
            if self.wave_unit in ["Å", "um"]:
                from .unit_converter import clean_wave_unit
                xlabel = f"Wavelength [{clean_wave_unit(self.wave_unit)}]"
            elif self.wave_unit == "km/s":
                xlabel = f"Velocity [{self.wave_unit}]"
            else:
                xlabel = "Spectral axis"
            self.ax.set_xlabel(xlabel)

            # A spectrum has its own unit: Jy for a cube in MJy/sr
            self.ax.set_ylabel(spectrum_axis_label(self.cube_data))

            # Slice indicator lines start hidden; shown only once the user
            # explicitly picks a wavelength via "Set Left/Right Slice".
            ymin, ymax = self.ax.get_ylim()
            self.vline_left = self.ax.plot([x[0], x[0]], [ymin, ymax], '--', color='cyan', lw=1.5, label='Left slice', zorder=3)[0]
            self.vline_right = self.ax.plot([x[0], x[0]], [ymin, ymax], '--', color='magenta', lw=1.5, label='Right slice', zorder=3)[0]
            self.vline_left.set_visible(False)
            self.vline_right.set_visible(False)
            self.ax.set_ylim(ymin, ymax)

            # Finalize legend
            draw_spectrum_legend(self.ax)
        except Exception as e:
            print(f"Error plotting spectrum: {e}")
            # Create an empty plot as fallback
            self.ax.plot([], [])
        self.fig.tight_layout()

        return self.ax

    def plot_gaussian_fit(self, result, to_display=None):
        """Plot Gaussian fit results on the spectrum.

        Args:
            result: GaussianFitResult object containing fit parameters and data.
            to_display (callable): Function (x, y) that converts a raw-flux curve to the
                units of the plotted spectrum. None draws the curve in raw flux.

        Returns:
            None
        """
        # Clear previous fit lines if any
        if not hasattr(self, 'gauss_fit_artists'):
            self.gauss_fit_artists = []
        
        for artist in self.gauss_fit_artists:
            try:
                artist.remove()
            except Exception:
                pass
        self.gauss_fit_artists = []
        
        # The fit is in raw flux. Draw it in the units of the plotted spectrum.
        if to_display is None:
            to_display = lambda x, y: np.asarray(y, dtype=float)
        x_shown = result.x_data
        baseline_shown = to_display(x_shown, result.baseline)
        fit_shown = to_display(x_shown, result.baseline + result.y_fit)

        # Plot baseline as smooth curve (mathematical function, not discrete data)
        baseline_line, = self.ax.plot(
            x_shown, baseline_shown,
            'k--', linewidth=2, alpha=0.7, label='Baseline', zorder=10
        )
        self.gauss_fit_artists.append(baseline_line)

        # Plot fitted Gaussian as smooth curve (mathematical function, not discrete data)
        gauss_line, = self.ax.plot(
            x_shown, fit_shown,
            'r-', linewidth=3, alpha=0.9, label='Gaussian Fit', zorder=11
        )
        self.gauss_fit_artists.append(gauss_line)

        # Fill area under the Gaussian (above baseline)
        fill = self.ax.fill_between(
            x_shown, baseline_shown, fit_shown,
            color='red', alpha=0.2, label='Integrated Area', zorder=9
        )
        self.gauss_fit_artists.append(fill)
        
        # Add text annotation with key results
        # Get units from cube_data if available
        if hasattr(self, 'cube_data') and self.cube_data is not None:
            wave_unit = getattr(self.cube_data, 'wave_unit', '')
        else:
            wave_unit = self.wave_unit if hasattr(self, 'wave_unit') else ''
        
        text_str = (
            f"Center: {result.center:.4f} {wave_unit}\n"
            f"FWHM: {result.fwhm:.4g} {wave_unit}\n"
            f"R²: {result.r_squared:.3f}"
        )
        text_obj = self.ax.text(
            0.02, 0.98, text_str,
            transform=self.ax.transAxes,
            verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8),
            fontsize=9,
            zorder=12
        )
        # The box is part of the "Gaussian fits" group of the Show menu.
        text_obj.show_group = "Gaussian fits"
        self.gauss_fit_artists.append(text_obj)
        
        # Update legend
        draw_spectrum_legend(self.ax)
        

    def update_slice_indicator(self, wavelength_idx, target="left"):
        """Move the vertical line showing the current slice position for
        either the left or right display, preserving y-axis limits.

        Args:
            wavelength_idx (int): Index into wavelength array for new position.
            target (str): Which line to update, 'left' or 'right'.

        Returns:
            None
        """
        if self.wavelength is None:
            return
            
        try:
            # Extract wavelength value - handle Quantity objecs
            wavelength_vals = _extract_wavelength_values(self.wavelength)
            wave = wavelength_vals[wavelength_idx]
            
            # Get current y-axis limits
            ymin, ymax = self.ax.get_ylim()
            
            # Update the appropriate line
            if target == "left":
                if self.vline_left:
                    self.vline_left.set_xdata([wave, wave])
                    self.vline_left.set_ydata([ymin, ymax])
            else:
                if self.vline_right:
                    self.vline_right.set_xdata([wave, wave])
                    self.vline_right.set_ydata([ymin, ymax])
                    
            self.ax.set_ylim(ymin, ymax)
            
        except (IndexError, AttributeError) as e:
            print(f"Error updating slice indicator: {e}")

    def shift_plot_elements(self, shift_factor):
        """Move the two slice indicators by the wavelength shift factor, when a Doppler shift is applied.
        The line markers (HITRAN, LST, contaminant) stay, because they are fixed wavelengths.

        Args:
            shift_factor (float): The wavelength shift factor (e.g., 1 / (1 + v/c)).

        Returns:
            None
        """
        for line in (self.vline_left, self.vline_right):
            if line:
                x = float(line.get_xdata()[0]) * shift_factor
                line.set_xdata([x, x])



def slice_title(side, idx, wave, wave_unit):
    """Give the title of a slice panel, with the wavelength or the velocity of the slice.

    Args:
        side (str): Name of the panel, for example 'Left' or 'Right'.
        idx (int): Index of the slice along the spectral axis.
        wave (float): Wavelength or velocity of the slice, or None when it is not known.
        wave_unit (str): Unit of the spectral axis, for example 'um' or 'km/s'.

    Returns:
        title (str): The title text.
    """
    if wave is not None:
        if wave_unit in ("Å", "um"):
            from .unit_converter import clean_wave_unit
            return f"{side} Slice (idx={idx}) @ {wave:.6f} {clean_wave_unit(wave_unit)}"
        if wave_unit == "km/s":
            return f"{side} Slice (idx={idx}) @ {wave:.1f} km/s"
    return f"{side} Slice @ idx={idx}"


class SlicePlotter:
    """
    Handles plotting and updating of 2D slice data visualization.

    This class manages the display of wavelength/velocity slices including:
    - Image display with colormap
    - Colorbar for intensity scale
    - Title and axis labels
    - Pixel selection markers
    - Region selection overlays

    Attributes:
        fig (matplotlib.figure.Figure): Figure container for plots
        ax (matplotlib.axes.Axes): Axes for image plotting
        im (matplotlib.image.AxesImage): The displayed image
        cbar (matplotlib.colorbar.Colorbar): Colorbar for intensity scale
        pixel_marker (list): Storage for pixel selection markers
        wcs (astropy.wcs.WCS): Sky WCS of the axes, or None for plain axes
        pixel_margins (bool): True after set_wcs, when the margins are fixed in pixels
        grid_on (bool): True while the RA/Dec grid is shown
        image_shape (tuple): (height, width) of the last image drawn, or None
    """

    # Axes position (left, bottom, width, height) as fractions of the figure, for plotters that
    # lay out their own axes (the 2D viewer and the map dialogs).
    _RECT_PLAIN = [0.08, 0.1, 0.70, 0.8]
    # Margins in pixels (left, bottom, right, top) for plotters that call set_wcs. The labels
    # need the same number of pixels at every figure size. The right margin holds the colorbar.
    _MARGINS_PLAIN = (10, 10, 100, 28)
    _MARGINS_GRID = (80, 40, 100, 28)

    def __init__(self, figure):
        """Initialize the slice plotter with custom axes positioning.

        Args:
            figure (matplotlib.figure.Figure): Figure to plot on.

        Returns:
            None
        """
        self.fig = figure
        # Clear any existing axes
        self.fig.clear()
        # Create new axes with specific position
        self.ax = self.fig.add_subplot(111)
        self.ax.set_position(self._RECT_PLAIN)
        self.im = None
        self.cbar = None
        self.pixel_marker = None
        self.wcs = None
        self.grid_on = False
        self.image_shape = None
        self.pixel_margins = False
        # Draw empty axis
        self.ax.set_xticks([])
        self.ax.set_yticks([])
        self.fig.canvas.draw()
        self.fig.canvas.mpl_connect('resize_event', self._on_resize)

    def _rect(self):
        """Axes position that keeps the pixel margins of the current grid state.

        Args:
            None

        Returns:
            rect (list): Left, bottom, width and height as fractions of the figure.
        """
        margins = self._MARGINS_GRID if self.grid_on else self._MARGINS_PLAIN
        # The figure size is in screen pixels, and a Retina screen has 2 of them for 1 margin pixel.
        ratio = self.fig.canvas.device_pixel_ratio
        left, bottom, right, top = (margin * ratio for margin in margins)
        width = max(self.fig.bbox.width, 1)
        height = max(self.fig.bbox.height, 1)
        # A figure smaller than its margins keeps a thin axes, not a negative size.
        return [left / width, bottom / height,
                max(1 - (left + right) / width, 0.01), max(1 - (bottom + top) / height, 0.01)]

    def _on_resize(self, event):
        """Keep the pixel margins after the canvas changes size.

        Args:
            event (matplotlib.backend_bases.ResizeEvent): Resize event of the canvas.

        Returns:
            None
        """
        if self.pixel_margins:
            self.ax.set_position(self._rect())

    def set_wcs(self, wcs):
        """Rebuild the axes so they can show the RA/Dec grid of a new cube.

        The old image, colorbar and grid are removed. The grid is off after this call.
        Plain axes are made when the WCS is missing or cannot make axes.

        Args:
            wcs (astropy.wcs.WCS): 2D celestial WCS of the cube, or None.

        Returns:
            error (str): Why no sky axes were made, or None when the axes show sky coordinates.
        """
        self.fig.clf()
        self.im = None
        self.cbar = None
        self.pixel_marker = None
        self.grid_on = False
        self.image_shape = None
        self.wcs = None
        self.pixel_margins = True

        error = None
        try:
            if wcs is None or not wcs.has_celestial:
                raise ValueError("This cube has no celestial WCS.")
            self.ax = self.fig.add_axes(self._rect(), projection=wcs)
            self.wcs = wcs
            hide_wcs_grid(self.ax)
        except Exception as exc:
            error = str(exc)
            self.ax = self.fig.add_axes(self._rect())
            self.ax.set_xticks([])
            self.ax.set_yticks([])
        return error

    def set_grid(self, on):
        """Show or hide the RA/Dec grid.

        The grid shows at the next draw when no image has been plotted yet.

        Args:
            on (bool): True to show the grid, False to hide it.

        Returns:
            None

        Raises:
            Exception: The error from astropy when the grid cannot be drawn. The grid stays off.
        """
        if self.wcs is None:
            raise ValueError("These axes have no sky WCS.")
        self.grid_on = on
        if self.image_shape is not None:
            try:
                self._decorate()
            except Exception:
                self.grid_on = False
                self._decorate()
                raise
        self.fig.canvas.draw_idle()

    def _decorate(self):
        """Apply the grid state to the axes: grid and labels on, or all off.

        Args:
            None

        Returns:
            None
        """
        if self.wcs is None:
            return
        if self.grid_on:
            apply_wcs_grid(self.ax, self.image_shape)
        else:
            hide_wcs_grid(self.ax)
        self.ax.set_position(self._rect())

    def plot_slice(self, image, title="", cmap=None, settings=None, flux_unit="", mask=None):
        """Plot a 2D slice image with colorbar, creating or updating it as
        needed (origin lower-left, 'magma' colormap by default).

        Args:
            image (numpy.ndarray): 2D array of intensity values.
            title (str): Title for the plot.
            cmap (str): Colormap name, or None to keep the current one.
            settings (ScaleSettings): Scale type, gamma, and color range, or
                None for Linear with an Auto range.
            flux_unit (str): Unit string for the flux/intensity values.
            mask (numpy.ndarray): Boolean array of the pixels that set the
                percentile range, or None for all finite pixels.

        Returns:
            None
        """
        # If axes are empty (or cleared), reset self.im
        if self.im is None or not self.ax.has_data():
            self.im = None

        norm, image = build_norm(image, settings or ScaleSettings(), mask)

        # First plot: create image and fixed colorbar
        self.image_shape = image.shape
        if self.im is None:
            # WCS axes are always new here (see set_wcs). Their clear() removes the frame and the grid.
            if self.wcs is None:
                self.ax.clear()
                self.ax.set_xticks([])
                self.ax.set_yticks([])
            self.ax.set_title(title)
            # Choose colormap: provided cmap or existing or default
            if cmap is None:
                cmap = getattr(self, 'current_cmap', 'magma')
            self.current_cmap = cmap
            self.im = self.ax.imshow(image, origin='lower', interpolation='nearest',
                                     cmap=cmap, norm=norm)
            self._decorate()

            # Create fixed colorbar using axes divider
            divider = make_axes_locatable(self.ax)
            cax = divider.append_axes("right", size="5%", pad=0.05, axes_class=Axes)
            try:
                self.cbar = self.fig.colorbar(self.im, cax=cax)
                # Set colorbar label with units if provided
                if flux_unit:
                    self.cbar.set_label(f"Flux / Intensity\n[{flux_unit}]")
                else:
                    self.cbar.set_label("Flux / Intensity")
            except Exception as e:
                print(f"Warning: Could not create colorbar: {e}")
                self.cbar = None

        else:
            # Update existing image
            self.im.set_data(image)
            self.im.set_norm(norm)
            # Update cmap if a new one is specified
            if cmap is not None:
                self.current_cmap = cmap
                try:
                    self.im.set_cmap(cmap)
                except Exception:
                    pass
            self.ax.set_title(title)
            if self.cbar is not None:
                self.cbar.update_normal(self.im)

        # Keep ticks off
        if self.wcs is None:
            self.ax.set_xticks([])
            self.ax.set_yticks([])

        # Redraw canvas
        self.fig.canvas.draw_idle()

    def set_cmap(self, cmap_name):
        """Update the colormap for the existing slice image.

        Args:
            cmap_name (str): Matplotlib colormap name to apply.

        Returns:
            None
        """
        self.current_cmap = cmap_name
        if self.im is not None:
            try:
                self.im.set_cmap(cmap_name)
                if self.cbar is not None:
                    self.cbar.update_normal(self.im)
            except Exception as e:
                print(f"Could not set colormap {cmap_name}: {e}")
        self.fig.canvas.draw_idle()

    def update_pixel_marker(self, x, y):
        """Update or create a marker (red +) showing the selected pixel,
        removing any existing marker first.

        Args:
            x (int): X coordinate of selected pixel.
            y (int): Y coordinate of selected pixel.

        Returns:
            None
        """
        if not hasattr(self.ax, 'pixel_marker'):
            self.ax.pixel_marker = []
        
        # Remove old markers
        for artist in self.ax.pixel_marker:
            artist.remove()
        self.ax.pixel_marker = []  # Clear the list after removing
        
        # Add new marker
        marker = self.ax.plot(x, y, 'r+', markersize=8, markeredgewidth=1.5)[0]
        self.ax.pixel_marker = [marker]  # Store only the new marker


def draw_map(fig, ax, shown, norm, cmap, title, cbar_label=None):
    """Draw one 2D map on an axes, with its title, pixel-axis labels and colorbar.
    Every map dialog and the PNG export use this function, so all maps look alike.

    Args:
        fig (matplotlib.figure.Figure): Figure that owns the axes and the colorbar.
        ax (matplotlib.axes.Axes): Axes to draw on.
        shown (numpy.ndarray): 2D array to display, from build_norm.
        norm (matplotlib.colors.Normalize): Norm from build_norm, or None.
        cmap (str or matplotlib.colors.Colormap): Colormap name or object.
        title (str): Axes title.
        cbar_label (str): Colorbar label, or None for no colorbar.

    Returns:
        im (matplotlib.image.AxesImage): The drawn image.
    """
    # 'nearest' keeps every data pixel a sharp square instead of blending neighbours.
    im = ax.imshow(shown, origin='lower', cmap=cmap, norm=norm, interpolation='nearest')
    ax.set_title(title, fontweight='bold')
    ax.set_xlabel("x [pixel]")
    ax.set_ylabel("y [pixel]")
    if cbar_label is not None:
        fig.colorbar(im, ax=ax).set_label(cbar_label)
    return im


# ---------------- Rotational diagram map: the maps of the results window ----------------

# Display box of the rotational diagram map: label -> (1T/T1 key, T2 key or None, colour-bar label).
# 2T draws T1/T2 as two side-by-side panels; a None hot_key stays single.
# {unit} is filled in by column_unit(): cm⁻² with a radius, molecules without.
ROT_DIAGRAM_MAP_PARAMS = [
    ("Temperature", "T", "T2", "T (K)"),
    ("Temperature error", "T_err", "T2_err", "dT (K)"),
    ("Column density", "Ncol", "Ncol2", "N_u ({unit})"),
    ("Column density error", "Ncol_err", "Ncol2_err", "dN_u ({unit})"),
    ("Lines used", "n_lines", None, "detections"),
    ("Fit mask", "status", None, "1 = fitted"),
]
# Parameters that count or flag pixels instead of measuring a quantity.
ROT_DIAGRAM_CATEGORICAL_KEYS = {"n_lines", "status"}



def rot_diagram_map_data(result, key):
    """
    Build the 2D array a parameter of a rotational diagram map shows: fitted pixels only,
    except "n_lines" (all pixels) and "status" (the binary fit mask).

    Args:
        result (dict): A rotational diagram map result
        key (str): Result dict key to plot

    Returns:
        data (np.ndarray): The map values, NaN where not fitted
    """
    from .rotational_diagram_map import STATUS_OK
    status = result["status"]
    if key == "status":
        return (status == STATUS_OK).astype(float)
    data = np.asarray(result[key], dtype=float)
    if key != "n_lines":
        data = np.where(status == STATUS_OK, data, np.nan)
    return data


def draw_rot_diagram_map_panel(fig, ax, result, key, title, cbar_label, settings, cmap):
    """
    Draw one map parameter of a rotational diagram map on `ax`, with its own colorbar.

    Args:
        fig (matplotlib.figure.Figure): Figure that owns the axes
        ax (matplotlib.axes.Axes): Target axes
        result (dict): A rotational diagram map result
        key (str): Result dict key to plot ("status" draws as binary)
        title (str): Axes title (overridden for "status")
        cbar_label (str): Colorbar label
        settings (ScaleSettings): This panel's own scale and color range
        cmap (str): Colormap name (overridden for "status")

    Returns:
        None
    """
    data = rot_diagram_map_data(result, key)
    if key == "status":
        cmap, title = "gray", "Fit mask  (white = fitted, black = no fit)"
    if key in ROT_DIAGRAM_CATEGORICAL_KEYS:
        settings = ScaleSettings()
    norm, shown = build_norm(data, settings)
    draw_map(fig, ax, shown, norm, cmap, title, cbar_label)


def draw_rot_diagram_map(fig, result, index, cmap, r_au, scale_t1=None, scale_t2=None):
    """
    Draw the selected map(s) of a rotational diagram map. In 2T mode, a T1/T2 parameter draws as
    two side-by-side panels. Lines used and Fit mask stay single always.

    Args:
        fig (matplotlib.figure.Figure): Figure to draw on. The function clears it first
        result (dict): A rotational diagram map result
        index (int): Index of the parameter in ROT_DIAGRAM_MAP_PARAMS
        cmap (str): Colormap name
        r_au (float): Emitting radius in au, or None, for the unit of the column density
        scale_t1 (ScaleSettings): Scale of the first panel, or None for Linear with an Auto range
        scale_t2 (ScaleSettings): Scale of the T2 panel, or None for Linear with an Auto range

    Returns:
        axes (tuple): (ax_left, ax_right) of the two panels, or (None, None) for a single panel
    """
    label, key, hot_key, cbar_label = ROT_DIAGRAM_MAP_PARAMS[index]
    cbar_label = cbar_label.format(unit=column_unit(r_au))
    scale_t1 = scale_t1 or ScaleSettings()
    scale_t2 = scale_t2 or ScaleSettings()
    fig.clear()
    # clear() drops the axes but not tight_layout()'s last spacing fix,
    # so repeated redraws keep tightening further -- reset it each time.
    fig.subplotpars = SubplotParams()

    if result.get("fit2t", False) and hot_key is not None:
        ax_left = fig.add_subplot(121)
        ax_right = fig.add_subplot(122)
        draw_rot_diagram_map_panel(fig, ax_left, result, key, f"{label} (T1, lower T)", cbar_label, scale_t1, cmap)
        draw_rot_diagram_map_panel(fig, ax_right, result, hot_key, f"{label} (T2, higher T)", cbar_label, scale_t2, cmap)
        axes = (ax_left, ax_right)
    else:
        ax = fig.add_subplot(111)
        # Lines used/Fit mask stay single-panel even in 2T mode (no
        # hot_key) -- T1's own scale covers that one panel.
        draw_rot_diagram_map_panel(fig, ax, result, key, label, cbar_label, scale_t1, cmap)
        axes = (None, None)
    fig.tight_layout()
    return axes


# ---------------- Flux map: the maps of the results window ----------------

def flux_map_view(kind, flux_map, detection_map, contam_flux_map, contam_detection_map, species_label, flux_unit_label):
    """
    Pick the 2D array, title, and colorbar label of one map of a flux map result.

    Args:
        kind (str): 'flux', 'detection', 'contam_flux' or 'contam_detection'
        flux_map (numpy.ndarray): 2D map of the integrated target-line flux
        detection_map (numpy.ndarray): 2D map of the number of detected target lines
        contam_flux_map (numpy.ndarray): 2D map of the contaminating-line flux, or None
        contam_detection_map (numpy.ndarray): 2D map of the number of detected contaminating lines, or None
        species_label (str): Species of the target lines, for example 'CO'
        flux_unit_label (str): Unit of the flux, as the plots show it

    Returns:
        result (tuple): (data, title, cbar_label, is_flux). is_flux is
            False for the two detection-count maps, which a scale cannot describe.
    """
    if kind == 'flux':
        return (flux_map, f"{species_label} Flux",
                f"Integrated {species_label} Flux ({flux_unit_label})", True)
    if kind == 'contam_flux':
        return (contam_flux_map, "Contaminating-Line Flux",
                f"Integrated Contam Flux ({flux_unit_label})", True)
    if kind == 'contam_detection':
        return (contam_detection_map.astype(float), "Contaminating Lines Detected",
                "Number of Lines", False)
    return (detection_map.astype(float), f"{species_label} Lines Detected",
            "Number of Lines", False)


def flux_map_percentile_mask(data, is_flux):
    """
    Pick the pixels that set the percentile range. A flux of exactly 0
    means no line was detected there, so it must not count.

    Args:
        data (numpy.ndarray): The 2D map on screen.
        is_flux (bool): True for a flux map, False for a detection count.

    Returns:
        mask (numpy.ndarray): Boolean array, or None to use every finite pixel.
    """
    if not is_flux:
        return None
    return np.isfinite(data) & (data != 0)


def draw_flux_pixel_spectrum(ax, cube, spectrum, result, wave_range, excluded_wavelengths,
                             species_label, x, y):
    """Draw the spectrum of one pixel of a flux map: the spectrum, the continuum and the target lines.
    The window of a clicked pixel and the API plot use this function.

    Args:
        ax (matplotlib.axes.Axes): Axes to draw on.
        cube (CubeData): The cube. It gives the wavelengths and the unit of a spectrum.
        spectrum (numpy.ndarray): Spectrum of the pixel, in the flux unit of the cube.
        result (dict): Result of extract_flux_from_spectrum for this spectrum.
        wave_range (tuple): (min, max) wavelength range of the flux map, or None.
        excluded_wavelengths (set): Lines left out of the map. They are drawn in gray.
        species_label (str): Species of the target lines.
        x (int): Pixel x.
        y (int): Pixel y.

    Returns:
        None
    """
    # The pipeline works on the cube values. A spectrum is shown in the spectrum unit (Jy).
    wavelength = cube.wavelength
    spectrum = cube.to_spectrum_units(spectrum)
    ax.plot(wavelength, spectrum, 'k-', label='Spectrum', linewidth=1.2, alpha=0.8)

    # Plot the actual fitted continuum trend, not just its mean; a
    # flat mean line would mislead once drawn across the full spectrum.
    continuum_curve = result.get('continuum_curve')
    if continuum_curve is not None and len(continuum_curve) > 0:
        ax.plot(continuum_curve['wave'], cube.to_spectrum_units(continuum_curve['continuum']), color='orange',
                linestyle='--', linewidth=1.8, label='Continuum', alpha=0.8)
    
    # Grayed out if deselected via the species dialog before the map
    # was computed; this only displays that exclusion, not a control.
    detected = result.get('detected_lines')
    if detected is not None:
        try:
            import pandas as pd
            if isinstance(detected, pd.DataFrame) and len(detected) > 0:
                detected_target = detected[
                    (detected['disposition'] == 1) &
                    (detected['line'] >= wave_range[0]) &
                    (detected['line'] <= wave_range[1])
                ]
                for idx, line_row in detected_target.iterrows():
                    line_wave = float(line_row['line'])
                    is_excluded = any(abs(line_wave - ew) < 0.001 for ew in excluded_wavelengths)
                    color = 'gray' if is_excluded else 'red'
                    alpha = 0.3 if is_excluded else 0.5
                    ax.axvline(line_wave, color=color, alpha=alpha, linewidth=1.5,
                               label=f'{species_label} Lines' if idx == detected_target.index[0] else '')
        except Exception as e:
            print(f"DEBUG: Error marking lines: {e}")
            pass  # Silently skip line marking if it fails
    
    # Zoom to the fitted wavelength range so it fills the plot instead of being a
    # sliver inside the full cube bandpass, and rescale y to that window too
    if wave_range:
        pad = 0.02 * (wave_range[1] - wave_range[0])
        xlo, xhi = wave_range[0] - pad, wave_range[1] + pad
        ax.set_xlim(xlo, xhi)
        wave_arr = np.asarray(getattr(wavelength, 'value', wavelength))
        visible = (wave_arr >= xlo) & (wave_arr <= xhi)
        y_visible = np.asarray(spectrum)[visible]
        y_visible = y_visible[np.isfinite(y_visible)]
        if len(y_visible) > 0:
            ylo, yhi = np.nanmin(y_visible), np.nanmax(y_visible)
            ypad = 0.1 * (yhi - ylo) if yhi > ylo else abs(yhi) * 0.1 or 1.0
            ax.set_ylim(ylo - ypad, yhi + ypad)

    ax.set_xlabel('Wavelength (μm)')
    ax.set_ylabel(spectrum_axis_label(cube))
    ax.set_title(f'Pixel ({x}, {y}) Spectrum', fontweight='bold')
    ax.grid(True, alpha=0.3)
    ax.legend()


def draw_flux_map(fig, view, cmap, settings=None):
    """
    Draw one map of a flux map result on a cleared figure, with its colorbar.

    Args:
        fig (matplotlib.figure.Figure): Figure to draw on. The function clears it first
        view (tuple): The result of flux_map_view
        cmap (str): Colormap name
        settings (ScaleSettings): Scale and color range of a flux map, or None for Linear with an Auto range

    Returns:
        ax (matplotlib.axes.Axes): The axes with the map
    """
    data, title, cbar_label, is_flux = view
    fig.clear()
    ax = fig.add_subplot(111)
    settings = settings if (is_flux and settings is not None) else ScaleSettings()
    norm, shown = build_norm(data, settings, flux_map_percentile_mask(data, is_flux))
    draw_map(fig, ax, shown, norm, cmap, title, cbar_label)
    return ax


# ---------------- Gaussian map: the maps of the results window ----------------

# Three fixed colors for the three states of the Fit Status map.
STATUS_COLORS = ['#e6e6e6', '#e8b021', '#2e9e5b']
# Parameters that flag pixels instead of measuring a quantity. A scale has no meaning for them.
GAUSSIAN_MAP_CATEGORICAL = ("Fit Status", "Success Mask")


def gaussian_map_parameter_units(flux_unit, wave_unit, header, lam_mid):
    """
    Give the unit label and the default colormap of every parameter of a Gaussian map.

    Args:
        flux_unit (str): Flux unit of the cube, for the Amplitude.
        wave_unit (str): Wavelength unit of the cube.
        header (astropy.io.fits.Header): Header of the cube, for the unit of the area.
        lam_mid (float): Middle of the fit window, for the conversion of the area.

    Returns:
        units (dict): parameter -> (unit_label, colormap) pairs.
    """
    from matplotlib.colors import ListedColormap
    from .unit_converter import gaussian_map_unit_labels
    # Ask unit_converter what the maps are in, not pattern-matched BUNIT:
    # that previously mislabeled units (e.g. an uppercased micron symbol).
    labels = gaussian_map_unit_labels(flux_unit, wave_unit, header=header, wavelength=lam_mid)
    wave_display = labels['wave']
    area_unit = labels['area']

    return {
        'Area (AUC)': (f'Area [{area_unit}]', 'viridis'),
        'Area Error': (f'Area error [{area_unit}]', 'viridis'),
        # Amplitude stays in the cube's cube flux unit -- not CGS-converted, unlike Area.
        'Amplitude': (f'Amplitude [{flux_unit}]', 'plasma'),
        # The mean of each pixel's baseline over the fit window. Native flux unit, like Amplitude.
        'Continuum': (f'Continuum [{flux_unit}]', 'magma'),
        'Center': (f'Center [{wave_display}]', 'twilight'),
        'Velocity': ('Velocity [km/s]', 'coolwarm'),
        'FWHM': (f'FWHM [{wave_display}]', 'cividis'),
        'chi2 (fit quality)': ('chi^2 [dimensionless]', 'RdYlGn_r'),
        # A ListedColormap rather than a name: three fixed colors for three states.
        # Picking a named colormap from the dropdown resamples it to three shades.
        'Fit Status': ('Outcome [0=no data, 1=upper limit, 2=detection]',
                       ListedColormap(STATUS_COLORS)),
        'Success Mask': ('Success [1=yes, 0=no]', 'gray'),
    }


def gaussian_map_view(param_name, results, units, velocity=None, rest_species=None, systemic_velocity=0.0):
    """
    Pick the 2D array, the title, the unit label and the default colormap of one parameter of a Gaussian map.

    Args:
        param_name (str): 'Area (AUC)', 'Area Error', 'Amplitude', 'Continuum', 'Center', 'Velocity',
            'FWHM', 'chi2 (fit quality)', 'Fit Status' or 'Success Mask'
        results (dict): The Gaussian map result
        units (dict): The result of gaussian_map_parameter_units
        velocity (numpy.ndarray): The velocity map in km/s, for 'Velocity'
        rest_species (str): Species of the rest line, for the title of the velocity map
        systemic_velocity (float): Systemic velocity in km/s, for the title of the velocity map

    Returns:
        view (tuple): (data, title, unit_label, default_cmap)
    """
    from .gaussian_fitter import fit_status_map, STATUS_NO_DATA
    unit_label, default_cmap = units[param_name]
    if param_name == "Area (AUC)":
        return results['area'], "Integrated Area Under Gaussian (AUC)", unit_label, default_cmap
    if param_name == "Area Error":
        return results['area_error'], "Area Error", unit_label, default_cmap
    if param_name == "Amplitude":
        return results['amplitude'], "Gaussian Peak Amplitude", unit_label, default_cmap
    if param_name == "Continuum":
        return results['continuum'], "Continuum (mean of the baseline over the fit window)", unit_label, default_cmap
    if param_name == "Center":
        return results['center'], "Gaussian Center Position", unit_label, default_cmap
    if param_name == "Velocity":
        title = f"Velocity vs. {rest_species} Rest Line"
        if systemic_velocity != 0.0:
            title += f", relative to systemic velocity {systemic_velocity:+.2f} km/s"
        return velocity, title, unit_label, default_cmap
    if param_name == "FWHM":
        return results['fwhm'], "Full Width at Half Maximum", unit_label, default_cmap
    if param_name == "chi2 (fit quality)":
        return results['chi2'], "Reduced chi^2 (approx 1 is good fit)", unit_label, default_cmap
    if param_name == "Fit Status":
        # A Left/Right region fit NaNs out everything outside the selection; those
        # pixels were never evaluated, which is the same as having no data here.
        data = np.nan_to_num(fit_status_map(results), nan=float(STATUS_NO_DATA))
        return data, "Fit Status (0=no data, 1=upper limit, 2=detection)", unit_label, default_cmap
    if param_name == "Success Mask":
        return results['is_detection'].astype(float), "Successful Fits (1=success, 0=failed)", unit_label, default_cmap
    raise ValueError(f"Unknown parameter: {param_name}")


def draw_gaussian_map(fig, ax, results, param_name, units, cmap_selection="Default", settings=None,
                      velocity=None, rest_species=None, systemic_velocity=0.0):
    """
    Draw one parameter of a Gaussian map on `ax`, with its colorbar. 'Residuals' draws the middle
    wavelength slice of the normalized residuals.

    Args:
        fig (matplotlib.figure.Figure): Figure that owns the axes
        ax (matplotlib.axes.Axes): Target axes
        results (dict): The Gaussian map result
        param_name (str): A name of gaussian_map_view, or 'Residuals'
        units (dict): The result of gaussian_map_parameter_units
        cmap_selection (str): A colormap name, or 'Default' for the colormap of the parameter
        settings (ScaleSettings): Scale and color range, or None for Linear with an Auto range
        velocity (numpy.ndarray): The velocity map in km/s, for 'Velocity'
        rest_species (str): Species of the rest line, for the title of the velocity map
        systemic_velocity (float): Systemic velocity in km/s, for the title of the velocity map

    Returns:
        unit_label (str): The label of the colorbar, or None for 'Residuals'
    """
    settings = settings or ScaleSettings()
    if param_name == "Residuals":
        if 'residuals_cube' in results:
            residual_cube = results['residuals_cube']
            # Show middle wavelength slice
            data = residual_cube[residual_cube.shape[0] // 2]
            cmap = 'seismic' if cmap_selection == "Default" else cmap_selection
            norm, data = build_norm(data, settings)
            draw_map(fig, ax, data, norm, cmap, "Residuals: (data - fit) / noise, middle wavelength of the fit window", "Residuals")
        else:
            # Fallback if residuals not in results
            data = np.zeros(results['is_detection'].shape)
            draw_map(fig, ax, data, None, 'gray', "Residuals (not computed)")
        return None
    data, title, unit_label, default_cmap = gaussian_map_view(
        param_name, results, units, velocity, rest_species, systemic_velocity)
    # Get selected colormap (use default if "Default" selected)
    cmap = default_cmap if cmap_selection == "Default" else cmap_selection
    norm, data = build_norm(data, ScaleSettings() if param_name in GAUSSIAN_MAP_CATEGORICAL else settings)
    # Plot with NaN handling
    draw_map(fig, ax, data, norm, cmap, title, unit_label)
    return unit_label


# ---------------- Line flux map: the PNG of Save Maps ----------------

def draw_line_flux_map(fig, flux_map, wavelength, cmap=None, settings=None):
    """
    Draw the flux map of one line of a rotational diagram on a figure, with its colorbar.
    The Save Maps button writes this plot as a PNG.

    Args:
        fig (matplotlib.figure.Figure): Figure to draw on
        flux_map (numpy.ndarray): 2D map of the flux of the line, in erg/s/cm2
        wavelength (float): Wavelength of the line in um, for the title
        cmap (str): Colormap name, or None for 'inferno'
        settings (ScaleSettings): Scale and color range, or None for Linear with an Auto range

    Returns:
        ax (matplotlib.axes.Axes): The axes with the map
    """
    from .unit_converter import cgs_flux_label
    ax = fig.add_subplot(111)
    norm, shown = build_norm(np.asarray(flux_map, dtype=float), settings or ScaleSettings())
    draw_map(fig, ax, shown, norm, cmap or "inferno", f"Flux @ {wavelength:.6f} um", f"Flux ({cgs_flux_label()})")
    fig.tight_layout()
    return ax


# ---------------- Pixel fit: the plot of the single-pixel inspector ----------------

# How much spectrum to show on either side of the fit window, as a fraction of the
# window width. Enough context to judge whether the endpoint baseline is sensible.
PIXEL_FIT_CONTEXT_PAD_FRACTION = 1.5


def draw_pixel_fit(fig, cube, wavelength, lam_min, lam_max, fit_results, row, col, flux_unit='', wave_unit='',
                   scale=1.0):
    """
    Draw the stored spectrum, baseline and fitted Gaussian of one pixel of a Gaussian map. Nothing is
    fitted again: the curve comes from the parameters that the map holds.

    Args:
        fig (matplotlib.figure.Figure): Figure to draw on. The function clears it first
        cube (numpy.ndarray): 3D data cube (n_wavelength, n_y, n_x)
        wavelength (array or Quantity): 1D wavelength array that matches the cube
        lam_min (float): One edge of the fit window (the order does not matter)
        lam_max (float): The other edge of the fit window
        fit_results (dict): The Gaussian map result
        row (int): Pixel row (y)
        col (int): Pixel column (x)
        flux_unit (str): Flux unit text for the axis label
        wave_unit (str): Wavelength unit text for the axis label
        scale (float): The number that turns cube values into flux_unit, CubeData.spectrum_scale

    Returns:
        drawn (dict): What the plot shows, for the numbers of the inspector: 'status', 'amplitude',
            'center', 'sigma', 'area', 'chi2_red', 'y_data', 'y_corrected', 'residuals', 'has_curve',
            'saved_fit' (baseline plus Gaussian, NaN where there is no curve) and 'wave_mask'
    """
    from astropy.stats import gaussian_sigma_to_fwhm
    from .gaussian_fitter import gaussian, calculate_baseline, pixel_fit_status, STATUS_DETECTION
    from .unit_converter import extract_value_from_quantity
    flux_unit = flux_unit or 'flux units'
    wave_unit = wave_unit or ''
    row, col = int(row), int(col)
    # Callers pass raw Left/Right click positions in either order; the fit
    # itself always used min/max.
    lam_min, lam_max = min(lam_min, lam_max), max(lam_min, lam_max)
    wavelength = extract_value_from_quantity(wavelength)
    wave_mask = (wavelength >= lam_min) & (wavelength <= lam_max)
    x_data = wavelength[wave_mask]
    spectrum = np.asarray(cube[:, row, col], dtype=np.float64) * scale
    y_data = spectrum[wave_mask]

    # The map keeps the amplitude in the unit of the cube. The area is already a flux.
    amplitude = fit_results['amplitude'][row, col] * scale
    center = fit_results['center'][row, col]
    # The map keeps the FWHM only. The Gaussian curve needs the sigma: FWHM = 2.3548 * sigma.
    sigma = fit_results['fwhm'][row, col] / gaussian_sigma_to_fwhm
    area = fit_results['area'][row, col]
    chi2_red = fit_results['chi2'][row, col]
    status = pixel_fit_status(fit_results, row, col)

    # Same endpoint-to-endpoint line the fitter subtracts -- local to the fit
    # window, not the continuum-subtraction tool, putting the Gaussian on a zero baseline.
    baseline = calculate_baseline(x_data[0], y_data[0], x_data[-1], y_data[-1], x_data, y_data)
    y_corrected = y_data - baseline

    # Only detections have stored parameters; every other outcome writes NaN.
    has_curve = (status == STATUS_DETECTION and
                 np.isfinite(amplitude) and np.isfinite(sigma) and np.isfinite(center))
    if has_curve:
        y_fit = gaussian(x_data, amplitude, center, sigma)
        residuals = y_corrected - y_fit
    else:
        y_fit = np.full_like(x_data, np.nan, dtype=float)
        residuals = np.full_like(x_data, np.nan, dtype=float)

    fig.clear()
    ax_data = fig.add_subplot(1, 1, 1)

    # Context: the surrounding spectrum, so the endpoint baseline can be judged
    # against what the line actually sits on.
    width = lam_max - lam_min
    pad = PIXEL_FIT_CONTEXT_PAD_FRACTION * width
    ctx_mask = (wavelength >= lam_min - pad) & (wavelength <= lam_max + pad)
    if np.count_nonzero(ctx_mask) > np.count_nonzero(wave_mask):
        ax_data.plot(wavelength[ctx_mask], spectrum[ctx_mask],
                     color='0.75', linewidth=1.0, zorder=1)
    ax_data.axvspan(lam_min, lam_max, color='0.92', zorder=0, label='Fit window')

    ax_data.plot(x_data, y_data, '-', color='k', linewidth=1.4,
                 label='Data', zorder=3)
    ax_data.plot(x_data, baseline, '--', color='tab:orange', linewidth=1.8,
                 label='Local baseline (window endpoints)', zorder=4)
    if has_curve:
        ax_data.plot(x_data, baseline + y_fit, '-', color='red', linewidth=2,
                     alpha=0.85, label='Baseline + Gaussian', zorder=5)
        ax_data.axvline(center, color='red', linestyle=':', linewidth=1.2, alpha=0.6)

    ax_data.set_xlabel(f'Wavelength [{wave_unit}]' if wave_unit else 'Wavelength')
    ax_data.set_ylabel(f'Flux [{flux_unit}]')
    ax_data.set_title(f'Pixel (x={col}, y={row})')
    ax_data.legend(loc='best', fontsize=8)
    ax_data.grid(True, alpha=0.3)
    ax_data.set_xlim(lam_min - pad, lam_max + pad)

    return {'status': status, 'amplitude': amplitude, 'center': center, 'sigma': sigma, 'area': area,
            'chi2_red': chi2_red, 'y_data': y_data, 'y_corrected': y_corrected, 'residuals': residuals,
            'has_curve': has_curve, 'saved_fit': baseline + y_fit, 'wave_mask': wave_mask}


# ---------------- Rotational diagram: the plots of the fit windows ----------------

def plot_rot_diagram(ax, plot_data, highlight=None):
    """
    Draw one rotational diagram on `ax`, the same style as show_results --
    one dashed 1T line, or both 2T components plus their combined curve.

    Args:
        ax (matplotlib.axes.Axes): Target axes
        plot_data (dict): The fitter's '_plot_data' (E_arr, y_arr, y_err,
            popt1, popt2)
        highlight (str): "T1" or "T2" to bold that component's line and
            legend entry -- which map panel a click came from, so it's
            unambiguous which temperature that panel was showing.

    Returns:
        None
    """
    from .rotational_diagram_h2_fitter import model_1T, model_2T
    e_arr = np.asarray(plot_data["E_arr"], dtype=float)
    y_arr = np.asarray(plot_data["y_arr"], dtype=float)
    y_err = np.asarray(plot_data["y_err"], dtype=float)
    popt1 = plot_data.get("popt1")
    popt2 = plot_data.get("popt2")

    ax.errorbar(e_arr, y_arr / np.log(10), yerr=y_err / np.log(10), fmt="o",
                color="black", markersize=6, capsize=4, zorder=3, label="Detection")
    if len(e_arr) > 1:
        e_fit = np.linspace(np.min(e_arr), np.max(e_arr), 200)
        if popt2 is not None:
            a1, t1, a2, t2 = popt2
            y_warm = a1 - e_fit / t1
            lw1 = 4.0 if highlight == "T1" else 2.5
            ax.plot(e_fit, y_warm / np.log(10), ":", linewidth=lw1, color="blue",
                    label=f"T1: {t1:.0f} K")
            y_hot = a2 - e_fit / t2
            lw2 = 4.0 if highlight == "T2" else 2.5
            ax.plot(e_fit, y_hot / np.log(10), ":", linewidth=lw2, color="orange",
                    label=f"T2: {t2:.0f} K")
            ax.plot(e_fit, model_2T(e_fit, *popt2) / np.log(10), "-", linewidth=3,
                    color="red", label="2-component model")
        elif popt1 is not None:
            ax.plot(e_fit, model_1T(e_fit, *popt1) / np.log(10), "--", linewidth=2, label="1T")
        ax.set_xlim(np.min(e_arr) - 500, np.max(e_arr) + 500)
    ax.set_xlabel("E_u (K)", fontsize=12, fontweight="bold")
    ax.set_ylabel("log(N_u / g_u)", fontsize=12, fontweight="bold")
    ax.grid(True, alpha=0.3, linestyle="--")
    legend = ax.legend(fontsize=10, loc="upper right")
    if highlight in ("T1", "T2"):
        for text in legend.get_texts():
            if text.get_text().startswith(highlight + ":"):
                text.set_fontweight("bold")


def draw_rot_diagram(fig, plot_data):
    """
    Draw the rotational diagram of a fit on a figure, as the Run Fit results window does: detections
    with error bars, upper limits as red arrows, and the 1T line or both 2T components with their sum.

    Args:
        fig (matplotlib.figure.Figure): Figure to draw on
        plot_data (dict): The fitter's '_plot_data' (E_arr, y_arr, y_err, popt1, popt2, and optionally is_ul_mask)

    Returns:
        ax (matplotlib.axes.Axes): The axes with the diagram
    """
    from .rotational_diagram_h2_fitter import model_1T, model_2T
    ax = fig.add_subplot(111)

    E_arr     = plot_data["E_arr"]
    y_arr     = plot_data["y_arr"]
    y_err     = plot_data["y_err"]
    is_ul     = plot_data.get("is_ul_mask", np.zeros(len(E_arr), dtype=bool))
    popt1     = plot_data["popt1"]
    popt2     = plot_data["popt2"]

    # Convert ln -> log10
    y_arr_log10 = y_arr / np.log(10)
    # y_err is fractional (dNu/Nu), convert to log10 scale
    y_err_log10 = y_err / np.log(10)

    det = ~is_ul

    # Detections -- black circles with error bars
    if np.any(det):
        ax.errorbar(E_arr[det], y_arr_log10[det], yerr=y_err_log10[det],
                    fmt='o', color='black', markersize=6, capsize=4, zorder=3,
                    label='Detection')

    # Upper limits -- red downward arrows, no error bar
    if np.any(is_ul):
        ax.errorbar(E_arr[is_ul], y_arr_log10[is_ul], yerr=0.15,
                    fmt='v', color='red', markersize=8,
                    uplims=True, zorder=3, label='Upper limit')

    # Generate fit lines
    E_fit = np.linspace(np.min(E_arr), np.max(E_arr), 200)
    ax.set_xlim(np.min(E_arr) - 500, np.max(E_arr) + 500)

    is_2T = popt2 is not None

    # Show 1T line only if NOT doing 2T fit
    if popt1 is not None and not is_2T:
        y1T = model_1T(E_fit, *popt1)
        ax.plot(E_fit, y1T / np.log(10), '--', linewidth=2, label='1T')

    # 2T: show two component lines AND combined curve
    if popt2 is not None:
        a1_2, T1_2, a2_2, T2_2 = popt2

        y_comp1 = a1_2 - E_fit / T1_2
        ax.plot(E_fit, y_comp1 / np.log(10), ':', linewidth=2.5,
                color='blue', label=f'T1: {T1_2:.0f} K')

        y_comp2 = a2_2 - E_fit / T2_2
        ax.plot(E_fit, y_comp2 / np.log(10), ':', linewidth=2.5,
                color='orange', label=f'T2: {T2_2:.0f} K')

        y2T = model_2T(E_fit, *popt2)
        ax.plot(E_fit, y2T / np.log(10), '-', linewidth=3,
                color='red', label='2-component model')

    ax.tick_params(axis='both', which='major', labelsize=11)
    ax.tick_params(axis='both', which='minor', labelsize=10)
    ax.set_xlabel('E_u (K)', fontsize=12, fontweight='bold')
    ax.set_ylabel('log(N_u / g_u)', fontsize=12, fontweight='bold')
    ax.grid(True, alpha=0.3, linestyle='--')
    ax.legend(fontsize=10, loc='upper right')
    # The margins follow the tick labels and the window size, so no label is cut off.
    fig.set_layout_engine("tight")
    return ax
