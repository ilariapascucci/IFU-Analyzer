"""
Superimposition
Windows that draw contours and colormap images over one base image. Batch Superimposition
reads 2D FITS files that the user picks in the window. Pair Superimposition uses the two
images of the viewer panels, with the Left panel as the base, and shows the result in its own
window like Batch does. The panels do not change. Each table row is one
layer. Row 1 is the base image, and every other row is placed on it by its sky coordinates.
A row can have a shift in RA and Dec, to correct a pointing offset of its instrument.
Each image keeps its own pixel shapes and values. No pixel values are averaged.
"""

import math
import os
from dataclasses import dataclass, field, replace

import matplotlib
import numpy as np
from astropy.io import fits
from astropy.wcs.utils import pixel_to_pixel
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.backends.backend_qt5agg import NavigationToolbar2QT as NavigationToolbar
from matplotlib.figure import Figure
from PyQt5.QtCore import Qt, QTimer
from PyQt5.QtGui import QColor
from PyQt5.QtWidgets import (
    QApplication, QComboBox, QDialog, QDoubleSpinBox, QHBoxLayout, QHeaderView,
    QInputDialog, QLabel, QLineEdit, QMessageBox, QPushButton, QSpinBox, QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget
)

from .file_dialogs import open_file_names
from .gui_sizing import fit_to_screen
from .icon_loader import set_button_icon
from .scale_dialog import ScaleDialog, ScaleSettings, build_norm
from .unit_converter import clean_flux_unit, sky_wcs_problem
from .utils import (check_levels_inside_data, contour_levels, header_shift, make_2d_wcs, rotated_grid,
                    select_2d_image, shifted_wcs, wcs_footprints_overlap)
from .visualization import apply_wcs_grid

MODE_CONTOUR = "Contour"
MODE_IMAGE = "Image"
BASE_CMAP = "magma"
SUPERIMPOSITION_CMAP = "hot"
CONTOUR_COLORS = ["red", "white", "gray", "black", "cyan", "yellow", "lime", "magenta", "orange", "blue", "green"]
LINE_STYLES = ["solid", "dashed", "dotted", "dashdot"]
COLORMAPS = [
    "magma", "inferno", "plasma", "viridis", "cividis", "gray", "cubehelix",
    "turbo", "twilight", "twilight_shifted", "Spectral", "RdBu", "coolwarm",
    "hot", "cool", "Blues", "Greens", "Reds",
    "Pure Red", "Pure Green", "Pure Blue",
]
# Black to the full color: (0, 0, 0) to (255, 0, 0), (0, 255, 0) or (0, 0, 255).
# The ColorBrewer maps Reds, Greens and Blues go from near white to a dark shade instead.
for _name, _color in (("Pure Red", (1, 0, 0)), ("Pure Green", (0, 1, 0)), ("Pure Blue", (0, 0, 1))):
    if _name not in matplotlib.colormaps:
        matplotlib.colormaps.register(LinearSegmentedColormap.from_list(_name, [(0, 0, 0), _color]))
CONTOUR_ALPHA = 0.8
# Points along the long side of the fine grid that draws an image on a frame that is not its own.
FINE_GRID_POINTS = 1600
# Layers stack in table order below drawing level 1, so the region of a panel stays on top.
LAYER_ZORDER_STEP = 0.001
COLUMNS = ["#", "Mode", "Source", "Color", "Line Style", "Thickness", "Levels (σ)", "Sigma",
           "Colormap", "Scale", "Alpha", 'Shift RA (")', 'Shift Dec (")', "Rotation", "View", ""]
COL_NUM, COL_MODE, COL_SOURCE, COL_COLOR, COL_STYLE, COL_THICK, COL_LEVELS, COL_SIGMA, \
    COL_CMAP, COL_SCALE, COL_ALPHA, COL_RA_SHIFT, COL_DEC_SHIFT, COL_ROTATION, COL_VIEW, \
    COL_DELETE = range(len(COLUMNS))


@dataclass
class SuperimpositionRow:
    """The settings of one superimposed layer.

    Args:
        mode (str): 'Contour' or 'Image'.
        source (str): Path of the FITS file that supplies the data. In Pair Superimposition,
            'left' or 'right' for the panel that supplies the data.
        color (str): Contour line color. Used by Contour only.
        line_style (str): Contour line style. Used by Contour only.
        thickness (float): Contour line width. Used by Contour only.
        levels (str): Comma-separated sigma levels. Used by Contour only.
        sigma (str): Sigma typed by the user, or '' for the automatic value.
        cmap (str): Matplotlib colormap name. Used by Image only.
        scale (ScaleSettings): Scale and color range. Used by Image only.
        alpha (float): Image opacity from 0.1 to 1.0. Used by Image only.
        contour_alpha (float): Contour line opacity from 0.1 to 1.0. Used by Contour only.
        rotation (float): Rotation of the figure in degrees. A positive value is clockwise.
            Only row 1 can have one. The other rows are placed on row 1 and turn with it.
        ra_shift (float): Move of the layer to the east on the sky, in arcseconds. Not for row 1.
        dec_shift (float): Move of the layer to the north on the sky, in arcseconds. Not for row 1.
    """

    mode: str = MODE_CONTOUR
    source: str = ""
    color: str = "red"
    line_style: str = "solid"
    thickness: float = 1.5
    levels: str = "3, 5, 10"
    sigma: str = ""
    cmap: str = SUPERIMPOSITION_CMAP
    scale: ScaleSettings = field(default_factory=ScaleSettings)
    alpha: float = 0.5
    contour_alpha: float = CONTOUR_ALPHA
    rotation: float = 0.0
    ra_shift: float = 0.0
    dec_shift: float = 0.0


def load_superimposition_image(path):
    """Read the first 2D image of a FITS file, with its header and sky WCS.

    The file must hold an image with two axes and a sky WCS. A cube cannot be used here.
    The image is read into memory, so the file is closed when this function returns.

    Args:
        path (str): Path of the FITS file.

    Returns:
        image (dict): The keys image (numpy.ndarray), wcs (astropy.wcs.WCS),
            header (astropy.io.fits.Header) and filename (str, without the folder).

    Raises:
        ValueError: The file has no 2D image, or the image has no sky WCS.
        OSError: The file cannot be read as FITS.
    """
    name = os.path.basename(path)
    with fits.open(path) as hdul:
        try:
            found = select_2d_image(hdul)
        except ValueError:
            raise ValueError(f"{name} has no 2D image.")
        data = found["image"].astype(float)
        header = found["header"]
    problem = sky_wcs_problem(header)
    if problem is not None:
        raise ValueError(f"{name} has no sky WCS. {problem}")
    wcs = make_2d_wcs(header)
    if wcs is None or not wcs.has_celestial:
        raise ValueError(f"{name} has no sky WCS.")
    return {"image": data, "wcs": wcs, "header": header, "filename": name}


def _base_row(rows):
    """Return the first row, which is the base image, after a check of the rows.

    Args:
        rows (list): SuperimpositionRow objects, from the bottom layer to the top layer.

    Returns:
        base_row (SuperimpositionRow): The first row.

    Raises:
        ValueError: There is no row, or the first row is not an Image row.
    """
    if not rows:
        raise ValueError("There is no row to draw.")
    if rows[0].mode != MODE_IMAGE:
        raise ValueError("Row 1 is the base image. It must be an Image row.")
    return rows[0]


def rotated_frame(source, angle):
    """Give the grid of a turned figure: the WCS and the size of an image after a rotation.

    No pixel value is turned. _draw_image reads each value from the original image, so the
    image of the result is empty when angle is not 0.

    Args:
        source (dict): Image data with the keys image, wcs, header and filename, as
            load_superimposition_image returns it.
        angle (float): Rotation in degrees. A positive value turns the figure clockwise as drawn.

    Returns:
        frame (dict): The same keys as source. It is source itself when angle is 0.
    """
    if not angle:
        return source
    wcs_in = source["wcs"].celestial if source["wcs"].pixel_n_dim > 2 else source["wcs"]
    wcs_out, shape_out = rotated_grid(source["image"].shape, wcs_in, angle)
    return {**source, "image": np.full(shape_out, np.nan), "wcs": wcs_out}


def shifted_source(source, ra_shift, dec_shift):
    """Move an image on the sky for a figure. Only the WCS changes, so the pixel values, the
    file and the header stay the same. See shifted_wcs for the meaning of the shift.

    Args:
        source (dict): Image data with the keys image, wcs, header and filename.
        ra_shift (float): Move to the east in arcseconds.
        dec_shift (float): Move to the north in arcseconds.

    Returns:
        shifted (dict): The same keys as source. It is source itself when both shifts are 0.
    """
    if not ra_shift and not dec_shift:
        return source
    return {**source, "wcs": shifted_wcs(source["wcs"], ra_shift, dec_shift)}


def _note_shifts(ax, images, numbered_rows):
    """Write the shifts on the axes, so a figure never hides that a layer was moved.

    Args:
        ax (matplotlib.axes.Axes): Axes that show the layers.
        images (dict): Image data, keyed by the source of a row. A header can record a shift.
        numbered_rows (list): Tuples of a row number and its SuperimpositionRow.

    Returns:
        artists (list): The text, or an empty list when nothing was shifted.
    """
    lines = []
    for number, row in numbered_rows:
        for name, (ra, dec) in ((f"Row {number} image", header_shift(images[row.source]["header"])),
                                (f"Row {number}", (row.ra_shift, row.dec_shift))):
            if ra or dec:
                lines.append(f'{name}: RA {ra:+.3f}", Dec {dec:+.3f}"')
    if not lines:
        return []
    return [ax.text(0.02, 0.02, "\n".join(["Shifted from WCS"] + lines), transform=ax.transAxes,
                    ha="left", va="bottom", fontsize=8, color="white", zorder=20,
                    bbox={"facecolor": "black", "alpha": 0.6, "edgecolor": "none"})]


def _row_levels(source, row, label):
    """Give the contour levels of one row, and stop when one of them cannot be drawn.

    Args:
        source (dict): Image data with the keys image, wcs, header and filename.
        row (SuperimpositionRow): Contour row with the levels and the sigma.
        label (str): Name of the row in the error message, for example 'Row 2'.

    Returns:
        levels (list): Pixel values of the lines.

    Raises:
        ValueError: The levels or the sigma are wrong, or a level is outside the data of the image.
    """
    try:
        levels = contour_levels(source["image"], row.levels, row.sigma)
        check_levels_inside_data(source["image"], levels)
    except ValueError as error:
        raise ValueError(f"{label}: {error}")
    return levels


def check_layers(images, rows, base_shift_allowed=False):
    """Check the rows before anything is drawn, so a refused figure changes nothing.

    A row above row 1 is placed by its sky coordinates, so it cannot turn by itself, and it must
    share sky area with row 1. Row 1 cannot be shifted in Batch Superimposition, because the shifts of
    the other rows are measured from it. Pair Superimposition lets row 1 carry the shift of its panel.
    Every contour level must be inside its data.

    Args:
        images (dict): Image data, keyed by the source of a row.
        rows (list): SuperimpositionRow objects, from the base layer to the top layer.
        base_shift_allowed (bool): True when row 1 may have a shift.

    Returns:
        None

    Raises:
        ValueError: Row 1 has a shift and base_shift_allowed is False, a shift is not a finite
            number, a row after row 1 has a rotation, a Contour row has levels that cannot be
            drawn, a row has no sky area in common with row 1, or the shift record of a header
            is not a number.
    """
    for number, row in enumerate(rows, start=1):
        try:
            header_shift(images[row.source]["header"])
        except ValueError as error:
            raise ValueError(f"Row {number}: {error}")
    if rows and not base_shift_allowed and (rows[0].ra_shift or rows[0].dec_shift):
        raise ValueError("Row 1: the base image cannot be shifted, because the shifts of the other rows "
                         "are measured from it. Set row 1 to 0 and shift the other rows.")
    if rows and not np.isfinite([rows[0].ra_shift, rows[0].dec_shift]).all():
        raise ValueError("Row 1: the shift must be a number of arcseconds.")
    for number, row in enumerate(rows[1:], start=2):
        if not np.isfinite([row.ra_shift, row.dec_shift]).all():
            raise ValueError(f"Row {number}: the shift must be a number of arcseconds.")
        if row.rotation:
            raise ValueError(f"Row {number}: rotation is not possible over the base image, because each layer "
                             f"is placed by its sky coordinates. Set row {number} to 0\u00b0. "
                             "To turn the whole figure, rotate row 1.")
        if row.mode == MODE_CONTOUR:
            _row_levels(images[row.source], row, f"Row {number}")
        base = shifted_source(images[rows[0].source], rows[0].ra_shift, rows[0].dec_shift)
        source = shifted_source(images[row.source], row.ra_shift, row.dec_shift)
        if not wcs_footprints_overlap(base["wcs"], base["image"].shape, source["wcs"], source["image"].shape):
            raise ValueError(f"Row {number}: the source image has no sky area in common with the base image.")


def _draw_contour_row(ax, source, row, label, **kwargs):
    """Draw the contour lines of one row on axes.

    Args:
        ax (matplotlib.axes.Axes): Axes to draw on.
        source (dict): Image data with the keys image, wcs, header and filename.
        row (SuperimpositionRow): Contour row with the line settings.
        label (str): Name of the row in error messages, for example 'Row 2'.
        **kwargs: More arguments for ax.contour, for example the transform.

    Returns:
        artist (matplotlib.contour.QuadContourSet): The contour set.

    Raises:
        ValueError: The levels or the sigma are wrong, or a level is outside the data of the image.
    """
    return ax.contour(source["image"], levels=_row_levels(source, row, label), colors=[row.color],
                      linestyles=row.line_style, linewidths=row.thickness, alpha=row.contour_alpha, **kwargs)


def _draw_image(ax, source, row, frame, zorder=0):
    """Draw the image of one row at its place on the sky, with its own pixel shapes.

    Each point of a fine grid takes the value of the source pixel that holds it. So a pixel
    keeps its size, angle and value, and no values are averaged.

    Args:
        ax (matplotlib.axes.Axes): WCS axes of the figure or the panel.
        source (dict): Image data with the keys image, wcs, header and filename.
        row (SuperimpositionRow): Image row with the colormap, scale and opacity.
        frame (dict): Image data whose WCS and size are the grid of the axes.
        zorder (float): Drawing level. A higher level covers a lower one.

    Returns:
        artist (matplotlib.image.AxesImage): The drawn image.
    """
    norm, shown = build_norm(source["image"], row.scale)
    ny, nx = frame["image"].shape
    if source is not frame:
        fine = max(2, math.ceil(FINE_GRID_POINTS / max(ny, nx)))
        x, y = np.meshgrid((np.arange(nx * fine) + 0.5) / fine - 0.5, (np.arange(ny * fine) + 0.5) / fine - 0.5)
        source_x, source_y = pixel_to_pixel(frame["wcs"], source["wcs"], x, y)
        column = np.floor(source_x + 0.5)
        line = np.floor(source_y + 0.5)
        inside = (column >= 0) & (column < shown.shape[1]) & (line >= 0) & (line < shown.shape[0])
        sampled = np.full(x.shape, np.nan)
        sampled[inside] = shown[line[inside].astype(int), column[inside].astype(int)]
        shown = sampled
    return ax.imshow(shown, origin="lower", cmap=row.cmap, norm=norm, alpha=row.alpha,
                     interpolation="nearest", aspect="equal", extent=(-0.5, nx - 0.5, -0.5, ny - 0.5), zorder=zorder)


def _check_has_values(source, number):
    """Stop when an image of an Image row has nothing to draw.

    Args:
        source (dict): Image data with the keys image, wcs, header and filename.
        number (int): Row number, for the error message.

    Returns:
        None

    Raises:
        ValueError: The image has no finite pixel.
    """
    if not np.isfinite(source["image"]).any():
        raise ValueError(f"Row {number}: the source image has no finite pixel.")


def _draw_layer(ax, images, frame, row, number):
    """Draw one row above row 1, at the place that its sky coordinates and its shift give.

    A Contour row and an Image row both use the WCS and the pixels of their own source.
    The row number sets the drawing level, so each row covers the rows above it in the table.

    Args:
        ax (matplotlib.axes.Axes): WCS axes of the figure or the panel.
        images (dict): Image data, keyed by the source of a row.
        frame (dict): Image data whose WCS and size are the grid of the axes.
        row (SuperimpositionRow): Row to draw.
        number (int): Row number, for the drawing level and the error messages.

    Returns:
        artist (matplotlib.artist.Artist): The image or the contour set.

    Raises:
        ValueError: The row has wrong settings.
    """
    source = shifted_source(images[row.source], row.ra_shift, row.dec_shift)
    zorder = number * LAYER_ZORDER_STEP
    if row.mode == MODE_CONTOUR:
        return _draw_contour_row(ax, source, row, f"Row {number}", transform=ax.get_transform(source["wcs"]),
                                 zorder=zorder)
    _check_has_values(source, number)
    return _draw_image(ax, source, row, frame, zorder)


def draw_layers(ax, images, rows):
    """Draw every row after the first one on axes that already show the base image.

    The first row is not drawn here. The rotation of row 1 turns the grid of the axes.
    A note on the axes gives every shift. Call check_layers first.

    Args:
        ax (matplotlib.axes.Axes): WCS axes that show the base image.
        images (dict): Image data, keyed by the source of a row. Each value is a dict with
            the keys image, wcs, header and filename, as load_superimposition_image returns it.
        rows (list): SuperimpositionRow objects, from the base layer to the top layer.

    Returns:
        artists (list): The images, the contour sets and the shift note that were drawn.

    Raises:
        ValueError: There is no row, the first row is not an Image row, or a row has wrong
            settings.
    """
    base_row = _base_row(rows)
    base = shifted_source(images[base_row.source], base_row.ra_shift, base_row.dec_shift)
    frame = rotated_frame(base, base_row.rotation)
    artists = [_draw_layer(ax, images, frame, row, number) for number, row in enumerate(rows[1:], start=2)]
    return artists + _note_shifts(ax, images, list(enumerate(rows, start=1)))


def _set_frame(ax, shape):
    """Show exactly the grid of the figure, with the RA and Dec labels and no grid lines.

    Args:
        ax (matplotlib.axes.Axes): WCS axes of the figure.
        shape (tuple): Height and width of the grid in pixels, as (ny, nx).

    Returns:
        None
    """
    ny, nx = shape
    apply_wcs_grid(ax, shape, grid=False)
    ax.set_xlim(-0.5, nx - 0.5)
    ax.set_ylim(-0.5, ny - 0.5)
    ax.set_aspect("equal")


def _add_colorbar(fig, ax, artist, header):
    """Add a color bar for an image, with the flux unit of its header.

    Args:
        fig (matplotlib.figure.Figure): Figure that holds the image.
        ax (matplotlib.axes.Axes): Axes of the image.
        artist (matplotlib.image.AxesImage): The image.
        header (astropy.io.fits.Header): Header of the image, or None.

    Returns:
        None
    """
    cbar = fig.colorbar(artist, ax=ax, fraction=0.046, pad=0.04)
    unit_text = clean_flux_unit(header["BUNIT"]) if header is not None and "BUNIT" in header else ""
    cbar.set_label(f"Flux / Intensity\n[{unit_text}]" if unit_text else "Flux / Intensity")


def draw_superimposition(fig, images, rows, base_shift_allowed=False):
    """Draw the rows on a new figure. The first row is the base image, and each next row goes on top.

    The base row sets the frame of the figure and its rotation. A rotation turns only the
    frame, so no pixel value changes. The other rows are drawn by draw_layers.

    Args:
        fig (matplotlib.figure.Figure): Figure to draw on. It is cleared first.
        images (dict): Image data, keyed by the source of a row. Each value is a dict with
            the keys image, wcs, header and filename, as load_superimposition_image returns it.
        rows (list): SuperimpositionRow objects, from the bottom layer to the top layer.
        base_shift_allowed (bool): True when row 1 may have a shift, as in Pair Superimposition.

    Returns:
        None

    Raises:
        ValueError: There is no row, the first row is not an Image row, a row has wrong
            settings, or check_layers refuses a row.
    """
    check_layers(images, rows, base_shift_allowed)
    base_row = _base_row(rows)
    base = shifted_source(images[base_row.source], base_row.ra_shift, base_row.dec_shift)
    # The frame gives only the grid. The values drawn are not turned.
    frame = rotated_frame(base, base_row.rotation)

    fig.clear()
    ax = fig.add_subplot(111, projection=frame["wcs"])
    _add_colorbar(fig, ax, _draw_image(ax, base, base_row, frame), base["header"])
    draw_layers(ax, images, rows)
    _set_frame(ax, frame["image"].shape)
    ax.set_title(base["filename"] if len(rows) == 1 else f"Base: {base['filename']}", fontsize=9)


def draw_row_view(fig, images, rows, number, base_shift_allowed=False):
    """Draw one row alone, on its own sky coordinates, so all of its image shows.

    Row 1 does not set the place or the angle of the figure. A shift of the row moves its
    coordinates, and a note gives it. View of row 1 uses the rotation of the figure.

    Args:
        fig (matplotlib.figure.Figure): Figure to draw on. It is cleared first.
        images (dict): Image data, keyed by the source of a row, as draw_superimposition reads it.
        rows (list): All SuperimpositionRow objects of the table.
        number (int): Number of the row to draw, from 1.
        base_shift_allowed (bool): True when row 1 may have a shift, as in Pair Superimposition.

    Returns:
        None

    Raises:
        ValueError: The row has wrong settings, or its image has no finite pixel.
    """
    base_row = _base_row(rows)
    if number == 1:
        draw_superimposition(fig, images, [base_row], base_shift_allowed)
        return
    row = rows[number - 1]
    source = shifted_source(images[row.source], row.ra_shift, row.dec_shift)

    fig.clear()
    ax = fig.add_subplot(111, projection=source["wcs"])
    if row.mode == MODE_CONTOUR:
        _draw_contour_row(ax, source, row, f"Row {number}")
    else:
        _check_has_values(source, number)
        _add_colorbar(fig, ax, _draw_image(ax, source, row, source), source["header"])
    _note_shifts(ax, images, [(number, row)])
    _set_frame(ax, source["image"].shape)
    ax.set_title(source["filename"], fontsize=9)


class SuperimpositionResultWindow(QWidget):
    """Window that shows one superimposition figure. The toolbar saves it as an image."""

    def __init__(self, title, images, rows, number=None, parent=None, base_shift_allowed=False):
        """Draw the rows and show them in a window with a toolbar.

        Args:
            title (str): Window title.
            images (dict): Image data, as draw_superimposition reads it.
            rows (list): SuperimpositionRow objects. The first one is the base image.
            number (int): Number of the one row to draw, or None to draw all rows.
            parent (QWidget): Parent widget, or None.
            base_shift_allowed (bool): True when row 1 may have a shift, as in Pair Superimposition.

        Returns:
            None

        Raises:
            ValueError: The rows cannot be drawn. The message says why.
        """
        super().__init__(parent, Qt.Window)
        self.setWindowTitle(title)
        self.fig = Figure(figsize=(7, 6))
        if number is None:
            draw_superimposition(self.fig, images, rows, base_shift_allowed)
        else:
            draw_row_view(self.fig, images, rows, number, base_shift_allowed)
        canvas = FigureCanvas(self.fig)
        layout = QVBoxLayout(self)
        layout.addWidget(NavigationToolbar(canvas, self))
        layout.addWidget(canvas)
        fit_to_screen(self, 760, 700)
        canvas.draw()


class SuperimpositionWindow(QDialog):
    """Batch Superimposition: a table of layers from the base image to the top layer, with files
    that the user picks, a View link per row, and Produce, which shows the result in a new window."""

    TITLE = "Batch Superimposition"
    INFO = ("+ Add FITS Files selects one or more 2D FITS files. Each file becomes an Image row. Row 1 is the base image. "
            "Every other row is placed on row 1 by its sky coordinates (WCS), whatever the orientation of its file. "
            "Each image keeps its own pixel size. "
            "Shift RA and Shift Dec move a row to the east and to the north, in arcseconds. "
            "Each next row goes on top of the rows above it. Drag the = of a row, or type a new number in the # column, to change the order. "
            "Change the Mode of a row to Contour to draw lines at sigma levels of its file instead "
            "of a colormap. Alpha is the opacity of a layer. Rotation turns the whole figure. Set it in row 1, "
            "and the other rows follow it. "
            "Double-click View to show one row alone, on its own sky coordinates. The trash button removes "
            "a row. Produce shows all rows together.")
    # Pair Superimposition sets this to True, so that row 1 carries the shift of the left panel.
    BASE_SHIFT_ALLOWED = False

    def __init__(self, parent=None):
        """Build the window with an empty table. The window reads no image from the viewer.

        Args:
            parent (QWidget): Parent widget, or None.

        Returns:
            None
        """
        super().__init__(parent)
        self.setWindowTitle(self.TITLE)
        self.setWindowFlag(Qt.WindowMaximizeButtonHint, True)
        self.images = {}
        self.rows = []
        self.result_windows = []
        # One rotation for the whole figure. It stays with the position of row 1 when rows move.
        self.figure_rotation = 0.0

        layout = QVBoxLayout(self)
        info = QLabel(self.INFO)
        info.setWordWrap(True)
        layout.addWidget(info)

        # Sorting stays off. The rows are layers, and their order is the drawing order.
        self.table = QTableWidget(0, len(COLUMNS))
        self.table.setHorizontalHeaderLabels(COLUMNS)
        self.table.setSortingEnabled(False)
        self.table.setSelectionMode(QTableWidget.NoSelection)
        self.table.setEditTriggers(QTableWidget.NoEditTriggers)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        self.table.horizontalHeader().setSectionResizeMode(COL_SOURCE, QHeaderView.Stretch)
        # The same cell padding as the table of the rotational diagram window.
        self.table.setStyleSheet(
            "QTableWidget::item { padding: 2px 6px; } "
            "QHeaderView::section { padding: 2px 6px; }"
        )
        self.table.itemDoubleClicked.connect(self._on_item_double_clicked)
        # A cell widget takes the mouse, so a row moves by its number in the left header.
        row_header = self.table.verticalHeader()
        row_header.setSectionsMovable(True)
        row_header.setToolTip("Drag the = to move the row, or type a new number in the # column.")
        row_header.sectionMoved.connect(lambda *_: QTimer.singleShot(0, self._apply_row_order))
        layout.addWidget(self.table, 1)

        bottom = QHBoxLayout()
        self.add_row_btn = QPushButton("+ Add FITS Files")
        self.add_row_btn.setToolTip("Select one or more 2D FITS files. Each file becomes an Image row at the bottom.")
        self.add_row_btn.clicked.connect(self._add_row)
        bottom.addWidget(self.add_row_btn)
        bottom.addStretch(1)
        self.produce_btn = QPushButton("Produce")
        self.produce_btn.setToolTip("Draw all rows in one window, from the base image to the top row.")
        self.produce_btn.clicked.connect(self._produce)
        bottom.addWidget(self.produce_btn)
        layout.addLayout(bottom)

        fit_to_screen(self, 1600, 420)

    def _add_row(self):
        """Ask for FITS files and add one Image row at the bottom for each file.
        The same file can have more than one row. A file that cannot be read is reported
        by name, and the other files are still added.

        Args:
            None

        Returns:
            None
        """
        paths, _ = open_file_names(self, "Select 2D FITS Files",
                                                filter="FITS files (*.fits *.fz *.fit)")
        failed = []
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            for path in paths:
                if path not in self.images:
                    try:
                        self.images[path] = load_superimposition_image(path)
                    except (ValueError, OSError) as error:
                        failed.append(f"{os.path.basename(path)}: {error}")
                        continue
                # The first row is the base, and it starts opaque. The other rows start at 0.5.
                self.rows.append(SuperimpositionRow(mode=MODE_IMAGE, source=path,
                                                    cmap=SUPERIMPOSITION_CMAP if self.rows else BASE_CMAP,
                                                    alpha=0.5 if self.rows else 1.0))
        finally:
            QApplication.restoreOverrideCursor()
        self._rebuild_table()
        if failed:
            QMessageBox.warning(self, "Files Not Added", "These files were not added:\n" + "\n".join(failed))

    def _source_label(self, path):
        """Make the text that names a file in the Source list. It is the file name. If two loaded
        files have the same name, the name of the folder is added.

        Args:
            path (str): Path of a loaded file.

        Returns:
            label (str): The text for the list.
        """
        name = self.images[path]["filename"]
        if sum(1 for item in self.images.values() if item["filename"] == name) > 1:
            return f"{name} ({os.path.basename(os.path.dirname(path))})"
        return name

    def _apply_row_order(self):
        """Put the rows in the order that the left header shows after a drag. Then build the table
        again, so the # column shows the row numbers in order.

        Args:
            None

        Returns:
            None
        """
        header = self.table.verticalHeader()
        count = len(self.rows)
        order = [header.logicalIndex(position) for position in range(count)]
        if order == list(range(count)):
            return
        header.blockSignals(True)
        for position in range(count):
            header.moveSection(header.visualIndex(position), position)
        header.blockSignals(False)
        self._set_row_order([self.rows[index] for index in order])

    def _set_row_order(self, new_rows):
        """Use a new order of the rows, then build the table again. A Contour row or a row with a
        shift cannot be row 1, so the old order stays when it would be.

        Args:
            new_rows (list): The same SuperimpositionRow objects in the new order.

        Returns:
            None
        """
        if new_rows[0].mode != MODE_IMAGE:
            QMessageBox.warning(self, "Base Image", "Row 1 is the base image. A Contour row cannot be the base.")
        elif new_rows[0].ra_shift or new_rows[0].dec_shift:
            QMessageBox.warning(self, "Base Image",
                                "Row 1 is the base image, and it cannot be shifted. Set the shift of this "
                                "row to 0 first.")
        else:
            self.rows = new_rows
        self._rebuild_table()

    def _move_row(self, row, position):
        """Move one row to a number that the user typed in the # column.

        Args:
            row (SuperimpositionRow): Row to move.
            position (int): New row number, from 1.

        Returns:
            None
        """
        if row not in self.rows or self.rows.index(row) == position - 1:
            return
        new_rows = [item for item in self.rows if item is not row]
        new_rows.insert(position - 1, row)
        self._set_row_order(new_rows)

    def _purge_unused_images(self):
        """Remove the files that no row uses from the memory.

        Args:
            None

        Returns:
            None
        """
        used = {row.source for row in self.rows}
        self.images = {path: item for path, item in self.images.items() if path in used}

    def _delete_row(self, row):
        """Remove one row. A file that no row uses any more leaves the memory.
        Row 1 is not removed when row 2 is a Contour row or has a shift, because row 2 cannot
        then be the base.

        Args:
            row (SuperimpositionRow): Row to remove.

        Returns:
            None
        """
        if self.rows.index(row) == 0 and len(self.rows) > 1 and self.rows[1].mode != MODE_IMAGE:
            QMessageBox.warning(self, "Base Image",
                                "Row 2 is a Contour row, and it cannot be the base image. "
                                "Change row 2 to Image, or remove it first.")
            return
        if self.rows.index(row) == 0 and len(self.rows) > 1 and (self.rows[1].ra_shift or self.rows[1].dec_shift):
            QMessageBox.warning(self, "Base Image",
                                "Row 2 has a shift, and the base image cannot be shifted. "
                                "Set the shift of row 2 to 0, or remove it first.")
            return
        self.rows.remove(row)
        if not self.rows:
            self.figure_rotation = 0.0
        self._purge_unused_images()
        self._rebuild_table()

    def _rebuild_table(self):
        """Build every cell again from the row settings. A cell that a mode does not use shows a dash.

        Args:
            None

        Returns:
            None
        """
        self.table.clearContents()
        self.table.setRowCount(len(self.rows))
        self.table.setVerticalHeaderLabels(["="] * len(self.rows))
        for index, row in enumerate(self.rows):
            is_contour = row.mode == MODE_CONTOUR
            number = QSpinBox()
            number.setRange(1, len(self.rows))
            number.setValue(index + 1)
            number.setAlignment(Qt.AlignCenter)
            number.setButtonSymbols(QSpinBox.NoButtons)
            number.setMinimumWidth(36)
            # The row moves when the user presses Enter or leaves the box, not at each typed digit.
            number.setKeyboardTracking(False)
            number.setToolTip("Row number. Type a new number to move the row." if index
                              else "Row 1 is the base image. Type a new number to move the row.")
            number.valueChanged.connect(
                lambda value, r=row: QTimer.singleShot(0, lambda: self._move_row(r, value)))
            self.table.setCellWidget(index, COL_NUM, number)
            # The base image is always an Image row, so row 1 has no Contour choice.
            modes = [MODE_IMAGE] if index == 0 else [MODE_CONTOUR, MODE_IMAGE]
            self._set_combo(index, COL_MODE, modes, row.mode, self._on_mode_changed, row)
            source = QTableWidgetItem(self._source_label(row.source))
            source.setTextAlignment(Qt.AlignVCenter | Qt.AlignLeft)
            source.setToolTip(row.source)
            self.table.setItem(index, COL_SOURCE, source)
            if is_contour:
                self._set_combo(index, COL_COLOR, CONTOUR_COLORS, row.color,
                                lambda v, r=row: setattr(r, "color", v))
                self._set_combo(index, COL_STYLE, LINE_STYLES, row.line_style,
                                lambda v, r=row: setattr(r, "line_style", v))
                thickness = QDoubleSpinBox()
                thickness.setRange(0.5, 6.0)
                thickness.setSingleStep(0.5)
                thickness.setValue(row.thickness)
                thickness.setAlignment(Qt.AlignCenter)
                thickness.valueChanged.connect(lambda v, r=row: setattr(r, "thickness", v))
                self.table.setCellWidget(index, COL_THICK, thickness)
                levels = QLineEdit(row.levels)
                levels.setAlignment(Qt.AlignCenter)
                levels.setToolTip("Separated by commas. A number N draws a line at the median + N × sigma. "
                                  "A number with %, for example 50%, draws a line at that percent of the peak.")
                levels.textChanged.connect(lambda v, r=row: setattr(r, "levels", v))
                self.table.setCellWidget(index, COL_LEVELS, levels)
                sigma = QLineEdit(row.sigma)
                sigma.setAlignment(Qt.AlignCenter)
                sigma.setPlaceholderText("auto")
                sigma.setToolTip("Sigma in the units of the source image. Empty means the scatter of the whole "
                                 "source image (sigma-clipped), which is not the noise of the image.")
                sigma.textChanged.connect(lambda v, r=row: setattr(r, "sigma", v))
                self.table.setCellWidget(index, COL_SIGMA, sigma)
            else:
                self._set_combo(index, COL_CMAP, COLORMAPS, row.cmap, lambda v, r=row: setattr(r, "cmap", v))
                scale_btn = QPushButton(row.scale.scale_label())
                scale_btn.setToolTip("Change the scale and the color range.")
                scale_btn.clicked.connect(lambda _checked=False, r=row, b=scale_btn: self._edit_scale(r, b))
                self.table.setCellWidget(index, COL_SCALE, scale_btn)
            # Both modes have an opacity, and each mode keeps its own value.
            alpha_name = "contour_alpha" if is_contour else "alpha"
            alpha = QDoubleSpinBox()
            alpha.setRange(0.1, 1.0)
            alpha.setSingleStep(0.1)
            alpha.setValue(getattr(row, alpha_name))
            alpha.setAlignment(Qt.AlignCenter)
            alpha.setMinimumWidth(70)
            alpha.setToolTip("Opacity of this layer, also when View shows it alone. 1.0 is fully opaque. "
                             "A lower value shows what is below.")
            alpha.valueChanged.connect(lambda v, r=row, n=alpha_name: setattr(r, n, v))
            self.table.setCellWidget(index, COL_ALPHA, alpha)
            for column, name, direction in ((COL_RA_SHIFT, "ra_shift", "east"), (COL_DEC_SHIFT, "dec_shift", "north")):
                shift = QDoubleSpinBox()
                shift.setRange(-3600.0, 3600.0)
                shift.setDecimals(3)
                shift.setSingleStep(0.05)
                shift.setValue(getattr(row, name))
                shift.setAlignment(Qt.AlignCenter)
                shift.setMinimumWidth(80)
                if index == 0 and not self.BASE_SHIFT_ALLOWED:
                    shift.setEnabled(False)
                    shift.setToolTip("The base image does not move. The shifts of the other rows are measured from it.")
                else:
                    shift.setToolTip(f"Moves this row to the {direction} on the sky, in arcseconds. A negative value "
                                     "moves it the opposite way. The file and the pixel values do not change.")
                    shift.valueChanged.connect(lambda v, r=row, n=name: setattr(r, n, v))
                self.table.setCellWidget(index, column, shift)
            rotation = QDoubleSpinBox()
            rotation.setRange(-360.0, 360.0)
            rotation.setSingleStep(5.0)
            rotation.setDecimals(1)
            rotation.setSuffix(" °")
            rotation.setValue(self.figure_rotation)
            rotation.setAlignment(Qt.AlignCenter)
            rotation.setMinimumWidth(80)
            if index == 0:
                rotation.setToolTip("Turns the whole figure. A positive value is clockwise.")
                rotation.valueChanged.connect(self._set_figure_rotation)
            else:
                rotation.setEnabled(False)
                rotation.setToolTip("This row is placed on row 1 by its sky coordinates, so it turns with row 1.")
            self.table.setCellWidget(index, COL_ROTATION, rotation)
            # The same blue underlined "View" cell as the rotational diagram table.
            view_item = QTableWidgetItem("View")
            view_item.setTextAlignment(Qt.AlignCenter)
            view_item.setForeground(QColor(0, 0, 238))
            font = view_item.font()
            font.setUnderline(True)
            view_item.setFont(font)
            view_item.setToolTip("Double-click to draw this row alone, at its place in the figure.")
            self.table.setItem(index, COL_VIEW, view_item)
            trash_btn = QPushButton()
            set_button_icon(trash_btn, "trash", size=18)
            trash_btn.setFlat(True)
            trash_btn.setToolTip("Remove this row.")
            trash_btn.clicked.connect(lambda _checked=False, r=row: self._delete_row(r))
            self.table.setCellWidget(index, COL_DELETE, trash_btn)
            # A cell that this row does not use gets a dash, so it does not look like a missing control.
            for column in range(COL_COLOR, COL_ROTATION + 1):
                if self.table.cellWidget(index, column) is None:
                    unused = QTableWidgetItem("-")
                    unused.setTextAlignment(Qt.AlignCenter)
                    unused.setFlags(Qt.NoItemFlags)
                    self.table.setItem(index, column, unused)
        self.table.resizeColumnsToContents()
        # A cell widget sits 6 px inside its cell on each side, so its column needs 12 px more than the widget.
        for column in range(len(COLUMNS)):
            if any(self.table.cellWidget(r, column) is not None for r in range(len(self.rows))):
                self.table.setColumnWidth(column, self.table.columnWidth(column) + 12)

    def _set_figure_rotation(self, angle):
        """Store a new rotation of the figure and show it in the cells of the other rows.

        Args:
            angle (float): Rotation in degrees. A positive value is clockwise.

        Returns:
            None
        """
        self.figure_rotation = angle
        for index in range(1, self.table.rowCount()):
            self.table.cellWidget(index, COL_ROTATION).setValue(angle)

    def _placed_rows(self):
        """Give the rows to draw, with the rotation of the figure on row 1.

        Args:
            None

        Returns:
            rows (list): SuperimpositionRow objects, from the base image to the top row.
        """
        return [replace(self.rows[0], rotation=self.figure_rotation)] + self.rows[1:]

    def _on_item_double_clicked(self, item):
        """Draw the row of a View cell after a double-click on it.

        Args:
            item (QTableWidgetItem): The cell that the user double-clicked.

        Returns:
            None
        """
        if item.column() == COL_VIEW and 0 <= item.row() < len(self.rows):
            self._view(self.rows[item.row()])

    def _set_combo(self, index, column, items, current, on_change, row=None):
        """Put a drop-down list in one cell.

        Args:
            index (int): Row number of the cell.
            column (int): Column number of the cell.
            items (list): Texts of the list.
            current (str): Text that is selected at first.
            on_change (callable): Called with the new text when the choice changes.
            row (SuperimpositionRow): Row that on_change also gets, or None when it needs no row.

        Returns:
            None
        """
        combo = QComboBox()
        combo.addItems(items)
        combo.setCurrentText(current)
        if row is None:
            combo.currentTextChanged.connect(on_change)
        else:
            combo.currentTextChanged.connect(lambda text, r=row: on_change(r, text))
        self.table.setCellWidget(index, column, combo)
        # The list of a drop-down is as wide as the drop-down, so a narrow one cuts the longest item.
        # The table gives the drop-down its font, so the width is measured after the drop-down is in the table.
        longest = max(combo.fontMetrics().horizontalAdvance(item) for item in items)
        combo.setMinimumWidth(longest + 40)

    def _on_mode_changed(self, row, mode):
        """Store a new mode and build the table again after the signal has ended.
        The drop-down list that sent the signal is deleted by the rebuild, so the rebuild waits.

        Args:
            row (SuperimpositionRow): Row whose mode changed.
            mode (str): The new mode.

        Returns:
            None
        """
        row.mode = mode
        QTimer.singleShot(0, self._rebuild_table)

    def _edit_scale(self, row, button):
        """Open the scale dialog for an Image row and store its result.

        Args:
            row (SuperimpositionRow): Row to change.
            button (QPushButton): Scale cell button. Its text shows the new scale.

        Returns:
            None
        """
        dialog = ScaleDialog(row.scale, self.images[row.source]["image"], parent=self)
        if dialog.exec_() != QDialog.Accepted:
            return
        row.scale = dialog.result_settings
        button.setText(row.scale.scale_label())

    def _show_result(self, title, rows, number=None):
        """Draw rows in a new window. Show an error message if that fails.

        Args:
            title (str): Title of the new window.
            rows (list): SuperimpositionRow objects. The first one is the base image.
            number (int): Number of the one row to draw, or None to draw all rows.

        Returns:
            None
        """
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            window = SuperimpositionResultWindow(title, self.images, rows, number,
                                                 base_shift_allowed=self.BASE_SHIFT_ALLOWED)
        except ValueError as error:
            QApplication.restoreOverrideCursor()
            QMessageBox.warning(self, "Superimposition Error", str(error))
            return
        except Exception as error:
            QApplication.restoreOverrideCursor()
            QMessageBox.critical(self, "Superimposition Error", f"Could not draw the superimposition:\n{error}")
            raise
        QApplication.restoreOverrideCursor()
        self.result_windows.append(window)
        window.show()

    def _view(self, row):
        """Show one row alone, in a new window, on its own sky coordinates.

        Args:
            row (SuperimpositionRow): Row to draw.

        Returns:
            None
        """
        number = self.rows.index(row) + 1
        self._show_result(f"Superimposition: row {number}", self._placed_rows(), number)

    def _produce(self):
        """Show all rows, from the base image to the top row.

        Args:
            None

        Returns:
            None
        """
        if not self.rows:
            QMessageBox.information(self, "No Rows", "Add at least one row first.")
            return
        self._show_result("Superimposition: all rows", self._placed_rows())


class PairSuperimpositionWindow(SuperimpositionWindow):
    """Pair Superimposition: the same table as Batch Superimposition, but the sources are the Left
    and the Right panel of the viewer. Row 1 is always the Left panel. Rotation and Shift start
    as the values of the panels, and the user can change them. Produce opens its own window, and
    the panels never change."""

    TITLE = "Pair Superimposition"
    INFO = ("Row 1 is the base image, and it is always the Left panel. Every other row is placed on it by its "
            "sky coordinates (WCS), whatever the orientation of its image, and each image keeps its own pixel size. "
            "Rotation and Shift start as the values of the panels. You can change them here, and the panels do not change. "
            "A Rotation turns the whole figure. Set it in row 1. "
            "Shift RA and Shift Dec move a row to the east and to the north, in arcseconds. "
            "Each next row goes on top of the rows above it. Source is the Left or the "
            "Right panel. Change the Mode of a row to Contour to draw lines instead of a colormap. "
            "Drag the = of a row, or type a new number in the # column, to change the order of the rows after row 1. "
            "Double-click View to show one row alone, on its own sky coordinates. Alpha is the opacity of a layer. "
            "Produce shows all rows in a new window. The contours of the panels are not in the figure: "
            "change a row to Contour to draw lines.")
    BASE_SHIFT_ALLOWED = True

    def __init__(self, read_panels, parent=None):
        """Build the window with two rows: the left panel as the base, and the right panel on top.
        The rotation and the shifts start as the values of the panels.

        Args:
            read_panels (callable): Returns the panels as they are now. The keys are 'left' and
                'right', each with the image, wcs, header and filename of the loaded file, and
                the rotation (degrees, clockwise) and the shift (RA east, Dec north, in
                arcseconds) that the panel added to it. It raises ValueError when a panel
                cannot be used.
            parent (QWidget): Parent widget, or None.

        Returns:
            None

        Raises:
            ValueError: A panel cannot be used.
        """
        super().__init__(parent)
        self.read_panels = read_panels
        self.images = read_panels()
        self.add_row_btn.setText("Add Row")
        self.add_row_btn.setToolTip("Add an Image row at the bottom for the Left or the Right panel.")
        self.produce_btn.setToolTip("Draw all rows in a new window. The panels do not change.")
        self.figure_rotation = self.images["left"]["rotation"]
        self.rows = [self._panel_row("left", alpha=1.0, cmap=BASE_CMAP), self._panel_row("right")]
        self._rebuild_table()

    def _panel_row(self, key, **settings):
        """Make an Image row for a panel. Its shift starts as the shift of that panel.

        Args:
            key (str): 'left' or 'right'.
            **settings: More fields of the SuperimpositionRow, for example alpha and cmap.

        Returns:
            row (SuperimpositionRow): The new row.
        """
        ra_shift, dec_shift = self.images[key]["shift"]
        return SuperimpositionRow(mode=MODE_IMAGE, source=key, ra_shift=ra_shift, dec_shift=dec_shift, **settings)

    def _source_label(self, path):
        """Make the text that names a panel in the Source list.

        Args:
            path (str): 'left' or 'right'.

        Returns:
            label (str): The panel name and the file name of its image.
        """
        return f"{path.capitalize()}: {self.images[path]['filename']}"

    def _reload_panels(self):
        """Read the two panels again, because the user can load a file in a panel while this window
        is open. The Source cells then show the current file names. The values in the table stay.

        Args:
            None

        Returns:
            loaded (bool): False when a panel cannot be used. A message then says why.
        """
        try:
            self.images = self.read_panels()
        except ValueError as error:
            QMessageBox.warning(self, "Superimposition Error", str(error))
            return False
        # Only the text changes. A new table would delete the button that the user clicked.
        for index, row in enumerate(self.rows):
            self.table.item(index, COL_SOURCE).setText(self._source_label(row.source))
        return True

    def _set_row_order(self, new_rows):
        """Use a new order of the rows. Row 1 is always the Left panel, so it cannot move, and no
        other row can take its place.

        Args:
            new_rows (list): The same SuperimpositionRow objects in the new order.

        Returns:
            None
        """
        if new_rows[0] is not self.rows[0]:
            QMessageBox.warning(self, "Base Image", "Row 1 is the Left panel. It is always the base image.")
            self._rebuild_table()
            return
        super()._set_row_order(new_rows)

    def _delete_row(self, row):
        """Remove one row. Row 1 is the base image, so it stays.

        Args:
            row (SuperimpositionRow): Row to remove.

        Returns:
            None
        """
        if row is self.rows[0]:
            QMessageBox.warning(self, "Base Image", "Row 1 is the Left panel. It is always the base image.")
            return
        super()._delete_row(row)

    def _view(self, row):
        """Show one row alone, from the panel as it is now.

        Args:
            row (SuperimpositionRow): Row to draw.

        Returns:
            None
        """
        if self._reload_panels():
            super()._view(row)

    def _edit_scale(self, row, button):
        """Open the scale dialog with the image that the panel holds now.

        Args:
            row (SuperimpositionRow): Row to change.
            button (QPushButton): Scale cell button. Its text shows the new scale.

        Returns:
            None
        """
        if self._reload_panels():
            super()._edit_scale(row, button)

    def _add_row(self):
        """Ask for a panel and add an Image row at the bottom for it. The shift of the row starts
        as the shift of that panel. The same panel can have more than one row, for example an
        Image row and a Contour row.

        Args:
            None

        Returns:
            None
        """
        if not self._reload_panels():
            return
        names = [self._source_label(key) for key in ("left", "right")]
        choice, accepted = QInputDialog.getItem(self, "Add Row", "Panel for the new row:", names, 0, False)
        if not accepted:
            return
        key = "left" if choice == names[0] else "right"
        self.rows.append(self._panel_row(key))
        self._rebuild_table()

    def _purge_unused_images(self):
        """Keep both panels in the memory, also when no row uses one of them.

        Args:
            None

        Returns:
            None
        """

    def _produce(self):
        """Show all rows in a new window, from the panels as they are now.

        Args:
            None

        Returns:
            None
        """
        if self._reload_panels():
            super()._produce()
