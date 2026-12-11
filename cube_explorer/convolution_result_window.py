"""
Convolution result window
The window that Pair Convolution opens after it convolves one panel image. It shows the
convolved map on its own sky grid, with the flux audit, and it can save the map as a FITS file.
"""

import os

from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.backends.backend_qt5agg import NavigationToolbar2QT as NavigationToolbar
from matplotlib.figure import Figure
from PyQt5.QtCore import Qt
from PyQt5.QtWidgets import (
    QComboBox, QDialog, QHBoxLayout, QLabel, QMessageBox, QPushButton, QVBoxLayout, QWidget
)

from .file_dialogs import save_file_name
from .fits_export import build_coverage_extension, write_fits_product
from .gui_sizing import fit_to_screen
from .scale_dialog import ScaleDialog, ScaleSettings, build_norm
from .superimposition_dialog import COLORMAPS
from .unit_converter import clean_flux_unit
from .utils import make_2d_wcs
from .visualization import apply_wcs_grid


class ConvolutionResultWindow(QWidget):
    """Window that shows one convolved map, its flux audit and a Save FITS button."""

    def __init__(self, title, image, header, coverage, audit_text, default_name="convolved.fits", parent=None):
        """Draw the convolved map and show it in a window with a toolbar.

        Args:
            title (str): Window title.
            image (numpy.ndarray): The convolved 2D map, on the grid of the reference image.
            header (astropy.io.fits.Header): Header of the map, with complete sky coordinates.
            coverage (numpy.ndarray): Footprint map that is saved with the image.
            audit_text (str): The lines of the flux audit and the sigma of the convolution.
            default_name (str): File name that the Save dialog suggests.
            parent (QWidget): Parent widget, or None.

        Returns:
            None

        Raises:
            ValueError: The header has no usable 2D sky WCS.
        """
        super().__init__(parent, Qt.Window)
        wcs = make_2d_wcs(header)
        if wcs is None or not wcs.has_celestial:
            raise ValueError("The convolved map has no sky coordinates, so it cannot be drawn.")
        self.setWindowTitle(title)
        self.image = image
        self.header = header
        self.coverage = coverage
        self.default_name = default_name
        self.wcs = wcs
        self.scale = ScaleSettings()
        self.cmap = "magma"
        self.saved_path = None

        self.fig = Figure(figsize=(7, 6))
        self.canvas = FigureCanvas(self.fig)
        layout = QVBoxLayout(self)
        layout.addWidget(NavigationToolbar(self.canvas, self))
        layout.addWidget(self.canvas, 1)

        audit = QLabel(audit_text)
        audit.setTextInteractionFlags(Qt.TextSelectableByMouse)
        layout.addWidget(audit)

        buttons = QHBoxLayout()
        self.cmap_combo = QComboBox()
        self.cmap_combo.addItems(COLORMAPS)
        self.cmap_combo.setCurrentText(self.cmap)
        self.cmap_combo.setToolTip("Colormap of the map.")
        self.cmap_combo.currentTextChanged.connect(self._set_cmap)
        buttons.addWidget(QLabel("Colormap:"))
        buttons.addWidget(self.cmap_combo)
        self.scale_btn = QPushButton(self.scale.scale_label())
        self.scale_btn.setToolTip("Change the scale and the color range.")
        self.scale_btn.clicked.connect(self._edit_scale)
        buttons.addWidget(self.scale_btn)
        buttons.addStretch(1)
        self.save_btn = QPushButton("Save FITS")
        self.save_btn.setToolTip("Save the convolved map as a FITS file.")
        self.save_btn.clicked.connect(self.save_fits)
        buttons.addWidget(self.save_btn)
        layout.addLayout(buttons)

        self._draw()
        fit_to_screen(self, 760, 760)

    def _draw(self):
        """Draw the map again with the colormap and the scale of the window.

        Args:
            None

        Returns:
            None
        """
        self.fig.clear()
        ax = self.fig.add_subplot(111, projection=self.wcs)
        norm, shown = build_norm(self.image, self.scale)
        artist = ax.imshow(shown, origin="lower", cmap=self.cmap, norm=norm, interpolation="nearest", aspect="equal")
        apply_wcs_grid(ax, self.image.shape, grid=False)
        bunit = self.header.get("BUNIT", "")
        unit_text = clean_flux_unit(bunit) if bunit else ""
        cbar = self.fig.colorbar(artist, ax=ax, fraction=0.046, pad=0.04)
        cbar.set_label(f"Flux / Intensity\n[{unit_text}]" if unit_text else "Flux / Intensity")
        ax.set_title("Convolved map", fontsize=9)
        self.canvas.draw()

    def _set_cmap(self, name):
        """Use a new colormap and draw the map again.

        Args:
            name (str): Matplotlib colormap name.

        Returns:
            None
        """
        self.cmap = name
        self._draw()

    def _edit_scale(self):
        """Open the scale dialog and draw the map again with its result.

        Args:
            None

        Returns:
            None
        """
        dialog = ScaleDialog(self.scale, self.image, parent=self)
        if dialog.exec_() != QDialog.Accepted:
            return
        self.scale = dialog.result_settings
        self.scale_btn.setText(self.scale.scale_label())
        self._draw()

    def save_fits(self):
        """Ask for a file name and save the convolved map with its footprint.

        Args:
            None

        Returns:
            None
        """
        fname, _ = save_file_name(self, "Save Convolved FITS", self.default_name, "FITS (*.fits)")
        if not fname:
            return
        if not fname.lower().endswith(".fits"):
            fname += ".fits"
        try:
            write_fits_product(fname, self.image, self.header, extensions=[build_coverage_extension(self.coverage)])
        except OSError as error:
            QMessageBox.critical(self, "Save Error", f"Could not save the file:\n{error}")
            return
        self.saved_path = fname
        QMessageBox.information(self, "Saved", f"Saved to:\n{os.path.abspath(fname)}")
