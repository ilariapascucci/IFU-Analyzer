"""
Dual 2D FITS Viewer - the ``Ifu_analyzer_2d_window`` QWidget plus its batch
resolution-matching dialog. The reprojection/convolution math lives in
``convolve_reproject.py`` and the WCS helpers in ``utils.py`` (both
GUI-free); this module is Qt only.
"""

import os
import gc
import warnings
import traceback
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.stats import gaussian_sigma_to_fwhm

# Suppress FITS warning messages about header formatting
warnings.filterwarnings('ignore', category=Warning, module='astropy.wcs.wcs')
from PyQt5.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QPushButton,
    QLabel, QMessageBox, QComboBox, QDialog, QDoubleSpinBox, QApplication, QTextEdit,
    QInputDialog, QLineEdit, QListWidget, QListWidgetItem, QSizePolicy, QMenu
)
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.backends.backend_qt5agg import NavigationToolbar2QT as NavigationToolbar
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from mpl_toolkits.axes_grid1 import make_axes_locatable
from PyQt5.QtCore import Qt
from .file_dialogs import open_file_name, open_file_names, save_file_name
from .gui import CollapsibleButtonGroup, build_group_bar
from .gui_sizing import fit_to_screen, ResponsiveButtonColumn
from .visualization import SlicePlotter, apply_wcs_grid, hide_wcs_grid
from .scale_dialog import ScaleSettings, build_norm
from .superimposition_dialog import (
    SuperimpositionWindow, PairSuperimpositionWindow, check_layers, draw_layers,
)
from .table_export import (
    contour_line_arrays, contour_segments, contour_source_lines, read_contour_groups, save_contour_file,
)
from .map_export import save_image_region
from .region_selector import RegionSelector
from .gui_region_selection import RegionSelectionMixin
from .gui_mixins import DualPanelViewMixin, confirm_convolution_preview
from .icon_loader import set_button_icon
from .utils import (
    detect_instrument, detect_instrument_from_header, psf_fwhm_arcsec, get_pixel_size_arcsec, make_2d_wcs,
    is_per_pixel_flux_unit, wcs_footprints_overlap, rotate_image_with_header,
    ROTATION_KEY, header_rotation,
    SHIFT_RA_KEY, SHIFT_DEC_KEY, header_shift, shift_image_header,
    select_2d_image, CubeFileError, viewer_wcs, contour_levels, check_levels_inside_data,
)
from .unit_converter import clean_flux_unit, is_per_solid_angle_unit, has_sky_keywords, sky_wcs_problem
from .fits_export import build_resample_header, build_coverage_extension, write_fits_product
from .convolve_reproject import (
    EmptyConvolutionError,
    convolution_flux_totals,
    convolution_reference,
    convolve_loaded_maps,
    convolve_map_to_reference as _run_convolve_pair,
    convolved_description as _convolved_description,
    header_line_wavelength_um as _header_line_wavelength_um,
    load_map_for_convolution,
    map_description as _map_description,
    save_convolved_maps,
    unsupported_files as _unsupported_files,
)


def _get_line_wavelength_um(header, filename, parent):
    """Read this image's line wavelength via _header_line_wavelength_um;
    prompt the user for it if no known header key is present.

    Args:
        header (astropy.io.fits.Header): This image's FITS header.
        filename (str): Basename, shown in the prompt if no key is found.
        parent (QWidget): Parent widget for the prompt dialog.

    Returns:
        wavelength_um (float or None): Wavelength in microns, or None if no
            header key was usable and the user cancelled the prompt.
    """
    wl = _header_line_wavelength_um(header)
    if wl is not None:
        return wl
    value, ok = QInputDialog.getDouble(
        parent, "Line Wavelength Needed",
        f"'{filename}' has no line wavelength in its header (no LINEWAVE, and no LAMMIN with LAMMAX).\n\n"
        "The convolution needs this image's line wavelength (microns) "
        "to compute its PSF FWHM. Enter it manually:",
        5.0, 0.1, 30.0, 6)
    return float(value) if ok else None


def _source_label(hdul, hdu_index, filename):
    """Build the text above a panel: the instrument, what the map shows, and the file.

    Args:
        hdul (astropy.io.fits.HDUList): Open FITS file.
        hdu_index (int): Index of the HDU that the panel shows.
        filename (str): Base name of the file.

    Returns:
        text (str): For example "MIRI: Area (AUC) [map.fits]".
    """
    parts = [part for part in (detect_instrument(hdul), _map_description(hdul[hdu_index].header, hdu_index == 0)) if part]
    head = ": ".join(parts)
    return f"{head} [{filename}]" if head else f"[{filename}]"


class HduHeaderDialog(QDialog):
    """Header viewer of one panel, with a list of every HDU in its file.
    A choice of an HDU that holds a 2D image also shows that image in the panel.
    """

    def __init__(self, viewer, target, path, loaded_index, parent=None):
        """Read the headers of the file and show the header of the loaded HDU.

        Args:
            viewer (Ifu_analyzer_2d_window): The window that owns the panel.
            target (str): Panel of the file, 'left' or 'right'.
            path (str): Path of the FITS file in the panel.
            loaded_index (int): Index of the HDU that the panel shows now.
            parent (QWidget): Parent widget, or None for a top-level dialog.

        Returns:
            None

        Raises:
            OSError: If the file cannot be opened.
        """
        super().__init__(parent)
        self.viewer = viewer
        self.target = target
        self.path = path
        self.loaded_index = loaded_index
        self.setWindowTitle(f"FITS Header ({target.capitalize()})")
        self.setMinimumSize(700, 500)

        self._headers = []
        self._is_image = []
        self.hdu_combo = QComboBox()
        with fits.open(path) as hdul:
            for i, hdu in enumerate(hdul):
                self._headers.append(hdu.header.copy())
                is_image = hdu.data is not None and getattr(hdu.data, 'size', 0) > 0 \
                    and np.squeeze(hdu.data).ndim == 2
                self._is_image.append(is_image)
                name = (getattr(hdu, 'name', '') or '').strip()
                label = f"HDU {i}: {name}" if name else f"HDU {i}:"
                label += f" ({type(hdu).__name__})"
                if is_image:
                    ny, nx = np.squeeze(hdu.data).shape
                    label += f", image {ny} x {nx}"
                self.hdu_combo.addItem(label)

        layout = QVBoxLayout(self)
        picker = QHBoxLayout()
        picker.addWidget(QLabel("HDU:"))
        picker.addWidget(self.hdu_combo, 1)
        layout.addLayout(picker)
        layout.addWidget(QLabel("An HDU with a 2D image also shows in the panel when you choose it."))

        self.text = QTextEdit()
        self.text.setReadOnly(True)
        self.text.setFontFamily("Courier")
        layout.addWidget(self.text)

        self.hdu_combo.setCurrentIndex(loaded_index)
        self._show_header()
        self.hdu_combo.currentIndexChanged.connect(self._on_hdu_changed)

    def _show_header(self):
        """Show the header of the chosen HDU. The HDU in the panel shows the header
        that the panel holds now, so a rotation shows in its WCS keywords.

        Args:
            None

        Returns:
            None
        """
        index = self.hdu_combo.currentIndex()
        if index == self.loaded_index:
            header = self.viewer.header_left if self.target == "left" else self.viewer.header_right
        else:
            header = self._headers[index]
        self.text.setPlainText("\n".join(
            f"{k:8} = {v!r} / {header.comments[k]}" if k in header.comments else f"{k:8} = {v!r}"
            for k, v in header.items()
        ))

    def _on_hdu_changed(self, index):
        """Show the chosen HDU in the panel if it holds a 2D image, then show its header.
        If the image cannot load, the list goes back to the HDU in the panel.

        Args:
            index (int): Index of the HDU that the user chose.

        Returns:
            None
        """
        if index != self.loaded_index and self._is_image[index]:
            if self.viewer._load_panel_image(self.target, self.path, index):
                self.loaded_index = index
            else:
                self.hdu_combo.blockSignals(True)
                self.hdu_combo.setCurrentIndex(self.loaded_index)
                self.hdu_combo.blockSignals(False)
        self._show_header()


def _convolution_preview_row(filename, header, wavelength, pix_arcsec, ref_wavelength, ref_header):
    """Describe one image for the convolution preview table.
    The kernel is the Gaussian that raises the PSF of the image to the PSF of the reference.

    Args:
        filename (str): File name of the image, or None.
        header (astropy.io.fits.Header): Header of the image.
        wavelength (float): Line wavelength of the image, in um.
        pix_arcsec (float): Pixel scale of the image, in arcsec per pixel.
        ref_wavelength (float): Line wavelength of the reference image, in um.
        ref_header (astropy.io.fits.Header): Header of the reference image.

    Returns:
        row (dict): The keys that confirm_convolution_preview needs.
    """
    instrument = detect_instrument_from_header(header)
    fwhm_in = psf_fwhm_arcsec(wavelength, instrument)
    fwhm_target = psf_fwhm_arcsec(ref_wavelength, detect_instrument_from_header(ref_header))
    sigma_arcsec = max(0.0, (fwhm_target / gaussian_sigma_to_fwhm) ** 2
                       - (fwhm_in / gaussian_sigma_to_fwhm) ** 2) ** 0.5
    return {"wavelength": wavelength, "instrument": instrument, "filename": filename,
            "original_pix_arcsec": pix_arcsec, "sigma_arcsec": sigma_arcsec,
            "sigma_pix": sigma_arcsec / pix_arcsec}


# BATCH MATCH RESOLUTION DIALOG
# ==============================================================================

class FileListItem(QWidget):
    """Custom widget to display a filename and a remove button in the QListWidget"""
    def __init__(self, filepath, remove_callback, parent=None):
        """Build the filename label and remove button for this list row.

        Args:
            filepath (str): Path shown in the label and tooltip.
            remove_callback (callable): Called with this widget when
                the remove button is clicked.
            parent (QWidget): Parent widget, or None for a top-level widget.

        Returns:
            None
        """
        super().__init__(parent)
        self.filepath = filepath
        layout = QHBoxLayout(self)
        layout.setContentsMargins(5, 5, 5, 5)
        
        self.lbl = QLabel(os.path.basename(filepath))
        self.lbl.setToolTip(filepath)
        
        self.remove_btn = QPushButton()
        set_button_icon(self.remove_btn, "clear", 14)
        self.remove_btn.setFixedSize(24, 24)
        self.remove_btn.setStyleSheet("""
            QPushButton { color: red; font-weight: bold; border: none; } 
            QPushButton:hover { background-color: #ffe0e0; border-radius: 12px; }
        """)
        self.remove_btn.clicked.connect(lambda: remove_callback(self))
        
        layout.addWidget(self.lbl)
        layout.addStretch()
        layout.addWidget(self.remove_btn)

class BatchMatchResolutionDialog(QDialog):
    """Standalone dialog for processing multiple FITS files into a ZIP"""
    def __init__(self, parent=None):
        """Build the batch resolution-matching dialog's file list and buttons.

        Args:
            parent (QWidget): Parent widget, or None for a top-level dialog.

        Returns:
            None
        """
        super().__init__(parent)
        self.setWindowTitle("Batch Match Resolution & Reproject")
        self.setMinimumSize(500, 400)
        self.filepaths = []
        
        layout = QVBoxLayout(self)
        
        info_lbl = QLabel("Select two or more 2D FITS files. Each image is convolved to the PSF\n"
                          "of the longest-wavelength file and put on the grid of that file.\n"
                          "All results go into one ZIP file.")
        layout.addWidget(info_lbl)
        
        self.list_widget = QListWidget()
        layout.addWidget(self.list_widget)
        
        btn_layout = QHBoxLayout()
        self.add_btn = QPushButton("+ Add FITS Files")
        self.add_btn.clicked.connect(self.add_files)
        
        self.process_btn = QPushButton("Process && Download ZIP")
        self.process_btn.setStyleSheet("background-color: #4CAF50; color: white; font-weight: bold; padding: 8px 16px;")
        self.process_btn.setToolTip(
            "Convolve every file to the longest-wavelength file's PSF,\n"
            "reprojected onto that file's own grid.\n"
            "MIRI and NIRSpec only."
        )
        self.process_btn.clicked.connect(self.process_and_zip)

        btn_layout.addWidget(self.add_btn)
        btn_layout.addStretch()
        btn_layout.addWidget(self.process_btn)
        
        layout.addLayout(btn_layout)
        
    def add_files(self):
        """Browse for FITS files and add any new ones to the list.

        Args:
            None

        Returns:
            None
        """
        files, _ = open_file_names(self, "Select 2D FITS Files", filter="FITS files (*.fits *.fz *.fit)")
        for f in files:
            if f not in self.filepaths:
                self.filepaths.append(f)
                
                item = QListWidgetItem(self.list_widget)
                item_widget = FileListItem(f, self.remove_file)
                item.setSizeHint(item_widget.sizeHint())
                self.list_widget.addItem(item)
                self.list_widget.setItemWidget(item, item_widget)
                
    def remove_file(self, item_widget):
        """Remove one file from the list and its filepaths.

        Args:
            item_widget (FileListItem): Row widget whose file to remove.

        Returns:
            None
        """
        self.filepaths.remove(item_widget.filepath)
        for i in range(self.list_widget.count()):
            item = self.list_widget.item(i)
            if self.list_widget.itemWidget(item) == item_widget:
                self.list_widget.takeItem(i)
                break
                
    def process_and_zip(self):
        """"Process & Download ZIP" button: convolve every file to the
        longest-wavelength file's PSF (psf_fwhm_arcsec, MIRI and NIRSpec only),
        reprojected onto that file's own grid.

        Args:
            None

        Returns:
            None
        """
        if len(self.filepaths) < 2:
            QMessageBox.warning(
                self, "Need more files",
                "Please select at least 2 FITS files for batch processing.")
            return

        zip_path, _ = save_file_name(
            self, "Save ZIP File", "Convolution_Images.zip", "ZIP Files (*.zip)")
        if not zip_path:
            return

        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            # ---- 1. Load every input ------------------------------------
            images_data = []
            for fp in self.filepaths:
                images_data.append(load_map_for_convolution(fp))
                disjoint_pairs = []
                for i in range(len(images_data)):
                    for j in range(i + 1, len(images_data)):
                        a, b = images_data[i], images_data[j]
                        if not wcs_footprints_overlap(
                                a['wcs'], a['shape'], b['wcs'], b['shape']):
                            disjoint_pairs.append((a['filename'], b['filename']))

                if disjoint_pairs:
                    QApplication.restoreOverrideCursor()
                    msg_lines = [
                        "Some of the selected images cover completely "
                        "different regions of the sky:\n"
                    ]
                    for fa, fb in disjoint_pairs[:10]:
                        msg_lines.append(f"   • {fa}  ↔  {fb}")
                    if len(disjoint_pairs) > 10:
                        msg_lines.append(
                            f"   …and {len(disjoint_pairs) - 10} more pair(s)")
                    msg_lines.append(
                        "\nBatch Convolution requires every input to share "
                        "sky coverage with the others, so they can be "
                        "matched onto a common WCS grid.\n\n"
                        "Please remove the off-field file(s) and try again.")
                    QMessageBox.warning(
                        self, "No Sky Overlap",
                        "\n".join(msg_lines))
                    return

            # ---- 2. MIRI/NIRSpec-only check: no confirmed PSF formula otherwise ---
            bad = _unsupported_files([(info['filename'], info['header']) for info in images_data])
            if bad:
                QApplication.restoreOverrideCursor()
                detail = "\n".join(f"  - {fn}: {inst}" for fn, inst in bad)
                QMessageBox.warning(
                    self, "Unsupported Instrument",
                    "Batch currently supports MIRI and NIRSpec only (no confirmed PSF "
                    f"formula for other instruments yet):\n{detail}")
                return

            # ---- 3. BUNIT check: a flux per pixel, or a surface brightness ---
            for info in images_data:
                info_bunit = info['header'].get('BUNIT', '')
                if not (is_per_pixel_flux_unit(info_bunit) or is_per_solid_angle_unit(info_bunit)):
                    QApplication.restoreOverrideCursor()
                    QMessageBox.warning(
                        self, "Unsupported BUNIT",
                        f"'{info['filename']}' has the unit '{info_bunit}'. It is not a "
                        "flux-per-pixel unit (for example erg/s/cm2) and not a "
                        "surface-brightness unit (for example MJy/sr).")
                    return

            # ---- 4. Wavelength per file (LINEWAVE header, else prompt) ---
            QApplication.restoreOverrideCursor()
            for info in images_data:
                wl = _get_line_wavelength_um(info['header'], info['filename'], self)
                if wl is None:
                    return
                info['wavelength_um'] = wl
            QApplication.setOverrideCursor(Qt.WaitCursor)

            # ---- 5. Longest wavelength = reference (largest PSF) ---
            ref_info, ref_header = convolution_reference(images_data)

            # ---- 5b. Show the preview, and ask before the slow part ---------
            QApplication.restoreOverrideCursor()
            rows = [_convolution_preview_row(info['filename'], info['header'], info['wavelength_um'],
                                          info['pix_scale'], ref_info['wavelength_um'], ref_header)
                    for info in images_data]
            header_text = (f"Every image is convolved to the PSF of {ref_info['filename']} "
                           f"({ref_info['wavelength_um']:.4f} \u00b5m), and reprojected onto the grid of that "
                           f"image ({ref_info['shape'][1]} x {ref_info['shape'][0]} px).")
            footer_text = ("Every pixel outside the footprint of an image is NaN for that image.\n\n"
                           "Convolve all images and save the ZIP file?")
            if not confirm_convolution_preview(self, rows, header_text, footer_text,
                                            "Batch Convolution -- preview", "Convolve"):
                return
            QApplication.setOverrideCursor(Qt.WaitCursor)

            # ---- 6. Convolve + reproject every other file onto the -------
            #         reference's own grid.
            try:
                result = convolve_loaded_maps(images_data, ref_info, ref_header)
            except EmptyConvolutionError as error:
                QApplication.restoreOverrideCursor()
                QMessageBox.warning(self, "Empty Result", str(error))
                return

            # ---- 7. Pack everything into the ZIP ---------------------
            save_convolved_maps(result, zip_path)

            QApplication.restoreOverrideCursor()

            audit_lines = []
            for item in result['maps']:
                fi, fo = item['input_total'], item['output_total']
                ratio = (fo / fi) if fi != 0 else float('nan')
                audit_lines.append(f"  {item['filename']}: ratio = {ratio:.6f}")

            final_msg = (
                f"Batch Convolution complete!\n\n"
                f"All {len(images_data)} images reprojected onto "
                f"{ref_info['filename']}'s original grid "
                f"({ref_info['wavelength_um']:.4f} um reference, "
                f"{ref_info['shape'][1]} × {ref_info['shape'][0]} px):\n\n"
                f"Flux audit (output_total / input_total):\n"
                + "\n".join(audit_lines)
                + f"\n\nSaved to:\n{zip_path}")
            QMessageBox.information(self, "Success", final_msg)
            self.accept()

        except Exception as e:
            QApplication.restoreOverrideCursor()
            QMessageBox.critical(self, "Processing Error", f"An error occurred:\n{e}")
            traceback.print_exc()
        finally:
            QApplication.restoreOverrideCursor()

class Ifu_analyzer_2d_window(QWidget, RegionSelectionMixin, DualPanelViewMixin):
    _panel_noun = "image"
    _REVERT_RESULT = 2  # result code of the Rotate and Shift dialogs when Revert is clicked

    def __init__(self, parent=None):
        """Build the 2D dual-viewer window and initialize its state.

        Args:
            parent (QWidget): Parent widget, or None for a top-level window.

        Returns:
            None
        """
        super().__init__(parent)
        self.setWindowTitle("2D FITS Dual Viewer")

        self.setWindowFlags(Qt.Window)
        fit_to_screen(self, 1600, 680)

        self.image_left = None
        self.header_left = None
        self.image_right = None
        self.header_right = None
        # Source file basename per panel, for Save Region's descriptive text.
        self.filename_left = None
        self.filename_right = None
        # Full path and HDU index per panel, for the header window.
        self.filepath_left = None
        self.filepath_right = None
        self.hdu_index_left = None
        self.hdu_index_right = None
        # Optional per-pixel coverage fraction (0-1) for reprojected images,
        # saved as a "COVERAGE" HDU; flux sums value*pixel_area*coverage.
        self.coverage_left = None
        self.coverage_right = None

        self._init_state()
        self._init_ui()

    def closeEvent(self, event):
        """Drop this window's collapsible groups from the shared registry and free its images on close.

        Args:
            event (QCloseEvent): Close event Qt sends to the widget.

        Returns:
            None
        """
        for group in (getattr(self, 'convolution_group', None), getattr(self, 'superimposition_group', None)):
            try:
                if group in CollapsibleButtonGroup._all_groups:
                    CollapsibleButtonGroup._all_groups.remove(group)
            except Exception:
                pass
        self.image_left = None
        self.image_right = None
        self.base_image_left = None
        self.base_image_right = None
        gc.collect()
        event.accept()

    def _init_state(self):
        """Initialize state variables.

        Args:
            None

        Returns:
            None
        """
        self.active_shape = None
        self.active_target = None
        self.last_selection_left = None
        self.last_selection_right = None
        # Region-interaction state machine per side:
        # idle -> drawing -> placed -> editing (see _set_region_state).
        self.region_state = {"left": "idle", "right": "idle"}
        self.last_contour_right_wcs = None
        self.last_contour_right_level = None
        self.slice1_scale = ScaleSettings()
        self.slice2_scale = ScaleSettings()
        self.slice1_cmap = 'magma'
        self.slice2_cmap = 'magma'
        
        self.wcs_left = None
        self.wcs_right = None
        # Why a panel has no sky coordinates (str), or None when it has them.
        self.sky_problem_left = None
        self.sky_problem_right = None
        self.base_image_left = None
        self.base_header_left = None
        self.cum_angle_left = 0.0
        
        self.base_image_right = None
        self.base_header_right = None
        self.cum_angle_right = 0.0

        # Shift of each panel since its file was loaded, as (RA east, Dec north) in arcseconds.
        self.panel_shift = {"left": (0.0, 0.0), "right": (0.0, 0.0)}

        # Last values of the Rotate dialog, shown again the next time it opens.
        self.rotate_angle = 90.0
        self.rotate_clockwise = False

        # Last values of the Plot Contour dialog of each panel, shown again the next time it opens.
        self.contour_dialog_values = {"left": {}, "right": {}}

        # Coverage map of each image as loaded. Rotation drops the live one.
        self.base_coverage_left = None
        self.base_coverage_right = None

        # Contour tracking variables for saving
        self.last_contour_left_img = None
        self.last_contour_left_wcs = None
        self.last_contour_left_level = None
        
        self.last_contour_right_img = None
        self.last_contour_right_wcs = None
        self.last_contour_right_level = None

    def _init_ui(self):
        """Build every UI section in order.

        Args:
            None

        Returns:
            None
        """
        # Stats labels - WordWrap enabled to prevent text cutoff
        self.stats1_label = QLabel("Intensity:\n-")
        self.stats1_label.setMinimumWidth(150)
        self.stats1_label.setWordWrap(True)
        self.stats1_label.setStyleSheet("font-size: 10pt; font-weight: bold;")
        
        self.stats2_label = QLabel("Intensity:\n-")
        self.stats2_label.setMinimumWidth(150)
        self.stats2_label.setWordWrap(True)
        self.stats2_label.setStyleSheet("font-size: 10pt; font-weight: bold;")

        self.rotation1_label = QLabel("Rotation: -")
        self.rotation1_label.setStyleSheet("font-size: 10pt;")

        self.rotation2_label = QLabel("Rotation: -")
        self.rotation2_label.setStyleSheet("font-size: 10pt;")

        self.shift1_label = QLabel("Shift: -")
        self.shift1_label.setStyleSheet("font-size: 10pt;")

        self.shift2_label = QLabel("Shift: -")
        self.shift2_label.setStyleSheet("font-size: 10pt;")

        self.hover1_label = QLabel("Cursor Info:\n-")
        self.hover1_label.setMinimumWidth(150)
        self.hover1_label.setWordWrap(True)
        self.hover1_label.setStyleSheet("font-size: 10pt; color: #333;")
        
        self.hover2_label = QLabel("Cursor Info:\n-")
        self.hover2_label.setMinimumWidth(150)
        self.hover2_label.setWordWrap(True)
        self.hover2_label.setStyleSheet("font-size: 10pt; color: #333;")

        self._init_plots()
        self._init_shape_controls()
        self._setup_main_layout()

    def _init_plots(self):
        """Initialize matplotlib figures and canvases.

        Args:
            None

        Returns:
            None
        """
        self.slice1_fig = Figure(figsize=(5, 5), dpi=100)
        self.slice1_canvas = FigureCanvas(self.slice1_fig)
        self.slice1_plotter = SlicePlotter(self.slice1_fig)
        self.slice1_toolbar = NavigationToolbar(self.slice1_canvas, self)
        self.slice1_canvas.mpl_connect("button_press_event", lambda e: self._on_slice_click(e, "left"))
        self.slice1_canvas.mpl_connect("motion_notify_event", lambda e: self._on_slice_hover(e, "left"))
        
        self.slice2_fig = Figure(figsize=(5, 5), dpi=100)
        self.slice2_canvas = FigureCanvas(self.slice2_fig)
        self.slice2_plotter = SlicePlotter(self.slice2_fig)
        self.slice2_toolbar = NavigationToolbar(self.slice2_canvas, self)
        self.slice2_canvas.mpl_connect("button_press_event", lambda e: self._on_slice_click(e, "right"))
        self.slice2_canvas.mpl_connect("motion_notify_event", lambda e: self._on_slice_hover(e, "right"))

        self.region_selector_left = RegionSelector(
            self.slice1_plotter.ax,
            self.slice1_canvas,
            lambda mask, patch, coords: self._handle_region_select(mask, patch, coords, "left")
        )
        self.region_selector_right = RegionSelector(
            self.slice2_plotter.ax,
            self.slice2_canvas,
            lambda mask, patch, coords: self._handle_region_select(mask, patch, coords, "right")
        )

    # The colormap and scale tools run in DualPanelViewMixin. These hooks tie them to the two images.
    def _scale_image(self, target):
        """Give the image that the scale dialog works on for one panel.

        Args:
            target (str): Panel to read from, 'left' or 'right'.

        Returns:
            image (numpy.ndarray): 2D image shown in the panel, or None if the panel has none.
        """
        return self.image_left if target == 'left' else self.image_right

    def _redraw_panel(self, target):
        """Draw the image of one panel again. It does nothing if the panel has no image.

        Args:
            target (str): Panel to redraw, 'left' or 'right'.

        Returns:
            None
        """
        if self._scale_image(target) is not None:
            self.display_image(target)

    def _set_panel_cmap(self, target, cmap):
        """Store the colormap of one panel and draw its image again.

        Args:
            target (str): Panel to recolor, 'left' or 'right'.
            cmap (str): Matplotlib colormap name.

        Returns:
            None
        """
        if target == 'left':
            self.slice1_cmap = cmap
        else:
            self.slice2_cmap = cmap
        self._redraw_panel(target)

    # Words of the sidebar tooltips. DualPanelViewMixin builds the buttons.
    _panel_words = {
        "shapes": {
            "POINT": "Select one pixel.",
            "RECTANGLE": "Select a rectangle.",
            "ELLIPSE": "Select an ellipse.",
            "POLYGON": "Select a freehand shape.",
        },
        "colormap": "Change the color map of the {side} image.",
        "clear": "Clear the selection on the {side} image.",
        "save": "Save the {side} image as a 2D FITS (only the region, if one is drawn)",
    }

    def _init_shape_controls(self):
        """Initialize the sidebar buttons of the two panels, and the bottom row of groups.
        The shared buttons come from DualPanelViewMixin. Rotate, Shift and Contour are only here.

        Args:
            None

        Returns:
            None
        """
        self._init_panel_buttons()

        # Rotate, Shift and Contour: one button per panel, under the other sidebar buttons.
        # They stay off until an image loads into the panel.
        self.rotate_btn_l = self._make_rotate_button("left")
        self.rotate_btn_r = self._make_rotate_button("right")
        self.shift_btn_l = self._make_shift_button("left")
        self.shift_btn_r = self._make_shift_button("right")
        self.contour_btn_l = self._make_contour_button("left")
        self.contour_btn_r = self._make_contour_button("right")

        for btn in (self.rotate_btn_l, self.rotate_btn_r, self.shift_btn_l, self.shift_btn_r,
                    self.contour_btn_l, self.contour_btn_r):
            btn.setEnabled(False)

        # Bottom row: collapsible groups, as in the 3D window. A button opens its own window or dialog.
        self.pair_convolution_btn = QPushButton("Pair Convolution")
        self.pair_convolution_btn.setToolTip(
            "Convolve the shorter-wavelength panel to match the longer-\n"
            "wavelength panel's PSF, reprojected onto its own grid.\n"
            "MIRI and NIRSpec only."
        )
        self.pair_convolution_btn.clicked.connect(self.prompt_and_match_resolution)

        self.batch_convolution_btn = QPushButton("Batch Convolution")
        self.batch_convolution_btn.setToolTip(
            "Select multiple 2D FITS files. All are convolved to the\n"
            "longest-wavelength file's PSF and reprojected onto its own\n"
            "grid. Result is downloaded as a ZIP. MIRI and NIRSpec only."
        )
        self.batch_convolution_btn.clicked.connect(self._open_batch_match_dialog)

        self.pair_superimposition_btn = QPushButton("Pair Superimposition")
        self.pair_superimposition_btn.setToolTip(
            "Draw one panel's image as a colormap or as contours over the other panel,\n"
            "matched by sky coordinates."
        )
        self.pair_superimposition_btn.clicked.connect(self._open_pair_superimposition_window)

        # On only while a panel shows a superimposed layer.
        self.clear_superimposition_btn = QPushButton("Clear Superimposition")
        self.clear_superimposition_btn.setToolTip(
            "Remove the superimposed layers from the panels, and show the panel contours again.")
        self.clear_superimposition_btn.setEnabled(False)
        self.clear_superimposition_btn.clicked.connect(self._clear_superimposition)

        self.batch_superimposition_btn = QPushButton("Batch Superimposition")
        self.batch_superimposition_btn.setToolTip(
            "Select 2D FITS files and draw them as colormap images and contours over a base image."
        )
        self.batch_superimposition_btn.clicked.connect(self._open_batch_superimposition_window)

        self.convolution_group = CollapsibleButtonGroup("Convolution")
        self.convolution_group.add_button(self.pair_convolution_btn)
        self.convolution_group.add_button(self.batch_convolution_btn)
        self.superimposition_group = CollapsibleButtonGroup("Superimposition")
        self.superimposition_group.add_button(self.pair_superimposition_btn)
        self.superimposition_group.add_button(self.clear_superimposition_btn)
        self.superimposition_group.add_button(self.batch_superimposition_btn)
        self._pair_superimposition_window = None
        self._batch_superimposition_window = None

    def _make_rotate_button(self, target):
        """Build a square button that opens the rotation dialog for one panel.

        Args:
            target (str): Panel the button applies to, 'left' or 'right'.

        Returns:
            btn (QPushButton): The configured button.
        """
        btn = QPushButton()
        set_button_icon(btn, "rotate")
        btn.setFixedSize(35, 35)
        btn.setStyleSheet("QPushButton { font-size: 18pt; }")
        btn.setToolTip(f"Rotate the {target} image by an angle that you choose.")
        btn.clicked.connect(lambda: self._open_rotate_dialog(target))
        return btn

    def _make_shift_button(self, target):
        """Build a square button that opens the coordinate shift dialog for one panel.

        Args:
            target (str): Panel the button applies to, 'left' or 'right'.

        Returns:
            btn (QPushButton): The configured button.
        """
        btn = QPushButton()
        set_button_icon(btn, "shift")
        btn.setFixedSize(35, 35)
        btn.setStyleSheet("QPushButton { font-size: 18pt; }")
        btn.setToolTip(f"Shift the sky coordinates of the {target} image, to correct a pointing offset.")
        btn.clicked.connect(lambda: self._open_shift_dialog(target))
        return btn

    def _open_shift_dialog(self, target):
        """Ask for a shift in RA and Dec, then move the sky coordinates of one panel.

        Args:
            target (str): Panel to shift, 'left' or 'right'.

        Returns:
            None
        """
        header = self.header_left if target == "left" else self.header_right
        problem = sky_wcs_problem(header)
        if problem is not None:
            QMessageBox.warning(self, "No Sky Coordinates", f"Shift needs complete sky coordinates.\n\n{problem}")
            return
        dialog = QDialog(self)
        dialog.setWindowTitle(f"Shift {target.capitalize()} Image")
        layout = QVBoxLayout(dialog)
        layout.addWidget(QLabel(self._shift_text(*header_shift(header))))
        layout.addWidget(QLabel(
            "This moves the sky coordinates of the image. The picture does not move.\n"
            "The values add to the shift above.\n"
            "The region and the contours of this panel are removed."))

        spins = []
        for text, tip in (("RA (to the east):", "A negative value moves the coordinates to the west."),
                          ("Dec (to the north):", "A negative value moves the coordinates to the south.")):
            row = QHBoxLayout()
            row.addWidget(QLabel(text))
            spin = QDoubleSpinBox()
            spin.setRange(-3600.0, 3600.0)
            spin.setDecimals(3)
            spin.setSingleStep(0.1)
            spin.setSuffix(' "')
            spin.setToolTip(f"Angle on the sky, in arcseconds. {tip}")
            row.addWidget(spin)
            layout.addLayout(row)
            spins.append(spin)

        btn_layout = QHBoxLayout()
        ok_btn = QPushButton("Shift")
        ok_btn.clicked.connect(dialog.accept)
        revert_btn = QPushButton("Revert")
        revert_btn.setToolTip("Put back the coordinates that the image had when you loaded it.")
        revert_btn.setEnabled(any(self.panel_shift[target]))
        revert_btn.clicked.connect(lambda: dialog.done(self._REVERT_RESULT))
        cancel_btn = QPushButton("Cancel")
        cancel_btn.clicked.connect(dialog.reject)
        btn_layout.addWidget(ok_btn)
        btn_layout.addWidget(revert_btn)
        btn_layout.addWidget(cancel_btn)
        layout.addLayout(btn_layout)

        result = dialog.exec_()
        if result == QDialog.Accepted:
            self.shift_coordinates(target, spins[0].value(), spins[1].value())
        elif result == self._REVERT_RESULT:
            self._set_panel_shift(target, (0.0, 0.0))

    def shift_coordinates(self, target, ra_shift, dec_shift):
        """Add a shift to the sky coordinates of a panel image.

        Args:
            target (str): Panel to shift, 'left' or 'right'.
            ra_shift (float): Move to the east in arcseconds.
            dec_shift (float): Move to the north in arcseconds.

        Returns:
            None
        """
        if not ra_shift and not dec_shift:
            return
        ra_total, dec_total = self.panel_shift[target]
        self._set_panel_shift(target, (ra_total + ra_shift, dec_total + dec_shift))

    def _panel_header(self, target, shift):
        """Make the header of a panel from the loaded one, with its rotation and a shift.

        Args:
            target (str): Panel to read, 'left' or 'right'.
            shift (tuple): (RA east, Dec north) in arcseconds, from the loaded file.

        Returns:
            header (astropy.io.fits.Header): A new header.

        Raises:
            ValueError: The header has no complete sky coordinates.
        """
        is_left = target == "left"
        base_image = self.base_image_left if is_left else self.base_image_right
        header = (self.base_header_left if is_left else self.base_header_right).copy()
        turned = self.cum_angle_left if is_left else self.cum_angle_right
        if turned:
            header = rotate_image_with_header(base_image, header, turned)[1]
        if any(shift):
            header = shift_image_header(header, *shift)
        return header

    def _set_panel_shift(self, target, shift):
        """Give a panel the coordinates of its file moved by a shift. The pixels do not change.
        Everything that was placed by the old coordinates is removed.

        Args:
            target (str): Panel to change, 'left' or 'right'.
            shift (tuple): (RA east, Dec north) in arcseconds, from the loaded file.

        Returns:
            None
        """
        try:
            header = self._panel_header(target, shift)
        except ValueError as error:
            QMessageBox.warning(self, "WCS Error", str(error))
            return
        self.panel_shift[target] = shift
        if target == "left":
            self.header_left = header
        else:
            self.header_right = header
        self._clear_superimposition()
        self._remove_contours_from_other_panel("right" if target == "left" else "left")
        self.rebuild_axes(target, header)
        self.clear_region(target)
        self.display_image(target)
        self._update_shift_label(target)

    def _remove_contours_from_other_panel(self, target):
        """Remove the contours of a panel that were made from the image of the other panel.

        Args:
            target (str): Panel to clean, 'left' or 'right'.

        Returns:
            None
        """
        plotter = self.slice1_plotter if target == "left" else self.slice2_plotter
        contours = getattr(plotter, "contours", [])
        stale = [cset for cset in contours if getattr(cset, "from_other_panel", False)]
        if not stale:
            return
        for cset in stale:
            cset.remove()
        plotter.contours = [cset for cset in contours if cset not in stale]
        plotter.current_contour = plotter.contours[-1] if plotter.contours else None
        (self.slice1_canvas if target == "left" else self.slice2_canvas).draw()

    @staticmethod
    def _shift_text(ra_shift, dec_shift):
        """Write the shift of an image as text.

        Args:
            ra_shift (float): Move to the east in arcseconds.
            dec_shift (float): Move to the north in arcseconds.

        Returns:
            text (str): "Shift: none", or two lines with the RA and the Dec values.
        """
        if not round(ra_shift, 3) and not round(dec_shift, 3):
            return "Shift: none"
        return f'Shift RA: {ra_shift:+.3f}"\nShift Dec: {dec_shift:+.3f}"'

    def _update_shift_label(self, target):
        """Show the total shift of a panel in its left column, from the record in its header.

        Args:
            target (str): Panel to update, 'left' or 'right'.

        Returns:
            None
        """
        header = self.header_left if target == "left" else self.header_right
        label = self.shift1_label if target == "left" else self.shift2_label
        label.setText(self._shift_text(*header_shift(header)))

    def _make_contour_button(self, target):
        """Build a square button that opens a menu of contour actions for one panel.

        Args:
            target (str): Panel the button applies to, 'left' or 'right'.

        Returns:
            btn (QPushButton): The configured button.
        """
        btn = QPushButton()
        set_button_icon(btn, "contour")
        btn.setFixedSize(35, 35)
        btn.setStyleSheet("QPushButton { font-size: 18pt; }")
        menu = QMenu(btn)
        menu.addAction("Plot Contour...", lambda: self._prompt_and_contour(target))
        menu.addAction("Save Contour...", lambda: self._save_contour_txt(target))
        menu.addAction("Load Contour...", lambda: self._prompt_and_load_contour(target))
        menu.addAction("Clear Contours", lambda: self.clear_contours(target))
        btn.clicked.connect(lambda: menu.exec_(btn.mapToGlobal(btn.rect().bottomLeft())))
        btn.setToolTip(f"Plot, save, load, or clear contours on the {target} image.")
        return btn

    def _open_rotate_dialog(self, target):
        """Ask for an angle and a direction, then rotate one panel.

        Args:
            target (str): Panel to rotate, 'left' or 'right'.

        Returns:
            None
        """
        dialog = QDialog(self)
        dialog.setWindowTitle(f"Rotate {target.capitalize()} Image")
        layout = QVBoxLayout(dialog)

        turned = self.cum_angle_left if target == "left" else self.cum_angle_right
        layout.addWidget(QLabel(self._rotation_text(self._shown_rotation(target))))

        angle_layout = QHBoxLayout()
        angle_layout.addWidget(QLabel("Angle:"))
        angle_spin = QDoubleSpinBox()
        angle_spin.setRange(0.0, 360.0)
        angle_spin.setValue(self.rotate_angle)
        angle_spin.setSuffix(" °")
        angle_spin.setToolTip("Rotation angle, in degrees.")
        angle_layout.addWidget(angle_spin)
        layout.addLayout(angle_layout)

        direction_layout = QHBoxLayout()
        direction_layout.addWidget(QLabel("Direction:"))
        direction_combo = QComboBox()
        direction_combo.addItems(["Counter-Clockwise", "Clockwise"])
        direction_combo.setCurrentIndex(1 if self.rotate_clockwise else 0)
        direction_layout.addWidget(direction_combo)
        layout.addLayout(direction_layout)

        btn_layout = QHBoxLayout()
        ok_btn = QPushButton("Rotate")
        ok_btn.clicked.connect(dialog.accept)
        revert_btn = QPushButton("Revert")
        revert_btn.setToolTip("Put the image back in the orientation it had when you loaded it.")
        revert_btn.setEnabled(turned != 0)
        revert_btn.clicked.connect(lambda: dialog.done(self._REVERT_RESULT))
        cancel_btn = QPushButton("Cancel")
        cancel_btn.clicked.connect(dialog.reject)
        btn_layout.addWidget(ok_btn)
        btn_layout.addWidget(revert_btn)
        btn_layout.addWidget(cancel_btn)
        layout.addLayout(btn_layout)

        result = dialog.exec_()
        if result == QDialog.Accepted:
            self.rotate_angle = angle_spin.value()
            self.rotate_clockwise = direction_combo.currentIndex() == 1
            self.rotate_image(target, self.rotate_angle, self.rotate_clockwise)
        elif result == self._REVERT_RESULT:
            self._revert_rotation(target)

    def _revert_rotation(self, target):
        """Put a panel back to the image and header it had when it loaded.

        Args:
            target (str): Panel to revert, 'left' or 'right'.

        Returns:
            None
        """
        is_left = target == "left"
        base_image = self.base_image_left if is_left else self.base_image_right
        base_header = self.base_header_left if is_left else self.base_header_right
        if base_image is None or base_header is None:
            QMessageBox.warning(self, "No Image", f"Please load an image into the {target} panel first.")
            return

        if is_left:
            self.cum_angle_left = 0.0
        else:
            self.cum_angle_right = 0.0
        # The rotation goes back. A shift of the panel stays.
        header = self._panel_header(target, self.panel_shift[target])
        if is_left:
            self.image_left = base_image.copy()
            self.header_left = header
            self.coverage_left = self.base_coverage_left
        else:
            self.image_right = base_image.copy()
            self.header_right = header
            self.coverage_right = self.base_coverage_right

        self.rebuild_axes(target, header.copy())
        self.clear_region(target)
        self.display_image(target, title=self.filename_left if is_left else self.filename_right)
        self._update_rotation_label(target)

    @staticmethod
    def _rotation_text(total_angle):
        """Write the net rotation of an image as text, in the shorter direction.

        Args:
            total_angle (float): Net rotation in degrees. A positive value is clockwise.

        Returns:
            text (str): For example "Rotation: 60° CW", "Rotation: 90° CCW" or "Rotation: 0°".
        """
        net = total_angle % 360.0
        if net > 180.0:
            net -= 360.0
        net = round(net, 1)
        if net == 0:
            return "Rotation: 0°"
        return f"Rotation: {abs(net):g}° {'CW' if net > 0 else 'CCW'}"

    def _shown_rotation(self, target):
        """Give the rotation of a panel image from the original: the one that its file records,
        plus the rotations since the file was loaded.

        Args:
            target (str): Panel to read, 'left' or 'right'.

        Returns:
            angle (float): Rotation in degrees. A positive value is clockwise.
        """
        header = self.base_header_left if target == "left" else self.base_header_right
        turned = self.cum_angle_left if target == "left" else self.cum_angle_right
        return turned if header is None else header_rotation(header) + turned

    def _update_rotation_label(self, target):
        """Show the net rotation of a panel in its left column.

        Args:
            target (str): Panel to update, 'left' or 'right'.

        Returns:
            None
        """
        label = self.rotation1_label if target == "left" else self.rotation2_label
        label.setText(self._rotation_text(self._shown_rotation(target)))

    def _open_batch_match_dialog(self):
        """Open the batch resolution-matching dialog.

        Args:
            None

        Returns:
            None
        """
        dialog = BatchMatchResolutionDialog(self)
        dialog.exec_()

    def _prompt_and_contour(self, target):
        """Ask for the source, sigma levels and color, then plot a WCS contour on one panel.

        Args:
            target (str): Panel to plot the contour on, 'left' or 'right'.

        Returns:
            None
        """
        dialog = QDialog(self)
        dialog.setWindowTitle(f"Plot WCS Contour ({target.capitalize()} Image)")
        dialog.setMinimumWidth(400)
        layout = QVBoxLayout(dialog)

        # 1. Source Image
        source_layout = QHBoxLayout()
        source_layout.addWidget(QLabel("Generate contour FROM:"))
        source_combo = QComboBox()
        source_combo.addItems(["Same Image (Self)", "Other Image (Match WCS)"])
        source_layout.addWidget(source_combo)
        layout.addLayout(source_layout)

        # 2. Sigma - LOCAL variable, not self.sigma_input
        sigma_layout = QHBoxLayout()
        sigma_layout.addWidget(QLabel("Sigma (blank = measured from the image):"))
        sigma_input = QLineEdit()          # ← local, not self.
        sigma_input.setPlaceholderText("Auto")
        sigma_input.setMinimumWidth(120)
        sigma_layout.addWidget(sigma_input)
        layout.addLayout(sigma_layout)

        # 3. Sigma levels - comma-separated multipliers
        level_layout = QHBoxLayout()
        level_layout.addWidget(QLabel("Levels (e.g. 3, 5, 50%):"))
        level_input = QLineEdit()          # ← local, not self.
        level_input.setText("3, 5, 10")
        level_input.setPlaceholderText("e.g. 3, 5, 50%")
        level_input.setMinimumWidth(120)
        level_layout.addWidget(level_input)
        layout.addLayout(level_layout)

        layout.addWidget(QLabel(
            "<i>A number N draws a line at the median of the image plus N × sigma.<br>"
            "A number with %, for example 50%, draws a line at that percent of the peak.</i>"
        ))

        # 4. Color
        color_layout = QHBoxLayout()
        color_layout.addWidget(QLabel("Contour Color:"))
        color_combo = QComboBox()
        color_combo.addItems(["white", "red", "green", "cyan", "magenta", "yellow", "gray", "black"])
        color_layout.addWidget(color_combo)
        layout.addLayout(color_layout)

        last = self.contour_dialog_values[target]
        if last:
            source_combo.setCurrentIndex(last["source"])
            sigma_input.setText(last["sigma"])
            level_input.setText(last["levels"])
            color_combo.setCurrentText(last["color"])

        # Buttons
        btn_layout = QHBoxLayout()
        ok_btn = QPushButton("Plot")
        ok_btn.clicked.connect(dialog.accept)
        cancel_btn = QPushButton("Cancel")
        cancel_btn.clicked.connect(dialog.reject)
        btn_layout.addWidget(ok_btn)
        btn_layout.addWidget(cancel_btn)
        layout.addLayout(btn_layout)

        if dialog.exec_() == QDialog.Accepted:
            source      = "self" if source_combo.currentIndex() == 0 else "other"
            sigma_str   = sigma_input.text().strip()    # ← read from local var
            levels_str  = level_input.text().strip()    # ← read from local var
            color       = color_combo.currentText().strip()
            self.contour_dialog_values[target] = {
                "source": source_combo.currentIndex(), "sigma": sigma_str, "levels": levels_str, "color": color}
            self._apply_contour(target, source, sigma_str, levels_str, color)

    def _apply_contour(self, target, source, sigma_str, levels_str, color):
        """Compute background-relative sigma-level contours and plot them.

        Args:
            target (str): Panel to draw the contour on, 'left' or 'right'.
            source (str): 'self' (own image) or 'other' (the other panel).
            sigma_str (str): Sigma typed by the user, or '' for
                the automatic sigma-clipped estimate.
            levels_str (str): Comma-separated levels. A number is a multiple of sigma,
                and a number with a % sign is a percent of the peak.
            color (str): Matplotlib color name for the contour lines.

        Returns:
            None
        """
        target_plotter = self.slice1_plotter if target == 'left' else self.slice2_plotter

        def get_2d_wcs(header):
            """Build a strictly-2D WCS from a FITS header, dropping extra axes.

            Args:
                header (astropy.io.fits.Header): FITS header, or None.

            Returns:
                wcs (astropy.wcs.WCS): The 2D WCS, or None if header is None.
            """
            if header is None: return None
            w = WCS(header)
            while w.pixel_n_dim > 2:
                w = w.dropaxis(2)
            return w

        target_wcs = get_2d_wcs(self.header_left if target == 'left' else self.header_right)

        if source == 'self':
            source_img = self.image_left  if target == 'left' else self.image_right
            source_wcs = target_wcs
        else:
            source_img = self.image_right if target == 'left' else self.image_left
            source_wcs = get_2d_wcs(self.header_right if target == 'left' else self.header_left)

        if source_img is None:
            QMessageBox.warning(self, "Missing Data", "Source image is not loaded.")
            return
        if source == 'other' and (self.header_left is None or self.header_right is None):
            QMessageBox.warning(self, "Missing Data", "Both images must be loaded.")
            return
        if source == 'other':
            for side, side_header, side_name in (("left", self.header_left, self.filename_left),
                                                 ("right", self.header_right, self.filename_right)):
                problem = sky_wcs_problem(side_header)
                if problem is not None:
                    QMessageBox.warning(
                        self, "No Sky Coordinates",
                        "A contour from the other image needs complete sky coordinates in both images.\n\n"
                        f"{side_name or side + ' panel'}: {problem}")
                    return

        # The same levels as the Superimposition tables: multiples of sigma, or percents of the peak.
        try:
            band_levels = contour_levels(source_img, levels_str, sigma_str)
        except ValueError as error:
            QMessageBox.warning(self, "Invalid Input", str(error))
            return
        try:
            check_levels_inside_data(source_img, band_levels)
        except ValueError as error:
            QMessageBox.warning(self, "No Contour", str(error))
            return

        ax = target_plotter.ax
        if not hasattr(target_plotter, 'contours'):
            target_plotter.contours = []

        # Track for save/clear
        source_side = target if source == 'self' else ('right' if target == 'left' else 'left')
        source_lines = contour_source_lines(self.filename_left if source_side == 'left' else self.filename_right,
                                            self.header_left if source_side == 'left' else self.header_right)
        if target == 'left':
            self.last_contour_left_img   = source_img
            self.last_contour_left_wcs   = source_wcs
            self.last_contour_left_level = band_levels[0]
        else:
            self.last_contour_right_img   = source_img
            self.last_contour_right_wcs   = source_wcs
            self.last_contour_right_level = band_levels[0]

        try:
            kwargs = {'levels': band_levels, 'alpha': 0.8}
            if source == 'other':
                kwargs['transform'] = ax.get_transform(source_wcs)
            cset = ax.contour(source_img, colors=[color], linewidths=1.5, **kwargs)
            # Save Contour writes these lines with the levels of this set.
            cset.source_lines = source_lines
            # A shift of the other panel removes this contour, which its coordinates placed.
            cset.from_other_panel = source == 'other'
            
            target_plotter.contours.append(cset)
            target_plotter.current_contour = cset

            if target == 'left': self.slice1_canvas.draw()
            else:                 self.slice2_canvas.draw()

        except Exception as e:
            QMessageBox.critical(self, "Contour Error", f"Could not generate contours:\n{str(e)}")
            traceback.print_exc()

    def clear_contours(self, target):
        """Remove every contour artist from a panel.

        Args:
            target (str): Panel to clear, 'left' or 'right'.

        Returns:
            None
        """
        plotter = self.slice1_plotter if target == "left" else self.slice2_plotter
        
        if hasattr(plotter, 'contours'):
            for contour_set in plotter.contours:
                if hasattr(contour_set, 'collections'):
                    for c in contour_set.collections:
                        try: c.remove()
                        except Exception: pass
                else:
                    try: contour_set.remove()
                    except Exception: pass
            plotter.contours = []
            
        if hasattr(plotter, 'current_contour') and plotter.current_contour:
            if hasattr(plotter.current_contour, 'collections'):
                for c in plotter.current_contour.collections:
                    try: c.remove()
                    except Exception: pass
            else:
                try: plotter.current_contour.remove()
                except Exception: pass
            plotter.current_contour = None
            
        if target == "left":
            self.slice1_canvas.draw()
            self.last_contour_left_img = None
            self.last_contour_left_level = None
        else:
            self.slice2_canvas.draw()
            self.last_contour_right_img = None
            self.last_contour_right_level = None
        self._update_clear_superimposition_button()

    def _save_contour_txt(self, target):
        """Write the coordinates of every contour set on a panel to a text/CSV file.

        Args:
            target (str): Panel whose contours to save, 'left' or 'right'.

        Returns:
            None
        """
        plotter = self.slice1_plotter if target == 'left' else self.slice2_plotter
        wcs_obj = self.wcs_left       if target == 'left' else self.wcs_right
        csets   = getattr(plotter, 'contours', [])

        if not csets:
            QMessageBox.warning(self, "No Contour",
                                f"No contour found on the {target} panel.")
            return

        fname, _ = save_file_name(
            self, f"Save Contour ({target.capitalize()})",
            filter="Text files (*.txt)")
        if not fname:
            return
        if not (fname.endswith('.txt') or fname.endswith('.csv')):
            fname += '.txt'

        try:
            # The lines are in the pixel positions of this panel, also a contour from the other image.
            # A loaded contour has the lines about its image from the file that it was loaded from.
            groups = [(cset.source_lines, contour_segments(cset)) for cset in csets]
            has_sky = save_contour_file(fname, groups, wcs_obj)

            message = f"Contour coordinates saved to:\n{fname}"
            if not has_sky:
                message += "\n\nThe RA and Dec columns are empty, because the image has no complete sky coordinates."
            QMessageBox.information(self, "Saved", message)

        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to save contour:\n{str(e)}")
            traceback.print_exc()

    def _prompt_and_load_contour(self, target):
        """Ask for a saved contour file and a color, then overlay the contour on one panel.

        Args:
            target (str): Panel that gets the loaded contour, 'left' or 'right'.

        Returns:
            None
        """
        fname, _ = open_file_name(
            self, "Open Contour Text File", filter="Text files (*.txt *.csv)"
        )
        if not fname:
            return
            
        # Ask for contour color
        colors = ["white", "red", "green", "cyan", "magenta", "yellow", "black"]
        color, ok = QInputDialog.getItem(
            self, "Contour Color", "Select contour line color:", colors, 0, False
        )
        
        if ok and color:
            self._apply_loaded_contour(target, fname, color)

    def _apply_loaded_contour(self, target, fname, color):
        """Loads a saved contour and plots it, reprojected onto this panel's own WCS.

        Args:
            target (str): Panel to plot on, 'left' or 'right'.
            fname (str): Path to the saved contour text/CSV file.
            color (str): Matplotlib color name for the contour lines.

        Returns:
            None
        """
        target_plotter = self.slice1_plotter if target == 'left' else self.slice2_plotter
        target_img = self.image_left if target == 'left' else self.image_right
        target_wcs = self.wcs_left if target == 'left' else self.wcs_right

        if target_img is None:
            QMessageBox.warning(self, "No Target Image", f"Load an image in the {target} panel first.")
            return

        try:
            groups, used_sky = read_contour_groups(fname, target_wcs)
            if not used_sky:
                QMessageBox.warning(
                    self, "No WCS Alignment",
                    "This contour file has no RA/Dec, or this panel has no WCS, "
                    "so it will be plotted at its saved pixel coordinates.\n\n"
                    "It will only line up correctly if this panel uses the exact "
                    "same pixel grid as the panel it was saved from.")

            ax = target_plotter.ax

            if not hasattr(target_plotter, 'contours'):
                target_plotter.contours = []
            
            class DummyContourSet:
                def __init__(self, line, segments, source_lines):
                    """Wrap a plain Line2D so it looks like a QuadContourSet.
                    The levels and allsegs are what Save Contour reads from a contour set.

                    Args:
                        line (matplotlib.lines.Line2D): Plotted contour line.
                        segments (list): The (level, vertices) tuples that were loaded from the file.
                        source_lines (list): The header lines about the image, from the loaded file.

                    Returns:
                        None
                    """
                    self.collections = [line]
                    self.levels = [level for level, _ in segments]
                    self.allsegs = [[points] for _, points in segments]
                    self.source_lines = source_lines

            # Each group of the file is one set, so Save Contour keeps its image lines.
            for source_lines, segments in groups:
                x_plot, y_plot = contour_line_arrays(segments)
                contour_line, = ax.plot(x_plot, y_plot, color=color, linewidth=1.5, alpha=0.8, zorder=10)
                contour_set = DummyContourSet(contour_line, segments, source_lines)
                target_plotter.contours.append(contour_set)
                target_plotter.current_contour = contour_set

            if target == 'left': self.slice1_canvas.draw()
            else: self.slice2_canvas.draw()
            
            QMessageBox.information(self, "Loaded", f"Successfully loaded contour from {os.path.basename(fname)}")
            
        except Exception as e:
            QMessageBox.critical(self, "Load Error", f"Failed to plot saved contour:\n{str(e)}")
            traceback.print_exc()

    def _read_pair_panels(self):
        """Give the two panel images as they are now, for Pair Superimposition.

        Args:
            None

        Returns:
            panels (dict): The keys 'left' and 'right', each with the image, wcs, header and filename.

        Raises:
            ValueError: A panel has no image, or its image has no complete sky coordinates.
        """
        if self.image_left is None or self.image_right is None:
            raise ValueError("Load an image in BOTH panels before superimposing.")
        panels = {}
        for side, image, wcs, header, filename in (
                ("left", self.image_left, self.wcs_left, self.header_left, self.filename_left),
                ("right", self.image_right, self.wcs_right, self.header_right, self.filename_right)):
            if wcs is None or not wcs.has_celestial:
                problem = self.sky_problem_left if side == "left" else self.sky_problem_right
                raise ValueError(
                    "Both images must have complete sky coordinates to superimpose.\n\n"
                    f"{filename or side + ' panel'}: {problem or 'The header has no sky coordinates.'}")
            panels[side] = {"image": image, "wcs": wcs, "header": header,
                            "filename": filename or f"{side} panel"}
        return panels

    def _open_pair_superimposition_window(self):
        """Open the Pair Superimposition window for the two images that the panels show.
        An older Pair window is closed, so the window starts with the default rows.

        Args:
            None

        Returns:
            None
        """
        try:
            window = PairSuperimpositionWindow(
                self._read_pair_panels, self._draw_pair_superimposition, parent=self)
        except ValueError as error:
            QMessageBox.warning(self, "Superimposition Error", str(error))
            return
        if self._pair_superimposition_window is not None:
            self._pair_superimposition_window.close()
        self._pair_superimposition_window = window
        self._pair_superimposition_window.show()
        self._pair_superimposition_window.raise_()
        self._pair_superimposition_window.activateWindow()

    def _open_batch_superimposition_window(self):
        """Open the Batch Superimposition window, or bring it forward if it is already open.
        The window loads its own files, so the panels can be empty.

        Args:
            None

        Returns:
            None
        """
        if self._batch_superimposition_window is None:
            self._batch_superimposition_window = SuperimpositionWindow(parent=self)
        if self._batch_superimposition_window.isHidden():
            self._batch_superimposition_window.showMaximized()
        self._batch_superimposition_window.show()
        self._batch_superimposition_window.raise_()
        self._batch_superimposition_window.activateWindow()

    def _superimposition_artists(self, plotter):
        """Find the images, contour sets and shift note that Pair Superimposition drew on a panel.

        Args:
            plotter (SlicePlotter): Panel plotter to search.

        Returns:
            artists (list): The artists that carry the superimposition mark.
        """
        if plotter.ax is None:
            return []
        return [artist for artist in list(plotter.ax.images) + list(plotter.ax.collections) + list(plotter.ax.texts)
                if getattr(artist, "_is_superimposition", False)]

    def _panels_with_superimposition(self):
        """Find the panels that Pair Superimposition changed.

        Args:
            None

        Returns:
            panels (list): Names of the panels, 'left' or 'right', with a layer, a faded image or a hidden contour.
        """
        return [side for side, plotter in (("left", self.slice1_plotter), ("right", self.slice2_plotter))
                if self._superimposition_artists(plotter) or self._faded_base_images(plotter)
                or self._hidden_contours(plotter)]

    def _hidden_contours(self, plotter):
        """Find the panel contours that Pair Superimposition hid.

        Args:
            plotter (SlicePlotter): Panel plotter to search.

        Returns:
            artists (list): The contour artists to show again.
        """
        return [artist for artist in self._contour_artists(plotter)
                if getattr(artist, "_hidden_by_superimposition", False)]

    def _faded_base_images(self, plotter):
        """Find the panel image that Pair Superimposition made transparent.

        Args:
            plotter (SlicePlotter): Panel plotter to search.

        Returns:
            artists (list): The images that carry the opacity to give back.
        """
        if plotter.ax is None:
            return []
        return [artist for artist in plotter.ax.images if hasattr(artist, "_alpha_before_superimposition")]

    def _update_clear_superimposition_button(self):
        """Turn Clear Superimposition on when a panel shows a superimposition, and off when none does.

        Args:
            None

        Returns:
            None
        """
        self.clear_superimposition_btn.setEnabled(bool(self._panels_with_superimposition()))

    def _remove_superimposition_layers(self):
        """Remove the superimposition from every panel that shows one.

        Args:
            None

        Returns:
            panels (list): Names of the panels that had a superimposition.
        """
        sides = self._panels_with_superimposition()
        for side in sides:
            self._restore_panel(self.slice1_plotter if side == "left" else self.slice2_plotter)
        return sides

    def _restore_panel(self, plotter):
        """Take the superimposed layers off one panel, and show its own image and contours again.

        Args:
            plotter (SlicePlotter): Panel plotter to restore.

        Returns:
            None
        """
        for artist in self._superimposition_artists(plotter):
            artist.remove()
        for artist in self._faded_base_images(plotter):
            artist.set_alpha(artist._alpha_before_superimposition)
            del artist._alpha_before_superimposition
        # The newest contour is in this list twice, so the mark is set to False and not deleted.
        for artist in self._hidden_contours(plotter):
            artist.set_visible(True)
            artist._hidden_by_superimposition = False

    def _clear_superimposition(self):
        """Remove the superimposed layers from the panels, and show the hidden contours again.
        The rotation, region, color map and scale stay.

        Args:
            None

        Returns:
            None
        """
        for side in self._remove_superimposition_layers():
            plotter = self.slice1_plotter if side == "left" else self.slice2_plotter
            canvas = self.slice1_canvas if side == "left" else self.slice2_canvas
            plotter.ax.set_aspect('equal')
            canvas.draw()
        self._update_clear_superimposition_button()

    def _draw_pair_superimposition(self, images, rows):
        """Draw the rows after row 1 on the panel of row 1, and hide the contours of that panel.
        An earlier Produce is cleared first. If a row fails, no layer of this call stays.

        Args:
            images (dict): The keys 'left' and 'right', each with the image data of that panel.
            rows (list): SuperimpositionRow objects. The source of row 1 names the base panel.

        Returns:
            None

        Raises:
            ValueError: There is no row, row 1 is not an Image row, or a row cannot be drawn.
        """
        if not rows:
            raise ValueError("There is no row to draw.")
        # Checked before anything changes, so a refused Produce keeps the earlier layers.
        check_layers(images, rows)
        side = rows[0].source
        plotter = self.slice1_plotter if side == "left" else self.slice2_plotter
        canvas = self.slice1_canvas if side == "left" else self.slice2_canvas
        ax = plotter.ax
        self._clear_superimposition()
        xlim, ylim = ax.get_xlim(), ax.get_ylim()
        before = set(ax.images) | set(ax.collections)
        base_images = list(ax.images)
        try:
            artists = draw_layers(ax, images, rows)
        except Exception:
            for artist in (set(ax.images) | set(ax.collections)) - before:
                artist.remove()
            canvas.draw()
            self._update_clear_superimposition_button()
            raise
        for artist in artists:
            artist._is_superimposition = True
        # The panel shows only what the table says, so its own contours are hidden until Clear.
        for artist in self._contour_artists(plotter):
            if hasattr(artist, "set_visible"):
                artist.set_visible(False)
                artist._hidden_by_superimposition = True
        if rows[0].alpha < 1.0:
            for artist in base_images:
                artist._alpha_before_superimposition = artist.get_alpha()
                artist.set_alpha(rows[0].alpha)
        # The white grid lines hide the colors of a superimposition. The Grid button brings them back.
        (self.grid_btn_l if side == "left" else self.grid_btn_r).setChecked(False)
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        canvas.draw()
        self._update_clear_superimposition_button()

    def _make_source_label(self):
        """Make the line above a panel that names its instrument, map and file.
        The label clips a long text instead of widening the panel.

        Args:
            None

        Returns:
            label (QLabel): The label, with the text for an empty panel.
        """
        label = QLabel("No image loaded")
        label.setStyleSheet("font-weight: bold;")
        label.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
        return label

    def _setup_main_layout(self):
        """Set up the main application layout.

        Args:
            None

        Returns:
            None
        """
        main_layout = QVBoxLayout()
        top_layout = QHBoxLayout()

        left_half = QHBoxLayout()
        
        self.open_left_btn = QPushButton("Load 2D FITS (Left)")
        self.open_left_btn.setToolTip("Load a 2D FITS file in the left panel.")
        self.open_left_btn.clicked.connect(lambda: self.load_2d_fits("left"))

        self.header_left_btn = QPushButton("Header")
        self.header_left_btn.setToolTip("Show the FITS header of the left image.")
        self.header_left_btn.clicked.connect(lambda: self.show_header("left"))

        self.save_left_btn = QPushButton("Save FITS")
        self.save_left_btn.setToolTip("Save the left image and its header to a FITS file.")
        self.save_left_btn.clicked.connect(lambda: self.save_fits("left"))

        # Left Stats strictly bounded so they don't stretch Canvas space
        left_stats_layout = QVBoxLayout()
        left_stats_layout.addWidget(self.open_left_btn)
        left_stats_layout.addWidget(self.header_left_btn)
        left_stats_layout.addWidget(self.save_left_btn)
        left_stats_layout.addWidget(self.stats1_label)
        left_stats_layout.addSpacing(8)
        left_stats_layout.addWidget(self.rotation1_label)
        left_stats_layout.addWidget(self.shift1_label)
        left_stats_layout.addSpacing(8)
        left_stats_layout.addWidget(self.hover1_label)
        left_stats_layout.addStretch()
        
        left_stats_widget = QWidget()
        left_stats_widget.setLayout(left_stats_layout)
        left_stats_widget.setFixedWidth(max(180, left_stats_widget.sizeHint().width()))

        # Left Canvas allowed to freely resize
        self.source_label_left = self._make_source_label()
        left_slice_layout = QVBoxLayout()
        left_slice_layout.addWidget(self.source_label_left)
        left_slice_layout.addWidget(self.slice1_canvas)
        left_slice_layout.addWidget(self.slice1_toolbar)
        
        left_slice_widget = QWidget()
        left_slice_widget.setLayout(left_slice_layout)

        # Left Sidebar strictly bounded
        left_sidebar_widget = self._build_sidebar(
            [self.shape_buttons["left"][shape] for shape in ["POINT", "RECTANGLE", "ELLIPSE", "POLYGON"]]
            + [self.edit_shape_btn_l, self.erase_btn_l, self.grid_btn_l, self.color_btn_left,
               self.scale_btn_left, self.copy_menu_btn_l, self.region_menu_btn_l, self.save_slice_btn_l],
            [self.rotate_btn_l, self.shift_btn_l, self.contour_btn_l])

        left_half.addWidget(left_stats_widget, 0)
        left_half.addWidget(left_slice_widget, 1)
        left_half.addWidget(left_sidebar_widget, 0)

        # ================= RIGHT HALF =================
        right_half = QHBoxLayout()
        
        self.open_right_btn = QPushButton("Load 2D FITS (Right)")
        self.open_right_btn.setToolTip("Load a 2D FITS file in the right panel.")
        self.open_right_btn.clicked.connect(lambda: self.load_2d_fits("right"))

        self.header_right_btn = QPushButton("Header")
        self.header_right_btn.setToolTip("Show the FITS header of the right image.")
        self.header_right_btn.clicked.connect(lambda: self.show_header("right"))

        self.save_right_btn = QPushButton("Save FITS")
        self.save_right_btn.setToolTip("Save the right image and its header to a FITS file.")
        self.save_right_btn.clicked.connect(lambda: self.save_fits("right"))

        # Right Stats strictly bounded
        right_stats_layout = QVBoxLayout()
        right_stats_layout.addWidget(self.open_right_btn)
        right_stats_layout.addWidget(self.header_right_btn)
        right_stats_layout.addWidget(self.save_right_btn)
        right_stats_layout.addWidget(self.stats2_label)
        right_stats_layout.addSpacing(8)
        right_stats_layout.addWidget(self.rotation2_label)
        right_stats_layout.addWidget(self.shift2_label)
        right_stats_layout.addSpacing(8)
        right_stats_layout.addWidget(self.hover2_label)
        right_stats_layout.addStretch()
        
        right_stats_widget = QWidget()
        right_stats_widget.setLayout(right_stats_layout)
        right_stats_widget.setFixedWidth(max(180, right_stats_widget.sizeHint().width()))

        # Right Canvas allowed to freely resize
        self.source_label_right = self._make_source_label()
        right_slice_layout = QVBoxLayout()
        right_slice_layout.addWidget(self.source_label_right)
        right_slice_layout.addWidget(self.slice2_canvas)
        right_slice_layout.addWidget(self.slice2_toolbar)
        
        right_slice_widget = QWidget()
        right_slice_widget.setLayout(right_slice_layout)

        # Right Sidebar strictly bounded
        right_sidebar_widget = self._build_sidebar(
            [self.shape_buttons["right"][shape] for shape in ["POINT", "RECTANGLE", "ELLIPSE", "POLYGON"]]
            + [self.edit_shape_btn_r, self.erase_btn_r, self.grid_btn_r, self.color_btn_right,
               self.scale_btn_right, self.copy_menu_btn_r, self.region_menu_btn_r, self.save_slice_btn_r],
            [self.rotate_btn_r, self.shift_btn_r, self.contour_btn_r])

        right_half.addWidget(right_stats_widget, 0)
        right_half.addWidget(right_slice_widget, 1)
        right_half.addWidget(right_sidebar_widget, 0)

        top_layout.addLayout(left_half, 1)
        top_layout.addLayout(right_half, 1)

        group_bar = build_group_bar([self.convolution_group, self.superimposition_group])

        main_layout.addLayout(top_layout, 3)
        main_layout.addLayout(group_bar, 0)
        main_layout.addStretch(2)  # empty space fills the rest (no spectrum here)

        self.setLayout(main_layout)

    def _build_sidebar(self, buttons, extra_buttons):
        """Stack the sidebar buttons of one panel, with a gap before the extra buttons.

        Args:
            buttons (list): Buttons for the main column, from top to bottom.
            extra_buttons (list): Buttons for the 2D window only, shown below the gap.

        Returns:
            sidebar (QWidget): Widget that holds both groups of buttons.
        """
        sidebar = QWidget()
        layout = QVBoxLayout(sidebar)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(6)
        column = ResponsiveButtonColumn(buttons)
        # The column sizes its rows from sizeHint, but the buttons are taller.
        # Add the difference so the last button is not cut off.
        extra = max(button.height() - button.sizeHint().height() for button in buttons)
        column.setMinimumHeight(column.single_column_height() + max(0, extra))
        layout.addWidget(column)
        layout.addSpacing(12)
        for button in extra_buttons:
            layout.addWidget(button, 0, Qt.AlignLeft)
        layout.addStretch(1)
        return sidebar

    def show_header(self, target):
        """Show the FITS header of a panel, with a list of every HDU in its file.

        Args:
            target (str): Panel whose header to show, 'left' or 'right'.

        Returns:
            None
        """
        header = self.header_left if target == "left" else self.header_right
        
        if header is None:
            QMessageBox.warning(self, "No Image", "Please load an image first to view its header.")
            return

        path = self.filepath_left if target == "left" else self.filepath_right
        loaded_index = self.hdu_index_left if target == "left" else self.hdu_index_right
        old_window = getattr(self, f'header_window_{target}', None)
        if old_window is not None:
            old_window.close()
        try:
            header_window = HduHeaderDialog(self, target, path, loaded_index, parent=self)
        except Exception as e:
            QMessageBox.critical(self, "Header Error", f"Could not read the HDUs of the file:\n{e}")
            return
        header_window.show()
        setattr(self, f'header_window_{target}', header_window)

    def rebuild_axes(self, target, header):
        """Rebuild a panel's matplotlib axes from a FITS header's WCS.

        Args:
            target (str): Panel to rebuild, 'left' or 'right'.
            header (astropy.io.fits.Header): Header to build the WCS from.

        Returns:
            None
        """
        plotter = self.slice1_plotter if target == 'left' else self.slice2_plotter
        canvas  = self.slice1_canvas  if target == 'left' else self.slice2_canvas

        plotter.fig.clf()
        # Same share of the figure as the 3D slices, so a map fills the panel the same way.
        ax_rect = [0.13, 0.10, 0.70, 0.80]

        wcs_for_projection = None
        problem = None

        # --- Step 1: Build a clean, strictly-2D, SIP-free WCS ---
        try:
            wcs_for_projection, problem = viewer_wcs(header)

        except Exception as e:
            print(f"DEBUG rebuild_axes [{target}]: WCS parse FAILED -> {e}")
            wcs_for_projection = None
            problem = f"The coordinate keywords in the header cannot be read ({e})."

        # Store so hover readout can use it
        if target == 'left':
            self.wcs_left  = wcs_for_projection
            self.sky_problem_left = problem
        else:
            self.wcs_right = wcs_for_projection
            self.sky_problem_right = problem

        # --- Step 2: Create axes (WCSAxes if possible, plain fallback) ---
        try:
            if wcs_for_projection is None:
                raise ValueError("No valid WCS available for projection")
            plotter.ax = plotter.fig.add_axes(ax_rect, projection=wcs_for_projection)
        except Exception as e:
            print(f"DEBUG rebuild_axes [{target}]: WCSAxes FAILED, using plain axes -> {e}")
            plotter.ax = plotter.fig.add_axes(ax_rect)

        plotter.cbar_ax = None

        # The figure is clear, so the old contours are gone. Drop their records.
        plotter.contours = []
        plotter.current_contour = None

        # The figure was cleared above, so the old RegionSelector's patch
        # handlers would leak; disconnect it before rebinding a fresh selector.
        old_selector = self.region_selector_left if target == 'left' else self.region_selector_right
        if old_selector is not None and getattr(old_selector, 'interactive_patch', None) is not None:
            try:
                old_selector.interactive_patch.disconnect()
            except Exception:
                pass
            old_selector.interactive_patch = None

        if target == 'left':
            self.region_selector_left = RegionSelector(
                plotter.ax, canvas,
                lambda mask, patch, coords: self._handle_region_select(mask, patch, coords, 'left'))
        else:
            self.region_selector_right = RegionSelector(
                plotter.ax, canvas,
                lambda mask, patch, coords: self._handle_region_select(mask, patch, coords, 'right'))

        if target == 'left':
            self.last_selection_left = None
        else:
            self.last_selection_right = None
        if getattr(self, 'region_state', None) is not None:
            self._set_region_state(target, "idle")

    def load_2d_fits(self, target):
        """Open a file dialog and load a 2D FITS image into a panel.

        Args:
            target (str): Panel to load into, 'left' or 'right'.

        Returns:
            None
        """
        fname, _ = open_file_name(
            self, f"Load 2D FITS ({target.capitalize()})", filter="FITS files (*.fits *.fz *.fit)")
        
        if not fname:
            return

        # A new file closes the old header window, which lists the HDUs of the old file.
        old_window = getattr(self, f'header_window_{target}', None)
        if old_window is not None:
            old_window.close()
        self._load_panel_image(target, fname)

    def _load_panel_image(self, target, fname, hdu_index=None):
        """Load one 2D image from a FITS file into a panel.
        Without an HDU index, the first HDU that holds a 2D image loads.

        Args:
            target (str): Panel to load into, 'left' or 'right'.
            fname (str): Path of the FITS file.
            hdu_index (int): Index of the HDU to load, or None for the first 2D image.

        Returns:
            loaded (bool): True if the image is in the panel, False if the load failed.
        """
        try:
            self.clear_region(target)

            with fits.open(fname) as hdul:
                try:
                    found = select_2d_image(hdul, hdu_index)
                except CubeFileError as error:
                    QMessageBox.warning(
                        self, "3D Cube Not Supported",
                        f"{error}\n\n"
                        "The 2D viewer needs a single plane. Extract or collapse a "
                        "slice in the main window first, then open that saved 2D FITS here.")
                    return False
                except ValueError as error:
                    QMessageBox.warning(self, "Load Error", str(error))
                    return False
                data = found["image"]
                header = found["header"]
                coverage = found["coverage"]
                loaded_index = found["hdu_index"]

                filename = os.path.basename(fname)
                label_text = _source_label(hdul, loaded_index, filename)
                try:
                    header_rotation(header)
                except ValueError as error:
                    QMessageBox.warning(self, "Rotation Record",
                                        f"{filename}: {error}\n\nThe image is shown with a rotation of 0°.")
                    header = header.copy()
                    del header[ROTATION_KEY]
                try:
                    header_shift(header)
                except ValueError as error:
                    QMessageBox.warning(self, "Shift Record",
                                        f"{filename}: {error}\n\nThe image is shown with no shift record.")
                    header = header.copy()
                    for key in (SHIFT_RA_KEY, SHIFT_DEC_KEY):
                        header.remove(key, ignore_missing=True)
                self.panel_shift[target] = (0.0, 0.0)
                if target == "left":
                    self.base_image_left = data.copy()
                    self.base_header_left = header.copy()
                    self.cum_angle_left = 0.0
                    self.image_left = data
                    self.header_left = header
                    self.coverage_left = coverage
                    self.base_coverage_left = coverage
                    self.filename_left = filename
                    self.filepath_left = fname
                    self.hdu_index_left = loaded_index
                    self.source_label_left.setText(label_text)
                    self.source_label_left.setToolTip(fname)
                else:
                    self.base_image_right = data.copy()
                    self.base_header_right = header.copy()
                    self.cum_angle_right = 0.0
                    self.image_right = data
                    self.header_right = header
                    self.coverage_right = coverage
                    self.base_coverage_right = coverage
                    self.filename_right = filename
                    self.filepath_right = fname
                    self.hdu_index_right = loaded_index
                    self.source_label_right.setText(label_text)
                    self.source_label_right.setToolTip(fname)

                self.rebuild_axes(target, header)
                self._reset_grid_button(target)
                self.display_image(target, title=filename)
                self._update_rotation_label(target)
                self._update_shift_label(target)

                is_left = target == "left"
                for _b in (self.save_slice_btn_l if is_left else self.save_slice_btn_r,
                           self.region_menu_btn_l if is_left else self.region_menu_btn_r,
                           self.rotate_btn_l if is_left else self.rotate_btn_r,
                           self.shift_btn_l if is_left else self.shift_btn_r,
                           self.contour_btn_l if is_left else self.contour_btn_r):
                    _b.setEnabled(True)

                # A header with no coordinates at all needs no message. A header with some does.
                problem = self.sky_problem_left if is_left else self.sky_problem_right
                if problem is not None and has_sky_keywords(header):
                    QMessageBox.warning(
                        self, "Incomplete Coordinates",
                        f"{filename}\n\n{problem}\n\n"
                        "The image is shown in pixels, with no sky positions. "
                        "The tools that need sky positions do not work with this image.")
                return True

        except Exception as e:
            QMessageBox.critical(self, "Error", f"Error loading FITS file:\n{str(e)}")
            traceback.print_exc()
            return False

    def rotate_image(self, target, angle, clockwise):
        """Rotate a panel's image by an angle and update its WCS.

        Args:
            target (str): Panel to rotate, 'left' or 'right'.
            angle (float): Rotation angle in degrees.
            clockwise (bool): True to rotate clockwise, False for counter-clockwise.

        Returns:
            None
        """
        base_image = self.base_image_left if target == "left" else self.base_image_right
        base_header = self.base_header_left if target == "left" else self.base_header_right
        
        if base_image is None or base_header is None:
            QMessageBox.warning(self, "No Image", f"Please load an image into the {target} panel first.")
            return
            
        if angle == 0.0:
            return
            
        # A positive angle turns the image clockwise as drawn (origin='lower'), so counter-clockwise is negative.
        if not clockwise:
            angle = -angle

        # The new total is stored only after the rotation works, so a failed rotation changes nothing.
        total_angle = (self.cum_angle_left if target == "left" else self.cum_angle_right) + angle

        try:
            QApplication.setOverrideCursor(Qt.WaitCursor)

            try:
                array_out, new_header = rotate_image_with_header(base_image, base_header, total_angle)
                if any(self.panel_shift[target]):
                    new_header = shift_image_header(new_header, *self.panel_shift[target])
            except ValueError as error:
                QApplication.restoreOverrideCursor()
                QMessageBox.warning(self, "WCS Error", str(error))
                return

            if target == "left":
                self.cum_angle_left = total_angle
                self.image_left = array_out
                self.header_left = new_header
                # Coverage map (if any) is no longer valid after rotation,
                # because rotate() reshapes the array; user can re-load to get it back.
                self.coverage_left = None
            else:
                self.cum_angle_right = total_angle
                self.image_right = array_out
                self.header_right = new_header
                self.coverage_right = None

            self.rebuild_axes(target, new_header)
            self.clear_region(target)
            
            display_angle = total_angle % 360 if total_angle >= 0 else -(-total_angle % 360)
            self.display_image(target, title=f"Rotated {display_angle:.1f}° Total")
            self._update_rotation_label(target)
            
        except Exception as e:
            QMessageBox.critical(self, "Rotation Error", f"An error occurred during rotation:\n{str(e)}")
            traceback.print_exc()
        finally:
            QApplication.restoreOverrideCursor()

    def save_fits(self, target):
        """Save a panel's image and header to a new FITS file.

        Args:
            target (str): Panel to save, 'left' or 'right'.

        Returns:
            None
        """
        image = self.image_left if target == "left" else self.image_right
        header = self.header_left if target == "left" else self.header_right
        
        if image is None or header is None:
            QMessageBox.warning(self, "No Image", f"There is no image currently loaded in the {target} panel to save.")
            return
            
        fname, _ = save_file_name(
            self, f"Save FITS ({target.capitalize()})", filter="FITS files (*.fits)"
        )
        if not fname:
            return
            
        if not fname.lower().endswith('.fits'):
            fname += '.fits'
            
        try:
            write_fits_product(fname, image, header)
            QMessageBox.information(self, "Success", f"FITS successfully saved to:\n{fname}")
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to save FITS file:\n{str(e)}")

    def _contour_artists(self, plotter):
        """Return the artists that belong to a panel's plotted contours.

        Args:
            plotter (SlicePlotter): Panel plotter that holds the contour sets.

        Returns:
            artists (list): Contour sets, plus their collections or lines.
        """
        artists = []
        for cset in list(getattr(plotter, 'contours', [])) + [getattr(plotter, 'current_contour', None)]:
            if cset is None:
                continue
            artists.append(cset)
            # Reading cset.collections would make matplotlib build new collections here.
            artists.extend(vars(cset).get('collections', []))
            artists.extend(getattr(cset, '_old_style_split_collections', None) or [])
        return artists

    def display_image(self, target, title=''):
        """Render a panel's current image with its colormap and scale.

        Args:
            target (str): Panel to render, 'left' or 'right'.
            title (str): Plot title; defaults to no title.

        Returns:
            None
        """
        image  = self.image_left   if target == 'left' else self.image_right
        header = self.header_left  if target == 'left' else self.header_right
        if image is None:
            return

        plotter = self.slice1_plotter if target == 'left' else self.slice2_plotter
        stats_label = self.stats1_label if target == 'left' else self.stats2_label
        cmap  = getattr(self, 'slice1_cmap' if target == 'left' else 'slice2_cmap', 'magma')
        scale_settings = self.slice1_scale if target == 'left' else self.slice2_scale

        ax = plotter.ax
        self._restore_panel(plotter)
        # Contours stay on the axes. Every other collection and line is drawn again.
        kept = self._contour_artists(plotter)
        for artist in list(ax.images):
            artist.remove()
        for artist in list(ax.collections) + list(ax.lines):
            if artist not in kept:
                artist.remove()
        ax.set_title('')

        # 1. Calculate Intensity Normalization -- the same shared code as the 3D window.
        norm, image_to_show = build_norm(image, scale_settings)

        # 2. Render the Image
        im = ax.imshow(image_to_show, origin='lower', cmap=cmap, norm=norm,
               interpolation='nearest', aspect='equal')
        ax.set_title('', pad=4)
        # 3. WCS Grid and Labels
        unit_str = ""
        if header is not None:
            if 'BUNIT' in header:
                unit_str = f" [{header['BUNIT']}]"
                
            self._apply_grid_state(target)

        # 4. Colorbar Management -- as in the 3D slices: it takes its place from the
        # image axes, so it is as tall as the image and has the same label.
        if plotter.cbar_ax is not None:
            plotter.cbar_ax.remove()
        plotter.cbar_ax = make_axes_locatable(ax).append_axes(
            "right", size="5%", pad=0.05, axes_class=Axes)
        cbar = plotter.fig.colorbar(im, cax=plotter.cbar_ax)
        unit_text = clean_flux_unit(header['BUNIT']) if header is not None and 'BUNIT' in header else ""
        cbar.set_label(f"Flux / Intensity\n[{unit_text}]" if unit_text else "Flux / Intensity")
        plotter.cbar = cbar

        # 5. Update Statistics Panel
        stats_label.setText(self._whole_image_stats_text(target))

        # 6. Refresh Canvas
        if target == 'left':
            self.slice1_canvas.draw()
        else:
            self.slice2_canvas.draw()
        # The redraw removed any superimposition on this panel.
        self._update_clear_superimposition_button()

    def _apply_grid_state(self, target):
        """Show or hide the RA/Dec grid on a panel, as its grid button says.
        A panel whose axes have no sky coordinates is left as it is.

        Args:
            target (str): Panel to update, 'left' or 'right'.

        Returns:
            None
        """
        plotter = self.slice1_plotter if target == 'left' else self.slice2_plotter
        image = self._region_image(target)
        btn = self.grid_btn_l if target == 'left' else self.grid_btn_r
        if image is None or not hasattr(plotter.ax, 'coords'):
            return
        try:
            if btn.isChecked():
                apply_wcs_grid(plotter.ax, image.shape)
            else:
                hide_wcs_grid(plotter.ax)
        except Exception as e:
            # The grid stays off, so the button must show that.
            btn.blockSignals(True)
            btn.setChecked(False)
            btn.blockSignals(False)
            hide_wcs_grid(plotter.ax)
            QMessageBox.warning(self, "Grid Error", f"Failed to draw WCS grid:\n{str(e)}")
            traceback.print_exc()

    def _reset_grid_button(self, target):
        """Set the grid button of a panel for a newly loaded image. It is on and
        usable when the image has a sky WCS. Otherwise it is off and disabled.

        Args:
            target (str): Panel that got a new image, 'left' or 'right'.

        Returns:
            None
        """
        plotter = self.slice1_plotter if target == 'left' else self.slice2_plotter
        btn = self.grid_btn_l if target == 'left' else self.grid_btn_r
        wcs = self._region_wcs(target)
        usable = bool(getattr(wcs, 'has_celestial', False)) and hasattr(plotter.ax, 'coords')
        btn.blockSignals(True)
        btn.setChecked(usable)
        btn.blockSignals(False)
        btn.setEnabled(usable)
        if usable:
            btn.setToolTip(f"Show the RA/Dec grid on the {target} image")
        else:
            problem = self.sky_problem_left if target == 'left' else self.sky_problem_right
            btn.setToolTip(f"The RA/Dec grid is not available: {problem or 'this image has no sky WCS'}")

    def _toggle_grid(self, target, checked):
        """Show or hide the RA/Dec grid on one panel.

        Args:
            target (str): Panel to change, 'left' or 'right'.
            checked (bool): True to show the grid, False to hide it.

        Returns:
            None
        """
        self._apply_grid_state(target)
        canvas = self.slice1_canvas if target == 'left' else self.slice2_canvas
        canvas.draw_idle()

    # ----- Region selection: the shared controller lives in RegionSelectionMixin.
    # ----- These hooks feed it this window's per-panel image + header WCS. ------
    def _region_wcs(self, target):
        """Return the sky WCS of the given panel.

        Args:
            target (str): Panel to read from, 'left' or 'right'.

        Returns:
            wcs (astropy.wcs.WCS): The panel's WCS, or None if it has none.
        """
        return self.wcs_left if target == "left" else self.wcs_right

    def _region_image(self, target):
        """Return the 2D array currently shown in the given panel.

        Args:
            target (str): Panel to read from, 'left' or 'right'.

        Returns:
            image (numpy.ndarray): The displayed image, or None if unset.
        """
        return self.image_left if target == "left" else self.image_right

    def _region_flux_unit(self, target):
        """Return the flux-unit string for the given panel ('' when unknown).

        Args:
            target (str): Panel to read from, 'left' or 'right'.

        Returns:
            unit (str): Flux-unit label, or '' when unknown.
        """
        header = self.header_left if target == "left" else self.header_right
        if header is not None and "BUNIT" in header:
            return clean_flux_unit(str(header["BUNIT"]))
        return ""

    def _region_pixel_coords(self, target, x, y):
        """Convert a pixel position to sky coordinates for the given panel.

        Args:
            target (str): Panel the pixel belongs to, 'left' or 'right'.
            x (float): Pixel x coordinate.
            y (float): Pixel y coordinate.

        Returns:
            coords (tuple): (ra, dec) in degrees, or (None, None) if the
                panel has no celestial WCS.
        """
        wcs_obj = self.wcs_left if target == "left" else self.wcs_right
        if wcs_obj is None or not getattr(wcs_obj, "has_celestial", False):
            return None, None
        try:
            w2d = wcs_obj.celestial if wcs_obj.pixel_n_dim > 2 else wcs_obj
            sky = w2d.pixel_to_world(x, y)
            return float(sky.ra.deg), float(sky.dec.deg)
        except Exception:
            return None, None

    def _region_save_slice(self, target):
        """Save one panel's currently loaded image as a standalone 2D FITS.
        If the panel has a region or a pixel selected, pixels outside it
        are set to NaN. Without a selection, the whole image is saved.

        Args:
            target (str): Panel to save, 'left' or 'right'.

        Returns:
            None
        """
        image = self._region_image(target)
        if image is None:
            QMessageBox.warning(self, "No Image Loaded", f"Load an image into the {target.capitalize()} panel first.")
            return
        sel = self.last_selection_left if target == "left" else self.last_selection_right
        mask = self._selection_to_full_mask(target, sel) if sel else None
        header = self.header_left if target == "left" else self.header_right

        path, _ = save_file_name(self, "Save Slice as 2D FITS", "", "FITS files (*.fits)")
        if not path:
            return
        if not path.lower().endswith(".fits"):
            path += ".fits"

        try:
            save_image_region(path, image, header, mask)
        except Exception as e:
            QMessageBox.critical(self, "Export Failed", f"Could not export slice:\n{e}")
            return
        kind = "Slice" if mask is None else "Slice (region only)"
        QMessageBox.information(self, "Export Complete", f"{kind} saved to:\n{path}")

    # Save Region and Import Region run in RegionSelectionMixin. Each panel gives its own header.
    def _region_header(self, target):
        """FITS header of the image in one panel, whose WCS places a region.

        Args:
            target (str): Panel to read from, 'left' or 'right'.

        Returns:
            header (astropy.io.fits.Header): Header of the image in the panel.
        """
        return self.header_left if target == "left" else self.header_right

    def _region_source_desc(self, target):
        """Name of the file in one panel, for the header of a region file.

        Args:
            target (str): Panel to describe, 'left' or 'right'.

        Returns:
            desc (str): The file name, or an empty string.
        """
        return getattr(self, f"filename_{target}", None) or ""

    def prompt_and_match_resolution(self):
        """"Pair" button: convolve the shorter-wavelength panel to the
        longer-wavelength panel's PSF (psf_fwhm_arcsec, MIRI and NIRSpec only),
        reprojecting onto its own grid -- no padded WCS.

        Args:
            None

        Returns:
            None
        """
        if self.image_left is None or self.image_right is None:
            QMessageBox.warning(self, "Missing Images",
                                "Load images in BOTH panels first.")
            return

        pix_l = get_pixel_size_arcsec(self.header_left)
        pix_r = get_pixel_size_arcsec(self.header_right)
        if pix_l is None or pix_r is None:
            QMessageBox.warning(
                self, "Missing Pixel Scale",
                "Could not determine pixel scale for one or both images.")
            return

        bad = _unsupported_files([(self.filename_left or "left panel", self.header_left),
                               (self.filename_right or "right panel", self.header_right)])
        if bad:
            detail = "\n".join(f"  - {fn}: {inst}" for fn, inst in bad)
            QMessageBox.warning(
                self, "Unsupported Instrument",
                "Pair currently supports MIRI and NIRSpec only (no confirmed PSF formula "
                f"for other instruments yet):\n{detail}")
            return

        for side_header in (self.header_left, self.header_right):
            side_bunit = side_header.get('BUNIT', '') if side_header else ''
            if not (is_per_pixel_flux_unit(side_bunit) or is_per_solid_angle_unit(side_bunit)):
                QMessageBox.warning(
                    self, "Unsupported BUNIT",
                    f"The unit '{side_bunit}' is not a flux-per-pixel unit (for example erg/s/cm2) "
                    "and not a surface-brightness unit (for example MJy/sr).")
                return

        wl_left = _get_line_wavelength_um(
            self.header_left, self.filename_left or "left panel", self)
        if wl_left is None:
            return
        wl_right = _get_line_wavelength_um(
            self.header_right, self.filename_right or "right panel", self)
        if wl_right is None:
            return
        if wl_left == wl_right:
            QMessageBox.warning(
                self, "Convolution",
                "Both panels have the same wavelength -- nothing to convolve.")
            return

        # The PSF grows with wavelength, so the longer-wavelength panel
        # is always the reference, regardless of pixel scale.
        if wl_left > wl_right:
            ref_side, conv_side = "left", "right"
            ref_wl, conv_wl = wl_left, wl_right
            ref_header, ref_img = self.header_left, self.image_left
            fine_header, fine_img, fine_pix = self.header_right, self.image_right, pix_r
        else:
            ref_side, conv_side = "right", "left"
            ref_wl, conv_wl = wl_right, wl_left
            ref_header, ref_img = self.header_right, self.image_right
            fine_header, fine_img, fine_pix = self.header_left, self.image_left, pix_l

        fine_wcs = make_2d_wcs(fine_header)
        if fine_wcs is None:
            QMessageBox.warning(self, "WCS Error",
                                "Could not build a 2D WCS for the fine image.")
            return

        ref_wcs = make_2d_wcs(ref_header)
        if ref_wcs is not None and ref_img is not None:
            try:
                overlap = wcs_footprints_overlap(fine_wcs, fine_img.shape, ref_wcs, ref_img.shape)
            except ValueError as error:
                QMessageBox.warning(self, "WCS Error", str(error))
                return
            if not overlap:
                QMessageBox.warning(
                    self, "No Sky Overlap",
                    "The two images cover completely different regions of the sky.\n\n"
                    "Pair requires the panels to share sky coverage so "
                    "the convolved image can be placed on a meaningful WCS grid.\n\n"
                    "Please load a matching pair of images of the same field.")
                return

        bunit = fine_header.get('BUNIT', '') if fine_header is not None else ''

        rows = [
            _convolution_preview_row(self.filename_left if conv_side == "left" else self.filename_right,
                                  fine_header, conv_wl, fine_pix, ref_wl, ref_header),
            _convolution_preview_row(self.filename_left if ref_side == "left" else self.filename_right,
                                  ref_header, ref_wl, pix_l if ref_side == "left" else pix_r, ref_wl, ref_header),
        ]
        header_text = (f"Convolve the {conv_side} image ({conv_wl:.4f} µm) to the PSF of the {ref_side} image "
                       f"({ref_wl:.4f} µm). Output grid: the {ref_side} image's own grid "
                       f"({ref_img.shape[1]} x {ref_img.shape[0]} px).")
        mode = "surface-brightness mode" if is_per_solid_angle_unit(bunit) else "flux mode"
        footer_text = (f"BUNIT: {bunit} ({mode}). Algorithm: gaussian_convolve_match and reproject_flux_maps "
                       "(MIRI and NIRSpec PSF formulas).\n\nProceed?")
        if not confirm_convolution_preview(self, rows, header_text, footer_text, "Convolve", "Convolve"):
            return

        try:
            QApplication.setOverrideCursor(Qt.WaitCursor)

            convolve_out = _run_convolve_pair(
                fine_img, fine_header, conv_wl, fine_pix,
                ref_img, ref_header, ref_wl)
            result_img = convolve_out['image']
            coverage = convolve_out['footprint']
            sigma_arcsec = convolve_out['sigma_arcsec']

            if not np.any(np.isfinite(result_img)):
                QApplication.restoreOverrideCursor()
                QMessageBox.warning(
                    self, "Empty Result",
                    "Convolve completed but the output has no valid pixels.")
                return

            out_header = build_resample_header(
                ref_header, result_img.shape, bunit=bunit or None,
                history=(f"Convolve: sigma={sigma_arcsec:.4f}\"; "
                        f"reprojected onto {ref_side}'s original grid "
                        f"(ref wavelength {ref_wl:.4f} um)"),
                description=_convolved_description(fine_header, ref_wl),
                line_header=fine_header,
            )

            fname, _ = save_file_name(
                self, "Save Convolved FITS", filter="FITS (*.fits)")
            if fname:
                if not fname.lower().endswith(".fits"):
                    fname += ".fits"
                write_fits_product(fname, result_img, out_header,
                                   extensions=[build_coverage_extension(coverage)])

                in_total, out_total = convolution_flux_totals(fine_img, fine_header, result_img, ref_header)
                audit_unit = f"{bunit} x sr" if is_per_solid_angle_unit(bunit) else bunit
                ratio = (out_total / in_total) if in_total != 0 else float('nan')
                QApplication.restoreOverrideCursor()
                QMessageBox.information(
                    self, "Saved",
                    f"Saved to:\n{fname}\n\n"
                    f"Flux audit ({audit_unit}):\n"
                    f"  Input  total : {in_total:.4e}\n"
                    f"  Output total : {out_total:.4e}\n"
                    f"  Ratio out/in : {ratio:.6f}\n"
                    f"  (1.000000 means flux is exactly conserved.)"
                )
            else:
                QApplication.restoreOverrideCursor()

        except Exception as e:
            QApplication.restoreOverrideCursor()
            QMessageBox.critical(self, "Convolve Error",
                                 f"An error occurred:\n{e}")
            traceback.print_exc()
        finally:
            QApplication.restoreOverrideCursor()

