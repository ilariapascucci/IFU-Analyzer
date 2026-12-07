"""
Load a spectrum from a text file or a 1D FITS table, and the spectrum-only mode of the main window.
A spectrum file has no cube. The slices, the regions and the per-pixel tools do not apply to it.
Also in this file: Load Fit and Load Fits (a saved Gaussian fit comes back on the spectrum, with no new fit),
and the dialog that asks how to read a spectrum text file (which column is which, and the units).
"""

import os

import numpy as np
from PyQt5.QtCore import QTimer
from PyQt5.QtWidgets import (
    QCheckBox, QComboBox, QDialog, QDialogButtonBox, QFormLayout, QLabel, QMessageBox, QPushButton,
    QTableWidget, QTableWidgetItem, QTextEdit, QVBoxLayout, QWidget,
)

from .file_dialogs import open_file_name
from .data_loader import CubeData
from .fit_file import MARKER_NAMES, fit_type_of_comments, read_fit_file, rebuild_fit
from .flux_map_extractor import mask_ranges_from_lines
from .spectrum_file import (
    column_flux_unit, default_settings, is_save_spectrum_file, normalize_wave_unit, read_spectrum_file,
    suggest_error_column,
)
from .unit_converter import extract_value_from_quantity
from .utils import NIRSPEC_GRATINGS
from .visualization import SpectrumPlotter, draw_error_bars

# Buttons that need a cube. Each is turned off in spectrum-only mode.
_CUBE_ONLY_BUTTONS = ("gauss_map_btn", "flux_map_btn", "continuum_pixel_btn")
_CUBE_ONLY_TIP = "A spectrum file has no cube, so this tool is not available."


class GuiSpectrumFileMixin:
    """
    Mixin class for the Load Spectrum button. It loads a text file or a 1D FITS table with a wavelength
    column, a flux column and an optional flux error column. The window then works on that one spectrum.
    """

    def _init_spectrum_file_controls(self):
        """Create the Load Spectrum button and the Error bars check box.

        Args:
            None

        Returns:
            None
        """
        self.load_spectrum_btn = QPushButton("Load Spectrum")
        self.load_spectrum_btn.setToolTip(
            "Load a spectrum from a text file (txt or csv) or a 1D FITS table (for example a JWST x1d file) "
            "with wavelength, flux, and optional flux error. "
            "The continuum and Gaussian tools then work on it, with no FITS cube. "
            "If this window already shows data, the spectrum opens in a new window.")
        self.load_spectrum_btn.clicked.connect(self.load_spectrum)

        self.error_bars_checkbox = QCheckBox("Error bars")
        self.error_bars_checkbox.setChecked(False)
        self.error_bars_checkbox.setToolTip("Show the flux error of each point as a dot with a line above and below it.")
        self.error_bars_checkbox.toggled.connect(lambda _checked: self._refresh_active_spectrum_tab())
        self.error_bars_checkbox.setVisible(False)

        self._spectrum_only = False
        self._error_bars = None
        self._cube_only_tips = {}

    def load_spectrum(self):
        """Ask for a text file or a FITS table, and show its spectrum. If this window already shows data,
        the spectrum opens in a new window. A fit file loads as a spectrum only.

        Args:
            None

        Returns:
            None
        """
        fname, _ = open_file_name(
            self, "Load Spectrum",
            filter="Spectrum files (*.txt *.csv *.tsv *.dat *.fits *.fit *.fts);;All files (*)")
        if not fname:
            return

        chosen = self._read_spectrum_choice(fname, "Load Spectrum", choose_columns=True)
        if chosen is None:
            return

        # The new window opens only after the file is read, so Cancel or a bad file opens none.
        target = self
        if self.base_wavelength is not None:
            target = self._open_new_window()
            if target is None:
                return
        opened = target._show_spectrum_choice(*chosen, "Load Spectrum", choose_columns=True)
        if opened is None:
            if target is not self:
                target.close()
            return

        table, notes = opened
        fit_type = fit_type_of_comments(table.comments)
        if fit_type:
            notes.append(f"This file also holds a fit. Only the spectrum is loaded. "
                         f"To bring the fit back, use {FIT_BUTTON_TEXT[fit_type]}.")
        if notes:
            QMessageBox.information(target, "Load Spectrum", "\n".join(notes))

    def _open_spectrum_file(self, fname, title, choose_columns=False):
        """Read a text file or a FITS table and show its spectrum in this window.
        Each problem is shown in a message box.

        Args:
            fname (str): Path of the text file or the FITS file
            title (str): Title of the dialog and of the message boxes
            choose_columns (bool): True to let the user choose the columns of a file that Save Spectrum wrote

        Returns:
            opened (tuple): (table, notes), as _show_spectrum_choice gives them, or None if nothing was loaded
        """
        chosen = self._read_spectrum_choice(fname, title, choose_columns)
        if chosen is None:
            return None
        return self._show_spectrum_choice(*chosen, title, choose_columns)

    def _read_spectrum_choice(self, fname, title, choose_columns=False):
        """Read a spectrum file and get its column and unit settings. A dialog asks for them if necessary.
        The window does not change.

        Args:
            fname (str): Path of the text file or the FITS file
            title (str): Title of the message boxes
            choose_columns (bool): True to also ask for a file that Save Spectrum wrote, for example to
                choose "subtracted" in place of "original"

        Returns:
            chosen (tuple): (table, settings), or None if the file is bad or the user cancelled
        """
        try:
            table = read_spectrum_file(fname)
            settings = default_settings(table)
            complete = settings.pop("complete")
            if not complete or (choose_columns and is_save_spectrum_file(table.comments)):
                dialog = SpectrumLoadDialog(table, self)
                if dialog.exec_() != QDialog.Accepted:
                    return None
                settings = dialog.settings()
            # Check the file on a spare object first, so a bad file leaves the window as it is.
            CubeData().load_from_table(table, settings)
        except (OSError, ValueError) as error:
            QMessageBox.critical(self, title, f"The spectrum could not be loaded:\n{error}")
            return None
        return table, settings

    def _show_spectrum_choice(self, table, settings, title, choose_columns=False):
        """Show a spectrum that _read_spectrum_choice read. With the original column of a Save Spectrum
        file, the masked ranges of the automatic continuum in the header come back on the plot.

        Args:
            table (SpectrumTable): The table that was read
            settings (dict): The column and unit settings
            title (str): Title of the message boxes
            choose_columns (bool): True if the user chose the columns of the file

        Returns:
            opened (tuple): (table, notes). notes is a list of str that tell what was changed in the data
                or what came back from the header. Returns None if the spectrum could not be shown.
        """
        try:
            self._clear_all_displays()
            self.cube_data.free_memory()
            notes = self.cube_data.load_from_table(table, settings)
            self._reset_session_state()
            notes = list(notes or [])
            if choose_columns and is_save_spectrum_file(table.comments) \
                    and table.column_names[settings["y_index"]].strip().lower() == "original":
                notes.extend(self._restore_masks_from_header(table.comments, settings["wave_unit"]))
            self._show_loaded_spectrum()
        except Exception as error:
            QMessageBox.critical(self, title, f"Error while showing the spectrum:\n{error}")
            return None

        return table, notes

    def _spectrum_file_hint(self, fname):
        """Message for a file that Load Cube could not load, if the file is a 1D spectrum.

        Args:
            fname (str): Path of the file

        Returns:
            hint (str): Text that sends the user to Load Spectrum, or an empty string
        """
        try:
            read_spectrum_file(fname)
        except Exception:
            # Not a spectrum either, so the caller shows the error of the cube loader.
            return ""
        return "This file holds a 1D spectrum, not a cube. Use Load Spectrum to open it."

    def _restore_masks_from_header(self, comments, wave_unit):
        """Put the masked ranges that a Save Spectrum header gives back on the Full tab. The next refresh draws them.
        The wavelengths of the file were converted to um when the file was loaded, so the ranges are too.

        Args:
            comments (list): The comment lines of the file, each with its "#" at the start
            wave_unit (str): Wavelength unit of the file, as written

        Returns:
            notes (list): One str that tells the user what came back, or why it could not. Empty if the file has no masks.
        """
        try:
            ranges = mask_ranges_from_lines(comments)
            factor = normalize_wave_unit(wave_unit)[1]
        except ValueError as error:
            return [f"The masked ranges in the header could not be read, so none were restored: {error}"]
        if not ranges:
            return []
        self.continuum_masks["full"] = [(low * factor, high * factor) for low, high in ranges]
        return [f"{len(ranges)} masked range(s) of the automatic continuum came back from the header. "
                f"Fit Continuum uses them."]

    def _reset_fit_state(self):
        """Clear the markers, fits, caches and plotted lines of the previous spectrum. They belong
        to the old wavelengths, so they cannot stay.

        Args:
            None

        Returns:
            None
        """
        for name in ("gauss_left_x", "gauss_peak_x", "gauss_right_x", "gauss_noise_left_x", "gauss_noise_right_x",
                     "gauss_mode", "gauss_left_marker", "gauss_peak_marker", "gauss_right_marker",
                     "gauss_noise_left_marker", "gauss_noise_right_marker", "gauss_cache", "gauss_cache_tab",
                     "gauss_cache_lam_min", "gauss_cache_lam_max", "gauss_cache_noise_min", "gauss_cache_noise_max"):
            setattr(self, name, None)
        self.gauss_boundaries = {"full": {}, "left": {}, "right": {}}
        self.single_fit_by_tab = {"full": None, "left": None, "right": None}
        self.multi_fit_by_tab = {"full": None, "left": None, "right": None}
        self.multi_gauss_cache = {}
        self.plotted_artists = []
        self.plotted_lines = []
        for button in (self.gauss_left_btn, self.gauss_peak_btn, self.gauss_right_btn,
                       self.gauss_noise_left_btn, self.gauss_noise_right_btn):
            button.setChecked(False)
        self._shared_y_applied = None

    def _show_loaded_spectrum(self):
        """Draw the spectrum that is now in cube_data, and switch the window to spectrum-only mode.

        Args:
            None

        Returns:
            None
        """
        cube_data = self.cube_data
        self.original_spectrum = np.array(extract_value_from_quantity(cube_data.spectrum), dtype=float)
        # A file that was saved shifted keeps its shift, and the unshifted wavelengths are the base.
        unshifted = cube_data.wavelength if cube_data.base_wavelength is None else cube_data.base_wavelength
        self.base_wavelength = np.array(extract_value_from_quantity(unshifted), dtype=float)
        self.spectrum_shift_factor["full"] = cube_data.shift_factor

        name = os.path.basename(cube_data.filename)
        instrument = f"{cube_data.instrument}, " if cube_data.instrument else ""
        self.instrument_label.setText(f"Spectrum file: {instrument}{name}")

        self.spec_fig.clf()
        self.spec_plotter = SpectrumPlotter(self.spec_fig, cube_data.wavelength, cube_data.wave_unit)
        self.spec_plotter.cube_data = cube_data
        self.spec_toolbar.custom_home_action = self._spectrum_home_reset
        self.spec_plotter.plot_spectrum(self.original_spectrum)
        self._reset_slice_indicators()
        self._set_spectrum_only_mode(True)
        self.spec_tab_bar.setCurrentIndex(0)
        self._spec_tab_line_left = None
        self._spec_tab_line_right = None
        self._continuum_line_artist = None
        self._continuum_zero_line = None
        self._refresh_active_spectrum_tab()
        self._fill_wave_range_inputs()

    def _set_spectrum_only_mode(self, on):
        """Turn spectrum-only mode on or off. In this mode the slice panels, the region tabs and the
        tools that need a cube are hidden or off. Off puts every one of them back.

        Args:
            on (bool): True for a loaded spectrum file, False for a FITS cube

        Returns:
            None
        """
        self._spectrum_only = bool(on)
        self.main_splitter.widget(0).setVisible(not on)
        for widget in (self.set_left_btn.parentWidget(), self.set_right_btn.parentWidget(),
                       self.spec_tab_bar.parentWidget(), self.overplot_left_checkbox, self.overplot_right_checkbox,
                       self.self_normalize_left_checkbox, self.self_normalize_right_checkbox):
            widget.setVisible(not on)
        for name in _CUBE_ONLY_BUTTONS:
            button = getattr(self, name)
            if on:
                self._cube_only_tips.setdefault(name, button.toolTip())
                button.setToolTip(_CUBE_ONLY_TIP)
            elif name in self._cube_only_tips:
                button.setToolTip(self._cube_only_tips[name])
            button.setEnabled(not on)
        # The Header button stays on. For a spectrum file it shows the comment lines of the file.
        if on:
            self._cube_only_tips.setdefault("header_btn", self.header_btn.toolTip())
            self.header_btn.setToolTip("Show the comment lines (the lines that start with #) of the spectrum file")
        elif "header_btn" in self._cube_only_tips:
            self.header_btn.setToolTip(self._cube_only_tips["header_btn"])
        if not on:
            self.error_bars_checkbox.setVisible(False)
            self._error_bars = None  # The figure is rebuilt by the cube load, so the bars are gone already.
            QTimer.singleShot(0, self._on_splitter_resized)

    def _show_spectrum_file_header(self):
        """Show the comment lines of the loaded spectrum file in a window. They are the lines
        that start with "#", as they are written in the file.

        Args:
            None

        Returns:
            None
        """
        comments = self.cube_data.header_comments
        name = os.path.basename(self.cube_data.filename)
        if not comments:
            QMessageBox.information(self, "Spectrum File Header",
                                    f"{name} has no comment lines. A comment line starts with #.")
            return

        self.header_window = QWidget()
        self.header_window.setWindowTitle(f"Spectrum File Header - {name}")
        self.header_window.setMinimumSize(700, 400)
        layout = QVBoxLayout()
        layout.addWidget(QLabel(f"<b>{name}</b>"))
        text_edit = QTextEdit()
        text_edit.setReadOnly(True)
        text_edit.setLineWrapMode(QTextEdit.NoWrap)
        text_edit.setPlainText("\n".join(comments))
        layout.addWidget(text_edit)
        self.header_window.setLayout(layout)
        self.header_window.show()

    def _draw_error_bars(self):
        """Draw the flux error of the loaded spectrum as dots with vertical lines. The dots sit on the
        plotted spectrum, so they follow the Doppler shift, the continuum and the normalization.
        The Error bars check box turns them off.

        Args:
            None

        Returns:
            None
        """
        if self._error_bars is not None:
            try:
                self._error_bars.remove()
            except Exception:
                pass
            self._error_bars = None
        error = getattr(self.cube_data, 'spectrum_error', None)
        has_error = self._spectrum_only and error is not None
        self.error_bars_checkbox.setVisible(has_error)
        if not has_error or not self.error_bars_checkbox.isChecked():
            return

        x = self._get_tab_wavelength("full")
        y = self._apply_continuum("full", self.original_spectrum)
        divisor = self._normalization_divisor("full", None)
        self._error_bars = draw_error_bars(
            self.spec_plotter.ax, x, np.asarray(y, dtype=float) / divisor, np.asarray(error, dtype=float) / divisor)


# ---------------- Load Fit and Load Fits ----------------

# The marker of each name, as the Gaussian mixin keeps it: (attribute of the value, mode of _mark_gaussian_boundary).
_MARKER_MODES = {
    "fit_left": ("gauss_left_x", "left"), "peak": ("gauss_peak_x", "peak"), "fit_right": ("gauss_right_x", "right"),
    "noise_left": ("gauss_noise_left_x", "noise_left"), "noise_right": ("gauss_noise_right_x", "noise_right"),
}


# The button that loads each type of fit file, as the messages name it.
FIT_BUTTON_TEXT = {"single": "Load Fit, in the Gaussian Fit menu", "multi": "Load Fits, in the Lines & Fit menu"}


class GuiFitFileMixin:
    """
    Mixin class for the Load Fit button (one line) and the Load Fits button (multi-Gaussian). They read a fit
    file that Save Fit wrote, and show the fit on the active spectrum as if it had just been fitted.
    """

    def _init_fit_file_controls(self):
        """Create the Load Fit and Load Fits buttons.

        Args:
            None

        Returns:
            None
        """
        self.load_fit_btn = QPushButton("Load Fit")
        self.load_fit_btn.setToolTip(
            "Load a single-line fit that Save Fit wrote. It shows the fit and the Fit and Noise markers "
            "on this spectrum, with no new fit. The spectrum must have the same wavelengths as the fit. "
            "If no spectrum is open, the spectrum in the fit file is loaded first.")
        self.load_fit_btn.clicked.connect(self._load_single_fit)

        self.load_fits_btn = QPushButton("Load Fits")
        self.load_fits_btn.setToolTip(
            "Load a multi-Gaussian fit that Save Fit wrote. It shows the fits and the results on this "
            "spectrum, with no new fit. The spectrum must have the same wavelengths as the fit. "
            "If no spectrum is open, the spectrum in the fit file is loaded first.")
        self.load_fits_btn.clicked.connect(self._load_multi_fits)

    def _read_fit_for_active_tab(self, title, expected_type):
        """Ask for a fit file, read it, and build the fit again on the active spectrum. If no spectrum
        is open, the spectrum of the file is loaded first. Each problem is shown in a message box,
        and then the function returns None.

        Args:
            title (str): Title of the file dialog and of the message boxes
            expected_type (str): 'single' or 'multi'. A file of the other type is refused.

        Returns:
            loaded (tuple): (fit_file, entries, wavelength, spectrum, tab), or None if nothing was loaded
        """
        path, _ = open_file_name(self, title, filter="Text files (*.txt);;All files (*)")
        if not path:
            return None
        try:
            fit_file = read_fit_file(path)
        except (OSError, ValueError) as error:
            QMessageBox.critical(self, title, f"The fit could not be loaded:\n{error}")
            return None
        if fit_file.fit_type != expected_type:
            QMessageBox.critical(self, title, f"This file is a {fit_file.fit_type}-line fit file. "
                                              f"Use {FIT_BUTTON_TEXT[fit_file.fit_type]}.")
            return None

        notes = []
        from_file = self.base_wavelength is None
        if from_file:
            opened = self._open_spectrum_file(path, title)
            if opened is None:
                return None
            notes.extend(opened[1])

        tab = self.active_spectrum_tab
        wavelength = self._get_tab_wavelength(tab)
        spectrum = self._get_active_tab_spectrum()
        if wavelength is None or spectrum is None:
            QMessageBox.warning(self, title, "There is no spectrum on this tab to put the fit on.")
            return None
        try:
            rebuilt = rebuild_fit(fit_file, wavelength, spectrum, flux_unit=self.cube_data.spectrum_flux_unit)
        except ValueError as error:
            QMessageBox.critical(self, title, f"The fit does not go on this spectrum:\n{error}")
            return None

        notes.extend(rebuilt["notes"])
        if fit_file.tab and fit_file.tab != tab and not from_file:
            notes.append(f"The fit was made on the {fit_file.tab} spectrum. It is loaded on the {tab} spectrum.")
        if notes:
            QMessageBox.warning(self, title, "\n".join(notes))
        return fit_file, rebuilt["entries"], wavelength, spectrum, tab

    def _set_fit_markers(self, markers):
        """Put the Fit and Noise markers of a loaded fit on the spectrum. The old markers are removed first.

        Args:
            markers (dict): Marker values with keys from MARKER_NAMES. A key that is missing gives no marker.

        Returns:
            None
        """
        for name in ("gauss_left_marker", "gauss_peak_marker", "gauss_right_marker",
                     "gauss_noise_left_marker", "gauss_noise_right_marker"):
            marker = getattr(self, name, None)
            if marker is not None:
                try:
                    marker.remove()
                except Exception:
                    pass
            setattr(self, name, None)
        for value_attr, _mode in _MARKER_MODES.values():
            setattr(self, value_attr, None)
        for name in MARKER_NAMES:
            if markers.get(name) is not None:
                self.gauss_mode = _MARKER_MODES[name][1]
                self._mark_gaussian_boundary(markers[name])
        self.gauss_mode = None

    def _load_single_fit(self):
        """Load a single-line fit file onto the active spectrum, and show its results.

        Args:
            None

        Returns:
            None
        """
        loaded = self._read_fit_for_active_tab("Load Fit", "single")
        if loaded is None:
            return
        fit_file, entries, wavelength, spectrum, tab = loaded
        result = entries[0]["result"]
        self._set_fit_markers(fit_file.markers)
        self.gauss_fit_input = (wavelength, spectrum)
        self.single_fit_by_tab[tab] = result
        self._reveal_group("Gaussian fits")
        self._refresh_active_spectrum_tab()
        self._display_gaussian_results(result, fit_file.baseline_source or "loaded from the fit file",
                                       fit_file.continuum_lines)

    def _load_multi_fits(self):
        """Load a multi-Gaussian fit file onto the active spectrum, and show its results.

        Args:
            None

        Returns:
            None
        """
        loaded = self._read_fit_for_active_tab("Load Fits", "multi")
        if loaded is None:
            return
        fit_file, entries, wavelength, spectrum, tab = loaded
        fit_results = [{"line": e["line"], "result": e["result"]} for e in entries if e["kind"] == "line"]
        contam_results = [{"line": e["line"], "result": e["result"]} for e in entries if e["kind"] == "contaminant"]
        failed_results = [{"line": e["line"], "result": e["result"]} for e in entries if e["kind"] == "skipped"]

        self.multi_gauss_contam_results = contam_results
        self.multi_gauss_fit_input = (wavelength, spectrum)
        self.multi_fit_by_tab[tab] = {"fit_results": fit_results, "contam_results": contam_results}
        self._reveal_group("Gaussian fits")
        # The cache belongs to a fit that ran here. A loaded fit has no cache key, so the old entry goes.
        self.multi_gauss_cache.pop(tab, None)
        self._refresh_active_spectrum_tab()
        self._show_multi_gaussian_results(fit_results, contam_results, None, failed_results=failed_results,
                                          continuum_lines=fit_file.continuum_lines)


# ---------------- Dialog for the columns and units of a spectrum file ----------------

_PREVIEW_ROWS = 8
_NONE_TEXT = "(none)"
_WAVE_CHOICES = ("um", "nm", "Å")
_FLUX_CHOICES = ("", "Jy", "mJy", "MJy/sr", "erg/s/cm2/um", "erg/s/cm2/Angstrom")
_INSTRUMENT_CHOICES = (_NONE_TEXT, "MIRI", "NIRSpec", "MUSE")


class SpectrumLoadDialog(QDialog):
    """Ask which column is the wavelength, the flux and the error, and what the units are.
    The boxes start with the values that the file gives. The preview shows the first rows of the file.

    Attributes:
        table (SpectrumTable): The table that the dialog is about
    """

    def __init__(self, table, parent=None):
        """Build the dialog.

        Args:
            table (SpectrumTable): The table that read_spectrum_table gives
            parent (QWidget): Parent window, or None

        Returns:
            None
        """
        super().__init__(parent)
        self.table = table
        start = default_settings(table)
        self.setWindowTitle("Load Spectrum")
        self.setMinimumWidth(560)

        layout = QVBoxLayout(self)
        n_rows, n_columns = table.values.shape
        layout.addWidget(QLabel(f"{os.path.basename(table.path)}: {n_rows} rows, {n_columns} columns. "
                                "The first rows are shown below."))

        preview = QTableWidget(min(n_rows, _PREVIEW_ROWS), n_columns)
        preview.setHorizontalHeaderLabels(table.column_names)
        preview.setEditTriggers(QTableWidget.NoEditTriggers)
        for row in range(preview.rowCount()):
            for column in range(n_columns):
                preview.setItem(row, column, QTableWidgetItem(f"{table.values[row, column]:.6g}"))
        preview.setMaximumHeight(220)
        layout.addWidget(preview)

        form = QFormLayout()
        names = list(table.column_names)
        self.x_box = QComboBox()
        self.x_box.addItems(names)
        self.x_box.setCurrentIndex(start["x_index"])
        self.y_box = QComboBox()
        self.y_box.addItems(names)
        self.y_box.setCurrentIndex(start["y_index"])
        self.error_box = QComboBox()
        self.error_box.addItems([_NONE_TEXT] + names)
        self.error_box.setCurrentIndex(0 if start["error_index"] is None else start["error_index"] + 1)
        form.addRow("Wavelength column:", self.x_box)
        form.addRow("Flux column:", self.y_box)
        form.addRow("Flux error column:", self.error_box)

        self.wave_box = QComboBox()
        self.wave_box.addItems(_WAVE_CHOICES)
        try:
            unit = normalize_wave_unit(start["wave_unit"])[0]
        except ValueError:
            unit = "um"
        self.wave_box.setCurrentText(unit)
        self.wave_box.setToolTip("Nanometer values are converted to micron when the spectrum loads.")
        form.addRow("Wavelength unit:", self.wave_box)

        self.flux_box = QComboBox()
        self.flux_box.setEditable(True)
        self.flux_box.addItems(_FLUX_CHOICES)
        self.flux_box.setCurrentText(start["flux_unit"])
        self.flux_box.setToolTip("The unit of the flux. You can type another unit. Leave it empty if you do not know it.")
        form.addRow("Flux unit:", self.flux_box)
        # A FITS table gives a unit for each column. The flux unit and the error column follow the flux column.
        self.y_box.currentIndexChanged.connect(self._sync_to_flux_column)

        self.medium_box = QComboBox()
        self.medium_box.addItems(("unknown", "vacuum", "air"))
        self.medium_box.setCurrentText(start["medium"] or "unknown")
        self.medium_box.setToolTip("Line lists give vacuum wavelengths. Air wavelengths are converted to vacuum for them.")
        form.addRow("Wavelengths are in:", self.medium_box)

        self.instrument_box = QComboBox()
        self.instrument_box.addItems(_INSTRUMENT_CHOICES)
        self.instrument_box.setCurrentText(start["instrument"] if start["instrument"] in _INSTRUMENT_CHOICES else _NONE_TEXT)
        self.instrument_box.setToolTip(
            "The instrument gives the resolving power of the Multi-Gauss fit. Without it, "
            "the fit uses the width of one global fit.")
        form.addRow("Instrument:", self.instrument_box)

        self.grating_box = QComboBox()
        self.grating_box.addItems(NIRSPEC_GRATINGS)
        if start["grating"] and start["grating"].upper() in NIRSPEC_GRATINGS:
            self.grating_box.setCurrentText(start["grating"].upper())
        self.grating_label = QLabel("NIRSpec grating:")
        form.addRow(self.grating_label, self.grating_box)
        self.instrument_box.currentTextChanged.connect(self._sync_grating)
        self._sync_grating()
        self._object = start["object"]

        layout.addLayout(form)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def _sync_to_flux_column(self, index):
        """Set the flux unit and the error column to the ones that go with the chosen flux column.
        A text file gives no column units, so nothing changes for it.

        Args:
            index (int): Index of the flux column that the user chose

        Returns:
            None
        """
        unit = column_flux_unit(self.table, index)
        if unit:
            self.flux_box.setCurrentText(unit)
        error_index = suggest_error_column(self.table, index)
        if error_index is not None:
            self.error_box.setCurrentIndex(error_index + 1)

    def _sync_grating(self, *_):
        """Show the grating box only when the instrument is NIRSpec.

        Args:
            None

        Returns:
            None
        """
        is_nirspec = self.instrument_box.currentText() == "NIRSpec"
        self.grating_box.setVisible(is_nirspec)
        self.grating_label.setVisible(is_nirspec)

    def settings(self):
        """Read the choices of the user.

        Args:
            None

        Returns:
            settings (dict): The same keys as default_settings gives, without 'complete'
        """
        instrument = self.instrument_box.currentText()
        return {
            "x_index": self.x_box.currentIndex(),
            "y_index": self.y_box.currentIndex(),
            "error_index": None if self.error_box.currentIndex() == 0 else self.error_box.currentIndex() - 1,
            "wave_unit": self.wave_box.currentText(),
            "flux_unit": self.flux_box.currentText().strip(),
            "medium": None if self.medium_box.currentText() == "unknown" else self.medium_box.currentText(),
            "instrument": None if instrument == _NONE_TEXT else instrument,
            "grating": self.grating_box.currentText() if instrument == "NIRSpec" else None,
            "object": self._object,
        }
