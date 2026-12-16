"""
Gaussian Fitting Dialog and Worker Classes

Contains QThread workers and dialog classes for Gaussian map fitting
to keep the main GUI file cleaner and more maintainable.
"""

import numpy as np
import os
import threading
from .file_dialogs import save_file_name, default_save_name
from .gui_sizing import fit_to_screen
from .unit_converter import gaussian_map_unit_labels, cube_rest_wavelength, remove_systemic_velocity
from .gaussian_fitter import (fit_status_map, STATUS_NO_DATA, DEFAULT_DETECTION_SIGMA, velocity_shift_reason,
                              gaussian_map_velocity)
from .result_text import gaussian_map_statistics_text
from .map_export import GAUSSIAN_MAP_PARAMETERS, save_gaussian_map
from .scale_dialog import ScaleSettings
from .visualization import draw_gaussian_map, gaussian_map_parameter_units, GAUSSIAN_MAP_CATEGORICAL as _CATEGORICAL_PARAMS
from .gui_mixins import MapResultsDialogMixin, ProgressWorker, make_selectable, show_text_dialog

# Parameters that flag pixels instead of measuring a quantity.

# Default colors for the categorical Fit Status map, in STATUS_* code order:
# neutral grey for pixels with nothing to fit, amber for limits, green for detections.
from PyQt5.QtCore import pyqtSignal
from PyQt5.QtWidgets import (
    QDialog, QVBoxLayout, QHBoxLayout, QLabel, QPushButton,
    QComboBox, QMessageBox, QInputDialog, QLineEdit, QWidget
)
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.figure import Figure


class GaussianMapWorker(ProgressWorker):
    """Background worker thread for Gaussian map fitting"""
    finished = pyqtSignal(dict)  # Emits results when done
    error = pyqtSignal(str)  # Emits error message if failed
    progress = pyqtSignal(int, int)  # (current, total) - emits progress updates
    
    def __init__(self, cube, wavelength, lam_min, lam_max, n_jobs=None, fac_above_stdres=DEFAULT_DETECTION_SIGMA,
                 noise_min=None, noise_max=None, header=None, wave_unit=None, flux_unit=None, lambda_0=None):
        """
        Initialize Gaussian map fitting worker.
        
        Args:
            cube: 3D data cube (n_wavelength, n_y, n_x)
            wavelength: 1D wavelength array (numpy array or astropy Quantity)
                       If Quantity, it will be automatically handled by fit_gaussians_per_pixel
            lam_min, lam_max: Wavelength range bounds for fitting (scalars)
            n_jobs: Number of worker processes. None uses the CPU cores (at most 8), and the available
                memory can lower any value.
            fac_above_stdres: Detection threshold (default: 3.0)
            noise_min, noise_max: Optional noise limits
            header: FITS header for unit/metadata information
            wave_unit: Wavelength unit string
            lambda_0: Rest wavelength for velocity calculations

        Returns:
            None
        """
        super().__init__()
        self.cube = cube
        self.wavelength = wavelength
        self.lam_min = lam_min
        self.lam_max = lam_max
        self.n_jobs = n_jobs
        self.fac_above_stdres = fac_above_stdres
        self.noise_min = noise_min
        self.noise_max = noise_max
        self.header = header
        self.wave_unit = wave_unit
        self.flux_unit = flux_unit
        self.lambda_0 = lambda_0
        self._cancel_event = threading.Event()

    def cancel(self):
        """Request that the run stop after the currently in-flight rows finish.
        Does not block; call wait() on this QThread to pause until it exits.

        Args:
            None

        Returns:
            None
        """
        self._cancel_event.set()

    def run(self):
        """Execute fitting in background thread.

        Args:
            None

        Returns:
            None
        """
        try:
            from .gaussian_fitter import fit_gaussians_per_pixel
            results = fit_gaussians_per_pixel(
                cube=self.cube,
                wavelength=self.wavelength,
                lam_min=self.lam_min,
                lam_max=self.lam_max,
                n_jobs=self.n_jobs,
                fac_above_stdres=self.fac_above_stdres,
                noise_min=self.noise_min,
                noise_max=self.noise_max,
                header=self.header,
                wave_unit=self.wave_unit,
                flux_unit=self.flux_unit,
                lambda_0=self.lambda_0,
                progress_callback=self._emit_progress,
                cancel_event=self._cancel_event,
            )
            # results is None when cancel() fired before completion; nothing
            # is listening by then, so just let the thread end.
            if results is not None:
                self.finished.emit(results)
        except Exception as e:
            self.error.emit(str(e))


class MultiGaussianFitWorker(ProgressWorker):
    """Background worker thread for Multi-Gaussian Fit (fit_hitran_lines_collective).

    Same shape as GaussianMapWorker above -- a single spectrum with a handful of chunks is
    much smaller than a full-cube map, but fit_glines' simultaneous curve_fit per chunk can
    still run for tens of seconds on a crowded line list, long enough that running it on the
    GUI thread would freeze the window with no feedback.
    """
    finished = pyqtSignal(list, list)  # (fit_pairs, contam_pairs)
    error = pyqtSignal(str)
    progress = pyqtSignal(int, int)  # (current_chunk, total_chunks)

    def __init__(self, spectrum_x, spectrum_y, hitran_lines, continuum,
                 header=None, wave_unit=None, contam_lines=None):
        """Store the multi-Gaussian fit inputs for run() to use.

        Args:
            spectrum_x (numpy.ndarray): Wavelength array to fit against.
            spectrum_y (numpy.ndarray): Flux array to fit.
            hitran_lines (list): Detection line rows to fit.
            continuum (numpy.ndarray): Continuum to subtract before fitting.
            header (astropy.io.fits.Header): FITS header for unit handling.
            wave_unit (str): Wavelength unit string.
            contam_lines (pandas.DataFrame): Contaminating lines to exclude,
                or None.

        Returns:
            None
        """
        super().__init__()
        self.spectrum_x = spectrum_x
        self.spectrum_y = spectrum_y
        self.hitran_lines = hitran_lines
        self.continuum = continuum
        self.header = header
        self.wave_unit = wave_unit
        self.contam_lines = contam_lines

    def run(self):
        """Fit every detection line simultaneously and emit `finished` or `error`.

        Args:
            None

        Returns:
            None
        """
        try:
            from .flux_map_extractor import fit_hitran_lines_collective
            fit_pairs, contam_pairs, _ = fit_hitran_lines_collective(
                self.spectrum_x, self.spectrum_y, self.hitran_lines, self.continuum,
                header=self.header, wave_unit=self.wave_unit, contam_lines=self.contam_lines,
                progress_callback=self._emit_progress,
            )
            self.finished.emit(fit_pairs, contam_pairs)
        except Exception as e:
            self.error.emit(str(e))


# The name in the Parameter box of the window -> the key of save_gaussian_map
_MAP_KEYS = {name: key for key, (name, *_rest) in GAUSSIAN_MAP_PARAMETERS.items()}


class GaussianMapResultsDialog(MapResultsDialogMixin, QDialog):
    """
    Dialog window for displaying Gaussian parameter maps.
    
    Shows 2D maps of fitted parameters (area, amplitude, center, etc.)
    with interactive parameter selection and visualization controls.
    """
    
    def __init__(self, parent, results, cube_data, gauss_left_x, gauss_right_x, wavelength=None,
                 noise_min=None, noise_max=None, gauss_peak_x=None, rest_line_chooser=None,
                 fit_tab="full"):
        """Build the Gaussian map results dialog and its parameter maps.

        Args:
            parent (QWidget): Parent widget.
            results (dict): Per-pixel Gaussian map results to display.
            cube_data (CubeData): Loaded cube, for units/metadata.
            gauss_left_x (float): Left fit boundary used for the map.
            gauss_right_x (float): Right fit boundary used for the map.
            wavelength (numpy.ndarray): Wavelength array for the single-pixel view.
            noise_min (float): Noise region lower bound the fit used, or None.
            noise_max (float): Noise region upper bound the fit used, or None.
            gauss_peak_x (float): User-picked peak wavelength that seeded the fit.
            rest_line_chooser (callable): Takes a parent widget and returns (line, reason). The dialog
                calls it when the user selects Velocity and no rest line is chosen. None turns this off.
            fit_tab (str): Spectrum tab the map was fit on, 'full', 'left' or 'right'.

        Returns:
            None
        """
        super().__init__(parent)
        self.parent_widget = parent
        self.results = results
        self.cube_data = cube_data
        self.gauss_left_x = gauss_left_x
        self.gauss_right_x = gauss_right_x
        self.gauss_peak_x = gauss_peak_x
        self.rest_line = None
        self.rest_reason = None
        self.rest_line_chooser = rest_line_chooser
        self.fit_tab = fit_tab
        # Offset of the Velocity map only, in km/s. No other map and no spectrum uses it.
        self.systemic_velocity = 0.0
        # False while a message is on screen instead of a map, so a click cannot pick a pixel.
        self._map_on_screen = False
        self.wavelength = wavelength
        # The noise region the fit used, so a single-pixel view can draw the same
        # detection threshold the map was decided with.
        self.noise_min = noise_min
        self.noise_max = noise_max
        self.pixel_selection_enabled = True
        self._export_map_btn = None
        
        # Extract units from data
        self.wave_unit = self._get_wavelength_unit()
        self.flux_unit = self._get_flux_unit()
        
        self.setWindowTitle("Gaussian Parameter Maps")
        fit_to_screen(self, 800, 840)
        
        self._setup_ui()
    
    def _get_wavelength_unit(self):
        """Extract wavelength unit from cube_data or results.

        Args:
            None

        Returns:
            unit (str): Wavelength unit string, defaulting to 'um'.
        """
        # Prioritize cube_data since it has the actual unit used for fitting
        if hasattr(self.cube_data, 'wave_unit') and self.cube_data.wave_unit:
            return self.cube_data.wave_unit
        # Fall back to results if available
        if 'wavelength_unit' in self.results and self.results['wavelength_unit'] and self.results['wavelength_unit'] != 'unknown':
            return self.results['wavelength_unit']
        return 'um'  # Default fallback
    
    def _get_flux_unit(self):
        """Extract flux unit from cube_data.

        Args:
            None

        Returns:
            unit (str): Flux unit string, defaulting to 'unknown unit'.
        """
        if hasattr(self.cube_data, 'flux_unit') and self.cube_data.flux_unit:
            return self.cube_data.flux_unit
        return 'unknown unit'  # Default fallback
    
    def _get_parameter_units(self):
        """Determine unit strings for all parameters based on instrument/data.

        Args:
            None

        Returns:
            units (dict): parameter -> (unit_label, colormap) pairs.
        """
        header = getattr(self.cube_data, 'header', None)
        lam_mid = (min(self.gauss_left_x, self.gauss_right_x)
                   + max(self.gauss_left_x, self.gauss_right_x)) / 2.0
        return gaussian_map_parameter_units(self.flux_unit, self.wave_unit, header, lam_mid)
    
    def _setup_ui(self):
        """Initialize dialog UI components.

        Args:
            None

        Returns:
            None
        """
        layout = QVBoxLayout()
        
        # Info label: just the headline count now. Everything else moved into
        # the Show Statistics dialog below (_show_statistics), per parameter.
        n_success = np.sum(self.results['is_detection'])
        n_total = self.results['is_detection'].size
        info_label = QLabel(
            f"Successfully fit {n_success:,} / {n_total:,} pixels ({100*n_success/n_total:.1f}%)"
        )
        make_selectable(info_label)
        layout.addWidget(info_label)
        # Each pixel has its own baseline, because only the integrated spectrum has a fitted continuum.
        baseline_label = QLabel("Baseline: for each pixel, a straight line between the two edges of the fit window.")
        make_selectable(baseline_label)
        layout.addWidget(baseline_label)

        # Parameter selector
        param_layout = QHBoxLayout()
        param_layout.addWidget(QLabel("Parameter:"))
        self.param_combo = QComboBox()
        self.param_combo.addItems([
            "Area (AUC)", "Area Error", "Amplitude", "Continuum", "Center", "Velocity",
            "FWHM", "chi2 (fit quality)", "Fit Status", "Success Mask", "Residuals"
        ])
        self.param_combo.setMaxVisibleItems(self.param_combo.count())  # Show the whole list, no scrolling
        param_layout.addWidget(self.param_combo)
        
        # Colormap selector
        param_layout.addWidget(QLabel("  Colormap:"))
        self.cmap_combo = QComboBox()
        self.cmap_combo.addItems([
            "Default", "viridis", "plasma", "inferno", "magma", "cividis",
            "coolwarm", "RdYlBu", "RdYlGn", "seismic", "twilight", "jet"
        ])
        self.cmap_combo.setMaxVisibleItems(self.cmap_combo.count())  # Show the whole list, no scrolling
        param_layout.addWidget(self.cmap_combo)
        
        # Scale selector
        param_layout.addWidget(QLabel("  Scale:"))
        self.scale_settings = ScaleSettings()
        self.scale_btn = QPushButton("Scale…")
        self.scale_btn.clicked.connect(self._open_scale_dialog)
        param_layout.addWidget(self.scale_btn)

        self.rest_line_btn = QPushButton("Change rest line…")
        self.rest_line_btn.setToolTip("Pick another line to set zero velocity.")
        self.rest_line_btn.clicked.connect(self._change_rest_line)
        self.rest_line_btn.setVisible(False)
        param_layout.addWidget(self.rest_line_btn)

        param_layout.addStretch()
        layout.addLayout(param_layout)

        # Own row, for the Velocity map only. It shifts that map and nothing else.
        self.systemic_row = QWidget()
        systemic_layout = QHBoxLayout(self.systemic_row)
        systemic_layout.setContentsMargins(0, 0, 0, 0)
        systemic_layout.addWidget(QLabel("Systemic velocity [km/s]:"))
        self.systemic_edit = QLineEdit("0.00")
        self.systemic_edit.setMaximumWidth(90)
        self.systemic_edit.returnPressed.connect(self._apply_systemic_velocity)
        systemic_layout.addWidget(self.systemic_edit)
        self.systemic_apply_btn = QPushButton("Apply")
        self.systemic_apply_btn.setToolTip("Shift the Velocity map by this velocity. The other maps and the spectrum do not change.")
        self.systemic_apply_btn.clicked.connect(self._apply_systemic_velocity)
        systemic_layout.addWidget(self.systemic_apply_btn)
        self.systemic_status = QLabel("Velocities relative to the rest line")
        make_selectable(self.systemic_status)
        systemic_layout.addWidget(self.systemic_status)
        systemic_layout.addStretch()
        self.systemic_row.setVisible(False)
        layout.addWidget(self.systemic_row)

        # Own row, below the selectors, so the window doesn't end up wider than
        # the map; same pixel-select control as the flux map.
        select_layout = QHBoxLayout()
        self.pixel_select_btn = QPushButton("Pixel Select: ON")
        self.pixel_select_btn.setCheckable(True)
        self.pixel_select_btn.setChecked(True)
        self.pixel_select_btn.setStyleSheet("background-color: #90EE90; font-weight: bold;")
        self.pixel_select_btn.clicked.connect(self._toggle_pixel_selection)
        select_layout.addWidget(self.pixel_select_btn)
        select_layout.addWidget(QLabel("Click a pixel to see its fit; turn OFF to zoom/pan"))
        select_layout.addStretch()
        layout.addLayout(select_layout)

        # Create matplotlib figure
        # The tight layout fits the margins to the labels again at every redraw and resize.
        self.fig = Figure(figsize=(8, 6), layout='tight')
        self.canvas = FigureCanvasQTAgg(self.fig)
        self.canvas.mpl_connect('button_press_event', self._on_canvas_click)
        self.toolbar = NavigationToolbar2QT(self.canvas, self)
        layout.addWidget(self.toolbar)
        layout.addWidget(self.canvas)

        # Connect combo boxes to update function
        self.param_combo.currentIndexChanged.connect(self._on_param_changed)
        self.cmap_combo.currentIndexChanged.connect(self._update_plot)

        # Initial plot
        self._update_plot()
        
        # Button layout
        button_layout = QHBoxLayout()
        
        # Export current parameter button
        export_btn = QPushButton("Export as FITS")
        export_btn.clicked.connect(self._export_current_parameter)
        button_layout.addWidget(export_btn)

        # Detailed, copyable per-parameter statistics -- same pattern as the
        # flux map and rotational diagram map results dialogs.
        stats_btn = QPushButton("Show Statistics")
        stats_btn.clicked.connect(self._show_statistics)
        button_layout.addWidget(stats_btn)

        button_layout.addStretch()
        
        # Close button
        close_btn = QPushButton("Close")
        close_btn.clicked.connect(self.accept)
        button_layout.addWidget(close_btn)
        
        layout.addLayout(button_layout)
        
        self.setLayout(layout)
    
    def _scale_dialog_inputs(self):
        """Give the parameter map on screen to the scale dialog.

        Args:
            None

        Returns:
            inputs (tuple): (data, None), or None if the parameter has no map.
        """
        data = self._resolve_param_array(self.param_combo.currentText())
        if data is None:
            return None
        return np.asarray(data, dtype=float), None

    def _update_plot(self):
        """Update plot when parameter selection changes.

        Args:
            None

        Returns:
            None
        """
        self.fig.clear()
        ax = self.fig.add_subplot(111)
        self._map_on_screen = True

        param_name = self.param_combo.currentText()
        self.scale_btn.setEnabled(param_name not in _CATEGORICAL_PARAMS)

        # Remove export button if present
        if self._export_map_btn is not None:
            self.layout().removeWidget(self._export_map_btn)
            self._export_map_btn.deleteLater()
            self._export_map_btn = None
        
        # Get dynamic units for all parameters
        param_units = self._get_parameter_units()

        velocity = None
        if param_name == "Velocity":
            velocity, reason = self._velocity_map()
            if velocity is None:
                ax.axis('off')
                ax.text(0.5, 0.5, f"Velocity map unavailable:\n{reason}", ha='center', va='center',
                        transform=ax.transAxes, wrap=True)
                self._map_on_screen = False
                self.canvas.draw()
                return

        # The map and its colorbar label come from the same function as the API plot. The label is
        # stored for the export later. The residual map has none, so it keeps the previous one.
        draw_gaussian_map(
            self.fig, ax, self.results, param_name, param_units, self.cmap_combo.currentText(),
            self.scale_settings, velocity=velocity,
            rest_species=self.rest_line['species'] if self.rest_line else None,
            systemic_velocity=self.systemic_velocity)
        self.canvas.draw()

    def _on_param_changed(self):
        """
        Ask for the rest line when the user selects Velocity and no line is chosen yet.
        Show the Change rest line button for Velocity only. Then redraw as for any other parameter.

        Args:
            None

        Returns:
            None
        """
        is_velocity = self.param_combo.currentText() == "Velocity"
        self.rest_line_btn.setVisible(is_velocity and self.rest_line_chooser is not None)
        # A map from a shifted spectrum has no velocity map, so the rest line is not needed.
        if (is_velocity and self.rest_line is None and self.rest_line_chooser is not None
                and self._shift_reason() is None):
            self.rest_line, self.rest_reason = self.rest_line_chooser(self)
        self._update_systemic_controls()
        super()._on_param_changed()

    def _change_rest_line(self):
        """
        Ask for another rest line and redraw the Velocity map with it.
        If the user cancels, the line stays as it was.

        Args:
            None

        Returns:
            None
        """
        line, _reason = self.rest_line_chooser(self)
        if line is None:
            return
        self.rest_line, self.rest_reason = line, None
        self.scale_settings.clear_absolute_range()
        self._update_systemic_controls()
        self._update_plot()

    def _shift_reason(self):
        """
        Say why this map has no velocity map because of a spectrum shift.
        A map that was fit on a shifted spectrum has line centers on the shifted wavelengths.

        Args:
            None

        Returns:
            reason (str): A sentence that says why, or None when the spectrum was not shifted.
        """
        return velocity_shift_reason(self.results)

    def _update_systemic_controls(self):
        """
        Show the systemic velocity box for the Velocity map only.
        It does not change the map.

        Args:
            None

        Returns:
            None
        """
        self.systemic_row.setVisible(self.param_combo.currentText() == "Velocity")

    def _apply_systemic_velocity(self):
        """
        Read the systemic velocity from the box and redraw the Velocity map without it.
        The other maps and the spectrum do not change. If the text is not valid, the map stays as it was.

        Args:
            None

        Returns:
            None
        """
        text = self.systemic_edit.text().strip()
        try:
            velocity = float(text)
            remove_systemic_velocity(0.0, velocity)
        except ValueError as e:
            QMessageBox.warning(self, "Systemic Velocity Not Valid",
                                f"Cannot use '{text}' as a systemic velocity in km/s.\n{e}")
            self.systemic_edit.setText(f"{self.systemic_velocity:.2f}")
            return
        self.systemic_velocity = velocity
        self.systemic_status.setText("Velocities relative to the rest line" if velocity == 0.0
                                     else f"Velocities relative to systemic velocity {velocity:+.2f} km/s")
        self._update_plot()

    def _rest_wavelength(self):
        """
        Give the wavelength of the rest line as the cube measures it. A line list gives
        a vacuum wavelength in um. The cube can use air wavelengths and another unit.

        Args:
            None

        Returns:
            result (tuple): (wavelength, reason). wavelength is a float in the cube's wave
                unit, or None. reason is None, or a sentence that says why there is none.
        """
        if self.rest_line is None:
            return None, self.rest_reason or "No rest line was chosen."
        try:
            rest, _medium = cube_rest_wavelength(self.rest_line['wavelength'], self.wave_unit,
                                                 getattr(self.cube_data, 'header', None))
        except ValueError as e:
            return None, str(e)
        return rest, None

    def _rest_line_label(self):
        """
        Describe the rest line in one short text for statistics and FITS headers.

        Args:
            None

        Returns:
            label (str): Species, transition, vacuum wavelength and source. Empty if no rest line.
        """
        line = self.rest_line
        if line is None:
            return ""
        return (f"{line.get('species', '')} {line.get('transition') or 'N/A'}, "
                f"{line['wavelength']:.6f} um vacuum, {line.get('source', '')}")

    def _velocity_map(self):
        """
        Build the Doppler velocity map of the fitted line centers, in km/s. Zero velocity
        is the rest wavelength of the line the user chose, moved by the systemic velocity in the box.
        Pixels without a detection stay NaN, because their center was never fitted.

        Args:
            None

        Returns:
            result (tuple): (velocity, reason). velocity is a 2D numpy.ndarray, or None
                when it cannot be made. reason is None, or a sentence that says why not.
        """
        reason = self._shift_reason()
        if reason is not None:
            return None, reason
        if self.rest_line is None:
            return None, self.rest_reason or "No rest line was chosen."
        try:
            velocity, _rest, _medium = gaussian_map_velocity(
                self.results, self.rest_line['wavelength'], self.wave_unit, getattr(self.cube_data, 'header', None),
                self.systemic_velocity)
        except ValueError as e:
            return None, str(e)
        return velocity, None

    def _resolve_param_array(self, param_name):
        """
        Get the 2D array for a Parameter dropdown selection, straight from self.results
        -- not whatever _update_plot last drew, which Log scale can shift positive.
        Keep this in sync with _update_plot's own data selection above.

        Args:
            param_name (str): One of the Parameter dropdown's exact option strings.

        Returns:
            data (numpy.ndarray or None): The array for this selection, or the
                mid-wavelength slice of residuals_cube for "Residuals". None if
                residuals were never computed.
        """
        if param_name == "Area (AUC)":
            return self.results['area']
        if param_name == "Area Error":
            return self.results['area_error']
        if param_name == "Amplitude":
            return self.results['amplitude']
        if param_name == "Continuum":
            return self.results['continuum']
        if param_name == "Center":
            return self.results['center']
        if param_name == "Velocity":
            return self._velocity_map()[0]
        if param_name == "FWHM":
            return self.results['fwhm']
        if param_name == "chi2 (fit quality)":
            return self.results['chi2']
        if param_name == "Fit Status":
            return np.nan_to_num(fit_status_map(self.results), nan=float(STATUS_NO_DATA))
        if param_name == "Success Mask":
            return self.results['is_detection'].astype(float)
        if param_name == "Residuals":
            cube = self.results.get('residuals_cube')
            return cube[cube.shape[0] // 2] if cube is not None else None
        return None

    def _show_statistics(self):
        """
        Show the currently selected parameter's own values, with units, plus the
        fit-wide pixel breakdown, in one copyable dialog -- same pattern as the
        flux map and rotational diagram map results windows.

        Args:
            None

        Returns:
            None
        """
        param_name = self.param_combo.currentText()
        data = self._resolve_param_array(param_name)

        rest, _reason = self._rest_wavelength() if param_name == "Velocity" else (None, None)
        velocity_reason = self._velocity_map()[1] if param_name == "Velocity" and data is None else None
        units = {} if param_name == "Residuals" else self._get_parameter_units()
        text = gaussian_map_statistics_text(param_name, data, self.results, units, self.wave_unit, rest,
                                            self._rest_line_label(), self.systemic_velocity, velocity_reason)

        show_text_dialog(self, "Statistics", text, (560, 480))

    def _on_canvas_click(self, event):
        """Open the single-pixel fit view for the clicked map pixel.

        Args:
            event (matplotlib.backend_bases.MouseEvent): Click event.

        Returns:
            None
        """
        # A modal dialog opened mid-press would swallow the matching
        # release, leaving the toolbar stuck mid-pan -- skip while active.
        if self.toolbar.mode or not self.pixel_selection_enabled or not self._map_on_screen:
            return
        if event.inaxes is None or event.xdata is None or event.ydata is None:
            return

        n_y, n_x = self.results['is_detection'].shape
        col = int(np.round(event.xdata))
        row = int(np.round(event.ydata))
        if not (0 <= col < n_x and 0 <= row < n_y):
            return

        self._show_pixel_fit(row, col)

    def _show_pixel_fit(self, row, col):
        """Show the stored fit for one pixel (row = y index, col = x index).

        Args:
            row (int): Pixel row (y) index.
            col (int): Pixel column (x) index.

        Returns:
            None
        """
        if self.wavelength is None:
            QMessageBox.warning(self, "No Wavelength Data",
                                "Wavelength array not available for pixel inspection")
            return
        if self.cube_data is None or getattr(self.cube_data, 'cube', None) is None:
            QMessageBox.warning(self, "No Cube", "The cube is no longer available")
            return

        from .pixel_diagnostics import PixelFitDialog

        lam_min = min(self.gauss_left_x, self.gauss_right_x)
        lam_max = max(self.gauss_left_x, self.gauss_right_x)
        labels = gaussian_map_unit_labels(
            self.flux_unit, self.wave_unit,
            header=getattr(self.cube_data, 'header', None),
            wavelength=(lam_min + lam_max) / 2.0)

        try:
            dlg = PixelFitDialog(
                self,
                self.cube_data.cube,
                self.wavelength,
                lam_min,
                lam_max,
                self.results,
                row=row,
                col=col,
                fac_above_stdres=self.results.get('fac_above_stdres', DEFAULT_DETECTION_SIGMA),
                noise_min=self.noise_min,
                noise_max=self.noise_max,
                flux_unit=self.cube_data.spectrum_flux_unit,
                wave_unit=labels['wave'],
                area_unit=labels['area'],
                spectrum_scale=self.cube_data.spectrum_scale,
            )
        except Exception as e:
            QMessageBox.critical(self, "Error",
                                 f"Could not inspect pixel ({col}, {row}):\n{e}")
            return
        dlg.exec_()

    def _default_export_name(self, what, species=None):
        """Make the file name that an export dialog suggests: cube name, map, species, line wavelength.

        Args:
            what (str): What the file holds, for example "gaussian_area_map".
            species (str): Species of the line, or None.

        Returns:
            name (str): File name with the .fits extension.
        """
        line_wave = self.gauss_peak_x
        if line_wave is None and self.gauss_left_x is not None and self.gauss_right_x is not None:
            line_wave = (self.gauss_left_x + self.gauss_right_x) / 2.0
        return default_save_name(getattr(self.cube_data, 'filename', None), what, ".fits",
                                 species=species, wavelength=line_wave,
                                 wave_unit=getattr(self.cube_data, 'wave_unit', "um"))

    def _export_residuals(self):
        """Export residuals cube to FITS file.

        Args:
            None

        Returns:
            None
        """
        default_filename = self._default_export_name("gaussian_residual_cube")

        out_path, _ = save_file_name(
            self, 
            "Export Residuals FITS", 
            default_filename, 
            "FITS files (*.fits)"
        )
        if out_path:
            try:
                from .gaussian_fitter import write_residual_cube_fits
                write_residual_cube_fits(
                    self.results['residuals_cube'],
                    out_path=out_path,
                    header=self.cube_data.header,
                    instrument_hint=self.cube_data.instrument,
                    first_channel=self.results['fit_window_first_channel']
                )
                QMessageBox.information(
                    self, 
                    "Export Successful", 
                    f"Residuals cube saved to:\n{out_path}"
                )
            except Exception as e:
                QMessageBox.critical(
                    self, 
                    "Export Error", 
                    f"Failed to export residuals:\n{str(e)}"
                )
    
    def _export_current_parameter(self):
        """Export the currently displayed parameter as a 3D FITS map.

        Args:
            None

        Returns:
            None
        """
        param_name = self.param_combo.currentText()
        
        # Residuals already has its own correct export path -- reuse it
        # instead of duplicating it here (the old copy had NAXIS wrong).
        if param_name == "Residuals":
            if 'residuals_cube' not in self.results or self.results['residuals_cube'] is None:
                QMessageBox.warning(self, "No Data", "Residuals not available for export")
                return
            self._export_residuals()
            return
        
        # Map parameter names to data and what the file holds (2D maps)
        param_map = {
            "Area (AUC)": (self.results['area'], "gaussian_area_map"),
            "Area Error": (self.results['area_error'], "gaussian_area_error_map"),
            "Amplitude": (self.results['amplitude'], "gaussian_amplitude_map"),
            "Continuum": (self.results['continuum'], "gaussian_continuum_map"),
            "Center": (self.results['center'], "gaussian_center_map"),
            "Velocity": (self._velocity_map()[0], "gaussian_velocity_map"),
            "FWHM": (self.results['fwhm'], "gaussian_fwhm_map"),
            "chi2 (fit quality)": (self.results['chi2'], "gaussian_chi2_map"),
            "Fit Status": (fit_status_map(self.results), "gaussian_fit_status"),
            "Success Mask": (self.results['is_detection'].astype(float), "gaussian_success_mask"),
        }
        
        if param_name not in param_map:
            QMessageBox.warning(self, "Invalid Parameter", f"Cannot export {param_name}")
            return
        
        data, what = param_map[param_name]
        if data is None:
            QMessageBox.warning(self, "No Data", f"{param_name} map unavailable:\n{self._velocity_map()[1]}")
            return

        # Only Area (AUC) is a flux map (what Import Map wants); blank skips
        # the lookup, so plain feature-fitting is unchanged. The species is asked first,
        # so that it goes into the suggested file name.
        species_text = ""
        if param_name == "Area (AUC)":
            species_text, ok = QInputDialog.getText(
                self, "Species (optional)",
                "Species for HITRAN lookup, e.g. H2 (blank to skip):")
            if not ok:
                return
            species_text = species_text.strip().upper()

        out_path, _ = save_file_name(
            self,
            f"Export {param_name} Map",
            self._default_export_name(what, species_text),
            "FITS files (*.fits)"
        )
        
        if not out_path:
            return

        try:
            lam_min = min(self.gauss_left_x, self.gauss_right_x)
            lam_max = max(self.gauss_left_x, self.gauss_right_x)
            # The file is written by the same function as the API, so the two files are the same.
            rest_wavelength = self.rest_line['wavelength'] if (param_name == "Velocity" and self.rest_line) else None
            save_gaussian_map(
                self.cube_data, self.results, _MAP_KEYS[param_name], out_path, lam_min, lam_max,
                peak_wavelength=self.gauss_peak_x, rest_wavelength=rest_wavelength,
                rest_label=self._rest_line_label() or None, systemic_velocity=self.systemic_velocity,
                species=species_text or None)
            print(f"Parameter map FITS written to {out_path}")
            QMessageBox.information(
                self,
                "Export Successful",
                f"{param_name} map saved to:\n{out_path}"
            )
        except Exception as e:
            QMessageBox.critical(
                self,
                "Export Error",
                f"Failed to export {param_name}:\n{str(e)}"
            )
