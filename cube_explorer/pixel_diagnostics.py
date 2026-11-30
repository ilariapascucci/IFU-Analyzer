"""
Single-Pixel Fit Inspector for Gaussian Cube Fitting

Shows the fit stored in a Gaussian parameter map for one pixel: the spectrum,
the local baseline the fitter subtracted, the fitted Gaussian, and the
parameters/quality metrics recorded for that pixel.

The pixel is chosen by clicking it on the map (see GaussianMapResultsDialog).
This dialog only ever displays one pixel and never re-fits anything, so what it
shows is exactly what the maps contain.
"""

import os

import numpy as np
from .file_dialogs import save_file_name
from .gui_mixins import make_selectable, make_legend_checkbox
from .gui_sizing import fit_to_screen
from .visualization import draw_pixel_fit
from astropy.stats import gaussian_sigma_to_fwhm
from .unit_converter import extract_value_from_quantity
from PyQt5.QtCore import Qt
from PyQt5.QtWidgets import (
    QDialog, QVBoxLayout, QHBoxLayout, QLabel, QPushButton, QWidget, QMessageBox
)
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.backends.backend_qt5agg import NavigationToolbar2QT
from matplotlib.figure import Figure

from .gaussian_fitter import (
    compute_line_free_noise_std, save_spectrum_and_fit, STATUS_DETECTION, STATUS_UPPER_LIMIT,
    DEFAULT_DETECTION_SIGMA, MIN_NOISE_POINTS,
)



class PixelFitDialog(QDialog):
    """
    Inspect the stored Gaussian fit for a single pixel of a Gaussian map.

    Args:
        parent: Parent widget
        cube: 3D data cube (n_wavelength, n_y, n_x)
        wavelength: 1D wavelength array (or Quantity) matching the cube
        lam_min, lam_max: The fit window (order does not matter)
        fit_results: The dict returned by fit_gaussians_per_pixel()
        row, col: Pixel to display (row = y index, col = x index)
        fac_above_stdres: Detection threshold in units of noise
        noise_min, noise_max: The line-free noise region used for the fit, if any
        flux_unit, wave_unit, area_unit: Display-only unit strings
    """

    def __init__(self, parent, cube, wavelength, lam_min, lam_max, fit_results,
                 row, col, fac_above_stdres=DEFAULT_DETECTION_SIGMA, noise_min=None, noise_max=None,
                 flux_unit='', wave_unit='', area_unit=''):
        """Build the pixel inspector and render the stored fit immediately.

        Args:
            parent (QWidget): Parent widget.
            cube (ndarray): 3D data cube (n_wavelength, n_y, n_x).
            wavelength (ndarray or Quantity): 1D wavelength array matching the cube.
            lam_min (float): One edge of the fit window (order does not matter).
            lam_max (float): Other edge of the fit window.
            fit_results (dict): Result dict returned by fit_gaussians_per_pixel().
            row (int): Pixel row index (y).
            col (int): Pixel column index (x).
            fac_above_stdres (float): Detection threshold in units of noise.
            noise_min (float): Lower edge of the line-free noise region, or None.
            noise_max (float): Upper edge of the line-free noise region, or None.
            flux_unit (str): Display-only flux unit string.
            wave_unit (str): Display-only wavelength unit string.
            area_unit (str): Display-only area unit string.

        Returns:
            None
        """
        super().__init__(parent)
        self.cube = cube
        self.fit_results = fit_results
        self.row = int(row)
        self.col = int(col)
        self.fac_above_stdres = fac_above_stdres
        self.flux_unit = flux_unit or 'flux units'
        self.wave_unit = wave_unit or ''
        self.area_unit = area_unit or ''

        # Callers pass raw Left/Right click positions in either order; the fit
        # itself always used min/max.
        self.lam_min = min(lam_min, lam_max)
        self.lam_max = max(lam_min, lam_max)

        self.wavelength = extract_value_from_quantity(wavelength)
        self.wave_mask = (self.wavelength >= self.lam_min) & (self.wavelength <= self.lam_max)
        self.x_data = self.wavelength[self.wave_mask]

        # Noise region: recomputed here only to draw the detection band, using the same
        # estimator the fitter used, so the band matches the decision that was made.
        self.noise_std = None
        if noise_min is not None and noise_max is not None:
            nmin, nmax = min(noise_min, noise_max), max(noise_min, noise_max)
            noise_mask = (self.wavelength >= nmin) & (self.wavelength <= nmax)
            if np.count_nonzero(noise_mask) >= MIN_NOISE_POINTS:
                try:
                    self.noise_std = compute_line_free_noise_std(
                        self.wavelength[noise_mask], cube[noise_mask, self.row, self.col])
                except Exception:
                    self.noise_std = None

        self.setWindowTitle(f"Pixel ({self.col}, {self.row}) Gaussian Fit")
        fit_to_screen(self, 1150, 640)

        self._setup_ui()
        self._plot_pixel()

    def _setup_ui(self):
        """Build the status label, plot canvas, and stats panel layout.

        Args:
            None

        Returns:
            None
        """
        layout = QVBoxLayout()

        self.status_label = QLabel()
        self.status_label.setStyleSheet(
            "background-color: #f0f0f0; padding: 6px; border-radius: 3px; font-weight: bold;")
        make_selectable(self.status_label)
        layout.addWidget(self.status_label)

        # Plot on the left, numbers on the right -- the stats are a tall narrow block,
        # so stacking them above a wide figure would waste most of the window.
        body = QHBoxLayout()

        # The tight layout fits the margins to the labels again at every redraw and resize.
        self.fig = Figure(figsize=(8, 6), layout='tight')
        self.canvas = FigureCanvas(self.fig)
        plot_layout = QVBoxLayout()
        toolbar_row = QHBoxLayout()
        toolbar_row.addWidget(NavigationToolbar2QT(self.canvas, self), 1)
        toolbar_row.addWidget(make_legend_checkbox(self.canvas))
        plot_layout.addLayout(toolbar_row)
        plot_layout.addWidget(self.canvas)
        plot_widget = QWidget()
        plot_widget.setLayout(plot_layout)
        body.addWidget(plot_widget, stretch=3)

        self.info_label = QLabel()
        self.info_label.setStyleSheet("font-family: monospace; white-space: pre;")
        self.info_label.setAlignment(Qt.AlignTop)
        make_selectable(self.info_label)
        body.addWidget(self.info_label, stretch=1)

        layout.addLayout(body)

        btn_layout = QHBoxLayout()
        save_btn = QPushButton("Save Fit...")
        save_btn.setToolTip("Save wavelength, original spectrum, fit and original minus fit of this pixel to a text file")
        save_btn.clicked.connect(self._save_fit)
        close_btn = QPushButton("Close")
        close_btn.clicked.connect(self.accept)
        btn_layout.addStretch()
        btn_layout.addWidget(save_btn)
        btn_layout.addWidget(close_btn)
        layout.addLayout(btn_layout)

        self.setLayout(layout)

    def _save_fit(self):
        """Save this pixel's original spectrum and fit to a text file.

        The file covers the full wavelength range. The fit is NaN outside the fit
        window, and everywhere if this pixel has no fitted Gaussian.

        Args:
            None

        Returns:
            None
        """
        path, _ = save_file_name(
            self, "Save Fit", f"pixel_{self.col}_{self.row}_fit.txt", "Text files (*.txt)")
        if not path:
            return
        if not os.path.splitext(path)[1]:
            path += ".txt"

        fit = np.full(len(self.wavelength), np.nan)
        fit[self.wave_mask] = self.saved_fit
        try:
            save_spectrum_and_fit(
                path, self.wavelength, self.cube[:, self.row, self.col], fit,
                "Pixel Gaussian fit export from IFU Analyzer",
                wave_unit=self.wave_unit, flux_unit=self.flux_unit,
                header_lines=[f"Pixel: x={self.col}, y={self.row}",
                              f"Fit window: {self.lam_min:.6f} - {self.lam_max:.6f}"])
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to save the file:\n{e}")
            return
        QMessageBox.information(self, "Success", f"Saved to:\n{path}")

    def _plot_pixel(self):
        """Plot the stored spectrum, baseline, and fitted Gaussian for this pixel.

        Args:
            None

        Returns:
            None
        """
        # The plot is drawn by the same function as the API plot. Save Fit writes the same curve as the
        # red line, NaN if there is none.
        drawn = draw_pixel_fit(self.fig, self.cube, self.wavelength, self.lam_min, self.lam_max,
                               self.fit_results, self.row, self.col, self.flux_unit, self.wave_unit)
        self.saved_fit = drawn['saved_fit']

        self.canvas.draw()

        self._update_text(drawn['status'], drawn['amplitude'], drawn['center'], drawn['sigma'], drawn['area'],
                          drawn['chi2_red'], drawn['y_data'], drawn['y_corrected'], drawn['residuals'],
                          drawn['has_curve'])

    def _update_text(self, status, amplitude, center, sigma, area, chi2_red,
                     y_data, y_corrected, residuals, has_curve):
        """Render the status label and stats panel text for this pixel.

        Args:
            status (int): Pixel fit status code (detection, upper limit, or no data).
            amplitude (float): Fitted Gaussian amplitude, or NaN.
            center (float): Fitted Gaussian center wavelength, or NaN.
            sigma (float): Fitted Gaussian sigma, or NaN.
            area (float): Fitted or upper-limit line area.
            chi2_red (float): Reduced chi-squared stored for this pixel.
            y_data (ndarray): Raw flux values in the fit window.
            y_corrected (ndarray): Baseline-subtracted flux values.
            residuals (ndarray): Data minus model residuals, or NaN array.
            has_curve (bool): Whether a fitted curve exists to report against.

        Returns:
            None
        """
        if status == STATUS_DETECTION:
            status_text = "DETECTION - fitted, and passed the detection test"
        elif status == STATUS_UPPER_LIMIT:
            # Why it is a limit: a fit that converged on something too weak, or no fit
            # at all. Both store the same kind of number in 'area'.
            failed = self.fit_results.get('fit_failed')
            reason = ("the fit never ran here" if failed is not None and failed[self.row, self.col]
                      else "too weak to call a detection")
            status_text = (f"UPPER LIMIT - {reason}; "
                           f"area holds a {self.fac_above_stdres:g}σ limit")
        else:
            status_text = "NO DATA - the spectrum here is entirely NaN (outside the FOV)"
        self.status_label.setText(f"Pixel (x={self.col}, y={self.row})   |   {status_text}")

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
            f" Center     {fmt(center, '.6f')} {self.wave_unit}",
            f" Amplitude  {fmt(amplitude)}",
            f"            {self.flux_unit}",
            f" Sigma      {fmt(sigma, '.6f')} {self.wave_unit}",
            f" FWHM       {fmt(fwhm, '.6f')} {self.wave_unit}",
            "",
            "INTEGRATED",
            "-" * 32,
            f" Area       {fmt(area)}",
            f"            {self.area_unit}",
        ]
        if status == STATUS_UPPER_LIMIT:
            lines.append(f"            ({self.fac_above_stdres:g}σ upper limit)")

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
        noise_level = (self.fac_above_stdres * self.noise_std
                       if self.noise_std is not None else np.nan)
        lines += [
            "",
            "NOISE",
            "-" * 32,
            f" {self.fac_above_stdres:g}σ level   {fmt(noise_level)}",
            "",
            "FIT WINDOW",
            "-" * 32,
            f" {self.lam_min:.6f} - {self.lam_max:.6f} {self.wave_unit}",
        ]

        self.info_label.setText("\n".join(lines))
