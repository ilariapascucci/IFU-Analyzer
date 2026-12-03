===================
1D Spectrum Fitting
===================

Fit a single Gaussian profile to one spectral line in the currently displayed 1D spectrum.

This is the fast, interactive fit: you pick a wavelength window by hand, get one set of
parameters back, and use it to understand your data before committing to a full-cube run.
For fitting every spatial pixel at once, see :doc:`gaussian_fitting_cube`.

Selecting the Fit Region
========================

Click **Gaussian Fit** on the middle toolbar to reveal the fitting controls. You then mark
three wavelengths on the spectrum:

- **Fit Left** (λ_left): the shorter-wavelength edge of the fit window
- **Peak** (λ_peak): the approximate line center, used as the initial guess for the fit
- **Fit Right** (λ_right): the longer-wavelength edge of the fit window

To set one point:

1. Click the button for the point you want to set
2. Click on the spectrum at that wavelength. A dashed line marks the point, and the
   button releases by itself

To move a point, click its button and click the spectrum again. The Full, Left Region,
and Right Region tabs each keep their own points.

The window between λ_left and λ_right is the only data the fit sees. λ_peak does not
constrain the result. It only seeds the optimizer, and the fitted center is bounded by
the window edges, not by your click.

.. note::

   **A rough click is fine.** Anywhere inside the window converges to the same answer.

.. _ordering-rules:

The three points must be in order: ``λ_left < λ_peak < λ_right``. Both rules are
enforced, and a violation stops the fit rather than producing a result you did not ask
for. The message shows in a "Fit Failed" window:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Selection
     - What happens
   * - Fit Left at a longer wavelength than Fit Right
     - *Error: Left boundary (…) must be less than the right boundary (…). Re-select
       the boundaries in order.*
   * - Peak outside the Fit Left–Fit Right window
     - *Error: Peak (…) lies outside the fit window […]. Move the Peak marker inside
       the Left/Right boundaries.*

Click the button of the wrong point and click the spectrum again; the other points are kept.

Before the fit starts, the window must also hold at least **5** finite data points. If it
does not, a "Not Enough Data" message asks you to move Fit Left and Fit Right further
apart.

Running the Fit
===============

Click **Fit Gaussian**. A Gaussian curve overlay appears on the spectrum, and a results
window opens.

The fit is performed on baseline-subtracted data, so a sloping continuum does not bias the width or
area. If the spectrum of the tab has a fitted continuum (:doc:`continuum_subtraction`), that
continuum is the baseline. If not, the baseline is a straight line between the flux values at the
two window edges. The results window says which one was used.

.. figure:: ../_static/gaussian_1d_fit.png
   :alt: A fitted Gaussian on a spectral line, with the integrated area shaded
   :width: 100%

   A completed fit, zoomed to the selected window. The green and purple dashed lines are
   the **Fit Left** and **Fit Right** boundaries; the red dotted line is the **Peak** click. The
   black dashed line is the linear **Baseline** connecting the flux at the two edges, and
   the shaded region between it and the red **Gaussian Fit** is the **Integrated Area**:
   the quantity reported as *Gaussian Area* in erg/s/cm².

   This is the same fit the code sample further down produces: Left ``7.491492``, Peak
   ``7.503455``, Right ``7.516985``.

Note that the area is measured *above the baseline*, not above zero. The continuum under
the line is not counted, which is why a sloping continuum does not inflate the result.

Reading the Results
===================

The results window is organized into the same blocks the application prints:

USER INPUT
----------

Echoes back the wavelengths you actually clicked (**Fit Left**, **Peak** and
**Fit Right**) so you can check the fit against what you asked for, plus the
**Noise region** (or "not set") and the number of points in the fit window (see
:ref:`noise-region-1d`).

FITTED PARAMETERS
-----------------

- **Center** (μ): fitted line center, in the spectral axis unit (µm, Å, etc.)
- **Amplitude** (A): peak height of the Gaussian above the baseline, in the flux unit of the
  spectrum. For a cube in MJy/sr this is Jy. For another cube it is the unit of the cube
- **Sigma** (σ): Gaussian standard deviation, in the spectral axis unit
- **FWHM**: full width at half maximum, ``2.355 × σ``, in the spectral axis unit

INTEGRATED QUANTITIES
---------------------

- **Gaussian Area**: the integrated line flux, computed analytically as
  ``A × σ × √(2π)``.

  .. _area-units-1d:

  **Units.** For all three supported instruments the area is reported in
  **erg/s/cm²**:

  .. list-table::
     :header-rows: 1
     :widths: 20 40 40

     * - Instrument
       - Cube unit (``BUNIT``)
       - Reported area unit
     * - MIRI
       - ``MJy/sr``
       - ``erg/s/cm²``
     * - NIRSpec
       - ``MJy/sr``
       - ``erg/s/cm²``
     * - MUSE
       - ``10**(-20)*erg/s/cm**2/Angstrom``
       - ``erg/s/cm²``

  ``MJy/sr`` is a *surface brightness*, so the spectrum is first made into a flux in **Jy**: the sum
  of the pixels times the solid angle of one spatial pixel, which comes from the WCS of the header.
  The area in erg/s/cm² then needs only the ``c/λ²`` conversion from per-frequency to
  per-wavelength.

  The spectrum is a **sum** over every spaxel that went into it
  (the whole cube on the Full tab, or the selected region on Left/Right, see
  :doc:`selecting_regions`), so the area is the total flux of whatever spatial footprint you fit,
  not one spaxel's own flux. Only a genuine single-pixel (Point) selection reports one spaxel's
  flux on its own.

  MUSE needs no such correction: its ``BUNIT`` is already a flux density per unit
  wavelength, so ``A × σ × √(2π)`` lands directly in erg/s/cm² once the ``1e-20`` scale
  factor is applied.

  If the header is missing or the units are not recognized, the area is reported in the
  cube's own flux×wavelength units instead, and the displayed unit label says so. The
  label always states what the number actually is. Do not assume erg/s/cm².

- **Equivalent Width**: how wide a rectangle at the continuum's height would need to be
  to hold the same total flux as this line. It's a way to describe a line's strength that
  doesn't depend on how bright the continuum happens to be, so it's comparable across
  different targets or instruments. Computed as the area in the cube's *native* units
  divided by the mean fitted baseline across the window, so it comes out in the spectral
  axis unit (µm, Å, etc.), not in flux units.

BASELINE
--------

The baseline subtracted before fitting, either the fitted continuum or a straight line:

- **Slope**: continuum gradient across the fit window, in flux per spectral unit
- **Left endpoint**: not a coordinate. It's the baseline's flux level at λ_left.
  Diagnostic info, in the flux unit of the spectrum, confirming what baseline the fit assumed.

FIT QUALITY
-----------

- **R² (coefficient)**: coefficient of determination, 0 to 1, higher is better.

  .. warning::

     R² is sensitive to how wide a window you picked. Compare R² only between fits
     using comparable windows, and judge the overlay by eye as well. Below **0.5**, the
     application flags the result as poor fit quality in the status message.

- **Data points**: number of wavelength samples inside the window that entered the fit.

  A Gaussian has three free parameters, so this must be at least 4 for the fit to be
  meaningful, and you want considerably more. Check the sampling against the width:
  fewer than roughly 3 points per FWHM means the line is undersampled and the fitted
  σ, FWHM and area should not be trusted.

STATUS
------

A message summarizing the outcome: success with the R² value, a poor-fit-quality
warning, or the reason the fit failed.

Saving and Loading a Fit
------------------------

**Save Fit...** in the results window writes the spectrum, the fit, the baseline, the markers and
the fitted parameters to a text file. **Save Parameters...** writes the parameters as a table.
**Load Fit**, in the **Gaussian Fit** group, shows a saved fit again with its markers, with no new
fit. The spectrum must have the same wavelengths as the fit.

.. _noise-region-1d:

The Noise Region
================

**Noise Left** and **Noise Right** work like the other buttons: click one, then click the
spectrum. They mark a line-free stretch of spectrum.

For a 1D fit the noise region is **optional**. You can ignore it.

**The noise region does not change any fitted value.** The noise estimate is not used in
the optimization, the area, or R².

- If you set only one of the two, the application ignores both.
- If you set both, the region needs at least **4** finite data points. If it has fewer,
  a "Noise Region Too Narrow" message asks you to move Noise Left and Noise Right further
  apart, or to clear them.

The results window shows the noise region you set, or "not set", with the number of
points in the fit window:

.. code-block:: text

    Noise region:          not set (25 points in fit window)
    Noise region:          7.100000 µm - 7.150000 µm (25 points in fit window)

Noise Left / Noise Right carry their full weight in :doc:`gaussian_fitting_cube`, where they are
always mandatory and set the detection threshold that separates detections from upper
limits.

Constraints
===========

1. ``λ_left < λ_peak < λ_right``, enforced; see
   :ref:`the ordering rules above <ordering-rules>`
2. The window needs at least **5** finite samples in the GUI ("Not Enough Data" message),
   since a Gaussian has three free parameters. The fitter itself fails below 4 samples
   with "Not enough points in selected region (need at least 4)". Through the API, an
   empty or all-NaN window raises ``ValueError``, and so does ``x1 >= x2``
3. Keep the window tight around the line. A window many times wider than the FWHM
   depresses R² and lets baseline structure far from the line influence the linear
   baseline subtraction
4. The noise region is optional. If you set it, it needs at least 4 finite samples; see
   :ref:`noise-region-1d` above
5. The fitted center is bounded to ``[λ_left, λ_right]``. A line whose true center lies
   outside your window cannot be recovered. You have to move the boundaries

Using the API
=============

The same fit is available without the GUI. The code on this page comes from the notebook
``notebooks/api_tutorial.ipynb``, which runs on the sample data in ``docs_data/``. The page
:doc:`api_tutorial` explains the first lines that every example needs: ``api`` is
``cube_explorer.api``, and ``miri_cube(...)`` and ``out(...)`` give the path of a sample cube and of a
file that the example writes.

**Fitting one line**

``fit_gaussian`` is the **Fit Gaussian** button, and its arguments are the markers of the GUI.
``x1`` and ``x2`` are Fit Left and Fit Right, ``peak_x`` is the click on Peak (optional), and
``noise_min`` and ``noise_max`` are Noise Left and Noise Right. ``continuum`` is the continuum that the
window has fitted for the spectrum. Without it, the baseline is the straight line between the two edges of
the window. ``save_path`` and ``parameters_path`` write the same files as **Save Fit** and
**Save Parameters**.

.. literalinclude:: ../_snippets/fit_one_line.py
   :language: python

.. literalinclude:: ../_snippets/fit_one_line.out.txt
   :language: text
   :caption: Output

.. important::

   Pass ``header=cube.header`` and ``wave_unit=cube.wave_unit``, as the GUI does. The area is in
   erg/s/cm² when the spectrum is in Jy, which is the unit of ``cube.spectrum``. For a spectrum in
   MJy/sr, the header gives the pixel scale for the conversion, and without it the area stays in the
   native flux×wavelength units. Always read ``fit.area_unit`` rather than assuming.

   ``peak_x`` is optional. It defaults to the brightest sample inside the window, which is the
   programmatic equivalent of clicking on the peak.

To fit more than one line, call ``fit_gaussian`` again for each region. There is no batch
function. The lines are independent fits, not one simultaneous model. To fit many lines together,
use the Multi-Gaussian fit (:doc:`flux_extraction`).

**The results window and the plot**

``fit_report`` gives the text of the results window, and ``plot`` draws the spectrum with the
continuum, the Gaussian, and the markers of the fit (the fit window and the noise region).

.. literalinclude:: ../_snippets/fit_report.py
   :language: python

.. literalinclude:: ../_snippets/fit_report.out.txt
   :language: text
   :caption: Output

.. literalinclude:: ../_snippets/fit_plot.py
   :language: python

**Save and load a fit**

The two files that ``save_path`` and ``parameters_path`` write are the files of **Save Fit** and
**Save Parameters**. ``load_fit`` gives a saved fit back, with its markers, without a new fit.

.. literalinclude:: ../_snippets/load_fit.py
   :language: python

.. literalinclude:: ../_snippets/load_fit.out.txt
   :language: text
   :caption: Output

**Result fields**

``fit_gaussian`` gives a ``GaussianFitResult`` object:

- ``center``, ``amplitude``, ``sigma``, ``fwhm``: the fitted Gaussian. The center, the sigma and the
  FWHM are in the unit of the wavelength axis, and the amplitude is above the baseline
- ``area``, ``area_unit``, ``area_native``: the integrated flux. ``area_unit`` says the unit of ``area``,
  and ``area_native`` is the area before the conversion to erg/s/cm²
- ``amplitude_error``, ``sigma_error``, ``area_error``: the uncertainties of the fit
- ``equivalent_width``: ``area_native`` divided by the mean baseline of the fit, in the unit of the
  wavelength axis. It is 0.0 when the mean baseline is not above 0
- ``baseline_slope``, ``baseline_intercept``, ``baseline_source``: the baseline. ``baseline_source`` is
  "fitted continuum", or "straight line between the window edges"
- ``r_squared``, ``success``, ``message``: the quality of the fit, whether it converged, and a status
  or error text
- ``fit_window``, ``peak_marker``, ``noise_window``: the markers of the fit. ``fit_gaussian_map``
  takes the window and the noise region from them (:doc:`gaussian_fitting_cube`)
- ``x_data``, ``y_data``, ``baseline``, ``y_corrected``, ``y_fit``, ``residuals``: the arrays of the fit
  window. These are the wavelengths, the flux, the baseline, the flux minus the baseline, the fitted
  Gaussian, and the residuals

.. note::

   Use ``area_native``, not ``area``, whenever you divide by something in the units of the cube. The
   ``equivalent_width`` field does this for you. Dividing an area in erg/s/cm² by a continuum in Jy
   mixes unit systems and gives a number that has no meaning.

Next Steps
==========

- :doc:`gaussian_fitting_cube`: repeat this fit across every spatial pixel
- :doc:`continuum_subtraction`: remove the continuum before fitting
- :doc:`exporting_data`: save spectra and fit results
