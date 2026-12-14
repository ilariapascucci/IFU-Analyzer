===================
1D Spectrum Fitting
===================

Fit one Gaussian profile to one spectral line in the 1D spectrum that you see.

This is the fast, interactive fit. You mark a wavelength window and get one set of parameters. Use it to
understand your data before you fit the full cube. To fit every spatial pixel, see
:doc:`gaussian_fitting_cube`.

Selecting the Fit Region
========================

Click **Gaussian Fit** in the middle toolbar to show the fit controls. Then mark three wavelengths on the
spectrum:

- **Fit Left** (:math:`\lambda_\mathrm{left}`): the short-wavelength edge of the fit window
- **Peak** (:math:`\lambda_\mathrm{peak}`): the approximate line center, which is the start value of the fit
- **Fit Right** (:math:`\lambda_\mathrm{right}`): the long-wavelength edge of the fit window

To set one point:

1. Click the button of the point
2. Click on the spectrum at that wavelength. A dashed line marks the point, and the button goes off

To move a point, click its button and click on the spectrum again. The Full, Left Region, and Right Region
tabs each keep their own points.

The application fits the Gaussian only to the data between Fit Left and Fit Right. The fitted center stays
inside that window. The Peak click is the start point of the fit, so click precisely, on or near the top of
the line. A click far from the top can give a different fit, for example of a noise bump.

The three points must be in this order:
:math:`\lambda_\mathrm{left} < \lambda_\mathrm{peak} < \lambda_\mathrm{right}`. If they are not, the fit
stops.

The window must also have at least **5** finite data points. If it does not, a "Not Enough Data" message
tells you to move Fit Left and Fit Right farther apart. The API has the same minimum.

Running the Fit
===============

Click **Fit Gaussian**. The application draws the Gaussian on the spectrum and opens a results window.

The application subtracts a baseline before the fit. If the spectrum of the tab has a fitted continuum (:doc:`continuum_subtraction`), that continuum
is the baseline. If not, the baseline is a straight line between the flux values at the two edges of the
window. The results window shows which baseline the fit used.

.. figure:: ../_static/gaussian_1d_fit.png
   :alt: A fitted Gaussian on a spectral line, with the integrated area shaded
   :width: 100%

   A completed fit of the H2 S(5) line in a MIRI cube, zoomed to the window. The green and purple dashed
   lines are the **Fit Left** and **Fit Right** edges. The red dotted line is the **Peak** click. The orange
   and brown dashed lines are **Noise Left** and **Noise Right**. The black dashed line is the straight
   **Baseline** between the two edges. The shaded region between the baseline and the red **Gaussian Fit** is
   the **Integrated Area**. The results window shows it as *Gaussian Area* in erg/s/cm².

The area is the area *above the baseline*, not above zero. It does not include the continuum below the line.

Reading the Results
===================

The results window has these blocks.

USER INPUT
----------

This block shows the wavelengths that you clicked (**Fit Left**, **Peak**, and **Fit Right**). Use it to
compare the fit with your selection. It also shows the **Noise region** (or "not set") and the number of
points in the fit window (see :ref:`noise-region-1d`).

FITTED PARAMETERS
-----------------

- **Center** (μ): the fitted line center, in the unit of the spectral axis (µm, Å, and others)
- **Amplitude** (A): the height of the Gaussian above the baseline, in the flux unit of the spectrum. For a
  cube in MJy/sr, this unit is Jy. For a different cube, it is the unit of the cube
- **Sigma** (σ): the standard deviation of the Gaussian, in the unit of the spectral axis
- **FWHM**: the full width at half maximum, :math:`2.355\,\sigma`, in the unit of the spectral axis

INTEGRATED QUANTITIES
---------------------

- **Gaussian Area**: the integrated line flux. The application calculates it as
  :math:`A\,\sigma\sqrt{2\pi}`.

  .. _area-units-1d:

  **Units.** For MIRI, NIRSpec, and MUSE, the area is in **erg/s/cm²**.

  ``MJy/sr`` is a unit of *surface brightness*. Thus the application first makes the spectrum into a flux in
  **Jy**. It sums the pixels and multiplies by the solid angle of one spatial pixel, which comes from the WCS
  of the header. The area in erg/s/cm² then needs only the :math:`c/\lambda^2` conversion from flux per
  frequency to flux per wavelength.

  The spectrum is the **sum** of all its pixels: the whole cube on the Full tab, or the region on the Left or
  Right tab (see :doc:`selecting_regions`). Thus the area is the total flux of the area that you fit, not the
  flux of one pixel.

  MUSE does not need this conversion. Its ``BUNIT`` is a flux density per unit of wavelength, so
  :math:`A\,\sigma\sqrt{2\pi}` is in erg/s/cm² after the ``1e-20`` scale factor.

  If the header is missing or the application does not know the units, the area stays in the original units
  of the cube (flux × wavelength). The unit label shows this. Always read the unit label. Do not assume
  erg/s/cm².

- **Equivalent Width**: the width of a rectangle at the height of the continuum that has the same total flux
  as the line.

BASELINE
--------

The baseline is the line that the application subtracts before the fit. It is the fitted continuum or a
straight line:

- **Slope**: the slope of the continuum across the fit window, in flux per unit of the spectral axis
- **Left endpoint**: the flux of the baseline at :math:`\lambda_\mathrm{left}`, in the flux unit of the
  spectrum. It is not a position. Use it to check the baseline of the fit

FIT QUALITY
-----------

- **R² (coefficient)**: the coefficient of determination, from 0 to 1. A higher value is better.

  .. warning::

     R² depends on the width of your window. Compare R² only between fits with similar windows, and look at
     the fit on the plot. If R² is below **0.5**, the status message says that the fit quality is poor.

- **Data points**: the number of wavelength samples in the window that the fit used.

STATUS
------

This message gives the result: a success with the R² value, a warning of poor quality, or the reason for a
failure.

Saving and Loading a Fit
------------------------

**Save Fit...** in the results window writes the spectrum, the fit, the baseline, the markers, and the fitted
parameters to a text file. **Save Parameters...** writes the parameters as a table. **Load Fit**, in the
**Gaussian Fit** group, shows a saved fit again with its markers. It does not fit again. The spectrum must
have the same wavelengths as the fit. If no spectrum is open, **Load Fit** first loads the spectrum of the fit
file.

The data columns of a **Save Fit** file are the wavelength, the original spectrum, the fit, the original minus
the fit, and the baseline. The fit and the difference are NaN where no line was fitted. The header lines say
which continuum gave the baseline.

**Load Fit** refuses a fit if the Doppler shift of the spectrum differs from the shift of the fit, and the
message says so. A fit file from an older version has no parameters, so it cannot be loaded. A fit that an
earlier version saved in MJy/sr cannot be loaded on a spectrum in Jy, so save the fit again.

Each tab (Full, Left Region, Right Region) keeps its own fit curves. The plot shows only the fits of the
spectrum that you see.

If the Gaussian fit fails, make sure that the window has a positive peak above the baseline.

.. _noise-region-1d:

The Noise Region
================

**Noise Left** and **Noise Right** work as the other buttons do: click one button, then click on the
spectrum. They mark a part of the spectrum with no lines.

For a 1D fit, the noise region is **optional**.

**The noise region does not change any fitted value.** The fit, the area, and R² do not use the noise
estimate.

- If you set only one of the two edges, the application ignores both
- If you set both edges, the region must have at least **4** finite data points. If it has fewer, a "Noise
  Region Too Narrow" message tells you to move the two edges farther apart, or to clear them

The results window shows your noise region, or "not set", with the number of points in the fit window:

.. code-block:: text

    Noise region:          not set (25 points in fit window)
    Noise region:          7.100000 µm - 7.150000 µm (25 points in fit window)

In the pixel-by-pixel fit (:doc:`gaussian_fitting_cube`), the noise region is mandatory. There it sets the
detection threshold.

Using the API
=============

You can do the same fit without the GUI. The code on this page comes from the notebook
``notebooks/api_tutorial.ipynb``, which runs on the sample data in ``docs_data/``. The page
:doc:`api_tutorial` explains the first lines that every example needs. ``api`` is ``cube_explorer.api``,
``DATA`` is the folder of the sample data, and ``out(...)`` gives the path of a file that the example writes.

**Fitting one line**

``fit_gaussian`` is the **Fit Gaussian** button. Its arguments are the markers of the GUI:

- ``x1`` and ``x2``: Fit Left and Fit Right
- ``peak_x``: the click on Peak. It is necessary, as in the window
- ``noise_min`` and ``noise_max``: Noise Left and Noise Right
- ``continuum``: the continuum that you fitted for the spectrum. Without it, the baseline is the straight
  line between the two edges of the window. ``continuum_params`` or ``continuum_points`` say how you made it,
  for the saved files
- ``tab``: the spectrum that you fit, for the saved files: ``'full'``, ``'left'``, or ``'right'``
- ``save_path`` and ``parameters_path``: write the same files as **Save Fit** and **Save Parameters**

.. literalinclude:: ../_snippets/fit_one_line.py
   :language: python

.. literalinclude:: ../_snippets/fit_one_line.out.txt
   :language: text
   :caption: Output

To fit more than one line, call ``fit_gaussian`` again for each line. These fits are independent. To fit
many lines together, use the Multi-Gaussian fit (:doc:`multi_gaussian_fit`).

**The results window and the plot**

``fit_report`` gives the text of the results window. ``plot`` draws the spectrum with the Gaussian and the
markers of the fit (the fit window and the noise region).

.. literalinclude:: ../_snippets/fit_report.py
   :language: python

.. literalinclude:: ../_snippets/fit_report.out.txt
   :language: text
   :caption: Output

.. literalinclude:: ../_snippets/fit_plot.py
   :language: python

**Save and load a fit**

``save_path`` and ``parameters_path`` write the files of **Save Fit** and **Save Parameters**. ``load_fit``
reads a saved fit with its markers. It does not fit again.

.. literalinclude:: ../_snippets/load_fit.py
   :language: python

.. literalinclude:: ../_snippets/load_fit.out.txt
   :language: text
   :caption: Output

**Repeat a saved fit**

The markers of a saved fit are enough to run it again. This example uses a fit of the sample data, the
H2 S(5) line in ``docs_data/fit_results/fits/``, and gets the same numbers:

.. literalinclude:: ../_snippets/repeat_fit.py
   :language: python

.. literalinclude:: ../_snippets/repeat_fit.out.txt
   :language: text
   :caption: Output

**Result fields**

``fit_gaussian`` gives an object with the values of the results window:

- ``fit_window``, ``peak_marker``, ``noise_window``: the USER INPUT block
- ``center``, ``amplitude``, ``sigma``, ``fwhm``: the fitted parameters
- ``area``, ``area_unit``: the Gaussian Area and its unit
- ``equivalent_width``: the Equivalent Width. It is NaN if the mean of the baseline is not above 0
- ``baseline_source``, ``baseline_slope``, ``baseline_intercept``: Source, Slope, and Left endpoint
- ``r_squared`` and ``len(fit.x_data)``: R² and Data points
- ``success``, ``message``: the status

The object has more values for scripts, for example the uncertainties and the arrays of the fit window.

Next Steps
==========

- :doc:`gaussian_fitting_cube`: do this fit at every spatial pixel
- :doc:`continuum_subtraction`: remove the continuum before the fit
- :doc:`exporting_data`: save spectra and fit results
