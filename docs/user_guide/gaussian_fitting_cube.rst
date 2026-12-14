===========================
Pixel-by-Pixel Cube Fitting
===========================

Fit a Gaussian to the spectrum of **every spatial pixel** of the cube. The result is a set of 2D parameter
maps. They show how the line changes across the field.

Each pixel gets the same type of Gaussian fit as in :doc:`gaussian_fitting_1d`. The procedure is different:
a noise region is mandatory, a pixel with no detection gets an upper limit, and the results are maps.

.. note::

   You do not have to do a 1D fit before a Gaussian map, but it is recommended.

Setting Up the Fit
==================

The cube fit uses the same buttons as the 1D fit.

**Fit window.** Set **Fit Left** and **Fit Right** on the two sides of the line. This window applies to every
pixel. It must have at least 5 wavelength samples.

**Peak.** You must set **Peak**, or the map does not start. The map fit does not use it. The application uses
it later:

- The rest line list of the Velocity map is in order of the distance from **Peak**
- **Export as FITS** writes **Peak** to the header as the line wavelength (``LINEWAVE``)

**Start value of the center.** The application first fits the summed spectrum of the whole cube, one time.
This fit gives the start value for every pixel. If loaded lines are in the fit window, that fit starts at the loaded line nearest to the middle of the
window.

**Baseline.** Each pixel has its own baseline: a straight line between the two edges of the fit window. The
map does not use the fitted continuum, because that continuum belongs to the summed spectrum. A bad value at
the first or the last point of the window changes the continuum of that pixel.

**Noise region.** The noise region is mandatory. Set **Noise Left** and **Noise Right** on a part of the
spectrum with no lines. Without them, the fit does not start ("Noise Region Required"). The region must have
at least 4 wavelength samples ("Noise Region Too Narrow"). Keep it near the fit window, because the detector
noise changes with wavelength. The noise in this region sets the detection threshold and the upper limits.

**Left Region and Right Region tabs.** On one of these tabs, first select a region. The application does not
accept a Point selection ("Region Selection Required"). The fit runs on the whole cube, and the maps show
values only inside your region. To see the fit of one pixel, click that pixel on a map.

.. _detection-caveat:

.. note::

   **A detection is a 3σ detection.** A pixel is a detection only if the fit converges **and** the fitted
   amplitude is at least 3 times the noise. The noise comes from your noise region. The 3σ threshold is fixed
   in the GUI. A pixel that fails this test gets an upper limit.

Running the Fit
===============

Click **Fit Gaussian Map** and confirm the question "Continue with map fitting?". The "Gaussian Map Fitting"
window shows the progress. To stop the fit, click **Cancel**.

**Time.** The fit usually takes some minutes. The time increases with the number of pixels and with the width
of the fit window.

**Saved results.** The application can use previous results again. This occurs when the tab, Fit Left, Fit Right, Noise Left,
and Noise Right are the same. A "Cached Results" message tells you. To fit again,
change one of the four edges.

Reading the Results
===================

The "Gaussian Parameter Maps" window opens when the fit is complete. Its first line is
``Successfully fit N / M pixels (x%)``. This number is the number of detections. To see all counts, click
**Show Statistics**:

- **Successfully fit**: the number of detections. It is the same number as **Detections**
- **Detections**: pixels that passed the 3σ test (see :ref:`the detection note <detection-caveat>`). The next
  line counts the detections whose line center is at the end of the allowed range, for example "6.9826 to
  6.9873 µm". The center of a pixel cannot go outside this range around the center of the summed spectrum. A
  center at the end of the range comes from the limit, not from a free measurement. These pixels stay in the
  maps
- **Upper limits**: pixels that failed the test. If some fits did not run (too few finite samples, or an
  error in the fit), the window gives their number
- **No data**: pixels with no valid spectrum, for example outside the field of view

The same window shows the minimum, maximum, mean, median, and standard deviation of the selected map.

Below the first line, the **Parameter** list selects the map to show. Next to it are the **Colormap** list
and the **Scale…** button (Linear, Log, or Power, with an absolute or a percentile color range):

.. figure:: ../_static/area_under_gaussian.png
   :alt: The Area (AUC) map of the H2 S(5) line in a MIRI cube
   :width: 80%

   The **Area (AUC)** map of the H2 S(5) line in a MIRI cube. The color bar shows that the area is in
   erg/s/cm².

Output Maps
===========

The **Parameter** list has these maps:

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Map
     - Contents
   * - **Area (AUC)**
     - The integrated line flux of each pixel, :math:`A\,\sigma\sqrt{2\pi}`. For MIRI, NIRSpec, and MUSE, the
       unit is **erg/s/cm²** (see :ref:`the units on the 1D page <area-units-1d>`). For other data, it stays in
       the original units of the cube (flux × wavelength)
   * - **Area Error**
     - The uncertainty of the area, in the same unit as Area. NaN where the pixel is not a detection
   * - **Amplitude**
     - The height above the baseline, in the **original flux unit** of the cube (for example MJy/sr). The
       application does not convert it to CGS units
   * - **Continuum**
     - The mean of the baseline of the pixel over the fit window, in the flux unit of the cube. A pixel with
       data has a value, also when it has no line
   * - **Center**
     - The wavelength of the fitted line center
   * - **Velocity**
     - The Doppler velocity of the fitted center, in km/s. Zero velocity is the vacuum wavelength of a **rest
       line** that you select (see `The Velocity map`_). A pixel whose center is at the end of the allowed
       range shows the velocity of that limit. **Show Statistics** counts these pixels
   * - **Sigma**
     - The Gaussian σ, in the unit of the spectral axis
   * - **FWHM**
     - :math:`2.355\,\sigma`
   * - **chi2 (fit quality)**
     - The reduced χ², with the measured noise. It is for information only. It does not change which pixels
       are detections
   * - **Fit Status**
     - One value for each pixel: 0 = no data, 1 = upper limit, 2 = detection. See the table below
   * - **Success Mask**
     - A map with 1 for each detection and 0 for each other pixel
   * - **Residuals**
     - The data minus the fitted model. For display only. See the export note below

The pictures below show the maps of the H2 S(5) line in a MIRI cube.

.. list-table::
   :widths: 50 50

   * - .. figure:: ../_static/gaussian_map_area_error.png
          :alt: The Area Error map

          **Area Error**
     - .. figure:: ../_static/gaussian_map_amplitude.png
          :alt: The Amplitude map in MJy/sr

          **Amplitude**
   * - .. figure:: ../_static/gaussian_map_continuum.png
          :alt: The Continuum map

          **Continuum**
     - .. figure:: ../_static/gaussian_map_center.png
          :alt: The Center map

          **Center**
   * - .. figure:: ../_static/gaussian_map_sigma.png
          :alt: The Sigma map

          **Sigma**
     - .. figure:: ../_static/gaussian_map_fwhm.png
          :alt: The FWHM map

          **FWHM**
   * - .. figure:: ../_static/gaussian_map_chi2_log.png
          :alt: The chi2 map with a Log scale

          **chi2 (fit quality)**, with a Log scale
     - .. figure:: ../_static/gaussian_map_fit_status.png
          :alt: The Fit Status map with its three values

          **Fit Status**
   * - .. figure:: ../_static/gaussian_map_success.png
          :alt: The Success Mask map

          **Success Mask**
     - .. figure:: ../_static/gaussian_map_residuals.png
          :alt: One wavelength slice of the residuals

          **Residuals**

The Velocity map
----------------

When you select **Velocity** in the list, the window asks for the molecule or atom of the line in the fit
window. A table then shows the lines of that species from HITRAN and the LST catalog. Select the line that
the peak shows. If you cancel, the application does not make the Velocity map, and the window gives the
reason.

- **Change rest line...** selects a different line, and the application draws the map again
- **Systemic velocity [km/s]** moves the zero of the Velocity map by that velocity. Type a value and click
  **Apply**. The other maps and the color scale do not change. The title and the statistics give the velocity,
  and the exported FITS file has it in the ``VSYS`` keyword
- **Load line list file...** in the table adds your own lines from a CSV, ``.par``, or ``.lst`` file. Unzip a
  HITEMP file before you load it
- The LST catalog starts at 0.70 µm, and HITRAN has no atomic lines. Thus for a MUSE line such as H-alpha, you
  must load a file
- MUSE cubes use air wavelengths, so the application first converts the rest line to air
- A cube whose header gives no ``AWAV`` or ``WAVE`` axis type has no Velocity map
- A map from a shifted spectrum has no Velocity map. Remove the shift and fit again

.. figure:: ../_static/gaussian_map_velocity.png
   :alt: The Velocity map of the H2 S(5) line
   :width: 80%

   The Velocity map of the H2 S(5) line.

.. figure:: ../_static/gaussian_map_velocity_systemic.png
   :alt: The Velocity map relative to a systemic velocity of -20 km/s
   :width: 80%

   The same map with a systemic velocity of -20 km/s.

.. figure:: ../_static/gaussian_map_velocity_systemic_scaled.png
   :alt: The same velocity map with a color range from 20 to 60 km/s
   :width: 80%

   The same map with a color range from 20 to 60 km/s, set with **Scale…**.

Where every pixel goes
----------------------

Each pixel has exactly one of three states. The **Fit Status** map shows the state of each pixel, and **Show
Statistics** counts them:

.. list-table::
   :header-rows: 1
   :widths: 22 12 66

   * - State
     - Status
     - Stored values
   * - **Detection**
     - 2
     - The pixel passed the 3σ test (see :ref:`the detection note <detection-caveat>`). All parameters have
       values
   * - **Upper limit**
     - 1
     - ``area`` has an upper limit. The amplitude, center, sigma, FWHM, and :math:`\chi^2_\mathrm{red}` are
       **NaN**
   * - **No data**
     - 0
     - The whole spectrum is NaN (outside the field of view). All values are NaN, and the pixel is in neither
       mask

The three counts add up to the number of pixels. If only few pixels are detections, the noise can be too high
for this line.

Upper limits
------------

For a pixel that does not pass the detection threshold, the area is **not** NaN. It is an upper limit at the
detection threshold. The ``is_upper_limit`` mask marks the pixel.

Inspecting Individual Pixels
=============================

When **Pixel Select: ON** is set (the default), click a pixel on the map to open the fit of that pixel. Set
**Pixel Select** to OFF to zoom or pan the map.

For a cube in MJy/sr, the spectrum of this window is in Jy and the maps stay in MJy/sr. Thus its **Amplitude**
is the value of the Amplitude map times the solid angle of one pixel times 1e6. The Flux Map and the
rotational diagram windows also show their spectra in Jy.

.. figure:: ../_static/gaussian_map_pixel.png
   :alt: The fit of pixel (16, 12), with the data, the baseline, and the fitted Gaussian
   :width: 80%

   The plot of pixel (16, 12): the data (black), the straight baseline (orange), the fitted Gaussian (red),
   and the fit window (grey). The window also shows the parameters that the map has for the pixel.

.. note::

   This window does not fit again. It draws the values that the map has for the pixel, so it always agrees with
   the map.

Exporting Maps as FITS
======================

Select a map in the list, then click **Export as FITS**. The application writes each map as a FITS file with
one slice. You can open it in the 2D viewer (:doc:`2d_viewer`) or in other tools.

The header of each file records the fit:

- ``LAMMIN`` and ``LAMMAX``: the fit window
- ``LINEWAVE``: the line wavelength
- ``NSUCC`` and ``NTOTAL``: the number of detections and the number of pixels
- ``PARAM``: the map in the file
- ``BUNIT``: the unit that the color bar shows

.. note::

   **Residuals export as a 3D cube, not a 2D map.** If you select **Residuals** and click **Export as FITS**,
   the application writes the full cube of normalized residuals. Its shape is ``(n_wave, n_y, n_x)`` over the
   fit window, with ``BUNIT = 'Normalized residuals'``. The window shows only the middle wavelength slice.

Using the API
=============

The code on this page comes from the notebook ``notebooks/api_tutorial.ipynb``, which runs on the sample data
in ``docs_data/``. The page :doc:`api_tutorial` explains the first lines that every example needs. The
examples of this page continue each other, so a name such as ``cube`` or ``maps`` is the result of an earlier
example.

**Fitting the cube**

``fit_gaussian_map`` makes the Gaussian map. It continues the one-line fit of :doc:`gaussian_fitting_1d`.
The map takes the fit window and the noise region from the markers of that fit. The GUI takes them from
Fit Left, Fit Right, Noise Left, and Noise Right. A map needs a noise region. You can also give the four
numbers ``lam_min``, ``lam_max``, ``noise_min``, and ``noise_max`` instead of a fit. The example takes about
one minute.

Two arguments copy the state of the window:

- ``lines``: the loaded lines. Each fit then starts at the line nearest to the middle of the fit window, as
  it does in the window after **Fetch HITRAN** or **Import Lines**
- ``region_mask``: the map of a **Left Region** or **Right Region** tab. The maps are empty outside the mask

.. literalinclude:: ../_snippets/fit_gaussian_map.py
   :language: python

.. literalinclude:: ../_snippets/fit_gaussian_map.out.txt
   :language: text
   :caption: Output

A pixel is a detection if its fit converged and its amplitude is at least 3σ above the noise. Each other
pixel has an upper limit or no data.

**Returned keys**

The result is a dict of 2D arrays with the shape of the cube image, and some other values:

- The main arrays are ``amplitude``, ``continuum``, ``center``, ``sigma``, ``fwhm``, ``area``,
  ``chi2``, ``is_detection``, and ``is_upper_limit``
- ``chi2`` is the **chi2 (fit quality)** map: the reduced χ² of each pixel
- ``is_detection`` is the **Success Mask** map
- ``continuum`` is the mean of the subtracted baseline over the fit window
- ``fit_window`` and ``noise_window`` are the ranges of the fit
- ``wave_shift_factor`` is the Doppler shift factor of the cube at the time of the fit

.. note::

   The application converts ``area`` to erg/s/cm² when the header has the pixel scale. It does not convert
   ``amplitude``, which stays in the original flux unit of the cube.

**Plots**

``plot`` draws each map of the **Parameter** list of the window. ``scale`` is the **Scale** tool, and the
example uses Log for the area. A name that is not a map, with ``pixel=(x, y)``, draws the fit of one pixel.

.. literalinclude:: ../_snippets/gaussian_map_plot.py
   :language: python

.. literalinclude:: ../_snippets/gaussian_map_pixel.py
   :language: python

**The velocity map**

``create_velocity_map`` makes the **Velocity** map. The rest wavelength is the line that sets zero velocity.
``find_rest_lines`` lists the lines of a molecule that you can use. ``systemic_velocity`` moves the whole map
by a velocity in km/s. A map from a cube with a Doppler shift has no velocity map.

.. literalinclude:: ../_snippets/velocity_map.py
   :language: python

**Statistics and pixel windows**

``map_statistics`` gives the text of the **Show Statistics** window. ``pixel_report`` gives the text of the
window that opens when you click a pixel.

.. literalinclude:: ../_snippets/gaussian_map_stats.py
   :language: python

.. literalinclude:: ../_snippets/gaussian_map_stats.out.txt
   :language: text
   :caption: Output

**Exporting maps**

``save_gaussian_map`` writes one map, as **Export as FITS** does. ``save_gaussian_maps`` writes several maps
into a folder. ``export_residual_cube`` writes the residual cube. The line wavelength in the header is the
**Peak** of the window. The maps keep it when you make them from a ``fit``. When you make them from numbers, give
``peak_wavelength``.

.. literalinclude:: ../_snippets/gaussian_map_save.py
   :language: python

``save_pixel_fit`` is **Save Fit** of the window of one pixel:

.. literalinclude:: ../_snippets/save_pixel_fit.py
   :language: python

Next Steps
==========

- :doc:`rotational_diagram`: make temperatures from the line fluxes of the pixels, with the upper limits
- :doc:`flux_map`: fit many lines at every pixel, for rovibrational bands of any species
- :doc:`exporting_data`: other ways to export
- :doc:`2d_viewer`: open the exported maps with their sky coordinates
