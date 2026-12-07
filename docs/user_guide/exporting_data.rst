==============
Exporting Data
==============

This page tells you what you can save, and which button writes it.

What You Can Save
=================

.. list-table::
   :header-rows: 1
   :widths: 24 34 14 28

   * - Result
     - Button
     - File
     - Details
   * - Spectrum
     - **Save Spectrum**
     - Text
     - `Spectrum Files`_
   * - Slice
     - **Save** (disk icon) beside the slice
     - FITS
     - :doc:`selecting_regions`
   * - Region
     - **Region** menu, **Save Region...**
     - Text
     - :doc:`selecting_regions`
   * - 1D line fit
     - **Save Fit...**, **Save Parameters...**
     - Text
     - :doc:`gaussian_fitting_1d`
   * - Multi-Gaussian fit
     - **Save Fit...**, **Save Parameters...**
     - Text
     - :doc:`multi_gaussian_fit`
   * - Fit of one pixel of a Gaussian map
     - **Save Fit...** in the pixel window
     - Text
     - :doc:`gaussian_fitting_cube`
   * - Continuum masks
     - **Save Masks**
     - Text
     - :doc:`continuum_subtraction`
   * - Custom continuum points
     - **Save Points**
     - Text
     - :doc:`continuum_subtraction`
   * - Continuum cubes
     - **Save Cubes**
     - Two FITS
     - :doc:`continuum_subtraction`
   * - Gaussian maps
     - **Export as FITS**
     - FITS
     - :doc:`gaussian_fitting_cube`
   * - Flux Map
     - **Export as FITS**
     - FITS
     - `Flux Map Files`_
   * - Line fluxes
     - **Save Fluxes**
     - CSV
     - :doc:`rotational_diagram`
   * - Rotational diagram fit
     - **Save Fit**
     - CSV
     - :doc:`rotational_diagram`
   * - Rotational diagram maps
     - **Save Maps**
     - ZIP (FITS and PNG)
     - :doc:`rotational_diagram`
   * - Image of the 2D viewer
     - **Save FITS**
     - FITS
     - :doc:`2d_viewer`
   * - Contours
     - **Save Contour...**
     - Text or CSV
     - :doc:`2d_viewer`
   * - Convolved maps
     - **Pair Convolution**, **Batch Convolution**
     - FITS, ZIP
     - :doc:`2d_viewer`

Spectrum Files
==============

1. Select the tab (**Full**, **Left Region**, or **Right Region**)
2. Click **Save Spectrum** above the spectrum plot
3. Type a file name

The file starts with header lines about the source file, the tab, the pixels of the sum, the units, the
wavelength shift, and the continuum. Then the columns follow, separated by tabs:

.. code-block:: text

   # IFU Analyzer spectrum file, format 1
   # Source file: jw01282-c1024_t029_miri_ch1-long_s3d.fits
   # Instrument: MIRI
   # Spectrum tab: full
   # Spaxels: sum over all 33 x 39 spaxels
   # Wavelength unit: um
   # Wavelength medium: vacuum
   # Wavelength shift: 0 km/s
   # Wavelength shift factor: 1
   # Flux unit: Jy
   # Continuum: none
   # Plotted: same as Original (no subtraction, no normalization)
   # Columns: wavelength, original, continuum, subtracted, plotted
   6.5304002098e+00    -4.228760e-03    nan    nan    -4.228760e-03
   6.5312002098e+00    -1.396657e-03    nan    nan    -1.396657e-03
   ...

- **continuum** and **subtracted** have values only if the tab has a continuum. Without one, they are ``nan``
- **plotted** is the spectrum as the plot shows it, with the subtraction and the normalization that are on
- A spectrum that you loaded with flux errors also has an error column

**Load Spectrum** reads the file again (:doc:`1d_spectrum`).

Flux Map Files
==============

**Export as FITS** in the Flux Map window writes all the maps to one file. The map that the window shows does
not change the file.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - HDU
     - Content
   * - Primary
     - The flux map of the target lines
   * - ``DETECTION``
     - The number of target lines that each pixel detected
   * - ``CONTAM_FLUX``
     - The flux of the contaminating lines
   * - ``CONTAM_DETECTION``
     - The number of contaminating lines that each pixel detected

Pictures
========

Each plot has a toolbar. Click its **Save** icon to save the plot as a picture, for example PNG or PDF. This
includes the picture of **Batch Superimposition**.

The **Save** (disk icon) button beside a slice is different: it writes the data of the slice as a FITS file.

Using the API
=============

Each export has a function. The code on this page comes from the notebook ``notebooks/api_tutorial.ipynb``,
which runs on the sample data in ``docs_data/``. The page :doc:`api_tutorial` explains the first lines that
every example needs. ``cube``, ``flux``, and ``region`` are the results of the examples of :doc:`loading_data`
and :doc:`selecting_regions`. The files go to the folder that ``out(...)`` gives.

**Spectrum**

``save_spectrum`` is **Save Spectrum**, and ``load_spectrum`` reads the file again:

.. literalinclude:: ../_snippets/save_spectrum.py
   :language: python

A spectrum file can have a column with the flux error, and ``plot`` draws it with ``error_bars=True``. This
example uses a MIRI x1d file of V4046 Sgr, which has the errors of the pipeline:

.. literalinclude:: ../_snippets/spectrum_error.py
   :language: python

**Region**

``save_region`` is **Save Region**, and ``load_region`` is **Import Region**.

.. literalinclude:: ../_snippets/save_region.py
   :language: python

**Slice**

``save_slice`` is the **Save** (disk icon) button beside a slice.

.. literalinclude:: ../_snippets/save_slice.py
   :language: python

**The Other Exports**

The page of each tool has the examples:

.. list-table::
   :header-rows: 1
   :widths: 35 35 30

   * - Button
     - Function
     - Example
   * - **Save Masks**, **Save Points**, **Save Cubes**
     - ``save_continuum_masks``, ``save_continuum_points``, ``save_continuum_cubes``
     - :doc:`continuum_subtraction`
   * - **Export as FITS** (Gaussian maps)
     - ``save_gaussian_map``, ``save_gaussian_maps``, ``export_residual_cube``
     - :doc:`gaussian_fitting_cube`
   * - **Export as FITS** (Flux Map)
     - ``save_flux_map``
     - :doc:`flux_map`
   * - **Save Fit...** (pixel of a Gaussian map)
     - ``save_pixel_fit``
     - :doc:`gaussian_fitting_cube`
   * - **Save Fit...** (one line of Calculate Fluxes)
     - ``save_line_fit``
     - :doc:`rotational_diagram`
   * - **Save Fluxes**, **Save Fit**, **Save Maps**
     - ``save_line_fluxes``, ``save_rotational_fit``, ``save_rotational_diagram_map_fits``, ``save_line_maps``
     - :doc:`rotational_diagram`
   * - **Save FITS**, **Save Contour...**, **Batch Convolution**
     - ``save_image_fits``, ``save_contours``, ``save_convolved_maps``
     - :doc:`2d_viewer`
