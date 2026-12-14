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
     - :doc:`spectrum_display`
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
     - :doc:`flux_map`
   * - Line fluxes
     - **Save Fluxes**
     - CSV
     - :doc:`rotational_diagram`
   * - Rotational diagram fit
     - **Save Fit**
     - Text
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
   * - **Save Spectrum**
     - ``save_spectrum``
     - :doc:`spectrum_display`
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
