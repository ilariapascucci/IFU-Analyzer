==============
Exporting Data
==============

Save your analysis results in various formats for further processing and publication.

Export Options Overview
=======================

IFU Analyzer provides several export capabilities:

============================== ==================== ================================================
What to Export                 Format               Purpose
============================== ==================== ================================================
**Spectrum**                   Text (.txt, .csv)    Further analysis
**Slice**                      FITS                 One slice, only the region if one is drawn
**Region**                     Text                 The sky coordinates of a region, for reuse on
                                                    another cube (:doc:`selecting_regions`)
**Fits**                       Text                 A Gaussian or Multi-Gaussian fit, to read or
                                                    load again
**Continuum cubes**            FITS                 The continuum and the continuum-subtracted cube
**Gaussian Fit Maps**          FITS                 Imaging analysis tools
**Flux Map**                   FITS                 The flux map and the detection map
**Rotational diagram**         CSV, FITS and PNG    Line fluxes, and the temperature maps
**2D viewer images**           FITS, text, ZIP      Rotated images, contours, and matched images
**Visualization**              PNG, JPEG, PDF       Slices and other 2D data
============================== ==================== ================================================

Exporting Spectra
=================

**Text Format**

Export the displayed spectrum as tab-delimited text:

1. Select the tab (Full, Left Region, or Right Region) that you want to save
2. Click **Save Spectrum**, in the control row above the spectrum plot
3. Specify a filename with a .txt or .csv extension
4. The file starts with header lines that give the source file, the instrument, the tab, the
   spaxels of the sum, the units, the wavelength shift and the continuum. Then the
   tab-separated columns follow:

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

The **continuum** and **subtracted** columns hold values only after you fit a continuum for
that tab (:doc:`continuum_subtraction`). Without a continuum, they are NaN. The **plotted** column
is the spectrum as the plot shows it, with the subtraction and the normalization that are on.
A spectrum that was loaded with flux errors also has an error column. **Load Spectrum** reads the
file back (:doc:`loading_data`).

Exporting Slices and Regions
============================

Each slice has its own buttons in its side column.

- **Save** (the disk icon): the current slice as a standalone 2D FITS file. If a region or pixel
  is selected on that slice, everything outside it is set to NaN
- **Region** menu, **Save Region...** and **Import Region...**: a region as RA/Dec sky coordinates
  in a text file, and the way back (:doc:`selecting_regions`)

Exporting Fits
==============

**Save Fit...** and **Save Parameters...** in the fit results windows write a Gaussian or
Multi-Gaussian fit to text files. **Load Fit** and **Load Fits** show a saved fit again
(:doc:`gaussian_fitting_1d`, :doc:`flux_extraction`).

Exporting Continuum Cubes
=========================

The **Pixel-by-Pixel** window of the **Continuum Fit** group writes two FITS cubes:
``<name>_continuum.fits`` and ``<name>_contsub.fits``
(:doc:`continuum_subtraction`).

Exporting Gaussian Fit Maps
============================

**Export Gaussian Fitting Results**

Save maps created from pixel-by-pixel cube fitting:

1. In the "Gaussian Parameter Maps" window, select the map in the **Parameter** dropdown
2. Click **Save as FITS File**
3. Specify filename

Each map is a single-slice FITS file. The **Residuals** map is saved as a 3D cube
(:doc:`gaussian_fitting_cube`).

Exporting Flux Maps and Rotational Diagrams
===========================================

- **Flux Map:** in the results window, click **Export as FITS** to save the map that is
  displayed (:doc:`flux_extraction`).
- **Rotational diagram:** **Save Fluxes** writes the line table as a CSV file, and
  **Import from CSV** reads it back. **Save Maps** writes the maps as FITS and PNG files in one
  ZIP file (:doc:`rotational_diagram`).

Exporting from the 2D Viewer
============================

- **Save FITS** (on each panel): the image, with its updated WCS header, for example after a rotation
- **Save Contour...** in the contour menu of a panel: the contours as a text or CSV file
- **Pair Convolution** and **Batch Convolution**: the matched images as a FITS file, or as one ZIP
  file for a batch (:doc:`2d_viewer`)

**Image Export Formats**

Export intensity map as image:

1. Display desired map/wavelength
2. Click on the **Save** icon under every visualization

Using the API
=============

Every export above has a function with the name of its button. The code on this page comes from the notebook
``notebooks/api_tutorial.ipynb``, which runs on the sample data in ``docs_data/``. The page
:doc:`api_tutorial` explains the first lines that every example needs. ``cube``, ``flux`` and ``region`` are
the results of the examples of :doc:`loading_data` and :doc:`selecting_regions`. The files go to the folder
that ``out(...)`` gives.

**Spectrum**

``save_spectrum`` is **Save Spectrum**. It writes the kind of file that the example above shows, and
``load_spectrum`` reads it back. A spectrum file can have a column with the flux error, and ``plot`` draws it
with ``error_bars=True``, as the **Error bars** check box does.

.. literalinclude:: ../_snippets/save_spectrum.py
   :language: python

.. literalinclude:: ../_snippets/spectrum_error.py
   :language: python

**Region**

``save_region`` is **Save Region**, and ``load_region`` is **Import Region**.

.. literalinclude:: ../_snippets/save_region.py
   :language: python

**The other exports**

Each of these has its example on the page of its tool:

.. list-table::
   :header-rows: 1
   :widths: 35 35 30

   * - Button
     - Function
     - Example
   * - **Save Cubes** (Pixel-by-Pixel)
     - ``save_continuum_cubes``
     - :doc:`continuum_subtraction`
   * - **Save as FITS File** (Gaussian maps)
     - ``save_gaussian_map``, ``save_gaussian_maps``, ``export_residual_cube``
     - :doc:`gaussian_fitting_cube`
   * - **Export as FITS** (Flux Map)
     - ``save_flux_map``
     - :doc:`flux_extraction`
   * - **Save Fluxes**, **Save Fit**, **Save Maps**
     - ``save_line_fluxes``, ``save_rotational_fit``, ``save_rotational_diagram_map_fits``, ``save_line_maps``
     - :doc:`rotational_diagram`
   * - **Save FITS**, **Save Contour...**, **Batch Convolution**
     - ``save_image_fits``, ``save_contours``, ``save_convolved_maps``
     - :doc:`2d_viewer`
