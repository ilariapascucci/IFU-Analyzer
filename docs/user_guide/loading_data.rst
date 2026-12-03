============
Loading Data
============

IFU Analyzer works with three kinds of data: 3D data cubes, 1D spectra, and 2D images, in FITS
(Flexible Image Data System) files. It also reads column files (text or CSV) for spectra and for line
lists. A spectrum from a column file does not have all the tools of a cube (see *1D Spectra*).

.. list-table::
   :header-rows: 1
   :widths: 20 30 50

   * - What you have
     - File
     - How to load it
   * - 3D data cube
     - FITS
     - **Load Cube** in the main window
   * - 1D spectrum
     - Text, CSV, or 1D FITS table
     - **Load Spectrum** in the main window
   * - 2D image
     - FITS
     - **2D** in the main window, then **Load 2D FITS (Left)** or **(Right)**
   * - Line list
     - CSV, ``.par``, or ``.lst``
     - **Import Lines** in the main window, or **Import from CSV** (CSV only) in the
       rotational diagram window
   * - Flux map
     - FITS
     - **Load Maps** in the rotational diagram window

Supported Instruments
=====================

IFU Analyzer automatically detects and handles data from:

- **MUSE** (Multi Unit Spectroscopic Explorer): VLT optical spectroscopy
- **MIRI** (Mid-Infrared Instrument): JWST mid-infrared
- **NIRSpec** (Near-Infrared Spectrograph): JWST near-infrared

3D Data Cubes
=============

Click **Load Cube** and select your FITS file. The window shows:

- The intensity maps at the first wavelength
- The spectrum of the whole cube
- The instrument and the file name

Click **Header** to see the FITS header, for example the data dimensions and the observation date.

A MIRI or NIRSpec cube needs the ``CUNIT3`` keyword in its header, because without it the
wavelength unit is not known. A cube with no ``BUNIT`` loads, but its values have no unit.

If the file cannot be loaded, a message says why, and the window stays as it was. The window refuses a
1D spectrum with a message to use **Load Spectrum**, and a 2D image with a message to use the 2D viewer.

1D Spectra
==========

Click **Load Spectrum** to work on one spectrum from a text file (txt or csv) or a 1D FITS table,
for example a JWST x1d file. The file has a wavelength column, a flux column, and an optional flux
error column.

- A file that gives its units and column names loads straight away. A JWST x1d file does: it loads
  with the ``FLUX`` column in Jy. To use ``SURF_BRIGHT`` (MJy/sr), give ``y_column="SURF_BRIGHT"``
  to ``load_spectrum`` in a script
- For a file that does not give them all, a window asks which column is which, and what the units are
- The window also opens for a file that **Save Spectrum** wrote, so that you can choose the column,
  for example ``subtracted``. It starts on ``original``

The window then shows that one spectrum, with no slices. The continuum, Gaussian,
Multi-Gaussian, Doppler shift, line list, and save tools work on it. The tools that need a cube
(Gaussian map, Flux Map, Pixel-by-Pixel continuum, regions) are off.

2D Images
=========

Intensity, moment, and parameter maps open in the 2D viewer. Click **2D** in the top bar of the main
window. Then click **Load 2D FITS (Left)** or **Load 2D FITS (Right)**. A file with more than one HDU
shows its first 2D image, and **Header** lets you choose another one. See :doc:`2d_viewer`.

Line Lists and Flux Maps
========================

In the main window, in the **Lines & Fit** group (:doc:`flux_extraction`):

- **Import Lines**: a CSV file with the columns ``wavelength`` and ``species``, a HITRAN-format
  ``.par`` file, or an LST ``.lst`` file
- **Contam. Lines**: a CSV file of contaminating lines, with the columns ``species`` and ``wavelength``

In the rotational diagram window, which the **Rotational Diagram** button opens
(:doc:`rotational_diagram`):

- **Import from CSV**: a CSV file with the columns ``species`` and ``wavelength`` (µm). The columns for
  the flux, the flux error, and ``upper_limit`` are optional
- **Load Cubes**: the cubes to measure the line fluxes from
- **Load Maps**: flux maps that you already have, for example from another tool

Replacing a File or Opening a New Window
========================================

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Action
     - If the window already shows data
   * - **Load Cube**
     - The new cube replaces the data. The regions, fits, and settings of the old data are cleared
   * - **Load Spectrum**
     - The spectrum opens in a new window, and the first window stays as it is
   * - **Load 2D FITS (Left)** or **(Right)**
     - The new image replaces the image on that side

To load a second cube and keep the first one, click the **New window** icon in the top bar, then
**Load Cube** in the new window. Each click on **2D** opens another 2D viewer.

Next Steps
==========

After loading your data:

1. Explore :doc:`visualization` options
2. Learn :doc:`selecting_regions` techniques
3. Perform :doc:`gaussian_fitting_1d`


Using the API
=============

Load and access FITS data programmatically in Python scripts or Jupyter notebooks. The code on this
page comes from the notebook ``notebooks/api_tutorial.ipynb``, which runs on the sample data in
``docs_data/``. The page :doc:`api_tutorial` explains the first lines that every example needs.

**Basic Data Loading**

``load_cube`` is **Load Cube**. It finds the instrument from the header, and reads the wavelengths and the
spectrum of the whole cube.

.. literalinclude:: ../_snippets/load_cube.py
   :language: python

.. literalinclude:: ../_snippets/load_cube.out.txt
   :language: text
   :caption: Output

**Cube Properties**

The object that ``load_cube`` gives has the data and the metadata of the file:

- ``cube.wavelength``: the wavelengths, with their unit
- ``cube.spectrum``: the spectrum of the whole cube, the sum of all spatial pixels, as a flux in Jy
- ``cube.cube``: the 3D cube, with the shape (wavelength, y, x)
- ``cube.header``, ``cube.wcs``, ``cube.instrument`` and ``cube.filename``: the metadata

.. literalinclude:: ../_snippets/cube_properties.py
   :language: python

.. literalinclude:: ../_snippets/cube_properties.out.txt
   :language: text
   :caption: Output

**Loading a Spectrum File**

``load_spectrum`` reads a spectrum from a text or CSV file, or from a 1D FITS table, such as a JWST x1d
file. It is **Load Spectrum**. The page :doc:`exporting_data` shows how to write and read a spectrum file.
