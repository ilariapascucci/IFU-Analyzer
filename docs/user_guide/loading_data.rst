============
Loading Data
============

IFU Analyzer works with FITS (Flexible Image Data System) files containing spectral data cubes or 2D images. This section explains how to load and prepare your data for analysis.

Supported Instruments
=====================

IFU Analyzer automatically detects and handles data from:

- **MUSE** (Multi Unit Spectroscopic Explorer): VLT optical spectroscopy
- **MIRI** (Mid-Infrared Instrument): JWST mid-infrared
- **NIRSpec** (Near-Infrared Spectrograph): JWST near-infrared

Supported File Formats
======================

The application accepts:

- **3D FITS Cubes**: Standard (RA, Dec, λ) format, in the main window
- **2D FITS Images**: intensity, moment, and parameter maps, in the :doc:`2D viewer <2d_viewer>`.
  The main window refuses them with a message
- **Spectrum files**: a text file or a 1D FITS table, with **Open Spectrum** (below)
- **Multiple HDUs**: Extensions within FITS files

A MIRI or NIRSpec cube needs the ``CUNIT3`` keyword in its header, because without it the
wavelength unit is not known. A cube with no ``BUNIT`` loads, but its values have no unit.

Opening a FITS File
===================

**Via the GUI:**

1. Click **Open Cube**
2. Navigate to your file location
3. Select your FITS file
4. The file loads and displays:

   - Intensity map at the first wavelength
   - 1D spectrum
   - Header information

If the file cannot be loaded, a message says why, and the window stays as it was. A 1D spectrum is refused
with a message to use **Open Spectrum**.

File Information & Headers
==========================

After loading, inspect your file information:

- **Header** to see:
  
  - Data dimensions (RA pixels, Dec pixels, wavelength points)
  - Instrument name
  - Observation date
  - Other FITS header information

Multiple File Management
========================

**Loading Multiple Files:**

1. Click **Open Cube** button (first file)
2. Click the **New window** icon in the top bar, then **Open Cube** in the new window (second file)

Loading a Spectrum Without a Cube
=================================

Click **Open Spectrum** to work on one spectrum from a text file (txt or csv) or a 1D FITS table,
for example a JWST x1d file. The file has a wavelength column, a flux column, and an optional flux
error column. If the window already shows a cube or a spectrum, the new spectrum opens in a new window,
and the first window stays as it is.

- A file that gives its units and column names loads straight away. A JWST x1d file does: it loads
  with the ``FLUX`` column in Jy. To use ``SURF_BRIGHT`` (MJy/sr), give ``y_column="SURF_BRIGHT"``
  to ``load_spectrum`` in a script
- For a file that does not give them all, a window asks which column is which, and what the units are
- The window also opens for a file that **Save Spectrum** wrote, so that you can choose the column,
  for example ``subtracted``. It starts on ``original``

The window then shows that one spectrum, with no slices. The continuum, Gaussian,
Multi-Gaussian, Doppler shift, line list, and save tools work on it. The tools that need a cube
(Gaussian map, Flux Map, Pixel-by-Pixel continuum, regions) are off. To open a cube in a window that
shows a spectrum, click **Open Cube**.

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

``load_cube`` is **Open Cube**. It finds the instrument from the header, and reads the wavelengths and the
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
file. It is **Open Spectrum**. The page :doc:`exporting_data` shows how to write and read a spectrum file.
