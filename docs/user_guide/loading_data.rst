============
Loading Data
============

IFU Analyzer works with three kinds of data in FITS (Flexible Image Data System) files: 3D data cubes, 1D
spectra, and 2D images. It also reads column files (text or CSV) for spectra and for line lists. A spectrum
from a column file does not have all the tools of a cube (see *1D Spectra*).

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
     - **Import Lines** in the main window, or **Import from CSV** (CSV only) in the rotational diagram window
   * - Flux map
     - FITS
     - **Load Maps** in the rotational diagram window

Supported Instruments
=====================

IFU Analyzer finds the instrument of data from:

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

A MIRI or NIRSpec cube must have the ``CUNIT3`` keyword in its header. Without it, the wavelength unit is not
known. A cube with no ``BUNIT`` keyword loads, but its values have no unit, and the application does not compute
fluxes in CGS units. A cube does not load if all its values are NaN, or if its ``NAXIS3`` keyword does not
agree with the data.

The RA and Dec grid and the RA and Dec of the cursor need complete sky coordinates in the header. If a keyword
is missing, a message names it, and the slices show in pixels. The application never fills a missing keyword
with a default value.

If the application cannot load the file, a message gives the reason, and the window does not change. The
main window does not load a 1D spectrum or a 2D image. For a 1D spectrum, the message tells you to use
**Load Spectrum**. For a 2D image, the message tells you to use the 2D viewer.

1D Spectra
==========

Click **Load Spectrum** to work on one spectrum from a text file (txt or csv) or a 1D FITS table, for example
a JWST x1d file. See :doc:`1d_spectrum`.

2D Images
=========

Intensity, moment, and parameter maps open in the 2D viewer:

1. Click **2D** in the top bar of the main window
2. Click **Load 2D FITS (Left)** or **Load 2D FITS (Right)**

If a file has more than one HDU, the viewer shows the first 2D image. Click **Header** to select a different
one. See :doc:`2d_viewer`.

Line Lists and Flux Maps
========================

In the main window, use the **Lines & Fit** group (:doc:`multi_gaussian_fit`):

- **Import Lines**: a CSV file with the columns ``wavelength`` and ``species``, a HITRAN-format ``.par``
  file, or an LST ``.lst`` file
- **Contam. Lines**: a CSV file of contaminating lines, with the columns ``species`` and ``wavelength``

In the rotational diagram window, which the **Rotational Diagram** button opens
(:doc:`rotational_diagram`):

- **Import from CSV**: a CSV file with the columns ``species`` and ``wavelength`` (µm). The columns for the
  flux, the flux error, and ``upper_limit`` are optional
- **Load Cubes**: the cubes from which you measure the line fluxes
- **Load Maps**: flux maps that you already have, for example from a different tool

Replacing a File or Opening a New Window
========================================

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Action
     - If the window already shows data
   * - **Load Cube**
     - The new cube replaces the data. The application clears the regions, fits, and settings of the old data
   * - **Load Spectrum**
     - The spectrum opens in a new window. The first window does not change
   * - **Load 2D FITS (Left)** or **(Right)**
     - The new image replaces the image on that side

To load a second cube and keep the first cube, click the **New window** icon in the top bar. Then click
**Load Cube** in the new window. Each click on **2D** opens one more 2D viewer.

A new cube starts as a new start. The fits, markers, continuum, Doppler shifts, regions, line lists, cached
maps, **Normalize**, and the colormap and scale of the slices go back to their defaults. The 2D viewer and the
rotational diagram window stay open, because they do not use this cube.

Each open and save window starts in the folder of the last file that you opened or saved, also after you close
the application. The save button of a plot toolbar starts in the same folder, but does not change it.

Next Steps
==========

After you load your data:

1. Read :doc:`visualization`
2. Read :doc:`selecting_regions`
3. Do a fit: :doc:`gaussian_fitting_1d`


Using the API
=============

You can load FITS data in Python scripts or Jupyter notebooks. The code on this page comes from the notebook
``notebooks/api_tutorial.ipynb``, which runs on the sample data in ``docs_data/``. The page
:doc:`api_tutorial` explains the first lines that every example needs.

**Basic Data Loading**

``load_cube`` is **Load Cube**. It finds the instrument from the header. It reads the wavelengths and the
spectrum of the whole cube.

.. literalinclude:: ../_snippets/load_cube.py
   :language: python

.. literalinclude:: ../_snippets/load_cube.out.txt
   :language: text
   :caption: Output

**Cube Properties**

The object from ``load_cube`` has the data and the metadata of the file:

- ``cube.wavelength``: the wavelengths, with their unit
- ``cube.spectrum``: the spectrum of the whole cube. It is the sum of all spatial pixels, as a flux in Jy
- ``cube.cube``: the 3D cube, with the shape (wavelength, y, x)
- ``cube.header``, ``cube.wcs``, ``cube.instrument``, and ``cube.filename``: the metadata

.. literalinclude:: ../_snippets/cube_properties.py
   :language: python

.. literalinclude:: ../_snippets/cube_properties.out.txt
   :language: text
   :caption: Output

**Loading a Spectrum File**

``load_spectrum`` is **Load Spectrum**. It reads a spectrum from a text or CSV file, or from a 1D FITS table,
such as a JWST x1d file. The page :doc:`spectrum_display` shows how to write and read a spectrum file.
