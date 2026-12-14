==========
1D Spectra
==========

You can work on one spectrum from a file, with no cube.

Loading a Spectrum
==================

Click **Load Spectrum** in the top bar and select a file. The file is a text file (txt or csv) or a 1D FITS
table, for example a JWST x1d file. It has a wavelength column, a flux column, and an optional flux error
column. If the window already shows data, the spectrum opens in a new window.

- If a file gives its units and column names, it loads immediately. A JWST x1d file does this. It loads with
  the ``FLUX`` column in Jy. To use ``SURF_BRIGHT`` (MJy/sr), give ``y_column="SURF_BRIGHT"`` to
  ``load_spectrum`` in a script
- If a file does not give all of these, a window asks you which column is which, and what the units are. Give
  the instrument (and the NIRSpec grating) there if you want to use **Multi-Gauss**
- The window also opens for a file from **Save Spectrum**. Then you can select the column, for example
  ``subtracted``. The first selection is ``original``

The application removes rows with no number, and rows that the ``DQ`` column marks as DO_NOT_USE. It sorts rows
that are out of order. A message tells you.

**Load Spectrum** does not accept a FITS file that holds a cube or an image. It reads only the spectrum of a
file from **Save Fit**, and a message says which button loads the fit.

With a file from **Save Spectrum**:

- ``original``: the masked ranges of the automatic continuum come back on the plot. The fitted continuum does
  not load, so click **Fit Continuum** again
- ``subtracted``: this column is empty if the file has no continuum, and a message says so

What You Can Do
===============

The window shows only the spectrum, with no slices. These tools work as they do for a cube:

- :doc:`spectrum_display`: **Normalize**, the Doppler shift, and **Save Spectrum**
- :doc:`continuum_subtraction`: the automatic and custom continuum
- :doc:`gaussian_fitting_1d`: the 1D fit
- :doc:`multi_gaussian_fit`: line lists and **Multi-Gauss**

The tools that need a cube are off: the Gaussian map, Flux Map, Pixel-by-Pixel continuum, and regions.

If the file has a flux error column, the **Error bars** box shows. It draws the error of each point. No fit
uses the error as a weight. **Header** shows the comment lines of a text file, or the header of a FITS file.

.. figure:: ../_static/load_spectrum_overview.png
   :alt: The main window with one spectrum and no slices, with the Error bars box set
   :width: 100%

   A MIRI x1d file of V4046 Sgr, with **Error bars** on.

For a script, ``load_spectrum`` is **Load Spectrum**. The page :doc:`spectrum_display` has examples that write and
read a spectrum file.
