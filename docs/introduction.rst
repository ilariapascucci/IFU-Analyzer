============
Introduction
============

What is IFU Analyzer?
=====================

**IFU Analyzer** is an interactive Python application. It shows and analyzes three-dimensional
spectroscopic data cubes from Integral Field Unit (IFU) instruments. It has a graphical interface and a
Python API.

The application reads data from these instruments:

- **MUSE** (Multi Unit Spectroscopic Explorer): VLT optical spectroscopy
- **MIRI** (Mid-Infrared Instrument): JWST mid-infrared spectroscopy
- **NIRSpec** (Near-Infrared Spectrograph): JWST near-infrared spectroscopy

Key Capabilities
================

Interactive Visualization
-------------------------

- **3D data cubes**: Load a 3D FITS cube and move through its wavelengths
- **Two slices**: Compare two wavelengths side by side
- **Live spectra**: The spectrum changes when you select a region or a pixel
- **Color controls**: Linear, logarithmic, and power scales (with an adjustable gamma), an absolute or
  percentile color range, and a choice of colormaps
- **2D images**: A viewer shows two 2D images side by side
- **Spectrum files**: Open one spectrum, with no cube, from a text, CSV, or 1D FITS file (such as a JWST
  x1d file)
- **Selection tools**: Point, rectangle, ellipse, and freehand

Spectral Analysis
-----------------

- **Gaussian line fitting**:

  - Fit one spectrum. The application draws the fit over the data and gives its quality numbers
  - Fit every pixel of a cube. The result is maps of area, amplitude, center, width, and fit quality
  - Make velocity maps from the line centers

- **Multi-Gaussian fitting**: Fit many lines at the same time, with contaminating lines

- **Spectral processing**:

  - Extract the spectrum of a region
  - Subtract the continuum, automatically or from your own points
  - Identify lines with the HITRAN database or your own line lists
  - Apply a Doppler shift

- **Rovibrational flux maps** (any target species):

  - Fit many lines at each pixel, with a shared local continuum
  - Exclude contaminating lines. The detection threshold is fixed at 3σ
  - Make flux and detection maps of the full cube in CGS units

- **Rotational diagrams** (H2 and CO):

  - Fit one or two temperatures, from HITRAN data or your own line fluxes
  - Fit the ortho-to-para ratio (OPR) of H2 with the temperature
  - Use Bayesian censored regression when the data has upper limits
  - Make temperature maps, with a fit at every pixel

- **Python API**: Run the analysis from your own scripts and notebooks

Data Management
---------------

- **Instrument detection**: The application finds the instrument of a MUSE, MIRI, or NIRSpec cube and reads
  its header
- **Large cubes**: The application is designed to work with large data cubes
- **Coordinates and units**: Convert between pixels and RA/Dec, and from the original cube flux units to
  CGS units

Export and Output
-----------------

- **Spectra**: Tab-delimited text files
- **Maps**: FITS files. The application keeps the header data in the exported files
- **Plots**: PNG, JPEG, or PDF files. Use the save icon in the toolbar of a plot

Project Status
==============

IFU Analyzer is in active development. The current version (0.1.0) includes:

- Interactive data visualization
- Gaussian line fitting
- Continuum subtraction
- Flux maps (any target species)
- Rotational diagram temperature fits
- A viewer for two 2D FITS images
- Spectral analysis tools

Future versions will add functions that users and research work need.
