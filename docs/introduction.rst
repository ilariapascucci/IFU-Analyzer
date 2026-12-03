============
Introduction
============

What is IFU Analyzer?
=====================

**IFU Analyzer** is a comprehensive, interactive Python application designed for visualizing and analyzing three-dimensional spectroscopic data cubes from Integral Field Unit (IFU) instruments. It provides an intuitive graphical interface combined with powerful analysis tools.

The application supports data from multiple instruments:

- **MUSE** (Multi Unit Spectroscopic Explorer) - VLT optical spectroscopy
- **MIRI** (Mid-Infrared Instrument) - JWST mid-infrared spectroscopy
- **NIRSpec** (Near-Infrared Spectrograph) - JWST near-infrared spectroscopy

Key Capabilities
================

Interactive Visualization
-------------------------

- **3D Spectral Data Cube Exploration**: Load and navigate through 3D FITS data cubes with wavelength slicing
- **Multiple Wavelength Views**: Explore data across different wavelength ranges interactively
- **Real-time Updates**: Spectra update instantly as you select regions or pixels
- **Advanced Color Controls**: Apply linear, logarithmic, and power-law scaling (with an adjustable gamma), an absolute or percentile color range, and customizable colormaps
- **2D Imaging**: A viewer that shows two 2D images side by side
- **Spectrum Files**: Open one spectrum, with no cube, from a text, CSV, or 1D FITS file (such as a JWST x1d file)
- **Multiple Selection Tools**: Point, rectangular, elliptical, and free-form selection

Spectral Analysis
-----------------

- **Gaussian Line Fitting**:

  - Fit one spectrum, with the fit drawn over the data and its quality numbers
  - Fit every pixel of a cube, with maps of area, amplitude, center, width, and fit quality
  - Velocity maps from the line centers

- **Multi-Gaussian Fitting**: Fit many lines at once, with contaminating lines

- **Spectral Processing**:

  - Region-based spectral extraction
  - Continuum subtraction, automatic or from your own points
  - Spectral line identification with the HITRAN database or your own line lists
  - Doppler shift

- **Rovibrational Flux Mapping** (any target species):

  - Simultaneous multi-line Gaussian fitting per pixel, with shared local continuum
  - Contaminating-line exclusion and a fixed 3σ detection threshold
  - Full-cube flux and detection maps in CGS units

- **Rotational Diagram Fitting** (H2 and CO):

  - 1- and 2-temperature excitation fits from HITRAN or user-supplied line fluxes
  - Ortho-to-para ratio (OPR) fitting alongside temperature, for H2
  - Bayesian censored regression for datasets containing upper limits
  - Temperature maps, with a fit at every pixel

- **Python API**: Run the analysis from your own scripts and notebooks

Data Management
---------------

- **Instrument-Aware FITS Support**: Automatic instrument detection and header handling for MUSE, MIRI, and NIRSpec cubes
- **Memory-Efficient Processing**: Handle large data cubes efficiently
- **Coordinate and Unit Conversion**: Conversion between pixel and RA/DEC coordinates, and from native cube flux units to CGS

Export & Output
---------------

- **Spectra Export**: Save displayed spectra as tab-delimited text files
- **Automatic Metadata**: Instrument detection and header preservation during export
- **Multiple Output Formats**: Spectra as text files, maps as FITS files, and plots as PNG, JPEG, or PDF
  (the save icon in the toolbar of a plot)

Project Status
==============

IFU Analyzer is actively developed. The current version (0.1.0) includes all core functionality for:

- Interactive data visualization
- Gaussian line fitting
- Continuum subtraction
- Flux extraction (any target species)
- Rotational diagram temperature fitting
- 2D FITS dual image viewer
- Spectral analysis tools

Future versions will expand functionality based on user feedback and research requirements.
