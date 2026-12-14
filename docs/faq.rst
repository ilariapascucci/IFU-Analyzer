===
FAQ
===

Getting Started
===============

**I installed IFU Analyzer. Where do I start?**

1. Start the application: ``ifu-analyzer`` after a pip installation, or ``python main.py`` from a copy of the
   repository (:doc:`installation`)
2. Click **Load Cube**, and select your cube or a sample cube in ``docs_data/cubes/``
3. Follow the :doc:`user_guide/index`

**Which data can I use?**

Data from MUSE, MIRI, and NIRSpec:

- 3D cubes in the main window (:doc:`user_guide/loading_data`)
- One spectrum from a text file or a 1D FITS table (:doc:`user_guide/1d_spectrum`)
- 2D images in the 2D viewer (:doc:`user_guide/2d_viewer`)

The RA and Dec tools need complete sky coordinates in the header.

Data and Files
==============

**Where do I find example data?**

The repository has JWST cubes of HH 30 (MIRI and NIRSpec) in ``docs_data/cubes/``, with line lists and saved
results. ``docs_data/README.md`` describes them. A pip installation does not include them: download or clone the
repository.

**How large can a cube be?**

The memory of your computer sets the limit. The application uses memory mapping for a large file. If you get a
memory error, close other applications or use a smaller cube.

**Why does my cube not open?**

The error message gives the reason. Frequent causes:

- The application cannot find the instrument in the header. It reads MUSE, MIRI, and NIRSpec files
- The file holds a 2D image, not a cube. Open it in the 2D viewer
- A header keyword is missing or wrong (:doc:`user_guide/loading_data`)

**Why is the fit of a whole cube slow?**

The application fits each pixel. To make it faster, use a narrower fit window, or fewer lines for a flux map.
The application already uses several processor cores.

Problems
========

**Where is the help for a message or a wrong result?**

- Installation: :doc:`installation`
- A file that does not load: :doc:`user_guide/loading_data` and :doc:`user_guide/1d_spectrum`
- Continuum: :doc:`user_guide/continuum_subtraction`
- Line fits: :doc:`user_guide/gaussian_fitting_1d` and :doc:`user_guide/gaussian_fitting_cube`
- RA and Dec grid, superimposition, and convolution: :doc:`user_guide/2d_viewer`

If this guide does not answer your question, open an issue on the
`GitHub repository <https://github.com/ilariapascucci/IFU-Analyzer/issues>`_. Include the error message and the
steps that cause it.
