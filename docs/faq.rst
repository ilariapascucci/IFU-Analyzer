===
FAQ
===

Frequently Asked Questions about IFU Analyzer.

Getting Started
===============

**Q: I just installed IFU Analyzer. Where do I start?**

A: Follow these steps:

1. See :doc:`installation` for setup
2. Use the sample cubes in ``docs_data/cubes/`` (or your own FITS cube)
3. Launch the application: ``ifu-analyzer`` after a pip installation, or ``python main.py`` from a copy of
   the repository
4. Click **Open FITS** to load your first data cube
5. Explore the interface and refer to :doc:`user_guide/index` for tutorials

**Q: What FITS data can I use?**

A: MUSE, MIRI, and NIRSpec data:

- 3D cubes in the main window, with wavelength keywords in the header
- 2D images in the 2D viewer
- A valid sky coordinate system for the RA and Dec tools

Data & Files
============

**Q: Where do I find example data?**

A: The repository includes JWST cubes of HH 30 (MIRI and NIRSpec) in ``docs_data/cubes/``, with line lists
and saved results. ``docs_data/README.md`` describes them. A pip installation does not include them: clone
the repository or download it to get them. For other targets, use your own data or public archive data.

**Q: How large can cubes be?**

A: Practically limited by your computer's RAM.

**Q: I get an error opening a file. What's wrong?**

A: Try:

1. Verify file is valid FITS
2. Check FITS header is valid

**Q: Why is cube fitting so slow?**

A: Large cubes are slow because:

- Many pixels to process
- Complex fitting at each pixel
- Solution: Use a narrower fit window, or fewer lines for a flux map. The program already uses several
  cores

Still Cannot Find Answer?
===========================

1. Check the FAQ section or documentation guides
2. Check related user guide sections
3. Try online documentation
4. File an issue on project repository
5. Contact development team
