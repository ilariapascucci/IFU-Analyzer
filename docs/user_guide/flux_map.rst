========
Flux Map
========

Fit your lines at every spatial pixel of the cube and make maps of the integrated line flux. The Flux Map fits
**emission** lines, and works on MIRI and NIRSpec cubes.

First load your lines and, if necessary, the contaminating lines (see :doc:`multi_gaussian_fit`). The map
uses the lines that are checked in **Show Lines**, of any species.

Running the Flux Map
====================

1. In the **Lines & Fit** group, set **λ min** and **λ max** (in µm). The map uses only the checked lines in
   this range
2. Click **Flux Map**. If there is a problem with the range or the lines, a message tells you what to change,
   for example "No Lines Selected"
3. A question about the continuum opens. The application subtracts a continuum at every pixel. Click **No** to
   use the default settings, or **Yes** to set your own. **Cancel** stops
4. A preview shows the spectrum of the brightest pixel in your range, and the lines that the map will fit.
   Click **YES - Extract Map** to continue

.. figure:: ../_static/flux_map_preview.png
   :alt: The preview of the Flux Map, with the spectrum of one pixel, its continuum, and 74 CO line positions
   :width: 100%

   The preview for 74 CO lines (4.40 to 5.00 µm) on a NIRSpec G395H cube.

The progress window shows the number of pixels that are done. You can cancel it.

If you ran a map with the same range, the same lines, and the same continuum settings, the application offers
the previous results.

Which Lines Count
=================

At each pixel, the application decides which lines are there:

- A line is a candidate only if the pixel spectrum has a peak within one sample of the line wavelength. The
  peak is the highest minus the lowest of the five samples around the line. It must be more than 3 times
  the noise of the whole pixel spectrum. This noise is 1.4826 times the median absolute deviation (MAD) of the
  continuum-subtracted flux in the fit range. Many lines in the range can make it larger than the real noise
- If two candidates are within two samples of each other, only the stronger one stays
- A candidate whose peak is on a contaminating line (within one sample) is skipped
- After the fit, a line counts only if its area is at least the 3σ upper limit. This noise is different: it
  comes from the residuals of the fit, which are the data minus the fitted model

The 3σ threshold is fixed.

.. note::

   **The Flux Map and Multi-Gauss do not give the same totals.** They use the same fit of line groups, but
   Multi-Gauss fits all the lines that you selected, with no threshold. The Flux Map counts only the lines that
   pass the tests above. Thus its total is usually lower. For example, take the summed spectrum of the sample
   NIRSpec cube. The Flux Map method found 53 of 74 CO lines. Its total was 17% lower than the Multi-Gauss
   total of all 74 lines. With the same 53 lines, the two totals differ by less than 1%.

Output Maps
===========

The **Display** list in the results window selects the map. The first part of a name is the species, for
example "CO Flux". The two maps of contaminating lines show only when you loaded contaminating lines. A pixel
with no detected line is NaN in the flux map, and the statistics count only the detected pixels.

.. figure:: ../_static/flux_map.png
   :alt: CO rovibrational flux map, showing a bright compact source
   :width: 100%

   **CO Flux**: the integrated flux of each pixel, for a run with CO lines.

.. figure:: ../_static/detection_map.png
   :alt: Map of the number of CO lines detected per pixel, diamond-shaped field of view
   :width: 100%

   **Detection Count**: the number of lines that each pixel detected.

.. figure:: ../_static/contam_map.png
   :alt: Contaminating-line flux map, peaking at the same location as the CO flux map but roughly an order of magnitude fainter
   :width: 100%

   **Contam Flux**: the integrated flux of the contaminating lines of each pixel. The same fit makes it. It is
   not part of the flux of your lines.

.. figure:: ../_static/contam_detection_map.png
   :alt: Map of the number of contaminating lines detected per pixel
   :width: 100%

   **Contam Detection Count**: the number of contaminating lines that each pixel detected.

**Show Statistics** gives numbers for all the maps. The list changes only the picture.

Saving the Maps
===============

**Export as FITS** in the Flux Map window writes all the maps to one file. The map that the window shows does
not change the file.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - HDU
     - Content
   * - Primary
     - The flux map of the target lines
   * - ``DETECTION``
     - The number of target lines that each pixel detected
   * - ``CONTAM_FLUX``
     - The flux of the contaminating lines
   * - ``CONTAM_DETECTION``
     - The number of contaminating lines that each pixel detected

Inspecting Individual Pixels
============================

When **Pixel Select: ON** is set (the default), click a pixel on a map to open the fit of that pixel:

.. figure:: ../_static/pixel_spectrum.png
   :alt: Pixel spectrum zoomed to the fitted wavelength range, with the fitted continuum and every CO line marked in red
   :width: 100%

   The spectrum of pixel (22, 10) in the range of the run (here 4.40 to 5.00 µm, with 74 CO lines). The
   fitted continuum shows, and each detected line is marked in red.

Set **Pixel Select** to OFF to zoom or pan the map.

Using the API
=============

``extract_flux`` and ``create_flux_map`` use the method of the **Flux Map** button. The code on this page comes
from the notebook ``notebooks/api_tutorial.ipynb``. The page :doc:`api_tutorial` explains the first lines that
every example needs.

Both functions need ``wavelength_min`` and ``wavelength_max`` (µm). They are the **λ min** and **λ max** boxes
of the window. As in the window, only the target lines in this range are fitted, and only the contaminating lines
in the range or close to it. The range can change the flux even when the lines stay the same, so give the range
that you use in the window.

**Extract flux from one spectrum**

``extract_flux`` runs the method on one spectrum, here the spectrum of the whole cube. The lines and the
contaminating lines are CSV files. ``excluded_wavelengths`` (µm) leaves lines out, as a click on a plotted line
does in the GUI.

.. literalinclude:: ../_snippets/extract_flux.py
   :language: python

.. literalinclude:: ../_snippets/extract_flux.out.txt
   :language: text
   :caption: Output

**Create flux maps**

``create_flux_map`` runs the same method at every pixel. The target lines come from a file
(``target_catalog_path``) or from a list (``lines``), for example from ``fetch_hitran_lines`` or
``import_lines``. The continuum is automatic at each pixel, with the default settings, or with your own
``continuum_params``. ``save_flux_map`` writes the file that **Export as FITS** writes.

.. literalinclude:: ../_snippets/create_flux_map.py
   :language: python

.. literalinclude:: ../_snippets/create_flux_map.out.txt
   :language: text
   :caption: Output

``plot`` with ``"pixel"`` is a click on a pixel of the map. It draws the spectrum of the pixel with the
continuum and the target lines. ``pixel_report`` gives the header of that window:

.. literalinclude:: ../_snippets/flux_map_pixel.py
   :language: python

.. literalinclude:: ../_snippets/flux_map_pixel.out.txt
   :language: text
   :caption: Output

**Line files**

- The lines are a CSV file with the columns ``species`` and ``wavelength`` (µm). This is the format of
  **Import from CSV** in the rotational diagram window. If a column is missing, a message names it
- The API also reads an ECSV file for the lines. It must have the columns ``species`` and ``line_wave_um``.
  Other columns are optional
- The contaminating lines are a CSV file with the columns ``species`` and ``wavelength``

Next Steps
==========

- :doc:`exporting_data`: other ways to export
- :doc:`2d_viewer`: open the exported flux maps with their sky coordinates
