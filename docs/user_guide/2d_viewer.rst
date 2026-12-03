=========================
2D FITS Dual Image Viewer
=========================

The 2D FITS Dual Image Viewer is a standalone side-by-side viewer for
2D intensity maps, moment maps, and derived FITS products. It is fully
WCS-aware, with interactive coordinate display and a full set of
multi-image analysis tools.

This guide walks through every feature of the viewer in the order most
users will encounter them. For a top-level feature summary, see the
2D FITS Dual Image Viewer section of :doc:`../features`.

.. image:: ../_static/2d_overview.png
   :alt: The 2D FITS Dual Image Viewer with all controls visible
   :align: center
   :width: 100%

Launching the viewer
====================

The 2D Viewer can be opened from the main IFU Analyzer window, or run on
its own when no cube is loaded. Either way, you get a dual-panel layout
with **Left** and **Right** image slots that each behave independently.


Image Display
=============

Loading images
--------------

- Click **Open 2D FITS (Left)** or **Open 2D FITS (Right)** to load a 2D
  FITS image into the corresponding panel.
- Each panel keeps its own WCS, scaling, and colormap state: you can mix
  any two images of any pixel scale or orientation.
- A 2D viewer panel accepts any standard 2D FITS image: intensity maps,
  Gaussian-derived maps (peak, sigma, area), moment maps, RGB-channel
  exports, etc.

.. image:: ../_static/2dslice_normal.png
   :alt: 2D viewer with an image loaded, WCS grid, colorbar, and stats panel
   :align: center
   :width: 70%

WCS grid overlay
----------------

- If the FITS header contains a celestial WCS (``CTYPE1``/``CTYPE2`` with
  ``RA---*`` / ``DEC--*``), an RA/Dec grid is automatically drawn over
  the image.
- Tick label format auto-scales to the field of view:
  degrees → arcmin → arcsec → sub-arcsec.
- Tick positions remain correct after any rotation.
- Non-celestial WCS automatically falls back to plain pixel axes.

Cursor readout and statistics
-----------------------------

- Move the mouse over either image and the left side panel shows live:

  - Pixel coordinates ``(x, y)``
  - RA in ``hh:mm:ss``
  - Dec in ``dd:mm:ss``
  - Flux value at the cursor (with the unit from ``BUNIT``)

- The statistics panel reports min, max, mean, sum, and standard deviation of the
  displayed image (or of the region, if you draw one), the color range in use, and the
  unit string from ``BUNIT``.

Color scale and colormap
------------------------

- Each panel has a **Scale** icon that opens the "Scale and Color Range" dialog. It has
  three scales:

  - **Linear**: direct mapping
  - **Log**: ``log10`` of the data (useful for faint extended emission)
  - **Power**: normalized data raised to a gamma value that you set (boosts high-flux
    regions when gamma is above 1)

  The color range can be absolute (typed values) or percentile.

- Click the **Colormap** icon on either panel to open the colormap dialog
  and pick any matplotlib colormap. Colorblind-friendly options are
  included.
- The **Copy** icon on each panel opens a menu. It copies the selection, the colormap, or
  the scale and range from the other panel.

.. image:: ../_static/2d_colormap_dialog.png
   :alt: The Select Colormap dialog showing available colormaps
   :align: center
   :width: 35%

Header viewer
-------------

- Click **Header** on either panel to open a dialog listing every FITS
  header card for that image. Useful for checking ``BUNIT``, the WCS
  keywords (``CTYPE``, ``CDELT``, ``CD*_*``, ``PC*_*``), and instrument
  identifiers (``INSTRUME``, ``TELESCOP``).

.. image:: ../_static/2d_header_viewer.png
   :alt: The FITS Header dialog showing WCS and metadata keywords
   :align: center
   :width: 50%

Image Rotation
==============

The Rotation tool turns the image about its centre by any angle while
keeping the WCS correct, so RA/Dec coordinates remain accurate.

Performing a rotation
---------------------

1. Click the **Rotate** button (the circular arrow) in the side column of the panel.
2. Set the **Angle** in degrees and the **Direction** (**Counter-Clockwise** or **Clockwise**).
3. Click **Rotate** to apply the rotation to that panel.

**Revert to 0°** in the same window puts the image back in the orientation it had when you loaded
it. A line under the statistics of the panel shows the net rotation.

.. image:: ../_static/2dslice_rotateCCW90.png
   :alt: The same slice after a 90 degree counter-clockwise rotation, WCS grid still correct
   :align: center
   :width: 55%

What happens internally
-----------------------

- ``scipy.ndimage.rotate`` is used with ``reshape=True`` and
  ``cval=NaN``. Border pixels created by the rotation are NaN, not zero,
  so they don't contaminate later analysis.
- The CD matrix is updated as ``CD_new = CD_orig × R⁻¹`` where ``R`` is
  the 2D rotation matrix for the opposite of the requested angle.
- ``CRPIX`` is **not** changed: the reference pixel stays anchored to
  the same sky coordinate, so RA/Dec tick labels remain correct.
- Rotations are cumulative: applying 30°, then 30° gives the correct
  60° image (errors do not stack).

Saving the rotated image
------------------------

Click **Save FITS** on the panel to write the rotated image and its updated
WCS header to a new FITS file. The new file is self-contained: you can
load it into the viewer (or any other tool) and the WCS will be correct.


Contour Plotting
================

Generate sigma-level contours from one image and draw them on the same
panel or on the other panel (WCS-matched cross-image contours).

Drawing contours
----------------

1. Click the **Contour** button in the side column of the panel that gets the contours, and choose
   **Plot Contour...**. The menu also has **Save Contour...**, **Load Contour...**, and
   **Clear Contours**. Each item acts on the panel of that button.
2. In the "Plot WCS Contour" window, choose:

   - **Generate contour FROM**: the same image (**Same Image (Self)**), or the
     opposite panel's image (**Other Image (Match WCS)**) for cross-image contours
   - **Sigma**: leave blank to use Astropy
     ``sigma_clipped_stats`` (3σ clipping) on the image; or enter a custom value
   - **Levels**: comma-separated list of multiples of sigma (``3, 5, 10``), percents of the peak
     (``50%, 30%``), or both
   - **Contour Color**: white, red, green, cyan, magenta, yellow, gray, or black

3. Click **Plot** to draw the contours.

For each number ``N`` in your list, a contour line is drawn at
``median + N × std``, where ``median`` and ``std`` are from the
background statistics. For each level with a ``%`` sign, a line is drawn at that percent of the
peak, which is the largest valid pixel of the source image.

.. image:: ../_static/2d_contours_panel.png
   :alt: The Contours action panel with all contour-related buttons
   :align: center
   :width: 30%

The result is a contour overlay on the chosen panel:

.. image:: ../_static/2dslice_contour.png
   :alt: Image with contour overlay at multiple sigma levels
   :align: center
   :width: 55%

The contours stay on the panel when you change the colormap or the scale of the panel.

Cross-image contours (WCS-matched)
----------------------------------

When you generate contours from a different panel's image, the contour
vertices are transformed through both images' WCS so they land at the
correct sky coordinates on the destination panel. This works even when
the two images have:

- Different pixel scales
- Different array sizes
- Different orientations

Select **Other Image (Match WCS)** as the "Generate contour FROM" source, and the contours
match across both panels via WCS.

Stacking and clearing
---------------------

- Multiple **Plot Contour...** runs add contour sets on top of each other:
  for example, draw 3σ in white, then 10σ in red.
- Choose **Clear Contours** in the contour menu to remove all contour overlays from a panel.


Contour Export / Import
=======================

Once you have a set of contours you like, you can save them as a human-readable text file
and load them again, on this image or on another one.

Save contour as .txt or .csv
----------------------------

- In the contour menu of the panel, choose **Save Contour...**.
  Then enter a filename (``.txt`` or ``.csv``).
- Output is a comma-separated ASCII file:

.. code-block:: text

   # IFU Analyzer 2D - Contour Export
   # Image: jw01282-c1024_t029_miri_ch1-long_s3d_gaussian_area_map_H2_S5.fits
   # Map: Area (AUC)
   # Level unit: erg s-1 cm-2
   # level, x_pixel, y_pixel, RA_deg, Dec_deg
   5.384847e-18, 17.1140, 1.8860, 67.90620360, 18.20628676
   5.384847e-18, 17.2131, 2.0000, 67.90619984, 18.20629088
   ...

Each row is one vertex on a contour path. The level is the first column, in the unit that the
``Level unit`` line gives. Pixel coordinates and RA/Dec are included so the file can be
used by any external tool.

Load saved contour
------------------

- In the contour menu of the panel that gets the contour, choose **Load Contour...**, and
  select a saved contour ``.txt`` or ``.csv`` file.
- Choose the line color.
- The contour is drawn on the panel through the WCS mapping. It lines up on an image with
  a different pixel scale or orientation.


WCS Superimpose
===============

Overlay images that have different WCS grids (different pixel
scale, array size, orientation, or pointing). The **Superimposition** group has three buttons:
**Pair Superimposition**, **Clear Superimposition**, and **Batch Superimposition**.

The layer table
---------------

Both tools use the same table. Each row is one layer, and the rows are drawn in table order. Row 1
is the base image, and its grid is the grid of the picture.

- **Mode**: **Image** (a colormap) or **Contour** (lines). Row 1 can only be an Image
- A **Contour** row has a color, a line style, a thickness, a sigma, and levels
- An **Image** row has a colormap and a scale
- **Alpha** is the opacity of the layer (0.1-1.0; ~0.5 is a good starting point)
- **Rotation** turns the image and its WCS together
- Drag a row, or type a new number in the **#** column, to change the order
- Double-click **View** to draw one row alone
- **Produce** draws all layers

Each overlay image is reprojected onto the pixel grid of the base image with ``reproject_exact``
from the ``reproject`` package. The pixel values keep their units and are not scaled by pixel area,
so do not use a reprojected image for a flux total.

Pair Superimposition
--------------------

1. Load one image in the Left panel and another in the Right panel. Both need sky coordinates.
2. Click **Pair Superimposition**. The table starts with the left panel as the base and the right
   panel on top. **Add Row** adds another layer from a panel.
3. Click **Produce**. The layers are drawn on the panel of the base row.

**Clear Superimposition** removes the layers. A rotation, a new colormap or scale, or a new image
on the panel also removes them.

Batch Superimposition
---------------------

**Batch Superimposition** overlays several files, and does not change the two panels. Add files with
**+ Add FITS Files**, set the rows, and click **Produce**. The picture opens in a new window, and
its toolbar saves it.

If the images do not line up, open **Header** on each panel and compare the WCS
keywords (``EQUINOX``, ``CRPIX``, the CD matrix, and so on).


Pair: pairwise resolution matching
===================================

Match two images of one field to the same spatial resolution so they can be compared
pixel-by-pixel. This is the standard step before a flux comparison between two lines or two
instruments (e.g. MIRI vs NIRSpec H₂ intensity).

Requirements
------------

- Both images are from **MIRI** or **NIRSpec**. Other instruments are not supported, because
  the PSF formulas exist only for these two.
- Both images are in a flux-per-pixel unit (for example erg/s/cm²) or a surface-brightness unit
  (for example MJy/sr). Any other unit is rejected ("Unsupported BUNIT").
- The images overlap on the sky.
- Each image has a line wavelength. The tool reads it from the ``LINEWAVE`` header key
  (written by the rotational-diagram "Save Maps"), or from the middle of ``LAMMIN`` and
  ``LAMMAX`` (written by the Gaussian-map export). If the header has neither, the tool
  asks you for the wavelength in µm.

Procedure
---------

1. Load both images into the Left and Right panels.
2. Open the **Convolution** group and click **Pair Convolution**.
3. A confirmation table shows each image with:

   - The line wavelength, the pixel scale, the original PSF, and the kernel width
   - Which image is the reference, and the output grid above the table

4. Click **Convolve** to run.
5. Choose a save path. The result is written as a 2-HDU FITS
   (image + ``COVERAGE`` extension, the per-pixel overlap fraction from 0 to 1).
6. The success dialog shows a flux audit: the input total, the output total, and
   ``Ratio out/in``.

What happens internally
-----------------------

- The image with the **longer wavelength** is the reference, because its PSF is wider.
  The tool convolves the other image with a Gaussian kernel up to the PSF of the reference.
- **Kernel width:** ``σ = √(σ_ref² − σ_image²)``. Each σ comes from the PSF FWHM of the
  instrument at the line wavelength. MIRI: ``FWHM(") = 0.033 × λ(µm) + 0.106``.
  NIRSpec: an approximate quadratic fit.
- **Convolution** uses ``astropy.convolution.convolve_fft`` with a normalized kernel. NaN
  pixels (for example the borders of an IFU footprint) are interpolated during the
  convolution and restored afterwards.
- The convolved image is then reprojected with ``reproject_exact`` onto the **native pixel
  grid of the reference image**, and the flux is conserved.
- This is the same engine that the rotational-diagram **Convolve Maps** and **Run Map** use.

Guards and edge cases
---------------------

- **Same wavelength:** if both panels have the same wavelength, **Pair Convolution** shows a
  "nothing to convolve" message instead of running.
- **No overlap:** if the two images cover completely different sky regions, the viewer
  warns "No Sky Overlap" and refuses to run. Load images of the same field.
- **Missing pixel scale:** if a header has no valid ``CDELT`` or CD matrix, the viewer shows
  a "Missing Pixel Scale" message. The pixel scale is necessary to compute the kernel size.
- **Reading the flux audit:** a ratio close to 1 (within about 1%) means that the flux is
  conserved. A clearly lower ratio means that part of the image falls outside the grid of
  the reference image. A ratio near 0 means that the two images barely overlap. A small
  deviation can also come from NaN pixels at the edge of the image footprint.

Worked example: MIRI ch1-long (Left) and ch2-long (Right) as the pair, both in log scale:

.. image:: ../_static/miri_ch1_long.png
   :alt: MIRI ch1-long flux map on its own native pixel grid, log scale
   :align: center
   :width: 55%

.. image:: ../_static/miri_ch2_long.png
   :alt: MIRI ch2-long flux map on its own native pixel grid, log scale
   :align: center
   :width: 55%

And the Pair result -- ch1-long convolved and reprojected onto ch2-long's
grid, still in log scale:

.. image:: ../_static/miri_ch1_ch2_long.png
   :alt: ch1-long after Pair matches it to ch2-long's resolution and grid, log scale
   :align: center
   :width: 55%


Batch: multi-image resolution matching
=======================================

Bring several images to one resolution in a single step.

Procedure
---------

1. In the **Convolution** group, click **Batch Convolution** to open the batch dialog.
2. Use **+ Add FITS Files** to add two or more 2D FITS files. The requirements are the same
   as for **Pair Convolution**: MIRI or NIRSpec, a flux-per-pixel or surface-brightness unit, and an
   overlap on the sky. The tool reads or asks for the line wavelength of each file.
3. Click **Process & Download ZIP**.
4. Choose a save path for the output ``.zip`` file, check the confirmation table, and click
   **Convolve**.

The dialog prevents you from launching when the inputs cover disjoint
sky regions: a "No Sky Overlap" warning lists which file pairs don't
share sky, so you can remove the off-field file before retrying.

What happens internally
-----------------------

The file with the **longest wavelength** is the reference. The tool convolves every other
file to the PSF of the reference and reprojects it onto the native grid of the reference.
The reference file is not smoothed.

Output
------

- All outputs are packed into a ``.zip`` archive, one ``matched_<name>.fits`` file for each
  input, all on the same WCS grid, ready for pixel-by-pixel comparison.
- Each output FITS includes the ``COVERAGE`` extension (per-pixel
  overlap fraction 0-1).
- The completion dialog shows the flux audit (the output total divided by the input total)
  for each file. The same reading rules as for **Pair Convolution** apply.


Region Selection
================

The 2D Viewer shares its region-selection code with the main cube viewer (the same
``RegionSelectionMixin``), so drawing, editing, and reading stats back all work the same
way as :doc:`selecting_regions`:

- **Point**: single-pixel readout
- **Rectangle**: axis-aligned box
- **Ellipse**: independently adjustable major and minor axes
- **Freehand**: press, draw the outline, and release

Once a region is drawn on either panel, statistics appear in the image stats panel: min,
max, mean, sum, std for the pixels enclosed by the region. **Edit shape** toggles
drag/resize handles and the **Copy** menu copies the selection, the colormap, or the scale and
range to the other panel, exactly as in :doc:`selecting_regions`.

Each panel also has the **Save** button (the image as a FITS file, with everything outside the
region set to NaN if a region is drawn) and the **Region** menu (**Save Region...** and
**Import Region...**). They work like the buttons of the main window (:doc:`selecting_regions`).

**Copy** is the one place behavior actually differs: the two 2D panels can hold images of
completely different pixel scale and orientation (unlike the main viewer's two slices,
which always share one cube's grid), so copying a selection here reprojects its corners
through both panels' WCS -- a rectangle can come out as a rotated polygon on the other
side if the two images don't share an orientation, rather than a plain pixel-index copy.

Using the API
=============

The tools of the 2D viewer have functions with the name of the button. The code on this page comes from the
notebook ``notebooks/api_tutorial.ipynb``, which runs on the sample data in ``docs_data/``. The page
:doc:`api_tutorial` explains the first lines that every example needs. The maps are the Gaussian Area maps of the
seven H2 lines of HH30, and ``area_map("S5")`` gives the path of the map of the S(5) line. The examples of a
section continue the examples above them.

**Load 2D FITS**

``load_image`` gives the image, its header, and the ``COVERAGE`` extension if the file has one.

.. literalinclude:: ../_snippets/load_image.py
   :language: python

**Rotate and Save FITS**

``rotate_image`` turns the image and its WCS together, so the sky position of every pixel stays the same.
The array grows to hold the turned image, and the new pixels are NaN. ``save_image_fits`` is **Save FITS**.

.. literalinclude:: ../_snippets/rotate_image.py
   :language: python

**Contours**

``plot_contours`` is **Plot Contour**. A number in the levels is a multiple of sigma above the median of the
image, and a number with a % sign is that percent of the largest pixel. ``save_contours`` saves the lines
with their sky coordinates, and ``load_contours`` is **Load Contour**: it puts the lines on the pixel grid of
any image of the same field.

.. literalinclude:: ../_snippets/contours.py
   :language: python

``docs_data/maps/contour.txt`` is a contour file of the S(5) map. Its lines go on the S(6) map, which has a
different grid:

.. literalinclude:: ../_snippets/contour_file.py
   :language: python

**Batch convolution**

``batch_convolution`` is **Batch Convolution** in the **Convolution** group. It convolves every map to the resolution of the
map with the longest wavelength, and puts it on the grid of that map. ``save_convolved_maps`` writes the ZIP
file. The printed ratios are the flux audit of the window: the output total divided by the input total.

.. literalinclude:: ../_snippets/batch_convolution.py
   :language: python

.. literalinclude:: ../_snippets/batch_convolution.out.txt
   :language: text
   :caption: Output

**Superimposition**

``superimpose`` draws images and contours over a base image. It is **Produce** of Batch Superimposition. Row 1
is the base image, and each next row goes on top. It gives the matplotlib figure.

.. literalinclude:: ../_snippets/superimpose.py
   :language: python
