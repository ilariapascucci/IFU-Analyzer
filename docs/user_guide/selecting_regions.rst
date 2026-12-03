=================
Selecting Regions
=================

Learn how to select areas of interest in your data cube for analysis.

Region Selection Tools
======================

IFU Analyzer provides four selection tools for different use cases:

======================== ==================================================================
Tool                     Best For
======================== ==================================================================
**Point**                Single pixels or precise locations
**Rectangle**            Rectangular areas, embedded sources
**Ellipse**              Round and elongated structures
**Freehand**             Precise manual outlines
======================== ==================================================================

There is no separate circle tool. To make a circle, draw an ellipse, then turn on **Edit shape** and
drag a corner until the width and the height are the same.

The other buttons in the side column of each slice are:

======================== ==================================================================
Button                   Purpose
======================== ==================================================================
**Colormap**             Choose the colormap of the slice (:doc:`visualization`)
**Scale**                Choose the scale and the color range (:doc:`visualization`)
**Copy** (menu)          Copy the selection, the colormap, or the scale and range from the other slice
**Edit shape**           Toggle drag/resize of the placed region
**Clear**                Remove the region and start over
**Save**                 Save the slice as a FITS file, only the region if one is drawn
**Region** (menu)        Save the region as sky coordinates, or import a saved region
**Grid**                 Show or hide the RA and Dec grid
======================== ==================================================================

Hover over an icon to read its tooltip.

How Region Selection Works
==========================

Selection follows a strict order of operations, and each slice tracks its own
state independently. Only **one region per slice** can exist at a time.

1. **Choose a shape.** All four shape buttons are available. Click one to arm it.
2. **Draw the region.** Only the armed shape stays clickable; click it again to
   cancel. The region is placed when you release the mouse.

.. image:: /_static/region_drawing.png
   :alt: Rectangle tool armed and highlighted, with no region drawn yet

3. **Region placed.** The shape buttons are now *disabled*. This is deliberate:
   you cannot start a second region while one exists. The stats panel switches
   to **Intensity (Area Selected)** for the region.

.. image:: /_static/region_placed.png
   :alt: A placed rectangular region, with all shape buttons greyed out

4. **Edit if needed.** Toggle **Edit shape** to drag or resize. Toggle it off again to
   commit the change.
5. **Clear before drawing again.** Press **Clear** to remove the region. The shape
   buttons become available again.

.. note::

   If the shape buttons look greyed out, a region is already placed on that
   slice. Press **Clear** to clear it before selecting a new one.

Editing a Placed Region
=======================

**Edit shape** is a toggle, and it only becomes available once a region has been placed.

- **Toggle on**: handles appear; drag to move or resize
- **Toggle off**: the edit is committed and handles are removed

.. image:: /_static/region_editing.png
   :alt: The same region in edit mode, showing drag handles at corners and edges

Editing is deliberately opt-in rather than always-on, so a region cannot be
nudged out of place by an accidental click while you are working with the
spectrum.

.. note::

   **Edit shape** is not available for **Point** selections, since a single pixel has nothing
   to resize. Clear it and place a new point instead.

Using the Tools
===============

Point Select
------------

1. Click **Point** in the slice toolbar
2. Click a pixel location

Rectangle and Ellipse Select
----------------------------

1. Click **Rectangle** or **Ellipse** in the slice toolbar
2. Press and hold at one corner
3. Drag to the opposite corner
4. Release to place the region

To adjust it afterwards, toggle **Edit shape** and drag the handles:

- **Drag edge**: resize in one dimension
- **Drag corner**: resize in two dimensions
- **Drag interior**: move the whole region

.. figure:: ../_static/circle.png
   :alt: A circular region placed on a diamond-shaped NIRSpec field of view
   :width: 60%

   A circular region, made with the Ellipse tool and **Edit shape**. Any pixel the shape touches
   at all is included, not just pixels whose center falls inside it -- edges look pixelated rather
   than smooth, but that pixelation shows exactly what's being summed into the region's stats and
   spectrum.

Freehand Select
---------------

1. Click **Freehand** in the slice toolbar
2. Draw a closed outline around the feature
3. Release to place the region

Tips for freehand:

- Make closed figures
- Keep the outline inside the slice boundaries

Statistics
==========

   - **Mean**: Central values
   - **Std**: Spread
   - **Min/Max**: Range
   - **Sum**: Total

Each Region Gets Its Own Spectrum
==================================

Selecting a region does more than update the Intensity (Area Selected) stats;
it also populates that side's own tab in the Spectrum Panel below.

- **Full** tab: always shows the whole cube's summed spectrum, regardless of
  any regions selected.
- **Left Region** / **Right Region** tabs: show *only* that side's own
  selected region's spectrum. Empty until a region is selected on that
  side, and replaced (not blended) if you draw a new one.
- **Show Left** / **Show Right**: while viewing the Full tab, overlay the
  Left/Right region's spectrum on top of Full for direct comparison, instead
  of switching away from it.

.. note::

   A region's spectrum is the **sum** of its pixels, as the Full spectrum is the sum of all
   pixels. It is not a per-pixel average. For a cube in MJy/sr, both are fluxes in Jy: the sum of
   the pixel values times the solid angle of one pixel.

For normalizing or Doppler-shifting these spectra once you have them, see
:doc:`spectrum_display`.

Saving Slices and Regions
==========================

Each slice has its own buttons for saving and loading in its side column, so you always save or
load the region of the slice that you mean. The two slices keep independent regions.

**Save** (the disk icon) writes the slice as a standalone 2D FITS file. If a region or a pixel is
selected on that slice, only the pixels inside it are saved and all other pixels are ``NaN``.
Without a selection, the whole slice is saved. The file reopens in the standalone 2D Viewer.

The **Region** button opens a menu with **Save Region...** and **Import Region...**. They carry a
region between cubes with a different pixel scale or orientation, at the same point on the sky,
instead of you re-measuring it by eye each time. Saving writes the region's RA/Dec coordinates to a
plain text file; importing reads that file and rebuilds the shape using the *currently
open* cube's own WCS. A Rectangle or Ellipse that would come out rotated on the
new cube is rebuilt as a Freehand shape instead, since a rotated box can't be described
by an axis-aligned selection tool. Both actions need a cube with usable sky coordinates:
without one, or if the saved region falls entirely off the target cube's frame, the
action stops and explains why, rather than placing something in the wrong spot.

These buttons stay disabled until a cube is loaded.

Using the API
=============

Region extraction is available without the GUI, using the same
:func:`~cube_explorer.api.extract_pixel_spectrum` and
:func:`~cube_explorer.api.extract_region_spectrum` calls the GUI itself uses
for pixel clicks and region selections. Prefer these over indexing
``cube.cube`` by hand: ``extract_region_spectrum`` gives the sum of the pixels
of the region, as the GUI does, and a NaN pixel adds 0 to the sum instead of
making the whole spectrum NaN. It accepts any boolean mask, so the
same call reproduces a Rectangle, Ellipse, or Freehand selection --
not just a rectangular slice.

The code on this page comes from the notebook ``notebooks/api_tutorial.ipynb``, which runs on the sample
data in ``docs_data/``. The page :doc:`api_tutorial` explains the first lines that every example needs.

**Extract Spectra from Specific Regions**

``extract_pixel_spectrum`` is the Point tool. A region is a shape and its pixel coordinates, and
``make_region_mask`` gives the mask of the pixels that the region touches. The shape is ``'POINT'``,
``'RECTANGLE'``, ``'CIRCLE'``, ``'ELLIPSE'`` or ``'POLYGON'``. The coordinates of a rectangle, a circle
and an ellipse are the box ``(xmin, xmax, ymin, ymax)`` in pixels, and the circle and the ellipse fill that
box. A polygon takes its vertices in ``verts``. Both spectra are sums, in Jy, like the spectrum of the
whole cube.

.. literalinclude:: ../_snippets/extract_spectra.py
   :language: python

.. literalinclude:: ../_snippets/extract_spectra.out.txt
   :language: text
   :caption: Output

**Statistics of a Slice or a Region**

``plot`` draws a slice with the region on it, and ``slice_stats`` gives the numbers of the stats panel for
the pixels of the region:

.. literalinclude:: ../_snippets/region_slice.py
   :language: python

.. literalinclude:: ../_snippets/region_slice.out.txt
   :language: text
   :caption: Output

**Save Region and Import Region**

``save_region`` writes the region as RA and Dec sky coordinates, and ``load_region`` reads a region file and
gives the mask on the pixels of a cube. Because the file holds sky coordinates, it also works on another
cube of the same field.

.. literalinclude:: ../_snippets/save_region.py
   :language: python

The sample file ``docs_data/spectra/region.txt`` is a polygon that was drawn around the jet:

.. literalinclude:: ../_snippets/load_region.py
   :language: python

.. literalinclude:: ../_snippets/load_region.out.txt
   :language: text
   :caption: Output

Next Steps
==========

After selecting regions:

1. :doc:`gaussian_fitting_1d` to analyze profiles
2. :doc:`continuum_subtraction` to remove baselines
3. :doc:`exporting_data` to save results
