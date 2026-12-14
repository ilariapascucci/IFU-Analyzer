=================
Selecting Regions
=================

This page tells you how to select an area of your data cube for analysis.

Region Selection Tools
======================

IFU Analyzer has four selection tools:

======================== ==================================================================
Tool                     Use it for
======================== ==================================================================
**Point**                One pixel or an exact location
**Rectangle**            Rectangular areas, embedded sources
**Ellipse**              Round and long structures
**Freehand**             Exact outlines that you draw
======================== ==================================================================

The column of buttons beside each slice has these other buttons:

======================== ==================================================================
Button                   Function
======================== ==================================================================
**Edit shape**           Turn on or off the move and resize mode of the region
**Clear**                Remove the region
**Grid**                 Show or hide the RA and Dec grid
**Colormap**             Select the colormap of the slice (:doc:`visualization`)
**Scale**                Select the scale and the color range (:doc:`visualization`)
**Copy** (menu)          Copy the selection, the colormap, or the scale and range from the other slice
**Region** (menu)        Save the region as sky coordinates, or import a saved region
**Save**                 Save the slice as a FITS file. With a region, save only the region
======================== ==================================================================

Put the cursor on an icon to read its tooltip.

How Region Selection Works
==========================

Each slice has its own selection. A slice can have **only one region** at a time.

1. **Select a shape.** Click one of the four shape buttons.
2. **Draw the region.** Only the selected shape button stays active. To cancel, click it again. The region is
   set when you release the mouse button.

3. **The region is set.** The shape buttons are now off, because you cannot start a second region. The
   statistics panel changes to **Intensity (Area Selected)**.

.. image:: /_static/region_placed.png
   :alt: A rectangle region on the left slice. The shape buttons are grey and the statistics are for the region

4. **Edit the region if necessary.** Click **Edit shape**, then drag or resize the region. Click **Edit
   shape** again to keep the change.
5. **Clear the region before you draw a new one.** Click **Clear**. The shape buttons become active again.

.. note::

   If the shape buttons are grey, the slice already has a region. Click **Clear** before you select a new one.

Editing a Placed Region
=======================

**Edit shape** is available only after you set a region.

- **On**: Handles show. Drag them to move or resize the region
- **Off**: The application keeps the change and removes the handles

.. image:: /_static/region_editing.png
   :alt: The same region after an edit, with a new position and size, and new statistics

Using the Tools
===============

Point Select
------------

1. Click **Point** in the column of buttons beside the slice
2. Click a pixel

Rectangle and Ellipse Select
----------------------------

1. Click **Rectangle** or **Ellipse** in the column of buttons beside the slice
2. Press and hold the mouse button at one corner
3. Drag to the opposite corner
4. Release the mouse button

To make a circle, draw an ellipse, then use **Edit shape** to give it the same width and height.

To change the region later, click **Edit shape** and drag the handles:

- **Drag an edge**: resize in one direction
- **Drag a corner**: resize in two directions
- **Drag the inside**: move the whole region

The region includes each pixel that the shape touches, not only the pixels whose center is inside it. These
pixels go into the statistics and the spectrum of the region.

Freehand Select
---------------

1. Click **Freehand** in the column of buttons beside the slice
2. Draw a closed outline around the feature
3. Release the mouse button

Obey these rules:

- Close the figure
- Keep the outline inside the slice

Statistics
==========

The panel next to each slice shows these numbers. With a region, they are for the pixels of the region.

- **Mean**: the average value
- **Std**: the spread of the values
- **Min/Max**: the range of the values
- **Sum**: the total

For a cube in MJy/sr, the **Sum** is in Jy. It equals the value of the region spectrum at the wavelength of the
slice. The other numbers stay in MJy/sr.

Each Region Gets Its Own Spectrum
==================================

A region changes the **Intensity (Area Selected)** statistics. It also fills the tab of that side in the
spectrum panel.

- **Full** tab: always shows the summed spectrum of the whole cube. Regions do not change it
- **Left Region** and **Right Region** tabs: show only the spectrum of the region on that side. A tab is empty
  until you select a region on that side. A new region replaces the old spectrum
- **Show Left** and **Show Right**: on the Full tab, draw the region spectrum over the Full spectrum

.. note::

   The spectrum of a region is the **sum** of its pixels, and the Full spectrum is the sum of all pixels. It
   is not an average per pixel.

To normalize or to Doppler shift these spectra, see :doc:`spectrum_display`.

Saving Slices and Regions
==========================

Each slice has its own buttons to save and load, beside the slice. Thus you always save or load the region of
the correct slice. The two slices keep independent regions.

**Save** (the disk icon) writes the slice as a 2D FITS file. If the slice has a region or a selected pixel,
the file keeps only those pixels. All other pixels are ``NaN``. Without a selection, the file has the whole
slice. You can open the file in the 2D viewer.

The **Region** button opens a menu with **Save Region...** and **Import Region...**. Use them to move a region
to a cube with a different pixel scale or orientation, at the same position on the sky. **Save Region...**
writes the RA and Dec of the region to a text file. **Import Region...** reads that file and makes the shape
again with the WCS of the cube that is open.

These buttons are off until you load a cube.

Using the API
=============

You can extract region spectra without the GUI.
:func:`~cube_explorer.api.extract_pixel_spectrum` and
:func:`~cube_explorer.api.extract_region_spectrum` give the same spectra as a pixel click and a region
selection in the GUI. Use these functions. Do not index ``cube.cube`` yourself.
``extract_region_spectrum`` gives the sum of the pixels of the region, as the GUI does. A NaN pixel adds 0 to
the sum, so one NaN pixel does not make the whole spectrum NaN. The function accepts any boolean mask, so it
works for a rectangle, an ellipse, or a freehand region.

The code on this page comes from the notebook ``notebooks/api_tutorial.ipynb``, which runs on the sample
data in ``docs_data/``. The page :doc:`api_tutorial` explains the first lines that every example needs.

**Extract Spectra from Specific Regions**

``extract_pixel_spectrum`` is the Point tool. A region is a shape with its pixel coordinates.
``make_region_mask`` gives the mask of the pixels that the region touches. The shape is ``'POINT'``,
``'RECTANGLE'``, ``'CIRCLE'``, ``'ELLIPSE'``, or ``'POLYGON'``. The coordinates of a rectangle, a circle, and
an ellipse are the box ``(xmin, xmax, ymin, ymax)`` in pixels. The circle and the ellipse fill that box. A
polygon takes its vertices in ``verts``. Both spectra are sums in Jy, as the spectrum of the whole cube is.

.. literalinclude:: ../_snippets/extract_spectra.py
   :language: python

**Statistics of a Slice or a Region**

``plot`` draws a slice with the region on it. ``slice_stats`` gives the numbers of the statistics panel for
the pixels of the region:

.. literalinclude:: ../_snippets/region_slice.py
   :language: python

.. literalinclude:: ../_snippets/region_slice.out.txt
   :language: text
   :caption: Output

**Normalize a Region Spectrum**

``normalize=True`` is **Normalize**: it divides by the peak of the full spectrum, so the region stays on the
scale of the whole cube. ``self_normalize=True`` is **Self-Normalize**: it divides the region by its own peak.

.. literalinclude:: ../_snippets/normalize_region.py
   :language: python

**Save Region and Import Region**

``save_region`` writes the region as RA and Dec sky coordinates. ``load_region`` reads a region file and gives
the mask on the pixels of a cube. The file holds sky coordinates, so it also works on a different cube of the
same field. A polygon can change by a few pixels on its edge when it loads, because the coordinates are rounded.

.. literalinclude:: ../_snippets/save_region.py
   :language: python

The sample file ``docs_data/spectra/region.txt`` is a saved polygon region:

.. literalinclude:: ../_snippets/load_region.py
   :language: python

.. literalinclude:: ../_snippets/load_region.out.txt
   :language: text
   :caption: Output

Next Steps
==========

After you select regions:

1. Fit a line: :doc:`gaussian_fitting_1d`
2. Remove the continuum: :doc:`continuum_subtraction`
3. Save your results: :doc:`exporting_data`
