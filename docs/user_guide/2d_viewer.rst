=========================
2D FITS Dual Image Viewer
=========================

The 2D viewer shows two 2D FITS images side by side, for example intensity maps, Gaussian maps, or saved
slices. It reads their sky coordinates, and it can rotate, shift, contour, overlay, and convolve them.

.. image:: ../_static/2d_overview.png
   :alt: The 2D FITS Dual Image Viewer with all controls visible
   :align: center
   :width: 100%

Opening the Viewer
==================

Click **2D** in the top bar of the main window. A cube is not necessary. The new window has a **Left** panel
and a **Right** panel. Each panel is independent.

Image Display
=============

Loading Images
--------------

Click **Load 2D FITS (Left)** or **Load 2D FITS (Right)**, and select a file. The panel shows the first HDU
that holds a 2D image. The two images can have different pixel scales and orientations.

A file that holds only a cube does not load. Save a slice in the main window, then open that file.

A label above each panel gives the instrument, what the map shows, and the file name. The text of the map comes
from the ``DESC`` keyword of the HDU, or from ``PARAM`` (Gaussian maps), or from the HDU name. The application
writes ``DESC`` in its saved slices, convolved images, flux maps, and rotational diagram maps.

RA and Dec Grid
---------------

The grid is on when the header has complete sky coordinates. To hide or show it, click the **Grid** button.
The grid labels give RA and Dec as angles in degrees, arcminutes, and arcseconds.

An image with incomplete sky coordinates shows in pixels, and a message tells you what is missing. The tools
that need sky positions do not work with that image: **Rotate**, **Shift**, **Save**, **Pair Superimposition**,
and a contour from the other image.

If the grid does not show, make sure that the **Grid** button is on, and that ``CTYPE1`` and ``CTYPE2`` in the
header give an RA and Dec projection. The terminal shows why the application could not read the coordinates.

Cursor and Statistics
---------------------

The panel beside each image shows:

- The pixel, RA, Dec, and value under the cursor. Here, RA is in hours
- The min, max, mean, sum, and standard deviation of the image, or of the region
- The scale and the color range

Scale and Colormap
------------------

The **Scale**, **Colormap**, and **Copy** buttons work as they do in the main window (:doc:`visualization`).
Each panel has its own settings.

Header
------

**Header** lists the keywords of the image. The window also lists every HDU of the file. If you select an HDU
that holds a 2D image, the panel shows that image. For example, select ``NCOL`` in a rotational diagram map file
to see the column density.

Image Rotation
==============

1. Click the **Rotate** button in the column of buttons beside the panel
2. Set the **Angle** and the **Direction** (**Counter-Clockwise** or **Clockwise**)
3. Click **Rotate**

**Revert** puts the image back as you loaded it. It does not change a shift. A line under the statistics shows
the total rotation in the shorter direction, so the angle is never more than 180°. A file with no record shows
"Rotation: 0°".
**Save FITS** records this angle in the header (``IFUAROT``, positive is clockwise), so the line shows it when
you open the file again. The image needs complete sky coordinates.

.. image:: ../_static/2dslice_rotateCCW90.png
   :alt: The S(5) Area map after a 90 degree counter-clockwise rotation
   :align: center
   :width: 55%

The application changes the image and its sky coordinates together, so each position on the sky stays correct:

- The array becomes larger to hold the turned image. The pixels outside the image are ``NaN``
- The coordinate matrix (``CD`` or ``PC``) turns, and the reference pixel (``CRPIX``) moves with the image
- Each rotation starts from the loaded image, so two rotations of 30° give the same result as one of 60°

A rotation by 90°, 180°, or 270° only moves the pixels. For any other angle, each old pixel is shared between
the new pixels by the area that they have in common. The convolution uses the same method
(``reproject_exact``). The unit of the image (``BUNIT``) sets the value of a new pixel:

- **Flux per pixel** (for example ``erg/s/cm2``): the sum of the shared flux. The total flux of the image stays
  the same.
- **Other units** (for example ``MJy/sr``, ``K``, or ``km/s``): the mean by area. A new pixel is ``NaN`` if
  pixels with a value cover less than half of it.

.. note::

   A rotation by an angle other than 90°, 180°, or 270° makes the image a little smoother, so a sharp peak
   gets lower. To measure a peak, use the image as you loaded it.

A rotation removes the region and the contours of the panel. To keep the result, click **Save FITS**.

Coordinate Shift
================

The sky coordinates of two instruments can disagree by a small angle, for example those of MIRI and NIRSpec.
A shift corrects the coordinates of an image. The pixels and their values do not change, so the picture does not
move.

1. Click the **Shift** button in the column of buttons beside the panel
2. Type **RA (to the east)** and **Dec (to the north)**, in arcseconds
3. Click **Shift**

Type each shift as a distance on the sky, in arcseconds. The application converts it to RA and Dec.

A line under the rotation shows the total shift, and new values add to it. **Revert** puts back the coordinates
that the image had when you loaded it. The image needs complete sky coordinates.

.. figure:: ../_static/2d_shift.png
   :alt: An image after a shift, with the same pixels and new grid coordinates
   :align: center
   :width: 55%

   An image after a shift. Only the coordinates of the grid are different.

**Pair Superimposition**, **Pair Convolution**, and a contour from the other image use the new coordinates. A
shift removes the items that the old coordinates placed:

- The region and the contours of the panel
- The contours on the other panel that came from this image

**Save FITS** records the total shift in the header (``IFUASHRA`` and ``IFUASHDE``, in arcseconds to the east and
to the north), so the panel shows it when you open the file again. To remove a shift that a file already has,
shift it by the opposite values.

The **Save** button also keeps the shift and rotation records. A convolved image keeps the records of the
reference, and a ``HISTORY`` line gives the shift of the image that was convolved.

.. note::

   A shift corrects a 2D image only. It does not change a cube, so a map that you make from the cube again has
   the original coordinates.

Contours
========

The **Contour** button of a panel opens a menu: **Plot Contour...**, **Save Contour...**, **Load Contour...**,
and **Clear Contours**. Each item acts on the panel of that button.

Plot Contour
------------

1. Select **Plot Contour...**
2. In **Generate contour FROM**, select the image of the same panel, or **Other Image (Match WCS)**
3. Type the **Levels**, separated by commas
4. Type a **Sigma**, or leave it empty
5. Select the **Contour Color**, then click **Plot**

There are two types of level, and you can use both together:

- A number :math:`N` draws a line at :math:`\mathrm{median} + N \times \sigma`
- A number with ``%`` draws a line at that percent of the largest pixel

The median and σ come from the whole source image, with 3σ clipping. A value that you type in **Sigma**
replaces only σ.

.. note::

   This σ is the spread of the whole image, which includes the source. It is not the noise of the image.

Every level must be inside the data range of the image. If one is not, nothing is drawn, and a message gives
those levels and the range. With **Other Image (Match WCS)**, the
lines go to the correct positions on the sky, even if the two images have different pixel scales, sizes, or
orientations. Both images need complete sky coordinates.

Each **Plot Contour...** adds lines to the lines that are on the panel. A new colormap or scale keeps them.

.. image:: ../_static/2dslice_contour.png
   :alt: Image with contour overlay at multiple sigma levels
   :align: center
   :width: 55%

Save Contour and Load Contour
-----------------------------

**Save Contour...** writes all the contours of the panel to one ``.txt`` or ``.csv`` file. The file does not
keep the line colors. If the image has no complete sky coordinates, the RA and Dec columns are empty, and a
message says so.

The values in the file are separated by commas:

.. code-block:: text

   # IFU Analyzer 2D - Contour Export
   # Image: jw01282-c1024_t029_miri_ch1-long_s3d_gaussian_area_map.fits
   # Map: Area (AUC)
   # Level unit: erg s-1 cm-2
   # A blank line separates two contour lines.
   # level, x_pixel, y_pixel, RA_deg, Dec_deg
   6.102785e-18, 17.0729, 1.9271, 67.90620516, 18.20628824
   6.102785e-18, 17.0735, 2.0000, 67.90620514, 18.20629088
   ...

   6.102785e-18, ...

Each row is one point of a line, and a blank line ends a line. A file from an earlier version has no blank
lines. For such a file, **Load Contour...** starts a new line where two points are more than 5 pixels apart.

Another tool can use the pixel positions or the RA and Dec. If the contours
come from different images, each group of rows has its own ``Image``, ``Map``, and ``Level unit`` lines
before it, because the levels can have different units.

**Load Contour...** reads such a file and asks for the line color. It puts the lines on the panel by their sky
positions, so the image can have a different pixel grid. If the file or the panel has no sky coordinates, the
application uses the saved pixel positions and tells you. You can save a loaded contour again. The new file has
the positions on that panel.

Superimposition
===============

Superimposition draws several layers in one picture. The **Superimposition** group has
**Pair Superimposition**, for the images of the two panels, and **Batch Superimposition**, for files. Both open
a table and draw the picture in a new window.

The application puts each layer at its sky coordinates, and each layer keeps its own pixels, with their size,
angle, and value. Thus images with different pixel scales show pixels of different sizes. Superimposition does
not reproject or convolve the images. To compare values pixel by pixel, use *Convolution* first.

The Layer Table
---------------

Both tools use a table in which each row is one layer. Row 1 is the base image, and it sets the field of view
of the picture. Each next row goes on top of the rows above it, for images and for contours. An image with an
**Alpha** of 1.0 hides the layers under it. Thus put a **Contour** row after the images that must show its
lines.

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Column
     - Function
   * - **#**
     - The row number. Type a new number, or drag the **=** of a row, to change the order
   * - **Mode**
     - **Image** (a colormap) or **Contour** (lines). Row 1 is always an **Image**
   * - **Color**, **Line Style**, **Thickness**
     - The lines of a **Contour** row. The line style is solid, dashed, dotted, or dashdot
   * - **Levels (σ)**, **Sigma**
     - The levels of a **Contour** row, as in **Plot Contour**. The first levels are ``3, 5, 10``
   * - **Colormap**, **Scale**
     - The colors of an **Image** row
   * - **Alpha**
     - The opacity of the layer, from 0.1 to 1.0
   * - **Shift RA (")**, **Shift Dec (")**
     - A move of the layer to the east and to the north, in arcseconds (see below)
   * - **Rotation**
     - The angle of the whole picture (see below)
   * - **View**
     - Double-click to draw this row alone in a new window

Set **Rotation** in row 1. A positive angle is clockwise. The boxes of the other rows are grey and show the same
angle, because all layers turn together. The rotation turns only the picture, so no pixel value changes.

**Shift RA** and **Shift Dec** move a layer in the picture only. The file and the pixel values do not change. A
picture with a shift gives the values in its lower left corner. The values are angles on the sky: if you have a
difference of two RA coordinates, multiply it by cos(Dec) first. If two images have an offset, compare their
coordinate keywords with **Header**. A pointing offset between two instruments is corrected with these cells.
On an image with north up, east is to the left. A shift in the table does not change Convolution or the
rotational diagram.

A new row starts with an **Alpha** of 1.0 for row 1, 0.5 for another **Image** row, and 0.8 for a **Contour**
row. Each mode keeps its own value, and the value stays with the row when you move it. A lower **Alpha** on
row 1 shows the white of the figure through it. In **Batch Superimposition**, row 1 starts with the ``magma``
colormap and the other **Image** rows with ``hot``.

A **Contour** row cannot become row 1. You also cannot remove row 1 while row 2 is a **Contour** row. The
trash button at the end of a row removes it. A cell that a mode does not use shows a dash. A ``NaN`` pixel of an
image is empty and shows the layer below it. The **Sigma** cell is not used when every level has ``%``. The
**Rotation** value stays with row 1 when you move the rows.

- In **Pair Superimposition**, each row can have a shift, also row 1. The cells start as the shift of the panel,
  and the value in the cell replaces it
- In **Batch Superimposition**, row 1 does not move, so a row with a shift cannot become row 1. In the lower left
  corner, ``Row 2`` is a shift from the table, and ``Row 2 image`` is a `Coordinate Shift`_ that the file has.
  The two add together, so do not type one correction in both places

**View** shows the row on its own sky coordinates, with its **Alpha** and its shift, so all of its image shows.
It does not use the field or the angle of row 1, except in the **View** of row 1. An **Image** row shows its
image with its own colormap and scale. A **Contour** row shows only the lines on an empty frame. The pictures
of **View** and **Produce** have RA and Dec labels, but no grid lines.

**Produce** stops if a row has no sky area in common with row 1. **Produce** and **View** stop if a contour
level is outside the data of its image.

Pair Superimposition
--------------------

**Pair Superimposition** overlays the images of the two panels. It does not change the panels.

1. Load an image with sky coordinates in each panel
2. Click **Pair Superimposition**. Row 1 is the **Left** image, and row 2 is the **Right** image. The
   **Rotation** and **Shift** cells start as the rotation and the shifts of the panels
3. Set the rows. To draw a row as lines, change its **Mode** to **Contour**. **Add Row** adds another layer
   from one of the two panels. Row 1 is always the **Left** image
4. Click **Produce**. The picture opens in a new window. Its toolbar saves it

The contours, colormaps, and scales of the panels are not used in the picture. To draw contour lines, use a
**Contour** row. A row cannot use a contour file. **Produce** and
**View** use the images that the panels have when you click, so the table can stay open while you load another
image.

This example has the S(5) map as the base, and the S(1) map as contours. This is its table:

.. image:: ../_static/2d_superimposition_table.png
   :alt: The Pair Superimposition table with the left image as row 1 and the right image as contours in row 2
   :align: center
   :width: 100%

.. figure:: ../_static/2d_superimposition_row1.png
   :alt: The S(5) Area map alone
   :align: center
   :width: 60%

   **View** of row 1: the S(5) map.

.. figure:: ../_static/2d_superimposition_row2.png
   :alt: The contour lines of the S(1) Area map alone
   :align: center
   :width: 60%

   **View** of row 2: the contours of the S(1) map.

.. figure:: ../_static/2d_superimposition_result.png
   :alt: The S(5) map with the red contours of the S(1) map on top
   :align: center
   :width: 60%

   The result of **Produce**.

Batch Superimposition
---------------------

**Batch Superimposition** overlays any number of files. It does not change the two panels.

1. Click **Batch Superimposition**
2. Click **+ Add FITS Files** and select the files. Each file must be a 2D image with sky coordinates, and
   becomes an **Image** row. A message names each file that is not added. A rotation from a panel is not used,
   so save the rotated image as a FITS file first
3. Set the rows. To draw a file as lines, change its **Mode** to **Contour**
4. Click **Produce**. The picture opens in a new window. Its toolbar saves it

To draw one file as an image and as contours, add the file two times. The color bar of the picture belongs to
row 1.

The **Colormap** list also has **Pure Red**, **Pure Green**, and **Pure Blue**, which go from black to one
color. **Reds**, **Greens**, and **Blues** are different: they go from near white to a dark shade. The layers
mix by their **Alpha**, so a picture of three such layers is not a true RGB composite.

Convolution
===========

Convolution gives images of one field the same spatial resolution and the same pixel grid. Do this before you
compare two maps pixel by pixel, for example two H₂ lines.

Requirements
------------

- Each image is from **MIRI** or **NIRSpec**
- Each image is a flux per pixel (for example erg/s/cm²) or a surface brightness (for example MJy/sr)
- Each header has a pixel scale
- The images overlap on the sky
- Each image has a line wavelength. The application reads ``LINEWAVE``, or uses the middle of ``LAMMIN`` and
  ``LAMMAX``. The Gaussian map export and the rotational diagram **Save Maps** write these. If a file has
  neither, such as a Flux Map file, the application asks for the wavelength

The **reference** is the image with the longest wavelength. Its resolution and pixel grid are the target. Its
PSF must be larger than the PSF of each other image. If it is not, the convolution stops with an error. Two
images with the same wavelength cannot be convolved. This can also occur for a MIRI image and a NIRSpec image
near 5 µm, because the two instruments have different PSF sizes.

Pair Convolution
----------------

1. Load one image in each panel
2. In the **Convolution** group, click **Pair Convolution**
3. Check the table. It shows the wavelength, file, pixel scale, original PSF, and kernel width of each image. It
   marks the reference and gives the output grid. **Run Map** and **Convolve Maps** of the rotational diagram
   show the same table
4. Click **Convolve**. The result opens in a new window, with the flux audit under the map. The **Colormap**
   list and the **Scale** button change how the map looks
5. To keep the result, click **Save FITS**. The file has the image and a ``COVERAGE`` extension

Batch Convolution
-----------------

1. In the **Convolution** group, click **Batch Convolution**
2. Click **+ Add FITS Files** and select two or more files
3. Click **Process & Download ZIP**, and select the path of the ``.zip`` file
4. Check the table, then click **Convolve**

The ZIP file has one ``matched_<name>.fits`` file for each input, all on the same grid. The reference is not
smoothed. The result keeps the unit of the image that was convolved.

Messages
--------

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Message
     - What to do
   * - **Unsupported Instrument**
     - Use MIRI or NIRSpec images only
   * - **Unsupported BUNIT**
     - Use a flux per pixel or a surface brightness
   * - **Missing Pixel Scale**
     - The header needs a ``CDELT`` or ``CD`` pixel scale
   * - **No Sky Overlap**
     - Use images of the same field. **Batch Convolution** lists the pairs that share no sky, so you can remove
       the file that is off the field
   * - Same wavelength
     - There is nothing to convolve

The Flux Audit
--------------

At the end, the application shows the output total divided by the input total:

- A ratio near 1 (within about 1%) means that the flux is conserved
- A lower ratio usually means that part of the image is outside the grid of the reference
- A ratio near 0 means that the two images have almost no overlap
- A small difference can also come from ``NaN`` pixels at the edge of an image

How the Convolution Works
-------------------------

The application treats each PSF as a Gaussian with this FWHM, where :math:`\lambda` is in µm:

- MIRI: :math:`\mathrm{FWHM}\,('') = 0.033\,\lambda + 0.106`
- NIRSpec: :math:`\mathrm{FWHM}\,('') = 0.1\,(0.0314\,\lambda^2 + 0.0197\,\lambda + 1.5167)`, an approximate fit

For each image except the reference:

1. The width of the Gaussian kernel is
   :math:`\sigma = \sqrt{\sigma_\mathrm{ref}^2 - \sigma_\mathrm{image}^2}`
2. ``astropy.convolution.convolve_fft`` convolves the image with the normalized kernel. ``NaN`` pixels are
   filled in for the calculation, then set to ``NaN`` again
3. ``reproject_exact`` puts the result on the grid of the reference, and conserves the flux

``COVERAGE`` gives the fraction of each output pixel that the input image covers, from 0 to 1.

.. note::

   - The real JWST PSF is not a Gaussian, so the match of the resolution is approximate
   - A pixel with the value 0 becomes ``NaN``, also in the reference
   - A convolved value below the smallest input value becomes ``NaN``
   - At the edge of the data, a ``NaN`` pixel adds no flux to an output pixel that it partly covers. Thus
     these edge pixels can be too low

The rotational diagram **Convolve Maps** and **Run Map** use the same method.

Example: the S(5) map (MIRI ch1-long, 6.9 µm) convolved to the resolution of the S(1) map (ch3-long,
17 µm). The table shows both images before the convolution:

.. image:: ../_static/2d_convolution_table.png
   :alt: The Convolve table with the two images, their pixel scales, PSF sizes, and kernel
   :align: center
   :width: 100%

The S(5) map before and after the convolution, on the same part of the sky. After it, the map has the larger
pixels and the lower resolution of the S(1) map:

.. list-table::
   :widths: 50 50

   * - .. figure:: ../_static/2d_convolution_original.png
          :alt: The original S(5) map with small pixels

          Before: the original S(5) map.
     - .. figure:: ../_static/2d_convolution_result.png
          :alt: The convolved S(5) map with larger pixels and a smoother source

          After: the convolved S(5) map.

Regions
=======

Each panel has the same region tools as the main window (:doc:`selecting_regions`): **Point**, **Rectangle**,
**Ellipse**, **Freehand**, **Edit shape**, **Clear**, the **Region** menu, and **Save**.

**Copy Selection** is different here. The two images can have different pixel grids, so the application copies
a region by its sky position. A rectangle can become a turned polygon on the other panel. Without sky
coordinates, it copies the pixel positions.

Using the API
=============

The tools of the 2D viewer have functions with the name of the button. The code on this page comes from the
notebook ``notebooks/api_tutorial.ipynb``, which runs on the sample data in ``docs_data/``. The page
:doc:`api_tutorial` explains the first lines that every example needs. The maps are Gaussian Area maps of H2 lines
of HH30, in ``docs_data/maps/area/``. The examples of a section continue the examples above them.

**Load 2D FITS**

``load_image`` gives the image, its header, and the ``COVERAGE`` extension if the file has one.

.. literalinclude:: ../_snippets/load_image.py
   :language: python

**Rotate and Save FITS**

``rotate_image`` turns the image and its sky coordinates together, as **Rotate** does. It turns
counter-clockwise, as the window does at the start. Give ``clockwise=True`` for the other direction. It turns the
image that you give it. If you give it a rotated image, the new angle adds to the angle in the header.
``save_image_fits`` is **Save FITS**.

.. literalinclude:: ../_snippets/rotate_image.py
   :language: python

**Shift**

``shift_image`` is **Shift**. The pixels do not change, so it takes only the header and gives a new header.

.. literalinclude:: ../_snippets/shift_image.py
   :language: python

**Contours**

``plot_contours`` is **Plot Contour**, with the same two types of level. ``save_contours`` saves the lines with
their sky coordinates, and ``more_sets`` adds the contours of other images to the same file. ``load_contours``
is **Load Contour**. ``save_slice`` is the **Save** button of a panel, and ``save_region`` and ``load_region``
also take an image from ``load_image``.

.. literalinclude:: ../_snippets/contours.py
   :language: python

``docs_data/maps/contour.txt`` is a contour file of the S(5) map. Its lines go on the S(6) map, which has a
different grid:

.. literalinclude:: ../_snippets/contour_file.py
   :language: python

**Batch Convolution**

``batch_convolution`` is **Batch Convolution**. ``save_convolved_maps`` writes the ZIP file. The printed ratios
are the flux audit.

.. literalinclude:: ../_snippets/batch_convolution.py
   :language: python

.. literalinclude:: ../_snippets/batch_convolution.out.txt
   :language: text
   :caption: Output

**Superimposition**

``superimpose`` is **Produce** of **Batch Superimposition**. Row 1 is the base image. It gives the matplotlib
figure. ``ra_shift`` and ``dec_shift`` of a row are **Shift RA** and **Shift Dec**.

.. literalinclude:: ../_snippets/superimpose.py
   :language: python
