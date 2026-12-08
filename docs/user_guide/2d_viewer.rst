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

.. image:: ../_static/2dslice_normal.png
   :alt: 2D viewer with an image loaded, WCS grid, colorbar, and stats panel
   :align: center
   :width: 70%

RA and Dec Grid
---------------

The grid is on when the header has complete sky coordinates. To hide or show it, click the **Grid** button.
The grid labels give RA and Dec as angles in degrees, arcminutes, and arcseconds.

An image with incomplete sky coordinates shows in pixels, and a message tells you what is missing. The tools
that need sky positions do not work with that image.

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

.. image:: ../_static/2d_colormap_dialog.png
   :alt: The Select Colormap dialog showing available colormaps
   :align: center
   :width: 35%

Header
------

**Header** lists the keywords of the image. The window also lists every HDU of the file. If you select an HDU
that holds a 2D image, the panel shows that image.

.. image:: ../_static/2d_header_viewer.png
   :alt: The FITS Header dialog showing WCS and metadata keywords
   :align: center
   :width: 50%

Image Rotation
==============

1. Click the **Rotate** button in the column of buttons beside the panel
2. Set the **Angle** and the **Direction** (**Counter-Clockwise** or **Clockwise**)
3. Click **Rotate**

**Revert** puts the image back as you loaded it. A line under the statistics shows the total rotation.
**Save FITS** records this angle in the header (``IFUAROT``, positive is clockwise), so the line shows it when
you open the file again. The image needs complete sky coordinates.

.. image:: ../_static/2dslice_rotateCCW90.png
   :alt: The same slice after a 90 degree counter-clockwise rotation
   :align: center
   :width: 55%

The application changes the image and its sky coordinates together, so each position on the sky stays correct:

- The array becomes larger to hold the turned image. The new pixels are ``NaN``
- The coordinate matrix (``CD`` or ``PC``) turns, and the reference pixel (``CRPIX``) moves with the image
- Each rotation starts from the loaded image, so two rotations of 30° give the same result as one of 60°

.. note::

   A rotation by 90°, 180°, or 270° only moves the pixels. A rotation by any other angle interpolates the pixel
   values. Do not use such an image for a flux total.

A rotation removes the region and the contours of the panel. To keep the result, click **Save FITS**.

Coordinate Shift
================

The sky coordinates of two instruments can disagree by a small angle, for example those of MIRI and NIRSpec.
A shift corrects the coordinates of an image. The pixels and their values do not change, so the picture does not
move.

1. Click the **Shift** button in the column of buttons beside the panel
2. Type **RA (to the east)** and **Dec (to the north)**, in arcseconds
3. Click **Shift**

Each value is an angle on the sky. If you have a difference between two RA coordinates, multiply it by
:math:`\cos(\mathrm{Dec})` first.

A line under the rotation shows the total shift, and new values add to it. **Revert** puts back the coordinates
that the image had when you loaded it. The image needs complete sky coordinates.

**Pair Superimposition**, **Pair Convolution**, and a contour from the other image use the new coordinates. A
shift removes the items that the old coordinates placed:

- The region and the contours of the panel
- A superimposition on a panel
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
keep the line colors.

The values in the file are separated by commas:

.. code-block:: text

   # IFU Analyzer 2D - Contour Export
   # Image: jw01282-c1024_t029_miri_ch1-long_s3d_gaussian_area_map_H2_S5.fits
   # Map: Area (AUC)
   # Level unit: erg s-1 cm-2
   # A blank line separates two contour lines.
   # level, x_pixel, y_pixel, RA_deg, Dec_deg
   5.384847e-18, 17.1140, 1.8860, 67.90620360, 18.20628676
   5.384847e-18, 17.2131, 2.0000, 67.90619984, 18.20629088
   ...

   5.384847e-18, ...

Each row is one point of a line, and a blank line ends a line. A file from an earlier version has no blank
lines. For such a file, **Load Contour...** starts a new line where two points are more than 5 pixels apart.

Another tool can use the pixel positions or the RA and Dec. If the contours
come from different images, each group of rows has its own ``Image``, ``Map``, and ``Level unit`` lines
before it, because the levels can have different units.

**Load Contour...** reads such a file and asks for the line color. It puts the lines on the panel by their sky
positions, so the image can have a different pixel grid. If the file or the panel has no sky coordinates, the
application uses the saved pixel positions and tells you.

Superimposition
===============

Superimposition draws several layers in one picture. The **Superimposition** group has
**Pair Superimposition**, **Clear Superimposition**, and **Batch Superimposition**.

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
     - The lines of a **Contour** row
   * - **Levels (σ)**, **Sigma**
     - The levels of a **Contour** row, as in **Plot Contour**. The first levels are ``3, 5, 10``
   * - **Colormap**, **Scale**
     - The colors of an **Image** row
   * - **Alpha**
     - The opacity of the layer, from 0.1 to 1.0
   * - **Shift RA (")**, **Shift Dec (")**
     - A move of the layer to the east and to the north, in arcseconds (see below)
   * - **Rotation**
     - The angle of the whole picture, in **Batch Superimposition** only (see below)
   * - **View**
     - Double-click to draw this row alone in a new window

In **Batch Superimposition**, set **Rotation** in row 1. A positive angle is clockwise. The boxes of the other
rows are grey and show the same angle, because all layers turn together. The angle stays when you move the
rows. The rotation turns only the picture, so no pixel value changes. In **Pair Superimposition**, turn the base
image with the **Rotate** button of its panel.

**Shift RA** and **Shift Dec** move a layer in the picture only. The file and the pixel values do not change.
Row 1 does not move, so a row with a shift cannot become row 1. A picture with a shift gives the values in its
lower left corner. ``Row 2`` is a shift from the table, and ``Row 2 image`` is a `Coordinate Shift`_ of the
image itself. The two add together, so do not type one correction in both places.

**View** shows the row on its own sky coordinates, with its **Alpha** and its shift, so all of its image shows.
It does not use the field or the angle of row 1, except in the **View** of row 1.

**Produce** stops if a row has no sky area in common with row 1. **Produce** and **View** stop if a contour
level is outside the data of its image.

Pair Superimposition
--------------------

1. Load an image with sky coordinates in each panel
2. Click **Pair Superimposition**. The table starts with the left image as the base and the right image on top
3. If necessary, click **Add Row** to add another layer from one of the two images
4. Click **Produce**. The layers appear on the panel of row 1, and the grid of that panel turns off. The
   **Grid** button turns it on again. The **Alpha** of row 1 makes the panel image transparent

**Produce** hides the contours of that panel, so the picture shows only the rows of the table. To draw contour
lines, add a **Contour** row. The region of the panel stays on top of the layers. **Produce** and **View** use the
images that the panels show when you click, so the table can stay open while you load, rotate, or shift an image.

**Clear Superimposition** removes the layers, gives the panel image its full opacity, and shows its contours
again. A new colormap or scale on that panel does the same. A rotation, a shift, or a new image also removes the
layers.

Batch Superimposition
---------------------

**Batch Superimposition** overlays any number of files. It does not change the two panels.

1. Click **Batch Superimposition**
2. Click **+ Add FITS Files** and select the files. Each file must be a 2D image with sky coordinates, and
   becomes an **Image** row
3. Set the rows. To draw a file as lines, change its **Mode** to **Contour**
4. Click **Produce**. The picture opens in a new window. Its toolbar saves it

To draw one file as an image and as contours, add the file two times. The color bar of the picture belongs to
row 1.

The **Colormap** list also has **Pure Red**, **Pure Green**, and **Pure Blue**, which go from black to one
color. The layers mix by their **Alpha**, so a picture of three such layers is not a true RGB composite.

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
3. Check the table. It shows the wavelength, file, pixel scale, original PSF, and kernel width of each image
4. Click **Convolve**
5. Save the result, a FITS file with the image and a ``COVERAGE`` extension

Batch Convolution
-----------------

1. In the **Convolution** group, click **Batch Convolution**
2. Click **+ Add FITS Files** and select two or more files
3. Click **Process & Download ZIP**, and select the path of the ``.zip`` file
4. Check the table, then click **Convolve**

The ZIP file has one ``matched_<name>.fits`` file for each input, all on the same grid. The reference is not
smoothed.

The Flux Audit
--------------

At the end, the application shows the output total divided by the input total:

- A ratio near 1 (within about 1%) means that the flux is conserved
- A lower ratio usually means that part of the image is outside the grid of the reference
- A ratio near 0 means that the two images have almost no overlap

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

Example: MIRI ch1-long and ch2-long, both in log scale.

.. image:: ../_static/miri_ch1_long.png
   :alt: MIRI ch1-long flux map on its own original pixel grid, log scale
   :align: center
   :width: 55%

.. image:: ../_static/miri_ch2_long.png
   :alt: MIRI ch2-long flux map on its own original pixel grid, log scale
   :align: center
   :width: 55%

After **Pair Convolution**, the ch1-long map has the resolution and the grid of the ch2-long map:

.. image:: ../_static/miri_ch1_ch2_long.png
   :alt: ch1-long after Pair Convolution, on the grid of ch2-long, log scale
   :align: center
   :width: 55%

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
:doc:`api_tutorial` explains the first lines that every example needs. The maps are the Gaussian Area maps of the
seven H2 lines of HH30, in ``docs_data/maps/area/``. The examples of a section continue the examples above them.

**Load 2D FITS**

``load_image`` gives the image, its header, and the ``COVERAGE`` extension if the file has one.

.. literalinclude:: ../_snippets/load_image.py
   :language: python

**Rotate and Save FITS**

``rotate_image`` turns the image and its sky coordinates together, as **Rotate** does. It turns
counter-clockwise, as the window does at the start. Give ``clockwise=True`` for the other direction.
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
