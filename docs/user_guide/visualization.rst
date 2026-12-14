=============
Visualization
=============

This page tells you how to change the display of your data.

Display Options
===============

**Intensity Map Display**

An intensity map is a 2D view of your 3D data cube:

- Each pixel is one spatial location (spaxel)
- The color shows the intensity at the current wavelength
- To set the wavelength of a slice, click **Set Left Slice** or **Set Right Slice**. Then click on the
  spectrum

When the pointer is on a slice, **Cursor Info** next to the slice shows the pixel, its RA and Dec, and its
value:

.. image:: /_static/visualization_cursor.png
   :alt: Two NIRSpec slices, with the Cursor Info of pixel (22, 10) next to the left slice

**Spectrum Panel Display**

The spectrum panel shows 1D data:

- X-axis: wavelength, in the unit of the cube
- Y-axis: flux. For a cube in MJy/sr, the flux is in Jy. The slices stay in MJy/sr

.. image:: /_static/visualization_spectrum.png
   :alt: The spectrum of a NIRSpec G395H cube, flux in Jy against wavelength in micrometers

**RA and Dec Grid**

The grid is on when a cube loads. To hide or show it, click the **Grid** button in the column of buttons
beside the slice. The grid needs complete sky coordinates in the FITS header. Without them, the button is off.

Color Scales
============

Different scales make different parts of your data easier to see. Click the **Scale** icon of a slice to
open the "Scale and Color Range" window. In this window, you select the scale and the color range. Each slice
has its own settings. The image shows one slice with different scales:

.. image:: /_static/scale_comparison.png
   :alt: The same NIRSpec slice with the Linear scale, the Log scale, and the Power scale with gamma 0.5

**Linear Scale** (default)

- The color changes in direct proportion to the intensity
- Use it for data without very large differences in intensity

**Logarithmic Scale**

- The color changes with the logarithm of the intensity
- Use it for data with a wide dynamic range
- It makes faint features easier to see

**Power Scale**

- The application raises the normalized intensity to a power, called gamma
- You set gamma in the window. Gamma must be more than 0
- A gamma less than 1 makes faint features brighter. A gamma more than 1 makes bright features stronger

**Color Range**

The color range sets the intensity values at the two ends of the color bar. Select one mode:

- **Absolute**: Type a lower value and an upper value. An empty box uses the minimum or the maximum of the
  image
- **Percentile**: Use percentiles of the image pixels, for example to ignore some very bright pixels. The bar
  goes from 0 to 100. Drag the two handles, or type the lower and upper percentiles. The vmin and vmax boxes
  show the values, and you cannot edit them

To use the same scale and range on the other slice, click the **Copy** icon and select **Copy Scale/Range**.

Colormaps
=========

A colormap sets the color of each intensity value. The list has colorblind-friendly colormaps, for example
``viridis`` and ``cividis``.

**Changing Colormaps**

1. Click the **Colormap** icon in the column of buttons beside the slice
2. Select a colormap from the list. The bar below the list shows a preview
3. Click **OK** to apply the colormap to the slice

Zoom Controls
=============

**Zooming In**

1. Click the magnifying glass icon below the figure
2. Drag from one corner to the opposite corner
3. To go back, click the Home icon

Exporting Visualizations
=========================

**Save the Current View as an Image**

1. Click the Save icon below the figure
2. Type a file name
3. Click **Save**
