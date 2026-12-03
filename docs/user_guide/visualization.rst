==============
Visualization
==============

IFU Analyzer provides powerful visualization tools to explore and display your data effectively. Learn how to customize the appearance and interact with your data.

Display Options
===============

**Intensity Map Display**

The main intensity map shows a 2D projection of your 3D data cube:

- Each pixel represents a spatial location (spaxel)
- Color shows intensity at the current wavelength
- Wavelength: click **Set Left Slice** or **Set Right Slice**, then click on the spectrum to choose the
  wavelength of that slice

**Spectrum Panel Display**

The spectrum panel shows 1D data:

- X-axis: Wavelength, in the unit of the cube
- Y-axis: Flux. For a cube in MJy/sr, it is in Jy. The slices stay in MJy/sr

**RA and Dec Grid**

The grid is on when a cube loads. The **Grid** button in the side column of a slice hides or shows
it. It needs complete sky coordinates in the FITS header.

Color Scales
============

Different scales emphasize different aspects of your data. Click the **Scale** icon
on a slice to open the "Scale and Color Range" dialog. There you choose the scale and
the color range. Each slice has its own settings. The same slice rendered with each
scale:

.. image:: /_static/scale_comparison.png
   :alt: The same MIRI slice rendered with the Linear, Log, and two Power scales

**Linear Scale** (Default)

- Direct mapping: intensity → color
- Best for: Data without extreme value ranges

**Logarithmic Scale**

- Scale: intensity → log(intensity)
- Best for: Wide dynamic range
- Emphasizes: Faint features

**Power Scale**

- Scale: normalized intensity raised to a power, called gamma
- You set the gamma value in the dialog. Gamma must be above 0
- A gamma below 1 brightens faint features. A gamma above 1 emphasizes bright features
- Best for: Custom emphasis

**Color Range**

The color range sets which intensity values map to the ends of the color bar. Choose one mode:

- **Absolute**: type a lower and an upper value. A blank box uses the minimum or the
  maximum of the image
- **Percentile**: use percentiles of the image pixels, for example to ignore a few very bright pixels.
  The bar then runs from 0 to 100. Drag the two handles, or type the lower and upper
  percentile. The vmin and vmax boxes show the resulting values and you cannot edit them

To use the same scale and range on the other slice, click the **Copy** icon and choose
**Copy Scale/Range**.

Colormaps
=========

Colormaps control how intensity is mapped to colors on slices. IFU Analyzer includes many options.

**Changing Colormaps**

1. Click the **Colormap** icon in the column of buttons beside the slice
2. Select a colormap from the list. The bar below the list shows a preview
3. Click **OK** to apply it to the slice

.. image:: /_static/colormap_dialog.png
   :alt: The Select Colormap dialog, showing the colormap list and preview bar

Zoom Controls
=============

**Zooming In**

1. Select magnifying glass icon under the figure.
2. Drag from corner to opposite corner.
3. Click on the Home icon to revert.

Exporting Visualizations
=========================

**Save Current View as Image**

1. Click on the Save icon under the figure.
2. Specify filename.
3. Save.