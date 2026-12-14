============
GUI Overview
============

The main window has two slice panels, Left and Right, and one spectrum panel below them. When you set a
slice or select a region on one side, only the analysis and the spectrum tab of that side change.

Main Window Layout
==================

.. image:: /_static/gui_overview.png
   :alt: The main Cube Explorer window, showing the Left/Right slice panels, tool group toolbar, and spectrum panel with display controls

The main window has these parts:

- The Left and Right intensity maps at the top. Each map has its statistics (min, max, mean, sum, std) and
  a cursor readout
- The **Gaussian Fit**, **Continuum Fit**, and **Lines & Fit** tool groups below the maps
- The spectrum panel at the bottom, with its controls and the plot

**1. Top Bar**

The top bar has three sets of buttons. Thin lines separate the sets.

- **Load Cube**: Load a FITS data cube. The application finds the instrument from the header. 2D images open
  in the 2D viewer, not in this window
- **Header**: Show the FITS header of the loaded file
- **Refresh** (arrow icon): The application asks "Reset the view?". If you confirm, it clears all plots,
  region selections, normalization, and Gaussian fits. Then it loads the spectrum again from the original data
- **New window** (icon): Open a second, independent Cube Explorer window
- **Load Spectrum**: Work on one spectrum from a file, with no cube. If this window already shows data, the
  spectrum opens in a new window (:doc:`loading_data`)
- **2D**: Open the :doc:`2D FITS Dual Viewer <2d_viewer>`
- **Rotational Diagram**: Open the :doc:`rotational diagram analyzer <rotational_diagram>`

The name of the loaded instrument shows at the right end of the bar.

**2. Slices**

The two slice panels show the cube at the selected Left and Right wavelengths:

- **Intensity map**: The flux of each pixel as a color, with statistics
- **Region selection**: Each slice has its own column of icon buttons:

  - **Point**, **Rectangle**, **Ellipse**, **Freehand**: the four shape tools
  - **Edit shape**: move or resize the region
  - **Clear**: remove the region
  - **Grid**: show or hide the RA and Dec grid
  - **Colormap**: select a colormap
  - **Scale**: select the scale (Linear, Log, or Power) and the color range
  - **Copy** (menu): copy the selection, the colormap, or the scale and range from the other slice
  - **Region** (menu): save or import a region as sky coordinates
  - **Save**: save the slice as a FITS file

Put the cursor on an icon to read its tooltip (:doc:`selecting_regions`).

**Screen Split**

The window has two parts. The slices are on top. The tool groups and the spectrum are below. Drag the
divider between them to change their heights. The divider stops at the smallest height of each part, so you
cannot close a part. With tall slices, the buttons of a slice are in one column. With shorter slices, the
buttons are in two columns. Double-click the divider to put it back. Until you move the divider, it stays at its
start position, also when you change the size of the window.

**3. Spectrum Panel**

This panel shows the 1D spectrum, with flux and wavelength axes. Two rows of controls are above the plot.
The first row has the tool groups, which you can open and close. The second row has the display controls,
which always show.

*Tool Groups (first row)*

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Group
     - What it does
   * - **Gaussian Fit**
     - Fit lines, set noise regions, make parameter maps of the full cube, and load a saved fit
       (**Load Fit**)
   * - **Continuum Fit**
     - Fit and subtract the continuum of the spectrum, automatically or from your own anchor points
       (**Integrated Spectrum**). Or fit every pixel and save the continuum cubes (**Pixel-by-Pixel**)
   * - **Lines & Fit**
     - Set the wavelength range (λ min and λ max, in µm). Get HITRAN lines or import your own lines, show
       them on the spectrum, and mark contaminating lines. Then run Multi-Gauss or Flux Map. **Load Fits**
       loads a saved Multi-Gaussian fit

*Display Controls (second row)*

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Control
     - What it does
   * - **Set Left Slice / Set Right Slice**
     - Click the button, then click on the spectrum to set the wavelength of that slice. Click the button
       again to stop. You can also type a wavelength in the box next to the button
   * - **Full / Left Region / Right Region tabs**
     - Select the spectrum to show. The Full tab shows the spectrum of the whole cube. Each region tab shows
       only the region of its side. A region tab is empty if its side has no region
   * - **Show Left / Show Right**
     - On the Full tab, draw the Left or Right region spectrum over the Full spectrum
   * - **Normalize**
     - Divide every spectrum by the peak of the Full spectrum
   * - **Self-Normalize Left / Self-Normalize Right**
     - Divide the spectrum of that side by its own peak. This works with Normalize on or off. Use it to
       study the line shape of a region
   * - **Preview Shift / Apply Shift**
     - Preview a Doppler shift on the spectrum of the active tab, then apply it. Click the button again to
       cancel the preview or to remove the shift (:doc:`spectrum_display`)
   * - **Error bars**
     - Draw the flux error of each point. This box shows only after you load a spectrum that has an error
       column
   * - **Save Spectrum**
     - Save the spectrum of the active tab as a text file (:doc:`spectrum_display`)
   * - **Show** (menu)
     - Show or hide groups of lines on the spectrum plot, and the legend box (:doc:`spectrum_display`)

Getting Help
============

Every button has a tooltip. Put the cursor on a button to read it.

Next Steps
==========

Each tool group has its own page:

1. :doc:`gaussian_fitting_1d` and :doc:`gaussian_fitting_cube` for the **Gaussian Fit** group
2. :doc:`continuum_subtraction` for the **Continuum Fit** group
3. :doc:`rotational_diagram` for the **Rotational Diagram** button in the top bar
4. :doc:`multi_gaussian_fit` and :doc:`flux_map` for the **Lines & Fit** group
5. :doc:`selecting_regions` and :doc:`spectrum_display` for the display controls
