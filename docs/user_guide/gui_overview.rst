============
GUI Overview
============

The main window is built around two mirrored slice panels, Left and Right, that drive one
shared spectrum panel below them -- setting a slice or selecting a region on either side
updates that side's own analysis and spectrum tab independently of the other.

Main Window Layout
==================

.. image:: /_static/gui_overview.png
   :alt: The main Cube Explorer window, showing the Left/Right slice panels, tool group toolbar, and spectrum panel with display controls

The main window has the Left and Right intensity maps at the top, each with its
own running stats (min/max/mean/sum/std) and cursor readout; the Gaussian Fit / Continuum Fit /
Lines & Fit tool groups in the bar below them; and the spectrum panel with its Set Slice / tab /
Normalize / Shift controls and plot at the bottom.

**1. Top Bar** (Top)

The top bar has three sets of buttons. Thin lines separate the sets.

- **Load Cube**: browse for and load a FITS data cube; the instrument is
  auto-detected from the header. 2D images open in the 2D viewer, not here
- **Header**: view the FITS header of the loaded file(s)
- **Refresh** (arrow icon): asks "Reset the view?" first. If you confirm, it clears every
  plot, region selection, normalization, and Gaussian fit, then reloads the spectrum from
  the original data
- **New window** (icon): open a second, independent Cube Explorer window
- **Load Spectrum**: work on one spectrum from a file, with no cube. It opens in a new window if this
  one already shows data (:doc:`loading_data`)
- **2D**: open the :doc:`2D FITS Dual Viewer <2d_viewer>`
- **Rotational Diagram**: open the :doc:`rotational diagram analyzer <rotational_diagram>`

The name of the loaded instrument shows at the right end of the bar.

**2. Slices** (Top Center)

Displays the currently selected wavelength left and right slices:

- **Intensity Map**: Color-coded flux data with statistics
- **Region Selection**: Select a region of a slice for analysis. Each slice has its own
  column of icon buttons:

  - **Point**, **Rectangle**, **Ellipse**, **Freehand**: the four shape tools
  - **Edit shape**: drag or resize the placed region
  - **Clear**: remove the region
  - **Grid**: show or hide the RA and Dec grid
  - **Colormap**: choose a colormap
  - **Scale**: choose the scale (Linear, Log, or Power) and the color range
  - **Copy** (menu): copy the selection, the colormap, or the scale and range from the
    other slice
  - **Region** (menu): save or import a region as sky coordinates
  - **Save**: save the slice as a FITS file

Hover over an icon to read its tooltip (:doc:`selecting_regions`).

**Screen Split**

The window has two parts: the slices on top, and the tool groups and the spectrum below. Drag the
divider between them to change their heights. The divider stops at the smallest height of each part, so
you cannot close either one. With tall slices, the buttons of a slice are in one column. With shorter
slices, they are in two columns. Double-click the divider to put it back.

**3. Spectrum Panel** (Bottom Center)

Shows the 1D spectrum, with its axes in flux and wavelength. Two rows of
controls sit above the plot: a row of collapsible analysis tool groups, and
a row of display/navigation controls that are always visible.

*Tool Groups (top row)*

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Group
     - What it does
   * - **Gaussian Fit**
     - Fit lines, mark noise regions, build full-cube parameter maps, and load a saved fit
       (**Load Fit**)
   * - **Continuum Fit**
     - Fit and subtract the continuum of the spectrum, automatically or from custom anchor
       points (**Integrated Spectrum**), or fit every pixel and save the continuum cubes
       (**Pixel-by-Pixel**)
   * - **Lines & Fit**
     - Set the wavelength range (λ min and λ max, in µm). Fetch HITRAN lines or
       import your own, show them on the spectrum, mark contaminating lines, then
       run Multi-Gauss or Flux Map. **Load Fits** loads a saved Multi-Gaussian fit

*Display Controls (bottom row)*

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Control
     - What it does
   * - **Set Left Slice / Set Right Slice**
     - Click the button, then click on the spectrum to set the wavelength of that slice. Click the
       button again to stop. You can also type a wavelength in the box next to the button
   * - **Full / Left Region / Right Region tabs**
     - Switch which spectrum is displayed. Full always shows the whole
       cube's spectrum; Left Region and Right Region each show only that
       side's own selected region (nothing, if no region is selected there)
   * - **Show Left / Show Right**
     - While on the Full tab, overlay the Left and/or Right selection's own
       spectrum on top of the Full spectrum for comparison
   * - **Normalize**
     - Divide every displayed spectrum by the Full spectrum's own peak
   * - **Self-Normalize Left / Self-Normalize Right**
     - Normalize that side to its own peak, with Normalize on or off, useful
       for studying a region's line shape independent of its contribution to
       the total
   * - **Preview Shift / Apply Shift**
     - Preview a Doppler shift on the active tab's spectrum, then apply it. Click the button
       again to cancel the preview or to revert the shift (:doc:`spectrum_display`)
   * - **Error bars**
     - Draw the flux error of each point. This box shows only after you load a spectrum that has an
       error column
   * - **Save Spectrum**
     - Save the spectrum of the active tab as a text file (:doc:`exporting_data`)
   * - **Legend**
     - Choose which groups of entries the spectrum legend shows

Getting Help
============

Every button has a tooltip -- hover over one if you're not sure what it does.

Next Steps
==========

Each tool group above has its own dedicated page with the full workflow:

1. :doc:`gaussian_fitting_1d` and :doc:`gaussian_fitting_cube` for the Gaussian Fit group
2. :doc:`continuum_subtraction` for the Continuum Fit group
3. :doc:`rotational_diagram` for the Rotational Diagram button in the top bar
4. :doc:`flux_extraction` for the Lines & Fit group's fetch/plot workflow
5. :doc:`selecting_regions` and :doc:`spectrum_display` for the display
   controls row (Set Slice, Full/Left Region/Right Region tabs, Normalize, Shift)
