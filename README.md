# IFU Analyzer

IFU Analyzer is a Python application for analyzing Integral Field Unit (IFU) spectroscopic data. It currently reads 3D spectral data cubes only from MUSE, MIRI, and NIRSpec, with other instruments to be added and tested in future. The interface shows the data cube, extracts spectra from selected regions, fits Gaussian line profiles, subtracts the continuum, creates line-intensity and velocity maps, and performs pixel-by-pixel rotational diagram fits among other functionalities.

**Documentation:** <https://ilariapascucci.github.io/IFU-Analyzer/>

> [!WARNING]
> **This project is still under development.** Some features can change, and some parts can have bugs.
>
> If you find an issue, please tell us. [Open an issue on GitHub](https://github.com/ilariapascucci/IFU-Analyzer/issues) and include the steps to repeat it, the instrument (MIRI, NIRSpec, or MUSE), and any error message.

## Features

### Instrument Support

- **MUSE** (VLT): optical spectroscopy
- **MIRI** (JWST): mid-infrared spectroscopy
- **NIRSpec** (JWST): near-infrared spectroscopy

Some tools have a narrower scope:

- **Fetch HITRAN, Flux Map, and the rotational diagram** read wavelengths in µm, so use them on MIRI and NIRSpec cubes. The HITRAN data that comes with the program covers 1 to 30 µm for seven molecules (H2O, CO2, CO, OH, HCN, C2H2 and H2). For another molecule or range, the app downloads the lines from HITRAN, so it needs an internet connection. It saves each download in the folder `.ifu-analyzer` in your home folder and uses it again. You can delete this folder: the app then downloads the lines again when it needs them.
- **Pair Convolution and Batch Convolution** (resolution matching) work on MIRI and NIRSpec images only.
- **A MIRI or NIRSpec cube needs `CUNIT3` in its header.** Without it, the cube does not load, because the wavelength unit is not known. A cube with no `BUNIT` loads, and a message says that the flux unit is not known. The spectra and maps then show the values with no unit, and fluxes in CGS units are not computed. A cube does not load if its values are all NaN, or if its `NAXIS3` does not match the data, because the spectral axis is then not known.

### Interactive Visualization

- Full-spectrum display with wavelength and velocity axes
- Dual slice view for a wavelength or velocity comparison
- The spectrum updates when you change the selection
- Region tools: point, rectangle, ellipse, and freehand polygon. To make a circle, use the Edit Shape tool to give an ellipse the same width and height.
- Draggable region handles for a move or a resize
- The RA and Dec of the cursor in the Cursor Info of each slice, and a Grid button that shows or hides the RA and Dec grid on the slice. The grid is on when a cube loads. Both need complete sky coordinates in the FITS header: the axis types, a reference pixel, a reference position, and a pixel scale. If a keyword is missing, a message names it, and the slices show in pixels. IFU Analyzer never fills a missing keyword with a default value.
- Colour scales: Linear, Log, and Power (with an adjustable gamma), with an absolute or a percentile colour range
- Colormap selection through a dialog, with colourblind-friendly options
- Support for 2D images (intensity maps and Gaussian parameter maps)
- Copy of colormaps and regions between the two displays
- Load a spectrum from a text file (txt or csv) or a 1D FITS table (for example a JWST x1d file) with the "Load Spectrum" button. The file has a wavelength column, a flux column, and an optional flux error column. An x1d file loads straight away, with the `FLUX` column in Jy. To use `SURF_BRIGHT` (MJy/sr), give `y_column="SURF_BRIGHT"` to `load_spectrum` in a script. A fit of a spectrum in Jy gives its flux in erg/s/cm², the same as a fit of a cube. The window then shows that one spectrum, with no slices, and the continuum, Gaussian, multi-Gaussian, Doppler shift, line list, and save tools work on it. The tools that need a cube (Fit Gaussian Map, Flux Map, Pixel-by-Pixel continuum, regions) are off. The flux error is drawn as a dot with a line above and below it. It is saved in an Error column. No fit uses it as a weight. A file that "Save Spectrum" wrote also shows the column dialog, and the flux column starts on "original". Choose "subtracted" to load the continuum-subtracted spectrum. With "original", the masked ranges of the automatic continuum come back on the plot, and a message says so. The fitted continuum does not load, so click "Fit Continuum" again. If the file has no continuum, the "subtracted" column is empty, and a message says so.

### Rovibrational Flux Mapping

- **Full-cube flux extraction for any target species:**
  - Simultaneous multi-line fitting of rovibrational transitions
  - Exclusion and masking of contaminating lines
  - Parallel processing across all spatial pixels
  - Automatic continuum subtraction before line detection
  - Automatic flux integration and SNR thresholding
  - Background processing with a progress display
  - Output of complete flux maps and statistics

### 2D FITS Dual Viewer

The 2D viewer is a side-by-side viewer for 2D intensity maps, moment maps, and other 2D FITS products. It is WCS-aware. It shows the cursor coordinates and gives multi-image analysis tools.

#### Image Display

- Dual-panel layout. Load an independent 2D FITS file into the left panel or the right panel.
- A label above each panel gives the instrument, what the map shows, and the file name, for example `MIRI: Rotational diagram: temperature [map.fits]`. The text comes from the `DESC` keyword of the HDU, or from `PARAM` (Gaussian maps), or from the HDU name. IFU Analyzer writes `DESC` in its saved slices, convolved images, flux maps, and rotational-diagram maps. Files from older versions, and files from other tools, show only the HDU name.
- A file with more than one HDU opens its first 2D image. "Header" has a list of all HDUs, and a choice of an HDU with a 2D image shows that image in the panel.
- RA and Dec grid overlay. The RA and Dec tick labels stay in the correct position at any rotation angle. The "Grid" button in the side column of each panel shows or hides the grid. It is on when an image loads. It is off and not usable when the image has no complete sky coordinates. If the header has some coordinate keywords but not all of them, a message names the missing keywords. The image then shows in pixels, and Rotate, Shift, Save Slice, Pair Superimposition, and a contour from the other image do not work with it.
- The tick-label format adjusts to the field of view (degrees, then arcmin, then arcsec, then sub-arcsec).
- Live cursor readout: pixel coordinates, RA (hh:mm:ss), Dec (dd:mm:ss), and flux value
- Intensity statistics panel: minimum, maximum, mean, sum, and standard deviation, plus the colour range in use, with the flux unit from the FITS header
- Colour scales: Linear, Log, and Power (with an adjustable gamma), with an absolute or a percentile colour range
- Colormap selection through a dialog

#### Image Rotation

- Rotate an image by any angle. Click the "Rotate" button (the circular arrow) in the side column of a panel. In the dialog, set the angle and select "Counter-Clockwise" or "Clockwise". The dialog shows the last values that you used.
- The WCS header is updated on each rotation, so the RA and Dec labels stay correct.
- The rotation is cumulative. Successive rotations compose correctly.
- A rotation by 90, 180, or 270 degrees only moves the pixels. For any other angle, each old pixel is shared between the new pixels by the area that they have in common (`reproject_exact`). If the unit is a flux per pixel (for example erg/s/cm2), the total flux stays the same. For other units (for example MJy/sr, K, or km/s), a new pixel gets the mean by area, and it is NaN if pixels with a value cover less than half of it. Such a rotation makes the image a little smoother, so a sharp peak gets lower.
- Under the intensity statistics of each panel, a line shows the net rotation of the image, for example "Rotation: 60° CW" or "Rotation: 90° CCW". The line shows the shorter direction, so the angle is never more than 180°. Save FITS writes the angle in the header (keyword `IFUAROT`, degrees, positive is clockwise). When you load that file, the line shows the same angle, and a new rotation adds to it. A file with no record shows "Rotation: 0°". The Save (disk) button of the side column and a map that Convolution makes keep the record of their grid. For Convolution, that is the grid of the reference image.
- Save the rotated image as a new FITS file with the updated WCS header.
- In a script, use `load_image(filename)`, `rotate_image(image, header, angle, clockwise=False)`, and `save_image_fits(filename, image, header)`. They are Load 2D FITS, Rotate, and Save FITS of the panels, and they give the same arrays and the same files. The default is counter-clockwise, as the Rotate window starts. `rotate_image` turns the image that you give it. Give it the loaded image each time to match the window. If you give it a rotated image, the new angle adds to the one in the header. The array grows to hold the turned image, and the pixels outside the image are NaN.

#### Coordinate Shift

- Correct a pointing offset of an instrument, for example between MIRI and NIRSpec. Click the "Shift" button (the four arrows) in the side column of a panel, between Rotate and Contour. Type the shift in RA (to the east) and in Dec (to the north), in arcseconds, and click "Shift". Type each shift as a distance on the sky. The application converts it to RA and Dec.
- A shift changes the sky coordinates of the image. The pixels and their values do not change, so the picture does not move. The RA and Dec grid, the cursor position, and the saved files change.
- Pair Superimposition, Pair Convolution, and a contour from the other image use the new coordinates.
- A shift removes the region and the contours of that panel. It also removes a superimposition, and the contours on the other panel that were made from this image, because the old coordinates placed them.
- Under the rotation line of each panel, the total shift shows, or "Shift: none". New values add to the total. "Revert" in the Shift window puts back the coordinates that the image had when you loaded it. A rotation and its "Revert" do not change the shift.
- Save FITS writes the total shift in the header (keywords `IFUASHRA` and `IFUASHDE`, arcseconds, east and north). When you load that file, the panel shows the same shift. The Save (disk) button of the side column also keeps it. To remove the shift of a loaded file, shift it by the negative values.
- A superimposition figure with a shifted image names the shift in its lower left corner, for example `Row 2 image: RA +0.300", Dec +0.000"`. A map that Convolution makes keeps the record of the reference image. The shift of the convolved image is in a `HISTORY` line.
- In a script, use `shift_image(header, ra_shift, dec_shift)`. It gives a new header. Save it with `save_image_fits(filename, image, header)`.

#### Contour Plotting

The "Contour" button in the side column of each panel opens a menu: "Plot Contour...", "Save Contour...", "Load Contour...", and "Clear Contours". Each item acts on the panel of that button.

- **Sigma:** Astropy sigma-clipped statistics of the image (automatic), or a value that you supply
- **Levels:** a comma-separated list. A number N (for example `3, 5, 10`) draws a contour line at N × sigma above the median of the image. A number with a % sign (for example `50%, 30%`) draws a line at that percent of the peak, which is the largest valid pixel of the source image. You can use both in one list.
- **WCS-matched cross-image contours:** Generate the contours from one panel and draw them on the other panel through a full WCS coordinate transformation. This works when the two images have a different pixel scale, array size, or orientation.
- The contour colour is configurable. Choose a colour from the list.
- You can stack more than one contour set.
- "Clear Contours" removes all contours from a panel.

#### Contour Export and Import

- **Save Contour (.txt):** writes all the contours of the panel to one file, as pixel coordinates and RA/Dec (degrees) with the level of each line. If the contours come from different images, each group of rows has its own "Image", "Map" and "Level unit" lines. A blank line separates two contour lines. The file does not keep the line colors.
- **Load Contour:** reads a saved contour (`.txt` or `.csv`) and draws it on the panel of the button through the WCS mapping. The contour lines up on an image with a different pixel scale or orientation. You can save a loaded contour with "Save Contour...". The new file has the levels and the positions on that panel, and the "Image", "Map" and "Level unit" lines of the file that you loaded.
- **If the image has no complete sky coordinates:** the RA and Dec columns of a saved file are empty, and the message after the save says so.
- **In a script:** use `plot_contours(image, levels, sigma)` to draw the contour lines of an image (Plot Contour), `save_contours(filename, image, header, levels, sigma, image_name, on_header)` to save a contour file, and `load_contours(filename, header)` to read one. They write and read the same files as the buttons. Give `on_header` to draw the lines on the pixel grid of another image, as "Other Image (Match WCS)" does. `load_contours` returns the arrays `x` and `y`, and `segments`, the lines with their levels. Draw the arrays with `ax.plot(lines['x'], lines['y'])`. Every level must be inside the data range of its image, or `plot_contours` and `save_contours` raise an error. A warning tells you about a file or image with no sky coordinates.

#### Superimposition

The "Superimposition" group in the bottom row has two buttons: "Pair Superimposition" and "Batch Superimposition". Both tools show the same table. Each row is one layer. The rows are drawn in table order, so each row goes on top of the rows above it. This also applies between Image and Contour rows: an opaque image covers the lines of a Contour row above it in the table, so put a Contour row below the images that it must show on. Row 1 is the base image. Every other row is placed on row 1 by its sky coordinates (WCS), so it can have a different pixel scale, array size, orientation, or pointing, and you do not rotate it to match. Each image keeps its own pixel size. To draw the contours of one panel, you can also use the "Contour" button in the side column of that panel.

**The table**

- **Mode:** Image or Contour. A new row is an Image row. Change the Mode to Contour to draw lines instead of a colormap. Row 1 is the base image, so its Mode list has only Image.
- **Source:** the data of the row. It does not change, because you can drag the rows. A file or a panel can have more than one row, for example an Image row and a Contour row.
- **Contour row:** color (choose one from the list), line style (solid, dashed, dotted, or dashdot), thickness, sigma, and levels (for example `3, 5, 10`). Each level N draws a line at the median of the source image plus N × sigma. A level with a % sign, for example `50%`, draws a line at that percent of the peak, which is the largest valid pixel of the source image. The Sigma cell is not used when every level has a % sign. "Sigma" is the value of one sigma in the units of the source image. It is optional. When it is empty, the tool uses the scatter of the whole source image (sigma-clipped). This is not the noise of the image, so enter a sigma when you know the noise. Every level must be inside the data range of the source image. If one is not, nothing is drawn, and a message gives those levels and the range. The same rule applies to the contour tool of a panel.
- **Alpha:** the opacity of the layer, from 0.1 to 1.0. Contour rows and Image rows both have it. A Contour row starts at 0.8, row 1 starts at 1.0, and the other Image rows start at 0.5. Each mode keeps its own value when you change the Mode, and the value stays with the row when you move it. A lower alpha on row 1 shows the white of the figure through it. A row that View shows alone, and a figure of only one row, also use their alpha.
- **Rotation:** turns the whole figure, in degrees. A positive value is clockwise. You set it in row 1. The boxes of the other rows are grey and show the same value, because those rows are placed on row 1 and turn with it. The value stays with row 1 when you move the rows. In Pair Superimposition it starts as the rotation of the left panel.
- **Shift RA (") and Shift Dec ("):** move a row on the sky, in arcseconds, to correct a pointing offset between instruments, for example between MIRI and NIRSpec. A positive Shift RA moves the row to the east and a positive Shift Dec moves it to the north. On an image with north up, east is to the left. The value is an angle on the sky: if you have a difference between two RA coordinates, multiply it by cos(Dec) first. Image rows and Contour rows both have it, so give the same values to two rows of the same image. In Batch Superimposition, row 1 does not move, so a row with a shift cannot become row 1. In Pair Superimposition, the shift of row 1 starts as the shift of the left panel. A figure with a shifted row says so in its lower left corner and gives the values. A shift in the table changes only where a layer is drawn. It does not change the file, the pixel values, Convolution, or the rotational diagram. To correct the coordinates of the image itself, use the Shift button of a panel and save the file. A shift in the table adds to a shift that the image already has, so do not type the same correction twice.
- **Image row:** colormap and scale. The colormap list has "Pure Red", "Pure Green" and "Pure Blue". Each goes from black (0, 0, 0) to the full color, (255, 0, 0), (0, 255, 0) or (0, 0, 255). The "Reds", "Greens" and "Blues" maps are not the same: they go from near white to a dark shade. The scale button opens the same Scale and Color Range dialog as the panels. Each image is placed by its sky coordinates and keeps its own pixels: their size, angle and value. Images from instruments with different pixel scales show pixels of different sizes. For the picture, each point of a fine grid takes the value of the pixel that holds it. No values are averaged or convolved, so each layer keeps its own resolution. To compare values pixel by pixel, use Convolution first, which puts the images on one grid. A NaN pixel is empty and shows what is below it. A rotation of the figure turns the picture only, and the pixel values do not change.
- A cell that a mode does not use shows a dash (-). It cannot be clicked.
- **Order:** drag the = symbol in the left header to move a row, or type a new number in the # column and press Enter. A row that you move to the top becomes the base image, and the settings stay with the row. A Contour row cannot move to the top. A Contour row cannot be the base, so the tool refuses a move that puts a Contour row at the top and shows a message. It also refuses to remove row 1 when row 2 is a Contour row. Change row 2 to Image, or remove it first.
- **Add Row** (Pair) and **+ Add FITS Files** (Batch) at the bottom of the table add rows at the bottom. The trash button at the right end of a row removes that row.
- Double-click **View** in a row to draw only that row, in a new window. The window uses the sky coordinates of that row, with its shift, so all of its image shows. It does not use the grid or the rotation of row 1, except in the View of row 1. So you can look at a row that shares no sky area with row 1. An Image row shows its image with its own colormap and scale. A Contour row shows only the lines on an empty frame. The figures of View and Produce show the tick marks and the RA and Dec labels, but no grid lines. The toolbar of the window saves the picture as an image file.

**Pair Superimposition (two panels)**

- Load an image in the left panel and in the right panel. Both images need a sky WCS. Then click "Pair Superimposition".
- The table is the same as the table of Batch Superimposition. It starts with two rows: the left panel as the base image, and the right panel on top. Row 1 is always the left panel: it cannot be removed, and no other row can take its place. The Source of a row is the Left or the Right panel. You can change the order of the other rows, the mode, and every setting.
- **Rotation** starts as the rotation of the left panel, and **Shift RA** and **Shift Dec** start as the shift of the panel of each row. You can change all of them in the table. The values apply to the image as it was loaded, so a value is never added twice. The panels do not change.
- A row has a colormap and a scale, also row 1. The colormap and the scale of a panel are not used.
- **Add Row** asks for the Left or the Right panel and adds an Image row for it. The shift of the new row starts as the shift of that panel.
- **Produce** draws all rows in a new window, as Batch Superimposition does. The toolbar of the window saves the picture as an image file. The panels show the same image, contours, region, and zoom before and after Produce. The contours of a panel are not part of the figure. To draw lines, change a row to Contour. A row cannot use a contour file.
- Produce and View use the images that the panels hold when you click, so you can load a new file in a panel while the window is open. The values in the table stay.

**Batch Superimposition (several files)**

- The window selects its own files, as in Batch Convolution. The two panels do not need an image, and they are not changed.
- **+ Add FITS Files** opens a file dialog where you can select more than one 2D FITS file. Each file becomes an Image row at the bottom. A file that has no 2D image or no sky WCS is not added, and a message gives the file name and the reason. You can add the same file again for a second row. A file that no row uses any more leaves the memory.
- The base starts with the `magma` colormap and the other Image rows with `hot`.
- A rotation that you applied in a panel is not used, because the file on disk is not rotated. Save the rotated image as a FITS file first.
- **Produce** draws all rows, from the base image to the top row, in a new window. The toolbar of the window saves the picture as an image file. A row that shares no sky area with row 1 stops it, and a message gives the row.
- **In a script:** `superimpose(rows)` draws the same figure as Produce and gives the matplotlib figure. Each row is a dict with the columns of the table as keys, and only `source` (the path of the file) is needed. A missing `mode` is `'Image'`, and a missing `cmap` is `'magma'` for row 1 and `'hot'` for the other rows. For example: `figure = superimpose([{'source': 'miri.fits'}, {'source': 'nirspec.fits', 'mode': 'Contour', 'color': 'cyan', 'levels': '3, 50%'}])`, then `figure.savefig('picture.png')`. The scale is a dict, for example `{'scale': 'Log', 'range_mode': 'percentile', 'p_lo': 5, 'p_hi': 99}`. The shifts are the keys `ra_shift` and `dec_shift`, in arcseconds. Row 1 must be an Image row. It raises an error for a shift on row 1, for a rotation on a row after row 1, for a contour level outside the data, and for a row with no sky area in common with row 1. The function loads PyQt5 when you call it, but it opens no window and needs no display.

#### Resolution Matching: Pair (two images)

Match two images of one field to the same spatial resolution. This is the standard step before a flux comparison between two lines or two instruments.

- **Input:** two MIRI or NIRSpec images, one in each panel, in a flux-per-pixel unit or a surface-brightness unit such as MJy/sr. Other units are rejected. The images must overlap on the sky. The result keeps the unit of the image that was convolved.
- Each image needs its line wavelength. The tool reads it from the `LINEWAVE` header key (written by the rotational-diagram "Save Maps"), or from the middle of `LAMMIN` and `LAMMAX` (written by the Gaussian-map export). If the header has neither, the tool asks for the wavelength.
- Open the **Convolution** group and click **Pair Convolution** to open the confirmation table. It has one row for each image: the line wavelength, the file, the pixel scale, the original PSF, and the kernel width. The reference image is marked. The line above the table gives the output grid. It is the same table that Run Map and Convolve Maps show in the rotational diagram window.
- The image with the **longer wavelength** is the reference, because its PSF is wider. The tool convolves the other image with a Gaussian kernel up to the reference PSF.
- Kernel width: `σ = √(σ_ref² − σ_image²)`. Each σ comes from the PSF FWHM of the instrument at the line wavelength. MIRI: `FWHM(") = 0.033 × λ(µm) + 0.106`. NIRSpec: an approximate quadratic fit.
- The tool then reprojects the convolved image onto the **original pixel grid of the reference image**, and it conserves the flux.
- The output is a 2-HDU FITS file: the image, and a `COVERAGE` extension (the per-pixel overlap fraction, 0 to 1).
- If both panels have the same wavelength, the tool shows a "nothing to convolve" message and does not run.
- A window opens with the convolved map, on the grid of the reference image. It has a colormap list, a Scale button, and the flux audit: the input total, the output total, and `Ratio out/in`. Click "Save FITS" in that window to save the map. The tool does not ask for a file name before the window opens. A ratio close to 1 (within about 1%) means that the flux is conserved. A clearly lower ratio means that part of the image falls outside the grid of the reference image. A small deviation can also come from NaN pixels at the edge of the image footprint.

#### Resolution Matching: Batch (multiple images)

Bring several images to one resolution in a single step.

- Open the **Convolution** group and click **Batch Convolution** to open the batch dialog.
- Click **+ Add FITS Files** to add two or more 2D FITS files. The requirements are the same as for Pair: MIRI or NIRSpec, a flux-per-pixel or surface-brightness unit, and an overlap on the sky.
- The tool reads or asks for the line wavelength of each file, as in Pair.
- The file with the **longest wavelength** is the reference. The tool convolves every other file to the PSF of the reference and reprojects it onto the original grid of the reference. The reference file is not smoothed.
- Click **Process & Download ZIP**, choose a save path, and check the confirmation table (the same table as for Pair, with one row for each file). Click **Convolve** to start. The `.zip` file has one `matched_<name>.fits` file for each input. All files are on the same grid, ready for a pixel-by-pixel comparison.
- Each output FITS file includes the `COVERAGE` extension.
- The completion dialog shows the flux audit (the output total divided by the input total) for each file.

#### Region Selection

- Point, rectangle, ellipse, and freehand polygon tools
- The statistics of the selected region (minimum, maximum, mean, sum, and standard deviation) are added to the intensity statistics panel.

### Spectral Analysis

- **Gaussian line fitting:**
  - Single-pixel interactive fitting with a visual overlay
  - Full-cube parallel fitting with parameter maps
  - Multi-Gaussian fitting for a complex line profile
  - Save a fit to a text file: the single-line fit, the multi-Gaussian fit, and the pixel fit of a Gaussian map. The columns are wavelength, original spectrum, fit, and original minus fit (the fit and the difference are NaN where no line was fitted). The single-line and multi-Gaussian files add a baseline column. In a multi-Gaussian file, this column is the continuum that was subtracted before the fit. The fit also has a local line (an offset and a slope) in each chunk, so the fit column can be lower than the baseline column. The plot of a multi-Gaussian fit draws the baseline that the fit used: the continuum plus the local line. The equivalent width uses this baseline. The flux stays in the unit of the cube
  - Save the fitted parameters of the single-line and multi-Gaussian fits to a text file (one row for each line)
  - Load a saved fit again with "Load Fit" (single line, in the Gaussian Fit group) or "Load Fits" (multi-Gaussian, in the Lines & Fit group). The file that "Save Fit" writes holds the spectrum, the fit curve, the baseline, the Fit and Noise markers, and every fitted line with all its numbers (center, sigma, amplitude, their errors, the area, R², the catalog data, and the model of the chunk). It also says which continuum the baseline came from: the settings of an automatic continuum, or the points of a custom one. The multi-Gaussian fit uses the default settings of the automatic continuum when no continuum is fitted, and the file says so. The fit comes back as it was, with no new fit, and you can mark the same window again. The spectrum must have the same wavelengths as the fit. A Doppler shift that differs from the shift of the fit is refused, and the message says so. If no spectrum is open, "Load Fit" and "Load Fits" first load the spectrum that is in the fit file, and then show the fit. "Load Spectrum" also opens a fit file, but it loads the spectrum only, and a message says which button loads the fit. A fit file that an older version saved has no parameters and cannot be loaded.
  - Automatic baseline subtraction. The single-line fit uses the fitted continuum of the spectrum if there is one. If not, it uses a straight line between the two window edges. The results window shows which one was used.
  - Each spectrum (Full, Left, Right) keeps its own fit curves. The plot shows only the fits of the spectrum you are looking at, in the units of the plotted spectrum (also when the continuum is subtracted or the spectrum is normalized). Applying or reverting a wavelength shift clears the fits of that spectrum, because they were made on the old wavelengths. The multi-Gaussian window can be reopened without a new fit only if the lines, the spectrum, the wavelengths and the continuum have not changed.
  - Quality metrics (R², χ², FWHM, and area under the curve)
  - Background processing, so the GUI does not block
  - Pixel-level diagnostics with a fit plot

- **Parameter maps:**
  - Each pixel has its own baseline: a straight line between the two edges of the fit window. The fitted continuum is not used, because it belongs to the integrated spectrum. The map window says this.
  - Integrated area (intensity map) and its error
  - Peak amplitude
  - Continuum: for each pixel, the mean of its baseline over the fit window, in the flux unit of the cube. This is the baseline that the fit subtracts, so the map agrees with the other maps. A pixel with data has a value, also when it has no line. The baseline is a straight line between the first and the last point of the window, so a bad value at one of these points changes the continuum of that pixel. Export it as a 2D FITS file, for example for a Superimposition row.
  - Line centre and velocity (kinematics)
  - Line width (σ and FWHM)
  - Fit quality (χ²)
  - Fit status and success mask

- **Residuals analysis:**
  - Export of a normalised residuals cube
  - Plot of the wavelength-dependent residuals
  - Quality assessment of the fits

- **Continuum fitting:**
  - **Automatic mode:** median filter, then peak detection, then iterative sigma clipping, then a cubic-spline fit
    - Adjustable parameters: window size, sigma threshold, peak-exclusion width, iterations, and smoothing factor
    - Mask Spectrum: you can mask one or more wavelength ranges, for example a dip or a group of lines. The fit does not use the points in a masked range. The continuum crosses the range as a smooth curve between the two sides. In a script, give the ranges as `mask_ranges=[(low, high), ...]` to `fit_auto_continuum`, or in the `continuum_params` of the other functions.
    - The fitted continuum is shown in orange over the original spectrum before any subtraction.
    - One click subtracts the continuum from the whole spectrum.
  - **Custom interactive mode:**
    - Click "Select Points", then click on the spectrum to place continuum anchor points.
    - Each point snaps to the nearest data value.
    - A cubic spline interpolates a smooth baseline through all points.
    - Remove a single point with "Delete Point" mode.
    - **Preview before the subtraction:** "Fit Continuum" shows the fitted continuum in orange over the original spectrum. "Subtract Continuum" applies the subtraction.
    - The full spectrum is shown after the subtraction, with a correct y-axis scale (no clipping).
    - Save the anchor points with "Save Points", or save the spectrum with "Save Spectrum".

- **Rotational-diagram analysis:**
  - A separate analyzer window for rotational-temperature diagrams (1T and 2T fits), for H2 and CO
  - Fetch line data from HITRAN, or import a custom CSV of transitions.
  - Select or clear individual lines. Enter the flux and the flux error for each line, or calculate them from loaded cubes.
  - Type the flux error or the error percentage. The other value updates automatically.
  - A flux that "Calculate Fluxes" made is read-only. If you edit its error, the cell turns yellow.
  - Mark a non-detection as an upper limit. "Calculate Fluxes" computes the limit directly from a FITS cube.
  - Automatic method selection: ordinary least squares (`scipy.curve_fit`) when all points are detections; PyMC Bayesian censored regression when one or more upper limits are present.
  - Ortho-to-para ratio (OPR) fit for H2
  - A distance input (pc), which is required, and an emitting-radius input (au), which is optional. With a radius, N is a column density. Without a radius, N is a total molecule count.
  - In a temperature map, each pixel uses the area of that pixel. With a radius, N is a column density per pixel area, and the value of the radius does not change the map. Without a radius, N is the number of molecules in the pixel.
  - The results dialog reports the emitting radius, the distance, the OPR, the fitted temperature or temperatures, and the column densities.
  - "Save Fit" in the results dialog, and in the dialog of a pixel in the temperature map, saves the results, the plotted points, and the fit line to a tab-separated text file.
  - "Save Fit..." in the Line Fit window of a line (double-click "View" in the Fit column) saves the wavelength, the original spectrum, and the fit curve that the window shows to a text file. The fit is NaN outside its window.
  - Restrict "Calculate Fluxes" and "Run Fit" to a region. Draw the region on a flux map, or import a saved region. Save the region to reuse it.
  - Read the FITS header of each loaded cube with "Header". Open a second analyzer window with the new-window button, for example to compare two sets of cubes.
  - **Pixel-by-pixel temperature maps:** "Calculate Maps" makes a flux map for each line. "Convolve Maps" puts the maps on one grid at the coarsest resolution. "Run Map" fits the rotational diagram at every pixel. "Load Maps" adds flux maps that you made in another tool.

### Data Processing

- Coordinate conversion (pixel to RA and Dec)
- Region-based spectral extraction
- Statistical analysis of a selected region
- Spectrum normalisation to the peak of the full spectrum, or to the peak of a region's own spectrum
- Continuum baseline subtraction (interactive and automatic)
- Spectral-line identification (the HITRAN database and custom catalogs)
- Multi-line automatic detection with SNR thresholding
- Doppler-shift correction (a multiplicative wavelength shift)
- Wavelength-to-frequency conversion with CGS unit support
- Full `astropy` Quantity support for unit handling
- Memory-efficient handling of a large data cube
- Dynamic wavelength and velocity range windowing

### Export Capabilities

- **Continuum results (text file):** the "Save Spectrum" button saves the spectrum of the tab that is showing (Full, Left, or Right). To save a different spectrum, click its tab first. The file is tab-delimited and has five columns: wavelength, original spectrum, fitted continuum, continuum-subtracted spectrum, and "Plotted". The first four are raw flux. "Plotted" is the spectrum as the plot shows it: with the continuum subtracted if subtraction is on, and divided by the normalization number if Normalize or Self-Normalize is on. The `# Plotted` header line gives the steps and the number. The `# Spaxels` header line gives the number of spaxels in the sum. The flux is in the unit of the spectrum: Jy for a cube in MJy/sr (see the region statistics). A normalized "Plotted" column has no unit. A fit file that an earlier version saved in MJy/sr cannot be loaded on a spectrum in Jy. A message says so, and you save the fit again. A missing column (for example, no continuum is fitted yet) is written as `NaN`. The comment lines at the top of the file give the format, the source file, the instrument, the units, which continuum the file used, and the column names. For an automatic continuum, the line `# Continuum:` lists the settings that were used. For a custom continuum, it says "custom, natural cubic spline", and the line `# Continuum points:` lists the points, so the same curve can be made again. If the tab has no continuum, the line says "none". If the settings were not recorded, it says "unknown". In a script, use `save_spectrum(filename, cube, ...)`. It writes the same file. Give the continuum, and the settings or the points that made it, so that the header says which continuum the file used. Give `subtract_continuum=True` and a `divisor` to fill the plotted column as the GUI does. For a region, pass the spectrum from `extract_region_spectrum` and a sentence for `spaxels`.
- **Residuals cube (FITS):** export of the 3D normalised residuals cube with full header metadata
- **Flux maps:** export of the full-cube fitting results with the integrated flux estimates
- **Contour coordinates (.txt):** export of the contour path vertices with the pixel and RA/Dec positions and the sigma-level labels
- **Slice (FITS):** the "Save" button in each slice's side column saves that slice as a 2D FITS file. If a region or pixel is selected on that slice, only the pixels inside it are saved and all other pixels are `NaN`. The 2D viewer has the same button.
- **Region as sky coordinates (.txt):** a selected region's shape saved as RA/Dec, importable onto a different cube at the same sky position. In the main window and in the 2D viewer, use the "Region" button (the dashed box with a cursor) in the side column of a slice or an image: "Save Region..." saves the region of that panel, and "Import Region..." places a saved region on that panel.
- **Rotated image (FITS):** save of the rotated image with the updated WCS header
- **Convolved image (FITS):** save of the resolution-matched image (the "Pair Convolution" output) with the 2-HDU layout (image and `COVERAGE`)
- **Batch ZIP:** a zip archive of all resolution-matched FITS files on a common WCS grid
- The instrument is detected automatically, and the header is preserved.
- The exports are unit-aware and support CGS calibration.

---

## Python API (cube_explorer.api)

`cube_explorer/api.py` gives the analysis functions of the GUI without the GUI. Use it in scripts and in Jupyter notebooks. The functions return plain Python objects, NumPy arrays, and dictionaries.

```python
from cube_explorer.api import load_cube, fit_gaussian

cube = load_cube("my_data.fits")
result = fit_gaussian(wavelength=cube.wavelength, spectrum=cube.spectrum, x1=7.43, x2=7.49, peak_x=7.46)
print(f"Line centre: {result.center:.4f} um, FWHM: {result.fwhm:.4f} um")
```

| Task                | Functions                                                                                                   |
| ------------------- | ----------------------------------------------------------------------------------------------------------- |
| Load data           | `load_cube`, `load_spectrum`, `load_fit`, `extract_pixel_spectrum`, `extract_region_spectrum`, `save_spectrum` |
| Continuum           | `fit_auto_continuum`, `fit_custom_continuum`, `select_continuum_points`, `save_continuum_points`, `load_continuum_points`, `save_continuum_masks`, `load_continuum_masks`, `save_continuum_cubes` |
| Gaussian fitting    | `fit_gaussian`, `fit_multi_gaussian`, `fit_gaussian_map`, `create_velocity_map`, `export_residual_cube` |
| Flux                | `extract_flux`, `create_flux_map`                                                                           |
| Save maps (FITS)    | `save_gaussian_map`, `save_gaussian_maps`, `save_flux_map`, `save_line_maps`, `save_rotational_diagram_map_fits` |
| Rotational diagrams | `calculate_fluxes` ("Calculate Fluxes"), `run_fit` ("Run Fit", from the line fluxes), `fit_summed_spectrum` (the fit of the summed spectrum of the cubes, as Run Map shows it), `fit_map_pixel` (a click on a pixel of the map), `load_contaminating_lines` ("Load Contaminating Lines") |
| Regions and slices  | `make_region_mask`, `save_region`, `load_region`, `slice_stats` (the stats panel of a slice or a region), `save_slice` (the Save button beside a slice) |
| 2D images           | `load_image`, `rotate_image`, `shift_image`, `save_image_fits`, `save_contours`, `load_contours`, `superimpose`, `batch_convolution` |
| Rotational-diagram tables | `save_line_fluxes`, `load_line_fluxes`, `save_rotational_fit` |
| Plots               | `plot` (spectrum with continuum, fit and markers; slices; every map), `plot_contours` |
| Text of the result windows | `fit_report` (Gaussian Fit Results and Multi-Gaussian Fit Results), `diagram_report` (Rotational Diagram Results), `map_statistics` (Show Statistics of a map), `pixel_report` (the window of one pixel) |
| Doppler shift       | `apply_doppler_shift`, `revert_doppler_shift`, `doppler_shift_factor` |
| Helpers             | `fetch_hitran_lines`, `import_lines` (Import Lines), `find_rest_lines` |
| Fits of one pixel or one line | `save_pixel_fit`, `save_line_fit` |
| Rotational-diagram map | `calculate_maps`, `convolution_preview`, `convolve_maps` (loaded maps go in `imported_lines`), `run_map`, `load_line_map` |

- Each function has a docstring that describes its arguments and results. Use `help(function_name)` to read it.
- A click on a pixel of the Flux Map is `plot(result, 'pixel', cube=cube, pixel=(x, y))`. `pixel_report(result, cube, (x, y))` gives the header of that window.
- The API does what the window does. `fit_gaussian` needs `peak_x` (the Peak marker). `create_flux_map` needs target lines. `create_flux_map` and `extract_flux` need `wavelength_min` and `wavelength_max` in um, the λ min and λ max boxes. `fit_multi_gaussian` needs them when you give `lines=`. The range can change the flux, so give the range that you use in the window. The detection threshold of `fit_gaussian_map` is 3 sigma.
- `fit_multi_gaussian`, `create_flux_map` and `extract_flux` also take `lines=`, for example from `fetch_hitran_lines` or `import_lines`. Only the contaminating lines in the wavelength range, or close to it, are used.
- The functions that fit a rotational diagram take the molecule from the species of the lines. Give `molecule=` when the lines have no species or more than one. `fit_map_pixel(result, x, y)` uses the settings of the map.
- Give `save_continuum_masks` and `load_continuum_masks` the `cube=`, so that they use its Doppler shift. Without a cube, give `shift_factor=`.
- `save_gaussian_map` and `save_gaussian_maps` write the Peak of the fit that made the maps. Maps that you make from numbers need `peak_wavelength=`.
- `fit_gaussian_map(..., lines=...)` starts each fit at the loaded line nearest to the middle of the fit window, as the window does when lines are loaded. `region_mask=` gives the map of a Left Region or Right Region tab.
- In a script or a notebook, import only from `cube_explorer.api`. The other modules can change without notice, and some of them need PyQt5.
- `notebooks/api_tutorial.ipynb` calls the functions on the sample data in `docs_data/`, one workflow after the other. `python test_api_notebook.py` runs every cell and prints [OK] or [ERROR]. It takes about 10 minutes.
- `calculate_fluxes(cubes, lines)` is "Calculate Fluxes": it sums the spectrum of the cube that covers each line (inside a region if you give `region_masks`, and `region_shape="polygon"` names the shape for the text of the fit) and fits the lines of one cube together. `run_fit(lines, dist_pc=...)` is "Run Fit": it fits the rotational diagram to those fluxes, with `fit_opr=True` for the Fit OPR box and `opr_grid` for its Advanced boxes. A line that is an upper limit is fitted with its flux limit, as the window does.
- `slice_stats(cube, index, region=...)` gives the numbers and the text of the stats panel of a slice, for the whole slice, a region or one pixel. `plot(cube, slice=index, region=...)` draws the region on the slice. A region is `(shape, coords)`, for example `('RECTANGLE', (10, 24, 8, 22))`, or `('POLYGON', None, vertices)`, or `('POINT', (x, y))`.
- `plot` draws the plots of the main application with the same drawing code, so a plot from the API is the same plot as in the window (I compared the pixels). It picks the plot from what you give it: a cube or wavelengths and flux (a spectrum, with `continuum=`, `fit=` and the markers Fit Left, Peak, Fit Right, Noise Left and Noise Right), a cube with `slice=` (one slice), the result of `fit_gaussian_map` (`plot(maps, 'area', cube=cube)`, and `plot(maps, 'fit', cube=cube, pixel=(x, y))` for the fit of one pixel), the result of `create_flux_map` (`'flux'`, `'detection'`, `'contam_flux'`, `'contam_detection'`), the result of `run_map` (`'temperature'`, `'column_density'`, and so on), the result of `calculate_maps` or `convolve_maps` with the wavelength of a line (the flux map of that line, as the PNG of Save Maps), and the result of `rotational_diagram`, `fit_summed_spectrum` or `fit_map_pixel` (the rotational diagram). A spectrum plot returns the matplotlib axes and accepts `ax=` and `xlim=`. The other plots have their own axes and a colorbar. The function loads PyQt5 when you call it, but it opens no window.
- `plot` has the display options of the window. `scale=` is the Scale tool (Linear, Log or Power, with a color range from values or from percentiles) for a slice and for every map. A map of flags or counts has fixed colors, so a scale for it gives an error. For a spectrum, `normalize=True` is the Normalize check box (it divides by the peak of the full spectrum, also for a region spectrum that you plot on a cube), `self_normalize=True` is Self-Normalize (it divides the shown spectrum by its own peak), `subtract_continuum=True` is Subtract Continuum (it needs `continuum=`), `lines=` and `contam_lines=` are Show Lines, and `error_bars=True` is the Error bars check box (for a spectrum from `load_spectrum` with an error column). The margins of a normalized plot fit its tick labels. In the window they keep the size of the plot before you tick Normalize, so the margins can differ by a few pixels.
- `fit_report`, `diagram_report`, `map_statistics` and `pixel_report` give the texts of the result windows. They use the same functions as the windows, so the text is the same. `fit_report(fit, cube)` takes the result of `fit_gaussian`, `fit_multi_gaussian` or `load_fit`. `map_statistics(maps, 'area', cube=cube)` is Show Statistics of a map. `pixel_report(maps, cube, (x, y))` is the window that opens when you click a pixel. `diagram_report(fit, dist_pc=..., r_au=...)` is the text of Run Fit.
- `apply_doppler_shift(cube, velocity)` is Apply Shift of the Full spectrum: it moves `cube.wavelength` to the rest frame, and the functions that you call after it work on the shifted wavelengths, as in the window. A shift on top of a shift adds to it. `revert_doppler_shift(cube)` undoes every shift. `cube.shift_factor` is the shift. `save_spectrum` writes it, and `fit_gaussian_map` keeps it with the map. A map from a shifted cube has no velocity map, as in the window. The window clears the fits when you shift. Here `fit_gaussian_map` refuses a fit from before the shift, so you make the fit again.
- The equivalent width of a line is `fit.equivalent_width` on the result of `fit_gaussian`. It is the "Equivalent Width" of the Gaussian Fit Results window. It is NaN if the fit failed or if the mean of the baseline is not above 0, and the window then shows "not defined".
- `fit_gaussian_map(cube, fit)` takes the fit window and the noise region from the markers of a `fit_gaussian` result (`fit.fit_window`, `fit.noise_window`), as the GUI takes them from Fit Left, Fit Right, Noise Left and Noise Right. The fit must have a noise region, because the GUI asks for one. You can also give `lam_min`, `lam_max`, `noise_min` and `noise_max` instead of a fit.
- `cube.spectrum`, `extract_pixel_spectrum`, and `extract_region_spectrum` give an astropy quantity: Jy for a cube in MJy/sr, the same as the GUI. The fit functions read the unit from the quantity, so `header=cube.header` still gives the right flux in erg/s/cm². The cube itself (`cube.cube`, `cube.header`, the slices, and the maps) stays in MJy/sr. For plain numbers, use `cube.spectrum.value`.
- The save functions write the files of the Export and Save buttons of the GUI. `save_gaussian_map` and `save_flux_map` write one FITS file. `save_line_maps` writes the flux map of each line as FITS and PNG files, in a folder or in one .zip file, as "Save Maps" does.
- `save_region` and `load_region` use the region file of "Save Region" and "Import Region" in the GUI. The file holds sky coordinates, so a region saved on one cube loads on another image of the same field. Both also take a 2D image from `load_image`. A polygon can change by a few pixels on its edge when it loads, because the sky coordinates are rounded.
- `save_line_fluxes` and `load_line_fluxes` use the CSV file of "Save Fluxes" and "Import from CSV". `load_line_fluxes` matches each line to HITRAN, and each line of its result goes to `run_fit` (the "Run Fit" button), as do the lines that `calculate_fluxes` gives. `save_rotational_fit` is "Save Fit". A row that cannot be read, and a flux that is not a number, give a warning that says which line. The `upper_limit` column must hold 1, 0, true, false, yes or no. Any other value stops the load.
- **The rotational-diagram functions need the distance to the source.** Give `dist_pc`, in pc. There is no default value, the same as the "Distance (pc)" box of the GUI. A missing distance, or a value that is not above 0, stops the function with a message.
- The rotational-diagram buttons "Calculate Maps", "Convolve Maps" and "Run Map" are `calculate_maps`, `convolve_maps` and `run_map`. Save the maps between the steps with `save_line_maps`. `load_line_map` is "Load Maps".
- The map functions use several processes. On Windows and macOS, put the code of your script under `if __name__ == "__main__":`.
- The map functions choose the number of workers from your CPU cores and your free memory, as the GUI does. A fit of the whole cube uses at most 8 processes, and the Flux Map uses at most 4 threads. Give `n_jobs` to choose another number. The free memory can still lower it.
- `extract_flux` and `create_flux_map` can read the target lines from a CSV file with the columns `species` and `wavelength` (the file of "Import from CSV" in the GUI), or from an ECSV file with the columns `species` and `line_wave_um`. `excluded_wavelengths=[...]` (in um) leaves target lines out of the fit, the same as a click on a plotted line in the GUI. `fit_multi_gaussian` takes the same argument. A wavelength with no line within 0.001 um raises an error.

---

## Installation

### Prerequisites

- Python 3.13. For an exact copy of the tested environment, install `requirements-lock.txt` instead of `requirements.txt`.
- Conda, which installs Python 3.13 for you, in a separate environment. If you do not have it, install Miniconda.
- Git, to install with pip, or to clone the repository and get updates
- A 64-bit computer with Windows, Linux (Intel or AMD processor), or macOS (Intel or Apple Silicon). Linux on an ARM processor is not supported, because PyQt5 has no files for it.

There are two ways to install. Use **pip** to run the program and to use the API from your own scripts and notebooks. Use a **copy of the repository** if you also want the sample cubes.

### Install with pip

Git must be on your computer (see step 1 of Setup). Create a new conda environment, so that the pinned libraries do not change your other projects:

```bash
conda create -n ifu-analyzer python=3.13
conda activate ifu-analyzer
pip install git+https://github.com/ilariapascucci/IFU-Analyzer
```

Then start the application:

```bash
ifu-analyzer
```

The command works in any folder, but only in the environment where you installed the program. In each new terminal, activate that environment first. If you do not, the terminal does not find the command:

```bash
conda activate ifu-analyzer
ifu-analyzer
```

You can also use the API in this environment, from any folder: `from cube_explorer import api` works in `python`, in your scripts, and in notebooks. For a notebook, select the `ifu-analyzer` environment as its kernel. A pip installation does not include the sample cubes.

The program does not tell you when there is a new version, and it does not update itself. To update, activate the environment and run these two commands. The first gets the newest code, and the second gets any library whose version changed. `pip install --upgrade` alone can keep the old code without a message, when the version number of the program did not change.

```bash
pip install --upgrade --force-reinstall --no-deps git+https://github.com/ilariapascucci/IFU-Analyzer
pip install git+https://github.com/ilariapascucci/IFU-Analyzer
```

To see which version you have, for example when you report a problem, run `pip show ifu-analyzer` in the environment.

To remove the program, delete the environment. Downloaded HITRAN lines stay in the folder `.ifu-analyzer` in your home folder until you delete it. The folder is hidden on macOS and Linux. In the macOS Finder, press Command+Shift+Period to see it.

### Setup from a copy of the repository

1. Get the code. Using Git is recommended, because it lets you update later. If Git is not on your computer yet: on macOS run `brew install git`, on Windows use the installer from https://git-scm.com, and on Linux use your package manager (for example `sudo apt install git`). Then clone the repository:

```bash
git clone https://github.com/ilariapascucci/IFU-Analyzer.git
cd IFU-Analyzer
```

   Without Git: open https://github.com/ilariapascucci/IFU-Analyzer, click **Code**, then **Download ZIP**. Extract the ZIP file and open a terminal in the extracted folder.

2. Create an environment with Python 3.13. Conda installs Python for you:

```bash
conda create -n ifu-analyzer python=3.13
conda activate ifu-analyzer
```

3. Install the dependencies. This can take several minutes:

```bash
pip install -r requirements.txt
```

Core dependencies: `PyQt5`, `matplotlib`, `numpy`, `scipy`, `pandas`, `scikit-learn`, and `astropy`. `pymc` and `nutpie` are necessary for the Bayesian censored-regression fits (the rotational-diagram upper limits). `hitran-api` is necessary for live HITRAN database queries. Refer to `requirements.txt` for the full list with versions.

### Updating

For a pip installation, see [Install with pip](#install-with-pip).

If you cloned the repository with Git, run `git pull` in the `IFU-Analyzer` folder each time before you run the program. If `requirements.txt` changed, run `pip install -r requirements.txt` again. A ZIP download cannot update itself: download the ZIP file again.

### Data Files

The application reads FITS data cubes and 2D FITS images. Supported data:

- MUSE: 3D spectral cubes (`.fits`)
- MIRI: mid-infrared spectral cubes and 2D slice maps (`.fits`)
- NIRSpec: near-infrared spectral cubes (`.fits`)
- 2D FITS images: intensity maps, moment maps, and Gaussian parameter maps

The repository includes sample JWST cubes of HH 30 (MIRI and NIRSpec) in `docs_data/cubes/`. See `docs_data/README.md`. For other targets, provide your own data from observations or an archive.

## Usage

### Basic Operation

1. Start the application. After a pip installation, activate its environment and run this in any folder:

```bash
ifu-analyzer
```

From a copy of the repository, run `python main.py` in the repository folder.

2. Load and view the data:
   - Click "Load Cube" and select a data cube. The file loads directly.
   - You can open another cube in the same window. If the file cannot be loaded, a message says why, and the window stays as it was. A 1D spectrum is refused with a message to use "Load Spectrum". A new cube starts as a new start: the fits, the markers, the continuum, the Doppler shifts, the regions, the line lists, the Flux Map and Gaussian map caches, Normalize and Overplot, and the colormap and scale of the slices all go back to their defaults. The 2D window and the rotational diagram window stay open, because they do not use this cube.
   - Every open and save window starts in the folder of the last file that you opened or saved, and the application remembers that folder after you close it. A save window with a suggested file name uses the same folder. If the folder no longer exists, the window uses the default folder of your system. The save button of the plot toolbars starts in the same folder, but a file that you save with it does not change the folder of the other windows.
   - To work on one spectrum with no cube, click "Load Spectrum" and select a text file or a 1D FITS table (for example a JWST x1d file) instead. If the window already shows a cube or a spectrum, the new spectrum opens in a new window, and the first window stays as it is. A file that gives its units and column names loads straight away. A JWST x1d file does: it loads with `FLUX` in Jy and the errors of `FLUX_ERROR`. The window has no choice of `SURF_BRIGHT` for such a file; in a script, give `y_column="SURF_BRIGHT"` to `load_spectrum`. For a file that does not give them all, a window asks which column is the wavelength, the flux, and the flux error, and what the units are. The window also opens for a file that "Save Spectrum" wrote, so that you can choose the column, for example "subtracted". It starts on "original". Rows that the `DQ` column marks as DO_NOT_USE are removed, and the window says so. A FITS file that holds a cube or an image is refused. In that window, say the instrument (and the NIRSpec grating) if you want the multi-Gaussian fit to use the resolving power of the instrument. Rows with no number are removed, and rows out of order are sorted. The window says so. Click "Header" to read the comment lines (the lines that start with #) of the file. For a FITS file, these are the header cards. A fit file loads as a spectrum only, and a message says which button loads the fit. To open a cube in a window that shows a spectrum, click "Load Cube".
   - Use the spectrum plot (bottom) to move along the wavelength or velocity axis.
   - Click "Set Left Slice" or "Set Right Slice", then click on the spectrum to set the wavelength of that slice.
   - Adjust the colour scale and the colormap.
   - Move the cursor over a slice. The Cursor Info shows the pixel, the RA, the Dec, and the value.
   - The RA and Dec grid is on when a cube loads. Click the "Grid" button in the side column of a slice to hide or show it. The button is off and not usable when the FITS header has no celestial WCS.

### Region Analysis

3. Select and examine a region:
   - Click a shape button (point, rectangle, ellipse, or freehand) to start a region tool.
   - To make a circle, draw an ellipse. Then click "Edit Shape" and drag a corner until the width and the height are the same.
   - Draw the region on either slice view.
   - The statistics update automatically.
   - The extracted spectrum shows in the bottom panel, on the "Left Region" or "Right Region" tab. A spectrum is a sum of pixels, so it is a flux. For a cube in MJy/sr, every spectrum (the integrated spectrum, a region, and one pixel) is in Jy: the sum of the pixel values times the solid angle of one pixel times 1e6. The slices stay in MJy/sr. The "sum" in the statistics of a slice is shown in Jy, and it equals the region spectrum at the wavelength of that slice. The spectrum views of the map windows are also in Jy: the Flux Map preview, the window of a clicked pixel of a flux map or a Gaussian map, and the Line Fit window of the rotational diagram, with their Save Fit files. The maps stay in MJy/sr, so the Amplitude of a pixel window is the value of the Amplitude map times the solid angle of one pixel times 1e6.
   - Use the copy button to copy a selection, a colormap, or a colour scale to the other panel.
   - Use the "Region" button (the dashed box with a cursor) to save the region as sky coordinates, or to import a saved region onto that slice.

### Gaussian Fitting

4. Fit a Gaussian line profile. Open the "Gaussian Fit" group.

   **Single-line fitting (the spectrum on the active tab):**
   - Click "Fit Left", then click the spectrum to mark the left edge of the fit window.
   - Click "Peak", then click the spectrum to mark the line peak.
   - Click "Fit Right", then click the spectrum to mark the right edge. "Fit Left" must be to the left of "Fit Right".
   - Optionally, mark a line-free noise region with "Noise Left" and "Noise Right". In a single-line fit, the noise region does not change the fitted numbers. The Save Fit file records it. In a script, give it as `noise_min` and `noise_max` to `fit_gaussian`.
   - Click "Fit Gaussian" to run the fit.
   - Read the fit results: the centre, the amplitude, the width, the area, the baseline, and R².
   - Click "Save Fit..." in the results window to save the fit. Click "Load Fit" later to see the same fit again, with its five markers, on the same spectrum.

   **Full-cube mapping:**
   - Mark "Fit Left", "Peak", and "Fit Right" as above. The map fit also needs the noise region ("Noise Left" and "Noise Right").
   - Click "Fit Gaussian Map" to fit every pixel.
   - Wait for the background processing (10 to 30 seconds is typical).
   - View the parameter maps (Area, Amplitude, Continuum, Centre, Velocity, FWHM, and so on). The Continuum map is the mean of the baseline of each pixel over the fit window.
   - The Velocity map needs a rest line. When you select "Velocity" in the parameter list, choose the molecule or atom of the line in the fit window. A table lists the lines of that species from HITRAN and the LST catalog. Select the line that the peak shows. Its vacuum wavelength is zero velocity. If you cancel, the Velocity map is not made, and the results window gives the reason. To use another line, click "Change rest line..." next to the parameter list. The map redraws with the new line.
   - A map that was fit on a shifted spectrum has no Velocity map. The line centers of that map are not the observed wavelengths. Revert the shift of that spectrum (see Doppler shift) and fit the map again. The other parameters stay available.
   - "Systemic velocity [km/s]" (Velocity map only) is a box under the parameter list. Type a velocity and click "Apply" (or press ENTER) to move the zero of the Velocity map by that velocity. Only the Velocity map changes. The other maps and the spectrum do not change. The color scale does not reset when you apply a new velocity. The title and the statistics of the map give the velocity that was removed, and the exported FITS file has it in the `VSYS` keyword. In a script, use `systemic_velocity` in `create_velocity_map`.
   - To add lines (for example from HITEMP), click "Load line list file..." in the table. Use a CSV with the columns `wavelength` and `species`, a HITRAN-format `.par` file, or an LST catalog `.lst` file. Give vacuum wavelengths in a CSV. Unzip a HITEMP file before you load it. Lines from a file show in amber.
   - The LST catalog starts at 0.70 µm, and HITRAN has no atomic lines. For a MUSE line such as H-alpha, you must load a file.
   - MUSE cubes use air wavelengths (axis type `AWAV`). The app converts the rest line to air before it makes the map. A cube header that gives no `AWAV` or `WAVE` axis type has no Velocity map.
   - With "Pixel Select: ON" in the results window, click a pixel on the map to see its fit.
   - Export the residuals cube as FITS if it is necessary.

### Continuum Fitting

5. Subtract the continuum. Open the "Continuum Fit" group. It has two buttons. "Integrated Spectrum" opens a window to fit the integrated spectrum. "Pixel-by-Pixel" opens a window to fit every pixel and save the continuum cubes. The windows stay open while you click on the spectrum. Drag a window if it covers the plot.

   **Integrated spectrum.** Click "Integrated Spectrum".

   **Automatic method:**
   - Click "Automatic".
   - Optional: click "Mask Spectrum" to hide a range of the spectrum from the fit. Click two wavelengths on the spectrum. The range between them turns gray. Mask more ranges in the same way. Make a mask a little wider than a dip, because the sides of the dip also lower the continuum. To remove one range, click inside it. "Clear Masks" removes all ranges of the spectrum you see.
   - Click "Save Masks" to save the ranges of the spectrum you see to a .txt file. Click "Load Masks" to read them again, for example to repeat the same masks on another day. The loaded ranges replace the ranges of the spectrum you see. Ranges that you add after the load join the loaded ranges, and ranges that overlap become one range. The file gives the wavelength unit and the Doppler shift, so the ranges stay on the same part of the spectrum if the shift is not the same as when you saved them. In a script, use `save_continuum_masks` and `load_continuum_masks`. They read and write the same file.
   - A change of the masks removes the fitted continuum, and the subtraction if there is one. Click "Fit Continuum" again.
   - Click "Fit Continuum" to open the parameter dialog.
   - Set the window size, the sigma threshold, the peak-exclusion width, the iterations, and the smoothing factor.
   - The fitted continuum shows in orange over the original spectrum.
   - Click "Subtract Continuum". The full subtracted spectrum is shown.
   - Click "Fit Continuum" again to remove the continuum of this spectrum, and its subtraction.
   - The automatic fit finds emission lines only. Mask an absorption feature yourself.
   - Each spectrum (Full, Left, Right) has its own masks. A Doppler shift moves the masks with the spectrum. The Flux Map and "Set Parameters and Save" in Pixel-by-Pixel use the masks of the Full spectrum. A multi-Gaussian fit with no fitted continuum uses the masks of the spectrum that it fits.
   - Inside a masked range, the continuum is not measured data. A line in that range has a smooth baseline between the two sides of the range. The `# Continuum:` line of a saved file lists the masked ranges as `mask_ranges`.
   - If the masks leave fewer than 10 points to fit, a message says so, and no continuum is made.

   **Custom interactive method:**
   - Click "Custom".
   - Click "Select Points" to enter point-placement mode.
   - Click on the spectrum to place an anchor point. The point snaps to the data.
   - Use "Delete Point" mode to remove a point. A minimum of 3 points is necessary.
   - Click "Fit Continuum". The fitted cubic-spline continuum is shown in orange. The points stay, so you can add or remove points and fit again.
   - Click "Subtract Continuum" when the curve is right. The full subtracted spectrum is shown and the points are removed. Click "Subtract Continuum" again to undo the subtraction. The orange curve then shows again. If you changed the points after the last fit, the button asks you to fit again first.
   - Click "Select Points" again to start over. Unpressing it, or clicking Home, removes the points and the custom continuum.
   - Save the points with "Save Points" before you subtract, and save the result with "Save Spectrum".
   - "Load Points" loads the points of a saved file. It starts the point selection if the selection is not on, so you do not need to click "Select Points" first. The loaded points replace the points on the plot. The loaded points keep the flux values of the file, so use them on the same data. If the file gives no flux unit, a message says which unit the points use. A line that is not `wavelength, flux` is skipped, and a message lists the skipped lines. The other lines still load. In a script, `load_continuum_points` gives a warning for the skipped lines.
   - In a script, use `select_continuum_points`, `fit_custom_continuum`, `save_continuum_points`, and `load_continuum_points`. A click in the GUI gives the sample of the spectrum that is nearest to the click, with the flux of that sample. `select_continuum_points(wavelength, flux, wavelengths)` gives the same points for the wavelengths that you choose. `fit_custom_continuum(wavelength, flux, points)` fits the same natural cubic spline, and the result is the same as the GUI result. The two file functions read and write the same file as "Save Points" and "Load Points".

   **Pixel-by-Pixel.** Click "Pixel-by-Pixel". The tool fits the continuum at every pixel. It saves the continuum cube and the continuum-subtracted cube as two FITS files.
   - The selected tab sets the pixels. On the Full tab, the tool fits the whole image. On the Left or Right tab, it fits only the pixels of that region, and the other pixels are NaN in both cubes. Draw a region of more than one pixel first. In a script, give `region_mask` to `save_continuum_cubes`.
   - Automatic: click "Automatic", then "Set Parameters and Save". Set the fit parameters, then choose the base file name.
   - Custom: click "Custom", then "Select Points". Click the continuum points on the spectrum. Only the wavelengths of the points are used. At each wavelength, each pixel gets the median of a small window of its own flux, without outliers. A cubic spline goes through these values, and it is flat beyond the first and the last point. If some pixels with data get no continuum, a message gives their number. "Delete Point", "Save Points", and "Load Points" work as in the Integrated Spectrum window. A minimum of 3 points is necessary. Click "Save Cubes", then choose the base file name. Click "Cancel" to remove the points and end the point selection without a save.

### 2D Image Viewer

6. Examine a 2D FITS image.

   > Click the `2D` button in the main window to open the viewer.

   - Load an image with "Load 2D FITS (Left)" or "Load 2D FITS (Right)".
   - To see a different HDU of the same file, click "Header" on that panel and choose the HDU in the "HDU" list. An HDU with a 2D image (marked "image") also shows in the panel. For example, choose `NCOL` in a rotational-diagram map file to see the column density instead of the temperature.
   - The RA and Dec grid shows when an image loads, if the FITS header has a celestial WCS. Click the "Grid" button in the side column of a panel to hide or show it.

   **Rotation:**
   - Click the "Rotate" button (the circular arrow) in the side column of a panel.
   - Set the angle, select "Counter-Clockwise" or "Clockwise", and click "Rotate".
   - "Revert" puts the image back in the orientation it had when you loaded it. For a file that was saved rotated, that is the saved orientation, not the original one.
   - The WCS labels stay correct at any angle.

   **Shift (coordinate correction):**
   - Click the "Shift" button (the four arrows) in the side column of a panel.
   - Type the shift in RA (east) and Dec (north), in arcseconds, and click "Shift". The picture does not move. Only the coordinates change.
   - Click "Save FITS" to keep the corrected coordinates in a new file.

   **Contours.** Click the "Contour" button in the side column of a panel. Each item of its menu acts on that panel.
   - Click "Plot Contour..." and set:
     - The source image ("Generate contour FROM": "Same Image (Self)", or "Other Image (Match WCS)" for a WCS-matched cross-image contour)
     - The sigma (blank for the Astropy automatic value, or enter a value)
     - The levels as a comma-separated list, for example `3, 5, 10` (multiples of sigma) or `50%, 30%` (percent of the peak)
     - The contour colour (choose one from the list)
   - A contour line is drawn at the median plus N × sigma for each number N, and at that percent of the peak for each number with a % sign.
   - "Clear Contours" removes all contour overlays from the panel.

   **Save contour:**
   - Click "Save Contour...". The tool saves all the contours of that panel to a `.txt` file with the columns `level, x_pixel, y_pixel, RA_deg, Dec_deg`.

   **Load a saved contour:**
   - Click "Load Contour..." and select a saved contour `.txt` or `.csv` file. Then choose the line colour.
   - The contour is drawn on that panel through the WCS mapping.

   **Pair Superimposition:**
   - Load a different image into the left panel and the right panel.
   - Open the "Superimposition" group and click "Pair Superimposition".
   - Row 1 is the left panel, and it is the base image. Row 2 goes on top of it. Set row 2 to Image (a colormap) or to Contour.
   - Select the colormap and the alpha (0.5 is a good starting value) for an Image row, or the color, the line style, the thickness, and the sigma levels for a Contour row.
   - Rotation and Shift start as the values of the panels. Change them in the table if you need other values. The panels do not change.
   - Click "Produce". A new window shows the layers, placed on the base image by their sky coordinates (WCS).

   **Pair Convolution (resolution matching, two images).** Open the "Convolution" group.
   - Load two MIRI or NIRSpec images of the same field into the left panel and the right panel. Each must be in a flux-per-pixel or surface-brightness unit.
   - Click "Pair Convolution". If a header gives no line wavelength (no `LINEWAVE` key, and no `LAMMIN` with `LAMMAX`), the tool asks for it.
   - The confirmation table shows each image with its line wavelength, pixel scale, original PSF, and kernel width, and the output grid size above it. The image with the longer wavelength is the reference.
   - Click "Convolve" to run. A window shows the convolved map and the flux audit: the input total, the output total, and `Ratio out/in`.
   - Click "Save FITS" in that window to save the map. The output FITS file has a 2-HDU layout (image and `COVERAGE`).
   - If both panels have the same wavelength, a message explains that there is nothing to convolve.

   **Batch Convolution (resolution matching, several files):**
   - Open the "Convolution" group and click "Batch Convolution".
   - Click "+ Add FITS Files" and select two or more 2D FITS files (MIRI or NIRSpec, flux-per-pixel or surface-brightness units, the same field).
   - Click "Process & Download ZIP", choose a save path for the output `.zip` file, and check the confirmation table.
   - The file with the longest wavelength is the reference. All outputs are on its pixel grid, ready for a comparison.

### Rovibrational Flux Mapping

7. Extract the flux from the full data cube for any target species. Open the "Lines & Fit" group.
   - Load lines with "Fetch HITRAN" or "Import Lines", then choose the ones you want with "Show Lines".
   - If you search all isotopologues in "Fetch HITRAN" and some of them cannot be downloaded, a message gives their numbers. Without an internet connection, only the isotopologues that come with the program are in the list.
   - The tool fits emission lines.
   - If you run the Flux Map again with the same range, lines, and continuum settings, it offers the previous results.
   - Optionally, click "Contam. Lines" to exclude contaminating lines from the fit.
   - Click "Flux Map". The continuum subtraction always runs automatically before the detection, with the default or the custom parameters.
   - View the flux maps, the SNR statistics, and the detection quality.
   - A pixel with no detected line is NaN (empty) in the flux map, not 0. The statistics count the detected pixels only.
   - Export the results with the integrated flux estimates.

### Rotational-Diagram Analysis

8. Fit the rotational temperatures.
   - Click "Rotational Diagram" to open the analyzer window. The molecule shows in the top row. It shows "--" until you fetch or import lines.
   - Fetch line data with "Fetch from HITRAN", or import a custom CSV with "Import from CSV".
   - Select the lines to include. Click a check box or drag down the column. "Select All" and "Deselect All" change every line.
   - Enter the measured flux for each line. Enter the flux error or the error percentage. The other value updates when you change one.
   - For a non-detection, mark the line as an upper limit. Use "Load Cubes" and "Calculate Fluxes" to derive the flux or the limit from the cube.
   - The flux from "Calculate Fluxes" is read-only. You can still edit its error. The error cell then turns yellow, and its tooltip shows the value from the fit.
   - Click "Header" to read the FITS header of a loaded cube.
   - Enter the distance ("Distance (pc)"), which is required. Optionally enter the emitting radius ("Emitting Radius (au)"). Both fields start empty. Without a radius, N is a total molecule count instead of a column density. Then choose a 1T or a 2T fit in "Fit".
   - A 2T fit needs at least 5 lines, because the model has 4 unknowns. "Fit OPR" needs at least 3 detections for a 1T fit and 5 for a 2T fit.
   - Click "Run Fit". If any line is an upper limit, the fit switches to PyMC Bayesian censored regression instead of ordinary least squares.
   - Read the fitted temperature or temperatures and the column densities in the results dialog. The dialog also shows the radius and the distance that the fit used.
   - Click "Save Fit" to save the results to a tab-separated text file. The results are the lines that start with "#". Below them is one row for each plotted point: the wavelength, E_u, log10(N_u/g_u), its error, and the upper-limit flag. After a blank line comes the fit line, as plotted: 200 values of E_u and the model log10(N_u/g_u). A 2T fit has a column for each component and one for the combined model. The file does not contain the flux values. "Save Fluxes" saves those.
   - Double-click "View" in the Source column to read the FITS header of the cube that a flux came from. The cube must be loaded. The tooltip of the cell names the instrument and the file.
   - Double-click "View" in the Fit column to see the Gaussian fit of a line. Click "Save Fit..." there to save the spectrum and the fit curve to a text file. The curve is the Gaussian of that line alone, within 3 sigma of its center, the same curve that the window draws. A line that was imported from a Gaussian map has no full spectrum, so its file has only the fit window.
   - Click "Save Fluxes" to save the fluxes as a CSV file. "Import from CSV" reads the file back.

   **Start again:**
   - Click "Clear Cubes" to remove the loaded cubes. This also removes the region, the calculated fluxes, and the calculated maps. The window asks first. Fluxes that you typed stay.
   - When you fetch or import a new line list and cubes are loaded, the window asks if it must clear the cubes.
   - To keep the first analysis, click the new-window button. The new window starts empty.

   **Temperature map (every pixel):**
   - Load the cubes with "Load Cubes". To add a flux map that you made in another tool, use "Load Maps".
   - Click "Calculate Maps". The tool asks for the detection threshold (3σ is the default) and makes one flux map for each checked line. If you check another line later, it makes only the map of the new line. It keeps the other maps, unless you change the threshold, the contaminating lines, or the cubes. Double-click "View" in the "Map" column to see a map.
   - Click "Convolve Maps" to put all maps on one grid at the coarsest resolution. It needs two or more lines. It shows its preview first. Double-click "View" in the "Convolved Map" column to see a map.
   - Click "Run Map". It needs at least 3 lines (5 lines for a 2T fit). The results window shows the temperature map, and a click on a pixel refits the diagram of that pixel.
   - Uncheck and check lines without a new calculation. The flux maps stay, and the "Map" and "Convolved Map" links stay. "Run Map" works at once if all checked lines are in the last convolution and the coarsest checked line is the reference line of that convolution. If you uncheck the coarsest line, or check a line that is not in the last convolution, "Run Map" is off until you click "Convolve Maps" again. "Convolve Maps" uses the flux maps that you already have. It does not fit them again.
   - Click "Save Maps" to save the maps as FITS and PNG files in one zip file.

   **Region (optional):**
   - Click "Draw Region" to draw a region on the flux map of a line. It needs "Calculate Maps" first. Or click "Import Region" to load a region that you saved with the "Region" button in the main window or with the "Region" button in the 2D viewer.
   - Click "Save Region" to save the region as a text file. The main window and the 2D viewer can read it.
   - "Calculate Fluxes" and "Run Fit" then use only that region. "Delete Region" goes back to the whole cube.
   - The maps always use the whole cube, so they do not match a fit that uses a region. While a region is active, the "Map" and "Convolved Map" links are hidden, and "Calculate Maps", "Convolve Maps", and "Run Map" are disabled. The maps stay in memory. When you click "Delete Region", the links come back and the buttons work again.
   - A region change clears the calculated fluxes, because they belong to the old region. Fluxes that you typed stay.
   - The text of "Run Fit" has a line "Region = ..." under the distance. It names the shape of the region (polygon, rectangle, ellipse, or point), or says "whole cube". The line is in the "Save Fit" file too. If some of the lines have a typed or imported flux, it adds "(calculated lines only)". If all of the fluxes were typed or imported, there is no region line. In a script, `calculate_fluxes` gives each line a `region` key, `run_fit` keeps it, and `diagram_report` prints it.
   - "Calculate Maps", "Convolve Maps", and "Run Map" always use the whole cube.

### Data Export

9. Export the results:
   - **Spectrum:** click "Save Spectrum" in the row with the shift buttons. The comment lines at the top of the file give the source file, instrument, wavelength and flux units, air or vacuum wavelengths, the Doppler shift that was applied, the continuum that was used, and the column names.
   - **Slice:** click the "Save" button in the side column of the slice.
   - **Continuum:** click "Save Points" to export the anchor points, or "Save Spectrum" for the full five-column file.

### Additional Features

10. Other tools:
   - **Header viewer:** open "Header" to inspect the FITS header of a selected HDU.
   - **Line catalog:** "Import Lines" loads a custom spectral-line list: a CSV with `wavelength` and `species` columns, a HITRAN-format `.par` file (for example HITEMP), or an LST `.lst` file. The program finds the format from the first line of the file. A `.par` file gives its molecule from its first record. An LST file with more than one species asks which species to load. Unzip a HITEMP file before you load it.
   - **HITRAN database:** "Fetch HITRAN" queries molecular lines. "Show Lines" lists the loaded lines and lets you choose which ones to plot.
   - **Normalize spectrum:** the "Normalize" checkbox divides every spectrum by the peak of the full spectrum. "Show Left" and "Show Right" overlay a region's spectrum on the "Full" tab. "Self-Normalize Left" and "Self-Normalize Right" divide a region's spectrum by its own peak. A normalized spectrum has no unit, so the y-axis then says "Normalized flux".
   - **Doppler shift:** two buttons control a multiplicative wavelength correction (km/s). "Preview Shift" asks for the velocity and shows the shifted spectrum in orange. Click it again to cancel the preview. "Apply Shift" applies the preview. When no preview is pending, click "Apply Shift" again to revert the spectrum to its original wavelength. A button is pressed while its state is active for the spectrum you are looking at. Applying or reverting a shift clears the Gaussian fits, the Fit and Noise markers and the Gaussian map of that spectrum. Place the markers again on the shifted spectrum. Line markers (HITRAN, LST, contaminant) stay at their wavelengths. Shifting or reverting the Full spectrum also updates the two slice wavelength boxes, the slice titles and the slice markers on the spectrum. The legend says what was done to a spectrum, for example "Shifted Spectrum (+50.0 km/s)" or "Total Spectrum (continuum subtracted)". A file from "Save Spectrum" or "Save Fit" keeps the shift. When you open it with "Load Spectrum", the legend shows the shift, a new shift adds to it, and "Apply Shift" with no preview goes back to the unshifted wavelengths. A file from "Save Fit" or "Save Parameters" records the shift too. In a script, give `shift_factor=cube.shift_factor` to `fit_gaussian` or `fit_multi_gaussian` when they save a file.
   - **Show menu:** the "Show" button, next to "Save Spectrum", opens a list of groups: Continuum, Zero line, Slice markers, Fit markers, Noise region, Gaussian fits, Contaminants, and Shift preview. Clear the check mark of a group to hide its lines and their legend entries. Nothing is removed: set the check mark again to see them. "Continuum" also has the gray masked ranges and the custom continuum points. "Zero line" is the line at zero that a subtracted continuum shows. "Gaussian fits" also has the box with the center, FWHM, and R² of a single fit. "Contaminants" also has the contaminant line markers. The other line markers and the spectrum always stay. A group turns on again when you add something to it, for example when you place a Fit marker. "Legend box" hides only the box, and the lines stay. Each window keeps its own "Show" settings. The Gaussian map pixel-fit window and the rotational-diagram fit windows have a "Legend" check box in the toolbar row of the plot. Clear it to hide the legend of that plot.
   - **Spectrum height:** drag the divider between the slices and the menu groups up or down. The spectrum and its buttons are below the divider. The plots change size while you drag. Double-click the divider to put it back at its start position. The window starts with the slices as tall as they can be while the slice buttons still use two columns. The divider stops when the stats and the cursor info of the slices would no longer fit. The spectrum always keeps room for the tallest menu, so opening a menu never makes the slices smaller. The divider stays at its start position, also when you resize the window, until you move it.
   - **Wavelength range:** the "λ min" and "λ max" boxes (in µm) in the "Lines & Fit" group set the range for "Fetch HITRAN", "Import Lines", "Contam. Lines", and "Flux Map". They fill from the cube when you load it.
   - **New window:** the new-window button opens an independent application window for a multi-file comparison.

## File Structure

```
IFU-Analyzer/
├── main.py                                   # Starts the application from a copy of the repository
├── pyproject.toml                            # Package settings for pip. The version pins match requirements.txt
├── notebooks/
│   └── api_tutorial.ipynb                        # A tour of the functions of api.py on the sample data in docs_data/
├── test_api_notebook.py                      # Runs every cell of api_tutorial.ipynb and prints [OK] or [ERROR]
├── warm_hitran_cache.py                      # Builds the offline HITRAN starter pack in cube_explorer/data/hitran/
├── cube_explorer/
│   ├── __init__.py                           # Package version
│   ├── app.py                                # Application start code, used by the ifu-analyzer command and main.py
│   ├── __main__.py                           # python -m cube_explorer
│   ├── api.py                                # Programmatic (non-GUI) interface for scripts and notebooks
│   ├── table_export.py                       # Region files and rotational-diagram CSV files with no GUI, used by api.py
│   ├── map_export.py                         # FITS writers for the maps (Gaussian map, Flux Map, line maps), used by api.py
│   ├── gui.py                                # Main window: spectrum and slice plots, layout (~3700 lines)
│   ├── gui_continuum.py                      # Continuum-subtraction mixin (automatic and custom modes)
│   ├── gui_gaussian.py                       # Gaussian-fitting mixin (single-line, full-cube, multi-Gaussian)
│   ├── gui_flux_map.py                       # Flux-map mixin
│   ├── gui_spectrum.py                       # Spectrum-plot mixin (tabs, normalisation, overplot)
│   ├── gui_spectrum_file.py                  # Load Spectrum, Load Fit and Load Fits buttons, spectrum-only mode, error bars
│   ├── fit_file.py                           # Gaussian fit file writer and reader (GUI-free)
│   ├── spectrum_file.py                      # Text-file spectrum reader (GUI-free)
│   ├── gui_region_selection.py               # Shared region-selection controller (main window and 2D viewer)
│   ├── gui_mixins.py                         # Shared helpers for the two-panel windows, the map dialogs and the convolution preview table
│   ├── gui_rotational_diagram.py             # Rotational-diagram analyzer window
│   ├── gui_2d.py                             # 2D FITS dual viewer (WCS, rotation, contours, superimpose, resolution matching)
│   ├── superimposition_dialog.py             # Pair and Batch Superimposition windows: contour and image rows drawn over one base image
│   ├── data_loader.py                        # CubeData: FITS loading and instrument detection
│   ├── gaussian_fitter.py                    # Single and multi-Gaussian line fitting; full-cube parallel fits
│   ├── flux_map_extractor.py                 # Full-cube rovibrational flux mapping for any species
│   ├── continuum_cube.py                     # Per-pixel continuum fits that write the continuum and continuum-subtracted cubes
│   ├── rotational_diagram_h2_fitter.py       # H2 rotational-diagram temperature fits (1T and 2T)
│   ├── rotational_diagram_general_fitter.py  # Rotational-diagram fits for non-H2 species
│   ├── rotational_diagram_map.py             # Rotational-diagram maps and fits, and the header checks for the Load Maps button
│   ├── rotational_diagram_map_dialogs.py     # Workers and dialogs for the rotational-diagram maps
│   ├── convolve_reproject.py                 # PSF-matching convolution and reprojection (2D viewer and rotational-diagram maps)
│   ├── fits_export.py                        # Shared FITS headers and writers for the map exports
│   ├── region_io.py                          # Save and load a region as sky coordinates
│   ├── visualization.py                      # SpectrumPlotter and SlicePlotter, and the drawing functions that the API plot() shares with the GUI
│   ├── region_selector.py                    # Matplotlib region-selector widgets
│   ├── scale_dialog.py                       # Colour-scale and colour-range dialog (Linear, Log, Power)
│   ├── colormap_dialog.py                    # Colormap-selection dialog
│   ├── continuum_dialog.py                   # Automatic-continuum parameter dialog
│   ├── custom_continuum.py                   # Interactive continuum anchor-point selector
│   ├── pixel_diagnostics.py                  # Pixel-level fit-inspection dialog
│   ├── result_text.py                        # The texts of the result windows (GUI-free), shared by the windows and the API
│   ├── flux_map_dialogs.py                   # Flux-map configuration dialog, worker, and results dialog
│   ├── gaussian_dialogs.py                   # Gaussian-map worker and results dialog
│   ├── species_dialog.py                     # Line-selection dialog ("Show Lines")
│   ├── table_drag_select.py                  # Sortable tables with drag-to-check boxes
│   ├── line_catalog.py                       # Line identification and HITRAN integration
│   ├── transition_patterns.py                # Per-molecule transition patterns for HITRAN lines
│   ├── molecule_transition_filters.py        # Transition filter prompts for HITRAN lines
│   ├── unit_converter.py                     # Wavelength, frequency, velocity, and CGS unit conversion
│   ├── utils.py                              # Instrument detection and helper functions
│   ├── icon_loader.py                        # Loads the SVG button icons
│   ├── icons/                                # SVG button icons (Calcite Sharp Line Icons, MIT License)
│   └── data/                                 # Data files that the package reads
│       ├── hitran/                           # Offline HITRAN starter pack
│       ├── lst/                              # LST line catalog (.lst) and its ReadMe, for the Velocity map rest-line table
│       └── nirspec_disp/                     # JWST NIRSpec resolving-power tables
├── docs_data/                                # Sample cubes, maps, spectra and line lists for the docs and the notebook
├── docs/                                     # Sphinx documentation sources. The code of the user guide comes from the notebook (docs/make_snippets.py)
└── data/                                     # Local sample FITS files (not tracked)
```

The `CubeExplorer` class in `gui.py` is composed from the `gui_*` mixins listed above.

---

## Troubleshooting

1. **Memory errors:**
   - Close other applications.
   - Use a smaller data cube.
   - The application uses memory mapping for a large file automatically.

2. **Display problems:**
   - Confirm that PyQt5 is installed correctly.
   - Update the graphics drivers if the rendering is wrong.
   - Try a different colour scale (Log or Power) for a better contrast.

3. **File-loading errors:**
   - Confirm that the file format matches a supported instrument.
   - Check the FITS header for the required keywords (`INSTRUME`, `TELESCOP`).
   - Confirm that the file is not corrupt.
   - The 2D viewer reads 2D FITS images directly.

4. **The WCS grid is not visible:**
   - Confirm that the "Grid" button of the panel is on. It is off and not usable when the image has no celestial WCS.
   - Confirm that the FITS header has `CTYPE1` and `CTYPE2` with an RA/Dec projection.
   - Check the terminal for the `DEBUG rebuild_axes` messages, which report the WCS parse status.
   - A non-celestial WCS falls back to plain pixel axes automatically.

5. **Superimposition misalignment:**
   - A visible offset between the two images indicates a WCS header difference between the two files, or a pointing offset between the two instruments.
   - Open "Header" on each panel and compare the WCS keywords.
   - If you know the pointing offset, correct it with Shift RA and Shift Dec.

6. **"Pair Convolution" or "Batch Convolution" problems:**
   - An "Unsupported Instrument" message means that a file is not from MIRI or NIRSpec. The PSF formulas exist for those two instruments only.
   - An "Unsupported BUNIT" message means that a file is not in a flux-per-pixel unit and not in a surface-brightness unit such as MJy/sr.
   - The tool asks for a line wavelength when the header has no `LINEWAVE` key and no `LAMMIN` with `LAMMAX`. Enter the wavelength in µm.
   - A "same wavelength" message is expected when both panels have the same wavelength. No action is necessary.
   - A "No Sky Overlap" warning means that the two images cover disjoint sky regions. Load images of the same field. In "Batch" mode, the warning lists the file pairs that do not share sky, so you can remove the off-field file and try again.
   - A "Missing Pixel Scale" message means that a header has no valid `CDELT` or CD matrix. The pixel scale is necessary to compute the kernel size.
   - A flux-audit ratio clearly below 1 means that part of the image falls outside the grid of the reference image. A ratio near 0 means that the two images barely overlap. A deviation of about 1% or less can come from NaN pixels at the edge of the image footprint.

7. **Continuum-subtraction problems:**
   - Every fit, in either mode, is applied to the original spectrum. You can refit and re-subtract repeatedly without a compounding error.
   - A "No Continuum" message means that you clicked "Subtract Continuum" before the fit. Click "Fit Continuum" first. For a custom continuum, click "Select Points" and place at least 3 points before "Fit Continuum".
   - A "Too Few Points" message in custom mode means that you tried to fit with fewer than 3 anchor points. A cubic spline needs at least 3.
   - For a very noisy spectrum, increase the median-filter window size to 101 and the sigma threshold to 3.0.

8. **Gaussian-fitting problems:**
   - Select an adequate wavelength range (at least 5 points).
   - Check for a positive peak after the baseline subtraction.
   - An "x0 is infeasible" error is handled automatically with bounds clamping.
   - A low success rate can indicate a noise-dominated region.

9. **Installation problems:**
   - A "Failed building wheel for llvmlite" or "numba" message means that pip tried to build a package from source code. Run `python -m pip install --upgrade pip`. Then confirm that `python --version` shows 3.13, and run `pip install -r requirements.txt` again.
   - On an Intel Mac, pip installs older versions of `llvmlite` and `numba`, because the newest versions have no files for Intel Macs. This is expected.
   - A "No matching distribution found for PyQt5" message on Linux means that the computer has an ARM processor. PyQt5 has no files for it, so Linux on ARM is not supported.
   - On an Apple Silicon Mac with conda, run `python -c "import platform; print(platform.machine())"`. If it prints `x86_64`, conda runs under Rosetta. The program works, but a conda for Apple Silicon (for example Miniforge) is faster.

## Citing

IFU Analyzer is based on scripts developed in Pascucci et al. 2025. If you use this software, cite the software and this paper:

```bibtex
@ARTICLE{2025NatAs...9...81P,
       author = {{Pascucci}, Ilaria and {Beck}, Tracy L. and {Cabrit}, Sylvie and {Bajaj}, Naman S. and {Edwards}, Suzan and {Louvet}, Fabien and {Najita}, Joan R. and {Skinner}, Bennett N. and {Gorti}, Uma and {Salyk}, Colette and {Brittain}, Sean D. and {Krijt}, Sebastiaan and {Muzerolle Page}, James and {Ruaud}, Maxime and {Schwarz}, Kamber and {Semenov}, Dmitry and {Duch{\^e}ne}, Gaspard and {Villenave}, Marion},
        title = "{The nested morphology of disk winds from young stars revealed by JWST/NIRSpec observations}",
      journal = {Nature Astronomy},
     keywords = {Astrophysics - Earth and Planetary Astrophysics, Astrophysics - Solar and Stellar Astrophysics},
         year = 2025,
        month = jan,
       volume = {9},
        pages = {81-89},
          doi = {10.1038/s41550-024-02385-7},
archivePrefix = {arXiv},
       eprint = {2410.18033},
 primaryClass = {astro-ph.EP},
       adsurl = {https://ui.adsabs.harvard.edu/abs/2025NatAs...9...81P},
      adsnote = {Provided by the SAO/NASA Astrophysics Data System}
}
```

To cite the software, use the "Cite this repository" button on GitHub, which reads `CITATION.cff`. The button does not give the paper, so copy the paper from here.

## Credits

**Authors:** Jose Santiago Campa Morales, Ilaria Pascucci, Naman Bajaj, Sophie Clark, and Manoj Sai Annapareddy.

**Code and methods:**

- Naman Bajaj: the rotational diagram and the convolution code.
- Ilaria Pascucci: the Gaussian and the multi-Gaussian line fitting, and the 5% flux calibration error.

**Data and formulas.** If your results use one of these, cite it too:

- HITRAN line lists: Gordon et al. 2026, "The HITRAN2024 molecular spectroscopic database", JQSRT, 353, 109807, doi:10.1016/j.jqsrt.2026.109807. HITRAN asks you to cite the edition that your lines come from.
- HITRAN partition sums (rotational diagrams of molecules other than H2): Gamache et al. 2021, JQSRT, 271, 107713.
- HITRAN Application Programming Interface (`hitran-api`): Kochanov et al. 2016, JQSRT, 177, 15.
- LST line catalog: `cube_explorer/data/lst/ReadMe20240406.txt` gives the source of the data of each species.
- MIRI PSF width: Law et al. 2023, AJ, 166, 45.
- MIRI resolving power: Jones et al. 2023, arXiv:2301.13233.
- NIRSpec PSF width: a fit by Sophie Clark.
- NIRSpec resolving power: the tables of the JWST documentation (Jakobsen et al. 2022, A&A, 661, A80).
- MUSE resolving power: Bacon et al. 2017, A&A, 608, A1.
- Air and vacuum wavelengths: Morton 1991, ApJS, 77, 119.
- Rotational diagram method: Goldsmith & Langer 1999, ApJ, 517, 209.
- H2 partition function: Herbst et al. 1996, AJ, 111, 2403.

The program also uses Astropy, NumPy, SciPy, Matplotlib, reproject, scikit-learn, PyMC, nutpie, and ArviZ. Each project tells you how to cite it.

The button icons in `cube_explorer/icons/` are from the Calcite Sharp Line Icons collection by Esri, used under the MIT License. See `cube_explorer/icons/LICENSE`.

IFU Analyzer is released under the MIT License. See `LICENSE`.

The license covers the software. The JWST data, the HITRAN line lists and the LST line catalog keep their own terms and citation requests.
