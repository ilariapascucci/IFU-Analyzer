==================
Rotational Diagram
==================

Find the temperature of H2 or CO gas from the fluxes of its emission lines. The model has one temperature (1T)
or two temperatures (2T). For H2, the application can also search the ortho-to-para ratio (OPR).

Using the Rotational Diagram Tool
==================================

**Opening the Tool**

Click the **Rotational Diagram** button in the top bar of the main window. The analyzer window opens. The
molecule (H2 or CO) shows above the table. It shows "--" until you fetch or import lines. The tool reads
wavelengths in µm, so use it with MIRI and NIRSpec cubes.

The buttons of the window are in five groups that you can open and close:

- **Lines**: **Fetch from HITRAN** and **Import from CSV**
- **Source**: **Load Cubes**, **Clear Cubes**, **Load Maps**, and **Load Contaminating Lines**
- **Flux**: **Calculate Fluxes** and **Save Fluxes**
- **Maps**: **Calculate Maps**, **Convolve Maps**, and **Save Maps**
- **Region**: **Draw Region**, **Import Region**, **Save Region**, and **Delete Region**

**Step 1: Get Line Data**

There are two ways to fill the line table:

- **Fetch from HITRAN**: In the window that opens, select the molecule (**H2** or **CO**), the wavelength range
  (µm), and the isotopologue. Check **All transitions**, or give ``v_upper`` and ``v_lower``. Then click
  **Fetch**. The table gets the wavelength, A coefficient, E\ :sub:`u`, and statistical weight of each line.
  The flux columns are empty
- **Import from CSV**: Load a file with the columns ``species`` and ``wavelength``. The ``flux`` column, a
  column with "error" in its name, and the ``upper_limit`` column are optional. **Save Fluxes** writes this
  format. An example is ``docs_data/lines/H2_lines_flux.csv``

For an imported file, the application finds the nearest HITRAN line of each row. It takes A\ :sub:`ul`,
E\ :sub:`u`, and g\ :sub:`u` from that line. A row with no HITRAN match shows in red and is off. To use it, type
A\ :sub:`ul`, E\ :sub:`u`, and g\ :sub:`u` yourself. If all rows are of one molecule, the window changes to
that molecule.

**Step 2: Get the Fluxes**

You can type the fluxes, or let the application measure them. The **Source** and **Flux** groups become
available when the table has lines.

1. Click **Load Cubes** and select the FITS cube or cubes
2. Click **Calculate Fluxes**

For each cube, the application takes its summed spectrum and an automatic continuum. It fits all lines of that
cube at the same time, with the method of :doc:`multi_gaussian_fit`. It writes the flux, the flux error, the
upper-limit status, and the fit quality into the table.

**Save Fluxes** writes the species, wavelength, flux, flux error, and upper-limit flag of each checked line to
a CSV file. **Import from CSV** reads this file, so you do not have to measure the fluxes again.

.. figure:: ../_static/rotdiag_overview.png
   :alt: The Rotational Diagram Analyzer window, showing the line table and the Run Fit / Run Map buttons side by side
   :width: 100%

   The line table, with **Run Fit** and **Run Map** at the bottom right.

**The Table**

The table has three groups of columns:

- **Use**, **λ (μm)**, **Transition**, **A_ul (s⁻¹)**, **E_u (K)**, **g_u**: the line data. **Use** includes
  the line in the fit. Click a box, or drag down the column. **Select All** and **Deselect All** change all
  lines
- **Flux**, **Flux Error**, **Error %**, **Upper Limit?**: type them, or let **Calculate Fluxes** fill them.
  Type the flux error or the error percentage, and the application calculates the other. For a non-detection,
  check **Upper Limit?**. A calculated flux cannot be edited
- **UL Flux (3σ)**, **Calculated?**, **Source**, **Fit R²**, **Fit**: only **Calculate Fluxes** fills these:

  - **UL Flux (3σ)**: the 3σ upper-limit flux of the line. It is the area of a Gaussian with a height of 3
    times the noise and the instrumental width of the line. Every line has this value, also a detection
  - **Calculated?**: the flux of this row comes from **Calculate Fluxes**
  - **Source**: the instrument and FITS file of the flux
  - **Fit R²**: the quality of the Gaussian fit. A value below 0.5 shows in red
  - **Fit**: click to see the fit of the line, with the spectrum, baseline, curve, flux, amplitude, R², and
    FWHM

- **Map** and **Convolved Map**: **Calculate Maps** and **Convolve Maps** fill these. Double-click **View** to
  see a map (see *Creating a Rotational Diagram Map*)

.. figure:: ../_static/chunk_wide_rotdiag.png
   :alt: Individual line fit plot opened from the Fit column, showing spectrum, baseline, and Gaussian fit
   :width: 90%

   The plot that **Fit** opens for one line: the spectrum, the fitted baseline, and the Gaussian fit with its
   area shaded.

.. important::

   Each checked detection needs a flux error. **Run Fit** stays off until every one has it. A script drops a
   detection with no error and tells you. An upper limit does not need an error.

   If a line is an upper limit, the application uses Bayesian censored regression, not ``curve_fit``. It uses
   an upper limit as a one-sided constraint. The model is built in PyMC and sampled with
   `nutpie <https://github.com/pymc-devs/nutpie>`_. The results text shows ``[PyMC: ...]``.

**How Calculate Fluxes Measures a Line**

The flux error has two parts, added in quadrature:

- **Statistical**: from the error of :math:`\text{area} = A \sigma \sqrt{2\pi}`, with an amplitude and a sigma
  that are not correlated:

  .. math::

     \sigma_\mathrm{area} = \sqrt{2\pi \left(\sigma^2 \sigma_A^2 + A^2 \sigma_\sigma^2\right)}

  :math:`\sigma_A` and :math:`\sigma_\sigma` come from the covariance of ``curve_fit``.
- **Systematic**: 5% of the flux, for the uncertainty of the flux calibration and the continuum

A line is an upper limit if its fitted flux is below the 3σ upper-limit flux. **Calculate Fluxes** then checks
**Upper Limit?**. You can change the check box yourself.

**Step 3: Set the Parameters**

- **Emitting Radius (au)**: optional. With a radius, N\ :sub:`u` is a column density. Without it, N\ :sub:`u`
  is a total number of molecules
- **Distance (pc)**: required. If it is empty or not a number, **Run Fit** shows a message
- **Fit**: **1T** or **2T**
- **Fit OPR**: search a grid of OPR values for the lowest χ², with the detections only. Without it, the OPR is
  3. Click **▸ Advanced** to set the grid. The default goes from 0.1 to 3.0 in 400 steps

The fit needs a minimum number of lines:

=================== ================= ================
Fit                 1T                2T
=================== ================= ================
Checked lines       at least 2        at least 5
With **Fit OPR**    3 detections      5 detections
=================== ================= ================

A 2T model has 4 unknowns, so fewer than 5 lines cannot test it.

**Step 4: Run the Fit**

Click **Run Fit**. The results window shows text and a plot:

- **Detections**: black points with error bars
- **Upper limits**: red arrows that point down
- **1T**: one dashed line
- **2T**: a dotted line for each temperature, **T1** and **T2** in the legend, and a solid red **2-component
  model** line for their sum
- The y-axis is log\ :sub:`10`\ (N\ :sub:`u` / g\ :sub:`u`)

With **Fit OPR**, the text gives the best OPR and its 1σ range. With an upper limit, the text gives the
``divergence(s)`` of the sampler (0 is best) and ``max r_hat`` (1.01 or less). For fluxes from **Calculate
Fluxes**, the text also says which pixels they used, for example ``Region = polygon`` or
``Region = whole cube``.

**Save Fit** writes a tab-separated text file. The lines that start with ``#`` are the results. Below them is
one row for each plotted point: the wavelength, E\ :sub:`u`, log\ :sub:`10`\ (N\ :sub:`u` / g\ :sub:`u`), its
error, and the upper-limit flag. After a blank line comes the fit line at 200 values of E\ :sub:`u`. A 2T fit
has a column for each component and one for the combined model. The file does not have the flux values.
**Save Fluxes** writes those.

**Use a Region (optional)**

By default, **Calculate Fluxes** and **Run Fit** use the whole cube. To use only a part of the field:

- **Draw Region**: draw a region on the flux map of one line. This needs **Calculate Maps** first
- **Import Region**: load a region file from **Save Region** in this window, the main window, or the 2D viewer.
  The application applies the region to each cube with the WCS of that cube
- **Save Region**: save the region as a text file
- **Delete Region**: use the whole cube again

While a region is active, **Calculate Maps**, **Convolve Maps**, and **Run Map** are off, and the **Map** and
**Convolved Map** links are hidden. The maps always use the whole cube. They stay in memory, and **Delete
Region** brings them back.

A region change clears the calculated fluxes, because they belong to the old region. Fluxes that you typed
stay. If only some lines of a fit have a calculated flux, the ``Region`` line of the results adds
``(calculated lines only)``.

**Cubes, Sources, and New Windows**

- **Header** shows the FITS header of each loaded cube. To see the header of the cube that gave one flux,
  double-click **View** in the **Source** column
- A calculated flux is read-only, but you can edit its error. The error cell then turns yellow, and its tooltip
  shows the value from the fit
- **Save Fit...** in the window of one line (the **Fit** column) saves the wavelength, the spectrum, and the fit
  curve of that line. The curve is NaN outside 3σ of the line center. A line from a Gaussian map has no full
  spectrum, so its file has only the fit window
- The window of a pixel of the temperature map also has **Save Fit**
- **Clear Cubes** removes the cubes, the region, the calculated fluxes, and the maps. It asks first. Fluxes that
  you typed stay
- When you fetch or import a new line list with cubes loaded, the application asks if it must clear the cubes
- To keep the first analysis, click the new-window button. The new window starts empty

Worked Examples
================

These examples use the H2 v=0→0 pure rotational lines of HH30 (5 to 17 µm). The line files are in
``docs_data/lines/``.

Fluxes from a file
------------------

These two fits use the seven lines S(1) to S(7) of ``H2_lines_flux.csv``, a distance of 140 pc, an emitting
radius of 17.5 au, and an OPR of 3.

.. figure:: ../_static/1TFit.png
   :alt: 1T rotational diagram fit on seven H2 lines, with the points on a curve around one straight line
   :width: 80%

   1T fit: T = 535.1 ± 4.8 K. The points make a curve, so one straight line cannot follow them. This is why
   2T is better here.

.. figure:: ../_static/2TFit.png
   :alt: 2T rotational diagram fit on the same seven H2 lines, following the points
   :width: 80%

   2T fit on the same lines: T1 = 273.2 ± 9.6 K and T2 = 862.7 ± 34.1 K. It follows the points.

Fit OPR
-------

This example uses ``H2_lines_fitOPR.csv``: the five lines S(1) to S(5), each with a flux error of 75%. The
distance is :math:`10^{-9}` pc and the radius is empty, so N is a number of molecules.

.. figure:: ../_static/rotdiag_fitopr_table.png
   :alt: The line table with five lines, the Fit OPR box set, and the Advanced grid open
   :width: 100%

   The five lines, with **Fit OPR** checked and **Advanced** open.

.. figure:: ../_static/2TOPRFit.png
   :alt: 2T rotational diagram fit with OPR fitted on five lines
   :width: 80%

   2T fit with **Fit OPR**. The OPR is 1.859 ± 1.072. With only 5 points for a 2T model and the OPR, the
   uncertainty of T1 is very large (202.7 ± 936.5 K).

Fluxes from Calculate Fluxes
----------------------------

**Calculate Fluxes** measured the eight H2 lines S(1) to S(8), from **Fetch HITRAN**, in the seven MIRI cubes. The
distance is 140 pc, the radius is 17.5 au, and the OPR is 3.

.. figure:: ../_static/rotdiag_calc_1T.png
   :alt: 1T fit on eight measured H2 line fluxes
   :width: 80%

   1T fit: T = 738.8 ± 7.1 K.

.. figure:: ../_static/rotdiag_calc_2T.png
   :alt: 2T fit on eight measured H2 line fluxes
   :width: 80%

   2T fit: T1 = 360.7 ± 13.1 K and T2 = 1228.5 ± 58.9 K.

Fluxes of a region
------------------

The same eight lines, measured only inside a region that **Draw Region** made on the map of the 17 µm line:

.. figure:: ../_static/rotdiag_region_select.png
   :alt: A region outlined in green on the flux map of the 17 micrometer line
   :width: 60%

   The region on the map of the 17.0348 µm line.

.. figure:: ../_static/rotdiag_region_table.png
   :alt: The line table with the fluxes of the region
   :width: 100%

   The table after **Calculate Fluxes** with the region.

.. figure:: ../_static/rotdiag_region_1T.png
   :alt: 1T fit on the line fluxes of the region
   :width: 80%

   1T fit of the region: T = 771.4 ± 7.9 K.

.. figure:: ../_static/rotdiag_region_2T.png
   :alt: 2T fit on the line fluxes of the region
   :width: 80%

   2T fit of the region: T1 = 423.8 ± 16.4 K and T2 = 1360.4 ± 92.8 K.

Upper limits
------------

.. figure:: ../_static/1TULFit.png
   :alt: 1T rotational diagram fit with two upper limits, shown as red downward arrows
   :width: 80%

   1T fit of a faint region. The two lines with the highest energy are too faint to detect, so they are upper
   limits (red arrows). T = 513.6 ± 17.1 K.

Creating a Rotational Diagram Map
===================================

**Run Map** fits a rotational diagram at every pixel. It uses the same checked lines, distance, 1T or 2T choice,
and **Fit OPR** as **Run Fit**. It is different in these ways:

- It uses **detections only**. It does not fit upper limits
- The flux of each line at each pixel comes from a convolved flux map
- The area of N\ :sub:`u` is one pixel. With a radius, N\ :sub:`u` is a column density in the pixel, and the
  value of the radius does not change the map. Without a radius, N\ :sub:`u` is the number of molecules in the
  pixel

Do these steps in order:

1. Click **Load Cubes** and select the cubes. To add a flux map from a different tool, click **Load Maps**
2. Check the lines (**Use** column). A 1T map needs at least 3 lines. A 2T map needs at least 5 lines
3. Click **Calculate Maps**. The application asks for the detection threshold (the default is 3σ, and any value
   of 0 or more is possible). It fits each checked line at every pixel and makes one flux map for each line. A
   line below the threshold is an upper limit, and the pixel is NaN in the map
4. Click **Convolve Maps**. It puts all maps on one grid at the coarsest resolution. It shows its plan first. It
   needs two or more lines
5. Click **Run Map**. It is available after steps 3 and 4. The results window shows the temperature map
6. Click **Save Maps** to save the maps in a ZIP file (FITS and PNG files)

The tooltip of a button that is off tells you what is missing.

**What the application calculates again**

- **Calculate Maps** fits only the lines that have no map. It makes all maps again if you change the threshold,
  the contaminating lines, or the cubes
- **Run Map** works immediately if all checked lines are in the last convolution, and the line with the longest
  wavelength is the reference line of that convolution
- If you clear that reference line, or check a line that is not in the last convolution, click **Convolve Maps**
  again. It does not fit the lines again

**Detections at Each Pixel**

A line counts at a pixel only if its flux passes the threshold at that pixel. A pixel needs at least 3 detected
lines for a 1T fit and 5 for a 2T fit. Each pixel has one status:

- **Fitted**: enough lines, and the fit converged
- **No data**: no valid spectrum, for example outside the cube
- **Too few lines**: fewer detected lines than the minimum
- **Fit failed**: enough lines, but the fit did not converge

This example is a map of the eight lines S(1) to S(8) in the seven MIRI cubes of HH30, at 140 pc with an OPR
of 3.

.. figure:: ../_static/rotdiag_convolution_table.png
   :alt: The convolution preview, with the pixel scale and the kernel of each line
   :width: 100%

   The plan that **Convolve Maps** shows. All maps go to the grid and the resolution of the 17 µm line.

.. figure:: ../_static/rotdiag_maps_table.png
   :alt: The line table with a View link in the Map and Convolved Map columns
   :width: 100%

   The table after **Calculate Maps** and **Convolve Maps**.

**A 1T map**

The fit of the summed spectrum (the number that **Run Fit** gives) is T = 738.8 ± 7.1 K and
Ncol = 1.12e+21 ± 5.52e+19 cm⁻².

.. list-table::
   :header-rows: 1

   * - Pixel status
     - Count
   * - Fitted
     - 370 (27.1%)
   * - Not fitted: no data
     - 221
   * - Not fitted: too few lines (fewer than 3 detections)
     - 774
   * - Not fitted: fit failed
     - 0

.. figure:: ../_static/rotdiagmap_temp.png
   :alt: Temperature map of the 1T fit, hottest near the center of the source
   :width: 80%

   Temperature map. The median of the fitted pixels is 499.6 K (standard deviation 170.6 K, range 93.1 to
   877.6 K).

.. figure:: ../_static/rotdiagmap_colden_log.png
   :alt: Column density map of the 1T fit, log scale
   :width: 80%

   Column density (N\ :sub:`u`) map, log scale. Median 3.966e+18 cm⁻² (range 1.048e+18 to 1.424e+21 cm⁻²).

.. figure:: ../_static/rotdiagmap_temperr_log.png
   :alt: Temperature uncertainty map of the 1T fit
   :width: 80%

   Temperature uncertainty (dT).

.. figure:: ../_static/rotdiagmap_coldenerr_log.png
   :alt: Column density uncertainty map of the 1T fit, log scale
   :width: 80%

   Column density uncertainty (dN\ :sub:`u`), log scale.

.. figure:: ../_static/rotdiagmap_lines.png
   :alt: Number of lines used at each fitted pixel
   :width: 80%

   Lines used at each fitted pixel. Median 4.0 (range 3 to 8).

.. figure:: ../_static/rotdiagmap_success.png
   :alt: Fit mask, white where a pixel was fitted, black where it was not
   :width: 80%

   Fit mask: white pixels were fitted, black pixels were not.

**A 2T map**

A 2T map of the same lines has two maps of each quantity: one for T1 (lower) and one for T2 (higher). The fit of
the summed spectrum is T1 = 360.7 ± 13.1 K and T2 = 1228.5 ± 58.9 K.

.. list-table::
   :header-rows: 1

   * - Pixel status
     - Count
   * - Fitted (21 of them at the highest temperature that the fit allows, 10000 K)
     - 174 (12.7%)
   * - Not fitted: no data
     - 221
   * - Not fitted: too few lines (fewer than 5 detections)
     - 970
   * - Not fitted: fit failed
     - 0

.. figure:: ../_static/rotdiagmap_2T_temp.png
   :alt: The T1 and T2 temperature maps
   :width: 100%

   Temperature maps. The median of T1 is 434.6 K (range 11.0 to 648.4 K). The median of T2 is 1357.0 K
   (range 370.9 to 10000.0 K).

.. figure:: ../_static/rotdiagmap_2T_colden_log.png
   :alt: The column density maps of the two components, log scale
   :width: 100%

   Column density maps, log scale.

.. figure:: ../_static/rotdiagmap_2T_temperr.png
   :alt: The temperature uncertainty maps of the two components, almost all black
   :width: 100%

   Temperature uncertainty maps. A few pixels have a very large uncertainty, so on a linear scale the other
   pixels look black.

.. figure:: ../_static/rotdiagmap_2T_coldenerr_log.png
   :alt: The column density uncertainty maps of the two components, log scale
   :width: 100%

   Column density uncertainty maps, log scale.

.. figure:: ../_static/rotdiagmap_2T_lines.png
   :alt: Number of lines used at each pixel of the 2T map
   :width: 100%

   Lines used at each fitted pixel.

.. figure:: ../_static/rotdiagmap_2T_success.png
   :alt: Fit mask of the 2T map
   :width: 100%

   Fit mask.

**Inspecting a Single Pixel**

Click a pixel on a map. The application fits that pixel again from the line maps that it already has, and shows
the same type of plot as **Run Fit**.

.. figure:: ../_static/rotdiagmap_pixel.png
   :alt: 1T rotational diagram of pixel (15, 11) with eight lines
   :width: 80%

   Pixel (15, 11) of the 1T map: T = 876.6 ± 10.6 K, Ncol = 8.52e+18 ± 4.47e+17 cm⁻², with 8 lines.

.. figure:: ../_static/rotdiagmap_2T_pixel.png
   :alt: 2T rotational diagram of pixel (15, 11)
   :width: 80%

   The same pixel of the 2T map: T1 = 487.8 ± 28.5 K and T2 = 1369.7 ± 93.5 K.

Using the API
==============

Each step of the window has a function with the name of its button. The code on this page comes from the
notebook ``notebooks/api_tutorial.ipynb``, which runs on the sample data in ``docs_data/``. The page
:doc:`api_tutorial` explains the first lines that every example needs. The examples of one section continue each
other, so a name such as ``lines`` or ``pairs`` is the result of an earlier example.

**Run Fit, from line fluxes**

``load_line_fluxes`` is **Import from CSV**. It reads a CSV file of lines and fluxes, and adds the HITRAN data of
each line. The ``upper_limit`` column must hold 1, 0, true, false, yes, or no, or be empty. Any other value
stops the load. ``run_fit`` is **Run Fit**:

- ``dist_pc`` (the distance) is required
- ``r_au`` (the radius) is optional. Without it, N is a total number of molecules
- ``opr=3.0`` is a fixed ortho-to-para ratio
- ``fit_opr=True`` is the **Fit OPR** box, and ``opr_grid`` is its **Advanced** grid
- ``fit2t=True`` is the **2T** fit

.. literalinclude:: ../_snippets/run_fit.py
   :language: python

.. literalinclude:: ../_snippets/run_fit.out.txt
   :language: text
   :caption: Output

A line that is an upper limit is fitted with Bayesian censored regression, as in the window.

The functions that fit a diagram take the molecule from the species of the lines, as the window does. Give
``molecule`` when the lines have no species or more than one species. A ``molecule`` that is not the species of
the lines raises ``ValueError``.

``diagram_report`` gives the text of the results window:

.. literalinclude:: ../_snippets/diagram_report.py
   :language: python

.. literalinclude:: ../_snippets/diagram_report.out.txt
   :language: text
   :caption: Output

``save_line_fluxes`` is **Save Fluxes**, and ``save_rotational_fit`` is **Save Fit** of the results window:

.. literalinclude:: ../_snippets/save_diagram.py
   :language: python

``fit_opr=True`` searches for the OPR. This is the **Fit OPR** example above, in a script:

.. literalinclude:: ../_snippets/fit_opr.py
   :language: python

.. literalinclude:: ../_snippets/fit_opr.out.txt
   :language: text
   :caption: Output

.. important::

   A 2T fit with fewer than 5 lines raises ``ValueError``. So does ``fit_opr`` with too few detections.

**Run Map, step by step**

This example does the buttons of the window one after the other for the H2 lines of HH30. The lines are in seven
MIRI cubes, so the cubes have different pixel scales. The example takes some minutes. ``load_line_fluxes`` reads
``H2_lines.csv`` (S(1) to S(7), for **Calculate Fluxes**). ``fetch_hitran_lines`` is **Fetch HITRAN**, and it
gives S(1) to S(8) for the maps. Each line gets the cube that covers it:

.. literalinclude:: ../_snippets/rotmap_lines.py
   :language: python

.. literalinclude:: ../_snippets/rotmap_lines.out.txt
   :language: text
   :caption: Output

**Calculate Fluxes** and **Run Fit** give one diagram from the summed spectrum of each cube:

.. literalinclude:: ../_snippets/rotmap_fluxes.py
   :language: python

.. literalinclude:: ../_snippets/rotmap_fluxes.out.txt
   :language: text
   :caption: Output

``calculate_fluxes`` fits the lines of one cube together, and a line below the threshold is an upper limit. Give
contaminating lines in ``contam_lines`` (``load_contaminating_lines`` is **Load Contaminating Lines**).
``save_line_fit`` is **Save Fit** of the fit view of one line, after **Calculate Fluxes**:

.. literalinclude:: ../_snippets/save_line_fit.py
   :language: python

``calculate_maps`` is **Calculate Maps**. It fits each line at every pixel of its cube, at the resolution of that
cube. ``n_sigma`` is the detection threshold (the default is 3.0). A line below it is an upper limit and is NaN in
the map. ``plot`` draws the flux map of a line.

.. literalinclude:: ../_snippets/calculate_maps.py
   :language: python

``convolution_preview`` gives the table that the window shows before **Convolve Maps**. ``convolve_maps`` is
**Convolve Maps**. It convolves every map to the resolution of the line with the longest wavelength, and puts it
on the grid of that line. Both take the loaded maps of **Load Maps** in ``imported_lines``.

.. literalinclude:: ../_snippets/convolution_preview.py
   :language: python

.. literalinclude:: ../_snippets/convolution_preview.out.txt
   :language: text
   :caption: Output

.. literalinclude:: ../_snippets/convolve_maps.py
   :language: python

.. literalinclude:: ../_snippets/convolve_maps.out.txt
   :language: text
   :caption: Output

``run_map`` is **Run Map**. It fits a diagram at every pixel of the convolved maps. ``min_lines`` is the smallest
number of detections that a pixel needs. Without it, a pixel needs 3 lines for a 1T fit and 5 lines for a 2T fit.
For a 2T fit, it cannot be less than 5. ``map_statistics`` gives the text of the **Show Statistics** window.

.. literalinclude:: ../_snippets/run_map.py
   :language: python

.. literalinclude:: ../_snippets/run_map.out.txt
   :language: text
   :caption: Output

``fit_map_pixel`` fits one pixel again from the line maps of the result, as a click on a pixel does. It uses the
settings of the map, so you give only the result and the pixel. The fit has a
status: ``STATUS_OK``, ``STATUS_NO_DATA``, ``STATUS_TOO_FEW_LINES``, or ``STATUS_FIT_FAILED``.

.. literalinclude:: ../_snippets/fit_map_pixel.py
   :language: python

.. literalinclude:: ../_snippets/fit_map_pixel.out.txt
   :language: text
   :caption: Output

``fit_summed_spectrum`` gives the fit of the summed spectrum that **Run Map** shows.

.. literalinclude:: ../_snippets/rotmap_summed.py
   :language: python

.. literalinclude:: ../_snippets/rotmap_summed.out.txt
   :language: text
   :caption: Output

``region_masks`` limits the sum to the pixels of a region, as **Import Region** does. It takes one mask for each
cube:

.. literalinclude:: ../_snippets/rotmap_region.py
   :language: python

.. literalinclude:: ../_snippets/rotmap_region.out.txt
   :language: text
   :caption: Output

``save_rotational_diagram_map_fits`` writes the maps of the fit to a FITS file, and ``save_line_maps`` is **Save
Maps**, with the FITS and PNG files:

.. literalinclude:: ../_snippets/save_rotmap.py
   :language: python

**Load Maps**

A line can also come from a map that you made before, for example the file from **Export as FITS** of a Gaussian
map. ``load_line_map`` is **Load Maps**. ``convolve_maps`` adds these lines to the lines of the cubes, as the window
does. With no cube line, give ``None`` as its first argument:

.. literalinclude:: ../_snippets/load_line_map.py
   :language: python

Next Steps
==========

- :doc:`multi_gaussian_fit`: the line fit that **Calculate Fluxes** uses
- :doc:`exporting_data`: other ways to export
