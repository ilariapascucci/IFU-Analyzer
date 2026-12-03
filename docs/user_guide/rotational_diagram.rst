==================
Rotational Diagram
==================

Fit rotational excitation temperatures from a set of line fluxes (H2 or CO), using a
single-temperature (1T) or two-temperature (2T) model, with an optional grid search over
the ortho-to-para ratio (OPR) for H2.

Using the Rotational Diagram Tool
==================================

**Accessing the Tool**

1. Click the **Rotational Diagram** button in the top bar of the main window. The analyzer
   window opens. The molecule (H2 or CO) shows above the table.

The buttons of the window are in five collapsible groups:

- **Lines**: **Fetch from HITRAN** and **Import from CSV**
- **Source**: **Load Cubes**, **Clear Cubes**, **Load Maps**, and **Load Contaminating Lines**
- **Flux**: **Calculate Fluxes** and **Save Fluxes**
- **Maps**: **Calculate Maps**, **Convolve Maps**, and **Save Maps**
- **Region**: **Draw Region**, **Import Region**, **Save Region**, and **Delete Region**

**Step 1: Get Line Data**

Two ways to populate the line table:

- **Fetch from HITRAN**: set the wavelength range (μm), molecule (**H2** or **CO**) and
  isotopologue, and either check **All transitions** or specify ``v_upper``/``v_lower``,
  then click **Fetch from HITRAN**. Populates the table with every matching line's
  wavelength, A coefficient, E\ :sub:`upper` and statistical weight. The flux columns are
  left blank for you to fill in.
- **Import from CSV**: load a file with ``species``, ``wavelength`` and ``flux`` columns
  (a column with "error" in its name is optional, and so is ``upper_limit`` -- the format
  **Save Fluxes** writes), e.g. ``docs_data/lines/H2_lines_flux.csv``. Each row is matched to the nearest
  HITRAN line by wavelength to fill in A/E\ :sub:`upper`/g\ :sub:`upper` automatically, and
  its flux (and error/upper-limit, if present) populate the table directly. If every row is
  the same molecule and it isn't the one currently selected above, the **Molecule** dropdown
  switches to match.

The **Source** and **Flux** groups unlock once lines are in the table. Click **Load Cubes**
to choose the FITS cube or cubes. Then click **Calculate Fluxes** to measure the fluxes
from the cubes instead of entering them by hand. Every line covered by
the same FITS file is fit simultaneously via ``curve_fit`` (the same chunked engine as
:doc:`flux_extraction`'s **Multi-Gauss**, not a separate implementation), and the
results, including flux error, upper-limit status, and fit quality, are written straight
into the table below.

Once fluxes are in the table, **Save Fluxes** writes every checked line's species,
wavelength, flux, flux error, and upper-limit flag to a CSV -- the same format
**Import from CSV** reads. Selecting the same lines again later is then an import, not a
re-run of Calculate Fluxes. An upper limit's real flux error is saved too, not lost just
because the checkbox hides it from the table -- and re-importing checks **Upper Limit?**
again automatically instead of showing it as a plain detection.

**Step 2: Select Lines and Enter Flux Data**

.. figure:: ../_static/rotdiag_overview.png
   :alt: The Rotational Diagram Analyzer window, showing the line table and the Run Fit / Run Map buttons side by side
   :width: 100%

   The line table -- Use, HITRAN columns, flux/error columns, and the Calculate-Fluxes-only
   columns described below -- with **Run Fit** and **Run Map** at the bottom right.

The table shows every fetched/imported line, in three groups of columns:

- **Use**, **λ (μm)**, **Transition**, **A_ul (s⁻¹)**, **E_u (K)**, **g_u**: from HITRAN, not
  editable. **Use** controls whether the line is included in the fit. **Select All** and
  **Deselect All** above the table set every line at once.
- **Flux**, **Flux Error**, **Error %**, **Upper Limit?**: enter by hand, or let
  **Calculate Fluxes** fill them in. A flux and either an absolute error or a percentage
  auto-calculate from each other as you type (toggle which one drives the calculation with
  the **Error input** dropdown above the table: **Flux Error** or **Error %**). Check **Upper Limit?** instead of entering
  an error for a non-detection.
- **UL Flux (3σ)**, **Calculated?**, **Source**, **Fit R²**, **Fit**: only
  filled in by **Calculate Fluxes**:

  - **UL Flux (3σ)**: the 3σ upper-limit flux for this line, computed the same way whether
    the line is a detection or not:

    .. math::

       F_{UL} = 3 \sigma_{noise} \cdot \sigma \cdot \sqrt{2\pi}

    the same area formula every fit in this app uses (:math:`A \sigma \sqrt{2\pi}`), but
    with :math:`3 \sigma_{noise}` (three times the noise level) standing in for the
    fitted amplitude :math:`A`, and :math:`\sigma` the line's real instrumental width
  - **Calculated?**: checked if this row's flux came from **Calculate Fluxes** rather than
    manual entry
  - **Source**: which instrument and FITS file the flux was measured from
  - **Fit R²**: quality of the underlying Gaussian fit, flagged red below 0.5 (the same
    threshold used elsewhere in the app)
  - **Fit**: click to open a plot of this line's own fit (spectrum, baseline, fitted curve,
    flux, amplitude, R², FWHM), the same style as **Multi-Gauss**'s display

- **Map**, **Convolved Map**: filled by **Calculate Maps** and **Convolve Maps**. Double-click
  **View** to see the map of a line (see *Creating a Rotational Diagram Map* below). These two
  columns always use the whole cube, even if you set a region.

.. figure:: ../_static/chunk_wide_rotdiag.png
   :alt: Individual line fit plot opened from the Fit column, showing spectrum, baseline, and Gaussian fit
   :width: 90%

   Clicking **Fit** for one row opens this plot -- spectrum, fitted baseline, and the
   Gaussian fit shaded to show the integrated area.

.. important::

   Detections need a flux error. A detection with no error entered is silently dropped
   from the fit rather than assigned a made-up default (you'll get a popup listing which
   lines were excluded, if any). Upper limits are the exception: they don't need an error,
   just the checkbox.

   If *any* line is marked as an upper limit, the fit automatically switches from
   ``curve_fit`` to a Bayesian censored regression that treats upper limits as one-sided
   constraints rather than dropping them. The model itself is built in PyMC, but sampled
   with `nutpie <https://github.com/pymc-devs/nutpie>`_, a faster compiled NUTS sampler --
   the results text still labels diagnostics ``[PyMC: ...]`` since PyMC is what defines the
   model either way.

**How Calculate Fluxes measures a line**

Flux error combines two terms in quadrature:

- **Statistical**: from the error-propagation formula for
  :math:`\text{area} = A \sigma \sqrt{2\pi}`, assuming amplitude and sigma are
  uncorrelated:

  .. math::

     \sigma_{area} = \sqrt{2\pi \left(\sigma^2 \sigma_A^2 + A^2 \sigma_\sigma^2\right)}

  using ``curve_fit``'s own covariance for :math:`\sigma_A` and :math:`\sigma_\sigma`.
- **Systematic**: a fixed 5% of the flux, representing flux-calibration and
  continuum-estimation uncertainty that doesn't shrink just because a particular fit was
  well-constrained.

A line is classified as an upper limit if its fitted flux doesn't clear the 3σ threshold
above. **Calculate Fluxes** auto-checks **Upper Limit?** for those lines, though you can
still override the checkbox by hand afterward.

**Step 3: Set Physical Parameters and Fit Options**

- **Emitting Radius (au)**: optional. With a radius, N\ :sub:`u` is a column density. Without
  it, N\ :sub:`u` is a total molecule count.
- **Distance (pc)**: required.
- Both fields start empty. A blank radius means "not provided". A blank distance, or a value
  that is not a number, stops **Run Fit** and shows a message.
- **Fit**: **1T** or **2T**
- **Fit OPR**: grid-search the ortho-to-para ratio to minimize χ² instead of assuming the
  fixed equilibrium value **OPR = 3**. Only affects H2 S-branch lines. Click **▸ Advanced**
  to override the search grid (default: OPR from 0.1 to 3.0 in 400 steps).

**Step 4: Run Fit → Results**

Click **Run Fit**. The results window shows both text and a plot:

- **Detections**: black points with error bars
- **Upper limits**: red downward-pointing arrows (no error bar, since the constraint is
  one-sided)
- **1T mode**: a single dashed line through the points
- **2T mode**: dotted **Warm**/**Hot** lines for each component, plus a solid red
  **2-component model** line for their sum
- Y-axis is log\ :sub:`10`\ (N\ :sub:`u` / g\ :sub:`u`), not natural log, despite the fit
  internally working in ln space

If **Fit OPR** was checked, the text results also report the best-fit OPR and its 1σ range.

When any line is an upper limit, the censored (PyMC) fit also reports its own convergence
diagnostics: ``divergence(s)`` (ideally 0) and ``max r_hat`` (should be at most 1.01), so a
fit that struggled to sample doesn't look identical to one that converged cleanly.

**Run Map**, next to **Run Fit**, repeats this exact fit at every pixel of the loaded cube
instead of once on the whole-cube summed spectrum -- see *Creating a Rotational Diagram Map*
below.

**Restrict the fit to a region (optional)**

By default, **Calculate Fluxes** and **Run Fit** use the whole cube. To use only part of
the field:

- **Draw Region**: draw a region on the flux map of one line. It needs **Calculate Maps**
  first, because the region is drawn on a map
- **Import Region**: load a region that you saved with **Save Region** in the main window or
  in the 2D viewer. The region is applied to each cube through that cube's own WCS, so one
  region works for cubes with different pixel scales
- **Save Region**: save the region as a text file, to use it again
- **Delete Region**: go back to the whole cube

**Calculate Maps**, **Convolve Maps**, and **Run Map** always use the whole cube.

Worked Examples
================

The dataset here is the standard H2 v=0→0 S(1)–S(7) pure-rotational line set (5.5–17 µm),
imported from ``data/H2_lines.csv``.

.. figure:: ../_static/1TFit.png
   :alt: 1T rotational diagram fit on seven H2 lines, showing poor agreement at high E_u
   :width: 100%

   1T fit on all 7 lines: T = 536.6 ± 4.8 K. The single line can't track the curvature,
   since the highest-E\ :sub:`u` points sit well below it, which is exactly the signature
   that motivates using 2T here instead.

.. figure:: ../_static/2TFit.png
   :alt: 2T rotational diagram fit with OPR fixed at 3, seven H2 lines
   :width: 100%

   2T fit (OPR fixed at 3) on the *same* 7 lines: Warm (T = 273.3 ± 9.6 K) and Hot
   (T = 863.2 ± 34.1 K) components, tracking the curvature the 1T fit missed.

.. figure:: ../_static/2TOPRFit.png
   :alt: 2T rotational diagram fit with OPR fitted, five highest lines, larger error bars
   :width: 100%

   2T fit with **Fit OPR** enabled, on the 5 highest-E\ :sub:`u` lines only and larger
   flux errors, a messier, more realistic case. The OPR search converged to 1.859 ± 1.072;
   with only 5 points feeding a 4-parameter 2T model plus OPR, T1's own uncertainty balloons
   (202.9 ± 937.3 K) even though the fit still runs.

.. figure:: ../_static/1TULFit.png
   :alt: 1T rotational diagram fit with two upper limits, shown as red downward arrows
   :width: 100%

   1T fit on ``data/H2_lines_noflux.csv`` (flux and flux error left blank for every line;
   each is instead measured via **Calculate Fluxes**): 6 lines measured, 4 clearing the 3σ
   threshold as detections and 2 falling below it, auto-marked as upper limits (red arrows).
   T = 394.6 ± 8.4 K. The results text reports ``[PyMC: 0 divergence(s), max r_hat = 1.010]``
   since marking any line as an upper limit switches this to the censored PyMC fit
   automatically.

.. figure:: ../_static/2TULFit.png
   :alt: 2T rotational diagram fit with upper limits, shown as red downward arrows
   :width: 100%

   2T fit on the same dataset: Warm (T = 340.4 ± 17.3 K) and Hot
   (T = 1009.7 ± 153.8 K) components, again via the censored PyMC fit
   (``max r_hat = 1.010``).

Creating a Rotational Diagram Map
===================================

**Run Map** repeats the same fit at every spaxel instead of once on the whole-cube summed
spectrum. It uses the same line selection (Use), and physical parameters (R, distance, 1T/2T,
Fit OPR) as **Run Fit** -- the only difference is that the fit runs independently at every
pixel. The flux of each line at each pixel comes from a flux map, so **Run Map** needs these
steps in order:

1. Click **Load Cubes** and choose the cubes. To add a flux map that you made in another tool,
   click **Load Maps**.
2. Check the lines to use (**Use** column). A 1T map needs at least 3 lines. A 2T map needs
   at least 5 lines.
3. Click **Calculate Maps**. The application asks for the detection threshold (3σ is the
   default; any number of 0 or more is allowed). It fits each checked line at every pixel and
   makes one flux map for each line. A line fitted below the threshold is an upper limit and
   stays NaN in the maps. Double-click **View** in the **Map** column to see a map.
4. Click **Convolve Maps**. It puts all maps on one grid at the coarsest resolution among them
   and shows its plan first. It needs two or more lines. Double-click **View** in the
   **Convolved Map** column to see a map.
5. Click **Run Map**. It is available after steps 3 and 4. The results window shows the
   temperature map, and a click on a pixel refits the diagram of that pixel.
6. Click **Save Maps** to save the maps in a ZIP file (FITS and PNG files).

The tooltip of a button that is not available says what is missing.

.. figure:: ../_static/rotdiag_overview.png
   :alt: The Rotational Diagram Analyzer window, showing the line table and the Run Fit / Run Map buttons side by side
   :width: 100%

   **Run Fit** and **Run Map** sit side by side at the bottom right, sharing the same line
   table, flux data, and physical parameters above them.

**Per-pixel detection gating**

At each pixel, only lines whose flux clears the detection threshold (3σ by default) *at that
specific pixel* count as detections; a pixel needs at least the configured minimum number of detected lines (3 by
default) before a fit is attempted there. Every pixel ends up in exactly one status:

- **Fitted** -- enough lines detected, and the fit converged
- **No data** -- no valid spectrum at this pixel (e.g. outside the cube's footprint)
- **Too few lines** -- some lines detected, but fewer than the minimum required
- **Fit failed** -- enough lines were detected, but the fit itself didn't converge

Worked example, the H2 S(1)-S(7) line set (``data/H2_lines_rotdiagmap.csv``) fit at every
pixel of a 55×53 NIRSpec cube (2,915 spaxels total). The whole-cube summed-spectrum fit
(the same number **Run Fit** would give) is T = 1721.8 ± 70.1 K, Ncol = 3.57e+18 ± 6.99e+17
cm⁻² -- one number averaging over everything the per-pixel map below resolves spatially:

.. list-table::
   :header-rows: 1

   * - Pixel status
     - Count
   * - Fitted (of which pinned at the temperature ceiling: 104)
     - 630 (21.6%)
   * - Not fitted -- no data
     - 1,479
   * - Not fitted -- too few lines (< 3 detections)
     - 806
   * - Not fitted -- fit failed
     - 0

.. figure:: ../_static/rotdiagmap_temp.png
   :alt: Per-pixel temperature map, most pixels between 1000-2500 K
   :width: 100%

   Temperature map. Median 1892.4 K across fitted pixels (std 587.1 K, range
   629.8-3000 K) -- values that would exceed the temperature ceiling are pinned at that
   ceiling rather than left unbounded. The fit now allows temperatures up to 10000 K, so
   a new run can show higher values than this older example.

.. figure:: ../_static/rotdiagmap_colden_log.png
   :alt: Per-pixel column density map, log scale
   :width: 100%

   Column density (N\ :sub:`u`) map, log scale. Median 2.054e+15 cm⁻² (range
   8.196e+13-3.803e+17 cm⁻²).

.. figure:: ../_static/rotdiagmap_temperr_log.png
   :alt: Per-pixel temperature uncertainty map
   :width: 100%

   Temperature uncertainty (dT), log scale.

.. figure:: ../_static/rotdiagmap_coldenerr_log.png
   :alt: Per-pixel column density uncertainty map
   :width: 100%

   Column density uncertainty (dN\ :sub:`u`), log scale.

.. figure:: ../_static/rotdiagmap_lines.png
   :alt: Per-pixel count of lines used in the fit
   :width: 100%

   Lines used per fitted pixel. Median 5.0 (range 3-6) -- the diamond-shaped footprint
   reflects this NIRSpec cube's rotated field of view, not a bug in the fit.

.. figure:: ../_static/rotdiagmap_success.png
   :alt: Fit mask, white where a pixel was fitted, black where it wasn't
   :width: 100%

   Fit mask: white = fitted, black = not fitted (no data or too few lines).

**Inspecting a single pixel**

Clicking a pixel on any of the maps above re-fits just that pixel from the per-line flux
maps already built during **Run Map** -- cheap, since it reuses that cached data instead of
redoing any line fitting -- and opens the same style of results plot **Run Fit** shows for
the whole cube.

.. figure:: ../_static/rotdiagmap_pixel.png
   :alt: Rotational diagram fit for a single pixel, 6 detected lines
   :width: 100%

   Pixel (21, 21): T = 1571.5 ± 53.5 K, Ncol = 1.10e+17 ± 1.99e+16 cm⁻², 6 lines used --
   an individual pixel's fit, same style as the whole-cube **Run Fit** plot above.

Using the API
==============

Every step of the rotational diagram window has a function with the name of its button. The code on this
page comes from the notebook ``notebooks/api_tutorial.ipynb``, which runs on the sample data in
``docs_data/``. The page :doc:`api_tutorial` explains the first lines that every example needs. The
examples of one section continue the examples above them, so a name like ``lines`` or ``pairs`` is the
result of an earlier example.

**Run Fit, from line fluxes**

``load_line_fluxes`` is **Import from CSV**: it reads a CSV file of lines and fluxes, and adds the
HITRAN constants of each line. ``run_fit`` is **Run Fit**. The distance (``dist_pc``) is required, and the
radius (``r_au``) is optional: without it, N is a total number of molecules and not a column density.
``opr=3.0`` is a fixed ortho-para ratio. ``fit_opr=True`` is the **Fit OPR** box, and ``opr_grid`` is its
Advanced boxes. The default grid goes from 0.1 to 3.0 in 400 steps, the same as the window.
``fit2t=True`` is the **2T** fit.

.. literalinclude:: ../_snippets/run_fit.py
   :language: python

.. literalinclude:: ../_snippets/run_fit.out.txt
   :language: text
   :caption: Output

A line that is an upper limit is fitted as one, with the Bayesian censored regression, as in the window.

``diagram_report`` gives the text of the Rotational Diagram Results window:

.. literalinclude:: ../_snippets/diagram_report.py
   :language: python

.. literalinclude:: ../_snippets/diagram_report.out.txt
   :language: text
   :caption: Output

``save_line_fluxes`` is **Save Fluxes**, and ``save_rotational_fit`` is **Save Fit** of the results window:

.. literalinclude:: ../_snippets/save_diagram.py
   :language: python

``rotational_diagram`` is the function below ``run_fit``. It takes the numbers of the lines in dicts, and
it gives the same fit:

.. literalinclude:: ../_snippets/rotational_diagram.py
   :language: python

.. literalinclude:: ../_snippets/rotational_diagram.out.txt
   :language: text
   :caption: Output

.. important::

   A 2T fit has 4 free parameters, so you need meaningfully more than 4 lines for the fit
   (and its uncertainties) to mean anything. Passing ``fit2t=True`` (``fit2T=True`` in
   ``rotational_diagram``) with too few points doesn't raise an error; it just returns a bad fit.

**Calculate Fluxes, from the cubes**

``calculate_fluxes`` is **Calculate Fluxes**. It takes the cubes and the lines, and gives the flux of each
line from the summed spectrum of the cube that covers it. The lines of one cube are fitted together, and a
line below the detection threshold is an upper limit. ``run_fit`` then fits the diagram to these fluxes.
This example uses the CO lines of the NIRSpec cube, with the H2 lines as contaminating lines
(``load_contaminating_lines`` is **Load Contaminating Lines**):

.. literalinclude:: ../_snippets/calculate_fluxes.py
   :language: python

``fit_summed_spectrum`` is **Calculate Fluxes** followed by **Run Fit** in one call. It takes
(cube, line) pairs. ``region_masks`` limits the sum to the pixels of a region, as **Import Region** does:

.. literalinclude:: ../_snippets/fit_summed_spectrum.py
   :language: python

.. literalinclude:: ../_snippets/fit_summed_spectrum.out.txt
   :language: text
   :caption: Output

**Run Map, step by step**

This example does the buttons of the window one after the other for the seven H2 lines S(1) to S(7) of
HH30. The lines are in seven MIRI cubes, so the cubes have different pixel scales. The example takes several
minutes. ``load_line_fluxes`` reads ``H2_lines.csv``, and each line gets the cube that covers it:

.. literalinclude:: ../_snippets/rotmap_lines.py
   :language: python

.. literalinclude:: ../_snippets/rotmap_lines.out.txt
   :language: text
   :caption: Output

**Calculate Fluxes** and **Run Fit** give one diagram for the summed spectrum of each cube:

.. literalinclude:: ../_snippets/rotmap_fluxes.py
   :language: python

.. literalinclude:: ../_snippets/rotmap_fluxes.out.txt
   :language: text
   :caption: Output

``calculate_maps`` is **Calculate Maps**. It fits each line at every pixel of its own cube, at the
resolution of that cube. ``n_sigma`` is the detection threshold (3.0 by default). A line fitted below it is an
upper limit and stays NaN in the map. ``plot`` draws the flux map of a line.

.. literalinclude:: ../_snippets/calculate_maps.py
   :language: python

``convolution_preview`` gives the table that the window shows before **Convolve Maps**, and
``convolve_maps`` is **Convolve Maps**. It convolves every map to the resolution of the line with the longest
wavelength and puts it on the grid of that line.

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

``run_map`` is **Run Map**. It fits a diagram at every pixel of the convolved maps. ``min_lines`` is the
fewest detections that a pixel needs. Without it, a pixel needs 3 lines for a 1T fit and 5 lines for a 2T fit,
as in the window. ``map_statistics`` gives the text of the **Show Statistics** window.

.. literalinclude:: ../_snippets/run_map.py
   :language: python

.. literalinclude:: ../_snippets/run_map.out.txt
   :language: text
   :caption: Output

``fit_map_pixel`` fits one pixel again from the line maps that the result keeps, as a click on a pixel of the
map does. The fit of a pixel has a status: ``STATUS_OK``, ``STATUS_NO_DATA``, ``STATUS_TOO_FEW_LINES`` or
``STATUS_FIT_FAILED``.

.. literalinclude:: ../_snippets/fit_map_pixel.py
   :language: python

.. literalinclude:: ../_snippets/fit_map_pixel.out.txt
   :language: text
   :caption: Output

``create_rotational_diagram_map`` does **Calculate Maps**, **Convolve Maps** and **Run Map** in one call, and
gives the same maps. ``fit_summed_spectrum`` gives the fit of the summed spectrum that **Run Map** shows.

.. literalinclude:: ../_snippets/rotmap_one_call.py
   :language: python

.. literalinclude:: ../_snippets/rotmap_one_call.out.txt
   :language: text
   :caption: Output

``save_rotational_diagram_map_fits`` writes the maps of the fit to a FITS file, and ``save_line_maps`` is
**Save Maps**:

.. literalinclude:: ../_snippets/save_rotmap.py
   :language: python

**Load Maps**

A line can also come from a map that you made before, for example the Export file of a Gaussian map.
``load_line_map`` is **Load Maps**, and the functions above use the loaded lines together with the lines of
the cubes:

.. literalinclude:: ../_snippets/load_line_map.py
   :language: python

Next Steps
==========

- :doc:`flux_extraction`: a different molecule's line fluxes, fit the same way
- :doc:`gaussian_fitting_cube`: the per-pixel Gaussian fitting **Calculate Fluxes** shares
  its algorithm with
- :doc:`exporting_data`: other export paths
