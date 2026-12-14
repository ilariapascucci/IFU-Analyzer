==================
Multi-Gaussian Fit
==================

Fit many spectral lines of one species at the same time, in the spectrum that you see. This page also tells
you how to load the lines. The :doc:`flux_map` uses the same lines.

These tools fit **emission** lines. They use the spectral resolution of the instrument, so they work only on
MIRI and NIRSpec data.

Loading Lines
=============

Fetch HITRAN
------------

1. In the **Lines & Fit** group, type **λ min** and **λ max** (in µm). The boxes fill from the cube when you
   load it
2. Click **Fetch HITRAN**
3. Select a molecule
4. The application asks if you know the isotopologue number. Click **Yes** and type the number, or click
   **No** to search all isotopologues
5. For many molecules, the application asks if you want to filter by transition
6. A table of the lines opens. Check the lines that you want, then click **OK**. The spectrum shows only the
   checked lines

.. note::

   A new fetch or import removes the earlier fit, the plotted lines, and the contaminating lines. Load the
   contaminating lines after you load the lines.

Seven molecules come with the application for 1 to 30 µm, so they work without an internet connection. The
application includes only these isotopologues:

======== ================
Molecule Isotopologues
======== ================
H2O      1, 2
CO2      1, 2
CO       1, 2, 3
OH       1
HCN      1, 2
C2H2     1, 2
H2       1, 2
======== ================

For a different molecule, isotopologue, or wavelength range, the application downloads the lines from HITRAN,
so it needs an internet connection. It saves each download in the folder ``.ifu-analyzer`` in your home
folder and uses it again. If you delete that folder, the application downloads the lines again when it needs
them. If you search all isotopologues and some of them cannot be downloaded, a message gives their numbers.

You can filter by transition for these 52 molecules:

CO, H2, OH, H2O, HCN, C2H2, CO2, CS, OCS, SO2, C2H6, C4H2, HC3N, CH4, NH3, CH3, H3⁺, HF, HCl, HBr, HI, N2,
NO⁺, NO, ClO, O2, SO, O3, N2O, NO2, HNO3, H2CO, HOCl, H2O2, H2S, HO2, COF2, COCl2, CS2, PH3, SO3, GeH4,
HCOOH, C2H4, CH3OH, CH3Cl, CH3Br, CH3CN, CH3F, CH3I, COFCl, ClNO2.

Import Lines
------------

To use your own lines, or when you cannot connect to HITRAN, click **Import Lines**. It reads:

- A CSV file with the columns ``wavelength`` (µm) and ``species``
- A HITRAN-format ``.par`` file
- An LST catalog ``.lst`` file

The application keeps only the lines between **λ min** and **λ max**. These lines must be of one species. A
CSV file with more than one species in the range is not accepted. For a ``.par`` or ``.lst`` file with more
than one species, the application asks you to select one. Unzip a HITEMP file before you load it.

The Lines on the Spectrum
-------------------------

Put the cursor on a line to see its species, wavelength, transition, and Einstein coefficient. Click **Show
Lines** to open the table of all loaded lines, with detections and contaminating lines together. The table
has the **Detection Only** and **Contaminating Only** filters. Check or clear rows to change the plotted
lines. Click a column header to sort by that column.

Contaminating Lines
===================

A contaminating line is a line of a different species that is near your lines. If you mark it, the fit gives
it its own Gaussian. Then its flux does not change the measurement of your line. This step is optional. The
**Multi-Gauss** and **Flux Map** tools both use these lines. You can use both of these methods together.

**From a CSV file:** Click **Contam. Lines** and load a CSV file with the columns ``wavelength`` and
``species``.

**On the spectrum:**

1. Click **Mark Contaminant**, then click the feature on the spectrum. No HITRAN match is necessary. The line
   has the species "N/A"
2. The button stays on, so you can mark more lines. Click it again to stop
3. To remove a mark, clear it in **Show Lines** or click its marker on the spectrum

After you load or mark a contaminating line, run the fit again.

Running the Fit
===============

1. If necessary, fit a continuum: **Continuum Fit**, **Integrated Spectrum**, **Automatic Continuum**, **Fit
   Continuum**. If the tab has no fitted continuum, **Multi-Gauss** computes an automatic one at each run,
   with the default settings and the masks of the tab
2. Click **Multi-Gauss**

The application draws a Gaussian for each plotted line and opens a results window. If you run the fit again
with the same lines, contaminating lines, tab, spectrum, and continuum, the application offers the previous
results.

**Save Fit** and **Save Parameters** in the results window write the fit to text files. **Load Fits**, in the
**Lines & Fit** group, shows a saved fit again. It does not fit again. The rules of
:doc:`gaussian_fitting_1d` for saved files apply.

The baseline column of this file is the continuum that was subtracted before the fit. The fit also has a local
line (an offset and a slope) in each group of lines, so the fit column can be lower than the baseline column.
The plot draws the baseline that the fit used: the continuum plus the local line.

.. figure:: ../_static/multigaussian_contam_lines.png
   :alt: 74 fitted CO v=1→0 Gaussians on a NIRSpec spectrum, with eight H2 contaminants in grey
   :width: 100%

   74 CO v=1→0 lines (4.40 to 5.00 µm) fitted at the same time on a NIRSpec G395H spectrum. The grey curves
   are H2 lines from the contaminating line file. Each one has its own Gaussian. Without it, the tallest one,
   near 4.69 µm, would change the amplitudes of the CO lines next to it.

How the Fit Works
=================

**Line groups.** The application does not fit each line alone. It puts lines into groups. Each line has a
window of 7 instrumental σ on each side. Two lines are in one group if their windows overlap **and** the
spectrum between them stays above 3 times the noise. All lines of a group are fitted at the same time, with
one shared linear baseline on top of the continuum.

This is important because two close lines share flux where they overlap. A fit of one line alone takes all of
that flux, and a fit of the other line takes it again. A fit of both lines together divides it between them.

A line just outside a group can have a tail in the data of the group. The application includes that line in
the fit of the group, but does not count its flux there. Its own group counts it.

**Limits of each line.** The start width of a line is the instrumental width. The fit can change these values
inside limits:

- **Center**: within 1 instrumental σ of the catalog wavelength
- **Sigma**: from 0.5 to 2 times the instrumental σ
- **Amplitude**: from 0 to 1.1 times the local height of the data near the line

**Contaminating lines** get their own Gaussian. The plot draws them in grey. Their flux is not in the total of
your lines.

Reading the Results
===================

The results window has one block for each line, in order of wavelength. A line of your species is ``Line N``.
A contaminating line is ``Contam N``. Each type has its own numbers. Lines that could not be fitted are in a
list at the top.

A ``Line N`` block has two groups of numbers:

- **From the catalog** (not measured): ``Line λ``, ``Transition``, ``A coeff``, and ``E_upper``. Use them to
  check that the fit found the correct line
- **From the fit**: ``Center``, ``Amplitude``, ``Sigma``, ``FWHM``, ``Integrated Area``, and ``R²``. The units
  follow the rules of :doc:`gaussian_fitting_1d`. ``Integrated Area`` is in erg/s/cm² when the header allows
  the conversion

A flag after the area, such as ``[FLAG: error exceeds area]``, tells you not to trust the error of that line.

An **OVERALL** block follows the lines. This example is from the run with 74 CO lines:

.. code-block:: text

    OVERALL:
      Total lines fitted:    74
      Total Integrated Flux: 3.4304e-14 ± 5.5811e-16 erg s⁻¹ cm⁻²
      Mean R²:               0.9775
      Lines with R² >= 0.5:  74/74
      Total Contaminant Flux: 2.4270e-15 erg s⁻¹ cm⁻²

``Total Contaminant Flux`` shows only when the fit has contaminating lines. It is not part of ``Total
Integrated Flux``.

This is how the blocks look together:

.. code-block:: text

    FITTED LINES (target and contaminant, by wavelength):
    ======================================================================
    Line 2: CO
      ...
      ────────────────────────────────────────────────────────────
    Contam 1: H2 (not one of the 74 target lines; shown in grey on the plot)
      Center (λ):            4.409965 µm
      Amplitude:             1.4702e-03 Jy
      Integrated Area:       2.8627e-16 ± 1.1648e-16 erg s⁻¹ cm⁻²
      ────────────────────────────────────────────────────────────
    Line 3: CO
      ...

Using the API
=============

``fit_multi_gaussian`` is the **Multi-Gauss** button. It gets the lines of one molecule from HITRAN, fits them
in groups as described above, and gives each contaminating line its own Gaussian. The code on this page comes
from the notebook ``notebooks/api_tutorial.ipynb``. The page :doc:`api_tutorial` explains the first lines that
every example needs. This example fits the CO v=1→0 lines of the NIRSpec cube of HH30, with the H2 lines of
``H2_ContaminatingLines.csv`` as contaminating lines:

.. literalinclude:: ../_snippets/fit_multi_gaussian.py
   :language: python

.. literalinclude:: ../_snippets/fit_multi_gaussian.out.txt
   :language: text
   :caption: Output

- ``v_upper`` and ``v_lower`` are the transition filter of the HITRAN dialog. For a molecule such as H2O,
  filter with ``fetch_hitran_lines(..., transition=...)`` and give the result as ``lines``
- ``contam_catalog`` is optional. As in the window, only the lines in the range or close to it are used
- ``save_path`` and ``parameters_path`` write the same files as **Save Fit** and **Save Parameters**
- ``excluded_wavelengths`` (µm) leaves lines out of the fit, as a click on a plotted line does before
  **Multi-Gauss**

``plot`` draws the fit on the spectrum. ``fit_report`` gives the text of the results window. ``load_fit``
reads a saved fit:

.. literalinclude:: ../_snippets/multi_gaussian_plot.py
   :language: python

.. literalinclude:: ../_snippets/multi_gaussian_report.py
   :language: python

.. literalinclude:: ../_snippets/multi_gaussian_report.out.txt
   :language: text
   :caption: Output

.. literalinclude:: ../_snippets/multi_gaussian_load.py
   :language: python

**Lines from your own file**

``import_lines`` is **Import Lines**. Give its result as ``lines`` in place of a molecule name. The lines
must be of one species. With ``lines``, you must also give ``wavelength_min`` and ``wavelength_max`` (µm), the
**λ min** and **λ max** boxes of the window.

.. literalinclude:: ../_snippets/import_lines.py
   :language: python

Next Steps
==========

- :doc:`flux_map`: fit the lines at every pixel
- :doc:`exporting_data`: save spectra and fit results
