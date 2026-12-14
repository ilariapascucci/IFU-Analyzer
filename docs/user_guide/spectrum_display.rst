=================
Spectrum Display
=================

This page tells you how to normalize and Doppler shift the Full, Left Region, and Right Region spectra, and
how to hide lines on the spectrum plot. The controls are in the row above the plot (see
:doc:`gui_overview`). This row always shows, on all tabs.

Normalization
=============

This is the spectrum of a Left Region tab, without normalization:

.. image:: /_static/left_spec.png
   :alt: The Left tab's spectrum, unnormalized

**Normalize**

**Normalize** is one switch for all spectra. When it is on, the application divides every spectrum (Full,
Left, Right) by the **peak of the Full spectrum**. A normalized spectrum has no unit, so the y-axis says
"Normalized flux":

- On the Full tab, the peak of the spectrum becomes 1
- On Left and Right, the values are relative to the peak of the Full spectrum. They show how much of the
  total peak comes from the region

This is the Full tab with **Show Left** and **Normalize** on. The peak of the total spectrum is 1.0. The peak
of the Left spectrum is lower, because the region gives only a part of the total peak at that wavelength:

.. image:: /_static/left_spec_superimposed.png
   :alt: Full spectrum and Left region overlaid, both normalized relative to Full's peak

**Self-Normalize Left / Self-Normalize Right**

These switches work with **Normalize** on or off. Each switch divides the spectrum of its side by **its own
peak**, also when **Normalize** is on. Use them to study the line shape of a region, independent of its part
in the total spectrum.

This is the same Left tab with **Self-Normalize Left** on. Now the peak of the Left spectrum is 1.0:

.. image:: /_static/left_spec_normalized.png
   :alt: The Left tab's spectrum self-normalized to its own peak

Doppler Shifting
=================

You can Doppler shift each tab (Full, Left Region, Right Region) independently. A shift of the Left tab does
not change the Full tab or the Right tab.

1. Select the tab that you want to shift. For Left or Right, that side must have a region
2. Click **Preview Shift** and type a systemic velocity in km/s. The application draws the preview in orange
   on the spectrum of the tab. The data does not change yet
3. Click **Apply Shift** and confirm, to apply the shift. To cancel the preview, click **Preview Shift** again
4. To remove an applied shift, make sure that no preview is open. Then click **Apply Shift**. The tab goes
   back to its original wavelengths

A button stays pressed while its state is active for the tab that you see.

This is a preview of 500 km/s on the Full tab. The orange line is the preview, over the total spectrum
without a shift:

.. image:: /_static/shift_preview.png
   :alt: Total Spectrum with an orange 500 km/s Doppler shift preview overlaid

The application multiplies the wavelengths: :math:`\lambda_\mathrm{new} = \lambda / (1 + v/c)`. A new shift
adds to the shift that the tab already has. It does not start again from the original wavelengths.

After you click **Apply Shift**, the application draws the spectrum of the tab at the new wavelengths. The
legend shows the total shift of the tab, for example **Shifted Spectrum (+500.0 km/s)** for the Full tab and
**Left (shifted +500.0 km/s)** for a region:

.. image:: /_static/shifted_spectrum.png
   :alt: The Full spectrum redrawn at its shifted wavelength after Apply Shift

.. note::

   A shift moves the wavelengths of the tab. The fits, the continuum, the Gaussian maps, and **Save
   Spectrum** on that tab use the new wavelengths. A shift of the **Full** tab also moves the wavelength axis
   of the cube. Thus the slice wavelength boxes, **Flux Map**, and the pixel-by-pixel continuum use it too. A
   shift of the Left or Right tab changes nothing outside that tab.

.. warning::

   When you apply or remove a shift, the application clears some results of that spectrum, because they use
   the old wavelengths. It clears the Gaussian fits, the Fit and Noise markers, and the Gaussian map. Set the markers again on the
   shifted spectrum. The line markers (HITRAN, imported, and contaminating lines) do not move.

**Shift in Saved Files**

The files of **Save Spectrum**, **Save Fit**, and **Save Parameters** record the shift. When you open a file
of **Save Spectrum** or **Save Fit** with **Load Spectrum**, the application reads the shift back:

- The legend shows the shift
- A new shift adds to it
- **Apply Shift** with no preview goes back to the wavelengths without a shift

Legend Labels
=============

The legend says what was done to a spectrum. A spectrum with its continuum subtracted has this in its label,
for example **Total Spectrum (continuum subtracted)**. A shifted and subtracted spectrum shows both, for
example **Shifted Spectrum (+500.0 km/s, continuum subtracted)**.

Show and Hide Lines
===================

The **Show** button opens a menu of groups. Clear the check mark of a group to hide its lines and their legend
entries. Nothing is removed. Set the check mark again to see the lines.

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Group
     - What it has
   * - **Continuum**
     - The fitted continuum, the gray masked ranges, and the custom continuum points
   * - **Zero line**
     - The line at zero of a spectrum with its continuum subtracted
   * - **Slice markers**
     - The wavelengths of the Left and Right slices
   * - **Fit markers**
     - The **Fit Left**, **Peak**, and **Fit Right** markers
   * - **Noise region**
     - The two noise markers
   * - **Gaussian fits**
     - The fit curves, the baseline, the integrated area, and the box with the center, FWHM, and R² of a
       single fit
   * - **Contaminants**
     - The markers and the fits of the contaminating lines
   * - **Shift preview**
     - The orange preview of a Doppler shift

The spectrum and the other line markers always show. A hidden group shows again when you add something to
it, for example when you place a **Fit Left** marker.

**Legend box**, at the end of the menu, hides only the box of the legend. The lines stay. Each window keeps its
own **Show** settings. The pixel-fit window of a Gaussian map and the fit windows of the rotational diagram
have a **Legend** check box in the toolbar row of the plot.

Saving a Spectrum
=================

1. Select the tab (**Full**, **Left Region**, or **Right Region**)
2. Click **Save Spectrum** above the spectrum plot
3. Type a file name

The file starts with header lines about the source file, the tab, the pixels of the sum, the units, the
wavelength shift, and the continuum. Then the columns follow, separated by tabs:

.. code-block:: text

   # IFU Analyzer spectrum file, format 1
   # Source file: jw01282-c1024_t029_miri_ch1-long_s3d.fits
   # Instrument: MIRI
   # Spectrum tab: full
   # Spaxels: sum over all 33 x 39 spaxels
   # Wavelength unit: um
   # Wavelength medium: vacuum
   # Wavelength shift: 0 km/s
   # Wavelength shift factor: 1
   # Flux unit: Jy
   # Continuum: none
   # Plotted: same as Original (no subtraction, no normalization)
   # Columns: wavelength, original, continuum, subtracted, plotted
   6.5304002098e+00    -4.228760e-03    nan    nan    -4.228760e-03
   6.5312002098e+00    -1.396657e-03    nan    nan    -1.396657e-03
   ...

- **continuum** and **subtracted** have values only if the tab has a continuum. Without one, they are ``nan``
- **plotted** is the spectrum as the plot shows it, with the subtraction and the normalization that are on. The
  ``# Plotted`` line gives the steps and the number. A normalized column has no unit
- A spectrum that you loaded with flux errors also has an error column

The ``# Continuum`` line says which continuum the file used. For an automatic continuum, it lists the settings
and the masked ranges (``mask_ranges``). For a custom continuum, a ``# Continuum points`` line also lists the
points, so you can make the same curve again. The line says ``none`` if the tab has no continuum, and
``unknown`` if the settings were not recorded.

**Load Spectrum** reads the file again (:doc:`1d_spectrum`).

Using the API
=============

The code comes from the notebook ``notebooks/api_tutorial.ipynb``, which runs on the sample data in
``docs_data/``. The page :doc:`api_tutorial` explains the first lines that every example needs. ``cube`` is the
result of the example of :doc:`loading_data`, and the files go to the folder that ``out(...)`` gives.

``save_spectrum`` is **Save Spectrum**, and ``load_spectrum`` reads the file again:

.. literalinclude:: ../_snippets/save_spectrum.py
   :language: python

A spectrum file can have a column with the flux error, and ``plot`` draws it with ``error_bars=True``. This
example uses a MIRI x1d file of V4046 Sgr, which has the errors of the pipeline:

.. literalinclude:: ../_snippets/spectrum_error.py
   :language: python

Next Steps
==========

1. :doc:`selecting_regions` tells you how Left and Right get their spectra
2. :doc:`gaussian_fitting_1d` tells you how to fit a line on the spectrum of the active tab
