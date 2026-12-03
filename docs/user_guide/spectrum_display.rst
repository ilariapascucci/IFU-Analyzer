=================
Spectrum Display
=================

Controls for how the spectrum panel normalizes and Doppler-shifts the Full,
Left Region, and Right Region spectra. These sit in the always-visible control
row above the spectrum plot (see :doc:`gui_overview`), and apply regardless
of which tab is active.

Normalization
=============

A Left Region tab's spectrum, unnormalized:

.. image:: /_static/left_spec.png
   :alt: The Left tab's spectrum, unnormalized

**Normalize**

A single global toggle. When on, every displayed spectrum (Full, Left,
Right) is divided by the **Full spectrum's own peak** value:

- On the Full tab, this normalizes the spectrum to itself (peak = 1).
- On Left/Right, values are shown *relative to Full's peak*, letting you
  see how much of the total spectrum's peak a selected region actually
  contributes.

Full tab, with **Show Left** overlaid and **Normalize** on. Total Spectrum
peaks at 1.0, while Left peaks lower, showing it accounts for less than the
full peak at that wavelength:

.. image:: /_static/left_spec_superimposed.png
   :alt: Full spectrum and Left region overlaid, both normalized relative to Full's peak

**Self-Normalize Left / Self-Normalize Right**

Per-side toggles that work with **Normalize** on or off. Each one scales that side
to **its own peak**, also when Normalize is on, which is useful for studying a region's
own line shape independent of how much it contributes to the total spectrum.

The same Left tab with **Self-Normalize Left** on instead. Now Left's own
peak reaches 1.0:

.. image:: /_static/left_spec_normalized.png
   :alt: The Left tab's spectrum self-normalized to its own peak

Doppler Shifting
=================

Each of the Full / Left Region / Right Region tabs can be Doppler-shifted
independently: shifting Left never touches Full or Right.

1. Select the tab you want to shift (Full, Left Region, or Right Region). For
   Left/Right, that side must already have a region selected.
2. Click **Preview Shift** and enter a systemic velocity in km/s. This previews the
   shift as an orange overlay on that tab's spectrum, without changing the
   underlying data yet.
3. Click **Apply Shift** to commit it (after a confirmation prompt), or
   click **Preview Shift** again to discard it.
4. With no preview pending, click **Apply Shift** again at any time to reset that tab back to its
   original, unshifted wavelength.

A button stays pressed while its state is active for the tab that you are looking at.

A pending 200 km/s preview on the Full tab. The orange line is the
preview, overlaid on the unshifted Total Spectrum:

.. image:: /_static/shift_preview.png
   :alt: Total Spectrum with an orange 200 km/s Doppler shift preview overlaid

The shift is multiplicative (:math:`\lambda_{new} = \lambda / (1 + v/c)`),
composed on top of any shift already applied to that tab, so repeated
previews refine incrementally rather than starting over from the original
wavelength each time.

After clicking **Apply Shift**, the preview is gone and the tab's own trace
is redrawn at the shifted wavelength. The legend then shows **Shifted Spectrum** for the Full tab, and
**Left (Shifted)** or **Right (Shifted)** for a region:

.. image:: /_static/shifted_spectrum.png
   :alt: The Full spectrum redrawn at its shifted wavelength after Apply Shift

.. note::

   A shift moves the wavelengths of that tab. Fits, the continuum, Gaussian maps, and
   **Save Spectrum** on that tab use the shifted wavelengths. A shift of the **Full** tab also moves
   the cube's wavelength axis, so the slice wavelength boxes, **Flux Map**, and the pixel-by-pixel
   continuum use it too. A shift of the Left or Right tab changes nothing outside that tab.

.. warning::

   Applying or reverting a shift clears the Gaussian fits, the Fit and Noise markers, and the
   Gaussian map of that spectrum, because they were made on the old wavelengths. Place the markers
   again on the shifted spectrum. Line markers (HITRAN, imported, and contaminant) stay at their
   wavelengths.

Next Steps
==========

1. :doc:`selecting_regions` for how Left/Right get their own spectra in the
   first place
2. :doc:`gaussian_fitting_1d` to fit a line on the (possibly shifted or
   normalized) active tab's spectrum
