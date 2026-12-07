=================
Spectrum Display
=================

This page tells you how to normalize and Doppler shift the Full, Left Region, and Right Region spectra. The
controls are in the row above the spectrum plot (see :doc:`gui_overview`). This row always shows, on all
tabs.

Normalization
=============

This is the spectrum of a Left Region tab, without normalization:

.. image:: /_static/left_spec.png
   :alt: The Left tab's spectrum, unnormalized

**Normalize**

**Normalize** is one switch for all spectra. When it is on, the application divides every spectrum (Full,
Left, Right) by the **peak of the Full spectrum**:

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

This is a preview of 200 km/s on the Full tab. The orange line is the preview, over the total spectrum
without a shift:

.. image:: /_static/shift_preview.png
   :alt: Total Spectrum with an orange 200 km/s Doppler shift preview overlaid

The application multiplies the wavelengths: :math:`\lambda_\mathrm{new} = \lambda / (1 + v/c)`. A new shift
adds to the shift that the tab already has. It does not start again from the original wavelengths.

After you click **Apply Shift**, the application draws the spectrum of the tab at the new wavelengths. The
legend shows **Shifted Spectrum** for the Full tab, and **Left (Shifted)** or **Right (Shifted)** for a
region:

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

Next Steps
==========

1. :doc:`selecting_regions` tells you how Left and Right get their spectra
2. :doc:`gaussian_fitting_1d` tells you how to fit a line on the spectrum of the active tab
