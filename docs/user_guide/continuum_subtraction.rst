=======================
Continuum Subtraction
=======================

The continuum is the broad emission of the star or the background across the whole spectrum. The spectral
lines are on top of it. You must remove the continuum to measure line fluxes accurately.

Automatic Continuum Subtraction
================================

The automatic fit does these steps:

1. It smooths the spectrum with a median filter and finds the emission peaks. It does not find absorption
   features, so you must mask them (see `Masks`_)
2. It clips the outliers in several iterations
3. It fits a cubic spline through the other points

The application subtracts this curve only when you click **Subtract Continuum**. Each fit uses the original
spectrum, so you can fit and subtract again without a compounding error.

**Via the GUI:**

The **Continuum Fit** group has two buttons. **Integrated Spectrum** opens a window that fits the spectrum of
the active tab. **Pixel-by-Pixel** opens a window that fits every pixel (see `Save Continuum Cubes`_). The
windows stay open while you click on the spectrum.

1. Click **Continuum Fit**, then **Integrated Spectrum**
2. Click **Automatic Continuum**
3. If necessary, mask parts of the spectrum (see `Masks`_)
4. Click **Fit Continuum**. The "Continuum Fitting Parameters" window opens. It has seven settings: Window
   Size (pixels), Sigma Threshold (σ), Minimum Peak Width, Minimum Peak Separation, Peak Exclusion Zone,
   Number of Iterations, and Smoothing Factor. Keep the default values or change them, then click **OK**.
   The spectrum shows the fitted continuum
5. Click **Subtract Continuum**. The spectrum shows the result without the continuum
6. To undo the subtraction, click **Subtract Continuum** again. To remove the continuum, click **Fit
   Continuum** again

The application fits and subtracts the continuum of the active tab (Full, Left Region, or Right Region). Each
tab keeps its own continuum.

If you click **Subtract Continuum** before a continuum exists, the message "Click Fit Continuum first."
shows. If you change between the Automatic and Custom modes, the application asks you to confirm, because it
clears the work of the other mode.

.. figure:: ../_static/automatic_continuum.png
   :alt: Spectrum with an automatically-fitted continuum overlaid in orange
   :width: 100%

   The fitted continuum (orange) on the total spectrum (blue) of a NIRSpec G395H cube, before the
   subtraction.

.. figure:: ../_static/subtract_continuum.png
   :alt: Continuum-subtracted spectrum, centered near zero flux
   :width: 100%

   The same spectrum after the subtraction. The lines are now on a flat baseline near zero.

Masks
-----

A mask is a range of wavelengths that the automatic fit does not use, for example a dip or a group of lines.
The continuum crosses the range as a smooth curve between the two sides. Inside a masked range, the continuum
is not measured data.

- **Mask Spectrum**: Click it, then click two wavelengths on the spectrum. The range between them turns grey.
  Mask more ranges in the same way. Make a mask a little wider than a dip, because the sides of the dip also
  lower the continuum. To remove one range, click inside it
- **Clear Masks**: Remove all ranges of the spectrum that you see
- **Save Masks** and **Load Masks**: Write the ranges to a text file, and read them again. The loaded ranges
  replace the ranges of the spectrum that you see. Ranges that you add later join them, and ranges that overlap
  become one. The file records the wavelength unit and the Doppler shift, so the ranges stay on the same part
  of the spectrum if the shift changed

If the masks leave fewer than 10 points to fit, a message says so, and the application makes no continuum.
If the continuum of a very noisy spectrum is poor, increase the Window Size (for example to 101) and the Sigma
Threshold (for example to 3).

.. figure:: ../_static/automatic_continuum_mask.png
   :alt: A grey masked range over the dips between 4.05 and 4.3 micrometers, with the continuum crossing it
   :width: 100%

   The automatic continuum with one mask (grey) over the dips near 4.1 and 4.26 µm. The continuum crosses the
   range and does not follow the dips.

.. figure:: ../_static/subtract_continuum_mask.png
   :alt: The continuum-subtracted spectrum, where the dips stay below zero inside the grey masked range
   :width: 100%

   The same spectrum after the subtraction. The dips stay in the data, below zero.

A change of the masks removes the fitted automatic continuum, so click **Fit Continuum** again. Each tab has
its own masks, and a Doppler shift moves them with the spectrum:

- The Flux Map and the **Pixel-by-Pixel** automatic fit use the masks of the Full spectrum
- A Multi-Gaussian fit with no fitted continuum uses the masks of the tab that it fits

Custom Continuum Subtraction
============================

Use the custom mode when the automatic fit does not follow your continuum. You select points, and the
application fits a cubic spline through them.

**Via the GUI:**

1. Click **Continuum Fit**, then **Integrated Spectrum**, then **Custom Continuum**
2. Click **Select Points**
3. Click on the spectrum to add continuum points. Each point goes to the nearest data point. Select places
   **without** emission or absorption lines. You need at least **3** points
4. To remove a point, turn on **Delete Point** and click its marker
5. Click **Fit Continuum**. The fitted continuum shows in orange. The curve continues past the first and the
   last point. The points stay, so you can add or remove points and fit again
6. When the curve is correct, click **Subtract Continuum**. To undo the subtraction, click it again

.. figure:: ../_static/custom_preview.png
   :alt: Black continuum points along the spectrum, with the orange spline through them
   :width: 100%

   The selected points (black) and the fitted continuum (orange).

.. figure:: ../_static/custom_subtracted.png
   :alt: The spectrum after the subtraction of the custom continuum
   :width: 100%

   The same spectrum after the subtraction.

If you change the points after **Fit Continuum**, click it again before **Subtract Continuum**. To start over,
click **Select Points** again. If you turn it off or click the Home icon, the application removes the points and
the custom continuum.

**Save Points** writes the wavelength and the flux of each point to a text file. **Load Points** reads such a
file. It turns on the point selection if necessary, and the loaded points replace the points on the plot. A
line that is not ``wavelength, flux`` is skipped, and a message lists the skipped lines. If the file gives no
flux unit, a message says which unit the points use. The loaded points keep the flux values of the file. Thus
use them only on the same data. In the **Pixel-by-Pixel** window, only the wavelengths of the points matter, so
you can use the file on a different cube.

Save Continuum Cubes
====================

The **Pixel-by-Pixel** window fits the continuum at **every pixel** and writes two cubes. The two cubes add up
to the original cube.

The selected tab sets the pixels. On the **Full** tab, the fit uses the whole image. On the **Left** or
**Right** tab, it uses only the pixels of that region, and the other pixels are NaN in both cubes. Draw a
region of more than one pixel first.

1. Click **Continuum Fit**, then **Pixel-by-Pixel**
2. Select the method:

   - **Automatic**: Click **Set Parameters and Save**. The application asks for the same seven settings
   - **Custom**: Click **Select Points** and set the points on the spectrum. **Delete Point**, **Save
     Points**, and **Load Points** work as above. Then click **Save Cubes**. **Cancel** removes the points and
     does not save

3. Type a base file name. The application writes ``<name>_continuum.fits`` (the continuum) and
   ``<name>_contsub.fits`` (the cube without the continuum). If the files exist, the application asks before
   it replaces them
4. A progress window shows the fit. **Cancel** stops it

The custom method uses only the wavelengths of your points. At each wavelength, each pixel takes a small
window of its own flux (7 instrumental σ on each side). It removes the values more than 3σ from the median of
the window. Then it takes the median of the other values. A cubic spline goes through these medians. The
curve is flat beyond the first and the last point.

A pixel that has data but gets no continuum is NaN in both cubes. If there are such pixels, a message gives
their number.

**Using the Continuum API**

The code on this page comes from the notebook ``notebooks/api_tutorial.ipynb``, which runs on the sample data
in ``docs_data/``. The page :doc:`api_tutorial` explains the first lines that every example needs. The
examples continue each other, so a name such as ``auto`` or ``cube`` is the result of an earlier example.

**The automatic continuum**

``fit_auto_continuum`` is **Fit Continuum**. The continuum has the unit of the spectrum, so you can subtract
it. The seven settings of the "Continuum Fitting Parameters" window are its keyword arguments:
``window_size``, ``sigma_threshold``, ``peak_width``, ``peak_distance``, ``peak_exclusion``, ``iterations``,
and ``smoothing_factor``. ``plot`` draws the continuum on the spectrum. The examples of the automatic and the
custom continuum use the NIRSpec G395H cube. A mask file keeps the dip near 4.1 µm out of the automatic fit:

.. literalinclude:: ../_snippets/continuum_start.py
   :language: python

``subtract_continuum=True`` is **Subtract Continuum**. The plot shows the spectrum minus the continuum, with
the zero line.

.. literalinclude:: ../_snippets/continuum_subtract.py
   :language: python

**Masks**

``mask_ranges`` is the argument of ``fit_auto_continuum`` for the masks. ``save_continuum_masks`` and
``load_continuum_masks`` write and read the file of **Save Masks** and **Load Masks**. Give them ``cube``, so
that they use its wavelength unit and its Doppler shift, as the window does. Without a cube, give
``shift_factor`` (1.0 if the wavelengths are not shifted). The example saves the mask of the fit above and
compares the fit with and without it.

.. literalinclude:: ../_snippets/continuum_masks.py
   :language: python

**The custom continuum**

``load_continuum_points`` is **Load Points**, and ``fit_custom_continuum`` fits the cubic spline through the
points. ``select_continuum_points`` gives the points that a click at each wavelength gives in the
application, and ``save_continuum_points`` is **Save Points**.

.. literalinclude:: ../_snippets/continuum_custom.py
   :language: python

**Saving continuum cubes**

``save_continuum_cubes`` does the same as the **Pixel-by-Pixel** window. Without ``anchor_wavelengths``, it
uses the automatic fit at every pixel. With them, it uses the custom method. Give the wavelengths of the
points that you want to click. ``region_mask`` limits the fit to a region, as the **Left** and **Right** tabs
do. The function returns the number of pixels that have data but get no continuum.
This example uses the MIRI cube.
Each call takes about 15 seconds. It uses several processes, so a script needs an
``if __name__ == "__main__":`` guard on Windows and macOS. A notebook does not need it.

.. literalinclude:: ../_snippets/continuum_cubes.py
   :language: python
