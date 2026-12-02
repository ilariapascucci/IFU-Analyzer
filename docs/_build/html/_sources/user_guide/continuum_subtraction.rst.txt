=======================
Continuum Subtraction
=======================

The continuum is the underlying stellar/background emission that spans the entire spectrum
(as opposed to narrow spectral lines which are superimposed on top). Removing the continuum
is essential for accurate line flux measurements.

Automatic Continuum Subtraction
================================

IFU Analyzer includes an automatic continuum fitting algorithm that:

1. Detects emission/absorption peaks (spectral lines) in the spectrum
2. Fits a smooth curve through the remaining "line-free" pixels
3. Subtracts this fitted continuum from the spectrum

**Via the GUI:**

1. Click **Continuum Tools** in the toolbar
2. Click **Automatic Continuum**. Two buttons appear in a row under the toolbar:
   **Fit Continuum** and **Subtract Continuum**
3. Click **Fit Continuum**. The "Continuum Fitting Parameters" window opens. It has seven
   settings: Window Size (pixels), Sigma Threshold (σ), Minimum Peak Width, Minimum Peak
   Separation, Peak Exclusion Zone, Number of Iterations, and Smoothing Factor. Accept the
   defaults or change them, then click OK. The fitted continuum shows on the spectrum
4. Click **Subtract Continuum**. The spectrum updates to show the continuum-subtracted result
5. Click **Subtract Continuum** again to undo the subtraction. Click **Fit Continuum** again
   to remove the continuum line

The continuum is fitted and subtracted for the tab that is active (Full, Left Region, or
Right Region). Each tab keeps its own continuum.

If you click **Subtract Continuum** before a continuum exists, the message "Click Fit
Continuum first." appears. If you switch between Automatic and Custom mode, the application
asks you to confirm, because it clears the progress of the other mode.

.. figure:: ../_static/automatic_continuum.png
   :alt: Spectrum with an automatically-fitted continuum overlaid in orange
   :width: 100%

   The fitted continuum (orange) overlaid on the total spectrum (blue) before subtraction.

.. figure:: ../_static/subtract_continuum.png
   :alt: Continuum-subtracted spectrum, centered near zero flux
   :width: 100%

   The same spectrum after subtraction -- lines now sit on a flat, near-zero baseline
   instead of the sloped/varying continuum above.

Custom Continuum Subtraction
============================

Use the custom mode when the automatic fit does not follow your continuum. You choose the
points, and the application fits a cubic spline through them.

**Via the GUI:**

1. Click **Continuum Tools**, then **Custom Continuum**. A row of buttons appears:
   **Custom Subtract**, **Delete Point**, **Save Points**, **Load Points**, and **OK**
2. Click **Custom Subtract**. A window with instructions opens
3. Click on the spectrum to add continuum points. Each point snaps to the nearest data
   point. Choose places **without** emission or absorption lines. You need at least **3**
   points, and more points give a better fit
4. To remove a point, right-click its black marker. Or turn on **Delete Point** and
   left-click the marker
5. Click **OK** (or press ENTER) when you are done. The fitted continuum shows in orange, and
   the application asks "Subtract it from the spectrum?". Click Yes to subtract. Press ESC to cancel
6. Click **Custom Subtract** again to undo the subtraction

If the keys do not work, click on the spectrum plot first.

**Save Points** writes the points to a text or CSV file (wavelength and flux). **Load Points**
reads such a file into the current session. Use them to reuse the same points on another cube.

Save Continuum Cubes
====================

**Save Continuum Cubes** (in the **Continuum Tools** group) fits the continuum at **every
pixel** and writes two cubes. The two cubes always add up to the original cube.

1. Click **Save Continuum Cubes**
2. Choose the method:

   - **Automatic**: the application asks for the same seven settings as above
   - **Custom**: you place the points on the spectrum, as in the custom mode, and press OK.
     Only the wavelengths of the points are used. Each pixel gets a cubic spline through its
     own flux at those wavelengths

3. Choose a base file name. The application writes ``<name>_continuum.fits`` (the continuum
   cube) and ``<name>_contsub.fits`` (the continuum-subtracted cube). If the files exist,
   it asks before it overwrites them
4. A progress window shows the fit. **Cancel** stops it

Pixels that have data but get no continuum are NaN in both cubes. The completion message
tells you how many.

**Using the Continuum API**

The code on this page comes from the notebook ``notebooks/api_tutorial.ipynb``, which runs on the sample
data in ``docs_data/``. The page :doc:`api_tutorial` explains the first lines that every example needs. The
examples continue each other, so a name like ``auto`` or ``cube`` is the result of an earlier example.

**The automatic continuum**

``fit_auto_continuum`` is **Fit Continuum**. It gives the continuum with the unit of the spectrum, so the
subtraction works. The seven settings of the "Continuum Fitting Parameters" window are its keyword
arguments (``window_size``, ``sigma_threshold``, ``peak_width``, ``peak_distance``, ``peak_exclusion``,
``iterations`` and ``smoothing_factor``). ``plot`` draws the continuum on the spectrum:

.. literalinclude:: ../_snippets/continuum_start.py
   :language: python

``subtract_continuum=True`` is **Subtract Continuum**: the plot shows the spectrum minus the continuum,
with the zero line.

.. literalinclude:: ../_snippets/continuum_subtract.py
   :language: python

**Masks**

A mask is a range of wavelengths that the automatic fit does not use, for example a line that the fit
would follow. ``mask_ranges`` is the argument of ``fit_auto_continuum`` for them. The masks of the GUI
(**Mask Spectrum**, **Save Masks** and **Load Masks**) have the functions ``save_continuum_masks`` and
``load_continuum_masks``.

.. literalinclude:: ../_snippets/continuum_masks.py
   :language: python

**The custom continuum**

``select_continuum_points`` gives the points of the spectrum that a click at each wavelength gives in the
application. ``fit_custom_continuum`` fits the cubic spline through the points. ``save_continuum_points`` and
``load_continuum_points`` are **Save Points** and **Load Points**.

.. literalinclude:: ../_snippets/continuum_custom.py
   :language: python

**Saving continuum cubes**

``save_continuum_cubes`` does the same as the **Save Continuum Cubes** button. Without
``anchor_wavelengths`` it uses the automatic fit at every pixel. With them it uses the custom method: the
wavelengths of the points that you would click in the GUI. The function returns the number of pixels that
have data but got no continuum. Each call takes about 15 seconds. It uses several processes, so a script
needs an ``if __name__ == "__main__":`` guard on Windows and macOS. A notebook does not need it.

.. literalinclude:: ../_snippets/continuum_cubes.py
   :language: python

**Tips for Better Continuum Fits**

- If too much continuum is being subtracted, increase ``sigma_threshold``
- If not enough continuum is being subtracted, decrease ``sigma_threshold``
- For noisy data, increase ``iterations`` for more refinement
- Adjust ``window_size`` based on the width of spectral features (wider features = larger window)
