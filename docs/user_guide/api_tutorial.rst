Using IFU Analyzer Without the GUI
===================================

This guide explains how to use IFU Analyzer as a Python library directly from your scripts or Jupyter notebooks.

Import only from ``cube_explorer.api``. The other modules can change without notice, and some of them need PyQt5.
For every function, see :doc:`../reference/api`.

Quick Start
-----------

The easiest way is to open the notebook ``notebooks/api_tutorial.ipynb``. It calls the functions of the API on the sample data in ``docs_data/``, one workflow after the other: load a cube, fit the continuum, fit lines, make maps, fit rotational diagrams, and work with 2D images.

To check that every cell of the notebook still runs, use:

.. code-block:: bash

    python test_api_notebook.py

Basic Workflow
--------------

Load a FITS Cube
~~~~~~~~~~~~~~~~

.. code-block:: python

    from cube_explorer.api import load_cube

    cube = load_cube("path/to/data.fits")

    # Access data
    wavelength = cube.wavelength
    spectrum = cube.spectrum
    full_cube = cube.cube  # Shape: (wavelength, y, x)

    print(f"Wavelength range: {wavelength.min():.4f} - {wavelength.max():.4f}")
    print(f"Cube shape: {full_cube.shape}")


Fetch HITRAN Molecular Lines
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

    from cube_explorer.api import fetch_hitran_lines

    # Get CO v=1→0 lines in 4.7-4.8 µm range
    hitran_lines = fetch_hitran_lines(
        4.7, 4.8,
        molecule='CO',
        isotopologue=1,        # Main isotope (12CO)
        v_upper=1,             # Upper vibrational level
        v_lower=0              # Lower vibrational level
    )

    print(f"Found {len(hitran_lines)} lines")
    for line in hitran_lines:
        print(f"  {line['wavelength']:.9f} um - {line['transition']}")


Fit Spectral Lines
~~~~~~~~~~~~~~~~~~~

.. code-block:: python

    from cube_explorer.api import fit_hitran_lines

    # Fetches the same HITRAN lines internally and fits them all to the
    # spectrum in one call -- the hitran_lines list from the step above is
    # for inspection only and isn't needed here
    fit_results = fit_hitran_lines(
        wavelength, spectrum,
        molecule='CO',
        wavelength_min=4.7,
        wavelength_max=4.8,
        isotopologue=1,
        v_upper=1,              # Upper vibrational level
        v_lower=0,              # Lower vibrational level
        header=cube.header,     # Required whenever a line is found -- line width
                                 # comes from the real instrument resolution
        wave_unit=cube.wave_unit,
    )

    # Check which lines were successfully detected
    detected = [r for r in fit_results if r['success']]
    print(f"Successfully fit {len(detected)} lines")


Fit Continuum
~~~~~~~~~~~~~

``fit_continuum`` is the automatic continuum of the GUI. It gives the continuum with the unit of the spectrum, so the subtraction works.

.. code-block:: python

    from cube_explorer.api import fit_continuum

    continuum = fit_continuum(wavelength, spectrum)
    line_spectrum = spectrum - continuum


Create a Plot
~~~~~~~~~~~~~

.. code-block:: python

    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(14, 6))

    # Plot spectrum
    ax.plot(wavelength.value, spectrum.value, 'b-', label='Spectrum', alpha=0.7)

    # Plot continuum
    ax.plot(wavelength.value, continuum.value, 'orange', linewidth=2.5, label='Continuum')

    # Mark detected lines
    for line in detected:
        ax.axvline(line['wavelength'], color='red', alpha=0.3, linestyle=':')

    ax.set_xlabel('Wavelength (um)')
    ax.set_ylabel('Flux (Jy)')
    ax.set_title(f'Spectrum: {len(detected)} CO lines detected')
    ax.legend()
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig('spectrum_analysis.png', dpi=150)
    plt.show()


Complete Example
----------------

``notebooks/api_tutorial.ipynb`` is the full working example. It has these sections:

1. Load a cube
2. Spectra and regions
3. Continuum (automatic, custom and masks)
4. Fit one line, and save and load the fit
5. HITRAN lines, the multi-Gaussian fit and the flux of a line list
6. Gaussian map and velocity map
7. Rotational diagram from line fluxes
8. Rotational diagram map (Run Map)
9. 2D images (rotate, contours, convolution and superimposition)
10. Full-cube steps that take longer (Flux Map and continuum cubes)

The whole notebook takes about 6 minutes.


Common Issues
-------------

**Issue: Wavelength values are Quantity objects**

``cube.wavelength`` and ``cube.spectrum`` are astropy quantities. The functions of the API accept them. If another function needs plain numbers, extract the values:

.. code-block:: python

    wavelength = cube.wavelength.value
    spectrum = cube.spectrum.value


**Issue: cube_explorer not found**

Make sure you're in the IFU-Analyzer directory or add it to Python path:

.. code-block:: python

    import sys
    sys.path.insert(0, '/path/to/IFU-Analyzer')
    from cube_explorer.api import load_cube


**Issue: HITRAN fetch fails**

The first fetch of a molecule that is not in ``hitran_local/`` downloads data (~100MB). Subsequent calls use local cache.

For specific vibrational levels, use ``v_upper`` and ``v_lower`` parameters:

.. code-block:: python

    from cube_explorer.api import fetch_hitran_lines

    # Get v=1→0 lines only (not all CO lines)
    hitran_lines = fetch_hitran_lines(
        4.7, 4.8, 'CO',
        isotopologue=1,
        v_upper=1,      # Must match
        v_lower=0       # Must match
    )


**Issue: A script that fits many pixels starts itself again**

The map functions use several processes. On Windows and macOS, put the code of your script under ``if __name__ == "__main__":``. A notebook does not need this.


For Detailed Documentation
---------------------------

Every function of the API has a docstring with its arguments and an example:

.. code-block:: python

    from cube_explorer.api import fetch_hitran_lines
    help(fetch_hitran_lines)

The same text is on the :doc:`../reference/api` page.
