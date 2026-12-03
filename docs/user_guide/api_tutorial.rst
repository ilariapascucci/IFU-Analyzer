Using IFU Analyzer Without the GUI
===================================

This guide explains how to use IFU Analyzer as a Python library directly from your scripts or Jupyter notebooks.

Import only from ``cube_explorer.api``. The other modules can change without notice, and some of them need PyQt5.
For every function, see :doc:`../reference/api`.

Quick Start
-----------

The easiest way is to open the notebook ``notebooks/api_tutorial.ipynb``. It calls the functions of the API on the sample data in ``docs_data/``, one workflow after the other: load a cube, fit the continuum, fit lines, make maps, fit rotational diagrams, and work with 2D images. The names of the functions are the names of the buttons of the application.

All the code in this user guide comes from that notebook, and nothing in the guide is written separately. The notebook has a test, so an example in the guide cannot stop working without the test failing:

.. code-block:: bash

    python test_api_notebook.py

The notebook has lines that start with ``check(...)``. They stop the notebook if a result is wrong, and the guide leaves them out.

Setup of the Examples
~~~~~~~~~~~~~~~~~~~~~

Every example in the guide uses the names that the first cell of the notebook defines. ``api`` is ``cube_explorer.api``. ``DATA`` is the folder ``docs_data/`` with the sample cubes, lines and maps. ``miri_cube("ch1-long")`` gives the path of a sample cube, ``area_map("S5")`` gives the path of a saved map, and ``out("name.txt")`` gives the path of a file in the folder where the examples write their files. Change ``OUT`` to any folder.

.. literalinclude:: ../_snippets/setup.py
   :language: python

Basic Workflow
--------------

Load a FITS Cube
~~~~~~~~~~~~~~~~

``load_cube`` finds the instrument, the wavelengths and the spectrum of the whole cube. ``cube.wavelength`` and ``cube.spectrum`` are astropy quantities, so they carry their units. The spectrum is a flux in Jy.

.. literalinclude:: ../_snippets/load_cube.py
   :language: python

.. literalinclude:: ../_snippets/load_cube.out.txt
   :language: text
   :caption: Output


Create a Plot
~~~~~~~~~~~~~

``plot`` draws the spectrum plot of the main window, with the same drawing code. It gives the matplotlib axes.

.. literalinclude:: ../_snippets/plot_spectrum.py
   :language: python

``plot`` has the display options of the main window. ``normalize`` is the **Normalize** check box, ``lines`` is **Show Lines**, and ``contam_lines`` draws contaminating lines in black.

.. literalinclude:: ../_snippets/plot_options.py
   :language: python


Fetch HITRAN Molecular Lines
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``fetch_hitran_lines`` gives the lines of one molecule in a wavelength range, from the lines that come with the program or from HITRAN. ``find_rest_lines`` lists the lines that can set zero velocity. For specific vibrational levels, use ``v_upper`` and ``v_lower``, as the HITRAN dialog does.

.. literalinclude:: ../_snippets/fetch_hitran_lines.py
   :language: python


Fit Continuum
~~~~~~~~~~~~~

``fit_auto_continuum`` is the automatic continuum of the GUI. It gives the continuum with the unit of the spectrum, so the subtraction works.

.. literalinclude:: ../_snippets/continuum_auto.py
   :language: python


Fit Lines, Maps and Diagrams
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The other workflows have their own pages, and each page ends with the code of its workflow:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Workflow
     - Page
   * - One line, with Save Fit and Load Fit
     - :doc:`gaussian_fitting_1d`
   * - A Gaussian map and a velocity map
     - :doc:`gaussian_fitting_cube`
   * - The Multi-Gaussian fit and the flux map
     - :doc:`flux_extraction`
   * - The rotational diagram and its map
     - :doc:`rotational_diagram`


Complete Example
----------------

``notebooks/api_tutorial.ipynb`` is the full working example. It has these sections:

1. Load a cube
2. Slices, spectra and regions
3. Continuum (automatic, custom and masks)
4. Fit one line, save and load the fit, and the Doppler shift
5. Gaussian map and velocity map
6. Multi-Gaussian fit and flux map of the CO lines
7. Rotational diagram from line fluxes
8. Fluxes from the cubes: Calculate Fluxes, Run Fit and the summed spectrum
9. Rotational diagram map (Run Map)
10. 2D images (rotate, contours, convolution and superimposition)

The whole notebook takes about 10 minutes.


Common Issues
-------------

**Issue: Wavelength values are Quantity objects**

``cube.wavelength`` and ``cube.spectrum`` are astropy quantities. The functions of the API accept them. If another function needs plain numbers, use ``cube.wavelength.value`` and ``cube.spectrum.value``.


**Issue: cube_explorer not found**

With a pip installation (:doc:`../installation`), ``from cube_explorer import api`` works in any folder of
that environment. With only a copy of the repository, run your script from the IFU-Analyzer folder, or add that
folder to the Python path, as the setup cell above does with ``sys.path.insert(0, ...)``. A pip installation does
not include ``docs_data/``, so the examples need a copy of the repository.


**Issue: HITRAN fetch fails**

The program comes with the lines of H2O, CO2, CO, OH, HCN, C2H2 and H2 from 1 to 30 µm. Another molecule or
range is downloaded from HITRAN the first time, which needs an internet connection. The download is saved in the
folder ``.ifu-analyzer`` in your home folder and used again.


**Issue: A script that fits many pixels starts itself again**

The map functions use several processes. On Windows and macOS, put the code of your script under ``if __name__ == "__main__":``. A notebook does not need this.


For Detailed Documentation
---------------------------

Every function of the API has a docstring with its arguments and an example. In Python, ``help(api.fetch_hitran_lines)`` shows the docstring of one function. The same text is on the :doc:`../reference/api` page.
