=============
API Reference
=============

Complete reference for the public functions in ``cube_explorer.api``, the
GUI-free interface for scripts and notebooks.

Every entry on this page is generated from the function's own docstring, so it
always matches the code. The sections follow the order of the tutorial notebook.
For worked examples, see the :doc:`../user_guide/api_tutorial` and the
:doc:`../user_guide/index`. The code of those examples comes from the tutorial notebook.

.. note::

   ``cube.wavelength`` is an astropy ``Quantity``, so it carries its unit.
   Use ``cube.wavelength.value`` when a function or comparison needs plain
   numbers.

.. note::

   The map functions (the Gaussian map, the Flux Map, the continuum cubes, and the
   rotational diagram maps) use several processes. On Windows and macOS, put the code
   of your script under ``if __name__ == "__main__":``.

Data Loading
============

.. autofunction:: cube_explorer.api.load_cube

.. autofunction:: cube_explorer.api.load_spectrum

.. autofunction:: cube_explorer.api.load_fit

Spectra and Regions
===================

.. autofunction:: cube_explorer.api.extract_pixel_spectrum

.. autofunction:: cube_explorer.api.extract_region_spectrum

.. autofunction:: cube_explorer.api.save_spectrum

.. autofunction:: cube_explorer.api.save_slice

.. autofunction:: cube_explorer.api.slice_stats

Regions:

.. autofunction:: cube_explorer.api.make_region_mask

.. autofunction:: cube_explorer.api.save_region

.. autofunction:: cube_explorer.api.load_region

Doppler Shift
=============

.. autofunction:: cube_explorer.api.doppler_shift_factor

.. autofunction:: cube_explorer.api.apply_doppler_shift

.. autofunction:: cube_explorer.api.revert_doppler_shift

Continuum Fitting
=================

The automatic continuum:

.. autofunction:: cube_explorer.api.fit_auto_continuum

.. autofunction:: cube_explorer.api.save_continuum_masks

.. autofunction:: cube_explorer.api.load_continuum_masks

The custom continuum, from points that you choose:

.. autofunction:: cube_explorer.api.select_continuum_points

.. autofunction:: cube_explorer.api.fit_custom_continuum

.. autofunction:: cube_explorer.api.save_continuum_points

.. autofunction:: cube_explorer.api.load_continuum_points

The continuum at every pixel:

.. autofunction:: cube_explorer.api.save_continuum_cubes

Gaussian Line Fitting
=====================

.. autofunction:: cube_explorer.api.fit_gaussian

.. autofunction:: cube_explorer.api.import_lines

.. autofunction:: cube_explorer.api.fit_multi_gaussian

.. autofunction:: cube_explorer.api.fit_report

Full-Cube Fitting
=================

.. autofunction:: cube_explorer.api.fit_gaussian_map

.. autofunction:: cube_explorer.api.pixel_report

.. autofunction:: cube_explorer.api.save_pixel_fit

.. autofunction:: cube_explorer.api.map_statistics

.. autofunction:: cube_explorer.api.find_rest_lines

.. autofunction:: cube_explorer.api.create_velocity_map

.. autofunction:: cube_explorer.api.export_residual_cube

.. autofunction:: cube_explorer.api.save_gaussian_map

.. autofunction:: cube_explorer.api.save_gaussian_maps

Flux Analysis
=============

.. autofunction:: cube_explorer.api.extract_flux

.. autofunction:: cube_explorer.api.create_flux_map

.. autofunction:: cube_explorer.api.save_flux_map

Rotational Diagram
==================

The fit of a rotational diagram to line fluxes. These functions are the "Fetch from HITRAN",
"Import from CSV", "Load Contaminating Lines", "Calculate Fluxes", "Save Fluxes", and "Run Fit"
buttons of the rotational diagram window.

.. autofunction:: cube_explorer.api.fetch_hitran_lines

.. autofunction:: cube_explorer.api.load_line_fluxes

.. autofunction:: cube_explorer.api.load_contaminating_lines

.. autofunction:: cube_explorer.api.calculate_fluxes

.. autofunction:: cube_explorer.api.save_line_fluxes

.. autofunction:: cube_explorer.api.save_line_fit

.. autofunction:: cube_explorer.api.run_fit

.. autofunction:: cube_explorer.api.diagram_report

.. autofunction:: cube_explorer.api.save_rotational_fit

Rotational Diagram Maps
=======================

These functions fit the rotational diagram at the pixels of one cube, or of several cubes
with different pixel scales. Each line is a pair of a cube and a line, so a line from the same cube
repeats that cube in the pairs. The user guide page :doc:`../user_guide/rotational_diagram`
has worked examples.

.. autofunction:: cube_explorer.api.fit_summed_spectrum

.. autofunction:: cube_explorer.api.fit_map_pixel

The steps of Run Map, one at a time. These are the "Calculate Maps", "Convolve Maps", and
"Run Map" buttons of the rotational diagram window:

.. autofunction:: cube_explorer.api.calculate_maps

.. autofunction:: cube_explorer.api.convolution_preview

.. autofunction:: cube_explorer.api.convolve_maps

.. autofunction:: cube_explorer.api.run_map

Lines from flux maps that were made before (the "Load Maps" button). A run can mix these
lines with lines from cubes:

.. autofunction:: cube_explorer.api.load_line_map

Saving the maps:

.. autofunction:: cube_explorer.api.save_line_maps

.. autofunction:: cube_explorer.api.save_rotational_diagram_map_fits

The outcome of each fit is one of these values:

.. autodata:: cube_explorer.api.STATUS_OK
   :no-value:

.. autodata:: cube_explorer.api.STATUS_NO_DATA
   :no-value:

.. autodata:: cube_explorer.api.STATUS_TOO_FEW_LINES
   :no-value:

.. autodata:: cube_explorer.api.STATUS_FIT_FAILED
   :no-value:

2D Images
=========

The functions of the 2D viewer.

.. autofunction:: cube_explorer.api.load_image

.. autofunction:: cube_explorer.api.rotate_image

.. autofunction:: cube_explorer.api.shift_image

.. autofunction:: cube_explorer.api.save_image_fits

Contours:

.. autofunction:: cube_explorer.api.plot_contours

.. autofunction:: cube_explorer.api.save_contours

.. autofunction:: cube_explorer.api.load_contours

Superimposition and convolution of several images:

.. autofunction:: cube_explorer.api.superimpose

.. autofunction:: cube_explorer.api.batch_convolution

.. autofunction:: cube_explorer.api.save_convolved_maps

Plotting
========

.. autofunction:: cube_explorer.api.plot
