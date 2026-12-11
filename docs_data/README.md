# Sample data for the documentation

This folder holds the data files that the user guide uses. Use them to repeat the examples in the guide.

All cubes are JWST Level 3 data cubes. Open them with **Load Cube** in the main window, or with `load_cube()` in the API.

## Folders

| Folder | Contents |
|---|---|
| `cubes/` | The JWST data cubes, in one folder for each instrument and target |
| `lines/` | Line lists in `.csv` format |
| `fit_results/fits/` | Saved Gaussian fits (Save Fit) |
| `maps/` | Gaussian Area maps of four H2 lines (`area/`) and a contour file |
| `spectra/` | A saved spectrum (`sample/`), continuum masks and points (`continuum_fit/`), a 1D spectrum with flux errors (`x1d/`), and a region (`region.txt`) |

## Cubes

| File | Target | Use in the guide |
|---|---|---|
| `cubes/NIRSpec/HH30/Level3_g395h-f290lp_s3d.fits` | HH30, NIRSpec G395H | Multi-Gaussian fit and flux map of the 74 CO v=1->0 lines (4.40 to 5.00 µm) and the H2 contaminating lines |
| `cubes/MIRI/HH30/` (7 cubes) | HH30, MIRI | Gaussian fits and maps of the H2 lines, the convolution of the maps, and the H2 rotational diagram |

### HH30 MIRI cubes

Each cube contains one of the seven H2 v=0->0 S(1) to S(7) lines. The `ch1-short` cube also contains S(8) at 5.053115 µm, which the map example of the rotational diagram uses. The cubes have four different pixel grids, so they show the convolution step.

| Cube (`jw01282-c1024_t029_miri_…_s3d.fits`) | H2 line | Wavelength (µm) | Pixels (y × x) |
|---|---|---|---|
| `ch3-long` | S(1) | 17.034846 | 35 × 39 |
| `ch3-short` | S(2) | 12.278612 | 37 × 39 |
| `ch2-medium` | S(3) | 9.664911 | 31 × 37 |
| `ch2-short` | S(4) | 8.025041 | 31 × 37 |
| `ch1-long` | S(5) | 6.909509 | 33 × 39 |
| `ch1-medium` | S(6) | 6.108564 | 33 × 39 |
| `ch1-short` | S(7) | 5.511183 | 33 × 39 |

The `ch1-long` cube has one more use in the guide: continuum subtraction. The saved spectrum in `spectra/sample/` is from this cube.

## Line lists

| File | Lines | Use in the guide |
|---|---|---|
| `lines/CO_lines.csv` | 74 CO v=1->0 lines from HITRAN, 4.40 to 5.00 µm | Multi-Gaussian fit and flux map |
| `lines/H2_ContaminatingLines.csv` | 10 H2 lines | Contaminating lines for the flux map |
| `lines/H2_lines_flux.csv` | 7 H2 lines with flux and flux error | Rotational diagram fit (1T and 2T) |
| `lines/H2_lines.csv` | 7 H2 lines, no flux | **Calculate Fluxes** and the upper-limit fit |
| `lines/H2_lines_fitOPR.csv` | 5 H2 lines with flux and a 75% flux error | **Fit OPR** |

The rotational diagram maps use the eight H2 lines S(1) to S(8) from **Fetch HITRAN**, so they need no file.

## Fit results

The names of these files show the target, the instrument and the line. For example, `HH30_MIRI_H2_S5_…` is the H2 S(5) line in the HH30 MIRI cube.

### Fits (`fit_results/fits/`)

| File | Contents |
|---|---|
| `HH30_MIRI_H2_S1_gaussian_fit.txt` to `HH30_MIRI_H2_S7_gaussian_fit.txt` | One Gaussian fit for each of the seven H2 lines, on the spectrum of the entire cube |
| `HH30_NIRSpec_CO_contam_multi_gaussian_fit.txt` | The multi-Gaussian fit of the 74 CO lines and the H2 contaminating lines, with the automatic continuum at its default settings |

To show a saved H2 fit on its spectrum, open the cube of that line (see the table above). Then use **Load Fit** in the Gaussian Fit menu. The fit and the Fit and Noise markers come back with no new fit.

To show the CO fit, open the NIRSpec cube. Then use **Load Fits** in the Lines & Fit menu.

A saved fit keeps its markers, so you can repeat it. The API tutorial does this for each of these files and gets the same numbers.

## Maps

| File | Contents |
|---|---|
| `maps/area/` | The Gaussian Area maps of H2 S(1), S(5), S(6) and S(7). The file name has the name of the cube, then `gaussian_area_map`, then the line (`H2_S1` for S(1)). |
| `maps/contour.txt` | The contours of the S(5) map at three levels. The header names the map and the unit of the levels. Load it with the contour loader of the 2D viewer. |

Open the maps in the 2D viewer. In these maps, a pixel with an upper limit has no error value. The convolution does not know this, so it blends the upper-limit values into the pixels next to them. Do not compare a convolved map with the maps of the rotational diagram window.

## Spectra

| File | Contents |
|---|---|
| `spectra/sample/HH30_MIRI_continuum.txt` | The spectrum of the entire `ch1-long` cube, with no continuum |
| `spectra/region.txt` | A region as a polygon of 228 points, in pixel and sky (RA/Dec) coordinates |
| `spectra/continuum_fit/HH30_NIRSpec_masks.txt` | One masked range (4.07 to 4.21 µm) for the automatic continuum of the NIRSpec G395H cube |
| `spectra/continuum_fit/HH30_NIRSpec_points_custom_continuum.txt` | The 41 anchor points of the custom continuum of the NIRSpec G395H cube |
| `spectra/x1d/V4046Sgr_MIRI_ch1-long_x1d.fits` | The MIRI ch1-long x1d spectrum of V4046 Sgr, with its flux errors |

The spectrum is in Jy. Its header shows the continuum and its settings. Load a spectrum with **Load Spectrum**.

## Data in other folders

These folders are part of the repository. They are not repeated here.

- `cube_explorer/data/hitran/`: HITRAN line lists for C2H2, CO, CO2, H2, H2O, HCN and OH (1 to 30 µm).
- `cube_explorer/data/lst/`: the LST line catalog for the velocity map.
- `cube_explorer/data/nirspec_disp/`: the NIRSpec resolving-power tables.

## Source

| Data | JWST program | Pipeline version |
|---|---|---|
| HH30, NIRSpec | 1621 | 1.13.4 |
| HH30, MIRI | 1282 | 1.19.1 |
| V4046 Sgr, MIRI x1d | 2260 | 2.0.1 |
