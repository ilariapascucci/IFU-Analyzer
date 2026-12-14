# IFU Analyzer

IFU Analyzer is a Python application for analyzing Integral Field Unit (IFU) spectroscopic data. It currently reads 3D spectral data cubes only from MUSE, MIRI, and NIRSpec, with other instruments to be added and tested in future. The interface shows the data cube, extracts spectra from selected regions, fits Gaussian line profiles, subtracts the continuum, creates line-intensity and velocity maps, and performs pixel-by-pixel rotational diagram fits among other functionalities.

**Documentation:** <https://ilariapascucci.github.io/IFU-Analyzer/>

> [!WARNING]
> **This project is still under development.** Some features can change, and some parts can have bugs.
>
> If you find an issue, please tell us. [Open an issue on GitHub](https://github.com/ilariapascucci/IFU-Analyzer/issues) and include the steps to repeat it, the instrument (MIRI, NIRSpec, or MUSE), and any error message.

## Features

- **Data:** MUSE, MIRI, and NIRSpec cubes, 1D spectra (text, CSV, or 1D FITS), and 2D FITS images
- **Visualization:** two slices side by side, region tools, RA and Dec grid, and color scales
- **Continuum:** automatic or from your own points, for one spectrum or every pixel
- **Line fits:** single Gaussian, multi-Gaussian, and parameter and velocity maps of the full cube
- **Flux maps:** rovibrational line fluxes at every pixel
- **Rotational diagrams:** H2 and CO temperatures (one or two components), also as maps
- **2D viewer:** rotate, shift, contour, superimpose, and match the resolution of images
- **Python API:** the same analysis from scripts and notebooks

The flux map, the multi-Gaussian fit, the rotational diagram, and the resolution matching are for MIRI and NIRSpec data.

## Installation

You need Python 3.13, Conda, and Git, on a 64-bit computer with Windows, macOS, or Linux (Intel or AMD processor).

```bash
conda create -n ifu-analyzer python=3.13
conda activate ifu-analyzer
pip install git+https://github.com/ilariapascucci/IFU-Analyzer
ifu-analyzer
```

A pip installation does not include the sample cubes. For them, use a copy of the repository:

```bash
git clone https://github.com/ilariapascucci/IFU-Analyzer.git
cd IFU-Analyzer
pip install -r requirements.txt
python main.py
```

Run these in the same Conda environment. The [installation guide](https://ilariapascucci.github.io/IFU-Analyzer/installation.html) tells you how to update and how to solve installation problems.

## Python API

```python
from cube_explorer.api import load_cube, fit_gaussian

cube = load_cube("my_data.fits")
result = fit_gaussian(wavelength=cube.wavelength, spectrum=cube.spectrum, x1=7.43, x2=7.49, peak_x=7.46)
print(f"Line centre: {result.center:.4f} um, FWHM: {result.fwhm:.4f} um")
```

Import only from `cube_explorer.api`. See the [API guide](https://ilariapascucci.github.io/IFU-Analyzer/user_guide/api_tutorial.html), the [API reference](https://ilariapascucci.github.io/IFU-Analyzer/reference/api.html), and `notebooks/api_tutorial.ipynb`.

## Help

Read the [user guide](https://ilariapascucci.github.io/IFU-Analyzer/user_guide/index.html) and the [FAQ](https://ilariapascucci.github.io/IFU-Analyzer/faq.html). If you find a problem, [open an issue](https://github.com/ilariapascucci/IFU-Analyzer/issues).

## Citing

IFU Analyzer is based on scripts developed in Pascucci et al. 2025. If you use this software, cite the software and this paper:

```bibtex
@ARTICLE{2025NatAs...9...81P,
       author = {{Pascucci}, Ilaria and {Beck}, Tracy L. and {Cabrit}, Sylvie and {Bajaj}, Naman S. and {Edwards}, Suzan and {Louvet}, Fabien and {Najita}, Joan R. and {Skinner}, Bennett N. and {Gorti}, Uma and {Salyk}, Colette and {Brittain}, Sean D. and {Krijt}, Sebastiaan and {Muzerolle Page}, James and {Ruaud}, Maxime and {Schwarz}, Kamber and {Semenov}, Dmitry and {Duch{\^e}ne}, Gaspard and {Villenave}, Marion},
        title = "{The nested morphology of disk winds from young stars revealed by JWST/NIRSpec observations}",
      journal = {Nature Astronomy},
     keywords = {Astrophysics - Earth and Planetary Astrophysics, Astrophysics - Solar and Stellar Astrophysics},
         year = 2025,
        month = jan,
       volume = {9},
        pages = {81-89},
          doi = {10.1038/s41550-024-02385-7},
archivePrefix = {arXiv},
       eprint = {2410.18033},
 primaryClass = {astro-ph.EP},
       adsurl = {https://ui.adsabs.harvard.edu/abs/2025NatAs...9...81P},
      adsnote = {Provided by the SAO/NASA Astrophysics Data System}
}
```

To cite the software, use the "Cite this repository" button on GitHub, which reads `CITATION.cff`. The button does not give the paper, so copy the paper from here.

## Credits

**Authors:** Jose Santiago Campa Morales, Ilaria Pascucci, Naman Bajaj, Sophie Clark, and Manoj Sai Annapareddy.

**Code and methods:**

- Naman Bajaj: the rotational diagram and the convolution code.
- Ilaria Pascucci: the Gaussian and the multi-Gaussian line fitting, and the 5% flux calibration error.

**Data and formulas.** If your results use one of these, cite it too:

- HITRAN line lists: Gordon et al. 2026, "The HITRAN2024 molecular spectroscopic database", JQSRT, 353, 109807, doi:10.1016/j.jqsrt.2026.109807. HITRAN asks you to cite the edition that your lines come from.
- HITRAN partition sums (rotational diagrams of molecules other than H2): Gamache et al. 2021, JQSRT, 271, 107713.
- HITRAN Application Programming Interface (`hitran-api`): Kochanov et al. 2016, JQSRT, 177, 15.
- LST line catalog: `cube_explorer/data/lst/ReadMe20240406.txt` gives the source of the data of each species.
- MIRI PSF width: Law et al. 2023, AJ, 166, 45.
- MIRI resolving power: Jones et al. 2023, arXiv:2301.13233.
- NIRSpec PSF width: a fit by Sophie Clark.
- NIRSpec resolving power: the tables of the JWST documentation (Jakobsen et al. 2022, A&A, 661, A80).
- MUSE resolving power: Bacon et al. 2017, A&A, 608, A1.
- Air and vacuum wavelengths: Morton 1991, ApJS, 77, 119.
- Rotational diagram method: Goldsmith & Langer 1999, ApJ, 517, 209.
- H2 partition function: Herbst et al. 1996, AJ, 111, 2403.

The program also uses Astropy, NumPy, SciPy, Matplotlib, reproject, scikit-learn, PyMC, nutpie, and ArviZ. Each project tells you how to cite it.

The button icons in `cube_explorer/icons/` are from the Calcite Sharp Line Icons collection by Esri, used under the MIT License. See `cube_explorer/icons/LICENSE`.

IFU Analyzer is released under the MIT License. See `LICENSE`.

The license covers the software. The JWST data, the HITRAN line lists and the LST line catalog keep their own terms and citation requests.
