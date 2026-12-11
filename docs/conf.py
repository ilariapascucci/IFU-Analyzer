# Configuration file for the Sphinx documentation builder. See:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

project = 'IFU Analyzer'
copyright = '2026, Ilaria Pascucci'
author = 'Jose Santiago Campa Morales, Ilaria Pascucci, Naman Bajaj, Sophie Clark, Manoj Sai Annapareddy'

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

import os
import sys

# autodoc imports the package to read its docstrings, so the repository root
# needs to be importable from here.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# The version of the documentation is the version of the package.
from cube_explorer import __version__

version = release = __version__

# The code of the user guide comes from notebooks/api_tutorial.ipynb. make_snippets.py writes it into
# docs/_snippets/ at every build, so the guide always shows the code of the notebook. The build stops
# with an error if the notebook is missing.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import make_snippets
make_snippets.generate_code()

extensions = [
    'sphinx.ext.autodoc',
    'sphinx.ext.napoleon',   # understands Google-style Args:/Returns:/Raises:
    'sphinx.ext.intersphinx',
    'sphinx.ext.viewcode',
    'sphinx.ext.mathjax',
]

templates_path = ['_templates']
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store']



# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = 'sphinx_rtd_theme'
html_static_path = ['_static']
html_css_files = ['custom.css']
html_js_files = ['new_tab_images.js']

html_theme_options = {
    'prev_next_buttons_location': 'both',
    'style_external_links': False,
    'logo_only': False,
}

# -- Options for intersphinx extension ---------------------------------------
# https://www.sphinx-doc.org/en/master/usage/extensions/intersphinx.html#configuration

intersphinx_mapping = {
    'python': ('https://docs.python.org/3', None),
}
