============
Installation
============

Prerequisites
=============

Before you install IFU Analyzer, you need:

- **Python**: 3.13
- **Conda**: Conda installs Python 3.13 for you in a separate environment. If you do not have Conda, install
  Miniconda
- **Git**: Git installs the application with pip, or clones the repository and gets updates
- **Computer**: 64-bit, with Windows, Linux (Intel or AMD processor), or macOS (Intel or Apple Silicon).
  Linux on an ARM processor is not supported, because PyQt5 has no files for it

Two Ways to Install
===================

- **pip**: Use this to run the application, and to use the API from your own scripts and notebooks
- **A copy of the repository**: Use this if you also want the sample cubes

**Important**: IFU Analyzer needs specific versions of its packages. Install it in its own Conda
environment. Then these versions do not change your other projects.

Install with pip
================

Git must be on your computer (see *Download the Repository* below). Create a new environment, then install
the application:

.. code-block:: bash

   conda create -n ifu-analyzer python=3.13
   conda activate ifu-analyzer
   pip install git+https://github.com/ilariapascucci/IFU-Analyzer

Start the application:

.. code-block:: bash

   ifu-analyzer

The command works in any folder, but only in the environment where you installed the application. In each new
terminal, activate that environment first. If you do not, the terminal does not find the command:

.. code-block:: bash

   conda activate ifu-analyzer
   ifu-analyzer

You can also use the API in this environment, from any folder. ``from cube_explorer import api`` works in
``python``, in your scripts, and in notebooks. For a notebook, select the ``ifu-analyzer`` environment as its
kernel. A pip installation does not include the sample cubes.

The application does not tell you about new versions, and it does not update itself. To update, activate the
environment and run these two commands. The first command gets the newest code. The second command updates
each library whose required version changed. ``pip install --upgrade`` alone can keep the old code without a
message, if the version number of the application did not change.

.. code-block:: bash

   pip install --upgrade --force-reinstall --no-deps git+https://github.com/ilariapascucci/IFU-Analyzer
   pip install git+https://github.com/ilariapascucci/IFU-Analyzer

To see your version, for example when you report a problem, run ``pip show ifu-analyzer`` in the
environment.

To remove the application, delete the environment. The downloaded HITRAN lines stay in the folder
``.ifu-analyzer`` in your home folder until you delete it. The folder is hidden on macOS and Linux. In the
macOS Finder, press Command+Shift+Period to see it.

Install from a Copy of the Repository
=====================================

1. Download the Repository
---------------------------

Option A: Use Git. This is recommended, because Git lets you get updates.

1. If Git is not on your computer, install it:

   - **macOS:** ``brew install git``
   - **Windows:** download the installer from https://git-scm.com
   - **Linux:** use your package manager, for example ``sudo apt install git``

2. Go to the folder where you want the ``IFU-Analyzer`` folder. Then clone the repository:

   .. code-block:: bash

      git clone https://github.com/ilariapascucci/IFU-Analyzer.git
      cd IFU-Analyzer

Option B: Download a ZIP file.

- Go to https://github.com/ilariapascucci/IFU-Analyzer
- Click "Code", then "Download ZIP"
- Extract the ZIP file
- Open a terminal or command prompt in the extracted folder

A ZIP download cannot update itself. To get a newer version, download the ZIP file again.


2. Create the Environment
------------------------------

Conda installs Python 3.13 for you. You do not need to change the Python on your computer.

.. code-block:: bash

   conda create -n ifu-analyzer python=3.13
   conda activate ifu-analyzer


3. Install the Required Packages
--------------------------------

In that environment, go to the IFU-Analyzer folder and run:

.. code-block:: bash

   pip install -r requirements.txt

This command installs all the packages that IFU Analyzer needs. It can take several minutes. For an exact copy
of the tested environment, install ``requirements-lock.txt`` instead.


4. Start the Application
--------------------------

.. code-block:: bash

   python main.py

The main window opens.


Updating IFU Analyzer
=====================

For a pip installation, see *Install with pip* above.

If you cloned the repository with Git, get the latest version before you run the application:

.. code-block:: bash

   cd IFU-Analyzer
   git pull

``git pull`` downloads the latest version of your current branch from GitHub.

If ``requirements.txt`` changed, run ``pip install -r requirements.txt`` again.


Using Your Data
===============

IFU Analyzer reads FITS files from these instruments:

- **MUSE** (VLT): 3D spectral cubes
- **MIRI** (JWST): mid-infrared cubes
- **NIRSpec** (JWST): near-infrared data

To load data:

1. Click **Load Cube** at the top of the window
2. Select your ``.fits`` file

The application then finds the instrument.


Common Issues
=============

See also the FAQ and the user guide.

- **Command or module not found**: Activate the environment: ``conda activate ifu-analyzer``. If you use a
  copy of the repository, make sure that you are in its folder. Also make sure that you ran
  ``pip install -r requirements.txt``
- **Import error**: Make sure that the environment has Python 3.13: ``python --version``
- **The window does not open**: Make sure that all the packages installed without errors
- **The application does not read the file**: Make sure that the file is from MUSE, MIRI, or NIRSpec. The
  header must include the ``INSTRUME`` or ``TELESCOP`` keyword, which the application uses to find the
  instrument. The application does not load a file without a known keyword
- **"Failed building wheel" for llvmlite or numba**: pip tried to build a package from source code. Run
  ``python -m pip install --upgrade pip``. Make sure that ``python --version`` shows 3.13, then install again
- **Older llvmlite and numba on an Intel Mac**: This is correct. The newest versions have no files for Intel
  Macs
- **"No matching distribution found for PyQt5" on Linux**: The computer has an ARM processor, which is not
  supported
- **Slow program on an Apple Silicon Mac**: Run ``python -c "import platform; print(platform.machine())"``. If
  it shows ``x86_64``, conda runs under Rosetta. The application works, but a conda for Apple Silicon (for
  example Miniforge) is faster


Next Steps
==========

1. Start the application: ``ifu-analyzer``, or ``python main.py`` from a copy of the repository
2. Read the :doc:`user_guide/index`
3. Load your first data file
