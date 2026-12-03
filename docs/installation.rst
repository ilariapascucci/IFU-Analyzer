============
Installation
============

Prerequisites
=============

Before installing IFU Analyzer, you need:

- **Python**: 3.13
- **Conda**: Installs Python 3.13 for you, in a separate environment. If you do not have it, install
  Miniconda
- **Git**: To install with pip, or to clone the repository and get updates
- **Operating System**: Windows, macOS, or Linux

Two Ways to Install
===================

- **pip**: to run the program, and to use the API from your own scripts and notebooks
- **A copy of the repository**: if you also want the sample cubes and the documentation

**Important**: IFU Analyzer requires specific versions of packages. Install it in its own Conda
environment, so that these versions do not change your other projects.

Install with pip
================

Git must be on your computer (see *Download the Repository* below). Create a new environment, then
install:

.. code-block:: bash

   conda create -n ifu-analyzer python=3.13
   conda activate ifu-analyzer
   pip install git+https://github.com/ilariapascucci/IFU-Analyzer

Start the application:

.. code-block:: bash

   ifu-analyzer

The command works in any folder, but only in the environment where you installed the program. In each new
terminal, activate that environment first. If you do not, the terminal does not find the command:

.. code-block:: bash

   conda activate ifu-analyzer
   ifu-analyzer

You can also use the API in this environment, from any folder: ``from cube_explorer import api`` works in
``python`` and in your scripts. To use it in a notebook, first run ``pip install ipykernel`` in the
environment, then select the ``ifu-analyzer`` environment as the kernel of the notebook. A pip installation
does not include the sample cubes or the documentation.

The program does not tell you when there is a new version, and it does not update itself. To update, activate
the environment and run both commands. The first gets the newest code, and the second gets
any library whose version changed. ``pip install --upgrade`` alone can keep the old code without a
message, when the version number of the program did not change.

.. code-block:: bash

   pip install --upgrade --force-reinstall --no-deps git+https://github.com/ilariapascucci/IFU-Analyzer
   pip install git+https://github.com/ilariapascucci/IFU-Analyzer

To see which version you have, for example when you report a problem, run ``pip show ifu-analyzer`` in the
environment.

To remove the program, delete the environment. Downloaded HITRAN lines stay in the folder
``.ifu-analyzer`` in your home folder until you delete it. The folder is hidden on macOS and Linux. In the
macOS Finder, press Command+Shift+Period to see it.

Install from a Copy of the Repository
=====================================

1. Download the Repository
---------------------------

Option A: Using Git (recommended, because it lets you get updates)

1. Install Git, if it is not on your computer yet:

   - **macOS:** ``brew install git``
   - **Windows:** download the installer from https://git-scm.com
   - **Linux:** use your package manager, for example ``sudo apt install git``

2. Go to the folder where you want the ``IFU-Analyzer`` folder to be created. Then clone the repository:

   .. code-block:: bash

      git clone https://github.com/ilariapascucci/IFU-Analyzer.git
      cd IFU-Analyzer

Option B: Download ZIP file

- Go to https://github.com/ilariapascucci/IFU-Analyzer
- Click "Code" → "Download ZIP"
- Extract the ZIP file
- Open a terminal/command prompt in the extracted folder

A ZIP download cannot update itself. To get a newer version, download the ZIP file again.


2. Create the Environment
------------------------------

Conda installs Python 3.13 for you. You do not need to change the Python on your computer.

.. code-block:: bash

   conda create -n ifu-analyzer python=3.13
   conda activate ifu-analyzer


3. Install Required Packages
------------------------------

From the IFU-Analyzer folder, in that environment, run:

.. code-block:: bash

   pip install -r requirements.txt

This installs all dependencies needed to run IFU Analyzer. It can take several minutes.


4. Launch the Application
--------------------------

.. code-block:: bash

   python main.py

A window should open. You're ready to use IFU Analyzer!


Updating IFU Analyzer
=====================

For a pip installation, see *Install with pip* above.

If you cloned the repository with Git, get the latest version each time before you run the program:

.. code-block:: bash

   cd IFU-Analyzer
   git pull

``git pull`` downloads the latest version of your current branch from GitHub.

If ``requirements.txt`` changed, run ``pip install -r requirements.txt`` again.


Using Your Data
===============

IFU Analyzer accepts FITS files from supported instruments:

- **MUSE** (VLT): 3D spectral cubes
- **MIRI** (JWST): Mid-infrared cubes
- **NIRSpec** (JWST): Near-infrared data

To load data:

1. Click **Load Cube** at the top of the window
2. Select your .fits file
3. The application will auto-detect the instrument type


Common Issues
=============

Check the FAQ or user guide for help.

**Quick fixes:**

- **Command or module not found**: Activate the environment: ``conda activate ifu-analyzer``. From a copy
  of the repository, also make sure that you are in its folder and ran ``pip install -r requirements.txt``
- **Import error**: Verify that the environment has Python 3.13: ``python --version``
- **Window won't open**: Check that all packages installed successfully
- **App not reading the file**: Make sure the FITS file is from one of the three supported instruments (MUSE, MIRI, or NIRSpec) and that its header includes the ``INSTRUME`` or ``TELESCOP`` keyword IFU Analyzer uses to auto-detect the instrument. Files without a recognized keyword, or from other instruments, won't load.


Next Steps
==========

1. Start the application: ``ifu-analyzer``, or ``python main.py`` from a copy of the repository
2. Explore :doc:`user_guide/index` for features and tutorials
3. Load your first data file!
