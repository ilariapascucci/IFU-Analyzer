============
Installation
============

Prerequisites
=============

Before installing IFU Analyzer, you need:

- **Python**: 3.13. The pinned versions in ``requirements.txt`` are tested on 3.13.
  Python 3.11 fails at the install step. If you do not have 3.13, use Conda (Step 0 below).
- **Conda** (recommended): Installs Python 3.13 for you, in a separate environment
- **Git** (recommended): To clone the repository and to get updates
- **Operating System**: Windows, macOS, or Linux

Two Ways to Install
===================

- **pip**: to run the program, and to use the API from your own scripts and notebooks
- **A copy of the repository**: if you also want the sample cubes and the documentation, or if you want
  to change the code

**Important**: IFU Analyzer requires specific versions of packages to avoid compatibility issues.
Creating a dedicated environment (via conda or ``venv``) is strongly recommended.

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

In a script or a notebook that uses this environment, ``from cube_explorer import api`` works in any
folder. A pip installation does not include the sample cubes or the documentation.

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
``.ifu-analyzer`` in your home folder until you delete it.

Install from a Copy of the Repository
=====================================

Step 0 (Recommended): Create an Isolated Environment
------------------------------------------------------------

Creating a dedicated environment before installing anything keeps IFU Analyzer's
dependencies separate from your system Python. Pick one:

**Option A: Conda** (recommended)

Conda installs Python 3.13 for you. You do not need to change the Python on your computer.

.. code-block:: bash

   conda create -n ifu-analyzer python=3.13
   conda activate ifu-analyzer

**Option B: venv** (Python 3.13 must already be installed; activation differs by platform)

*Windows:*

.. code-block:: bat

   python -m venv venv
   venv\Scripts\activate

*macOS / Linux:*

.. code-block:: bash

   python3 -m venv venv
   source venv/bin/activate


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

   After the clone, you are on the ``main`` branch.

3. To switch to a different branch, run:

   .. code-block:: bash

      git checkout <branch-name>

Option B: Download ZIP file

- Go to https://github.com/ilariapascucci/IFU-Analyzer
- Click "Code" → "Download ZIP"
- Extract the ZIP file
- Open a terminal/command prompt in the extracted folder

A ZIP download cannot update itself. To get a newer version, download the ZIP file again.


2. Install Required Packages
------------------------------

From the IFU-Analyzer folder, run:

.. code-block:: bash

   pip install -r requirements.txt

This installs all dependencies needed to run IFU Analyzer. It can take several minutes.

Optional: ``pip install -e .`` also installs this copy as a package. Then the ``ifu-analyzer`` command and
``from cube_explorer import api`` work in any folder, and they use the files of your copy.


3. Launch the Application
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

1. Click **Open Cube** at the top of the window
2. Select your .fits file
3. The application will auto-detect the instrument type

For organizing your data, create a ``data/`` folder in the IFU-Analyzer directory.


Common Issues
=============

Check the FAQ or user guide for help.

**Quick fixes:**

- **Module not found**: Make sure you're in the correct folder and ran ``pip install -r requirements.txt``
- **Import error**: Verify that Python 3.13 is installed: ``python --version``
- **Window won't open**: Check that all packages installed successfully
- **App not reading the file**: Make sure the FITS file is from one of the three supported instruments (MUSE, MIRI, or NIRSpec) and that its header includes the ``INSTRUME`` or ``TELESCOP`` keyword IFU Analyzer uses to auto-detect the instrument. Files without a recognized keyword, or from other instruments, won't load.


Next Steps
==========

1. Start the application: ``ifu-analyzer``, or ``python main.py`` from a copy of the repository
2. Explore :doc:`user_guide/index` for features and tutorials
3. Load your first data file!
