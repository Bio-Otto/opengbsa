Installation
============

OpenGBSA is distributed as two conda packages for Linux (x86-64) and macOS
(Apple Silicon), and as a Python wheel that pip installs. Its energy
calculation needs no AmberTools. The tests run on Python 3.10, 3.11, 3.12, 3.13
and 3.14, and for the Native Mode core also on Python 3.15.

1. Requirements
---------------

* **Operating system:** Linux x86-64 or macOS on Apple Silicon. Windows is not
  supported natively.
* **Conda:** `Miniforge <https://github.com/conda-forge/miniforge>`_ is
  recommended. Miniconda and Mamba work as well.
* **GPU (optional):** an NVIDIA GPU with a recent driver for the CUDA platform,
  or any OpenCL device. Without a GPU, OpenGBSA runs on the CPU.

2. Install the package
----------------------

Create an environment with OpenGBSA from the ``bio-otto`` and ``conda-forge``
channels. The command below installs the version this documentation describes:

.. parsed-literal::

    conda create -n opengbsa -c bio-otto -c conda-forge python=3.12 opengbsa=\ |release|
    conda activate opengbsa

Leave out ``=``\ |release| to install the latest release. Any Python from 3.10
to 3.14 works. On Python 3.15 only ``opengbsa-base`` exists so far: conda-forge
has no Python 3.15 builds of OpenFF, MDAnalysis and ProLIF yet.

There are two packages:

.. list-table::
   :header-rows: 1
   :widths: 20 50 30

   * - Package
     - Contents
     - Size on Linux, Python 3.12
   * - ``opengbsa-base``
     - Native Mode: Amber, GROMACS, CHARMM/NAMD and OpenMM inputs, the
       decomposition, the entropy methods and the reports. OpenMM, MDTraj,
       ParmEd, NumPy, SciPy, pandas and the plotting libraries.
     - 1.4 GB, 133 packages
   * - ``opengbsa``
     - ``opengbsa-base`` plus Coordinate Mode (OpenFF, openmmforcefields,
       RDKit, and AmberTools' ``sqm`` for AM1-BCC charges) and the interaction
       analysis (ProLIF, MDAnalysis, Biopython)
     - 4.3 GB, 284 packages

OpenFF needs PyTorch, which OpenGBSA does not use. On a machine with an NVIDIA
GPU conda may choose PyTorch's CUDA build, which makes the ``opengbsa``
environment about 11 GB; add ``"pytorch=*=cpu*"`` to the ``conda create``
command to avoid it. Use ``opengbsa-base`` when every input comes with the
topology of the simulation:

.. parsed-literal::

    conda create -n opengbsa -c bio-otto -c conda-forge python=3.12 opengbsa-base=\ |release|

**With pip.** The same Native Mode core installs with pip from the wheel
attached to each GitHub release (OpenGBSA is not on PyPI). The extras in
brackets add the optional parts:

.. parsed-literal::

    pip install "opengbsa[tpr] @ https://github.com/Bio-Otto/opengbsa/releases/download/v\ |release|/opengbsa-\ |release|-py3-none-any.whl"

Without ``[tpr]`` pip installs Native Mode alone; ``[tpr]`` adds GROMACS
``.tpr`` input (Linux) and ``[analysis]`` ProLIF, MDAnalysis and Biopython.
Small-molecule ligands in Coordinate Mode need openmmforcefields and, for
AM1-BCC charges, AmberTools' ``sqm``. Neither is on PyPI, so the
``[coordinate]`` and ``[all]`` extras cannot be installed with pip; use the
``opengbsa`` conda package for Coordinate Mode with small-molecule ligands.

pip builds ParmEd from source, which needs a C compiler, and on Python 3.10
and 3.11 also MDTraj. For a GPU, install OpenMM's CUDA platform with
``pip install "openmm[cuda12]"``.

3. Check the installation
-------------------------

Three commands check that OpenGBSA and OpenMM work:

.. code-block:: bash

    opengbsa --version
    opengbsa --check-deps
    python -m openmm.testInstallation

``opengbsa --version`` prints the version. ``opengbsa --check-deps`` imports
every dependency, lists the optional ones with the feature each enables, and
ends with ``All required dependencies are available.``
``python -m openmm.testInstallation`` lists the OpenMM platforms that work on
this machine, for example ``Reference``, ``CPU``, ``CUDA`` and ``OpenCL``, and
checks that they compute the same forces.

4. GPU setup
------------

OpenGBSA uses the fastest platform that works: CUDA, then OpenCL, then CPU. A
requested platform that cannot be used is replaced by the next one, and the log
says so in a line that starts with ``PLATFORM FALLBACK``. Set
``platform_settings.strict_platform: true`` to make this an error instead.

**CUDA runtime and driver.** The CUDA platform needs a CUDA runtime that the
NVIDIA driver supports. Conda may install a newer runtime than the driver can
load. ``nvidia-smi`` shows the highest CUDA version the driver supports, top
right. Pin the runtime to that version, for example 12.9:

.. code-block:: bash

    nvidia-smi
    conda install -n opengbsa -c conda-forge "cuda-version=12.9"
    python -m openmm.testInstallation      # CUDA should now pass

**OpenCL** needs no CUDA runtime and also runs on non-NVIDIA GPUs.
**Several GPUs:** OpenGBSA uses the first visible device. Choose another with
``CUDA_VISIBLE_DEVICES``, for example ``CUDA_VISIBLE_DEVICES=1 opengbsa config.yaml``.

5. Optional components
----------------------

* **GROMACS .tpr input** uses `TprParser <https://pypi.org/project/TprParser/>`_
  (GPL-3.0). Both conda packages include it on Linux for Python 3.10 to 3.14
  and on macOS for Python 3.10, the only version for which a macOS build of
  TprParser exists. TprParser has no Python 3.15 build yet. With pip, ``opengbsa[tpr]`` installs it on Linux. A
  GROMACS ``.top`` works without it.
* **PyMOL** opens the hot-spot script that the per-residue decomposition
  writes: ``conda install -c conda-forge pymol-open-source``.
* **pytest** runs the unit tests (see :doc:`testing`):
  ``conda install -c conda-forge pytest``.

6. Install from source
----------------------

To run the tests or change the code, clone the repository and install it in
editable mode into an environment with the dependencies of the ``opengbsa``
package:

.. parsed-literal::

    git clone https://github.com/Bio-Otto/opengbsa.git
    cd opengbsa
    git checkout v\ |release|
    conda create -n opengbsa-dev -c conda-forge python=3.12 "openmm>=8.5.1,<8.7" \\
        "mdtraj>=1.10" parmed numpy scipy pandas matplotlib-base seaborn-base \\
        pyyaml plotly pooch openff-toolkit openmmforcefields rdkit prolif \\
        mdanalysis biopython "setuptools<81" pytest
    conda activate opengbsa-dev
    pip install --no-deps --only-binary=:all: tprparser    # Linux, for .tpr input
    pip install --no-deps -e .
    opengbsa --version

7. Uninstall
------------

.. code-block:: bash

    conda env remove -n opengbsa
