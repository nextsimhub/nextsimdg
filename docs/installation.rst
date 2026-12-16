.. Copyright (c) 2021, Nansen Environmental and Remote Sensing Center

.. raw:: html



Installation
============

First step to install nextSIM-DG is to download this repository :

.. code::

    git clone https://github.com/nextsimhub/nextsimdg.git
    
You will get the main branch of the code, if you need a specific version :

.. code::

    git clone -b v1.0 https://github.com/nextsimhub/nextsimdg.git

It may be easier to use either the docker file (see below), or the ``spack`` installation instructions.


Dependencies
------------

To compile nextSIM-DG, you need to install first some libraries :

  - `NetCDF <https://www.unidata.ucar.edu/software/netcdf/>`_
  - `Boost <https://www.boost.org/>`_
  - `CMake <https://cmake.org/>`_
  - `Eigen <https://eigen.tuxfamily.org/>`_

**Installing dependencies on macOS**

If your package manager is `Homebrew <https://brew.sh/>`_ :

.. code::

        brew install netcdf
        brew install netcdf-cxx
        brew install boost
        brew install cmake
        brew install eigen


**Installing dependencies on a Debian-based Linux distribution (Debian, Ubuntu, etc)**

You must have root privilege :

.. code::

        sudo apt-get update
        sudo apt-get install netcdf-bin libnetcdf-c++4-dev libboost-all-dev cmake git libeigen3-dev
        git clone --branch xios-3.0.6.0 https://gitlab.in2p3.fr/ipsl/projets/xios-projects/xios.git xios
        cd xios
        ./make_xios --arch <your_architecture> --job <number_of_jobs>

There is also a ``--debug`` option to compile in debug mode. For example, to
compile XIOS in debug mode on a Linux operating system and the GCC compiler
using 8 parallel jobs, use:

.. code::

        ./make_xios --arch GCC_LINUX --job 8 --debug

**Installing dependencies via conda**

Install conda via anaconda or miniconda (no root privileges required)

.. code::

        conda create --name nextsimdg
        conda activate nextsimdg
        conda install -c conda-forge netcdf-cxx4
        conda install -c conda-forge eigen
        conda install -c conda-forge boost
        conda install -c anaconda cmake

**Installing dependencies via spack**

``spack`` is a package manager which was designed for HPC software. It is language agnostic and
compiles binaries from source. To install ``spack`` please follow instruction from their
documentation (see `install instructions
<https://spack.readthedocs.io/en/latest/getting_started.html#installation>`_).

In the root directory of the repository there is a ``spack.yaml`` file which can be used to install
all required dependencies. The following command will create a ``spack`` environment (called
``nextsim`` in this example), load the ``spack`` environment and install the dependencies:

.. code::

    spack env create nextsim spack.yaml
    spack env activate nextsim
    spack install

.. note::

    This will install by building from source. This can take a significant amount of time, depending
    on packages available on your machine and how your spack install is configured. If you use a
    clean install of ``spack`` this could take 15-50 minutes on a modern CPU with 4-8 cores. It is
    hard to give an accurate measurement but the idea is to be patient. This only needs to be done
    once however, and then it can be loaded in seconds whenever you need it.

To use the installed dependencies, you will need to load them first. If you are in the same bash
session as the install they will be already loaded, but in future you can use the following command
to activate the environment.

.. code::

    spack env activate nextsim

To unload an environment you can use the handy (and very fun) alias of ``despacktivate``. For more
information on using ``spack`` environments please see `using environments
<https://spack.readthedocs.io/en/latest/environments.html#using-environments>`_.

.. _python-dependencies:

Python dependencies
-------------------

To install the Python dependencies, first ensure that you have a Python
environment set up. You can use ``conda`` or ``virtualenv`` for this purpose. Once
you have created and activated your Python environment, you can install the
required Python packages with
.. code::

        pip install -r requirements.txt

.. note::

   The build system locates the Python interpreter using CMake's ``FindPython``
   module, preferring the interpreter of any active ``conda`` or ``virtualenv``
   environment. If you need to point the build at a specific Python interpreter,
   pass ``-DPython_EXECUTABLE=/path/to/python`` when configuring CMake.

Building nextSIM-DG
-------------------
After all dependencies have been installed, we can build the code with the basic configuration:

.. code-block:: bash

    cd nextsimdg
    cmake -B build -S . -DCMAKE_BUILD_TYPE=Release
    cmake --build build

.. note::

   The build type is set at configure time with ``CMAKE_BUILD_TYPE``
   (`CMake docs <https://cmake.org/cmake/help/latest/variable/CMAKE_BUILD_TYPE.html>`_).
   ``Release`` enables compiler optimizations and is recommended for running
   simulations. Use ``Debug`` instead (``-DCMAKE_BUILD_TYPE=Debug``) when
   developing, e.g. for a build with debug symbols and no optimizations.

The basic build runs on a single CPU core. The following sections describe how to additionally build and run the model with OpenMP threading, on a GPU, or with MPI:

- :ref:`Building with OpenMP <building-with-openmp>`
- :ref:`Building with GPU <building-with-gpu>`
- :ref:`Building with MPI <building-with-mpi>`

How to run the model once it is built is described in the :doc:`Getting Started <getting_started>` guide.

Configuring the dynamics
------------------------
The dynamics for nextSIM-DG are chosen at the point of configuring CMake. This is in contrast to most of the model configuration, which is done at model run time. The dynamics are set through the configuration option ``DynamicsType``. The available options for the dynamics are

* ``DG1``: First order discontinuous Galerkin dynamics on a 2D rectangular grid. Advection calculations are performed with 3 DG components.

  * This is the default option if no other option is provided to CMake.

* ``DG2``: Second order discontinuous Galerkin dynamics on a 2D rectangular grid. Advection calculations are performed with 6 DG components.

The syntax for choosing the dynamics via CMake is the standard method of providing options to CMake. For example, to compile the model with second order discontinuous Galerkin dynamics (``DG2``), the CMake command line with the dynamics argument would be

.. code::

        cmake -B build -S . -DDynamicsType=DG2

.. _building-with-openmp:

Building with OpenMP
--------------------
To enable OpenMP threading on the CPU, additionally configure with ``WITH_THREADS=ON``:

.. code-block:: bash

    cmake -B build -S . -DCMAKE_BUILD_TYPE=Release -DWITH_THREADS=ON
    cmake --build build

The number of OpenMP threads used at run time can be controlled with the standard ``OMP_NUM_THREADS`` environment variable. See :ref:`Running the model <running-the-model>` for how to run the model.

.. _building-with-gpu:

Building with GPU
-----------------
The GPU version of nextSIM-DG uses `Kokkos <https://github.com/kokkos/kokkos>`_ to support different devices. In principle, every target that Kokkos supports should work for nextSIM-DG as well. However, development and testing is mostly done with the CUDA backend, so expect more friction when targeting non NVIDIA GPUs. The library can be acquired through a package manager, e.g.

.. code-block:: bash

    sudo apt-get install kokkos

In case that no suitable version of Kokkos is available on the system, a `copy <https://github.com/kokkos/kokkos/releases>`_ of the library can be placed in ``lib/kokkos``.
To build with GPU support, it is necessary to enable both the feature itself and an appropriate `kokkos backend <https://kokkos.org/kokkos-core-wiki/get-started/configuration-guide.html>`_:

.. code-block:: bash

    cmake -B build -S . -DWITH_KOKKOS=ON -DKokkos_ENABLE_CUDA=ON -DWITH_THREADS=ON -DCMAKE_BUILD_TYPE=Release

While it is currently not possible to use Kokkos and MPI together, OpenMP (``WITH_THREADS``) can be enabled to run modules that have not been ported to the device in parallel on the CPU. The OpenMP backend of Kokkos can be enabled as well, however it will only be used if no device backend is enabled. Same as the device backends, it should be used in concert with the basic OpenMP parallelisation and may have different performance characteristics than ``WITH_THREADS=ON`` alone. If you need to point the build at a specific Python interpreter, see :ref:`Python dependencies <python-dependencies>` .

Single Precision
^^^^^^^^^^^^^^^^
With Kokkos, there is experimental support for single precision, which is controlled by the option

.. code-block:: bash

    cmake -B build -S . -DUSE_SINGLE_PRECISION=ON

When switched on all data and computations use ``float`` instead of ``double``, cutting the memory footprint in half and providing a significant speedup, especially on consumer grade GPUs. This option currently does not work with XIOS or MPI.

.. _building-with-mpi:

Building with MPI
-----------------
To build the code with MPI support, we need to install the respective compiler as well as parallel NetCDF support.

For example, on Debian-based Linux we need to also do:

.. code-block:: bash

    sudo apt-get install libnetcdf-mpi-dev
    sudo apt-get install openmpi-bin libopenmpi-dev

We also need to compile the `domain_decomp` tool following the instructions below (see :ref:`_building-domain-decomp`) and place the executable on the PATH environment variable before starting the neXtSIM_DG build.

The cmake call has to enable MPI support:

.. code-block:: bash

    cmake -B build -S . -DENABLE_MPI=ON -DCMAKE_BUILD_TYPE=Release

You might need to tell cmake which compiler to use, e.g.

.. code-block:: bash

    cmake -B build -S . -DCMAKE_CXX_COMPILER=/usr/bin/mpicxx -DENABLE_MPI=ON -DCMAKE_BUILD_TYPE=Release

OpenMP threading can additionally be enabled per MPI rank by adding ``-DWITH_THREADS=ON`` (hybrid MPI+OpenMP); the number of threads per rank is then controlled with the ``OMP_NUM_THREADS`` environment variable.

.. _building-domain-decomp:

Building domain_decomp
^^^^^^^^^^^^^^^^^^^^^^
NextSIM-DG uses the ``domain_decomp`` library for generating domain decompositions for MPI parallel simulations. This library is included in the ``nextsimdg`` repository as a submodule, so you need to initialize and update the submodule before building it (using the MPI compilers as shown above if your MPI library is installed in a non-standard location). You can do this with the following commands:

.. code-block:: bash

    cd nextsimdg
    git submodule init
    git submodule update
    cd domain_decomp
    cmake -B build -S . -DCMAKE_BUILD_TYPE=Release
    cmake --build build

If CMake cannot find Zoltan automatically, point it at the Spack environment view with ``-DZoltan_ROOT``, which ``find_package(Zoltan)`` searches with high priority:

.. code-block:: bash

    cmake -B build -S . -DCMAKE_BUILD_TYPE=Release -DZoltan_ROOT=$(spack location -e)/.spack-env/view

The ``domain_decomp`` library is not required to build the nextSIM-DG model but it is required for running the MPI tests and for generating domain decompositions for application case studies. For basic usage of the ``decomp`` executable to generate a partition file, and for running neXtSIM-DG with MPI, see :ref:`Running with MPI <running-with-mpi>` . For more detailed guidance on the tool, including its command-line options (e.g. the grid dimension labels and the number of MPI processes), see the `domain_decomp repo <https://github.com/nextsimhub/domain_decomp>`__ .

Using Dockerfiles for Development or Production Runs
----------------------------------------------------

In the ``Dockerfiles`` directory two ``Dockerfiles`` are provided.

- ``Dockerfile.devenv`` - This is the ``Dockerfile`` used to build the development image (``ghcr.io/nextsimhub/nextsimdg-dev-env``), that is
  used in the GitHub CI.
- ``Dockerfile.production`` - This ``Dockerfile`` is based off of the development image and it
  additionally installs ``nextsim`` so that you can run on any machine with ``docker`` installed.

Development Dockerfile
^^^^^^^^^^^^^^^^^^^^^^

A development image is provided on the nextsimhub `GitHub container registry
<https://github.com/orgs/nextsimhub/packages>`_ because it is needed for the CI.

If in future, this needs to be replaced. Please see `instructions
<https://docs.github.com/en/packages/working-with-a-github-packages-registry/working-with-the-container-registry>`_
on the GitHub website.

To build the docker image, please use these instructions:

.. code-block:: console

    docker build --file Dockerfile.devenv . -t ghcr.io/nextsimhub/nextsimdg-dev-env:latest

.. note::
   The formatting of the image name **is important**. The format is
   ghcr.io/NAME_OF_REPOSITORY/NAME_OF_IMAGE:TAG

If you want to test or use the image locally, use the following command:

.. code-block:: console

   docker pull ghcr.io/nextsimhub/nextsimdg-dev-env:latest

Production Dockerfile
^^^^^^^^^^^^^^^^^^^^^

The production image is not stored on the nextsimhub `GitHub container registry
<https://github.com/orgs/nextsimhub/packages>`_ because it is not needed for the CI. Users of the
code may be interested in building their own. The instructions are as follows:

.. code-block:: console

   docker build --file Dockerfiles/Dockerfile.production . -t nextsim-production:latest

This will build a local image of the nextsim code. The production ``Dockerfile`` supports additional
build arguments (``--build-arg`` that can be specified at build time). For example, to build with
``MPI`` enabled, using 4 processes to compile, use the following command,

.. code-block:: console

   docker build --file Dockerfiles/Dockerfile.production --build-arg mpi=ON --build-arg jobs=4 . -t nextsim-production:latest

For a full list of options, please see ``Dockerfile.production``. By default ``MPI`` and ``xios``
options are disabled and the number of build jobs is 1.

.. _running-tests:

Running Tests
-------------

After building the code, you can run the tests provided with the repository using `ctest`. This ensures that the installation and build process was successful.

To run all tests, execute:

.. code-block:: console

    ctest --test-dir build

If you want to see more detailed output for each test, use the `-V` option:

.. code-block:: console

    ctest --test-dir build -V

If you want to run a subset of tests, you can use the `-R` option with a regular expression to match the test names. For example, to run only the tests related to `XIOS`, use:

.. code-block:: console

    ctest --test-dir build -R Xios

MPI-parallel tests are only registered when the model is built with ``-DENABLE_MPI=ON`` (see :ref:`Building with MPI <building-with-mpi>`). Their names end in ``_MPI<n>``, where ``<n>`` is the number of MPI ranks, and they are launched through ``mpirun`` by ``ctest``. To run only these tests, use:

.. code-block:: console

    ctest --test-dir build -R MPI

The partition files needed by the MPI tests are generated automatically at build time by running the ``decomp`` executable (see :ref:`Building domain_decomp <building-domain-decomp>`), so the ``domain_decomp`` submodule must be built as well.

For more information on `ctest` options, you can refer to the official `ctest` documentation.

Building the Documentation (Locally)
------------------------------------

If you would like to build the documentation locally, follow the instructions below.

A Dockerfile is provided in the ``Dockerfiles`` directory to build the documentation i.e., ``Dockerfile.sphinx``.

To build the docker image run the following command from the root of the repository:

.. code-block:: console

    docker build --file Dockerfiles/Dockerfile.sphinx . -t nextsim-docs:latest

This should create a local docker image called ``nextsim-docs:latest``.

To build the documentation, run the following command from the root of the repository:

.. code-block:: console

    docker run --rm -v $PWD:/docs nextsim-docs:latest

Optionally, you can specify the number of jobs to use for building the documentation. For example, to use 4 jobs, run:

.. code-block:: console

    docker run --rm -v $PWD:/docs nextsim-docs:latest 4

Finally, to view the built documentation, open the file ``docs/_build/html/index.html`` in your web browser e.g.,

.. code-block:: console

    xdg-open docs/_build/html/index.html  # Linux
    open docs/_build/html/index.html      # MacOS
    start docs\_build\html\index.html     # Windows

Troubleshooting
---------------

There are often teething problems when following these instructions on different systems, with workarounds/nuances that may need to be applied. This section captures common issues that might arise and their solutions.

**Broken ``ncgen`` in the Spack build recipe**

`spack/spack-packages#7558 <https://github.com/spack/spack-packages/issues/7558>`_ notes that the `ncgen` executable required by the build may not be added to the path when installed via spack.

A workaround is to update ``LD_LIBRARY_PATH`` to add the location of spack packages:

.. code-block:: bash

    export LD_LIBRARY_PATH=$(spack location -e)/.spack-env/view/lib:$LD_LIBRARY_PATH

Note that this particular example puts all Spack libraries on the search path where they may shadow other libraries on the
system. A better alternative would be to specifically at the netcdf directory instead.
