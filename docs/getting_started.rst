.. Copyright (c) 2021, Nansen Environmental and Remote Sensing Center

.. raw:: html

Getting Started
===============

This short guide explains how to get started with nextsimdg once you have installed it with one of the methods described in the :doc:`Installation <installation>` page.

Simple Example
--------------

To run the simple example you need a configuration file, where the model settings are defined, and a file of the initial state from which to start the simulation.

Configuration file
~~~~~~~~~~~~~~~~~~

The control of nextsimdg is done using configuration files. One or more of these can be specified on the command line using the ``--config-file`` (for a single file) or ``--config-files`` (for several files) options. 

These files specify the configuration of the model, including the start ``model.start``, stop ``model.stop`` and time step ``model.time_step`` values, formatted as dates, and file of the initial state  ``model.init_file``. 

An example of a configuration file ``config_simple_example.cfg`` can be found in the ``run`` directory.

Initial file
~~~~~~~~~~~~

As part of the 0.2.0 release, the model can be operated on a simple example with a rectangular 30x30 grid.  

The initial state file can be generated using the Python script ``make_init.py`` available in the ``run`` directory. Be sure to have installed python and the netCDF4 library (see the :doc:`Installation <installation>` page) and run it with ``python make_init.py``. This generates a file for the initial state ``init_rect30x30.nc`` of the correct format, which is a netCDF file of the correct structure. The desired data can be provided by editing the python script.

An example of a configuration file ``init_rect30x30.nc`` can be found in the ``run`` directory.

.. _running-the-model:

Running the model
~~~~~~~~~~~~~~~~~

All is happenning in the ``run`` directory: you have the configuration file and the initial state file there, you need to make a link to the compiled model ``nextsim``: ``ln -sf ../build/nextsim`` (we assume you already compiled it with one of the methods described in the :doc:`Installation <installation>` page).

To run on multiple CPU threads, see :ref:`Running with OpenMP <running-with-openmp>` below. To run on a GPU, build the model accordingly (see :ref:`Building with GPU <building-with-gpu>`). To run with MPI instead, see :ref:`Running with MPI <running-with-mpi>` below.

With the value of the ``model.init_file`` variable set to the name of the correct initial state file, add the name of the configuration file as a ``config-file`` argument to the command line and execute. 

An example of a launching script ``run_simple_example.sh`` can be found in the ``run`` directory, be sure it is executable (``chmod +x run_simple_example.sh``) before executing it.

The model will produce an output file named ``output.nc``, which contains the result of applying the model physics to the initial state over the specified number of time steps.

.. _running-with-openmp:

Running with OpenMP
~~~~~~~~~~~~~~~~~~~
To run on multiple CPU threads, build the model with ``WITH_THREADS=ON`` (see :ref:`Building with OpenMP <building-with-openmp>`) and set the number of threads with the standard ``OMP_NUM_THREADS`` environment variable. The model is then run as usual:

.. code-block:: bash

    OMP_NUM_THREADS=8 ./nextsim --config-file config_simple_example.cfg

.. _running-with-mpi:

Running with MPI
~~~~~~~~~~~~~~~~
To run the model with MPI you have to have it built with MPI (see :ref:`Building with MPI <building-with-mpi>`, which also covers building the decomposition tool) or use one of the `*_MPI` Dockerfiles. In addition, you will need a partition NetCDF file as created by the `Domain Decomposition tool <https://github.com/nextsimhub/domain_decomp>`_. This partition file has to either be added to the config file (`*.cfg`) by adding the line `partition_file = partition.nc` or provided as an argument to `nextsim`.

An example ``partition.cdl`` file and a ``partition_metadata_2.cdl`` file for the simple example are added to the ``run`` directory. Those can be used to generate the necessary netcdf files by running, for example, ``ncgen partition.cdl -o partition.nc``. You can then run the code with

.. code::

    mpirun -n 1 ./nextsim --config-file config_simple_example.cfg --model.partition_file partition.nc

or

.. code::

    mpirun -n 2 ./nextsim --config-file config_simple_example.cfg --model.partition_file partition_metadata_2.nc
    
, respectively.    

Generating a partition file with decomp
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
To create the partition file for your grid, run the ``decomp`` executable from the ``domain_decomp`` build (see :ref:`Building with MPI <building-with-mpi>`), giving it the grid file and the names of the x and y dimensions in that file (check these with ``ncdump -h <grid file>``). For the simple example grid ``init_rect30x30.nc`` this is:

.. code-block:: bash

    mpirun -n 2 ../domain_decomp/build/decomp -g init_rect30x30.nc -x x_dim -y y_dim

The number of MPI processes used to run ``decomp`` sets the number of partitions. ``decomp`` writes ``partition_mask_<num_mpi_processes>.nc`` (the partitioning as a mask) and ``partition_metadata_<num_mpi_processes>.nc`` (read by neXtSIM-DG as the ``partition_file`` above) to the current working directory. Note that the partition file needs to match the number of processes you want to run neXtSIM-DG with.
For more detailed guidance on the tool and its options (dimension order, land mask, etc.), see `the domain_decomp repo <https://github.com/nextsimhub/domain_decomp>`__ .

Any configuration file can be run this way, for example the benchmark case ``config_benchmark.cfg``, as long as a partition file matching its grid and number of processes is provided (generate one with the decomposition tool as described above). The test suite also includes MPI-parallel tests, which are run with ``ctest`` as described in :ref:`Running Tests <running-tests>` .

Running with MPI and OpenMP (hybrid)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
For hybrid MPI+OpenMP runs, build with both ``-DENABLE_MPI=ON`` and ``-DWITH_THREADS=ON`` (see :ref:`Building with MPI <building-with-mpi>`). Each MPI rank then uses ``OMP_NUM_THREADS`` threads, and the model is launched with ``mpirun`` exactly as above:

.. code-block:: bash

    OMP_NUM_THREADS=4 mpirun -n 2 ./nextsim --config-file config_simple_example.cfg --model.partition_file partition_metadata_2.nc

