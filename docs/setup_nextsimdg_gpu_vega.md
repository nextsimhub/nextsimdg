# Compiling and Running nextsimdg with GPU Support on Vega

This guide describes how to compile the Kokkos-enabled GPU version of nextsimdg and run simulations on Vega.

## 1. Install Dependencies

```bash
sudo apt install netcdf-bin libnetcdf-c++4-dev libboost-all-dev cmake libeigen3-dev
```

Verify Boost:

```bash
dpkg -l | grep libboost
```

## 2. Clone the Kokkos Branch

```bash
git clone --single-branch --branch kokkos https://github.com/nextsimhub/nextsimdg
```

## 3. Install Kokkos

Use Kokkos 5.0.0:

```bash
wget https://github.com/kokkos/kokkos/releases/download/5.0.0/kokkos-5.0.0.zip
unzip kokkos-5.0.0.zip
mv kokkos-5.0.0 nextsimdg/lib/kokkos
rm kokkos-5.0.0.zip
```

## 4. Configure CUDA

```bash
export PATH=/usr/local/cuda/bin:$PATH
export LD_LIBRARY_PATH=/usr/local/cuda/lib64:$LD_LIBRARY_PATH
```

These variables have been added to `~/.bashrc` on Vega.

## 5. Configure OpenMP

```bash
export OMP_PROC_BIND=spread
```

OpenMP 4.5 recommends `spread` for this workflow.

## 6. Dynamics Type

Use **DG1**.

> DG2 will typically exceed GPU memory limits. Be aware that DG1 effectively reduces the model's effective resolution compared to DG2.

## 7. Build nextsimdg

```bash
mkdir build
cd build

cmake .. \
    -D BUILD_TESTS=OFF \
    -D CMAKE_BUILD_TYPE=RELEASE \
    -D WITH_THREADS=ON \
    -D WITH_KOKKOS=ON \
    -D Kokkos_ENABLE_OPENMP=ON \
    -D Kokkos_ENABLE_CUDA=ON

make -j8
```

## 8. Running nextsimdg on Vega

### Avoid SSH Timeouts

Add to `~/.ssh/config`:

```text
Host vega
    HostName vega
    ServerAliveInterval 60
    ServerAliveCountMax 120
```

### Run with screen

Create screen session:

```bash
screen -S run_dg
```

Run model:

```bash
time ../../nextsimdg/build/nextsim --config-file config_Arctic1200m.cfg > output.log 2>&1
```

Detach:

```text
CTRL+A, then D
```

Reconnect:

```bash
screen -r run_dg
```

---

# Full CMake Output

```text
jonhei@vega:~/nextsimdg/build$ cmake .. -D BUILD_TESTS=OFF -D CMAKE_BUILD_TYPE=RELEASE -D WITH_THREADS=ON -D WITH_KOKKOS=ON -D Kokkos_ENABLE_OPENMP=ON -D Kokkos_ENABLE_CUDA=ON

-- The C compiler identification is GNU 13.3.0
-- The CXX compiler identification is GNU 13.3.0
-- Detecting C compiler ABI info
-- Detecting C compiler ABI info - done
-- Check for working C compiler: /usr/bin/cc - skipped
-- Detecting C compile features
-- Detecting C compile features - done
-- Detecting CXX compiler ABI info
-- Detecting CXX compiler ABI info - done
-- Check for working CXX compiler: /usr/bin/c++ - skipped
-- Detecting CXX compile features
-- Detecting CXX compile features - done
-- Found PkgConfig: /usr/bin/pkg-config (found version "1.8.1")
-- Checking for one of the modules 'netcdf-cxx4'
-- Found Python: /usr/bin/python3 (found version "3.12.3") found components: Interpreter
Dynamics is set to DG2
-- Found Boost: /usr/lib/x86_64-linux-gnu/cmake/Boost-1.83.0/BoostConfig.cmake (found version "1.83.0") found components: program_options log
-- Found OpenMP_C: -fopenmp (found version "4.5")
-- Found OpenMP_CXX: -fopenmp (found version "4.5")
-- Found OpenMP: TRUE (found version "4.5")
No kokkos installation found. Looking for local version in "lib/".
-- Setting default Kokkos CXX standard to 17
-- Kokkos version: 4.7.1
-- The project name is: Kokkos
-- Using internal gtest for testing
-- Compiler Version: 13.0.88
-- kokkos_launch_compiler (/Home/jonhei/nextsimdg/lib/kokkos/bin/kokkos_launch_compiler) is enabled...
-- Using -std=c++17 for C++17 standard as feature
-- CUDA auto-detection of architecture failed with /usr/bin/c++. Enabling CUDA language ONLY to auto-detect architecture...
-- Looking for a CUDA compiler
-- Looking for a CUDA compiler - /usr/local/cuda/bin/nvcc
-- The CUDA compiler identification is NVIDIA 13.0.88
-- Detecting CUDA compiler ABI info
-- Detecting CUDA compiler ABI info - done
-- Check for working CUDA compiler: /usr/local/cuda/bin/nvcc - skipped
-- Detecting CUDA compile features
-- Detecting CUDA compile features - done
-- Detected CUDA Compute Capability 80
-- Setting Kokkos_ARCH_AMPERE80=ON
-- Built-in Execution Spaces:
-- Device Parallel: Kokkos::Cuda
-- Host Parallel: Kokkos::OpenMP
-- Host Serial: NONE
-- Architectures:
-- AMPERE80
-- Found CUDAToolkit: /usr/local/cuda/targets/x86_64-linux/include (found version "13.0.88")
-- Found Threads: TRUE
-- Found TPLLIBDL: /usr/include
-- Found OpenMP_CXX: -fopenmp (found suitable version "4.5", minimum required is "3.0")
-- Found OpenMP: TRUE (found suitable version "4.5", minimum required is "3.0") found components: CXX
-- Using internal desul_atomics copy
-- Experimental mdspan support is enabled
-- Using internal mdspan directory /Home/jonhei/nextsimdg/lib/kokkos/tpls/mdspan/include
-- Kokkos Backends: OPENMP;CUDA

Traceback (most recent call last):
 File "/Home/jonhei/nextsimdg/run/make_init_rect20x30.py", line 1, in <module>
 import netCDF4
ModuleNotFoundError: No module named 'netCDF4'

Traceback (most recent call last):
 File "/Home/jonhei/nextsimdg/run/make_init.py", line 1, in <module>
 import netCDF4
ModuleNotFoundError: No module named 'netCDF4'

Traceback (most recent call last):
 File "/Home/jonhei/nextsimdg/run/make_init_column.py", line 1, in <module>
 from make_init_base import initMaker
 File "/Home/jonhei/nextsimdg/run/make_init_base.py", line 1, in <module>
 import netCDF4
ModuleNotFoundError: No module named 'netCDF4'

Traceback (most recent call last):
 File "/Home/jonhei/nextsimdg/run/make_init_para24x30.py", line 3, in <module>
 import netCDF4
ModuleNotFoundError: No module named 'netCDF4'

Traceback (most recent call last):
 File "/Home/jonhei/nextsimdg/run/make_init_benchmark.py", line 3, in <module>
 from make_init_base import initMaker
 File "/Home/jonhei/nextsimdg/run/make_init_base.py", line 1, in <module>
 import netCDF4
ModuleNotFoundError: No module named 'netCDF4'

-- Configuring done (14.1s)
-- Generating done (2.1s)
-- Build files have been written to: /Home/jonhei/nextsimdg/build
```
