[![codecov](https://codecov.io/gh/ispg-group/openfms/graph/badge.svg?token=H1IEDF52ZX)](https://codecov.io/gh/ispg-group/openfms)
[![Fortitude](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/PlasmaFAIR/fortitude/main/docs/assets/badge/v0.json)](https://github.com/PlasmaFAIR/fortitude)

# OpenFMS: ab initio multiple spawning code

This is an open-source version of the FMS90 code by Todd Martínez et al

The code is based on the `FMS-TeraChem-Simple` branch, and has been significantly pruned and refactored.
It currently contains the MPI interface to TeraChem and various analytical (toy) potentials.

## Installation

To compile the code and run the test suite, the following sequence should work on a typical unix machine with GCC toolchain intalled.

```console
./configure.sh
make -j
make unittest
make test
```

Note: The `configure.sh` script is very barebones, you might need to tweak the CONFIGFMS file that it generates.

In the default (`zero`) compilation target, only the analytical model potentials are available.

To compile with TeraChem interface, run:

```console
./configure.sh tc
```

In this case, the compiler needs to be changed to `mpif90` using the MPI implementation
that is matching the version that was used to compile TeraChem (typically MPICH or IntelMPI).
To compile MPICH, we recommend using the included `.github/install_mpich.sh` script.
Note that MPICH version >=4.0 is strongly encouraged as earlier versions
contained bugs that were affecting the TeraChem interface.


### Running simulations using TeraChem interface

The current interface with TeraChem utilizes the MPI protocol
to connect the OpenFMS and TeraChem processes. It is crucial that both TeraChem and OpenFMS are compiled
with the same MPI library. Even then, succesfully establishing the connection between the two processes
might be tricky. We highly recommend using the provided `run_fms_tc.sh` script for this purpose.

### CMake support
CMake can build the default standalone analytical-potential backend:

```console
# Configure
cmake -S . -B build
# Compile
cmake --build build -j
# Run tests
ctest --test-dir build --output-on-failure
```

To build OpenFMS with the LibNDI backend, install LibNDI first and then point
CMake at the LibNDI installation:

```console
# Configure
cmake -S . -B build-libndi -DOPENFMS_BACKEND=libndi -DCMAKE_PREFIX_PATH=/path/to/libndi/install
# Compile
cmake --build build-libndi -j
# Run tests, including LibNDI-labelled integration tests
ctest --test-dir build-libndi --output-on-failure
```

If CMake cannot find LibNDI, pass the package directory directly instead:

```console
cmake -S . -B build-libndi -DOPENFMS_BACKEND=libndi -Dlibndi_DIR=/path/to/libndiConfig.cmake
```

OpenFMS and LibNDI should be built with compatible Fortran compilers and
runtime libraries.

For an Accelerate-backed LibNDI installation on macOS, add
`-DCMAKE_BUILD_TYPE=Release` to the configure command. The default GNU debug
build enables floating-point traps for division by zero and overflow, which
can interrupt Accelerate's LAPACK eigenvalue routines during eT calculations.

## Development

Please see the [Contribution Guide](CONTRIBUTING.md).
