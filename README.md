# fintl

This project is an AI experiment. The code in this repository was generated with AI (Opus 4.6) and is a test. 
Do not use this.

## Overview

`fintl` is a Fortran library implementing molecular integral routines for restricted Hartree-Fock (RHF) calculations. It provides overlap, kinetic energy, nuclear attraction, and electron repulsion integral (ERI) evaluation over Cartesian Gaussian basis functions.

## Building

Requires `gfortran` (Fortran 2008 standard).

```sh
make        # build the shared library and test executable
make lib    # build only the shared library (librhf.so)
make test   # build only the test executable
make clean  # remove build artifacts
```

The shared library `librhf.so` is suitable for FFI use from Python, Java, etc.

## Project Structure

```
src/
  precision.f90   - Floating-point precision constants
  boys.f90        - Boys function evaluation
  basis.f90       - Basis set / shell data types
  overlap.f90     - Overlap integrals
  kinetic.f90     - Kinetic energy integrals
  nuclear.f90     - Nuclear attraction integrals
  eri.f90         - Electron repulsion integrals
  integrals.f90   - Top-level integral driver
  main.f90        - Test harness
```
