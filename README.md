# Sparse Triangular Solver

## Goals
Solution of sparse lower triangular systems.

## Current state
Checking the environement of C++17.

## Requeriments
-Compiler supporting C++17
-CMake ≥ 3.20

## Environment Verification

### Local: macOS / Apple M2

- Editor: Visual Studio Code
- Git: 2.45.1
- Compiler: Apple Clang 21.0.0
- CMake: 4.1.2
- C++17 configuration, build, and execution verified.
- A clean build was also successful.
- The standard-check program prints `201703`.

### Remote: RWTH HPC

- Login node: `login23-1.hpc.itc.rwth-aachen.de`
- Operating system: Rocky Linux 9.8
- Git: 2.52.0
- Compiler used: GCC 13.3.0 (`g++`)
- Additional compiler available: Clang 21.1.8
- CMake: 3.31.8
- SSH access with a service password and two-factor authentication verified.
- C++17 configuration, build, and execution verified.
- The standard-check program prints `201703`.

### GPU / CUDA: Pending Verification

As of November 29, 2026, the RWTH status portal reports that
`login23-g-1.hpc.itc.rwth-aachen.de` is unavailable.
Connection attempts from both macOS and `login23-1` were unsuccessful.

GPU visibility, CUDA compiler availability, and CUDA program execution
have not yet been verified. This does not block CPU development.

Next step: retry after service recovery or investigate GPU access
through Slurm.

### Stage 01 Status

Local and remote CPU environments are verified.
GPU/CUDA verification remains an open item.
