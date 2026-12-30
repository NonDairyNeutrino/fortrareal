# fortrareal

A distributed, GPU-based implementation of the Parareal algorithm for solving initial-value problems in parallel, written in modern Fortran with CUDA Fortran and MPI.

> **Status:** design stage. The solver is not implemented yet. This page describes the intended design; see [docs/design.md](docs/design.md) for the details.

## What it solves

Second-order, coupled systems of bodies in three dimensions:

    x'' = f(t, x, v),    x(t0) = x0,    v(t0) = v0

This covers gravitational N-body problems, charged particles in electromagnetic fields, and damped or driven systems. The design suits a small number of bodies integrated over many time steps.

## How it works

[Parareal](https://parallel-in-time.org/methods/) splits the time interval into slices and solves them in parallel:

1. A cheap, coarse integrator estimates the state at the start of every slice.
2. An accurate, fine integrator propagates all slices in parallel.
3. A serial sweep uses the fine results to correct the estimates.
4. Steps 2 and 3 repeat until the solution stops changing.

fortrareal spreads this work over MPI ranks:

- **One director** runs the coarse sweep on a CPU, checks convergence and holds the solution.
- **One worker per GPU** runs the fine integrator, with each GPU thread propagating one time slice.

## Defining a problem

You describe your system in a Fortran module named `problem`, in a `.cuf` file, which is compiled together with the library. You don't need to write any GPU kernels. This example is three equal masses under Newtonian gravity:

```fortran
module problem
  use kinds, only: wp, SYMP_EULER, RK4
  implicit none

  integer,  parameter :: nbodies = 3
  real(wp), parameter :: mass(nbodies) = [1.0_wp, 1.0_wp, 1.0_wp]

  integer, parameter :: coarse_integrator = SYMP_EULER
  integer, parameter :: fine_integrator   = RK4

contains

  ! Newtonian gravity with G = 1
  attributes(host, device) subroutine acceleration(t, x, v, a)
    real(wp), value       :: t
    real(wp), intent(in)  :: x(3, nbodies), v(3, nbodies)
    real(wp), intent(out) :: a(3, nbodies)
    real(wp) :: r(3), d2
    integer  :: i, j

    a = 0.0_wp
    do i = 1, nbodies
      do j = 1, nbodies
        if (i == j) cycle
        r  = x(:, j) - x(:, i)
        d2 = r(1)**2 + r(2)**2 + r(3)**2
        a(:, i) = a(:, i) + mass(j) * r / (d2 * sqrt(d2))
      end do
    end do
  end subroutine acceleration

end module problem
```

`attributes(host, device)` compiles the routine for both the CPU and the GPU. Declare constants such as masses as `parameter`s so that GPU code can read them.

The time interval, initial state, number of slices, fine steps per slice and tolerance are set at run time. The solver returns plain arrays of times, positions and velocities on the director. It can also save checkpoints and restart from them.

Calculations use 32-bit floats by default, because consumer GPUs are much faster with them than with 64-bit. The precision is set by the constant `wp` in the `kinds` module. Write constants as `1.0_wp` so that they follow it.

## Integrators

The coarse and fine integrators are chosen at compile time:

| Integrator | Order | Notes |
|---|---|---|
| Euler | 1 | |
| Symplectic Euler | 1 | |
| Velocity Verlet | 2 | |
| RK4 | 4 | Best choice for velocity-dependent forces |
| Yoshida-4 | 4 | Drops to first order if forces depend on velocity |

To add another, edit the library source or open a pull request.

## Requirements

- The [NVIDIA HPC SDK](https://developer.nvidia.com/hpc-sdk), which includes `nvfortran` and a CUDA-aware MPI
- [CMake](https://cmake.org/)
- One or more NVIDIA GPUs to run the solver; compiling doesn't need one

## Building

Put the SDK's compiler and MPI on your `PATH`, then configure and build:

```bash
SDK=/opt/nvidia/hpc_sdk/Linux_x86_64/26.11   # adjust to your install
export PATH=$SDK/comm_libs/hpcx/bin:$SDK/compilers/bin:$PATH

FC=nvfortran cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug
cmake --build build --target free
mpirun -n 2 build/free
ctest --test-dir build --output-on-failure
```

Each problem is a file `app/problems/<name>.cuf`, built as its own executable, `build/<name>`. To add one, create the file; CMake finds it on the next `cmake --build build`, which builds them all. To use `--target` with a new problem, configure again first.

`Debug` checks array bounds in `.f90` files and prints tracebacks. CUDA Fortran (`.cuf`) files are not bounds-checked. Use `-DCMAKE_BUILD_TYPE=Release` for real runs.

A run needs one more MPI rank than there are GPUs, because the director doesn't use one.

fortrareal is designed to run on clusters managed by SLURM, using `mpirun` inside a batch job. See [Running under SLURM](docs/design.md#running-under-slurm) for a draft batch script.

## Background

fortrareal is the Fortran successor to [PararealGPU.jl](https://github.com/NonDairyNeutrino/PararealGPU.jl), which was developed for the master's thesis [_Scalable Parallel-in-Time Integration for Equations of Motion_](https://github.com/nondairyneutrino/thesis).

## License

[GNU General Public License v3.0](LICENSE)
