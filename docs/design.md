# fortrareal design

Status: updated 2026-12-26. The skeleton is in place: the `parareal_solve` loop runs over MPI with stubs for the sweep, scatter, fine propagation, gather and convergence test.

## Purpose

fortrareal solves second-order initial-value problems in parallel in time, using the Parareal algorithm on multiple GPUs across multiple machines. It targets coupled N-body systems:

    x'' = f(t, x, v),    x(t0) = x0,    v(t0) = v0

where `x` and `v` hold a 3D vector for each body.

It is a Fortran successor to [PararealGPU.jl](https://github.com/NonDairyNeutrino/PararealGPU.jl), and a project for learning modern Fortran, CUDA Fortran (CUF) and MPI as they are used in high-performance computing.

### Out of scope

- Plotting, analysis and output formats. The library returns arrays.
- User-supplied integrators. New ones are added to the library source.
- More than one problem per executable.
- A CPU or OpenACC version of the fine propagator.
- OpenMP. Nothing in this design needs it yet.

## Decisions

| Topic | Decision | Reason |
|---|---|---|
| Data | Plain arrays, no derived types for state | Moves directly between host, GPU and MPI |
| GPU parallelism | One GPU thread propagates one time slice | Threads never communicate during fine propagation |
| `nbodies` | Compile-time constant | Lets each thread hold its state in fixed-size local arrays |
| User physics | A module named `problem`, compiled with the library | CUF kernels cannot take a procedure as an argument |
| Forces | `acceleration(t, x, v, a)` | Covers drag, magnetic and time-dependent forces |
| Integrators | Fixed menu, chosen at compile time | The kernel needs only the chosen integrator |
| MPI roles | Dedicated director plus one worker per GPU | Clean separation of duties |
| Convergence | Same test as PararealGPU.jl | Simple, and comparable with earlier results |
| Output | Caller's arrays, filled on the director, plus checkpoints | The library only computes |
| Restart | Only when the caller asks for it | A leftover checkpoint is never picked up by accident |
| MPI ownership | The user's program initializes and finalizes MPI | The library can be used inside a larger MPI program |
| Precision | Single (32-bit) by default, set by one constant | Consumer GPUs are much faster in single precision than in double |
| Cluster use | Plain MPI program, launched with `mpirun` inside a SLURM allocation | No scheduler-specific code in the library |
| Build | CMake, linking with `-cuda` | Handles MPI and multi-rank tests itself; `fpm` leaves both to the user |

## Terms

| Symbol | Meaning |
|---|---|
| `N` | Number of time slices, and of coarse steps over the whole interval. `coarse_disc` in code |
| `fine_disc` | Fine steps per slice |
| `U(n)` | Current solution at the end of slice `n`; `U(0)` is the initial condition |
| `G` | Coarse propagator: one step of the coarse integrator across a slice |
| `F` | Fine propagator: `fine_disc` steps of the fine integrator across a slice |

This document numbers slice boundaries from 0 to `N`, as the Parareal literature does. Arrays in the code start at 1, so `U(n)` is stored at index `n+1`.

## User interface

### Compile time: the `problem` module

The user writes a module named `problem`, in a file `app/problems/<name>.cuf`, which CMake finds automatically. Each problem gets its own build of the library, with its own module directory, and an executable named after it. The module provides:

| Name | Kind | Meaning |
|---|---|---|
| `nbodies` | integer `parameter` | Number of bodies |
| `coarse_integrator` | integer `parameter` | Coarse integrator |
| `fine_integrator` | integer `parameter` | Fine integrator |
| `acceleration` | `attributes(host, device)` subroutine | Accelerations of all bodies |

`acceleration(t, x, v, a)` receives the time and the positions and velocities of every body, and fills all of `a`. `x`, `v` and `a` have shape `(3, nbodies)`. It is a subroutine, not an array-valued function, to avoid temporary arrays in the kernel's inner loop.

The routine is compiled for both host and device because the director calls it on the CPU and the workers call it on the GPU. Constants such as masses should be `parameter`s, because device code cannot read ordinary host module variables.

### Run time: the solver call

Every MPI rank makes the same call:

    call parareal_solve(time, position, velocity, fine_disc, iterations [, tol] [, comm])

The caller allocates the arrays and fills in what is already known. The solver fills in the rest.

| Argument | Intent | Type and shape | Set by the caller |
|---|---|---|---|
| `time` | inout | `real(wp)`, `(N+1)` | first and last elements: start and end time |
| `position` | inout | `real(wp)`, `(3, nbodies, N+1)` | `(:, :, 1)`: initial positions |
| `velocity` | inout | `real(wp)`, `(3, nbodies, N+1)` | `(:, :, 1)`: initial velocities |
| `fine_disc` | in | `integer` | fine steps per slice |
| `iterations` | out | `integer` | |
| `tol` | in, optional | `real(wp)` | default `sqrt(epsilon(1.0_wp))` |
| `comm` | in, optional | `type(MPI_Comm)` | default `MPI_COMM_WORLD` |

- **Arrays:** every rank passes them, set up identically. Only the director's copies receive the solution.
- **Indices:** they start at 1, the Fortran default. There are `N+1` points for `N` slices.
- **Slice count:** `N` is `size(time) - 1`, so it is not passed separately and cannot disagree with the arrays.
- **Shape check:** `position` and `velocity` must have shape `(3, nbodies, size(time))`. The solver checks this itself, because Fortran would not: a mismatch is a fatal error.
- **Times:** slices are of equal length. The solver fills in the times between the first and last.
- **`iterations`:** required. A value below `N` means the tolerance test ended the run early. A value equal to `N` means the result is the serial fine solution, with no speedup. There is no separate `converged` flag, because every run that returns has converged.
- **`comm`:** lets a larger MPI program give the solver a subset of its ranks.
- **Checkpoint settings:** to be added as optional arguments at the end, once the checkpoint design is settled.

## Array layout

State arrays are `(3, nbodies, slice)`. Fortran is column-major, so a block of consecutive slices is contiguous and can be one MPI buffer. This matters because the `mpi_f08` module in the installed MPI does not support non-contiguous array sections.

A thread copies its slice into local arrays, does all its time steps there, and writes back only the final state. Global GPU memory is therefore touched only at the start and end of a slice, so this layout should cost the GPU little.

## Modules

| Module | Responsibility | Uses |
|---|---|---|
| `kinds` | Precision (`wp`), matching MPI datatype, and integrator names | `mpi_f08` |
| `problem` | The user's physics and compile-time choices | `kinds` |
| `integrators` | One single-step routine per integrator, for host and device | `kinds`, `problem` |
| `fine_kernel` | CUF kernel that applies `F` to a worker's slices | `integrators` |
| `coarse` | Coarse sweep and correction on the director | `integrators` |
| `distribution` | Slice counts and offsets, communicators, GPU assignment | `kinds` |
| `checkpoint` | Save and load the solution | `kinds`, `problem` |
| `parareal` | The iteration loop | all of the above |

CUDA Fortran goes in `.cuf` files and host-only code in `.f90` files. `nvfortran` recognizes `.cuf` by name, so `-cuda` is passed only when linking. Passing it when compiling silently disables array bounds checking, even in host code. Anything with device code, including `problem` and `integrators`, is therefore a `.cuf` file and is not bounds-checked.

`integrators` uses `problem`, so `problem` must never use `integrators`. That is why the integrator names live in `kinds`.

## Integrators

| Integrator | Force evaluations per step | Order, `f(t, x)` | Order, `f(t, x, v)` |
|---|---|---|---|
| Euler | 1 | 1 | 1 |
| Symplectic Euler | 1 | 1 | 1 |
| Velocity Verlet | 2 | 2 | 2 |
| RK4 | 4 | 4 | 4 |
| Yoshida-4 | 3 | 4 | 1 |

- **Verlet** evaluates the second acceleration at the predicted velocity `v + dt*a_old`. PararealGPU.jl used the old velocity, which drops to first order for velocity-dependent forces. For position-only forces the two are identical.
- **Verlet** cannot reuse the previous step's acceleration, because the library cannot tell whether a force depends on velocity.
- **Yoshida-4** should not be used with velocity-dependent forces.
- **Energy behavior:** the Parareal correction generally does not preserve symplecticity, even when both integrators are symplectic.

The orders for Verlet, RK4 and Yoshida-4 with velocity-dependent forces, and for Yoshida-4 without them, were measured in a short script on oscillators with known solutions. The others are the standard results.

## Algorithm

### Startup

The director computes `U(n) = G(U(n-1))` for `n = 1..N` and keeps the predictions as `G_old(n) = U(n)`.

### Each iteration

1. **Scatter.** `MPI_Scatterv` sends the start states `U(0:N-1)` from director host memory into worker GPU memory.
2. **Fine propagation.** Each worker's kernel computes `F(n) = F(U(n-1))` for its slices.
3. **Gather.** `MPI_Gatherv` returns `F(1:N)` to the director.
4. **Sweep.** For `n = 1..N`, in order, the director computes:

       G_new(n) = G(U_new(n-1))
       U_new(n) = G_new(n) + F(n) - G_old(n)

5. **Check.** The director tests for non-finite values and for convergence.
6. **Checkpoint**, if one is due.
7. **Broadcast.** The director broadcasts whether to stop, and every rank leaves the loop in the same iteration.

Step 7 prevents a deadlock: if only the director left the loop, the workers would wait forever in the next `MPI_Scatterv`.

### Time values

Times are not computed by repeated addition, so rounding errors do not accumulate. Each worker computes the start time of its slices on the CPU in double precision, from the global slice index, and converts it to `wp`. Within a slice, the time is `t_start + (step-1)*dt`.

A global step index must not be used in single precision: `real32` cannot represent every integer above 2^24 (about 16.8 million), which a large run can exceed.

### Convergence

Position and velocity must each satisfy

    ||new - old|| <= tol * max(||new||, ||old||)

where the norm covers all slices except the initial condition. The default `tol` is `sqrt(epsilon(1.0_wp))`, about 3.5e-4 in single precision and 1.5e-8 in double.

The loop also stops after `N` iterations, and that result has converged too: each iteration makes at least one more slice equal to the serial fine solution, so after `N` iterations all of them are, up to rounding.

Known limitation: this norm averages over slices. In a run with many slices, one slice can still be changing by more than `tol` when the test passes.

## MPI and GPUs

- A run has one director and at least one worker, so the minimum is 2 ranks. Launch one more rank than there are GPUs.
- Rank 0 is the director. It takes part in the `v` collectives with a count of zero.
- Slices are divided as evenly as possible, and workers may own different numbers.
- With CUDA-aware MPI, workers pass device arrays directly and the director passes host arrays.
- **GPU assignment:** the director may share a node with workers, so numbering GPUs by rank within the node would be off by one there. Split off a workers-only communicator first, then split that by node. Each worker uses GPU `mod(node_rank, ndevices)`, where `ndevices` is the number of GPUs that worker can see.
- **Why the `mod`:** a scheduler may show each rank all of a node's GPUs, or only its own as device 0. The formula handles both.
- **Sharing check:** workers on a node compare the PCI addresses of their chosen GPUs. Two workers with the same address are sharing a GPU, which is an error. Counting visible GPUs cannot detect this, because a worker that sees only one GPU may be set up correctly.

Per iteration, the director sends and receives 6 × `nbodies` numbers per slice in each direction. For 10 bodies and 100,000 slices, that is 24 MB each way in single precision and 48 MB in double.

The MPI datatype must follow `wp`: `MPI_REAL` for single precision and `MPI_DOUBLE_PRECISION` for double. Define it next to `wp`, so the two cannot disagree.

## Running under SLURM

The library contains no SLURM-specific code. It relies only on MPI ranks and visible GPUs, so it should also work under other schedulers.

For nodes with 4 GPUs each, a batch script would look like this. It has not been run on a cluster:

```bash
#!/bin/bash
#SBATCH --nodes=3
#SBATCH --gpus-per-node=4
#SBATCH --ntasks-per-node=5      # GPUs per node + 1
#SBATCH --time=04:00:00

GPUS_PER_NODE=4
CHECKPOINT=checkpoint-$SLURM_JOB_ID.dat   # a requeued job keeps its ID

# Resume only if SLURM restarted this job and it had saved a checkpoint
RESUME=()
if [[ ${SLURM_RESTART_COUNT:-0} -gt 0 && -f $CHECKPOINT ]]; then
  RESUME=(--resume)
fi

mpirun -n $(( SLURM_JOB_NUM_NODES * GPUS_PER_NODE + 1 )) --map-by node ./app --checkpoint "$CHECKPOINT" "${RESUME[@]}"
```

`--checkpoint` and `--resume` stand for whatever the user's program accepts; the library does not read the command line.

- **Rank placement:** `--map-by node` deals ranks out to the nodes in turn. That puts the director on the first node and exactly one worker per GPU on every node. Filling nodes one at a time (`--map-by slot`) would give the second node 5 workers for 4 GPUs. Both layouts were checked with Open MPI's simulated allocation.
- **Slots:** one extra task per node is requested so the first node has room for the director. The extra slots on other nodes stay empty.
- **Launcher:** the Open MPI 5 documentation recommends `mpirun` inside a SLURM job. `srun --mpi=pmix` also works if the cluster's SLURM has PMIx support, and then needs a cyclic task distribution for the same placement. PMI-2 is not supported.
- **GPU requests:** use `--gpus-per-node`, not `--gpus-per-task`, which would also request a GPU for the director.

### Time limits and requeueing

At the time limit, SLURM sends each task SIGTERM and then SIGKILL after a short, cluster-defined delay. The solver does not rely on catching that signal. It relies on periodic checkpoints:

- A checkpoint is written to a temporary file and then renamed, so a job killed mid-write cannot corrupt the previous one.
- Checkpoints must be on a filesystem shared by all nodes, because the director may run on a different node after a restart.
- A requeued job runs its batch script again from the start, so the script decides whether to resume, using `SLURM_RESTART_COUNT`.

## Checkpoint and restart

A checkpoint holds the current `U` and what is needed to confirm it matches the run: `nbodies`, `N`, the time interval, `fine_disc`, both integrators and the precision. A mismatch is an error.

The solver resumes only when the caller asks it to. If the requested checkpoint is missing or unreadable, that is an error; the solver never falls back to a fresh start.

On restart, `G_old(n)` must be recomputed as `G(U(n-1))` from the loaded states. It must **not** be set to `U(n)`. Doing that makes the first correction wrong, and a fully converged checkpoint would collapse back to the coarse solution. From reading its source, PararealGPU.jl appears to have this bug.

## Errors

- Invalid inputs, such as fewer than 2 ranks, a worker with no visible GPU, or two workers sharing a GPU, stop the run before the first iteration.
- Non-finite values stop the run with a message naming the first bad slice. The usual cause is too large a step.
- A fatal error on any rank calls `MPI_Abort`, so the other ranks do not hang.

## Testing

The development machine has no NVIDIA GPU, so tests fall into two groups.

**Without a GPU:**
- Integrator order, on problems with exact solutions, against both the exact solution and finer steps. These run in double precision: `wp` is the default real, which the test targets promote with `-r8`.
- The sweep and correction, with a serial fine propagator.
- Slice counts and offsets, including uneven division.
- The MPI loop, with a stub for the fine propagator that uses host arrays.
- Checkpoint round trip, and restart from a converged checkpoint.

**With a GPU:**
- The kernel against the same integrator run serially on the CPU.
- Results with one worker against results with several.
- After `k` iterations, the first `k` slices match the serial fine solution up to rounding.
- CUDA-aware transfers and GPU assignment.
- A SLURM job on at least two nodes, including one that is killed, requeued and resumed.

## Limits to keep in mind

- **Body count.** One thread computes every force in its slice. For pairwise forces that is about `nbodies²` work per step, so the design suits few bodies and many slices.
- **Thread memory.** Beyond roughly 20 bodies in single precision, or 10 in double (both estimates), thread-local state no longer fits in registers and spills to slower memory.
- **Rounding error.** In single precision, more fine steps eventually make the result worse, not better. The best achievable accuracy is limited, so a high-order integrator with fewer steps is often the better choice.
- **Idle GPUs.** GPUs wait while the director sweeps. A pipelined design could hide part of that cost, but was not chosen because it is more complex.

## Implementation order

Work proceeds top-down: `main` and the `parareal` loop come first, with stubs for everything they call. Each stub is then replaced in turn.

## Open questions

- The checkpoint file format, and how often to save.
- Whether a fresh run may overwrite an existing checkpoint file.
