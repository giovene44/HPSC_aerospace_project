# HPSC Aerospace Project: parallel Stokes-Brinkman solver

A 3D solver for the unsteady incompressible Stokes-Brinkman equations, written in C++17 and parallelised with MPI and OpenMP. It was developed for the course *High Performance Scientific Computing for Aerospace* (Module A) at Politecnico di Milano.

The equations solved are

```
du/dt - nu * Laplacian(u) + (nu/k) * u + grad(p) = f,     div(u) = 0
```

with Dirichlet velocity conditions on the whole boundary, where `nu` is the viscosity and `k` the permeability.

## What is in here

- **Direction-splitting scheme.** The method follows Guermond and Minev. Each time step solves a sequence of one-dimensional tridiagonal systems along x, y and z, using Crank-Nicolson in time. A rotational pressure correction can be switched on for a second-order pressure.
- **Staggered (MAC) grid** with second-order treatment of the boundary conditions.
- **Parallel tridiagonal solver based on the Schur complement.** The domain is split over a 3D grid of MPI processes. OpenMP threads work inside each process.
- **Serial Thomas algorithm** as a reference for checking and timing.
- **Built-in convergence study.** The program runs a manufactured solution on finer and finer grids and writes the velocity and pressure errors and the timings to files.

## Requirements

- A C++17 compiler (`g++`)
- MPI (for example Open MPI) and OpenMP, if you want the parallel build
- Python 3 with `numpy`, `matplotlib`, `pandas` and `seaborn`, only for the plotting scripts
- On macOS, OpenMP needs Homebrew's `libomp` (`brew install libomp`)

## Build and run

Everything is done from the `project_module_a` folder.

```bash
cd project_module_a

make                  # serial build
make OMP=1            # OpenMP only
make MPI=1 OMP=1      # MPI + OpenMP
```

Run the solver on 2 MPI processes with 4 OpenMP threads each:

```bash
OMP_NUM_THREADS=4 mpirun --bind-to none -n 2 ./bin/main_app
```

Options of `main_app`:

| Option | Meaning |
| --- | --- |
| `-i <file>` | Input file (default `Input/Input.in`) |
| `--procs Px Py Pz` | Choose the 3D layout of the MPI processes |
| `--no-omp-ref` | Skip the single-thread reference run used for the OpenMP speed-up |
| `--vtk` | Also write the solution as VTK files, to open in ParaView |

To run the whole set of MPI and OpenMP combinations used for the scaling study, use:

```bash
./run.sh
```

### Automatic checks

```bash
make MPI=1 OMP=1 check CHECK_NP=8
```

This runs a check of the tridiagonal solver and a manufactured-solution convergence test on 8 processes.

## Input file

`Input/Input.in` sets the domain size, the number of grid points, the time step, the final time, the forcing terms, the exact solution and the physical parameters (`k`, `nu`). The forcing and the exact solution are written as plain formulas in `x`, `y`, `z` and `t`, which are compiled by `inc/Expression.hpp`.

There are also four optional entries at the end of the file:

- the initial time `t0`
- the factor dividing `dt` at every run (`2` makes `dt` proportional to the grid spacing)
- the factor multiplying `N` at every run (`1` gives a time-only study on a fixed grid)
- `chi`, the rotational pressure correction (`0` is the standard scheme, `1` the rotational form)

The pressure error is measured up to an additive constant, and against the pressure at `t - dt/2`, because the pressure lives half a step apart from the velocity in time.

## Results and plots

Output goes to the `OUTPUT` folder, mainly `Convergence_Analysis_MPI_<P>_OpenMP_<T>.dat` files.

```bash
python3 utils/plot.py OUTPUT/Convergence_Analysis_MPI_1_OpenMP_1.dat   # error against h or dt
python3 utils/plot_speedup.py <speedup_file.csv>                       # speed-up and efficiency
```

## Repository layout

```
project_module_a/
  inc/        solver headers (solver, grid, MPI topology, tridiagonal and Schur solvers)
  src/        main program and the Stokes-Brinkman solver
  tests/      unit tests and timing programs for the solvers
  utils/      plotting scripts (convergence, speed-up) and a ParaView filter
  Input/      input file and boundary data
  report/     final report (report_mod_1.pdf and its LaTeX source) and progress slides
  Makefile
  run.sh      scaling study over MPI processes and OpenMP threads
```

## References

- F. Auteri, *Solving the momentum and pressure equations*, HPSC Module A lecture notes, Politecnico di Milano.
- J.-L. Guermond and P. D. Minev, direction-splitting methods for the incompressible Navier-Stokes equations.
- G. Martella, *Boundary Conditions Review*, HPSC course notes.

## Authors

A group project by students of the course. See the [Contributors](https://github.com/giovene44/HPSC_aerospace_project/graphs/contributors) page.