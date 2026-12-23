# Internally heated convection in a cylinder

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25568426.svg)](https://doi.org/10.5281/zenodo.25568426)

A Fortran 90 + MPI direct numerical simulation (DNS) code for convection driven by uniform internal heating
in a closed cylinder, with optional rotation about the axis. It uses the cylindrical finite-difference scheme
of Verzicco & Orlandi (1996) and follows the structure and routine names of AFiD.

It was used in G. A. Tarditti, R. Ostilla-Mónico and A. Arslan, "Wall modes in rotating penetrative internally
heated convection", [arXiv:2610.36928](https://arxiv.org/abs/2610.36928) (2026).

## What it solves

- **Domain:** a cylinder of radius `radius` and height `height`, with gravity along −z.
- **Equations:** incompressible Navier–Stokes in the Boussinesq approximation, plus temperature with a uniform heat source:

  ∂u/∂t + u·∇u = −∇p + √(Pr/Ra) ∇²u + T ẑ − (Ek⁻¹/√(Ra/Pr)) ẑ×u

  ∂T/∂t + u·∇T = (Ra·Pr)^(−1/2) (∇²T + 1)

  Without flow the temperature is the conduction profile z(1−z)/2 for `height` = 1, with mean 1/12. `inv_ekman` is 1/Ek = 2ΩH²/ν.
- **Boundary conditions:** T = 0 at the lower and upper walls (`SetTempBCs.F90`), adiabatic side wall. Each wall is no-slip or free-slip.
- **Discretisation:**
  - Second-order finite differences on a staggered grid. The unknowns are v_θ, r·v_r and v_z, which are regular at the axis.
  - Low-storage RK3 (or AB2) time stepping. Viscous terms are implicit (factored ADI).
  - Azimuthal convection is implicit too, so the small cells near the axis do not limit the time step.
  - Pressure correction: FFT in θ, diagonalisation in z, tridiagonal solve in r.
- **Parallelisation:** MPI slabs in z, optional OpenMP threads. At most min(`nth`+2, `nr`, `nz`) processes.

**Full documentation:** [docs/MANUAL.md](docs/MANUAL.md). It covers the equations and units, the grid,
every input parameter, restarts, the output files and their layout, and troubleshooting.

## Building

You need an MPI Fortran compiler with parallel HDF5 (the `h5pfc` wrapper), FFTW3, and LAPACK/BLAS.

```bash
make          # builds ./boutnp
```

The Makefile is set up for gfortran, with lines for the Intel compiler, MKL and a debugging build. All
reals are double precision in the source, so flags such as `-r8` are not needed. Use an
optimised BLAS (OpenBLAS, MKL): the pressure solver spends its time in `dgemm`.

## Running

```bash
mkdir -p stst2 movie           # if slices or movie is on; the code does not create them
mpirun -np 4 ./boutnp         # in a directory with input.nml
```

The run parameters are in `input.nml`, a Fortran namelist. Anything left out keeps its default, and a
misspelt name stops the run with a message. The repository's `input.nml` is a commented example. A
minimal one:

```fortran
&grid      nth = 64, nr = 32, nz = 64 /
&timestep  dt = 1.0e-3, dtmax = 0.03, tmax = 50.0 /
&physics   rayleigh = 1.0e6 /
```

`walltimemax` is in hours. The code writes the values it used to `input_used.nml`; renaming that file
to `input.nml` repeats the run. Old `bou.in` and
`stst2.in` files still work when there is no `input.nml`. The manual, §6, lists every parameter.

## Output

| file | contents |
|---|---|
| `nusse.out`, `nusse2.out`, `nusse3.out` | ⟨v_z T⟩ and ⟨T⟩; heat flux at the walls; dissipation rates |
| `rms_vel.out`, `vmax.out` | volume rms and maximum velocities |
| `stafield_data.h5`, `stafield_master.h5` | θ-averaged statistics on the (r, z) plane |
| `stst2/`, `probeline*.out`, `ring*.out` | slices, probes and rings (`slices = 1`) |
| `movie/` | 3D temperature, with `.xmf` files for ParaView (`movie = 1`) |
| `continua_*` | restart files, written at the end of a run |

`wnus.sh` prints the time averages of the log files. The manual, §8.1, gives three exact balances that
check a run.

## Notes

- **Wall modes.** With strong rotation and weak driving, convection can set in as modes attached to the
  side wall while the bulk is still stable (see the paper above). Check where the motion is before
  reading global averages as bulk convection.
- Restart files are only written when a run ends normally, so set `walltimemax` below the limit of the
  queue.
- `legacy/` has files that are not part of the build.

## License and citation

This code is released under the MIT License (see [LICENSE](LICENSE)). It follows the structure of
AFiD, which is in the public domain.

If you use it, please cite the version you ran. Each GitHub release is archived on Zenodo with its own
DOI; the DOI [10.5281/zenodo.25568426](https://doi.org/10.5281/zenodo.25568426) always resolves to the latest version, and
[CITATION.cff](CITATION.cff) (the "Cite this repository" button on GitHub) gives the citation. Please
also cite the method papers:

- R. Verzicco and P. Orlandi, "A finite-difference scheme for three-dimensional incompressible flows in cylindrical coordinates", *J. Comput. Phys.* 123, 402–414 (1996), doi:10.1006/jcph.1996.0033
- E. P. van der Poel, R. Ostilla-Mónico, J. Donners and R. Verzicco, "A pencil distributed finite difference code for strongly turbulent wall-bounded flows", *Computers & Fluids* 116, 10–16 (2015), doi:10.1016/j.compfluid.2015.04.007

The original code is by Roberto Verzicco and Paolo Orlandi (Università "La Sapienza" di Roma), with MPI
parallelisation by Mohammad Emran (TU Ilmenau) and later work by Erwin van der Poel and Rodolfo
Ostilla-Mónico.
