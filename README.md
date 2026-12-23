# Internally heated convection in a cylinder

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25568426.svg)](https://doi.org/10.5281/zenodo.25568426)

A Fortran 90 + MPI direct numerical simulation (DNS) code for convection driven by uniform internal heating in a closed cylinder, with optional rotation about the axis. It uses the cylindrical finite-difference scheme of Verzicco & Orlandi (1996) and follows the structure and routine names of AFiD.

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

## Building

You need an MPI Fortran compiler with parallel HDF5 (`h5pfc`), FFTW3, and LAPACK/BLAS.

```bash
make          # builds ./boutnp
```

The Makefile is set up for gfortran, with lines for Intel, MKL and a debugging build. All options are in the input file, so no preprocessor flags are needed. Use an optimised BLAS (MKL, OpenBLAS): the pressure solver spends its time in `dgemm`.

## Running

Run `mpirun -np N ./boutnp` in a directory with `input.nml` and, if `slices` or `movie` is on, the folders `stst2/` and `movie/`.

### `input.nml`

The run parameters are a Fortran namelist. Inside a group, entries are `name = value` in any order, and `!` starts a comment. Anything left out keeps its default. A misspelt name stops the run with a message naming the group. The repository's `input.nml` is a commented example.

Rank 0 writes every value it used to `input_used.nml`. Renaming that file to `input.nml` repeats the run.

| group | entry | default | meaning |
|---|---|---|---|
| `&grid` | `nth`, `nr`, `nz` | required | number of cells in θ (even), r and z |
| | `radius`, `height` | 0.5, 1 | cylinder size |
| | `istr_r`, `str_r` | 0, 0 | r grid: 0 = uniform; 7 = clustered at the side wall, blending uniform and Chebyshev points with weight `str_r` (0 to 1) |
| | `istr_z`, `str_z` | 0, 0 | z grid: 0 = uniform; 6 = clipped Chebyshev (`str_z` = number of clipped points; larger means milder clustering); 7 = blend of uniform and Chebyshev points with weight `str_z` (0 to 1) |
| `&timestep` | `dt` | required | first (or fixed) time step |
| | `idtv` | 1 | 1 = variable time step (CFL = `cflmax`, capped at `dtmax`); 0 = fixed `dt`, stop if CFL > `cfllim` |
| | `cflmax`, `cfllim` | 1, 1 | target CFL with a variable step, limit with a fixed one (θ direction not counted) |
| | `dtmax` | `dt` | largest time step |
| | `tmax` | 10³⁰ | final time. On a restart it is counted from the restart time. |
| | `ntst` | very large | maximum number of time steps |
| | `walltimemax` | 23.75 | wall-clock limit in hours. Restart files and statistics are written before stopping. |
| | `tout` | 1 | interval for averages, statistics and checks |
| | `resid` | 10⁻³ | stop if the maximum local divergence exceeds this value (it is normally at round-off) |
| | `nsst` | 3 | time scheme: 3 = RK3, 1 = Adams–Bashforth |
| `&physics` | `rayleigh` | required | Rayleigh number |
| | `prandtl` | 1 | Prandtl number |
| | `inv_ekman` | 0 | 1/Ek = 2ΩH²/ν; 0 = no rotation |
| | `buoyancy` | 1 | 0 = temperature is a passive scalar |
| `&walls` | `noslip_lower`, `noslip_upper`, `noslip_side` | 1, 1, 1 | 1 = no-slip, 0 = free-slip |
| `&run` | `nread` | 0 | 0 = start from `CreateInitialConditions.F90`; 1 = restart from `continua_*` |
| | `ireset` | 0 | 1 = set the time to 0 and start the log files again |
| | `debug` | 0 | 1 = print the sum of every field at each substep |
| `&output` | `tframe` | 10³⁰ | interval for slices and 3D snapshots |
| | `tsta` | 0 | time after which statistics and slices start |
| | `staread` | 0 | 1 = continue the statistics in `stafield_*.h5` |
| | `stats`, `dissipation` | 1, 1 | statistics; dissipation rates |
| | `slices`, `movie` | 0, 0 | probes, rings and slices in `stst2/`; 3D temperature in `movie/` |
| | `movie_skip` | 1 | keep one point every `movie_skip` in the 3D snapshots |
| `&probes` | `z_probe` (2), `r_probe` (3), `z_slab` | 0.5, 0.49 (× height); 0.02, 0.16, 0.32 (× radius); 0.25 (× height) | probe heights and radii; ring heights `z_slab` and `height` − `z_slab` |

A minimal `input.nml`:

```fortran
&grid      nth = 64, nr = 32, nz = 64 /
&timestep  dt = 1.0e-3, dtmax = 0.03, tmax = 50.0 /
&physics   rayleigh = 1.0e6 /
```

**Old input files.** If there is no `input.nml`, the code reads `bou.in` (and `stst2.in`, which switches `slices` on) in the old fixed layout. The `input_used.nml` it writes is the converted namelist. `bou.in` gives grid points, one more than the cells.

## Output

| file | contents |
|---|---|
| `nusse.out` | time, ⟨v_z T⟩, ⟨T⟩ (volume averages) |
| `nusse2.out` | time, mean −∂T/∂z at the lower and at the upper wall |
| `nusse3.out` | time, Pr⟨2S:S⟩, ⟨\|∇T\|²⟩, with S the rate of strain (after `tsta`) |
| `rms_vel.out` | time, volume rms of v_θ, v_r, v_z and of the total velocity, times √(Ra/Pr) (after `tsta`) |
| `vmax.out` | time, maxima of \|v_θ\|, \|r v_r\|, \|v_z\| |
| `stafield_data.h5`, `stafield_master.h5` | statistics on the (r, z) plane; see below |
| `stst2/` | temperature on an axial plane; velocity and temperature at mid-height; temperature next to the walls. See `SlabDump.F90`. |
| `probeline1.out`, `probeline2.out`, `ring1.out`, `ring2.out` | time series at probes and rings; `stst2locs.out` has their indices |
| `movie/frameNNNNNNNN.h5`, `.xmf` | 3D temperature. ParaView opens the `.xmf`, in (θ, r, z) as Cartesian axes. |
| `continua_{q1,q2,q3,dens}.h5`, `continua_grid.dat` | restart files: v_θ, r·v_r, v_z, temperature; grid and time |
| `radcor.out`, `axicor.out` | grid coordinates and metric factors |

`stafield_data.h5` has **sums** over `averaging_time` samples (in `stafield_master.h5`). The `*_rms` fields are sums of squares of the total value, so rms = √(X_rms/N − (X_mean/N)²). `wnus.sh` prints the time averages of the log files.

### Checks on a run

In a statistically steady state, with `height` = 1:

- upper − lower heat flux in `nusse2.out` = 1 (the heat released);
- ⟨|∇T|²⟩ = ⟨T⟩;
- Pr⟨2S:S⟩ = √(Ra·Pr) ⟨v_z T⟩.

The differences measure the resolution and the convergence in time.

## Notes

- **Wall modes.** With strong rotation and weak driving, convection can set in as modes attached to the side wall while the bulk is still stable. Check where the motion is (the rms fields in r) before reading global averages as bulk convection.
- **Initial condition.** The perturbation is 0.05 sin(2πθ) with θ in radians. It is not periodic, and so excites all azimuthal modes.
- **Restart on another grid.** The fields are interpolated linearly, which damps structures a few cells wide. Allow a transient before averaging.
- **Pressure** is not in the restart files. It starts from zero and recovers in the first steps, so a restarted run is not bit-identical to an uninterrupted one.
- `legacy/` has files that are not part of the build.

## License and citation

This code is released under the MIT License (see `LICENSE`).

If you use it, please cite the version you ran (`CITATION.cff`, or the "Cite this repository" button on GitHub; each GitHub release is archived on Zenodo with its own DOI, all versions: [10.5281/zenodo.25568426](https://doi.org/10.5281/zenodo.25568426)), and the method papers:

- R. Verzicco and P. Orlandi, "A finite-difference scheme for three-dimensional incompressible flows in cylindrical coordinates", *J. Comput. Phys.* 123, 402–414 (1996), doi:10.1006/jcph.1996.0033
- E. P. van der Poel, R. Ostilla-Mónico, J. Donners and R. Verzicco, "A pencil distributed finite difference code for strongly turbulent wall-bounded flows", *Computers & Fluids* 116, 10–16 (2015), doi:10.1016/j.compfluid.2015.04.007

The original code is by Roberto Verzicco and Paolo Orlandi (Università "La Sapienza" di Roma), with MPI parallelisation by Mohammad Emran (TU Ilmenau) and later work by Erwin van der Poel and Rodolfo Ostilla-Mónico.
