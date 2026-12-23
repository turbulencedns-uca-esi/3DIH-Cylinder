# 3DIH-Cylinder — User manual

1. [Overview](#1-overview)
2. [Equations, units and parameters](#2-equations-units-and-parameters)
3. [Numerical method and grid](#3-numerical-method-and-grid)
4. [Building](#4-building)
5. [Running](#5-running)
6. [Input file `input.nml`](#6-input-file-inputnml)
7. [Restarts](#7-restarts)
8. [Output](#8-output)
9. [Stops and troubleshooting](#9-stops-and-troubleshooting)
10. [Known limitations](#10-known-limitations)

---

## 1. Overview

The code computes convection driven by uniform internal heating in a closed cylinder, with optional
rotation about its axis, by direct numerical simulation. It was used in Tarditti, Ostilla-Mónico &
Arslan, "Wall modes in rotating penetrative internally heated convection",
[arXiv:2610.36928](https://arxiv.org/abs/2610.36928) (2026).

A run reads `input.nml`, builds an initial condition or reads a restart, and advances in time. It
writes log files, slices and 3D snapshots on the way, and restart files and statistics when it
ends.

## 2. Equations, units and parameters

Lengths are in units of a reference height H, normally the height of the cylinder (`height` = 1).
Gravity points along −z:

```
∂u/∂t + (u·∇)u = −∇p + √(Pr/Ra) ∇²u + T ẑ − (1/Ek)/√(Ra/Pr) ẑ×u ,   ∇·u = 0
∂T/∂t + (u·∇)T = 1/√(Ra·Pr) (∇²T + 1)
```

| parameter | input | definition |
|---|---|---|
| Rayleigh number Ra | `rayleigh` | gαΔT·H³/(νκ), with ΔT = QH²/κ and Q the heating rate (temperature per time) |
| Prandtl number Pr | `prandtl` | ν/κ |
| inverse Ekman number 1/Ek | `inv_ekman` | 2ΩH²/ν; 0 = no rotation |
| aspect ratio (diameter/height) | `radius`, `height` | 2 `radius`/`height` |

Temperatures are in units of ΔT, velocities in √(gαΔT·H) and times in √(H/(gαΔT)). The centrifugal
force is not included.

**Boundary conditions.** T = 0 at the lower and upper walls (`SetTempBCs.F90`), and an adiabatic
side wall. Each wall is no-slip or free-slip.

Without flow, the temperature is the conduction profile z(1 − z)/2 for `height` = 1, with mean
1/12. The upper half is unstably stratified and the lower half stably.

## 3. Numerical method and grid

- **Space:** second-order finite differences on a staggered cylindrical grid (Verzicco & Orlandi
  1996). The unknowns are v_θ, r·v_r and v_z, which are regular at the axis.
- **Time:** low-storage third-order Runge–Kutta (`nsst` = 3) or Adams–Bashforth (`nsst` = 1).
  Viscous terms are implicit, with factored (ADI) solves. Azimuthal convection is implicit too, so
  the small cells near the axis do not limit the time step.
- **Pressure:** a correction at every substep makes the velocity divergence-free. The Poisson
  equation uses an FFT in θ, a diagonalisation in z and a tridiagonal solve in r.
- **Parallelisation:** MPI slabs in z, with optional OpenMP threads.

Positions of the variables in a cell (faces `thetac`, `rc`, `zc`; centres `thetam`, `rm`, `zm`):

| variable | θ | r | z |
|---|---|---|---|
| `qt` = v_θ | face | centre | centre |
| `qr` = r·v_r | centre | face | centre |
| `qz` = v_z | centre | centre | face |
| `temp`, `pr` | centre | centre | centre |

θ is uniform. The other two are set by `istr_r`, `str_r` and `istr_z`, `str_z`:

| type | direction | grid |
|---|---|---|
| 0 | r, z | uniform |
| 6 | z | Chebyshev points with int(`str_z`) points dropped at each end; larger `str_z` clusters less |
| 7 | r, z | blend of uniform and Chebyshev points with weight `str_*` (0 to 1): clustered at the side wall, or at both plates |

`nth` must be even, preferably with small prime factors (2, 3, 5). With rotation, resolve the Ekman
layers at the plates and the Stewartson layers at the side wall.

## 4. Building

You need:

- a Fortran compiler and an MPI library;
- **parallel** HDF5 with Fortran support (it provides the wrapper `h5pfc`);
- FFTW3 (double precision);
- LAPACK and BLAS. Use an optimised one (OpenBLAS or MKL).

```bash
make          # builds ./boutnp;  make -j4 also works
make clean    # removes the objects, modules and the program
```

The top of the `Makefile` sets the compiler (`FC`), the options (`FFLAGS`) and the libraries
(`LIBS`). It is set for gfortran, with lines to uncomment for the Intel compiler, MKL and a
debugging build. The current version was tested with gfortran only.

- **Real precision.** Every real is declared double precision in the source, so flags such as
  `-r8` or `-fdefault-real-8` are not needed. The kind `dp` is defined in `precision_mod`
  (`param.F90`). In new code, declare `real(dp)` and `complex(dp)`, write constants as
  `0.5d0` and convert integers with `real(i,dp)`.
- **gfortran 10 or later** needs `-fallow-argument-mismatch` for the MPI calls. Older
  versions do not know that flag.
- **`-march=native`** makes a program for the processor that compiles it. Remove it if the
  compute nodes have a different one.
- **BLAS speed matters:** the pressure solver spends its time in `dgemm`.

## 5. Running

1. Make a run directory with `boutnp` and `input.nml`. For a restart, add the files of §7.
2. Make the output folders if they are used. The code does not create them:

   ```bash
   mkdir -p stst2     # slices = 1
   mkdir -p movie     # movie = 1
   ```
3. Run:

   ```bash
   mpirun -np 8 ./boutnp > log.out
   ```

Use at most min(`nth`+2, `nr`, `nz`) processes.

On a cluster, set `walltimemax` (hours) below the limit of the queue, with time to spare for
writing the restart files. A job killed by the scheduler writes none.

## 6. Input file `input.nml`

The run parameters are a Fortran namelist, split into groups. Inside a group, entries are
`name = value` in any order, and `!` starts a comment. Anything left out keeps its default. A
misspelt name, or a missing required entry, stops the run with a message. The repository's
`input.nml` is a commented example.

At startup, rank 0 writes every value it used to `input_used.nml`. Renaming that file to
`input.nml` repeats the run.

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

A step is an output step when `mod(time, tout) < dt`. Slices and snapshots follow `tframe` in the
same way.

### 6.1 Old input files

If there is no `input.nml`, the code reads `bou.in` (and `stst2.in`, which switches `slices` on) in
the old fixed layout. The `input_used.nml` it writes is the converted namelist. `bou.in` gives grid
points, one more than the cells.

## 7. Restarts

At the end of a run the code writes, replacing older files of the same name:

| file | contents |
|---|---|
| `continua_q1.h5`, `continua_q2.h5`, `continua_q3.h5`, `continua_dens.h5` | v_θ, r·v_r, v_z, temperature |
| `continua_grid.dat` | grid and time |

To continue, set `nread` = 1. `tmax` is counted from the restart time. `ireset` = 1 sets the time to
0 and starts the logs again. To continue the statistics, set `staread` = 1 and keep `stafield_*.h5`.

**Another grid.** The fields are interpolated linearly, which damps structures a few cells wide. Allow
a transient before averaging.

The pressure is not stored. It starts from zero and recovers in the first steps, so a restarted run
is not bit-identical to an uninterrupted one.

## 8. Output

### 8.1 Time series

One line per output step:

| file | columns |
|---|---|
| `nusse.out` | time, ⟨v_z T⟩, ⟨T⟩ (volume averages) |
| `nusse2.out` | time, mean −∂T/∂z at the lower and at the upper wall |
| `nusse3.out` | time, Pr⟨2S:S⟩, ⟨\|∇T\|²⟩, with S the rate of strain (after `tsta`) |
| `rms_vel.out` | time, volume rms of v_θ, v_r, v_z and of the total velocity, times √(Ra/Pr) (after `tsta`) |
| `vmax.out` | time, maxima of \|v_θ\|, \|r v_r\|, \|v_z\| |

`wnus.sh` prints the time averages.

**Checks on a run.** In a statistically steady state, with `height` = 1:

- upper − lower heat flux in `nusse2.out` = 1 (the heat released);
- ⟨|∇T|²⟩ = ⟨T⟩;
- Pr⟨2S:S⟩ = √(Ra·Pr) ⟨v_z T⟩.

The differences measure the resolution and the convergence in time.

### 8.2 Statistics

`stafield_data.h5` has averages in θ, on the (r, z) plane at the cell centres, **summed** over the
output steps after `tsta`. The number of samples N is `averaging_time` in `stafield_master.h5`, which
also has `R_cordin`, `Z_cordin`, `Ra` and `Pr`.

| dataset | quantity |
|---|---|
| `Vth_mean`, `Vr_mean`, `Vz_mean`, `dens_mean` | means of velocity and temperature |
| `Vth_rms`, `Vr_rms`, `Vz_rms`, `dens_rms` | squares of the total value: rms = √(X_rms/N − (X_mean/N)²) |
| `densq3_mean` | v_z T |
| `kindiss_mean`, `thediss_mean` | kinetic and thermal dissipation (`dissipation` = 1) |

```python
import h5py, numpy as np
m = h5py.File('stafield_master.h5'); d = h5py.File('stafield_data.h5')
N = m['averaging_time'][0]
T = d['dens_mean'][()] / N                          # shape (nz, nr)
wz = np.sqrt(d['Vz_rms'][()]/N - (d['Vz_mean'][()]/N)**2)
```

Average over r with the weight r.

### 8.3 Slices and probes (`slices` = 1)

Every `tframe` after `tsta`, with NNNNNNNN = nint(time/`tframe`):

| file | contents |
|---|---|
| `stst2/densaxcutN.h5` | temperature on an axial plane: two opposite half planes, `dens_1` and `dens_2` |
| `stst2/slab1q1_N.h5`, `slab1q2_`, `slab1q3_`, `slab1dens_` | v_θ, r·v_r, v_z and temperature at mid-height |
| `stst2/slab3dens_N.h5`, `slab5dens_N.h5` | temperature in the first cell at the lower and at the upper wall |
| `probeline1.out`, `probeline2.out` | time, then T and v_z at the three radii `r_probe`, at the heights `z_probe` |
| `ring1.out`, `ring2.out` | time, then 20 azimuthal points of T, v_θ, r·v_r and v_z at the third radius, at the heights `height` − `z_slab` and `z_slab` |
| `stst2locs.out` | the grid indices used |

The slabs have datasets `var` and `time`.

### 8.4 3D snapshots (`movie` = 1)

`movie/frameNNNNNNNN.h5` has the temperature (dataset `dens`) every `tframe`, keeping one point every
`movie_skip`. ParaView opens the `.xmf` file next to it, with (θ, r, z) as Cartesian axes.
`movie/cordin_info.h5` has the coordinates.

### 8.5 Other files

`radcor.out` and `axicor.out` have the r and z grids and their metric factors. `Total_time.out` has
the wall time of the run.

## 9. Stops and troubleshooting

| message | meaning | restart and statistics written? |
|---|---|---|
| `time greater than tmax` | `tmax` reached | yes |
| `walltime greater than walltimemax` | `walltimemax` reached | yes |
| `maximum number of time steps reached` | `ntst` reached | yes |
| `cfl too large for the fixed time step` | CFL above `cfllim` | no |
| `dt too small` | variable dt below 10⁻⁶ | no |
| `too large local residue for mass conservation` | divergence above `resid` | no |
| `velocities diverged` | a velocity above 1000, or NaN | no |

After an error the program stops with a non-zero exit status and leaves the older restart files as
they were.

- **Crash at the first slice or snapshot:** `stst2/` or `movie/` is missing.
- **Velocities diverge:** lower `cflmax` or `dtmax`, or start from a lower Rayleigh number.
- `debug` = 1 prints the sum of every field at each substep, to compare two versions of the code.

**Wall modes.** With strong rotation and weak driving, convection can set in as modes attached to the
side wall while the bulk is still stable. Check where the motion is (the rms fields in r) before
reading global averages as bulk convection. Tarditti et al. (2026) study these modes.

## 10. Known limitations

- No periodic checkpoints: restart files are only written at the end.
- The initial perturbation is 0.05 sin(2πθ) with θ in radians. It is not periodic, and so excites all
  azimuthal modes.
- `legacy/` has files that are not part of the build.
