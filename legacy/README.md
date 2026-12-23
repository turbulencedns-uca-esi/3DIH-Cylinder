# Legacy files

These files came with the original code but are not part of the build. They are kept for reference, unchanged, and are not maintained.

| file | contents |
|---|---|
| `dilute1.F`, `interod.F` | stand-alone programs: dilution of 3D fields, and interpolation of a restart file |
| `mkmov2D.F`, `mmovie2.F` | older snapshot routines; replaced by `SlabDump.F90` and `Dump3DFiles.F90` |
| `phiniTP_ibm.F` | set-up of the pressure solver with IBM ESSL; replaced by `InitPressureSolver.F90` |
| `ntrvb_test.F`, `tripvmy.F`, `tripvmy_line.F` | older tridiagonal solvers; replaced by `TridiagSolvers.F90` |
| `sonda.in` | list of probe positions, never read by the code |
