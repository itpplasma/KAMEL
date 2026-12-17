# KiLCA Integral Model (KIM)
This is the integral plasma response model based on the code and model Kinetic Linear Cylindrical Approximation (KiLCA).
The model is described in Markl, Kasilov and Albert, J. Plasma Phys. **92**, E162 (2026); see
[Publications](../README.md#publications) for the KAMEL references.

## Dependencies

### System libraries
- **LAPACK/BLAS** - Linear algebra
- **SuperLU** - Sparse direct solver

### Fetched or bundled by the build
- **fortnum** - Numerical core: complex region-root finder, quadrature (QAG/QAGS), ODE, special functions (fetched)
- **fortio** - HDF5 and NetCDF file I/O; the native HDF5 library is not linked (fetched)
- **SuiteSparse** - Sparse matrix operations (UMFPACK); always built from the pinned fetched release, never taken from the system
- **libcerf** - Complex error function (bundled in `src/math/libcerf-main`)

KIM does not link against KiLCA. Build it with `make KIM` from the KAMEL root;
CMake builds the required libraries first.

## Configuration
The code is configured with a namelist file; `nmls/KIM_config.nml` is the
recommended configuration (periodic electrostatic run, validated on AUG
#33353) and the [namelist reference](nmls/README.md) describes every
option. `KIM.x` takes the namelist path as its only argument.

For `grid_spacing_rg` or `grid_spacing_xl` set to `adaptive` or
`non-equidistant`, the generated physical nodes include `r_min` and `r_plas`
exactly. Interior nodes retain the Gaussian refinement around the signed
rational surface; the final step is shortened to the requested outer
boundary. A terminal remainder within an accumulated coordinate-roundoff
allowance is merged into that final step; a resolved short cell is retained.
The allowance accounts for the number of coordinate additions, not only the
last addition. It does not bound errors in the nonlinear monitor. A merge
is rejected if its allowance is not small relative to the local step.
Cell centers lie strictly inside their accepted cells.
Earlier adaptive outputs could extend beyond `r_plas`; those outputs used
a different physical boundary and must be interpreted with their saved
coordinates.

The nominal `rg_space_dim` and `l_space_dim` set the spacing scale, rather
than an exact adaptive node count. The two meshes have separate spacing
selectors and share `ampl_res`, `width_res` and `hrmax_scaling`. Invalid
nonfinite controls, nonpositive width or spacing scale, and spacing factors
that cannot stay positive are rejected. Endpoint-preserving refinement
does not by itself establish response convergence. The inherited
gyroaveraged virtual-hat extension at field boundaries is unchanged.

For `type_of_run = 'electrostatic_periodic'`, the HDF5 `/fields` group contains
the total parallel current `jpar`, the electron contribution `jpar_e`, the
summed ion contribution `jpar_i`, and one dataset per configured ion species:
`jpar_i1`, `jpar_i2`, and so on. Ion dataset indices follow the one-based ion
order in `&KIM_species`; consequently, `jpar = jpar_e + jpar_i` and
`jpar_i = sum(jpar_i1, jpar_i2, ...)`.

By default the periodic run is electrostatic with a constant B_r over the
period. With `periodic_electromagnetic = .true.` in `&KIM_PERIODIC` it also
solves Ampère's law, so B_r varies across the layer; `periodic_em_psi_definition`
fixes the outer amplitude, and `periodic_outer_slope` matches the layer to the
cylindrical outer region. See the
[namelist reference](nmls/README.md#kim_periodic).

## FLR2 run type

Set `type_of_run = 'flr2'` to solve the second-order finite-Larmor-radius
response imported from KiLCA-FLR2 through the normal KIM lifecycle:

```fortran
&KIM_CONFIG
  type_of_run = 'flr2'
  collision_model = 'FokkerPlanck'
  number_of_ion_species = 1
/

&KIM_SETUP
  m_mode = -6
  n_mode = 2
  R0 = 165.0
  type_br_field = 12
  Br_boundary_re = 1.0
  Br_boundary_im = 0.0
/
```

This mode does not use KiLCA-FLR2's profile or equilibrium readers. KIM
calculates the radial grid, cylindrical equilibrium, thermodynamic forces,
collision frequencies, Larmor radii, and Fokker–Planck susceptibilities once;
the FLR2 response consumes those prepared arrays directly. The result is
written through the standard KIM field outputs:

- `fields/Br`: radial magnetic-field perturbation in G
- `fields/Phi`: electrostatic potential perturbation in statV
- `fields/jpar`: parallel current density in statA/cm²

`type_br_field = 12` applies the constant complex field configured by
`Br_boundary_re` and `Br_boundary_im`. `type_br_field = 11` reads
`./inp/Br_in.dat`. The current implementation requires Fokker–Planck
collisions, `omega = 0`, and exactly one positively charged ion species.

The optional `&KIM_FLR2` group enables or disables electron and ion FLR,
potential, and current terms. All switches default to `.true.`; see the
[namelist reference](nmls/README.md).

The existing `type_of_run = 'flr2_benchmark'` is different: it exercises the
FLR2 approximation of KIM's non-local integral kernel and global Poisson
solver.

## Compilation
From the KAMEL repository root:
```
make KIM
```
The executable is installed as `build/install/bin/KIM.x`.

The complex region-root finder behind `WKB_dispersion_solver='region_roots'` is provided by fortnum and requires a working LAPACK installation.

## WKB Dispersion Solver

Solves the kinetic dispersion relation D(k_r) = 0 for complex radial wavenumber k_r at each radial grid point.
Select it with `type_of_run = 'WKB_dispersion'` and configure it in the
`&WKB_DISPERSION` group; see the [namelist reference](nmls/README.md#wkb_dispersion)
for all options.

### Solvers

**Muller** (recommended): Iterative root finder using previous root as initial guess. Reliable branch tracking.

**region_roots**: Contour integration + Newton refinement via fortnum `complex_region_roots`, with per-branch tracking.

### Output

Results written to `out/m*_n*/dispersion/` directory:
- `muller_branches_*.dat` or `region_roots_branches_*.dat` - Branch-tracked roots
- HDF5 files with same data for post-processing

### Python Alternative

Python implementation using cxroots: `python/KIMpy/wkb.py`

## References

M. Markl, S. V. Kasilov and C. G. Albert, *Integral ion Larmor radius treatment in the linear
plasma response to resonant magnetic perturbations*, J. Plasma Phys. **92**, E162 (2026).
[doi:10.1017/S0022377826102591](https://doi.org/10.1017/S0022377826102591)

P. Kravanja, M. Van Barel, O. Ragos, M.N. Vrahatis, F.A. Zafiropoulos,
*ZEAL: A mathematical software package for computing zeros of analytic functions*,
Computer Physics Communications **124** (2000) 212-232.
[doi:10.1016/S0010-4655(99)00429-4](https://doi.org/10.1016/S0010-4655(99)00429-4)

## Zero-FLR electron kernel

The active zero-FLR electron kernel uses the P1 hat basis (`spline_base=1`).
It integrates each existing center-constant prefactor over its complete
physical background cell, splitting hat products at field knots. The
`1/(4*pi)` factor and gyroaveraged virtual endpoint hats are retained.
This changes the earlier center-trapezoid numerical integration; comparisons
must state which source and saved grids were used. Variable prefactor
sampling still requires a resolution study. Higher-order electron bases
are not implemented and are rejected in this path.
