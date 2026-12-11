# HC: a global mantle circulation solver

Version 1.2, December 2026

Thorsten Becker, twb@ig.utexas.edu, https://twb.ig.utexas.edu/

HC is a global mantle circulation solver following Hager & O'Connell
(1981) which can compute velocities, tractions, and the geoid for
arbitrary density distributions and purely radial viscosity
variations.

This particular implementation illustrates one possible way to combine
the HC solver routines. There is a forward tool example, as included
in the graphical user interface SEATREE, and a parameter space
exploration tool to scan viscosity distributions in terms of their
predictions of the geoid.

This code is based on Fortran routines by Brad Hager, Richard
O'Connell, and most recently Bernhard Steinberger, who made several
modifications. This version is by Thorsten Becker with contributions
to the plate velocity inversion tool by Craig O'Neill (the latter
remains incomplete). The multiple shooting poloidal solver
(`src/hc_polsol_ms.c`), the banded LU routines, the regression test
suite (`test/`) and a number of fixes were written by Claude
(Anthropic) in collaboration with Thorsten Becker in November 2026.

## Contents

- [Directory layout](#directory-layout)
- [How to cite](#how-to-cite)
- [Installation](#installation)
- [Running hc](#running-hc)
- [Other binaries and tools](#other-binaries-and-tools)
- [Solvers and known limitations](#solvers-and-known-limitations)
- [Tests](#tests)
- [File formats](#file-formats)
- [Using the output](#using-the-output)
- [Kernels](#kernels)
- [Plate motions](#plate-motions)
- [Spherical harmonics tools](#spherical-harmonics-tools)
- [SEATREE and UGESCE](#seatree-and-ugesce)
- [References](#references)
- [Copyright](#copyright)

## Directory layout

| Directory | Content |
|---|---|
| `src/` | C sources and headers for `hc` and the related tools |
| `tools/` | helper scripts (plotting, benchmarks, drivers), see below |
| `test/` | regression tests, run with `make test` |
| `example_data/` | example density, viscosity, plate velocity and reference geoid files |
| `prem/` | PREM model files |
| `tomography/` | a collection of tomographic models in the hc short format |
| `viscosity/` | viscosity profiles |
| `dscale/` | depth dependent density scaling files |
| `geoid/` | observed geoid expansions (EGM2008, ITG) |
| `old/hcplates/` | earlier plate velocity code (C. O'Neill, after C. Lithgow-Bertelloni), replaced by `hc -plates`, kept for reference |
| `anisotropic_viscosity/` | anisotropic viscosity experiments |
| `docker/` | Dockerfile for a container with a built version |
| `bin/`, `objects/` | created by `make` |

## How to cite

If you use HC, please cite the software and the papers that describe
the method, for example as

> Hager, B.H., O'Connell, R.J., Steinberger, B., and Becker, T.W. (2022),
> HC v1.0.15 [software], Computational Infrastructure for Geodynamics,
> https://geodynamics.org/resources/hc

or, for the GitHub version,

> Becker, T.W., O'Neill, C., and Steinberger, B. (2009), HC, a global
> mantle circulation solver, available online at
> https://github.com/geodynamics/hc

together with Hager & O'Connell (1981), Hager & Clayton (1989), and
Steinberger (2000), see [References](#references).

## Installation

The code should compile on any basic UNIX/Linux system. The core
programs need nothing but a C compiler and `make`; the spherical
harmonics tools `sh_syn` and `sh_ana` and the GMT based tools
additionally need the GMT 4 libraries (only GMT 4.x is supported).

### Without GMT

```
make all_no_gmt ADD_FLAGS=-DNO_GMT
```

or switch the include line in the `Makefile` to
`Makefile.include_no_gmt`. This builds `hc`, `hc_visc_scan`,
`hc_invert_dtopo`, `hc_extract_sh_layer`, `hc_extract_spatial`,
`rotvec2vel`, `print_gauss_lat`, `sh_corr`, `sh_power`,
`sh_extract_layer` and `gaussp` into `bin/`.

### With GMT 4

The Makefile assumes that the following environment variables are
set:

1. `GMT4HOME`: the base directory of the GMT 4 installation,
   e.g. `/usr/local/src/GMTdev/GMT4.5.18/` if you installed GMT
   yourself, or `/usr/lib/gmt` if you installed GMT with a package
   manager.
2. `NETCDFHOME`: the base directory of the netcdf libraries,
   e.g. `/usr/local/src/netcdf-3.5.0/` or `/usr`.
3. `HC_HOME` (optional): by default, object files and binaries go to
   `objects/` and `bin/` in the current directory. If `HC_HOME` is
   set (e.g. `/usr/local/`), they go to `$HC_HOME/objects` and
   `$HC_HOME/bin`.
4. `ARCH` (optional): to put object files and binaries into
   architecture dependent subdirectories, e.g. for NFS mounted
   directories shared between machines. One way is to use the output
   of `uname`:
   ```
   export ARCH=`uname -m | gawk '{print(tolower($1))}'`
   ```

The Makefile uses the commonly defined compiler variables `CC`,
`F90`, `CFLAGS`, `LD`, and `LDFLAGS`. To make static executables,
set `LDFLAGS="-static"`. With all things set up,

```
make all
```

compiles all programs. See the `Makefile` and `Makefile.include`
for comments and what to modify. The GMT and netcdf libraries are
only linked into the GMT based tools.

What is described below is the `hc` Hager & O'Connell (1981) forward
flow and geoid computation. Plate motions from the torque balance on
rigid plates, following the Ricard & Vigny (1989) method, are computed
with `hc -plates`, see [Plate motions](#plate-motions).

## Running hc

Usage is described in the help page that is displayed for `hc -h`,
reproduced below. The default input file names assume that `hc` is
run from the main hc directory, e.g.

```
bin/hc -vvv
```

computes a flow solution for the example density model and viscosity
structure in `example_data/` with lots of output. Also see SEATREE
(https://github.com/thwbecker/seatree/) for a graphical user
interface, and the example scripts in `tools/`.

```
hc - perform Hager & O'Connell flow computation

This code can compute velocities, tractions, and geoid for simple density distributions
and plate velocities using the semi-analytical approach of Hager & O'Connell (1981).
This particular implementation illustrates one possible way to combine the HC solver routines.
Based on code by Brad Hager, Richard O'Connell, and Bernhard Steinberger.
This version by Thorsten Becker, with contributions by Craig O'Neill.
Copyright (c) 2004-2026 Thorsten Becker, GPL, see README.md
usage example:

hc -vvv

Compute mantle flow solution using the default input files:
  viscosity profile example_data/visc.dat
  density profile   example_data/dens.sh.dat
  earth model       prem/prem.dat
(i.e. hc is expected to be run from the main hc directory).
and provide lots of output. Default setting is quiet operation.

See README.md in the installation directory for example for how to plot output, and
https://github.com/thwbecker/seatree/ for a graphical user interface.
https://twb.ig.utexas.edu/ugesce.html for a VirtualBox install.

density anomaly options:
-dens	name	use name as a SH density anomaly model (example_data/dens.sh.dat)
		All density anomalies are in units of 1% of PREM, all SH coefficients
		in Dahlen & Tromp convention.
-dshs		use the short, Becker & Boschi (2002) format for the SH density model (OFF)
-ds	val	density scaling factor (0.2)
-dnp		do not scale density anomalies with PREM but rather mean density (OFF)
-dsf	file	read depth dependent density scaling from file
		(overrides -ds, OFF), use pdens.py to edit

Earth model options:
-prem	name	set Earth model to name (prem/prem.dat)
-vf	name	viscosity structure filename (example_data/visc.dat), use pvisc.py to edit
		This file is in non_dim_radius viscosity[Pas] format

boundary condition options:
-fs		perform free slip computation (ON)
-ns		perform no slip computation (OFF)
-pvel	name	set prescribed surface velocities from file name (OFF)
		The file (e.g. example_data/pvel.sh.dat) is based on a DT expansion of cm/yr velocity fields.
-vshs		use the short format (only lmax in header) for the plate velocities (OFF)
-rnr		remove any net rotation component from the plate velocities (OFF)
-vdir		velocities are given in files name/vel.1.ab to vel.140.ab for different times,
		-140 to -1 Ma before present, where name is from -pvel
-vtime	time	use this particular time step of the plate velocities (-1)

solution procedure and I/O options:
-solver	val	poloidal solver: 0: original propagator matrix (inaccurate for l > ~50), 1: multiple shooting (stable for high l) (1)
-msg	val	multiple shooting: max growth factor (r2/r1)^(2l+3) per interval (10000)
-cbckl	val	will modify CMB boundary condition for all l > val with solver kludge (2147483647)
-ng		do not compute and print the geoid (1)
-ag		compute geoid at all layer depths, as opposed to the surface only
-pptsol		print pol[6] and tor[2] solution vectors (OFF)
-px		print the spatial solution to file (OFF)
-ascii		write the spherical harmonic solution in ASCII instead of binary (OFF)
-rtrac		compute srr,srt,srp tractions [MPa] instead of velocities [cm/yr] (default: vel)
-htrac		compute stt,stp,spp tractions [MPa] instead of velocities [cm/yr] (default: vel)
-pk		compute geoid and radial traction kernels for the density
		layers and degrees of the density model, write them to
		geoidk.dat, rtrack_surf.dat and rtrack_cmb.dat, no other output
-v	-vv	-vvv: verbosity levels (0)
```

## Other binaries and tools

| Binary | Purpose |
|---|---|
| `hc` | forward flow, traction and geoid computation |
| `hc_visc_scan` | parameter space scan over layered viscosities, computes geoid correlations on the fly; `tools/drive_visc_scan` runs a set of scans, `tools/plot_visc_scan` plots them |
| `hc_invert_dtopo` | dynamic topography inversion (experimental) |
| `hc_extract_sh_layer` | extract spherical harmonic expansions of one layer from the binary solution files |
| `hc_extract_spatial` | convert the solution to VTK files for paraview |
| `sh_syn`, `sh_ana` | spherical harmonics synthesis and analysis (GMT build only) |
| `sh_corr`, `sh_power` | correlation and power of spherical harmonic expansions |
| `rotvec2vel` | plate velocities from rotation vectors (NNR-MORVEL56) |
| `hc_plates_test` | tests of the plate geometry used by `hc -plates` (`synth`, `file`), and plate codes of points (`locate boundaries < lon lat`) |

The scripts in `tools/` find the hc directory from their own location,
so they can be run from the main directory as `tools/script`, as long
as the code has been compiled (binaries in `bin/`):

| Script | Purpose |
|---|---|
| `calc_vel_and_plot` | compute velocities or tractions and plot them with GMT |
| `calc_dyn_topo` | compute radial tractions and dynamic topography |
| `compute_and_extract_tractions` | tractions for free slip and plate boundary conditions |
| `plot_geoid` | predicted vs. observed geoid map |
| `plot_spectral_model`, `plot_spatial_model` | plot layers of a solution |
| `hc2gmt`, `calc_rms` | convert spatial output (`-px`) to GMT grids and compute RMS values |
| `drive_visc_scan`, `plot_visc_scan` | viscosity scans and plots |
| `pvisc.py`, `pdens.py` | graphical editors for viscosity and density scaling files (python 2, GTK) |
| `test_sh_routines`, `test_codes`, `test_grdgrd2correlation`, `compare_solution_methods`, `run_bench` | legacy tests and benchmarks, partly relying on tools outside of hc |
| `make_binary_package` | build a binary distribution directory |

Several of the plotting scripts need GMT, and some rely on further
tools (e.g. `shsyn` from the shansyn package) that are noted in the
script headers.

## Solvers and known limitations

The original, propagator matrix solution of the poloidal problem
(`src/hc_polsol.c`, `-solver 0`) becomes inaccurate for moderately
high maximum degrees (roughly L > 50 in double precision, depending
on the viscosity structure; at L = 127, degrees above about 80 are
wrong by order unity). The CMB boundary condition can be modified for
high degrees with a kludge following Steinberger & Torsvik (2012),
see `-cbckl`, which only applies to this solver.

Since November 2026, the default is a multiple shooting solver,
`-solver 1` (`src/hc_polsol_ms.c`, written by Claude/Anthropic with
T. Becker). It uses the same propagators, sources, and boundary
conditions, but solves for the state vectors at all levels at once in
a banded linear system, which stays accurate for arbitrary L in
double precision. It agrees with the propagator solution to about
1e-10 where the latter is accurate, is insensitive to the layering,
and has been tested up to L = 255. The levels are subdivided such
that the propagator growth per interval, (r2/r1)^(2L+3), stays below
the `-msg` value (1e4 by default; results do not depend on this
setting in practice). The cost is about one second for L = 255 with
26 layers. The header of `src/hc_polsol_ms.c` explains the method and
the reasons for the instability of the propagator approach in more
detail. Earlier versions offered a long double ("quad precision")
compile option; this was removed since it did not compile with the
generated prototypes and only addressed part of the problem.

The toroidal solution (`src/hc_torsol.c`, plate velocity driven flow)
is computed in double precision by propagation from the CMB without
modifications for high degrees. This is accurate for all degrees,
since only one solution has to be normalized and no system has to be
solved: compared with a 200 digit calculation of the same algorithm
for the layering of the example data, the relative error was between
1e-14 and 1e-13 for degrees up to 255 (tests 12/2026). Unlike in the Fortran
code this was derived from, no changes were needed.

The dynamic topography inversion (`hc_invert_dtopo`) is incomplete.

## Tests

| Target | What it does |
|---|---|
| `make test` | runs the regression tests in `test/` (using `example_data/`) for both the propagator matrix (`-solver 0`) and the multiple shooting (`-solver 1`) solver against reference output computed with the propagator solver at lmax = 31 (the kernel references with the multiple shooting solver), checks that the geoid and radial tractions reconstructed from the kernels (`-pk`) match the direct solution, checks the stability of the multiple shooting solver at lmax = 127, with and without plate velocities, and tests the plate motion computation (`-plates`): the plate geometry with `hc_plates_test` (synthetic geometries with exactly known answers, and the NUVEL boundaries), the Euler vectors against a reference, and their consistency (symmetric interaction matrix, torque balance, no net rotation) |
| `make test_asan` | rebuilds with address/undefined behavior sanitizers and runs the tests with those binaries |

`test/propagator_stability.sh` is a diagnostic that measures the
round off amplification of a solver with increasing lmax.

## File formats

### Spherical harmonics

All single layer spherical harmonics are in the fully normalized,
physical convention, e.g. Dahlen & Tromp (1998).

**(A) Regular (long) format**, which allows for both scalar and vector
harmonics. All spherical harmonics files have a header

```
lmax layer_i zlabel_i nlayer nrset type
```

| Field | Meaning |
|---|---|
| `lmax` | maximum l of expansion |
| `layer_i` | layer number, from 0 ... nlayer |
| `zlabel_i` | depth label of this layer, in km (positive, from 0 at the surface to 2871 at the CMB) |
| `nlayer` | number of layers |
| `nrset` | number of spherical harmonic coefficient sets |
| `type` | 0 for Rick, 1 for HealPix etc. (determines only the internal representation, externally all is physical convention) |

1. Scalar fields with layers (e.g. `hc_assign_density`, which calls
   `sh_read_parameters`, `sh_init_expansion`, `sh_read_coefficients`):
   header with `nrset == 1`, followed by the coefficients, unformatted
   ```
   a00 b00
   a10 b10
   a11 b11
   a20 b20
   a21 b21
   ...
   ```
2. Surface velocity fields: header, e.g. `127 0 0 1 2 0` (`nrset == 2`
   for poloidal and toroidal fields), followed by
   ```
   a00p b00p a00t b00t
   a10p b10p a10t b10t
   ...
   ```

**(B) Short format**, as above, but with only a single integer,
`lmax`, as the header of each spherical harmonic expansion (the
tomographic models in `tomography/` use this format, select it with
`-dshs`).

### Other input files

1. Viscosity structure (`hc_assign_viscosity`, `-vf`): an unformatted
   list of
   ```
   r_i e_i
   ```
   with radius (radius of layer / Earth radius) and viscosity (in Pas),
   read until end of file. Each value determines the viscosity upward
   until the next entry. Use the graphical tool `tools/pvisc.py` to
   edit such files.
2. Depth dependent density scaling (`-dsf`): same format, but `d_i`
   are the depth dependent scaling factors (this overrides `-ds`).
   Use `tools/pdens.py` to edit such files.

### Output files

After a regular run, `vel.sol.bin` holds the velocity solution (cm/yr)
in binary format (`rtrac.sol.bin` for tractions with `-rtrac`,
`vel.sol.dat` in ASCII with `-ascii`). These files can be read with
`hc_extract_sh_layer`. `geoid.ab` holds the geoid in meters as a
spherical harmonic expansion, `vdepth.dat` the depths of the solution
layers, and `dscaled.sol.bin` the scaled density anomalies.

## Using the output

1. Extract the spherical harmonic expansion of the radial velocity at
   layer 2:
   ```
   hc_extract_sh_layer vel.sol.bin 2 1
   ```
2. The same, converted to a spatial expansion:
   ```
   hc_extract_sh_layer vel.sol.bin 2 1 0 | sh_syn
   ```
3. Poloidal and toroidal velocity at layer 5, converted to a spatial
   expansion of v_theta, v_phi:
   ```
   hc_extract_sh_layer vel.sol.bin 5 2 0 | sh_syn
   ```
   Also see `tools/calc_vel_and_plot` for suggestions on how to
   convert and plot the output.
4. Convert velocity output and density anomalies into a binary VTK
   file for paraview, and load the view in `tools/hc_world.pvsm` to
   get `tools/hc_world.png`:
   ```
   hc_extract_spatial vel.sol.bin -2 6 dscaled.sol.bin > vel.vtk
   paraview --state=tools/hc_world.pvsm
   ```

## Kernels

With `-pk`, `hc` computes geoid and radial traction kernels instead
of a flow solution (`src/hc_kernel.c`, following the kernel
calculation of B. Steinberger's Fortran code). For each density layer
of the density model, a unit density anomaly (order m = 0, all
degrees) is placed at that layer and the flow is solved with the
surface boundary condition of the run and the selected poloidal
solver. The surface is free slip by default and with `-fs`, and no
slip with `-ns` or `-pvel`; plate velocities are not used. The density
anomaly coefficients of the model are not used, only its layer depths
and maximum degree (with `-pvel`, the maximum degree of the plate
velocities, which `hc` then also uses for the density model). The
kernels do not depend on the order m.

Three dimensionless kernels are written, for layer i and degree l:

| File | Kernel |
|---|---|
| `geoidk.dat` | geoid: K_N(l,i) = N (2l+1) g / (4 pi G R drho dr_i) |
| `rtrack_surf.dat` | radial traction at the surface: K_S(l,i) = s_surf / (drho g dr_i) |
| `rtrack_cmb.dat` | radial traction at the CMB: K_C(l,i) = s_cmb / (drho g dr_i) |

N [m] is the geoid and s [Pa] the radial traction as `hc` writes them
(`geoid.ab` and `-rtrac` output, same sign convention), for a density
anomaly drho [kg/m^3] in layer i of thickness dr_i [m]. dr_i is the
thickness `hc` assigns to the layer (from the midpoints between
layers). g is the constant gravitational acceleration (10 m/s^2), G the
gravitational constant (6.6742e-11 m^3/kg/s^2), and R the Earth radius
from the PREM file (6371.0087714 km for `prem/prem.dat`); `-pk -v`
prints the values used. With these kernels, the geoid and radial
tractions of a density model with coefficients drho_lm(i) [kg/m^3] are

    N_lm = 4 pi G R / ((2l+1) g) sum_i K_N(l,i) drho_lm(i) dr_i
    s_lm = g sum_i K(l,i) drho_lm(i) dr_i,   K = K_S or K_C

which is what `hc` computes directly for the same model and boundary
condition (checked by `make test` with `test/kernel_check.awk`, which
can also serve as an example). The factor in front of the geoid sum is
3/((2l+1) rho_mean) with rho_mean = 3 g / (4 pi G R) = 5.6144 g/cm^3
for the constants of `hc`. In this normalization, a thin density layer
at radius r without any compensating boundary deformation would have
K_N = (r/R)^(l+2). The Fortran code uses the same form with the mean
density of the Earth, 5.51435 g/cm^3, instead, so that its geoid
kernels are smaller by the factor 1.0181 (for the same physical
model). K_S is defined as the radial stress kernel of the Fortran code
(input iformat = -3 there).

With the core density, G and R set to the values of the Fortran code
(in a test build), the geoid and surface radial stress kernels of
`hc` and of the Fortran code (with its multiple shooting solver, 29
layers of the P07 model, free slip, incompressible, constant gravity)
agreed to the 7 digits the Fortran code writes, for l = 2 to 63, after
the normalization factor (12/2026). The
degree one geoid is zero by construction (center of mass reference
frame), so K_N is zero for l = 1. For the example data with free slip,
K_S is 0.94 at l = 2 and 1.0 at l = 31 for the shallowest layer (72 km
depth), i.e. such loads are almost fully compensated by surface
deformation.

File format: the first line holds the number of density layers and
lmax, then one line per layer from the bottom up with the depth [km],
the layer thickness dr_i [km], and K for l = 1 ... lmax.

The multiple shooting solver (default) should be used for kernels to
degrees higher than about 30. With the propagator matrix solver
(`-solver 0`), the kernels of the example viscosity structure differ
from those of the multiple shooting solver by about 1e-6 at l = 31,
1e-4 at l = 40 and 1e-2 at l = 50 (relative to the largest value of
that degree), and by orders of magnitude at higher degrees.

Before 12/2026, `-pk` wrote the geoid at all output layers for a unit
load at one fixed density layer (the second from the bottom) to
`geoidk.dat`.

### Example: response kernel figure

`plot_kernel_figure.gmt` (bash and GMT 6) is an example of how to use
the kernels. It generates the figure of normalized response kernels
for surface and CMB dynamic topography, gravity, and the ratio of
gravity and surface topography, for an isoviscous mantle and for a
mantle with a low viscosity upper mantle, in Becker & Faccenna,
Tectonic Geodynamics (Princeton University Press). The script writes
the density layers (every 25 km) and the two viscosity profiles, runs
`hc -pk` with free slip, and plots -K_S (surface topography), K_C (CMB
topography), K_N (gravity: free air gravity normalized by its value
for an uncompensated surface load, which equals the geoid kernel for
l >= 2) and K_N/(-K_S), for l = 2 ... 31. The plotting follows the
original GMT script for the book: the kernels are gridded with
`surface`, interpolated linearly in depth with `grdsample`, and shown
with the scientific color maps devon, vik and roma, using the settings
of T. Becker's `gmt.conf` (lengths in inches, Palatino fonts).
`kernel_figure_gmt.pdf` is its output. `plot_kernel_figure.py` makes a
similar figure with Python and matplotlib (50 km layers, no
interpolation in depth).

The figure in the book was made by T. Becker, with kernels computed by
B. Steinberger. Compared with it, the values from `hc` agree to within
about one color step of the book figure for the topography and gravity
panels; differences are larger for the gravity/topography ratio of the
low viscosity upper mantle case, where the topography is small.

The script writes its files into the current directory, so it is
best run in a separate one, e.g. from the hc directory:

    mkdir kernel_figure
    cd kernel_figure
    ../plot_kernel_figure.gmt ../bin/hc ../prem/prem.dat kernel_figure

The arguments are the `hc` binary, the PREM file and the prefix of the
output files (prefix.pdf, prefix.png). Tested with GMT 6.5.0. From
GMT 6.5 on, colorbar annotations are scaled with the colorbar length;
the script turns that off with `colorbar -H` for GMT 6.7 and later, and
compensates for it in the font size for 6.5 and 6.6 (see the comments
in the script).

## Plate motions

`hc -plates file` computes the motions of rigid plates from the
balance of the torques that mantle flow exerts on them, following
Ricard & Vigny (1989), Lithgow-Bertelloni & Richards (1998), and Becker
& O'Connell (2001). The code (`src/hc_plates.c`,
`src/hc_plates_geom.c`, `src/hc_plates_solve.c`) was written by
Claude/Anthropic with T. Becker in 12/2026; it replaces the earlier
`hcplates` code, which is in `old/hcplates`.

Method: because the flow problem is linear, the horizontal tractions on
the base of the plates are the sum of those due to the density
anomalies with a fixed surface and those due to the motion of each
plate. Zero net torque on each of the N plates gives 3N equations

    P w = - T_d

where `T_d` are the driving torques of the density driven flow, `w`
the Euler vectors, and column (j,k) of the interaction matrix `P` holds
the torques on all plates due to a rotation of plate j about axis k
with unit rate. The tractions are evaluated at depth `-ptz` (100 km by
default) below the surface, to avoid the singular stresses at plate
boundaries; `hc` obtains them by propagating the flow solution from the
closest output layer below that depth with the analytical propagators,
which is exact since there are no sources in between. The surface
velocities of the unit rotations (e_k x r inside plate j, zero
outside) are expanded in poloidal and toroidal spherical harmonics up
to the lmax of the solution by vector harmonic analysis on a Gauss grid
of degree `-plg`, following R. O'Connell's expansion routines (Gauss
quadrature in latitude, Fourier sums in longitude, with the expansion
degree decoupled from the grid degree, as in his `plvel2sh`); the sums
run only over the points of each plate, so that all 3N fields cost
about as much as three full grid transforms. The torque component k on
plate j is the integral of the tractions times the unit rotation field
of plate j about axis k; since the tractions are band limited to lmax,
this is exactly the sum over the products of the vector harmonic
coefficients, without a grid (and identical to an integration on the
same Gauss grid). The fit to observed velocities (`-pvel`) is computed
the same way. The cost is dominated by the 3N + 1 flow solutions, with
either solver. With radial viscosity variations and a free slip CMB,
`P` has three zero singular values (a rotation of all plates together
drives a rigid rotation of the mantle without stresses), so the system
is solved by singular value decomposition, and the net rotation is
removed, giving Euler vectors in the no net rotation frame. `hc` then
computes its regular solution with the predicted plate velocities as
surface boundary condition.

Example (the setup of the plate test in `test/run_test.sh`):

    hc -dens example_data/smean.31.m.ab -dshs -vf example_data/visc.sh08 \
       -prem prem/prem.dat -plates example_data/nuvel.segments -pmin 0.01

| Option | Meaning (default) |
|---|---|
| `-plates file` | plate boundaries, see below; switches to a prescribed surface velocity |
| `-ptz z` | depth of the tractions [km] (100) |
| `-plg L` | degree of the Gauss grid for the expansion of the plate velocities (511) |
| `-pdx dx` | spacing of the output grid of plate velocities [deg] (0.5) |
| `-pmerge A:B,C:D` | merge plate A into plate B, etc. |
| `-pmin a` | merge all plates smaller than `a` [sr] into the neighbor with the longest common boundary, smallest first (boundary segment input only) |
| `-pvel file` | with `-plates`: plate velocities used only as observations; best fit Euler vectors are computed for each plate and the fit of the prediction is reported |

Input formats (detected from the file): NUVEL style boundary segments
(first line the number of segments, then for each segment a line with
two plate codes, a line with the number of points, and the points as
`lat lon`), as in `example_data/nuvel.segments` (NUVEL-1 boundaries,
DeMets et al., 1990, 14 plates including Juan de Fuca); R. O'Connell's
boundary files as read by his `plvel2sh` (a header line, the number of
segments, then for each segment a header line, the codes of the plates
on the left and the right of the direction of digitization, the number
of points, and the points as `lat lon`); and Bird (2003) `.dig` files,
either the boundary segments (`PB2002_boundaries.dig`, headers like
`AF-AN`) or the closed plate outlines (`PB2002_plates.dig`). The PB2002
files are not included here. With `-v`, `hc` reports for how many
segments the first named plate is on the left of the direction of
digitization, as in O'Connell's convention; this holds for all segments
of `example_data/nuvel.segments` and of `PB2002_boundaries.dig`
(12/2026). The code does not rely on that convention, except for
exactly two plates (see below).

| Output file | Content |
|---|---|
| `plate_euler.dat` | per plate: code, area [sr], Euler vector wx wy wz [deg/Myr], pole lon, lat and rate; with `-pvel` also the best fit observed Euler vector, and the fit in the header |
| `plate_torques.dat` | driving torques of the density anomalies [N m], exerted by the mantle on the plates |
| `plate_pmat.dat` | interaction matrix [N m per deg/Myr] |
| `plate_vel.dat` | lon, lat, plate index, east and north velocity [cm/yr] on a regular grid |
| `pvel_plates.ab` | the predicted velocities as poloidal/toroidal expansion, in the format read by `-pvel` |

The fit measures are the linear (not mean removed) correlation r and
the variance reduction VR of the 3N Cartesian components of the Euler
vectors, and the same with the components of each plate weighted by
its area (rw, VRw), cf. Becker & O'Connell (2001), eq. (4).

Plate geometry: consecutive points are connected by great circle
arcs, and all computations use unit vectors, without approximations.
Segment end points that agree within 0.01 deg are snapped to common
nodes, so that neighboring plates use identical vertices, and the
segments of each plate are chained into closed rings. For segment
input, the side of each ring on which its plate lies follows from the
fact that the two plates sharing a segment traverse it in opposite
directions; the remaining global sign is fixed by requiring that the
plate areas add up to 4 pi (for exactly two plates both signs do, and
O'Connell's convention is used, i.e. the plate named first is on the
left of the direction of digitization). For closed outline input, the plate is the smaller side of its
ring. Plate areas follow from sums of signed spherical triangle areas
(Van Oosterom and Strackee, 1983). Grid points are assigned by latitude
scanlines, with arcs split at their latitude extrema and crossings
computed analytically, starting from a reference point on a meridian
that avoids all vertices, so that boundaries through the poles are not
a problem. Tests (`hc_plates_test`): random partitions of the sphere by
great circles, including the equator and meridians, and random
polygons, including at the poles, on the date line, star shaped, and
as small as 0.01 deg, were assigned without error for about 386
million test points, with areas exact to about 1e-15 sr; for the NUVEL
and PB2002 boundaries, regular grids from 0.5 to 0.01 deg were
partitioned without points in no or several plates, also after random
rotations of the input, which change the areas by less than 1e-13 sr.
Assigning a 0.01 deg global grid (6.5e8 points) to the 52 PB2002
plates took about 3 s (one core, 12/2026).

Notes and limitations:

- The results depend on the depth of the tractions. With
  `example_data/visc.sh08`, whose stiff top layer ends at 100 km, using
  50 km instead of 100 km changed the Euler vectors by 73% (rms over
  the NUVEL plates), 150 km by 31%. The traction depth should be chosen
  below the stiff lithosphere of the viscosity profile.

- Small plates are not resolved at moderate lmax: at lmax = 31, Juan de
  Fuca (0.007 sr) gets about 15 deg/Myr, and some of the 52 PB2002
  plates get up to 30 deg/Myr. They can be merged into neighbors with `-pmin`
  or `-pmerge`. With the example density and viscosity models and the
  NUVEL velocities of `example_data/pvel.sh.dat` as observations, the
  fit was r = rw = 0.66 for the NUVEL plates with Juan de Fuca merged
  into the Pacific, and r = 0.82, rw = 0.71 for the 14 PB2002 plates
  larger than 0.1 sr (12/2026).

- Compared with `-plg 1023`, the Euler vectors for the NUVEL plates
  changed by at most 0.9% (0.3% rms) for the default `-plg 511`, 1.5%
  (0.7% rms) for `-plg 255`, and 9% (4% rms) for `-plg 127`; the
  remaining dependence is due to the representation of the plate
  boundaries on the grid. With the default grid, a run at lmax = 31
  took about 2 s with the 14 NUVEL plates and 6 s with the 52 PB2002
  plates, at lmax = 63 (set by `-pvel example_data/pvel.sh.dat`) about
  7 s and 20 s (one core, 12/2026).

- Only the torques of the mantle flow tractions are included, not
  lithospheric or plate boundary forces, and there is no inversion for
  scaling factors (Becker & O'Connell, 2001, section 2.4).

- Not tested: the compressible case. Phase boundaries between the
  traction depth and the output layer below it are not handled (the
  code stops).

## Spherical harmonics tools

1. Convert scalar values from a GMT/netcdf grd file into a spherical
   harmonics expansion of degree 127: obtain the data at the Gaussian
   integration points, then expand
   ```
   sh_ana -127 | grdtrack -Lx -G$datadir/etopo5/etopo5.1.grd > etopo5.dat
   cat etopo5.dat | sh_ana 127 > etopo5.ab
   ```
   or use the grd file directly
   ```
   sh_ana 127 $datadir/etopo5/etopo5.1.grd
   ```
2. Convert spherical harmonics to a spatial expansion:
   ```
   cat etopo5.ab | sh_syn > etopo5.127.dat
   ```

Note that `sh_syn` and `sh_ana` are only example implementations of
the subroutines, with very limited functionality. For a more useful
spherical harmonics package, see shansyn at
https://twb.ig.utexas.edu/sdata.html. Also note the helper programs
`sh_corr` and `sh_power`.

## SEATREE and UGESCE

HC is a module of the Solid Earth Teaching and Research Environment
(SEATREE, https://github.com/thwbecker/seatree), which provides a
graphical user interface to flow computations and plotting, for
selecting seismic tomography models, editing viscosity structures,
etc.

The Unified Geodynamics Earth Science Computing Environment (UGESCE,
https://twb.ig.utexas.edu/ugesce.html) provides a VirtualBox Linux
install that includes SEATREE, HC, and a range of other Earth Science
data and software, all in one (big) package, ready to go.

## References

- Becker, T.W., and O'Connell, R.J. (2001), Predicting plate velocities
  with mantle circulation models, Geochem. Geophys. Geosyst., 2,
  doi:10.1029/2001GC000171
- Becker, T.W., and Boschi, L. (2002), A comparison of tomographic and
  geodynamic mantle models, Geochem. Geophys. Geosyst., 3(1), 1003,
  doi:10.1029/2001GC000168
- Bird, P. (2003), An updated digital model of plate boundaries,
  Geochem. Geophys. Geosyst., 4(3), 1027, doi:10.1029/2001GC000252
- Dahlen, F.A., and Tromp, J. (1998), Theoretical Global Seismology,
  Princeton University Press
- DeMets, C., Gordon, R.G., Argus, D.F., and Stein, S. (1990), Current
  plate motions, Geophys. J. Int., 101, 425-478
- Dziewonski, A.M., and Anderson, D.L. (1981), Preliminary reference
  Earth model, Phys. Earth Planet. Inter., 25, 297-356
- Hager, B.H. (1984), Subducted slabs and the geoid: constraints on
  mantle rheology and flow, J. Geophys. Res., 89, 6003-6015
- Hager, B.H., and Clayton, R.W. (1989), Constraints on the structure
  of mantle convection using seismic observations, flow models, and
  the geoid, in: Mantle Convection, edited by W.R. Peltier, Gordon and
  Breach, New York, 657-763
- Hager, B.H., and O'Connell, R.J. (1981), A simple global model of
  plate dynamics and mantle convection, J. Geophys. Res., 86,
  4843-4867
- Lithgow-Bertelloni, C., and Richards, M.A. (1998), The dynamics of
  Cenozoic and Mesozoic plate motions, Rev. Geophys., 36, 27-78
- Panasyuk, S.V., Hager, B.H., and Forte, A.M. (1996), Understanding the
  effects of mantle compressibility on geoid kernels, Geophys. J. Int.,
  124, 121-133
- Ricard, Y., and Vigny, C. (1989), Mantle dynamics with induced plate
  tectonics, J. Geophys. Res., 94, 17543-17559
- Richards, M.A., and Hager, B.H. (1984), Geoid anomalies in a dynamic
  Earth, J. Geophys. Res., 89, 5987-6002
- Steinberger, B. (2000), Slabs in the lower mantle - results of dynamic
  modelling compared with tomographic images and the geoid,
  Phys. Earth Planet. Inter., 118, 241-257
- Steinberger, B., and Torsvik, T.H. (2012), A geodynamic model of plumes
  from the margins of Large Low Shear Velocity Provinces,
  Geochem. Geophys. Geosyst., 13, Q01W09, doi:10.1029/2011GC003808

Other tools in this distribution:

- Argus, D.F., Gordon, R.G., and DeMets, C. (2011), Geologically current
  motion of 56 plates relative to the no-net-rotation reference frame,
  Geochem. Geophys. Geosyst., 12, Q11001, doi:10.1029/2011GC003751
  (NNR-MORVEL56 rotation vectors in `rotvec2vel`)
- Milner, K., Becker, T.W., Boschi, L., Sain, J., Schorlemmer, D., and
  Waterhouse, H. (2009), The Solid Earth Research and Teaching
  Environment: a new software framework to share research tools in
  the classroom and across disciplines, Eos Trans. AGU, 90(12), 104
  (SEATREE)

## Changes

- 12/2026: plate motions from the torque balance (`-plates`,
  `src/hc_plates.c`, `src/hc_plates_geom.c`, `src/hc_plates_solve.c`,
  test program `hc_plates_test`, Claude/Anthropic with T. Becker, with
  the expansion and the boundary file conventions following R.
  O'Connell's plate expansion routines), see
  [Plate motions](#plate-motions); `hcplates/` moved to `old/hcplates`.
- 12/2026: kernel computation (`-pk`, `src/hc_kernel.c`, Claude/Anthropic
  with T. Becker, following B. Steinberger's Fortran code): geoid and
  surface and CMB radial traction kernels for all density layers and
  degrees, see [Kernels](#kernels); this replaces the previous `-pk`
  output. `hc_polsol` takes the density layer for kernel mode as an
  argument instead of a fixed layer, and `hc_solve` no longer has a
  kernel argument. Tests for the kernels, their consistency with the
  direct solution, and the layer independence with plate velocities at
  lmax = 127 added to `test/run_test.sh`. The toroidal solution was
  checked against a 200 digit calculation and needed no changes.
  Example scripts `plot_kernel_figure.gmt` and `plot_kernel_figure.py`
  for the response kernel figure of Becker & Faccenna, Tectonic
  Geodynamics.
- 11/2026: multiple shooting poloidal solver (`src/hc_polsol_ms.c`,
  Claude/Anthropic with T. Becker) added and made the default
  (`-solver 1`); the original propagator matrix solver remains
  available as `-solver 0`. Banded LU routines in `src/hc_matrix.c`.
  Regression test suite in `test/` (`make test`, `make test_asan`).
  Sources moved to `src/`, scripts to `tools/` (they locate the hc
  directory themselves and can be run as `tools/script` from the main
  directory), data files to `example_data/`, `dscale/`, `geoid/`,
  `viscosity/`; default input file names now point to
  `example_data/`. README converted to Markdown. Fixes: heap overflow
  in the four layer viscosity mode (`hc_visc_scan`), out of bounds
  read in the `dvisc` assignment, `nprops_max` too small for few
  density layers, correlation lmax typo, 3 x 3 solver rewritten (no
  longer Numerical Recipes derived), long double/float precision
  options removed, `-ascii` output option, `make all_no_gmt` without
  GMT libraries, references and citations in README and code.
- 2025: version 1.1.2.

## Copyright

Copyright (c) 2004-2026 Thorsten Becker, twb@ig.utexas.edu. All of
the HC code is distributed under the GNU General Public License, see
`COPYING`.

Parts of this software are derived from Numerical Recipes code: the
Gauss-Legendre quadrature (`rick_gauleg` in `src/rick_sh_c.c`) and the
FFT routines (`src/rick_fft_c.c`) used by the spherical harmonics
transforms, and, in the related tools, `src/fitxyee_util.c` and
`src/correl_nr_util.c`, which are copies of Numerical Recipes
routines. Copyright for those is with the Numerical Recipes authors.
(The 3 x 3 solver in `src/hc_matrix.c` used to be adapted from
Numerical Recipes as well, it is now an independent implementation.)
`src/ggrd_grdtrack_util.c` contains code derived from GMT, copyright
P. Wessel and W.H.F. Smith.
