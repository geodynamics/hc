# HC: a global mantle circulation solver

Version 2.1, December 2026

Thorsten Becker, thwbecker@post.harvard.edu, https://twb.ig.utexas.edu/

HC is a global mantle circulation solver following Hager & O'Connell
(1981) which can compute velocities, tractions, and the geoid for
arbitrary density distributions and purely radial viscosity
variations.

HC can be used for forward computations of mantle flow, i.e. the
velocities, tractions, and geoid due to given density anomalies, with
free slip, no slip, or prescribed plate velocities at the surface
(`hc`, as also used by the graphical user interface SEATREE). It can
also be used for the inverse computation of plate velocities from the
balance of the torques that mantle flow exerts on rigid plates, which
can then be compared with observed plate motions (`hc -plates`, see
[Plate motions](#plate-motions)). `hc_visc_scan` implements one way
of using the code for parameter space exploration: it scans layered
viscosity structures in terms of their predictions of the geoid. The
example scripts in the main directory (see [Examples](#examples)) show
how to compute and plot mantle flow, the geoid, plate motions, and
response kernels.

This code is based on Fortran routines by Brad Hager, Richard
O'Connell, and most recently Bernhard Steinberger, who made several
modifications. This version is by Thorsten Becker. Craig O'Neill
contributed to an earlier plate velocity code, which is kept in
`old/hcplates`. The multiple shooting poloidal solver
(`src/hc_polsol_ms.c`), the banded LU routines, the regression test
suite (`test/`) and a number of fixes (November 2026), and the kernel
computation, the plate motion code, and the example scripts (December
2026) were written by Claude (Anthropic) in collaboration with
Thorsten Becker.

## Contents

- [Directory layout](#directory-layout)
- [How to cite](#how-to-cite)
- [Installation](#installation)
- [Running hc](#running-hc)
- [Examples](#examples)
- [Other binaries and tools](#other-binaries-and-tools)
- [Solvers and known limitations](#solvers-and-known-limitations)
- [Tests](#tests)
- [File formats](#file-formats)
- [Using the output](#using-the-output)
- [Kernels](#kernels)
- [Plate motions](#plate-motions)
- [Spherical harmonics tools](#spherical-harmonics-tools)
- [SEATREE](#seatree)
- [References](#references)
- [Copyright](#copyright)

## Directory layout

| Directory | Content |
|---|---|
| `src/` | C sources and headers of the solver (`hc_*.c`) and its programs; subdirectories `sh/` (spherical harmonics routines and tools), `plates/` (plate motions, `hc -plates`), and `ggrd/` (interface to GMT 6 or GMT 4 grids, only built with GMT) |
| `tools/` | helper scripts (plotting, benchmarks, drivers), see below |
| `test/` | regression tests, run with `make test` |
| `doc/` | documentation of parts of the code (`plates.md`: plate motions) |
| `example_data/` | example density, viscosity, plate velocity, plate boundary (NUVEL-1, PB2002 of Bird, 2003), Euler vector, and reference geoid files, and the input files and scripts of the CIG global mantle flow benchmark (`cig_bench.tgz`); sources of the plate and tomography files in `example_data/README.md` |
| `prem/` | PREM model files |
| `tomography/` | a collection of tomographic models in the hc short format |
| `viscosity/` | viscosity profiles |
| `dscale/` | depth dependent density scaling files |
| `geoid/` | observed geoid expansions (EGM2008, ITG), each in a Chambat and a Nakiboglu corrected version |
| `old/hcplates/` | earlier plate velocity code (C. O'Neill, after C. Lithgow-Bertelloni), replaced by `hc -plates`, kept for reference |
| `anisotropic_viscosity/` | anisotropic viscosity experiments |
| `docker/` | Dockerfile for a container with a built version (GMT 6 from the Ubuntu packages) |
| `bin/`, `objects/` | created by `make` |

More input files are in the HC data directory of SEATREE,
https://github.com/thwbecker/seatree/tree/master/python3/data/hc:
seismic tomography models, viscosity profiles, density scaling files,
and observed geoids (most of which are also in `tomography/`,
`viscosity/`, `dscale/`, and `geoid/` here), and plate velocity
expansions in several reference frames (NUVEL-1A and MORVEL based,
among others), which are only there.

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
Steinberger (2000), see [References](#references). For the plate motion
computation (`hc -plates`), see the references in
[doc/plates.md](doc/plates.md#11-references), and for the example plate
boundaries and Euler vectors, [example_data/README.md](example_data/README.md).

## Installation

The code should compile on any basic UNIX/Linux system. The core
programs need nothing but a C compiler and `make`; `sh_ana`, the grid
output of `sh_syn`, and the GMT based tools additionally need the GMT
libraries, version 6 (the default) or 4. The example scripts (see
[Examples](#examples)) use GMT 6 as an external program.

### Without GMT

```
make all_no_gmt ADD_FLAGS=-DNO_GMT
```

or switch the include line in the `Makefile` to
`Makefile.include_no_gmt`. This builds `hc`, `hc_visc_scan`,
`hc_invert_dtopo`, `hc_extract_sh_layer`, `hc_extract_spatial`,
`hc_plates_test`, `rotvec2vel`, `print_gauss_lat`, `sh_syn`,
`sh_corr`, `sh_power`, `sh_extract_layer` and `gaussp` into `bin/`.

### With GMT 6

The default build uses GMT 6. The compiler and linker flags are
taken from `gmt-config --cflags` and `gmt-config --libs`, so
`gmt-config` has to be in the path (on Debian/Ubuntu, it comes with
the package `libgmt-dev`). Only GMT's public API (`gmt.h`) is used:
the grids are read with GMT, which also fills the padding of the
grids according to the boundary conditions, and the bilinear and
nearest neighbor interpolation is done in `src/ggrd`, following GMT's
own routine. No other headers or libraries (e.g. GDAL) are needed,
whichever optional libraries GMT itself was built with. Tested with
GMT 6.5.0.

The optional variables `HC_HOME` and `ARCH` (see below) can be used
as for GMT 4. With these set up,

```
make all
```

compiles all programs. The settings are in `Makefile.include`.

### With GMT 4

```
make GMT=4 all
```

uses `Makefile.include_gmt4` instead. The Makefile then assumes that
the following environment variables are set:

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

(here `make GMT=4 all`) compiles all programs. See the `Makefile` and
`Makefile.include_gmt4` for comments and what to modify. For both GMT
versions, the GMT (and netcdf) libraries are only linked into the GMT
based tools.

The GMT 4 and GMT 6 versions of the grid routines were compared when
the GMT 6 version was written (December 2026), for global, regional,
and Cartesian grids, gridline and pixel registration, grids with NaN
nodes, all boundary condition flags, bilinear and nearest neighbor
interpolation, and 3-D grids, with GMT 4.5.18 and GMT 6.5.0. The
interpolated values agreed to at least 9 significant digits; where
they were not identical in all digits (about 0.4% of the values), the
relative differences were below 2e-11. These remaining differences
come from the grid coordinates, which GMT 6 computes slightly
differently from GMT 4 (in the last digits) when the increments or
bounds are not exactly representable, e.g. for 0.1 degree grids. The
output of `sh_ana`, `grdgrd2correlation`, and the velocity grids read
by `ggrd_read_vel_grids` was identical. The interpolation took about
the same time per point (between 10% longer and 25% shorter than with
GMT 4, depending on grid size and method); the GMT 6 programs take
about 10 to 15 ms longer to start.

Two further differences: for grids with an odd number of nodes
including the padding, the size of each layer, `mm` in `struct
ggrd_gt`, is one larger with GMT 6, since GMT 6 rounds the grid size
up to an even number. For gridline registered global grids whose
repeated 0 and 360 degree columns are not exactly the same, GMT 4 and
GMT 6 may use either of them for points within one grid cell of 360
degrees.

### Single precision

By default, the code is compiled in double precision. With
`-DHC_PRECISION=8` added to `ADD_FLAGS`, e.g.

```
make all_no_gmt ADD_FLAGS="-DNO_GMT -DHC_PRECISION=8"
```

the main floating point type (`HC_PREC`, used for the input and
output fields and the spherical harmonic expansions) is `float`. The
propagators, the propagated solutions, the multiple shooting system,
and the toroidal solution vectors use `HC_HIGH_PREC`, which is
`double` for both precisions. `hc -h` reports the precision. In tests
(12/2026, free slip geoid of the example model at lmax = 31), the
single precision geoid agreed with the double precision one to between
2e-7 and 3e-6 per degree, for both solvers, and the regression tests
passed with a tolerance of 1e-4 (`make test_float`, which builds into
`objects/float` and `bin/float`).

The function prototypes for both precisions are generated with
`cproto`: `src/hc_auto_proto_double.h` and `src/hc_auto_proto_float.h`
(selected by `src/hc_auto_proto.h`), and for the GMT based tools
`src/ggrd/hc_ggrd_auto_proto_double.h` and
`src/ggrd/hc_ggrd_auto_proto_float.h`. `make proto` and `make
ggrd_proto` generate them if they are missing, so remove them to
regenerate the prototypes after changing the arguments of a function.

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
structure in `example_data/` with lots of output. Also see the
example scripts described in [Examples](#examples), the scripts in
`tools/`, and SEATREE (https://github.com/thwbecker/seatree/) for a
graphical user interface.

```
hc - perform Hager & O'Connell flow computation

This code can compute velocities, tractions, and geoid for simple density distributions
and plate velocities using the semi-analytical approach of Hager & O'Connell (1981).
This particular implementation illustrates one possible way to combine the HC solver routines.
Based on code by Brad Hager, Richard O'Connell, and Bernhard Steinberger.
This version by Thorsten Becker, with contributions by Craig O'Neill.
Copyright (c) 2004-2026 Thorsten Becker, GPL, see README.md
usage example:

bin/hc -vvv

Compute mantle flow solution using the default input files:
  viscosity profile example_data/visc.dat
  density profile   example_data/dens.sh.dat
  earth model       prem/prem.dat
(i.e. hc is expected to be run from the main hc directory).
and provide lots of output. Default setting is quiet operation.

See README.md in the installation directory for example for how to plot output, and
https://github.com/thwbecker/seatree/ for a graphical user interface.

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
-plates	file	compute plate motions from the torque balance on the plates given
		by the boundaries in file (NUVEL, O'Connell, or Bird .dig format), write
		plate_euler.dat, plate_torques.dat, plate_pmat.dat, plate_vel.dat, pvel_plates.ab, plate_ids.dat, plate_boundaries.gmt, and use
		the predicted velocities as surface boundary condition. With -pvel,
		those velocities are only used for comparison (see README)
-ptz	val	depth of the tractions for -plates [km] (100)
-pdx	val	spacing of the -plates velocity and plate id output grids [deg] (0.5)
-plg	val	degree of the -plates Gauss grid for the expansion of the plate velocities (511)
-pmerge	A:B,..	for -plates, merge plate A into plate B (e.g. small plates), several
		pairs separated by commas
-pmin	val	for -plates, merge all plates smaller than val [sr] into the neighbor
		with the longest common boundary, smallest first (boundary segment input)
-pobs	file	for -plates, observed Euler vectors to compare with, lines with plate code
		and wx wy wz [deg/Myr], codes as in the boundary file; their net rotation over
		the plate geometry is removed if all plates have one (writes plate_fit.dat)
-pfmin	val	for -plates, leave plates smaller than val [sr] out of the fit measures;
		they remain part of the torque balance and of the net rotation (0)
-v	-vv	-vvv: verbosity levels (0)
```

## Examples

The following example scripts (bash and GMT 6, tested with GMT 6.5.0)
are in the main directory. They find the hc directory from their own
location and use the binaries in `bin/`, so the code has to be
compiled first. They write their files to the current directory and
are therefore best run in a separate one, e.g. from the hc directory

    mkdir flow
    cd flow
    ../flow_example.gmt

The plots use T. Becker's GMT settings (lengths in inches, Palatino
fonts).

| Script | Example |
|---|---|
| `flow_example.gmt` | forward mantle flow: velocities driven by density anomalies from seismic tomography, with a free slip surface or prescribed plate velocities; maps of the radial and horizontal velocities at four depths |
| `geoid_example.gmt` | the geoid of a simple free slip model, compared with the observed geoid; maps and correlation per degree |
| `plate_motions_example.gmt` | plate motions from the torque balance on the plates for three plate geometries, compared with observed plate motions, see [Plate motions](#plate-motions) |
| `plot_kernel_figure.gmt` | response kernels for topography and the geoid, see [Kernels](#kernels) |

`flow_example.gmt [hc binary] [output prefix] [bc] [dscale]` computes
the flow driven by the smean tomography model (Becker & Boschi,
2002), `example_data/smean.31.m.ab`, converted to density with
d ln rho / d ln v_s = dscale (0.2 by default), with the four layer
viscosity of `example_data/visc.D` (lithosphere 5e22 Pa s,
asthenosphere 1e20, transition zone 1e21, lower mantle 5e22), and a
free slip surface (bc = 0, default) or the plate velocities of
`example_data/pvel.sh.dat` (bc = 1). It extracts the layers closest to
100, 650, 1500, and 2500 km depth (with plate velocities, the surface
instead of 100 km) from `vel.sol.bin` with `hc_extract_sh_layer`,
converts them to grids with `sh_syn`, and plots the radial velocity in
color (21 discrete intervals) and the horizontal velocity as arrows,
with the rms values of both.

`geoid_example.gmt [hc binary] [output prefix] [viscosity file]`
computes the geoid of the same tomography model, with the density
scaling of `dscale/dscale_0b.dat` (0.18 below 255 km, zero above), the
four layer viscosity of `example_data/visc.Dsmean_nt` (lithosphere
5.0e22 Pa s, asthenosphere 2.0e20, transition zone 1e21, lower mantle
7.9e22), and free slip at the surface and the core-mantle boundary. It
plots the predicted geoid (`geoid.ab`) and the Chambat corrected
EGM2008 geoid (`geoid/egm2008-hc-geoid.chambat.31.ab`, as used by
`tools/plot_geoid`), and their correlation per degree (`sh_corr`).
With the default settings, the correlation for degrees 2 to 20 was
0.79; with other viscosity files as third argument it was 0.73 for
`example_data/visc.D`, 0.65 for the two layer `example_data/visc.B`,
and 0.27 for the isoviscous `example_data/visc.A` (12/2026).

## Other binaries and tools

| Binary | Purpose |
|---|---|
| `hc` | forward flow, traction and geoid computation |
| `hc_visc_scan` | parameter space scan over layered viscosities, computes geoid correlations on the fly; `tools/drive_visc_scan` runs a set of scans, `tools/plot_visc_scan` plots them |
| `hc_invert_dtopo` | dynamic topography inversion (experimental) |
| `hc_extract_sh_layer` | extract spherical harmonic expansions of one layer from the binary solution files |
| `hc_extract_spatial` | convert the solution to VTK files for paraview |
| `sh_syn` | spherical harmonics synthesis (grid output only in the GMT build) |
| `sh_ana` | spherical harmonics analysis (GMT build only) |
| `sh_corr`, `sh_power` | correlation and power of spherical harmonic expansions |
| `rotvec2vel` | plate velocities from rotation vectors (NNR-MORVEL56) |
| `hc_plates_test` | tests of the plate geometry used by `hc -plates` (`synth`, `file`), and plate codes of points (`locate boundaries < lon lat`) |
| `sh_legendre_test` | test of the Legendre functions and Gauss points of the spherical harmonics routines: normalization by Gauss quadrature, for a given lmax (default 1023) |

Most of the scripts in `tools/` find the hc directory from their own
location, so they can be run from the main directory as
`tools/script`, as long as the code has been compiled (binaries in
`bin/`):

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
generated prototypes and only addressed part of the problem. The
single precision option (see [Single precision](#single-precision))
keeps the propagation in double precision. Until 12/2026, the three
propagated solutions were stored in the main type, which in single
precision made the propagator solution useless above degree ~20,
since the solutions are combined with cancellation of large terms.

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
| `make test` | runs the regression tests in `test/` (using `example_data/`) for both the propagator matrix (`-solver 0`) and the multiple shooting (`-solver 1`) solver against reference output computed with the propagator solver at lmax = 31 (the kernel references with the multiple shooting solver), checks that the geoid and radial tractions reconstructed from the kernels (`-pk`) match the direct solution, checks the stability of the multiple shooting solver at lmax = 127, with and without plate velocities, checks `sh_syn` (scalar and vector, Gauss and regular grids) and the Legendre functions up to lmax = 1023 (`sh_legendre_test`), and tests the plate motion computation (`-plates`): the plate geometry with `hc_plates_test` (synthetic geometries, the NUVEL boundaries, the PB2002 closed outlines), the Euler vectors against a reference, the comparison with observed Euler vectors, and properties that hold exactly (null space of the interaction matrix, linearity, viscosity scaling, rotation, symmetry for two hemispherical plates, input invariance), an independent integration of the torques of forward solutions, and grid convergence, see [doc/plates.md](doc/plates.md#9-tests-and-accuracy) |
| `make test_asan` | rebuilds with address/undefined behavior sanitizers and runs the tests with those binaries |
| `make test_float` | builds the single precision version (`-DHC_PRECISION=8`) into `objects/float` and `bin/float` and runs the tests with a tolerance of 1e-4 against the double precision reference output |

`test/propagator_stability.sh` is a diagnostic that measures the
round off amplification of a solver with increasing lmax.

## File formats

### Spherical harmonics

All single layer spherical harmonics are in the fully normalized,
physical convention, e.g. Dahlen & Tromp (1998): real harmonics,
orthonormal on the unit sphere, with the Condon-Shortley phase,

    f = sum_l [ A_l0 X_l0 + sqrt(2) sum_{m=1}^{l} X_lm (A_lm cos(m phi) + B_lm sin(m phi)) ]
    X_lm(theta) = sqrt((2l+1)/(4 pi) (l-m)!/(l+m)!) P_lm(cos(theta))

with P_lm including the factor (-1)^m. Vector fields have poloidal and
toroidal coefficients with scalar functions Y_P and Y_T formed as
above, and

    u_theta = [ d_theta Y_P + 1/sin(theta) d_phi Y_T ] / sqrt(l(l+1))
    u_phi   = [ 1/sin(theta) d_phi Y_P - d_theta Y_T ] / sqrt(l(l+1))

summed over l >= 1, with u_theta pointing south. These are the
conventions of the shansyn package (Becker, shansyn,
https://github.com/thwbecker/shansyn), and the coefficients are those
of SHTOOLS (Wieczorek & Meschede, 2018) for its orthonormalized
harmonics with the Condon-Shortley phase; `sh_syn` was checked against
both (see [Spherical harmonics tools](#spherical-harmonics-tools)). The
short format (B) below is the coefficient format of shansyn (`.ab`
files), so that single expansions can be exchanged between the two
packages.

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

**(B) Short format**: for plate velocities (`-vshs`), only `lmax` as
the header; for density models (`-dshs`, the format of the tomographic
models in `tomography/` and of `example_data/smean.31.m.ab`), the
number of layers, then for each layer the depth [km] and `lmax`,
followed by the coefficients as above.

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
spherical harmonic expansion, and `dscaled.sol.bin` the scaled density
anomalies. The depths of the solution layers are printed by
`hc_extract_sh_layer vel.sol.bin 1 4`, and written to `vdepth.dat`
together with the spatial solution with `-px`.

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
`kernel_figure_gmt.png` is its output.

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
& O'Connell (2001), and compares them with observed plate motions. The
method, the treatment of plate geometries, the fit measures, the tests,
and the references are described in [doc/plates.md](doc/plates.md). The
code (`src/plates/hc_plates.c`, `src/plates/hc_plates_geom.c`, `src/plates/hc_plates_solve.c`)
was written by Claude/Anthropic with T. Becker in 12/2026, using the
conventions and the expansion method of R. O'Connell's plate expansion
routines; it replaces the earlier `hcplates` code, which is in
`old/hcplates`.

In short: zero net torque on each of the N plates gives 3N equations
`P w = - T_d`, with the driving torques `T_d` of the density driven
flow, the Euler vectors `w`, and the interaction matrix `P`, whose
columns are the torques due to unit rotations of each plate (3N + 1
flow solutions). The tractions are evaluated at depth `-ptz` below the
surface. The velocities of the unit rotations are expanded in vector
spherical harmonics on a fine Gauss grid (`-plg`), and the torques
follow exactly from the expansion coefficients. The solution is in the
no net rotation (NNR) frame, and `hc` then computes its regular solution
with the predicted plate velocities as surface boundary condition.

Example (NUVEL-1 plates with Juan de Fuca merged into the Pacific,
compared with NUVEL-1A, which `hc` moves into the NNR frame of the
geometry):

    hc -dens example_data/smean.31.m.ab -dshs -vf example_data/visc.D \
       -prem prem/prem.dat -plates example_data/nuvel.segments \
       -pmerge JDF:PAC -pobs example_data/nuvel1a_rotvec.dat

`plate_motions_example.gmt` runs this and two PB2002 cases (52 plates,
and with the small plates merged), compares them with NUVEL-1A and
NNR-MORVEL56, and plots the plate ids as assigned by the code next to
the predicted and observed velocities (see
[doc/plates.md](doc/plates.md#8-example-tomography-driven-plate-motions-for-three-geometries)).
It writes to the current directory, e.g.

    mkdir plate_example; cd plate_example
    ../plate_motions_example.gmt

| Option | Meaning (default) |
|---|---|
| `-plates file` | plate boundaries: NUVEL segments, R. O'Connell's boundary files, or Bird (2003) `.dig` segments or outlines; switches to a no slip surface with the predicted plate velocities |
| `-ptz z` | depth of the tractions [km] (100) |
| `-plg L` | degree of the Gauss grid for the expansion of the plate velocities (511) |
| `-pdx dx` | spacing of the regular output grids [deg] (0.5) |
| `-pmerge A:B,C:D` | merge plate A into plate B, etc. |
| `-pmin a` | merge all plates smaller than `a` [sr] into the neighbor with the longest common boundary (boundary segment input only) |
| `-pobs file` | observed Euler vectors (plate code, wx wy wz [deg/Myr]); their net rotation over the geometry is removed if every plate has one |
| `-pfmin a` | leave plates smaller than `a` [sr] out of the fit measures; they remain part of the torque balance (0) |
| `-pvel file` | with `-plates` and without `-pobs`: velocities used only as observations, best fit Euler vectors are computed for each plate |

| Output file | Content |
|---|---|
| `plate_euler.dat` | per plate: code, area [sr], Euler vector [deg/Myr], pole and rate; observed Euler vectors (NNR) if given |
| `plate_fit.dat` | fit to the observations: r, rw, VR, VRw of the Euler vectors (Becker & O'Connell, 2001), rv, VRv of the velocity fields, rms velocities, and the removed net rotation |
| `plate_torques.dat` | driving torques of the density anomalies [N m] |
| `plate_pmat.dat` | interaction matrix [N m per deg/Myr] |
| `plate_vel.dat` | lon, lat, plate id, predicted (and observed) east and north velocity [cm/yr] on the `-pdx` grid |
| `plate_ids.dat` | the plate id of each cell of the `-pdx` grid as assigned by the code, with a header listing the plates, for checking the geometry |
| `plate_boundaries.gmt` | the plate boundaries as used (after snapping and merging), GMT multiple segment format |
| `pvel_plates.ab` | the predicted velocities as expansion, in the format read by `-pvel` |

Example data (sources in [example_data/README.md](example_data/README.md)):
`example_data/nuvel.segments` (NUVEL-1 boundaries, DeMets et al.,
1990); `example_data/PB2002_boundaries.dig` and
`example_data/PB2002_plates.dig`, the PB2002 plate boundary segments
and closed plate outlines of Bird (2003,
doi:10.1029/2001GC000252), from the electronic data submission for
that paper as distributed by P. Bird at
http://peterbird.name/oldFTP/PB2002/; `example_data/nuvel1a_rotvec.dat`
(NUVEL-1A relative to the Pacific, DeMets et al., 1994); and
`example_data/morvel_rotvec.dat` (NNR-MORVEL56, Argus et al., 2011, 56
plates with MORVEL and Bird codes, see
[doc/plates.md](doc/plates.md#41-observed-euler-vectors--pobs)). The
two Euler vector files are in the format read by `rotvec2vel`.

Notes and limitations (details in [doc/plates.md](doc/plates.md)):

- Small plates are not resolved at moderate lmax: at lmax = 31, Juan de
  Fuca (0.007 sr) rotates at about 15 deg/Myr, and some of the 52
  PB2002 plates at up to 30 deg/Myr. They can be merged (`-pmerge`,
  `-pmin`) or left out of the fit (`-pfmin`).
- The results depend on the depth of the tractions, which should be
  below the stiff lithosphere of the viscosity profile.
- Only the torques of the mantle flow tractions are included, not
  lithospheric or plate boundary forces, and there is no inversion for
  scaling factors.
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
spherical harmonics package, see shansyn (Becker, shansyn: spherical
harmonic analysis and synthesis, https://github.com/thwbecker/shansyn,
also linked from https://twb.ig.utexas.edu/sdata.html), which uses the
same conventions and coefficient format. Also note the helper programs
`sh_corr` and `sh_power`.

The spherical harmonics routines of hc are R. O'Connell's (Rick)
routines: Gauss-Legendre quadrature in latitude, FFTs in longitude, and
the Legendre functions by recursion, with lmax = 2^n - 1 (e.g. 31, 63,
127, 255, ..., 1023) for the Gauss grids. Their accuracy was checked
(12/2026) against an independent synthesis based on the Legendre
functions of SHTOOLS (Wieczorek & Meschede, 2018), and against the
shansyn programs `shsyn` and `abconvert`, with random coefficients:

- synthesis on the Gauss grid agreed with SHTOOLS to between 5e-15
  (lmax = 31) and 6e-13 (lmax = 1023) of the largest value, the
  analysis of exactly band limited fields on the Gauss grid recovered
  the coefficients to between 1e-14 and 3e-13 (rms), for scalar and
  vector fields; at single points, the synthesis agreed with SHTOOLS
  to about 2e-12 up to lmax = 2047, and with shansyn to 2.5e-12 at
  lmax = 4095 (beyond the range of SHTOOLS, about 2800)
- `sh_syn` output (scalar and vector) agreed with SHTOOLS and with
  `shsyn` to its output precision (8 digits), and `sh_power` and
  `sh_corr` agreed with the power and correlations computed directly
  from the coefficients and with `abconvert`

Before 12/2026, the Legendre functions underflowed for large m away
from the equator, so that results were wrong above degree ~600 at mid
latitudes (relative errors of 1e-3 at lmax = 1023, no meaningful
results at lmax = 2047); computations with lmax up to 511, which
include the usual use of `hc`, were not affected. The fix follows the
extended range recursion of shansyn.
Also, the synthesis and analysis without stored Legendre functions (as
in `sh_syn` and `sh_ana`) now compute them one latitude at a time, so
that the memory needed scales with lmax^2 rather than lmax^3 (about
4 GB for lmax = 1023 before). `sh_legendre_test` checks the Legendre
functions and Gauss weights by quadrature (part of `make test`).

## SEATREE

HC is a module of the Solid Earth Teaching and Research Environment
(SEATREE, https://github.com/thwbecker/seatree), which provides a
graphical user interface to flow computations and plotting, for
selecting seismic tomography models, editing viscosity structures,
etc. Its HC data directory,
https://github.com/thwbecker/seatree/tree/master/python3/data/hc,
holds more input files for HC (see
[Directory layout](#directory-layout)).

## References

- Becker, T.W., and O'Connell, R.J. (2001), Predicting plate velocities
  with mantle circulation models, Geochem. Geophys. Geosyst., 2,
  doi:10.1029/2001GC000171
- Becker, T.W., and Boschi, L. (2002), A comparison of tomographic and
  geodynamic mantle models, Geochem. Geophys. Geosyst., 3(1), 1003,
  doi:10.1029/2001GC000168
- Bird, P. (2003), An updated digital model of plate boundaries,
  Geochem. Geophys. Geosyst., 4(3), 1027, doi:10.1029/2001GC000252
  (data files PB2002_boundaries.dig and PB2002_plates.dig in
  `example_data/`, from http://peterbird.name/oldFTP/PB2002/)
- Becker, T.W., shansyn: spherical harmonic analysis and synthesis,
  software, https://github.com/thwbecker/shansyn
- Dahlen, F.A., and Tromp, J. (1998), Theoretical Global Seismology,
  Princeton University Press
- Argus, D.F., Gordon, R.G., and DeMets, C. (2011), Geologically current
  motion of 56 plates relative to the no-net-rotation reference frame,
  Geochem. Geophys. Geosyst., 12, Q11001, doi:10.1029/2011GC003751
- DeMets, C., Gordon, R.G., Argus, D.F., and Stein, S. (1990), Current
  plate motions, Geophys. J. Int., 101, 425-478
- DeMets, C., Gordon, R.G., Argus, D.F., and Stein, S. (1994), Effect of
  recent revisions to the geomagnetic reversal time scale on estimates
  of current plate motions, Geophys. Res. Lett., 21, 2191-2194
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
- Wieczorek, M.A., and Meschede, M. (2018), SHTools: Tools for working
  with spherical harmonics, Geochem. Geophys. Geosyst., 19, 2574-2592,
  doi:10.1029/2018GC007529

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

- 12/2026, version 2.1 (Claude/Anthropic with T. Becker): GMT 6
  support for the GMT based tools and the `ggrd` grid library, now the
  default, using only GMT's public API; GMT 4 remains available with
  `make GMT=4`, see [With GMT 6](#with-gmt-6). The interpolated values
  agree with the GMT 4 version, and the solver itself is unchanged.
- 12/2026, version 2.0 (Claude/Anthropic with T. Becker):
  - plate motions from the torque balance on rigid plates (`hc
    -plates`, after Becker & O'Connell, 2001, with R. O'Connell's
    expansion and boundary file conventions), for NUVEL-1 and PB2002
    (Bird, 2003) boundaries or closed outlines, with comparison to
    observed Euler vectors (`-pobs`, `-pfmin`), plate id and boundary
    output, and tests of exactly known properties; see
    [Plate motions](#plate-motions) and `doc/plates.md`. The earlier
    `hcplates/` code moved to `old/hcplates`
  - response kernels of the geoid and of the surface and CMB radial
    tractions (`-pk`, following B. Steinberger's Fortran code),
    replacing the previous `-pk` output, see [Kernels](#kernels)
  - spherical harmonics: Legendre functions accurate beyond degree
    ~600 (extended range recursion as in shansyn), synthesis and
    analysis without stored Legendre functions with memory
    proportional to lmax^2, comparison with shansyn and SHTOOLS, and
    documented conventions, see
    [Spherical harmonics tools](#spherical-harmonics-tools)
  - example scripts for forward flow, the geoid, plate motions, and
    the kernel figure, see [Examples](#examples); example data with
    their sources in `example_data/README.md`
  - code: sources grouped into `src/sh/`, `src/plates/`, and
    `src/ggrd/`; one statement per line, comments for all routines,
    long spherical harmonics routines split into helpers, consistent
    (Emacs) indentation; mathematical constants defined once in
    `hc.h`; plate codes are checked rather than truncated
  - single precision option restored (`-DHC_PRECISION=8`, prototypes
    for both precisions, `make test_float`), with the propagated
    solutions of the propagator solver kept in double precision
  - many new tests (`make test`), README revised and corrected
- 11/2026 (Claude/Anthropic with T. Becker): multiple shooting
  poloidal solver with banded LU routines (`src/hc_polsol_ms.c`,
  `src/hc_matrix.c`), the default (`-solver 1`), the propagator matrix
  solver remains available (`-solver 0`); regression test suite
  (`make test`, `make test_asan`); repository reorganized (`src/`,
  `tools/`, `example_data/`, ...), README in Markdown, `make
  all_no_gmt`; fixes of a heap overflow in `hc_visc_scan`, an out of
  bounds read in the `dvisc` assignment, a too small `nprops_max`, and
  the correlation lmax; Numerical Recipes based 3 x 3 solver replaced
- 2025: version 1.1.2.

## Copyright

Copyright (c) 2004-2026 Thorsten Becker, thwbecker@post.harvard.edu. All of
the HC code is distributed under the GNU General Public License, see
`COPYING`.

Parts of this software are derived from Numerical Recipes code: the
Gauss-Legendre quadrature (`rick_gauleg` in `src/sh/rick_sh_c.c`) and the
FFT routines (`src/sh/rick_fft_c.c`) used by the spherical harmonics
transforms, and, in the related tools, `src/ggrd/fitxyee_util.c` and
`src/ggrd/correl_nr_util.c`, which are copies of Numerical Recipes
routines. Copyright for those is with the Numerical Recipes authors.
(The 3 x 3 solver in `src/hc_matrix.c` used to be adapted from
Numerical Recipes as well, it is now an independent implementation.)
`src/ggrd/ggrd_grdtrack_util.c` contains code derived from GMT, copyright
P. Wessel and W.H.F. Smith.
