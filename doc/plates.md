# Plate motions from the torque balance in HC (`hc -plates`)

This document describes the computation of plate motions from mantle
flow in HC: the physical model, the numerical method, the treatment of
plate geometries, the comparison with observed plate motions, the input
and output files, an example, the tests, and the limitations. The short
version is in the [Plate motions](../README.md#plate-motions) section of
the README.

The code is in `src/plates/hc_plates.c` (driver, flow solutions, torques,
expansions, comparison, output), `src/plates/hc_plates_geom.c` (plate
geometry), `src/plates/hc_plates_solve.c` (singular value decomposition), and
`src/plates/hc_plates_test.c` (geometry tests). It was written by
Claude/Anthropic with T. Becker in 12/2026, following Ricard & Vigny
(1989), Lithgow-Bertelloni & Richards (1998), and Becker & O'Connell
(2001), and using the conventions and expansion method of R.
O'Connell's plate expansion routines (`plvel2sh`, `pltgrid`). It
replaces the earlier `hcplates` code (C. O'Neill, after C.
Lithgow-Bertelloni's Fortran), which is kept in `old/hcplates`.

## Contents

1. [Physical model](#1-physical-model)
2. [Numerical method](#2-numerical-method)
3. [Plate geometry](#3-plate-geometry)
4. [Comparison with observed plate motions](#4-comparison-with-observed-plate-motions)
5. [Options](#5-options)
6. [Input files](#6-input-files)
7. [Output files](#7-output-files)
8. [Example: tomography driven plate motions for three geometries](#8-example-tomography-driven-plate-motions-for-three-geometries)
9. [Tests and accuracy](#9-tests-and-accuracy)
10. [Limitations](#10-limitations)
11. [References](#11-references)

## 1. Physical model

The mantle is an incompressible, viscous shell with radially varying
viscosity, driven by internal density anomalies (Hager & O'Connell,
1979, 1981). The surface is divided into N rigid plates, each moving
with an Euler (angular velocity) vector w_i. The plates are assumed to
move such that the torque on each of them vanishes, i.e. the plates
are driven only by the tractions of the mantle flow at their base
(Ricard & Vigny, 1989; Lithgow-Bertelloni & Richards, 1998; Becker &
O'Connell, 2001).

Because the Stokes problem is linear, the traction at the plate base is
the sum of the traction due to the density anomalies with a motionless
surface (no slip), and the tractions due to the motion of each plate
with the density anomalies switched off. The torque on plate i,

    T_i = int_{plate i} r x t dA ,

therefore is

    T_i = T_d,i + sum_j P_ij w_j

where T_d,i is the driving torque of the density driven flow and P_ij
(a 3 x 3 block) is the torque on plate i due to a rotation of plate j
with unit rate about each Cartesian axis. Zero net torque on each plate
gives the 3N x 3N linear system

    P w = - T_d .

With radial viscosity variations only, a rotation of all plates
together with the same Euler vector drives a rigid body rotation of the
whole mantle, which exerts no tractions (for a free slip core-mantle
boundary). P therefore has a three dimensional null space, and the
torque balance does not constrain a net rotation of the lithosphere
(O'Connell et al., 1991). The solution is taken in the no net rotation
(NNR) frame, in which

    sum_i Q_i w_i = 0 ,   Q_i = int_{plate i} (I - r r^T) dA ,

which is the frame in which the surface velocity field has no net
rotation (Solomon & Sleep, 1974; Argus & Gordon, 1991). The predicted
plate velocities are then used as the surface boundary condition of a
regular HC solution, so that all other HC output (velocities,
tractions, geoid, topography) is consistent with the predicted plate
motions.

Only the tractions of the mantle flow are included. Lithospheric forces
(e.g. ridge push from lithospheric thickening), forces at plate
boundaries, and lateral viscosity variations are not (cf. Becker &
O'Connell, 2001, for a discussion of such contributions and of the
scaling of the individual torques, which is not implemented here).

## 2. Numerical method

### 2.1 Flow solutions and tractions

The flow solutions use HC's propagator matrix method (Hager &
O'Connell, 1981), with either poloidal solver (`-solver`). The driving
torques require one solution with the density anomalies and a no slip
surface; the interaction matrix requires one solution for each unit
rotation (3N), without density anomalies. Each column of P is
therefore one flow solution, and the total cost is 3N + 1 solutions up
to the lmax of the solution (set by the density model, or by `-pvel`).

The tractions are evaluated at a depth `-ptz` below the surface (100 km
by default) rather than at the surface, to avoid the singular stresses
at plate boundaries, where the prescribed velocity is discontinuous (cf.
Becker & O'Connell, 2001). `hc` obtains the solution at that depth by
propagating the solution from the closest output layer below it with
the analytical propagators, which is exact since there are no density
anomalies in between. If a phase boundary lies between that layer and
the traction depth, the code stops.

### 2.2 Expansion of the plate velocities

The surface velocity of a unit rotation of plate j about axis k is

    v_jk(r) = Pi_j(r) (e_k x r) ,

where Pi_j is 1 inside plate j and 0 outside. These fields are expanded
in poloidal and toroidal vector spherical harmonics up to the lmax of
the solution by vector harmonic analysis on a Gauss-Legendre grid of
degree `-plg` (511 by default), as in R. O'Connell's `vshd2c`: Gauss
quadrature in latitude, Fourier sums in longitude, and Legendre
functions computed by recursion, with harmonics normalized to a mean
square of one. As in O'Connell's `plvel2sh`, the degree of the
expansion is decoupled from that of the grid, so that the fields,
which are discontinuous at the plate boundaries, are sampled finely,
while only the coefficients up to lmax are computed: the Legendre
functions are evaluated only up to lmax, and the longitude sums only
for orders m <= lmax, directly rather than by FFT. Since v_jk vanishes
outside plate j, the sums run only over the grid points of plate j,
and all three axes are done in one pass. The work for all 3N fields
is therefore about that of three full grid transforms, independent of
the number of plates. The coefficients agree with those of HC's
general transform (`sh_compute_spectral`) on the same grid to about
3e-16.

### 2.3 Torques without a grid

The component k of the torque on plate j is

    T_jk = R^3 int_{plate j} (r x t) . e_k dOmega = R^3 int t . v_jk dOmega ,

where R is the radius at the depth of the tractions, r the unit position
vector, and t = -sigma_rh the traction exerted by the mantle on the
plate base, i.e. the inner product of the traction field t with the
unit rotation field v_jk. The tractions of a solution up to lmax are band limited to
lmax, so by the orthogonality of the vector spherical harmonics this
integral is exactly the sum of the products of the coefficients up to
lmax. For HC's normalization (every vector harmonic, poloidal or
toroidal, with int |Y|^2 dOmega = 4 pi),

    int u . v dOmega = 4 pi sum_{l,m,A/B} (u_pol v_pol + u_tor v_tor) .

The torques therefore require no synthesis on a grid; this is also
identical to the integration of the band limited tractions over plate j
on the same Gauss grid, and makes P symmetric by construction. The
best fit Euler vectors of observed velocities given with `-pvel` (see
section 4) are computed the same way. Only the matrices Q_i are
integrated on the Gauss grid.

### 2.4 Solution of the torque balance

The system P w = - T_d is solved by singular value decomposition
(one-sided Jacobi, `src/plates/hc_plates_solve.c`), discarding singular values
smaller than 1e-8 times the largest, which removes the null space of
the net rotation; the net rotation of the result is then removed with
the Q_i. The number of singular values used is written to
`plate_euler.dat`; for N plates, 3N - 3 are expected, and fewer if
there are plates that are not resolved at the lmax of the solution.

### 2.5 Cost

With the default grid, a run at lmax = 31 took about 0.7 s with the 13
NUVEL plates and 1.6 s with the 52 PB2002 plates, and at lmax = 63
(set by `-pvel example_data/pvel.sh.dat`) about 1.9 s and 5.5 s, when
compiled with `-O2`; without optimization (the Makefile default if
CFLAGS is not set), the runs at lmax = 31 took about 1.8 s and 5.2 s
(one core, 12/2026). The cost is dominated by the 3N + 1 flow
solutions; the geometry and the expansions take well below 1 s.

## 3. Plate geometry

### 3.1 Input formats

The format is detected from the first two lines of the file.

1. NUVEL style boundary segments: the number of segments, then for each
   segment a line with the codes of the two plates on either side, a
   line with the number of points, and the points as `lat lon` [deg].
   Example: `example_data/nuvel.segments`, the NUVEL-1 boundaries
   (DeMets et al., 1990), 35 segments, 14 plates.
2. R. O'Connell's boundary files, as read by his `plvel2sh` and
   `pltgrid`: a header line, the number of segments, then for each
   segment a header line, the codes of the plates on the left and the
   right of the direction of digitization, the number of points, and
   the points as `lat lon`.
3. Bird (2003) `.dig` files: for each segment a header line whose first
   word holds the two plate codes separated by `-`, `/`, or `\` (e.g.
   `AF-AN`; the codes may have any length up to 8 characters, the
   first such character separates them), the points as `lon,lat`, and
   a line `*** end of line segment ***`. Either the boundary segments
   (`example_data/PB2002_boundaries.dig`, 229 segments, 52 plates), or
   the closed plate outlines (`example_data/PB2002_plates.dig`, one
   closed outline per plate, with a single code in the header). Both
   are the PB2002 files of Bird (2003, doi:10.1029/2001GC000252), from
   the electronic data submission for that paper as distributed by P.
   Bird at http://peterbird.name/oldFTP/PB2002/ (with Unix line
   endings, see `example_data/README.md`).

All formats may have Unix or DOS (CR LF) line endings.

Plate codes have at most 8 characters (longer codes are reported as
an error rather than truncated) and are case sensitive.

### 3.2 From boundaries to plates

Consecutive points are connected by great circle arcs, and all
computations are done with unit vectors, without map projections or
interpolation in longitude and latitude. Segment end points that agree
within 0.01 deg are snapped to common nodes, so that neighboring plates
use bitwise identical vertices, and the segments of each plate are
chained into closed rings.

For segment input, the side of each ring on which its plate lies
follows from the topology: the two plates that share a segment traverse
it in opposite directions, so that the orientation of one ring
determines that of its neighbors. The remaining global sign is fixed by
requiring that the plate areas add up to 4 pi. For exactly two plates,
both signs give 4 pi; then O'Connell's convention is used, i.e. the
first named plate of a segment is on the left of its direction of
digitization. With `-v`, `hc` reports for how many segments the first
named plate is on the left; this holds for all segments of
`example_data/nuvel.segments` and of `PB2002_boundaries.dig` (12/2026),
but the code does not rely on it otherwise. For closed outline input,
each plate is taken to be the smaller side of its outline, so plates
larger than a hemisphere can only be given as boundary segments.

Plate areas are computed as sums of signed spherical triangle areas
(solid angles, Van Oosterom & Strackee, 1983) with respect to a
reference point that does not lie on any boundary.

### 3.3 Assigning grid points to plates

Grid points (the Gauss grid of section 2.2 and the regular output grid)
are assigned to plates by latitude scanlines. Each great circle arc is
split at its latitude extrema into sub-arcs that are monotonic in
latitude, the longitudes of their crossings with each latitude are
computed analytically, in a canonical direction, so that the two plates
sharing an arc obtain identical crossings, and the state along the
scanline is initialized at a reference meridian that avoids all
vertices. The plate of each point then follows from the parity of the
crossings of each ring. Boundaries through the poles and across the
date line need no special treatment.

O'Connell's `pltgrid` uses scanlines along meridians and the left and
right plate codes of each crossing segment, with straight segments in
longitude and latitude; the method here differs in using great circle
arcs and the ring topology, so that the result does not depend on the
labeling of the segments.

### 3.4 Merging plates

`-pmerge A:B,C:D` merges plate A into plate B, and so on; `-pmin a`
merges all plates smaller than `a` [sr] into the neighbor with which
they share the longest boundary, smallest first (segment input only).
A merged plate takes the code of the plate it was merged into, and
moves as one rigid plate. Merging changes the dynamics (the merged
plates are coupled); to keep small plates in the dynamics but leave
them out of the comparison with observations, use `-pfmin` (section
4.3) instead.

### 3.5 Notes on the example geometries

- `example_data/nuvel.segments` includes Juan de Fuca (JDF, 0.007 sr),
  which is not resolved at moderate lmax (section 10); Becker &
  O'Connell (2001) left it out. `-pmerge JDF:PAC` merges it into the
  Pacific.
- In `PB2002_boundaries.dig`, the Molucca Sea plate (MS) has zero
  width over about 1.6 deg near 126 E, 0.2 to 1.7 N, where its
  boundaries with Bird's Head (BH) and Sunda (SU) share the same
  points. This does not affect the areas or the assignment of points,
  and `plate_boundaries.gmt` contains that part once.

## 4. Comparison with observed plate motions

### 4.1 Observed Euler vectors (`-pobs`)

`-pobs file` reads observed Euler vectors as lines with a plate code
and wx wy wz [deg/Myr]; lines starting with `#` and lines without this
form are skipped. Codes are matched exactly (case sensitive) to the
plate codes of the geometry after merging. Plates of the geometry
without an observed vector are reported and not compared; observed
vectors for plates not in the geometry are ignored (listed with `-v`).

If every plate of the geometry has an observed vector, their net
rotation over the plate geometry,

    w_net = (sum_i Q_i)^-1 sum_i Q_i w_i ,

is removed, which puts them into the NNR frame of the geometry, the
frame of the predicted Euler vectors. Vectors given relative to a fixed
plate are thereby converted to NNR; for vectors already given in an NNR
frame that was defined with a different plate geometry, the correction
is small and makes the frames consistent. The removed net rotation is
written to `plate_fit.dat`. If some plates have no observed vector,
the frame is left as given, with a warning.

`example_data` contains two sets of observed Euler vectors:

- `nuvel1a_rotvec.dat`: NUVEL-1A (DeMets et al., 1994), 14 plates with
  the codes of `nuvel.segments`, relative to the Pacific plate (whose
  vector is zero). Moved into NNR with `nuvel.segments`, the Pacific
  plate rotates about 63.04 S, 107.41 E at 0.641 deg/Myr. This should
  be close to NNR-NUVEL1A (Argus & Gordon, 1991; DeMets et al., 1994);
  from memory the published values agree to about 0.1 deg, but this
  has not been checked against the publications.
- `morvel_rotvec.dat`: 56 plates, the 25 MORVEL plates (DeMets et al.,
  2010) with lower case codes and 31 further plates with Bird's (2003)
  upper case codes, in the order and with the codes of the
  NNR-MORVEL56 model (Argus et al., 2011) of HC's `rotvec2vel` tool
  (model `morvel`); the file itself has no header. Its Pacific vector
  corresponds to a pole at 63.58 S, 114.70 E and a rate of 0.651
  deg/Myr. Its net rotation over the PB2002 geometry is 0.0008
  deg/Myr, i.e. it is in an NNR frame.
  (`nuvel1a_rotvec.dat` likewise has the plate order of the `nuvel`
  model of `rotvec2vel`.) To use it with PB2002, the codes have to
  be mapped: Nubia (`nb`), Somalia (`sm`), and Yangtze (`yz`) are AF,
  SO, and YA in PB2002 (upper case NB is North Bismarck), and all other
  codes are the upper case versions; the MORVEL plates Capricorn (`cp`),
  Lwandle (`lw`), Macquarie (`mq`), and Sur (`sr`) are not in PB2002,
  where their areas are part of neighboring plates.
  The mapping is done with a one line awk command in
  `plate_motions_example.gmt`.

### 4.2 Observed velocities (`-pvel`)

Alternatively, with `-pvel file` (and without `-pobs`), the plate
velocities of an HC velocity expansion (e.g. `example_data/pvel.sh.dat`)
are used as observations: for each plate, the Euler vector that best
fits the velocities in the least squares sense,

    Q_i w_i = int_{plate i} r x v dA ,

is computed (with the right hand side from the expansion coefficients,
section 2.3). In this case `-pvel` also sets the lmax of the solution,
and the velocities are not used as boundary condition. No net rotation
is removed.

### 4.3 Fit measures (`plate_fit.dat`)

Following Becker & O'Connell (2001, eq. 4), with w_obs and w_mod the
observed and predicted Euler vectors of the plates compared:

- r: the correlation coefficient (not mean removed) of the 3N
  Cartesian components of the Euler vectors,

      r = sum w_obs . w_mod / sqrt(sum |w_obs|^2 sum |w_mod|^2) ,

- VR: the variance reduction, VR = 1 - sum |w_obs - w_mod|^2 / sum
  |w_obs|^2,
- rw, VRw: the same with the components of each plate weighted by its
  area. Becker & O'Connell (2001) note that rw approximates the point
  by point correlation of the velocities and is dominated by large,
  fast plates.

For rigid plates, int |v|^2 dA = sum_i w_i^T Q_i w_i, so the measures
for the surface velocity fields themselves follow exactly from the Q_i:

- rv: the correlation of the predicted and observed velocity fields,
  sum w_obs^T Q w_mod / sqrt(sum w_obs^T Q w_obs sum w_mod^T Q w_mod),
- VRv: the variance reduction of the velocity field, 1 - sum (w_obs -
  w_mod)^T Q (w_obs - w_mod) / sum w_obs^T Q w_obs,
- vrms_mod, vrms_obs: the rms velocities [cm/yr] over the plates
  compared.

The unweighted measures r and VR give small plates the same weight as
large ones and are therefore sensitive to plates that are not resolved;
rv and VRv measure the misfit of the velocity field.

`-pfmin a` leaves plates smaller than `a` [sr] out of these measures,
while they remain part of the torque balance and of the net rotation.
This allows comparing a geometry with many small plates, such as the 52
PB2002 plates, to observations over the larger plates only, e.g. the
same plates that remain after merging with `-pmin a` (section 8).

## 5. Options

| Option | Meaning (default) |
|---|---|
| `-plates file` | plate boundaries (section 3.1); switches to a no slip surface with the predicted plate velocities |
| `-ptz z` | depth of the tractions [km] (100) |
| `-plg L` | degree of the Gauss grid for the expansion of the plate velocities (511, at least 2 lmax + 1) |
| `-pdx dx` | spacing of the regular output grids [deg], adjusted to divide 180 (0.5) |
| `-pmerge A:B,C:D` | merge plate A into plate B, etc. |
| `-pmin a` | merge all plates smaller than `a` [sr] into the neighbor with the longest common boundary, smallest first (segment input only) |
| `-pobs file` | observed Euler vectors for comparison (section 4.1) |
| `-pfmin a` | leave plates smaller than `a` [sr] out of the fit measures (0) |
| `-pvel file` | with `-plates` and without `-pobs`: velocities used as observations (section 4.2) |
| `-v` | report the geometry, net rotations, singular values, and timing |

## 6. Input files

| File | Content |
|---|---|
| `example_data/nuvel.segments` | NUVEL-1 plate boundaries (DeMets et al., 1990), 14 plates, NUVEL format |
| `example_data/PB2002_boundaries.dig` | PB2002 plate boundary segments (Bird, 2003), 52 plates, `.dig` format, with the source of each segment in its header; file `PB2002_boundaries.dig.txt` of the electronic data submission for Bird (2003), http://peterbird.name/oldFTP/PB2002/ |
| `example_data/PB2002_plates.dig` | PB2002 closed plate outlines (Bird, 2003), 52 plates, `.dig` format; file `PB2002_plates.dig.txt` of the same data submission |
| `example_data/nuvel1a_rotvec.dat` | NUVEL-1A Euler vectors relative to the Pacific (DeMets et al., 1994) [deg/Myr] |
| `example_data/morvel_rotvec.dat` | NNR-MORVEL56 Euler vectors for 56 plates, MORVEL and Bird codes (Argus et al., 2011) [deg/Myr], as used by `rotvec2vel`, see section 4.1 |
| `example_data/smean.31.m.ab` | smean composite shear wave tomography (Becker & Boschi, 2002), short format (`-dshs`) |
| `example_data/visc.D` | four layer viscosity profile (radius, viscosity), see section 8 |

The sources of these files, and what was changed (only the line
endings and file names of the PB2002 files), are documented in
`example_data/README.md`.

## 7. Output files

| File | Content |
|---|---|
| `plate_euler.dat` | per plate: code, area [sr], predicted Euler vector wx wy wz [deg/Myr], pole lon, lat, and rate [deg, deg/Myr]; with observations also wx_obs wy_obs wz_obs (NaN for plates without), and the fit in the header |
| `plate_fit.dat` | the observed source, the removed net rotation, and one line: nobs nplates r rw VR VRw rv VRv vrms_mod vrms_obs (section 4.3) |
| `plate_torques.dat` | driving torques of the density anomalies [N m], exerted by the mantle on the plates |
| `plate_pmat.dat` | interaction matrix P [N m per deg/Myr] |
| `plate_vel.dat` | at the cell centers of the `-pdx` grid: lon, lat, plate id, predicted east and north velocity [cm/yr], with observations also the observed ones |
| `plate_ids.dat` | the plates as assigned by the code, for checking the geometry: a header with id, code, area, and a point inside each plate near its centroid (for labels), then lon, lat, id at the cell centers of the `-pdx` grid (pixel registration, e.g. `gmt xyz2grd -R0/360/-90/90 -I0.5 -r`) |
| `plate_boundaries.gmt` | the plate boundaries as used (after snapping and merging), as GMT multiple segment file with headers `> -Z<id> <code>`; shared boundaries are written once, boundaries between merged plates not at all |
| `pvel_plates.ab` | the predicted velocities as poloidal/toroidal expansion, in the format read by `-pvel` |

The plate id is the row of the plate in `plate_euler.dat` (starting at
1). The regular HC output (`vel.sol.bin`, `geoid.ab`, etc.) is computed
with the predicted plate velocities as surface boundary condition.

## 8. Example: tomography driven plate motions for three geometries

`plate_motions_example.gmt` (bash and GMT 6, run from any directory)
computes plate motions driven by the smean tomography model (Becker &
Boschi, 2002), converted to density with d ln rho / d ln v_s = 0.2
(`-ds`), with the viscosity profile `example_data/visc.D`:

| Depth [km] | Viscosity [Pa s] |
|---|---|
| 0 - 100 | 5e22 |
| 100 - 410 | 1e20 |
| 410 - 660 | 1e21 |
| 660 - CMB | 5e22 |

for three plate geometries:

1. `nuvel`: the NUVEL-1 boundaries with Juan de Fuca merged into the
   Pacific (13 plates), compared with NUVEL-1A, which `hc` moves into
   the NNR frame of the geometry,
2. `pb2002`: the 52 PB2002 plates, compared with NNR-MORVEL56 (codes
   mapped as in section 4.1) over the 18 plates larger than 0.05 sr
   (`-pfmin 0.05`),
3. `pb2002m`: PB2002 with all plates smaller than 0.05 sr merged into
   their neighbors (`-pmin 0.05`, 18 plates), compared with
   NNR-MORVEL56.

Usage:

    plate_motions_example.gmt [hc binary] [output prefix] [dscale] [amin]

The script writes the `hc` output for each geometry to
`<prefix>.<geometry>/`, the fit measures to `<prefix>.fit`, and the
figure `<prefix>.pdf` and `.png`. For each geometry, the figure shows
the plate ids from `plate_ids.dat` with `plate_boundaries.gmt` and the
plate labels (for checking that the geometry was read as intended),
and the predicted speed with predicted (red) and observed (black)
velocity vectors every 10 deg; arrows longer than 15 cm/yr are
shortened to that length. The GMT settings follow T. Becker's gmt.conf
(lengths in inches, Palatino fonts).

Results (12/2026, lmax 31, default grid; nfit is the number of plates
compared):

| Geometry | Plates | nfit | r | rw | VR | VRw | rv | VRv | vrms_mod, vrms_obs [cm/yr] |
|---|---|---|---|---|---|---|---|---|---|
| nuvel | 13 | 13 | 0.64 | 0.67 | -57% | 3% | 0.75 | 38% | 5.0, 4.3 |
| pb2002 | 52 | 18 | 0.57 | 0.67 | -254% | -11% | 0.72 | 30% | 5.2, 4.4 |
| pb2002m | 18 | 18 | 0.46 | 0.64 | -342% | -24% | 0.73 | 33% | 5.1, 4.4 |

For comparison, the fit of the 52 plate PB2002 solution over all 52
plates is rv = 0.25 and VRv = -990%, with an rms velocity of 14.9 cm/yr
(4.4 observed), because the microplates are not resolved at lmax = 31
and rotate fast (up to about 30 deg/Myr). Over the plates larger than
0.05 sr, the solution with all 52 plates fits about as well as the one
with the small plates merged. These numbers depend on the density
scaling, the viscosity profile, and the traction depth, which were not
adjusted.

The fits with the observed velocities of `example_data/pvel.sh.dat`
(`-pvel`) and the viscosity `example_data/visc.sh08` were r = rw = 0.66
for the NUVEL plates with Juan de Fuca merged into the Pacific, and r =
0.82, rw = 0.71 for the 14 PB2002 plates larger than 0.1 sr (12/2026).

## 9. Tests and accuracy

`make test` (`test/run_test.sh`) includes the following plate tests,
for both poloidal solvers:

| Test | Checks |
|---|---|
| `plates_geometry_synth` | random partitions of the sphere by great circles and random polygons, assigned to plates on Gauss grids and compared with exact membership; areas against exact values |
| `plates_geometry_nuvel`, `plates_geometry_oconnell` | the NUVEL boundaries in NUVEL and O'Connell format: every grid point in exactly one plate, also after random rotations |
| `plates_geometry_outlines` | the PB2002 closed plate outlines (Bird, 2003): every grid point in exactly one plate, also after a random rotation |
| `plates_euler` | Euler vectors against a reference solution |
| `plates_consistency` | areas, symmetry of P, torque balance, zero net rotation (`test/plates_check.awk`) |
| `plates_merge` | `-pmin` and `-pmerge` give the same result |
| `plates_boundaries` | every edge in `plate_boundaries.gmt` separates two plates (probed on both sides), none is written twice, and the total length equals that of the common plate boundaries (NUVEL, NUVEL with a merge, PB2002 with `-pmin 0.05`) |
| `plates_obs_nnr` | NUVEL-1A is moved into NNR; giving the result as observations again removes no further net rotation |
| `plates_obs_fit` | observations equal to the predictions give r = rw = rv = VR = VRw = VRv = 1 |
| `plates_obs_pfmin` | with `-pfmin`, the fit measures agree with a recomputation from `plate_euler.dat` over the remaining plates |
| `plates_ids` | `plate_ids.dat` contains all plates, and the cell areas per plate agree with the plate areas to 6e-3 sr |
| `plates_nullspace` | a common rotation of all plates exerts no torques: the columns of P for each axis sum to zero over the plates, to the printed precision (about 1e-7 of the largest entry) |
| `plates_linearity` | twice the density scaling gives twice the Euler vectors (to about 1e-8) |
| `plates_visc_scaling` | ten times the viscosity gives one tenth of the Euler vectors (to about 1e-7) |
| `plates_rotation` | the density model and the plate boundaries rotated by 45 deg about the z axis (`test/rotate_dens_z.awk`, `test/plate_segments.awk`) give the rotated Euler vectors (to about 1e-8); 45 deg is a multiple of the longitude spacing of the integration grid |
| `plates_input_invariance` | reversed segments with swapped plate codes, reversed segment order, longitudes in -180 ... 180, and duplicated points give identical Euler vectors, and so do the same boundaries in `.dig` format with three letter codes (`AFR-ANT`) and with DOS (CR LF) line endings |
| `plates_input_errors` | a missing boundary segment, a wrong number of points, a plate code longer than 8 characters, `-pmin` with closed outlines (which needs boundary segments), and overlapping closed outlines are reported, with a nonzero exit status and no output |
| `plates_outlines` | the 52 PB2002 plates given as closed outlines and as boundary segments (Bird, 2003) give the same Euler vectors (`-plg 127`) |
| `plates_hemispheres` | two plates separated by the equator, with density anomalies of a single spherical harmonic in all layers: for P_3^1 cos(phi), symmetric about the equator and the x-z plane, the northern plate rotates about the y axis only and the southern plate with the opposite Euler vector; sin(phi) gives the same rotated by 90 deg; for P_2^1 cos(phi), antisymmetric about the equator, the driving torques cancel and neither plate moves; the plate areas are 2 pi. All of these hold to the printed precision |
| `plates_torque_check` | the tractions of forward solutions, integrated over the plates on the 0.5 deg grid of `plate_ids.dat` (`test/plate_torques.awk`), independently of the expansions used by the code: the no slip solution with the density anomalies gives the driving torques of `plate_torques.dat` (0.8% of the largest), and the final solution with the predicted plate velocities gives net torques of at most 0.7% of the largest driving torque |
| `plates_grid_convergence` | the Euler vectors for `-plg 255` and 511 differ by less than 5% (2.5%) |

The tests that compare runs (`cmp_euler.awk`) use `-plg 127` and
tractions at the depth of an output layer of the example density model
(215.325 km), so that the independent torque check can use the
tractions of the regular `hc` output at that depth.

Further checks made during development (12/2026):

- Geometry: in random great circle partitions and random polygons
  (including at the poles, on the date line, star shaped, and as small
  as 0.01 deg), about 386 million test points were assigned without
  error, with areas exact to about 1e-15 sr. For the NUVEL and PB2002
  boundaries, regular grids from 0.5 to 0.01 deg were partitioned
  without points in no or several plates, also after random rotations
  of the input, which changed the areas by less than 1e-13 sr. The
  areas from the PB2002 closed outlines agree with those from the
  boundary segments to 1.8e-7 sr. In full runs (smean, `visc.D`,
  default grid), the closed outlines (`PB2002_plates.dig`) and the
  boundary segments gave identical Euler vectors for all 52 plates to
  the printed precision, and identical fits to NNR-MORVEL56 (this is
  now the test `plates_outlines`, on a coarser grid). Assigning a 0.01 deg grid (6.5e8
  points) to the 52 PB2002 plates took about 3 s.
- Expansion: the coefficients of the unit rotation fields agree with
  HC's general vector harmonic transform on the same grid to 3e-16,
  and the torques from coefficient products agree with an integration
  on the Gauss grid to the printed precision.
- Grid resolution: compared with `-plg 1023`, the Euler vectors for
  the NUVEL plates changed by at most 0.9% (0.3% rms) for the default
  `-plg 511`, 1.5% (0.7% rms) for 255, and 9% (4% rms) for 127; the
  remaining dependence is due to the representation of the plate
  boundaries on the grid. A rotation of the problem by 30 deg about
  the z axis, which is not a multiple of the grid spacing, changes the
  rotated Euler vectors by at most 7% (`-plg 127`), 1.2% (255), and
  0.9% (511), consistent with this.
- Traction depth: with `example_data/visc.sh08`, whose stiff top layer
  ends at 100 km, tractions at 50 km instead of 100 km changed the
  Euler vectors by 73% (rms over the NUVEL plates), at 150 km by 31%.
- Memory checks: the test suite runs without reports under
  AddressSanitizer and UndefinedBehaviorSanitizer (`test/run_asan.sh`).

## 10. Limitations

- Small plates are not resolved at moderate lmax. At lmax = 31, Juan de
  Fuca (0.007 sr) rotates at about 15 deg/Myr, and some of the 52
  PB2002 plates at up to 30 deg/Myr. They can be merged (`-pmerge`,
  `-pmin`) or left out of the comparison (`-pfmin`).
- The results depend on the depth of the tractions (section 9), which
  should be below the stiff lithosphere of the viscosity profile.
- Only the torques of mantle flow tractions are included; no
  lithospheric or plate boundary forces, no lateral viscosity
  variations, and no inversion for scaling factors (Becker &
  O'Connell, 2001).
- Closed outline input requires each plate to be smaller than a
  hemisphere, and outlines that leave gaps or overlap on the Gauss grid
  are reported as errors (for boundary segment input, gaps and overlaps
  cannot occur). Merging small plates automatically (`-pmin`) needs
  boundary segments.
- The compressible case is not tested. Phase boundaries between the
  traction depth and the output layer below it are not handled.

## 11. References

References marked with * were cited from memory and not checked against
the publications; please verify volume, pages, and DOI before citing.
The others were checked against the publications or their reference
lists (12/2026).

- Argus, D. F., and R. G. Gordon (1991), No-net-rotation model of
  current plate velocities incorporating plate motion model NUVEL-1,
  Geophys. Res. Lett., 18, 2039-2042. *
- Argus, D. F., R. G. Gordon, and C. DeMets (2011), Geologically
  current motion of 56 plates relative to the no-net-rotation reference
  frame, Geochem. Geophys. Geosyst., 12, Q11001,
  doi:10.1029/2011GC003751.
- Becker, T. W., and L. Boschi (2002), A comparison of tomographic and
  geodynamic mantle models, Geochem. Geophys. Geosyst., 3(1),
  doi:10.1029/2001GC000168.
- Becker, T. W., and R. J. O'Connell (2001), Predicting plate
  velocities with mantle circulation models, Geochem. Geophys.
  Geosyst., 2, doi:10.1029/2001GC000171.
- Bird, P. (2003), An updated digital model of plate boundaries,
  Geochem. Geophys. Geosyst., 4(3), 1027, doi:10.1029/2001GC000252.
  Data files: electronic data submission for this paper (2001GC000252),
  distributed by P. Bird at http://peterbird.name/oldFTP/PB2002/ (see
  `example_data/README.md`).
- DeMets, C., R. G. Gordon, D. F. Argus, and S. Stein (1990), Current
  plate motions, Geophys. J. Int., 101, 425-478.
- DeMets, C., R. G. Gordon, D. F. Argus, and S. Stein (1994), Effect of
  recent revisions to the geomagnetic reversal time scale on estimates
  of current plate motions, Geophys. Res. Lett., 21, 2191-2194.
- DeMets, C., R. G. Gordon, and D. F. Argus (2010), Geologically
  current plate motions, Geophys. J. Int., 181, 1-80,
  doi:10.1111/j.1365-246X.2009.04491.x.
- Forte, A. M., and W. R. Peltier (1987), Plate tectonics and
  aspherical Earth structure: The importance of poloidal-toroidal
  coupling, J. Geophys. Res., 92, 3645-3679.
- Hager, B. H., and R. J. O'Connell (1979), Kinematic models of
  large-scale flow in the Earth's mantle, J. Geophys. Res., 84,
  1031-1048.
- Hager, B. H., and R. J. O'Connell (1981), A simple global model of
  plate dynamics and mantle convection, J. Geophys. Res., 86,
  4843-4867.
- Lithgow-Bertelloni, C., and M. A. Richards (1998), The dynamics of
  Cenozoic and Mesozoic plate motions, Rev. Geophys., 36, 27-78.
- O'Connell, R. J., C. W. Gable, and B. H. Hager (1991),
  Toroidal-poloidal partitioning of lithospheric plate motions, in
  Glacial Isostasy, Sea-Level and Mantle Rheology, edited by R.
  Sabadini et al., pp. 535-551, Kluwer, Norwell, Mass.
- Ricard, Y., and C. Vigny (1989), Mantle dynamics with induced plate
  tectonics, J. Geophys. Res., 94, 17,543-17,559.
- Solomon, S. C., and N. H. Sleep (1974), Some simple physical models
  for absolute plate motions, J. Geophys. Res., 79, 2557-2567.
- Van Oosterom, A., and J. Strackee (1983), The solid angle of a plane
  triangle, IEEE Trans. Biomed. Eng., BME-30, 125-126. *
