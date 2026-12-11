# Example data: sources

This file documents the sources of the plate boundary, Euler vector,
and tomography files in this directory, which are used by `hc -plates`
(see [doc/plates.md](../doc/plates.md)), the example scripts, and the
tests. For the other files, see the main [README](../README.md).

## Plate boundaries

| File | Content and source |
|---|---|
| `PB2002_boundaries.dig` | PB2002 plate boundaries, 229 boundary segments between 52 plates, in Bird's `.dig` format (header with the two plate codes and the source of the segment, points as lon,lat, `*** end of line segment ***`) |
| `PB2002_plates.dig` | PB2002 plates as 52 closed outlines, one per plate, same format with a single plate code in the header |
| `nuvel.segments` | NUVEL-1 plate boundaries (DeMets et al., 1990), 35 segments between 14 plates (including Juan de Fuca), in the NUVEL format read by `hc -plates`; provided by T. Becker |

The two PB2002 files are from

> Bird, P. (2003), An updated digital model of plate boundaries,
> Geochem. Geophys. Geosyst., 4(3), 1027, doi:10.1029/2001GC000252.

They are the files `PB2002_boundaries.dig.txt` and
`PB2002_plates.dig.txt` of the electronic data submission for that
paper (2001GC000252), distributed by P. Bird at
http://peterbird.name/oldFTP/PB2002/, together with the documentation
`2001GC000252_readme.txt` and further PB2002 files (see also
http://peterbird.name/publications/2003_PB2002/2003_PB2002.htm). Here,
the `.txt` extension was dropped and the line endings are Unix (LF);
the content is unchanged. It was checked (12/2026) to be identical to
the copies in the directory `original` of
https://github.com/fraxen/tectonicplates, which were retrieved from
Bird's site in June 2014 (according to that repository). Please cite
Bird (2003) when using these files.

## Euler vectors

| File | Content and source |
|---|---|
| `nuvel1a_rotvec.dat` | NUVEL-1A Euler vectors (wx, wy, wz in deg/Myr) of 14 plates relative to the Pacific plate (DeMets et al., 1994, as given in the file header), with the plate codes of `nuvel.segments` |
| `morvel_rotvec.dat` | NNR-MORVEL56 Euler vectors (deg/Myr) of 56 plates in the no net rotation frame (Argus et al., 2011): the 25 MORVEL plates (DeMets et al., 2010) with lower case codes and 31 further plates with Bird's (2003) upper case codes, in the plate order of the `morvel` model of `rotvec2vel` |

Both files are in the format read by `rotvec2vel` and `hc -pobs`
(plate code, wx, wy, wz per line, comment lines start with `#`). For
use with the PB2002 geometry, the MORVEL codes have to be mapped to
Bird's codes (`nb` to AF, `sm` to SO, `yz` to YA, all others to upper
case), see `plate_motions_example.gmt`.

## Density model

| File | Content and source |
|---|---|
| `smean.31.m.ab` | smean composite shear wave tomography model (Becker & Boschi, 2002), up to degree 31, in the short format (`hc -dshs`) |

## References

- Argus, D. F., R. G. Gordon, and C. DeMets (2011), Geologically
  current motion of 56 plates relative to the no-net-rotation reference
  frame, Geochem. Geophys. Geosyst., 12, Q11001,
  doi:10.1029/2011GC003751.
- Becker, T. W., and L. Boschi (2002), A comparison of tomographic and
  geodynamic mantle models, Geochem. Geophys. Geosyst., 3(1),
  doi:10.1029/2001GC000168.
- Bird, P. (2003), An updated digital model of plate boundaries,
  Geochem. Geophys. Geosyst., 4(3), 1027, doi:10.1029/2001GC000252.
- DeMets, C., R. G. Gordon, D. F. Argus, and S. Stein (1990), Current
  plate motions, Geophys. J. Int., 101, 425-478.
- DeMets, C., R. G. Gordon, D. F. Argus, and S. Stein (1994), Effect of
  recent revisions to the geomagnetic reversal time scale on estimates
  of current plate motions, Geophys. Res. Lett., 21, 2191-2194.
- DeMets, C., R. G. Gordon, and D. F. Argus (2010), Geologically
  current plate motions, Geophys. J. Int., 181, 1-80,
  doi:10.1111/j.1365-246X.2009.04491.x.
