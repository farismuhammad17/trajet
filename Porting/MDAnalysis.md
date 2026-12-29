# Porting from MDAnalysis

trajet follows MDAnalysis's API (`Universe`, `trajectory`, `Timestep`, `AtomGroup`, `timeseries`, the same keyword names and the same values for them), so most scripts port by changing two lines:

```python
import MDAnalysis as mda                                    # before
u = mda.Universe("run.lammpstrj", format="LAMMPSDUMP")

import trajet                                               # after
u = trajet.Universe("run.lammpstrj")                        # format="LAMMPSDUMP" also accepted
```

Everything below then works the same way:

```python
u = trajet.Universe("system.data", "run.lammpstrj", atom_style="full")
len(u.trajectory), u.atoms.n_atoms
for ts in u.trajectory[::10]:
    ts.frame, ts.time, ts.data["step"]
    ts.positions, ts.velocities, ts.forces, ts.dimensions
u.trajectory[100]
u.atoms.ids, u.atoms.types, u.atoms.resids, u.atoms.charges, u.atoms.masses
u.bonds.indices, u.bonds.types
heavy = u.select_atoms("type 2 3")
xyz = u.trajectory.timeseries(heavy, start=100, step=10)   # (frames, atoms, 3)
```

Keyword arguments with the same names and meanings: `additional_columns`, `dt`, `lammps_coordinate_convention`, `unwrap_images`, `atom_style`, `topology_format`, `format`. trajet adds `absolute_coordinates`, `cache_index`, and `timeseries(out=..., threads=...)`.

## Keeping MDAnalysis for analysis

trajet reads; MDAnalysis analyses. A common split is to read with trajet and hand the arrays to MDAnalysis or numpy:

```python
from MDAnalysis.lib.distances import distance_array

u = trajet.Universe("run.lammpstrj")
for ts in u.trajectory:
    d = distance_array(ts.positions, ts.positions, box=ts.dimensions)
```

Or build an in-memory MDAnalysis Universe from trajet's arrays, which reads the whole trajectory at trajet's speed and keeps every MDAnalysis analysis class available:

```python
import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader

u = trajet.Universe("run.lammpstrj")
xyz = u.trajectory.timeseries()                             # parsed on every core
dims = [ts.dimensions.copy() for ts in u.trajectory]

m = mda.Universe.empty(u.atoms.n_atoms, trajectory=True)
m.add_TopologyAttr("ids", u.atoms.ids)
m.add_TopologyAttr("types", u.atoms.types)
m.load_new(xyz, format=MemoryReader, dimensions=np.array(dims))
```

(`MemoryReader`'s `dt` is the time between frames; trajet's, like `LAMMPSDUMP`'s, is the time between steps.)

## What is not there

- The selection language beyond `all`, `type`, `id`, `index` and `bynum` (see Selections).
- Residues and segments as objects (`atoms.resids` is there), and `TopologyGroup` methods other than `.indices` and `.types`.
- Writers, transformations and the analysis modules: use MDAnalysis for those, as above.
- Formats other than LAMMPS dumps and data files.

## Where results differ

Each difference below was checked by reading the same file with both (MDAnalysis 2.x).

### Values

| | MDAnalysis | trajet |
| --- | --- | --- |
| Positions, velocities, forces | float32 | float64, the exact parsed values |
| Positions | shifted so the box starts at 0 (`positions -= [xlo, ylo, zlo]`) | shifted the same way (same); `absolute_coordinates=True` keeps LAMMPS's own positions |
| Scaled coordinates, box not at 0 | the origin is subtracted twice (once by the conversion, once by the shift) | subtracted once |
| Scaled coordinates (`xs ys zs`) | converted in float32 | converted in float64 with LAMMPS's own formula, so they round as LAMMPS rounds |
| `ts.dimensions` | float32 | float64 |
| `atoms.types` | strings | strings (same) |
| Units | none converted | none converted (same): values are in the dump's LAMMPS units |

float32 keeps about 7 significant digits, so MDAnalysis positions differ from the dump's text from the 7th digit on; trajet gives back exactly the number in the file. On the benchmark dumps the largest difference between the two is about 1e-6.

The box origin: a dump with `ITEM: BOX BOUNDS` of `5 15` gives an atom at `x = 9.1` a position of `4.1` in both, the box starting at 0. The shift is the last step, `x - xlo` in float64, done in C while parsing; a box already at 0 (as in the benchmark dumps) is left alone, since subtracting 0 changes no bit. `Universe(..., absolute_coordinates=True)` gives `9.1`, the number in the file. A data file's own frame is not shifted, in either.

MDAnalysis converts scaled coordinates with the box vectors alone, which already measures from the box's corner, then subtracts the origin as well: with `xlo = -25`, an atom at `xs = 0.5` of a box `-25 25` is at 0 for LAMMPS, 25 after trajet's shift, and 50 in MDAnalysis. trajet subtracts it once, so scaled and unscaled dumps of the same frame agree.

### Unwrapping with image flags (`unwrap_images=True`)

trajet adds whole box vectors in LAMMPS's order (`Domain::unmap`), so it matches what LAMMPS itself would write as `xu yu zu`. MDAnalysis adds `image * [A, B, C]`, which is right only in some cases:

| Dump | MDAnalysis | trajet |
| --- | --- | --- |
| `x y z ix iy iz`, orthogonal box | right | right |
| `x y z ix iy iz`, triclinic box | wrong: ignores the tilt (an atom LAMMPS puts at `(13, 11, 11)` comes out `(11.5, 10.8, 11.0)`) | right |
| `xs ys zs ix iy iz` | wrong: adds box lengths to scaled values before scaling (`15` comes out `105` in a box of 10) | right |
| `xu yu zu ix iy iz` | unwraps a second time (`15` comes out `25`) | leaves them alone: they are already unwrapped |
| No `ix iy iz` columns | raises `ValueError` | raises `ValueError` (same) |

### Frames and atoms

- **Atom count changing between frames**: MDAnalysis raises `ValueError`. trajet reads each frame at its own size. `timeseries()` on its own needs the same count in every frame and says which frame changes; `timeseries(atomgroup)` reads just that group's atoms from every frame (`u.atoms` included), which must be in all of them.
- **No `id` column**: MDAnalysis cannot build its topology and raises. trajet numbers atoms 1, 2, ... in file order.
- **Truncated last frame** (a run that stopped mid-write): trajet drops it and counts it in `trajectory.truncated_frames`.
- **Frame cursor**: the same. Both open on frame 0, `trajectory[i]` moves to frame i, and a finished loop over the trajectory rewinds to frame 0.
- **`timeseries`**: the same `(frames, atoms, 3)` shape and `start`, `stop`, `step`, `order` arguments. trajet adds `out=` (fill your own array or memmap), `threads=`, and `columns=`, which reads `"velocities"`, `"forces"` or any columns of the dump instead of positions; in MDAnalysis those take a loop over the frames, which works here too.
- **Multiple files**: MDAnalysis chains a list of files in the order given. trajet does the same for a list, and also takes LAMMPS's own name patterns: `dump.*.lammpstrj` (ordered by the timestep inside each frame, not by file name; a repeated timestep is an error) and `dump.%.lammpstrj` (per-processor files merged into one frame per timestep), which MDAnalysis does not read.

### Topology and data files

`Universe(topology, *coordinates)` works as in MDAnalysis: `Universe("system.data", "run.lammpstrj")`, `Universe("system.data")` for the data file's one frame, and a dump as its own topology. A dump given as the topology with other coordinates gives only the atoms, as in MDAnalysis.

| | MDAnalysis | trajet |
| --- | --- | --- |
| `ids`, `types`, `resids`, `charges`, `masses` | from the data file | the same values (`charges` float64, not float32) |
| `bonds`, `angles`, `dihedrals`, `impropers` | `TopologyGroup`s with `.indices` and `.types` | the same two attributes, same indices; no other `TopologyGroup` methods |
| Atoms columns without `atom_style` | guessed from the field count: 7 or 10 fields read as `full`, anything else as `molecular`, so `atomic` files fail | the `Atoms # style` comment LAMMPS writes first, then MDAnalysis's guess, with 5 or 8 fields read as `atomic` |
| `atom_style=` | fields only: `"id resid type charge x y z"` | the same, or a style name: `"full"`, `"atomic"`, `"charge"`, `"molecular"`, `"sphere"`, ... |
| Data-file velocities | multiplied by 1000, taking them as `real` units (A/fs) and converting to A/ps, whatever units the run used | as written |
| Positions and velocities | float32 | float64, exactly as written |
| Masses with no `Masses` section | guessed from the type name (0.0 for type `1`) | `None` |
| A missing attribute (`charges` of an atomic system, say) | raises `NoDataError` | `None` |
| Residues (`u.residues`, `atoms.residues`) | yes | no: `atoms.resids` only |
| The data file's atoms against the dump's | same count | same ids |
| `atoms.elements` | only from a topology format that has them, not from LAMMPS files | from the dump's `element` column (first frame), else `None` |

### Extra columns (`additional_columns`)

- **`True`**: the same columns as MDAnalysis: every column but `id`, the position columns of every convention, `vx vy vz` and `fx fy fz`. So `type` and `ix iy iz` are there too.
- **A named column that is not in the dump**: a warning and the rest are read, as in MDAnalysis.
- **`ts.data['step']` and `ts.data['time']`**: both, as in MDAnalysis.
- **A text column** (`element`, type labels): MDAnalysis fails (`could not convert string to float`). trajet puts it in `ts.data` as a `str` array, sorted by id like everything else.
- **`atoms.types`**: strings in both, type labels included.

### Selections

`select_atoms` takes one keyword, `all`, `type`, `id`, `index` or `bynum`, with one or more values and ranges (`"id 1:10 20-30 42"`). MDAnalysis's full selection language (`and`, `or`, `not`, `around`, `resname`, geometry) is not there, and `and`/`or`/`not` raise `ValueError` rather than being misread: select each part and combine the groups' ids. trajet keeps the selections that let the C core skip rows, and leaves analysis to MDAnalysis.
