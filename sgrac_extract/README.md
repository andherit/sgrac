# sgrac-extract

`sgrac-extract` is the fourth SGRAC filter. It reads a VTK legacy `POLYDATA` triangular mesh containing a `CELL_DATA` scalar mask field, extracts selected triangles, and writes a compact child `POLYDATA` mesh.

The output intentionally contains geometry only:

```text
POINTS
POLYGONS
```

No `POINT_DATA` or `CELL_DATA` are written.

## Interface

Pipeline style:

```bash
sgrac-extract < parent_masked.vtk > rupture.vtk
```

File-output style:

```bash
sgrac-extract in=parent_masked.vtk out=rupture.vtk
```

Arguments use the project `forparse` `key=value` convention.

| key | meaning | default |
|---|---|---:|
| `field` | `CELL_DATA` scalar field to use | `mask` |
| `value` | integer value to keep | `1` |
| `in` | optional input VTK file | stdin |
| `out` | optional output VTK file | stdout |

## Selection

Cell `i` is kept if:

```text
int(field(i)) == value
```

The requested field must exist. At least one triangle must be selected.
The default behavior is therefore to extract the rupture mask:

```text
mask == 1
```

## Node Numbering

The child mesh is compactly renumbered. For ordinary input, nodes are ordered in
ascending parent-node order. When the input contains the metadata written by
`sgrac-geometry`, source nodes are promoted to the beginning:

- `theta_ellipse`: the source is child node `1` (VTK point id `0`);
- `foci_ellipse`: focus 1 is child node `1`, focus 2 is child node `2` (VTK
  point ids `0` and `1`).

For `foci_ellipse`, child node `3` is a discrete ellipse-center candidate. It is
chosen from the selected nodes by first considering nodes whose `dg_f1` and
`dg_f2` distances are nearly equal, then selecting the one with the smallest
`dg_f1 + dg_f2`. If no node passes the near-equality tolerance, the node with
the smallest distance imbalance is used. Remaining nodes follow in ascending
parent-node order.

The source metadata uses the internal 1-based Fortran convention; output VTK
connectivity remains zero-based. Extraction fails if declared source/focus nodes
are outside the parent mesh or are absent from the selected triangles.

Inputs without SGRAC source metadata retain the original ascending-order
behavior.

## Example

```bash
../sgrac_gmsh_support/sgrac-gmsh-support lx=120000 lz=80000 lc=500 > parent.vtk
../sgrac_geometry/sgrac-geometry source=1 < parent.vtk > parent_geom.vtk
../sgrac_mask/sgrac-mask mw=6.5 stressdrop=3e6 model=ellipse anis=0.2 < parent_geom.vtk > parent_masked.vtk
./sgrac-extract < parent_masked.vtk > rupture.vtk
```

Expected result:

- `rupture.vtk` contains only `POINTS` and `POLYGONS`.
- No attributes are present.
- The mesh is compactly renumbered.

## Figure

![Extracted mesh wireframe](image/rupture.vtk.png)
`rupture`: wireframe of the extracted mesh.

## Build

```bash
make
```
