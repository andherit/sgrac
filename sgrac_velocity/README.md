# sgrac-velocity

`sgrac-velocity` initializes rupture propagation on a triangular fault mesh for
later first-arrival computation. It does not calculate rupture times.

## Build

From the repository root, run `make -C sgrac_velocity`. The Makefile places the
executable in `bin/`.

## Input and output

The filter reads a legacy ASCII VTK `POLYDATA` mesh with `POINTS` and triangular
`POLYGONS`. It preserves geometry, connectivity, ordering, and existing point
and cell data, including slip and supported VTK metadata.

| Parameter | Meaning |
| --- | --- |
| `in` | Input VTK path. Omit it or use `in=-` for standard input. |
| `out` | Output VTK path. Omit it or use `out=-` for standard output. |
| `type` | Required velocity law. Use `type=constant`. |
| `velocity` | Required finite, strictly positive rupture velocity in metres per second. |
| `source` | Required nucleation node. Use the Fortran 1-based position in `POINTS` order, from 1 through the number of nodes. |

The filter adds two double-precision scalars.

| VTK association | Scalar | Initial value |
| --- | --- | --- |
| `CELL_DATA` | `velocity` | The requested speed in m/s on every triangle. |
| `POINT_DATA` | `rupt_time` | Zero seconds at the source and the trilat-time sentinel `1.e32` seconds at every other node. |

An existing `velocity` cell attribute or `rupt_time` point attribute is an error.
Diagnostics go to standard error.

## Examples

supposing the executable directory is the PATH list, the code can be called in different
ways.

```bash
sgrac-velocity in=input.vtk out=output.vtk type=constant velocity=2500.0 source=123
sgrac-velocity type=constant velocity=2500.0 source=123 < input.vtk > output.vtk
cat input.vtk | sgrac-velocity type=constant velocity=2500.0 source=123 > output.vtk
```

Version 1 supports a single source and a spatially constant velocity. The
shared VTK reader limits each input record to 512 characters. Long numeric
arrays can be wrapped across multiple records.
