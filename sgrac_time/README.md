# sgrac-time

`sgrac-time` computes first-arrival rupture times on a triangular fault mesh.
It does not generate slip, prescribe rupture velocity or select the nucleation
node. Upstream stages provide those inputs.

## Build

Run `make -C sgrac_time` from the repository root to build `bin/sgrac-time`
with GNU Fortran. The Makefile uses the same local trilat-time source location
as the Scotia prototype. Set `TRILAT_SRC=/path/to/trilat-time/src` if your
checkout is elsewhere. The build compiles trilat-time's `generic`, `lists`,
`LAT_mesh`, `LAT_time`, `time_debug`, and `time` modules. It uses build-local
copies to route kernel diagnostics to standard error and give fatal kernel
errors a nonzero exit status.

## Input and output

The filter reads legacy ASCII VTK `POLYDATA` with coordinates in metres and
triangular `POLYGONS`. It requires the following single-component scalars.

| VTK association | Scalar | Units and meaning |
| --- | --- | --- |
| `CELL_DATA` | `velocity` | Metres per second. Each triangle has one finite, strictly positive speed. |
| `POINT_DATA` | `rupt_time` | Seconds, declared as `float` or `double`. Each node has a start time or the trilat-time sentinel `1.e32`. |

At least one node must have an initialized start time in the range from zero
through the kernel's source cutoff of `0.9 * infinity`. Multiple initialized
nodes may have different start times. For a single source, `sgrac-velocity`
sets its initial time to zero and assigns the sentinel to all other nodes.

The filter builds trilat-time's node-to-node adjacency and calls
`timeonevsall2d` in fast mode, as in the Scotia prototype. It replaces the
`rupt_time` payload in place in the output VTK stream. The mesh geometry,
connectivity, field order, slip, velocity and other supported attributes and
metadata are preserved.

## Examples

Omit `in` and `out` or use `-` for standard input and standard output.

```bash
sgrac-time in=scratch_velocity.vtk out=scratch_time.vtk
sgrac-time < scratch_velocity.vtk > scratch_time.vtk
sgrac-velocity type=constant velocity=3000 source=123 < scratch_slip.vtk |
    sgrac-time > scratch_time.vtk
```

## Limitations

Fast mode uses one propagation pass. Additional diffraction passes are outside
version 1. Nodes that remain unreached retain the sentinel and are counted in a
diagnostic on standard error. The shared legacy VTK reader accepts numeric data
wrapped across records of up to 512 characters.

## Tests

After building both `sgrac-time` and `sgrac-velocity`, run
`python3 -m unittest discover -s sgrac_time/tests -v` from the repository root.
The Iamafault integration test uses the example's local slip mesh when present.
