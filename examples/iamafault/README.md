# rectangular mesh example

As every seismologist knows, a fault is a flat rectangle with a ratio 2:1.

## step up

All the binary are inside `$HOME_SGRAC/bin` and this directory belongs to your `$PATH`


## surface extraction

### sgrac-gmsh-support

We use first the `sgrac-gmsh-support` to mesh a rectangle of length `lx` and width `lz` with
a spacing dimension `lc`. It is using the GMSH api.

```bash
sgrac-gmsh-support lx=120000 lz=80000 lc=500 > parent.vtk
```

The center of the "fault" is an embedded node, with `id=0` and coordinates `(0,0,0)`

### sgrac-geometry - sgrac-mask - sgrac-extract

#### using theta_ellipse

The next step is the computation of different fields on the mesh in order to prepare the 
extraction of a sub-mesh associated to a given magnitude earthquake.

The key factor here is the shape of this sub-fault. In real complex fault surfaces, define a
rectangle is not an easy task. However considering the earthquake rupture surface as a rectangle
has not really a meaning anymore with unstructured meshes.

The first possibility is to consider a anisotropic contour function depending on theta.

```bash
sgrac-geometry source=1 < parent.vtk > geom_theta_ellipse.vtk
```

This command computes different fields on the surface such as the area of each cell and
other fields related to the reference node for the geometry such as the angle with the
vertical projected on the fault respect to downward `z` direction (depth) or the geodetic
distance to the reference node.

<table border="0">
  <tr valign="middle">
    <td align="center" width="33%"><img src="images/area.png"  alt="area" /></td>
    <td align="center" width="33%"><img src="images/theta.png" alt="theta" /></td>
    <td align="center" width="33%"><img src="images/distance.png" alt="distance" /></td>
  </tr>
  <tr valign="middle">
    <td align="center" width="33%">area</td>
    <td align="center" width="33%">theta</td>
    <td align="center" width="33%">distance</td>
  </tr>
</table>

using the fields compute with `sgrac-geometry`, a mask is computed for a target magnitude and
stress drop. The anisotropy of the mask may also be changed in the command line

```bash
sgrac-mask model=ellipse mw=7.0 stressdrop=3.0e6 anis=0.2 < geom_theta_ellipse.vtk > masked_theta_ellipse.vtk
```

<table border="0">
  <tr valign="middle">
    <td align="center" width="33%"></td>
    <td align="center" width="33%"><img src="images/mask_theta.png" alt="theta" /></td>
    <td align="center" width="33%"></td>
  </tr>
  <tr valign="middle">
    <td align="center" width="33%"></td>
    <td align="center" width="33%">mask for Mw 7.0</td>
    <td align="center" width="33%"></td>
  </tr>
</table>

The last step of this sub-event definition is the extraction of the sub-mesh. In this
module, the node id are renumbered. The source node used in `sgrac geometry` becomes
the first node (Id=1 in fortran and Id=0 in Paraview).

```bash
sgrac-extract < masked_theta_ellipse.vtk > rupture.vtk
```

<table border="0">
  <tr valign="middle">
    <td align="center" width="33%"></td>
    <td align="center" width="33%"><img src="images/theta_rupture.png" alt="theta" /></td>
    <td align="center" width="33%"></td>
  </tr>
  <tr valign="middle">
    <td align="center" width="33%"></td>
    <td align="center" width="33%">submesh for Mw 7.0</td>
    <td align="center" width="33%"></td>
  </tr>
</table>

#### using foci_ellipse

An alternative to theta_ellipse for the definition of the shape of the subnet is the definition of
an ellipse through the position of two foci. The resulting shape is less "squared" than the previous
method but it is more stable because it does not rely on the computation of an angle. 

Though it is preferable to choose this approach if the theta field computed by `geometry model=ellipse`
is unstable because a part of the mesh is sub horizontal.

The shape of the sub-mesh is then controlled by the geodetic distance between the two foci.

```bash
sgrac-geometry geometry=foci_ellipse focus1_node=18550 focus2_node=8375 < parent.vtk  > geom_foci_ellipse.vtk
```

In this line, we have used Paraview on parent.vtk to arbitrarily select two nodes. Add 1 to the Id numbers
found in Paraview.

<table border="0">
  <tr valign="middle">
    <td align="center" width="33%"></td>
    <td align="center" width="33%"><img src="images/sum_distance.png" alt="distance sum" /></td>
    <td align="center" width="33%"></td>
  </tr>
  <tr valign="middle">
    <td align="center" width="33%"></td>
    <td align="center" width="33%">sum of the geodetic distances from the two foci</td>
    <td align="center" width="33%"></td>
  </tr>
</table>

## slip building

On the surface we have created in the previous section, we want to apply different types
of slip distribution.

For the original sgrac project, we need a smooth slip function and a k-square distribution.
Inside this project we build the module to construct the smooth slip function and the modules
to create a Probability Density Function for asperities in order to build the heterogeneous
slip distribution with K223d package.

```bash
sgrac-slip-smooth center_node=1 sigma=8000.0 mw=7.0 < scratch_rupture.vtk > scratch_slip.vtk
```
ouput:
```
sgrac-slip-smooth diagnostics:
  mode = physical
  mw =   7.0000000000000000E+00
  mu =   3.0000000000000000E+10
  target M0 =   3.9810717055349858E+19
  unscaled M0 =   1.0843947179561253E+19
  final M0 =   3.9810717055350104E+19
  peak slip =   3.6688409284465382E+00
```

<table border="0">
  <tr valign="middle">
    <td align="center" width="33%"></td>
    <td align="center" width="33%"><img src="images/smooth_slip.png" alt="slip" /></td>
    <td align="center" width="33%"></td>
  </tr>
  <tr valign="middle">
    <td align="center" width="33%"></td>
    <td align="center" width="33%">centered smooth slip function with 0.5m contours</td>
    <td align="center" width="33%"></td>
  </tr>
</table>

## time building

The time building is the core of the sgrac project. The scope is to analyze the modification
of the source time function at the fault scale with different types of rupture velocity correlations
and behaviors.

The operation is composed by two concatenated modules, one for the velocity and one for the time.
The simplex velocity distribution, that will be used as references, is a constant velocity with
no correlation with other source parameters.

```bash
sgrac-velocity type=constant velocity=3000 source=2037 < scratch_slip.vtk | sgrac-time > scratch_time.vtk
```

<table border="0">
  <tr valign="middle">
    <td align="center" width="33%"></td>
    <td align="center" width="33%"><img src="images/time_constant.png" alt="time" /></td>
    <td align="center" width="33%"></td>
  </tr>
  <tr valign="middle">
    <td align="center" width="33%"></td>
    <td align="center" width="33%">isochrones of the rupture history with a constant velocity</td>
    <td align="center" width="33%"></td>
  </tr>
</table>