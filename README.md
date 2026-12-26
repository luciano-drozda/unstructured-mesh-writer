# unstructured-mesh-writer

A Julia package, `Writer`, that makes 2-D triangle meshes and 3-D tetrahedron meshes of a box. The box can hold obstacles and a backward-facing step. A 2-D mesh can be extruded into a 3-D mesh. The package needs no mesher library, because it has its own Delaunay refinement.

The writer is a code generator. For each YAML config file, it writes a standalone mesh program and a derivative file. On request, it also writes GPU versions of both.

| `mesh_type` | Dimension | Method |
|---|---|---|
| `gridsplit` (default) | 2-D | Grid of rectangles with 2 triangles in each rectangle |
| `equilateral` | 2-D | Offset rows of near-equilateral triangles |
| `triangle` | 2-D | Delaunay refinement (Ruppert), with obstacles |
| `kuhn` | 3-D | Grid of boxes with 6 tetrahedra in each box |
| `tetra` | 3-D | Delaunay refinement (Shewchuk), with obstacles |

**Contents:** [Gallery](#gallery) · [Install](#install) · [Quick start](#quick-start) · [Config file](#config-file) · [Size boxes](#size-boxes) · [Output files](#output-files) · [Mesh checks](#mesh-checks) · [Obstacles](#obstacles) · [Bodies on a wall](#bodies-on-a-wall) · [Boundary layers](#wall-grading-and-boundary-layers) · [Backward-facing step](#backward-facing-step) · [Extrusion](#extrusion-of-a-2-d-mesh) · [Mesh hierarchies](#mesh-hierarchies) · [Mesh quality](#mesh-quality) · [Derivatives and GPU](#generated-programs-derivatives-and-gpu-code) · [Old meshes](#notes-for-old-meshes)

## Gallery

Each mesh in this gallery has its YAML config in [`gallery/`](gallery/).

### Plain meshes

| | | |
|---|---|---|
| ![triangle_plain](gallery/triangle_plain.png)<br><b>triangle_plain</b> | ![triangle_circle](gallery/triangle_circle.png)<br><b>triangle_circle</b> | ![triangle_rectangle](gallery/triangle_rectangle.png)<br><b>triangle_rectangle</b> |
| ![tetra_plain](gallery/tetra_plain.png)<br><b>tetra_plain</b> | ![equilateral_plain](gallery/equilateral_plain.png)<br><b>equilateral_plain</b> | ![gridsplit_backslash](gallery/gridsplit_backslash.png)<br><b>gridsplit_backslash</b> |
| ![gridsplit_slash](gallery/gridsplit_slash.png)<br><b>gridsplit_slash</b> | ![gridsplit_alternate](gallery/gridsplit_alternate.png)<br><b>gridsplit_alternate</b> | ![gridsplit_stretched_onesided](gallery/gridsplit_stretched_onesided.png)<br><b>gridsplit_stretched_onesided</b> |
| ![gridsplit_stretched_symmetric](gallery/gridsplit_stretched_symmetric.png)<br><b>gridsplit_stretched_symmetric</b> | ![kuhn_main](gallery/kuhn_main.png)<br><b>kuhn_main</b> | ![kuhn_flip_x](gallery/kuhn_flip_x.png)<br><b>kuhn_flip_x</b> |
| ![kuhn_flip_y](gallery/kuhn_flip_y.png)<br><b>kuhn_flip_y</b> | ![kuhn_flip_z](gallery/kuhn_flip_z.png)<br><b>kuhn_flip_z</b> | ![kuhn_alternate_layers](gallery/kuhn_alternate_layers.png)<br><b>kuhn_alternate_layers</b> |
| ![kuhn_stretched_onesided](gallery/kuhn_stretched_onesided.png)<br><b>kuhn_stretched_onesided</b> | ![kuhn_stretched_symmetric](gallery/kuhn_stretched_symmetric.png)<br><b>kuhn_stretched_symmetric</b> | |

### Meshes with boundary layers

| | |
|---|---|
| ![layers_channel](gallery/layers_channel.png)<br><b>layers_channel</b>: periodic channel with layers on walls 1 and 3 | ![layers_cylinder](gallery/layers_cylinder.png)<br><b>layers_cylinder</b>: layers on the walls and on a circle |
| ![layers_step](gallery/layers_step.png)<br><b>layers_step</b>: step with a circle | ![layers_tetra_sphere](gallery/layers_tetra_sphere.png)<br><b>layers_tetra_sphere</b>: 3-D mesh cut at z = 0.5 |

### Meshes with a step

| | |
|---|---|
| ![step_gridsplit](gallery/step_gridsplit.png)<br><b>step_gridsplit</b> | ![step_triangle](gallery/step_triangle.png)<br><b>step_triangle</b> |
| ![step_kuhn](gallery/step_kuhn.png)<br><b>step_kuhn</b> | ![step_tetra](gallery/step_tetra.png)<br><b>step_tetra</b> |

### Size boxes and extrusion

| | |
|---|---|
| ![size_box_wake](gallery/size_box_wake.png)<br><b>size_box_wake</b>: a circle with a [size box](#size-boxes) in its wake | ![extrude_cylinder](gallery/extrude_cylinder.png)<br><b>extrude_cylinder</b>: a circle with layers, [extruded](#extrusion-of-a-2-d-mesh) to 3-D |

### Hierarchy levels

Each row shows levels 0, 1 and 2 of one hierarchy. `hier_gridsplit_stretched` also has a [level 3 image](gallery/hier_gridsplit_stretched_L3.png).

| Level 0 | Level 1 | Level 2 |
|---|---|---|
| ![hier_triangle_circle_L0](gallery/hier_triangle_circle_L0.png)<br><b>hier_triangle_circle</b> | ![hier_triangle_circle_L1](gallery/hier_triangle_circle_L1.png) | ![hier_triangle_circle_L2](gallery/hier_triangle_circle_L2.png) |
| ![hier_kuhn_L0](gallery/hier_kuhn_L0.png)<br><b>hier_kuhn</b> | ![hier_kuhn_L1](gallery/hier_kuhn_L1.png) | ![hier_kuhn_L2](gallery/hier_kuhn_L2.png) |
| ![hier_tetra_sphere_L0](gallery/hier_tetra_sphere_L0.png)<br><b>hier_tetra_sphere</b> | ![hier_tetra_sphere_L1](gallery/hier_tetra_sphere_L1.png) | ![hier_tetra_sphere_L2](gallery/hier_tetra_sphere_L2.png) |
| ![hier_gridsplit_stretched_L0](gallery/hier_gridsplit_stretched_L0.png)<br><b>hier_gridsplit_stretched</b> | ![hier_gridsplit_stretched_L1](gallery/hier_gridsplit_stretched_L1.png) | ![hier_gridsplit_stretched_L2](gallery/hier_gridsplit_stretched_L2.png) |

### Make the images again

The images come from `render.py`, which needs ParaView (`pvbatch`). Git ignores the mesh files and the `*-writer-gen/` folders.

```bash
julia --project=. -e 'using Writer; for p in writer_file("gallery/"); run(`$(Base.julia_cmd()) --project=. $p`); end'
pvbatch --force-offscreen-rendering render.py gallery/
```

`render.py` has two options:

- `--clip-z` cuts a 3-D mesh at the middle z plane and keeps the lower half.
- `--line-width=W` sets the edge width in pixels. The default is 3.

The second command draws every mesh with the default options. The `layers_*` images use thinner lines: width 2 for `layers_channel` and `layers_cylinder`, width 1 for the other two. `size_box_wake` and `extrude_cylinder` use width 2. For example:

```bash
pvbatch --force-offscreen-rendering render.py gallery/layers_tetra_sphere.xdmf 1600 1000 --clip-z --line-width=1
```

## Install

Run this command once in the folder of the package:

```bash
julia --project=. -e 'import Pkg; Pkg.instantiate()'
```

- `Project.toml` and `Manifest.toml` pin the packages: YAML 0.4.17, HDF5 0.17.4 and STADE 0.10.1, with their dependencies.
- STADE is not in the General registry. It comes from the `main` branch of <https://github.com/cerfacs/STADE.jl>.
- The Manifest was made with Julia 1.10.11.
- The command needs a network. In a clean Julia folder, it took about 3 minutes.
- Always use `--project=.`. Without it, Julia uses your global environment.

## Quick start

1. Make the mesh program from a config:

   ```bash
   julia --project=. -e 'using Writer; writer_file("gallery/triangle_circle.yaml")'
   ```

2. Run the mesh program:

   ```bash
   julia --project=. gallery/triangle_circle-writer-gen/triangle_circle.jl
   ```

The program writes `triangle_circle.h5` and `triangle_circle.xdmf` next to the YAML file. The config is:

```yaml
mesh_type: triangle
box_length: [1.0, 1.0]
periodic: [false, false]
mesh_options:
  mesh_size: 0.16666667
  min_angle: 20.0
obstacles:
  - shape: circle
    center: [0.5, 0.5]
    radius: 0.15
```

`writer_file` also accepts a folder. It then reads every `.yaml` file that lies directly in that folder.

## Config file

"Grid types" means `gridsplit`, `equilateral` and `kuhn`. A key that does not fit the mesh type gives an error.

| Key | Mesh types | Meaning |
|---|---|---|
| `mesh_type` | all | See the table at the top. A config with `mesh_options` must have this key. |
| `box_length` | all | Required. One length for each axis. |
| `periodic` | all | One `true` or `false` for each axis. Default: all `false`. |
| `n_divisions` | grid types | Required. One number for each axis. |
| `diagonal` | `gridsplit`, `kuhn` | `gridsplit`: `backslash` (default), `slash`, `alternate`. `kuhn`: `main` (default), `flip_x`, `flip_y`, `flip_z`, `alternate_layers`. |
| `stretching_ratio`, `stretching_symmetric` | `gridsplit`, `kuhn` | Stretch the grid. The ratios must be positive. |
| `stretching_first_height` | `gridsplit`, `kuhn` | Width of the first cell at a wall. See [First-height grading](#first-height-grading-on-grids). |
| `mesh_options` | `triangle`, `tetra` | Required. See the next table. |
| `obstacles` | `triangle`, `tetra` | List of bodies. See [Obstacles](#obstacles). |
| `size_boxes` | `triangle`, `tetra` | Boxes with a smaller target size. See [Size boxes](#size-boxes). |
| `boundary_layers` | `triangle`, `tetra` | Layers of thin cells next to walls. |
| `step` | all except `equilateral` | Backward-facing step. |
| `hierarchy` | all | Nested meshes for multigrid. |
| `extrude` | 2-D types | 3-D mesh from the 2-D mesh. See [Extrusion](#extrusion-of-a-2-d-mesh). |
| `diff_mode` | all | `adjoint` (default) or `tangent`. |
| `gpu_backend` | all | `cuda`, `amdgpu`, `metal` or `jacc`. Without it, the writer makes no GPU code. |
| `hdf5_deflate` | all | Compression level from 0 to 9. Default: 2. |

Keys of `mesh_options`:

| Key | Mesh types | Default | Meaning |
|---|---|---|---|
| `mesh_size` | both | required | Target edge length far from obstacles |
| `mesh_size_obstacle` | both | `mesh_size` | Target edge length on obstacles |
| `grading` | both | 0.3 | Growth of the target size per unit of distance from an obstacle |
| `min_angle` | `triangle` | 20.0 | Smallest angle that the refinement enforces, in (0, 20.7] degrees |
| `radius_edge_bound` | `tetra` | 2.0 | Largest ratio of circumradius to shortest edge, 2.0 or more |
| `min_dihedral` | `tetra` | 10.0 | Goal for the smallest dihedral angle, in [0, 60] degrees. 0 turns it off. |
| `max_dihedral` | `tetra` | 0 | Goal for the largest dihedral angle. 0 (off) or in [90, 180) degrees. |
| `smoothing_sweeps` | both | 3 | Number of Jacobi smoothing sweeps |
| `max_vertices` | both | 2000000 (`triangle`), 1000000 (`tetra`) | Safety limit on the vertex count |

## Size boxes

`size_boxes` makes the cells smaller in a part of the domain, for example in the wake of a body or in a shear layer.

```yaml
mesh_type: triangle
box_length: [4.0, 2.0]
mesh_options: {mesh_size: 0.2}
size_boxes:
  - {min: [1.0, 0.5], max: [2.0, 1.2], size: 0.05}
```

| Key of a box | Meaning |
|---|---|
| `min`, `max` | Low and high corner, 2 numbers for `triangle` and 3 for `tetra` |
| `size` | Target edge length in the box |

- The target size at a point is the smallest of `mesh_size`, the size from the obstacles and the size from each box. A box never makes a cell larger.
- Outside a box, its size grows by `grading` per unit of distance.
- Edges in a box are mostly shorter than `size`. In the tests, the median edge is between 0.55 and 1.0 times `size`.
- With boundary layers, a box does not change the layer heights. It can make the columns closer together along the wall.
- With [extrusion](#extrusion-of-a-2-d-mesh), the box has 2 numbers for each corner and applies over the whole span. The step along z does not change.
- A box can reach past the domain. It does not wrap around a periodic side.
- Without the key, the writer makes the same mesh as before.

## Output files

### HDF5 schema

Matrices are row-major with the shape (N, k), as XDMF, `h5py` and ParaView expect. All numbers of vertices, cells, edges and faces in the file are 0-based.

| Dataset | Shape | Content |
|---|---|---|
| `points` | (nVertices, 3) | Vertex coordinates. In 2-D, z is 0. |
| `cell_to_vertex` | (nCells, 3 or 4) | Vertices of each cell. In 2-D, they have a positive orientation. |
| `cell_to_edge` | (nCells, 3 or 6) | Edges of each cell |
| `vertex_to_vertex` | (nEdges, 2) | End vertices of each edge, the smaller number first |
| `vertex_to_cell/offsets`, `.../indices` | (nVertices+1), (nIndices) | Cells around each vertex, in CSR form |
| `cell_vol`, `vertex_vol` | (nCells), (nVertices) | Cell measures and dual vertex measures |
| `cell_vertex_normal` | (nCells, dim+1, 3) | Area vector of the face opposite each local vertex, not summed onto global vertices |
| `boundary/point_markers` | (nVertices) | Marker of each vertex |
| `boundary/edge_markers` | (nEdges) | 2-D only. Marker of each edge. |
| `boundary/face_vertices` | (nBoundaryFaces, 3) | 3-D only. The normal of this vertex order points out of the domain. |
| `boundary/face_cell` | (nBoundaryFaces) | 3-D only. The cell of each boundary face. |
| `boundary/face_markers` | (nBoundaryFaces) | 3-D only. The marker of each boundary face. |
| `layers/wall_distance`, `layers/wall_distance_cell` | (nVertices), (nCells) | With layers or first-height grading. Distance to the nearest wall. |
| `layers/cell_layer` | (nCells) | With `boundary_layers`. 0 is the outer mesh, 1 is the first layer. |
| `layers/record_<i>` | group | With `boundary_layers`. One group for each record, counted from 0. |
| `periodicity/*_pairs`, `all_pairs` | (nPairs, 2) | Periodic vertex pairs |
| `periodicity/*_edge_pairs`, `all_edge_pairs` | (nPairs, 2) | Periodic edge pairs, as rows of `vertex_to_vertex` |
| `periodicity/*_face_pairs` | (nPairs, 2) | 3-D only. Periodic face pairs, as rows of `boundary/face_vertices`. |
| `periodicity/*_cell_pairs` | (nPairs, 2) | Cells that touch across a periodic side |

Attributes:

- `schema_version` is 1. It increases when a layout or a meaning changes. A new dataset or attribute does not change it.
- `mesh_type` is `triangle` for every 2-D mesh and `tetra` for every 3-D mesh.
- The other attributes are `dimension`, `box_length`, `n_vertices`, `n_cells`, `n_edges` and, in 3-D, `n_boundary_faces`.
- A record group has `walls`, `first_height`, `growth`, `growth_given`, `n_layers`, `thickness` and, if set, `top_size`.
- The group `layers` has `kind`, which is `grid_first_height` or `boundary_layers`. For first-height grading, it also has `first_height`, `stretching_ratio`, `stretching_symmetric` and `wall_markers`.
- A mesh with a step has the group `domain` with `kind`, `step_length` and `step_height`.

The compression level does not change the values in the file. A level above 0 uses the shuffle filter and then deflate. On 750 000 `kuhn` cells:

| Level | Time | File size |
|---|---|---|
| 0 | 0.8 s | 174 MiB |
| 2 (default) | 1.4 s | 3.6 MiB |

Level 9 is not useful. It takes 30 times longer than level 4.

### Markers

A marker is a whole number that names a part of the boundary. The marker 0 means the inside of the domain. The solver sets a boundary condition for each marker.

| Boundary part | 2-D | 3-D |
|---|---|---|
| x = 0 (inlet with a step) | 4 | 1 |
| x = Lx (outlet with a step) | 2 | 2 |
| y = 0 (bottom) | 1 | 3 |
| y = Ly (top) | 3 | 4 |
| z = 0 and z = Lz | | 5 and 6 |
| Step floor | 5 | 7 |
| Step face | 6 | 8 |
| Obstacle number i, counted from 0 | 10 + i | 100 + i |

- A face has the marker of the boundary part that holds its 3 vertices.
- A vertex has only one marker. At a corner or a shared edge, the lowest number wins. An [extruded mesh](#extrusion-of-a-2-d-mesh) has one exception.
- A periodic side keeps the marker of its box side. Read the attributes `periodic_x`, `periodic_y` and `periodic_z` before you treat markers 1 to 6 as walls.
- The boundary faces are in the order of their cells.

### Periodic sides

A periodic axis does not wrap the mesh. The two sides keep their own vertices, and they have the same pattern of edges and faces. The group `periodicity` holds the pairs for each periodic axis `x`, `y` or `z`.

- `<axis>_pairs`: vertex pairs (low side, high side).
- `<axis>_edge_pairs`: edge pairs (low side, high side).
- `<axis>_face_pairs` (3-D): boundary face pairs. The two outward normals are opposite.
- `<axis>_cell_pairs`: the cells of each face pair (3-D) or edge pair (2-D), in the same row order. A corner cell can appear in several rows.
- `all_pairs` and `all_edge_pairs`: every pair in a group of vertices or edges that map onto each other. At a corner of a mesh that is periodic along x and y, 4 vertices give 6 pairs.

A dataset with no rows is absent. The pair lists do not include diagonal neighbors, which touch over two axes at an edge or a vertex. `vertex_vol` holds the total of a periodic group at every member. The writer logs a `[warn]` line when a vertex, an edge or a face has no image. A mesh of the writer has none.

### Load a mesh

`load_mesh(path)` reads a `.h5` file and returns a `NamedTuple`. Each matrix has the shape (N, k). Every number of a vertex, cell or edge is 1-based.

```julia
import Writer: load_mesh, signed_measure_3d_kernel
m = load_mesh("box.h5")   # a 3-D mesh
m.pts      # (N, 3) Float64
m.cells    # (nCells, 4) Int, 1-based
m.c2e      # (nCells, 6) Int, 1-based
meas = zeros(size(m.cells, 1))
signed_measure_3d_kernel(m.cells, m.pts, size(m.cells, 1), meas)
```

The other fields are:

- `edges`, `cellVol`, `cvn`, `vertexVol`, `v2cOff`, `v2cIdx`
- `ptMk`, `edgeMk` (2-D only), `faceVerts`, `faceCell`, `faceMk` (3-D only, else `nothing`)
- `layers`, `step`, `hierarchy` (each is `nothing` when the mesh has none)
- `periodic`, `perPairs`, `allPairs`, `perEdgePairs`, `allEdgePairs`, `perFacePairs`, `perCellPairs`
- `obstacles`, `quality`, `dim`, `meshType`, `boxLength`, `schemaVersion`

The cells of vertex `v` are `v2cIdx[v2cOff[v]:v2cOff[v+1]-1]`. The function stops with an error when `schema_version` is not 1. For a file from an older writer with no face table or pair lists, it gives `nothing` and empty dictionaries.

## Mesh checks

The writer checks each mesh before it writes it. A failed check stops the run with an error, and the writer does not write that mesh.

| Check | Meaning of a failure |
|---|---|
| Every boundary edge (2-D) and face (3-D) has a marker. | The mesh has a gap or a fault. |
| No edge (2-D) or face (3-D) belongs to more than 2 cells. | Cells overlap or the mesh is badly connected. |
| The 2 cells of an edge or face lie on opposite sides of it. | The cells overlap, or one of them is flat. |
| `triangle`: every corner of a `rectangle`, `polygon`, `naca4` or `ellipse` body is on the mesh boundary. | Cells cover a part of the body or leave out a part of the fluid. |
| `tetra`: no boundary face cuts a corner, an edge or a rim of a `box` or `cylinder`. | The surface of the body is wrong. |

The error message gives the place of the first fault. Such an error is a fault of the writer, so report it with the config file. For the first 3 checks, a different mesh size can avoid it.

The last check has limits. It does not find a rim cut that is shallower than the sag of one flat facet. It does not apply to a `sphere` or an `ellipsoid`. In a hierarchy, it checks level 0.

## Obstacles

Each record of `obstacles` has `shape`, `center` and the keys of the shape. A `polygon` takes `points` in place of `center`.

| `mesh_type` | Shapes |
|---|---|
| `triangle` | `circle` (`radius`), `rectangle` (`half_extents`), `polygon`, `naca4`, `ellipse` |
| `tetra` | `sphere` (`radius`), `box` (`half_extents`), `cylinder`, `ellipsoid` |

An obstacle that crosses the box is an error. Two obstacles with overlapping bounding boxes are an error. A body can touch the box only as [Bodies on a wall](#bodies-on-a-wall) describes.

### Bodies with a polygon outline (2-D)

```yaml
obstacles:
  - shape: polygon
    points: [[1.0, 0.5], [2.2, 0.5], [2.2, 0.8], [1.4, 0.8], [1.4, 1.5], [1.0, 1.5]]
  - shape: naca4
    code: "4412"
    chord: 1.0
    angle_of_attack: 5.0      # degrees, turns the airfoil about the quarter chord
    trailing_edge: sharp      # or blunt
    center: [3.0, 1.0]        # the quarter-chord point
  - shape: ellipse
    radii: [0.5, 0.2]
    angle: 20.0
    center: [1.0, 1.4]
```

| Shape | Keys |
|---|---|
| `polygon` | `points`: at least 3 corners, clockwise or counterclockwise. Optional `transform` with `scale`, `rotate` (degrees) and `translate`, applied in this order. |
| `naca4` | `code` (4 digits), `chord`, `center`. Optional `angle_of_attack` (default 0) and `trailing_edge` (default `sharp`). |
| `ellipse` | `radii` (2 values), `center`, optional `angle` (default 0). The polygon lies inside the curve. |

- A polygon must have an area and no crossing or touching edges. It must not touch another body.
- A corner closer than 0.25 × `mesh_size_obstacle` to the next corner gives a `[warn]` line.
- The HDF5 group of the body has the outline as `points_x` and `points_y`.
- All 3 shapes can have [boundary layers](#boundary-layers).
- For `naca4` and `ellipse`, `curve_error` is the largest distance from the polygon to the exact curve. It falls by about 4 when you halve `mesh_size_obstacle`.

**Sharp tips.** A corner with an interior angle below 60 degrees is a tip. The writer refines the mesh in rings around a tip. A tip with two equal sides gives a smallest angle near 20 degrees or more. A tip with unequal sides and an angle near 14 degrees can stop with "refinement does not end". Then round the tip or use a blunt trailing edge.

### Cylinders and ellipsoids (3-D)

```yaml
obstacles:
  - shape: cylinder
    center: [1.5, 1.5, 1.5]
    radius: 0.5
    length: 1.2          # the full length
    axis: z              # x, y or z. The default is z.
  - shape: ellipsoid
    center: [3.0, 1.5, 1.5]
    radii: [0.7, 0.5, 0.4]
```

The surface of each body is a set of flat triangles with their vertices on the exact surface. The mesh therefore holds a little less than the exact body volume. The HDF5 group of a body has `half_extents`. A cylinder also has `axis`, `cylinder_radius` and `half_length`.

Limits:

- The axis of a cylinder is a coordinate axis.
- Every surface triangle of an ellipsoid needs angles of 45 degrees or more. All shapes whose largest radius is at most 1.5 times the smallest radius pass. Some flatter shapes also pass.
- For a shape that is too thin, the writer stops with an error.

## Bodies on a wall

A body can stand on one wall: a side of the box, or a wall of the step. The writer finds the contact from the shape. The mesh has no cell under the footprint of the body. The HDF5 group of such a body has the attribute `wall`, which is the marker of that wall.

### Bodies on a wall (2-D)

| Shape | Contact |
|---|---|
| `rectangle` | One side lies on the wall. |
| `polygon` | One run of edges lies on the wall. A contact at one point is an error. |
| `circle` | The center lies on the wall. The body is a half disk. |
| `ellipse` | The center lies on the wall. The body is a half ellipse, at any `angle`. |

```yaml
obstacles:
  - shape: rectangle
    center: [2.0, 0.4]       # the bottom is on y = 0
    half_extents: [0.5, 0.4]
  - shape: circle
    center: [5.0, 0.0]       # a half disk on the floor
    radius: 0.7
```

- A body in a corner, between two sides or across a side is an error.
- Keep at least 0.5 × `mesh_size_obstacle` between the body and a corner or another body on the same wall.
- The side that holds the body cannot be periodic. The other direction can be periodic.
- A vertex on both the wall and the body has the marker of the wall.
- A `naca4` body cannot stand on a wall, because it has no flat edge.

### Bodies on a wall (3-D)

A `box`, `cylinder`, `sphere` or `ellipsoid` can stand on one face of the box.

| Shape | Contact |
|---|---|
| `box` | One face of the body lies on the face of the box. |
| `cylinder` | One end lies on the face, and the axis is normal to the face. |
| `sphere` | The center lies on the face. The body is a half sphere. |
| `ellipsoid` | The center lies on the face. The body is a half ellipsoid. |

```yaml
mesh_type: tetra
box_length: [4.0, 3.0, 2.0]
obstacles:
  - shape: box
    center: [1.5, 1.5, 0.4]      # the bottom is on z = 0
    half_extents: [0.4, 0.4, 0.4]
```

- The face that holds the body cannot be periodic.
- A vertex on both the face and the body has the marker of the face.
- A round body needs a gap of `mesh_size_obstacle` to the edges of its face and to other bodies.
- A cylinder that lies along a face is an error.
- A half ellipsoid has the same shape limit as a full ellipsoid: every surface triangle needs angles of 45 degrees or more.

## Wall grading and boundary layers

### First-height grading on grids

`stretching_first_height` sets the width of the first cell at a wall of a `gridsplit` or `kuhn` mesh. It has one number for each axis.

```yaml
mesh_type: gridsplit
box_length: [4.0, 2.0]
n_divisions: [8, 40]
periodic: [true, false]
stretching_first_height: [0.0, 0.02]   # the first cell next to each wall is 0.02 high
stretching_symmetric: [false, true]    # both ends of y are walls
```

- The value 0 turns the grading off on that axis.
- A positive value grades toward the low end of the axis. A negative value grades toward the high end.
- With `stretching_symmetric`, the value applies at both ends, and `n_divisions` must be even.
- The first cell must be smaller than the uniform width.
- Do not use this key and a `stretching_ratio` other than 1 on the same axis.
- This key does not work with `step`.

The writer finds the stretching ratio and logs it. The derivative file keeps the ratio as its input. To get a derivative with respect to the first height, use the chain rule outside that file.

### Boundary layers

`boundary_layers` puts layers of thin cells next to walls of a `triangle` or `tetra` mesh. It is a list of records.

```yaml
mesh_type: triangle
box_length: [4.0, 2.0]
periodic: [true, false]
mesh_options:
  mesh_size: 0.4
  mesh_size_obstacle: 0.15
obstacles:
  - shape: circle
    center: [2.0, 1.0]
    radius: 0.3
boundary_layers:
  - walls: [1, 3]          # the bottom and the top of the box
    first_height: 0.02
    growth: 1.2
    layers: 4
  - walls: [10]            # the first obstacle
    first_height: 0.01
    growth: 1.25
    thickness: 0.06        # the writer fits the number of layers
```

| Key | Meaning |
|---|---|
| `walls` | List of [markers](#markers). |
| `first_height` | Required. Height of the first layer. |
| `growth` | Required. Ratio of two layer heights, 1 or more. |
| `layers` or `thickness` | Give exactly one of them. |
| `top_size` | Optional. Size of the outer mesh next to the layers of a body or step. |

With `thickness`, the writer takes the nearest whole number of layers. It then solves the growth again, so it can be larger than your value. The log shows the growth that the writer used. The smallest `top_size` value replaces `mesh_size_obstacle`. The box sides use `mesh_size`.

Rules for `walls`:

- A wall can be in one record only.
- A periodic side is not a wall.
- With a step, the inlet side cannot have layers.
- With a step, put the step floor and the step face in the same record, or give neither of them layers.
- Where two walls meet at a vertex, their records must have the same thickness.

The writer meshes a smaller domain with the Delaunay mesher. It then fills the space up to the walls with layer cells. The wall vertices lie on the exact geometry.

- At a convex corner of plane walls, the layers form a mitre. The corner column is the square root of 2 times the thickness long. Where 3 walls meet, the factor is the square root of 3.
- On a sphere, some columns are shorter than the thickness, so the first layer is thinner there. The attributes `layer_max_column_ratio` and `layer_min_volume_ratio` show the effect.
- The writer can stop with an error at a convex edge, when it cannot cut the layer cells without overlap. A smaller first height, a smaller growth, fewer layers or a finer surface mesh can help. The error gives the position.
- For a polygon body, the writer stops with an error when the offset outline crosses itself. This can occur in a narrow concave corner. Use a smaller thickness or `first_height`.

### Layers on a body on a wall (2-D)

A circle, rectangle, polygon or half ellipse on a wall can have layers.

- When the wall has no layers, the body must meet it at 90 degrees or more, measured in the fluid.
- A half ellipse must be higher than the thickness.
- The wall can have layers too. Put the wall and the body in one record.
- A polygon can then meet the wall at any angle. A very sharp angle gives a long corner column.
- A rectangle without layers can stand on a wall with layers. A half disk, half ellipse or polygon cannot.

### Layers on a body on a wall (3-D)

A box, cylinder, half sphere or half ellipsoid on a face can have layers. Name its marker (100, 101, …) in a record. The face can have layers too. Then put both in one record, for example `walls: [5, 100]`, with one thickness. If the face has layers, the body must have them too.

```yaml
obstacles:
  - shape: box
    center: [1.5, 1.0, 0.3]       # the bottom is on z = 0
    half_extents: [0.4, 0.3, 0.3]
boundary_layers:
  - walls: [100]
    first_height: 0.03
    growth: 1.3
    layers: 3
```

- Keep the bodies apart by more than 2 layer thicknesses plus a few cells of `mesh_size_obstacle`. Closer bodies give dihedral angles below 1 degree.
- With a hierarchy and `first_height_at: finest`, level 0 has thicker layers. The bodies then need a larger gap.
- For a half sphere, the writer can try the mesh up to 6 times. Each failed try logs a `[warn]` line.
- A half ellipsoid with a coarse surface and thick layers can fail. This can occur when `mesh_size_obstacle` is near 2/3 of the smallest radius and the thickness is half that radius or more. Use a smaller `mesh_size_obstacle`.

### Layers on cylinders and ellipsoids (3-D)

A free cylinder or one on a face can have layers. The side and the caps meet at the rim. There the layers are up to the square root of 2 times thicker, and the columns lean by up to 45 degrees.

A free ellipsoid can have layers too:

```yaml
obstacles:
  - shape: ellipsoid
    center: [1.6, 1.5, 1.0]
    radii: [0.6, 0.4, 0.3]
boundary_layers:
  - walls: [100]
    first_height: 0.02
    growth: 1.3
    layers: 4
```

A column goes to the nearest point of the true ellipsoid. Away from the axis ends, a column is a little shorter than the thickness. For the radii above and a thickness of 0.124, the smallest ratio is 0.955. `layers/wall_distance` holds the true distance to the wall.

## Backward-facing step

`step` removes a block from the lower-left corner of the box. The flow goes along +x. The inlet is the side x = 0 above the step. The outlet is the side x = Lx.

```yaml
mesh_type: triangle
box_length: [6.0, 2.0]
step:
  length: 1.3    # the step block is [0, length] x [0, height]
  height: 0.9
mesh_options:
  mesh_size: 0.3
  mesh_size_obstacle: 0.1   # also the target size on the step walls
```

- `gridsplit`, `kuhn`, `triangle` and `tetra` accept the key.
- `length` and `height` must be above 0 and below the box lengths.
- `periodic` must be `false` along x and y. In 3-D, z can be periodic.
- `gridsplit` and `kuhn` need both values on grid lines. The error names the two nearest grid lines.
- `tetra` can move the step corner by less than 1e-10 of the box length. The file keeps the moved value.
- An obstacle that overlaps the step, or touches it without standing on it, is an error. A gap below `mesh_size_obstacle` gives a warning.
- A hierarchy works on all 4 mesh types. It copies the markers.

At a shared vertex, the lowest marker wins. The inner corner of the step therefore has the floor marker. In 3-D with periodic z, the step vertices on the z sides keep the marker 5 or 6. To find the step walls there, use the coordinates with `step_length` and `step_height`.

A `gridsplit` mesh of `nx` × `ny` divisions with a step of `ix` × `jy` cells has:

- (nx + 1)(ny + 1) − ix·jy vertices and 2(nx·ny − ix·jy) triangles
- ix edges with marker 5, jy edges with marker 6 and ny − jy edges with marker 4

A `kuhn` mesh has (nx + 1)(ny + 1)(nz + 1) − ix·jy(nz + 1) vertices and 6·nz(nx·ny − ix·jy) tetrahedra.

### Bodies in a box with a step

A body can stand on any wall of a box with a step, as [Bodies on a wall](#bodies-on-a-wall) describes. In 2-D, this includes a circle, rectangle, polygon or half ellipse. In 3-D, it includes a box, cylinder, half sphere or half ellipsoid.

```yaml
mesh_type: tetra
box_length: [4.0, 2.0, 1.5]
periodic: [false, false, false]
step:
  length: 1.5
  height: 0.8
obstacles:
  - shape: sphere              # a half sphere on the step floor
    center: [0.7, 0.8, 0.75]
    radius: 0.25
  - shape: cylinder            # a cylinder on the step face
    center: [1.75, 0.4, 0.75]
    radius: 0.2
    length: 0.5
    axis: x
mesh_options:
  mesh_size: 0.4
  mesh_size_obstacle: 0.15
```

- A body stays on one wall. It cannot reach past the edge of the step.
- In 2-D, keep at least 0.5 × `mesh_size_obstacle` to the step edge, the corners and other bodies.
- With layers, put the body and its wall in one record. If a step wall is in a record, the other step wall is in it too.
- In 3-D, a body on the front or back side can cross the line of one step wall. On one side, one round body cannot cross the line of a step wall while another crosses the other line.

## Extrusion of a 2-D mesh

`extrude` makes a 3-D mesh of tetrahedra from a 2-D mesh. Use it for a body or a floor with the same cross-section over the whole span, such as a cylinder, an airfoil section or a backward-facing step. It works with the three 2-D mesh types, with or without boundary layers.

```yaml
mesh_type: triangle
box_length: [2.2, 0.41]
periodic: [false, false]
obstacles:
  - {shape: circle, center: [0.2, 0.2], radius: 0.05}
mesh_options: {mesh_size: 0.05, mesh_size_obstacle: 0.01}
boundary_layers:
  - {walls: [1, 3], first_height: 0.004, growth: 1.3, layers: 3}
  - {walls: [10], first_height: 0.001, growth: 1.25, layers: 5}
extrude:
  length: 0.1   # span along z
  cells: 8      # equal steps, 2 or more
```

All other keys describe the 2-D mesh and keep their 2-D numbers. For example, `walls: [10]` is the first obstacle. The writer builds the 2-D mesh, copies its vertices to `cells + 1` levels along z, and splits each prism into 3 tetrahedra. The 3-D mesh has 3 x (triangles) x (`cells`) cells.

The result is a 3-D mesh:

- The z direction is always periodic. The x and y directions keep their 2-D setting.
- The markers follow the 3-D column of the [marker table](#markers). The box sides 4, 2, 1 and 3 become the faces 1, 2, 3 and 4. The z faces are 5 and 6. Step markers 5 and 6 become 7 and 8. Obstacle 10 + i becomes 100 + i.
- A vertex on a z face takes the marker 5 or 6 only when it has no other marker. So a vertex of a body or of a step keeps its marker there. This differs from the rule for the other 3-D meshes, where the lowest number wins. The face markers of the z faces are 5 and 6.
- A record of `boundary_layers` in the file holds the 3-D marker numbers in `walls`.
- The wall distance does not depend on z. A tetrahedron has the `cell_layer` of its triangle.
- An obstacle keeps its 2-D shape name. Its center and half extents have 3 entries, and it has the attribute `extruded_length`. `load_mesh` gives it as `extrudedLength`. The outline points are in x and y.
- The derivative file is for the tetrahedron volumes (`root_tetra_volumes`).

Limits:

- The steps along z are equal.
- A body cannot end inside the span.
- A periodic x or y axis needs at least 2 cells across it.
- A hierarchy works with `boundary: frozen` only. Level 0 is the extruded mesh, and each refinement also halves the step along z.

### Angles of thin cells

A layer cell is thin in the wall-normal direction and much longer along z. The order in which a prism is cut then decides the angles of its tetrahedra. The writer cuts the prisms so that each wall-normal column stays together. A layered cylinder with a first height of 0.002 had these largest dihedral angles:

| Step along z / first height | 5 | 25 | 50 | 125 |
|---|---|---|---|---|
| Largest dihedral angle | 113 | 135 | 137 | 138 |

A cut in the order of the vertex numbers gave 178.7 degrees at the ratio 50. The smallest dihedral angle of such a mesh is below 1 degree, because the cells are thin.

## Mesh hierarchies

`hierarchy` makes nested meshes for geometric multigrid. You give the coarsest mesh and the number of levels. The writer refines the mesh again and again. It does not build transfer operators. It writes the relation between two levels as two integer arrays.

```yaml
mesh_type: tetra
box_length: [1.0, 1.0, 1.0]
mesh_options:
  mesh_size: 0.5
  mesh_size_obstacle: 0.1
obstacles:
  - shape: sphere
    center: [0.5, 0.5, 0.5]
    radius: 0.2
hierarchy:
  levels: 3              # required, the coarsest level included
  boundary: frozen       # or projected
  max_cells: 100000000   # limit on the finest level (default)
```

- Level 0 is the coarsest mesh. It is the same mesh as without `hierarchy`.
- A triangle gives 4 triangles. A tetrahedron gives 8 tetrahedra (Bey's method).
- The files are `<stem>_L0.h5`, `<stem>_L1.h5` and so on.
- The XDMF file of level 0 holds the writer source. The other levels point to level 0.
- The writer stops before it refines when the finest level would have more than `max_cells` cells. The limit can be up to 2^31 − 1.
- The writer logs a memory estimate. It stops when the estimate is above the machine memory, and warns above half of it.

### Relation between two levels

Each level file has the group `/hierarchy` with `level`, `n_levels`, `refinement`, `boundary` and `children_per_cell`. A level above 0 also has two datasets:

| Dataset | Shape | Meaning |
|---|---|---|
| `fine_vertex_parents` | (n_vertices, 2) | The two ends of the coarse edge of a midpoint. A coarse vertex holds its own number twice. |
| `cell_parent` | (n_cells) | The coarse cell of each cell |

The order is fixed. With nV coarse vertices and c children for each cell (4 in 2-D, 8 in 3-D):

- The fine vertices 1 to nV are the coarse vertices, in the same order.
- The midpoint of coarse edge e is fine vertex nV + e.
- The children of coarse cell k are the rows c(k − 1) + 1 to ck.

`load_hierarchy(yamlPath)` reads all levels, coarsest first. This example interpolates a nodal field to the next level:

```julia
using Writer
import Writer: load_hierarchy
program = writer_file("gallery/hier_triangle_circle.yaml")
run(`julia --project=. $program`)
levels = load_hierarchy("gallery/hier_triangle_circle.yaml")
coarse, fine = levels[1], levels[2]
vp = fine.hierarchy.vertexParents       # (nFine, 2), 1-based coarse vertices
uC = coarse.pts[:, 1]                    # a coarse nodal field
uF = zeros(size(fine.pts, 1))
for v in 1:size(uF, 1)
    uF[v] = 0.5 * (uC[vp[v, 1]] + uC[vp[v, 2]])
end
cp = fine.hierarchy.cellParent           # (nFineCells,), 1-based coarse cells
```

### Curved boundaries: `frozen` and `projected`

**`frozen`** (default). New boundary vertices are edge midpoints. A round body keeps the polygon or polyhedron of level 0. The meshes are exactly nested. The log shows the share of the obstacle volume that the mesh captures. The writer warns when the share is below 95 %.

**`projected`.** Each new level moves midpoints near a circle, sphere, cylinder or ellipsoid onto the true shape. A layer top follows its wall. The move falls to zero away from the body. A `box`, a polygon and the box sides do not move.

The captured share of a test circle of radius 0.3, with 222 cells at level 0:

| Level | `frozen` | `projected` |
|---|---|---|
| 0 | 94.03 % | 94.03 % |
| 1 | 94.03 % | 98.49 % |
| 2 | 94.03 % | 99.62 % |
| 3 | 94.03 % | 99.90 % |

Notes on `projected`:

- The meshes are no longer geometrically nested. The parent arrays and the numbering stay the same.
- A cell at the wall can turn inside out. In 3-D, the writer then halves the move of its midpoints, up to 8 times. In 2-D, it does not.
- The writer stops with an error when a cell is still inside out. Use a smaller `mesh_size_obstacle`, or `frozen`.
- A 3-D sphere without layers can have level 0 vertices inside the sphere. Those vertices do not move, so the share does not reach 100 %.

### Layers in a hierarchy

One refinement halves the height of each layer. Level k has 2^k times the layers of level 0. The growth and the thickness do not change.

`hierarchy: first_height_at` sets the level that has the `first_height` of the config:

| Value | Meaning |
|---|---|
| `finest` (default) | The finest level has `first_height`. Level 0 uses 2^(levels − 1) times this value. |
| `coarsest` | Level 0 has `first_height`. |

`layers` and `thickness` refer to level 0. In a refined level, `cell_layer` is the layer number of the level 0 ancestor. A record group has `first_height` of its level and `first_height_given` of the config.

### Quality of the fine levels

The writer does not flip or smooth a fine level, because this would break the nesting. The quality of level 0 therefore sets the limit.

- **2-D.** Every level has the angles of level 0.
- **3-D.** The writer picks the best diagonal for each refined tetrahedron. In tests, the smallest dihedral angle was 45 degrees on every `kuhn` level and 12.87 degrees on every level of a `tetra` box.
- The radius-edge ratio grew at level 1 and then stayed constant in the tests.
- A sliver of level 0 stays on every level.

### Multigrid behavior

A V(2,2)-cycle with a Gauss-Seidel smoother solved a Poisson problem on test hierarchies of up to 5 levels. The measured convergence factors were:

| Meshes | Factor |
|---|---|
| `triangle` | 0.08 to 0.18 |
| `gridsplit` | 0.08 to 0.34 |
| `kuhn` | 0.06 to 0.22 |
| `tetra` with a step (`max_dihedral: 150`) | 0.13 to 0.27 |
| `tetra` with round or box bodies (`max_dihedral: 150`) | 0.34 to 0.60 |
| Meshes with boundary layers | 0.30 to 0.73 |

Layer cells have a high aspect ratio, which slows a point smoother. Such meshes can need a line smoother or semi-coarsening.

### Choose the coarsest mesh

- A direct solver must be able to handle the coarsest mesh.
- The coarsest mesh must resolve the obstacles. Use at least 12 segments on a circle.
- Each level has about half the edge length of the level before.
- A stretched grid refines at the midpoints. The result differs from a stretched grid with doubled `n_divisions`.

Measured cost, one run each:

| Hierarchy of 4 levels | Cells of the finest level | Time | Memory |
|---|---|---|---|
| `kuhn` | 1 572 864 | 18 s | 1.2 GB |
| `tetra` with a sphere | 3 611 136 | 35 s | 2.6 GB |

The peak memory is about 1 KB for each tetrahedron. The default limit of 10^8 cells was not measured.

## Mesh quality

The writer computes and logs these quality attributes:

| Mesh | Attributes |
|---|---|
| 2-D | `min_angle_deg`, `max_angle_deg` |
| 3-D | `min_dihedral_deg`, `max_dihedral_deg`, `max_radius_edge_ratio` (0.612 for a regular tetrahedron) |

A mesh with boundary layers also has:

- `outer_*`: the same figures for the cells outside the layers
- `layer_max_aspect_ratio` and `layer_max_growth`
- `layer_min_volume_ratio`: the smallest volume ratio of two neighbor cells in a column
- `layer_max_column_ratio`: the longest column divided by the layer thickness

### Sliver removal (`tetra`)

After the Delaunay refinement, the writer flips faces and edges around poor cells. A flip moves no vertex and does not change the boundary. The smoothing sweeps run after the flips.

- `min_dihedral` (default 10) and `max_dihedral` (default off) set the goals. The goal for the smallest angle has priority.
- A goal is not a guarantee. A `[warn]` line shows that cells stay outside it.
- On 10 test meshes, the cells below 10 degrees fell from 210 to 4.

`max_dihedral: 150` is a reasonable value. It is not the default, because it changes meshes for only a small multigrid gain. On 10 test meshes:

| Result | Default | `max_dihedral: 150` |
|---|---|---|
| Meshes with no cell above 160 degrees | 0 of 10 | 9 of 10 |
| Largest angle | 161.2 to 169.2 degrees | 144.9 to 162.4 degrees |
| Smallest angle | 7.4 to 12.0 degrees | 8.2 to 21.1 degrees |
| Number of cells | reference | 1 to 3 % fewer |

## Generated programs, derivatives and GPU code

For `dir/config.yaml`, `writer_file` writes the folder `dir/config-writer-gen/`. You can delete this folder at any time.

| File | Content | Written |
|---|---|---|
| `config.jl` | The mesh program, with the config inside it | Always |
| `root_<type>_<measure>.jl` | The root kernel of the derivative and the kernels that it calls | Always |
| `config_adjoint.jl` or `config_tangent.jl` | The derivative, as STADE output | Always |
| `config_kernels.jl` | The kernels of the program | With `gpu_backend` |
| `config_kernels_<backend>.jl` | Their GPU version | With `gpu_backend` |
| `config_<mode>_<backend>.jl` | The GPU version of the derivative | With `gpu_backend` |

The writer calls STADE only when the STADE input changed. The first STADE call of a Julia process takes some seconds.

### The mesh program

The mesh program needs only `HDF5`, `LinearAlgebra` and `Random`. It does not need `Writer`, `YAML` or `STADE`. It takes one optional argument: the output path without extension.

The mesh does not depend on the Julia version or the machine. A test of 13 configs on Julia 1.10.11 and 1.11.9 gave the same sums of points, cells and volumes.

### Derivatives

Each config gets the derivative of one root kernel. It maps the mesh parameters to the signed measure of each cell, with fixed connectivity.

| Mesh type | Root kernel | Active inputs |
|---|---|---|
| `gridsplit` | `root_gridsplit_areas` | `lx`, `ly`, `ratioX`, `ratioY` |
| `equilateral` | `root_equilateral_areas` | `lx`, `ly` |
| `kuhn` | `root_kuhn_volumes` | `lx`, `ly`, `lz`, `ratioX`, `ratioY`, `ratioZ` |
| `triangle` | `root_triangle_areas` | `scale` (one factor for each axis) |
| `tetra` | `root_tetra_volumes` | `scale` (one factor for each axis) |

- The adjoint file has `root_..._b` and `initstacks_root_..._b`. The tangent file has `root_..._d`.
- The derivative files have no `push!` or `pop!`. The init function makes the stacks as arrays, so the GPU version runs on the device.
- The derivative is not defined at exact ties of a minimum or maximum.
- With `extrude`, the root kernel is `root_tetra_volumes`.
- For `triangle` and `tetra`, the root kernel scales the points of a finished mesh. It does not differentiate the Delaunay process.

### GPU code

With `gpu_backend`, the mesh program copies each array to the device, runs the kernel and copies the array back.

> **Note:** No GPU package is a dependency of `Writer`. The header of a STADE file can add the backend package to your active project with `Pkg.add`.

Test status:

- The `cuda` and `jacc` versions ran on an NVIDIA A30 with Julia 1.11.
- The `amdgpu` and `metal` versions have no hardware test.
- Most A30 runs, and the timings below, used a STADE version older than 0.10.1.
- The files of a GPU run equal those of a CPU run, except float differences of at most 1.1e-13 (relative).

Best time of one adjoint call on the A30, and the speed-up over the CPU:

| Root | Cells | CUDA | × CPU | JACC | × CPU |
|---|---|---|---|---|---|
| `kuhn` | 1 296 000 | 0.0031 s | 35 | 0.0038 s | 28 |
| `kuhn` | 4 374 000 | 0.0083 s | 43 | 0.0090 s | 40 |
| `gridsplit` | 2 000 000 | 0.0023 s | 23 | 0.0024 s | 21 |
| `triangle` | 2 000 000 | 0.0027 s | 23 | 0.0051 s | 12 |
| `tetra` | 4 374 000 | 0.0068 s | 23 | 0.0094 s | 16 |

Limits:

- The GPU helps the derivative and repeated evaluations. It does not make the mesh build faster. A whole run took 0.92 to 1.25 times the CPU time.
- `triangle` and `tetra` call small kernels many times. Their GPU programs are slower because of the array copies.
- Metal has no `Float64`, and the programs use `Float64`.
- The first call of a GPU mesh program took 9 to 28 s on the A30, because of compilation.

## Notes for old meshes

Make these meshes again with the current writer:

| Writer version | Problem |
|---|---|
| Before 0.0.93 | A step with layers on only one step wall, or with two thicknesses, could give a broken mesh. |
| Before 0.0.95 | Layers on a `polygon` body on a wall could cut off a corner of the body. |
| Before 0.0.100 | The writer did not check for all faults in [Mesh checks](#mesh-checks). |

## License

CeCILL-B. See [`LICENSE`](LICENSE).
