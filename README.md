# unstructured-mesh-writer
A writer of 2D Triangular and 3D Tetrahedral unstructured meshes

The package `Writer` (`src/Writer.jl`) is written in Julia. It uses no mesher library, because the Delaunay refinement is built in.
`Writer` is a code generator. For a config file it writes a standalone mesh program, a STADE derivative file and, on request, GPU versions of both (see "Generated programs" below).

This branch (`main`) holds the package, the gallery, the meshes and `render.py`. The tests (`test_writer.jl`) and the tools, the measurements and the notes (`tools/`) are in the branch `claude`. The text below names them where it uses them.

```julia
using Writer
writer_file("config.yaml")     # one config
writer_file("configs_dir/")    # every .yaml file that lies directly in the folder
```

The call writes the folder `config-writer-gen/` next to the YAML file. Run the mesh program with `julia --project=. config-writer-gen/config.jl`. The program writes `config.h5` and `config.xdmf` next to the YAML file.
The mesh types are `gridsplit`, `equilateral` (2-D), `kuhn` (3-D), `triangle` and `tetra` (Delaunay, with obstacles).
The header of `src/Writer.jl` lists the config keys. The 2-D `diagonal` names are `backslash` (default), `slash` and `alternate`.
Three optional keys control the generated files: `diff_mode` (`adjoint` or `tangent`), `gpu_backend` (`cuda`, `amdgpu`, `metal` or `jacc`) and `hdf5_deflate` (0 to 9). The key `stretching_ratio` takes positive numbers only. The key `stretching_first_height` sets the width of the first cell at a wall (see "Wall grading and boundary layers"). The key `boundary_layers` puts layers of thin cells next to walls of `triangle` and `tetra` meshes (see the same section).

## Generated programs, derivative files and GPU code (`Writer`)

For the file `dir/config.yaml`, `writer_file` writes the folder `dir/config-writer-gen/`. Git ignores every folder `*-writer-gen/`. You can delete the folder at any time. The next call makes it again.

| File | Content | Written |
|---|---|---|
| `config.jl` | The mesh program. It holds the Delaunay and mesh code that the mesh type needs, and the config as a literal. | Always |
| `root_<type>_<measure>.jl` | Stage 1 of the derivative: the root kernel and the kernels that it calls. STADE needs the name of the root kernel as the file name. | Always |
| `config_adjoint.jl` or `config_tangent.jl` | Stage 2 of the derivative: the STADE output. | Always |
| `config_kernels.jl` | Stage 1 of the GPU kernels: the kernels that the program uses. | With `gpu_backend` |
| `config_kernels_<backend>.jl` | Stage 2 of the GPU kernels: the STADE output. | With `gpu_backend` |
| `config_<mode>_<backend>.jl` | The GPU port of the derivative file. | With `gpu_backend` |

STADE runs only when its input has changed. Each stage-1 file starts with a stamp line that holds the STADE version and the backend or mode. If stage 1 is the same as in the folder and stage 2 exists, `writer_file` does not call STADE. The first STADE call of a Julia process takes some seconds because of compilation. A call on a folder makes all configs in one process.
The program is always made again. `writer_file` writes it only when its text changes.

### The mesh program

The program needs only `HDF5`, `LinearAlgebra` and `Random`. It does not need `Writer`, `YAML` or `STADE`. The values in the output files are identical to the values that the earlier `writer.jl` wrote, bit by bit. The exception is a mesh with `stretching_ratio` other than 1, where the breakpoints differ by 1.3e-15 at most (closed form of `stretch_positions_kernel`, which lets STADE see independent loops). The stored bytes can differ from the earlier files, because of the key `hdf5_deflate`. The program takes an optional argument: the path of the output files without extension. The meshes do not depend on the Julia version or on the machine. The program gave the same sums of points, cells and volumes on Julia 1.10.11 (the sandbox) and on Julia 1.11.9 (an A30 node) for 13 configs. Before v0.0.55 a 3-D sphere used the random stream of `MersenneTwister`, which differs between these two versions, and the node made another mesh (50 072 vertices instead of 49 200). The sphere now uses a fixed generator (SplitMix64) that the program holds.

### Derivative files

Each config gets a derivative file of one root kernel. The root kernel maps the parameters of the mesh to the signed measure of each cell. The connectivity of the mesh is fixed.

| Mesh type | Root kernel | Active inputs |
|---|---|---|
| `gridsplit` | `root_gridsplit_areas` | `lx`, `ly`, `ratioX`, `ratioY` |
| `equilateral` | `root_equilateral_areas` | `lx`, `ly` |
| `kuhn` | `root_kuhn_volumes` | `lx`, `ly`, `lz`, `ratioX`, `ratioY`, `ratioZ` |
| `triangle` | `root_triangle_areas` | `scale` (one factor for each axis) |
| `tetra` | `root_tetra_volumes` | `scale` (one factor for each axis) |

The key `diff_mode` selects the mode: `adjoint` (the default) or `tangent`. The adjoint file holds `root_..._b` and `initstacks_root_..._b(nx, ...)`. The tangent file holds `root_..._d`. `writer_file` always calls STADE with `keep_push_pop = false`. The derivative files therefore have no `push!` and no `pop!`: the init function takes the sizes of the problem and makes the stacks as arrays. This is what lets the GPU port run on the device. A kernel that STADE cannot size in this way must take its loop bounds as arguments (see `stretch_positions_kernel`). The equilateral root takes the absolute value of the areas, and does not turn the cells, for the same reason. The section "Derivative files" of `test_writer.jl` (branch `claude`) shows the call sequence and checks both modes against central differences and the dot-product identity.
Limits: the derivative follows the minimum and the maximum in the kernels, so it is not defined at exact ties. For `triangle` and `tetra`, the root kernel scales the points of a mesh that was made before. It does not differentiate the Delaunay process.

### GPU code

The key `gpu_backend` selects a GPU backend: `cuda`, `amdgpu`, `metal` or `jacc`. Without the key, `writer_file` makes no GPU code. With the key, `writer_file` calls the matching STADE function (`stade_cuda_file`, `stade_amdgpu_file`, `stade_metal_file` or `stade_jacc_file`) in three places:

1. The kernels of the program give `config_kernels_<backend>.jl`.
2. The mesh program holds this text with no change, between the lines `# ---- GPU block: start` and `# ---- GPU block: end`. Each call of a kernel in the other functions of the program goes through `_dev_call(name_<backend>, args...)`. `_dev_call` copies each array to the device, calls the port, and copies each array back.
3. The derivative file gives `config_<mode>_<backend>.jl`.

No GPU package is a dependency of `Writer`. The header of the STADE text can add the package of the backend to the active project (`Pkg.add` when the project has no entry). `writer_file` keeps this header as STADE writes it.
Status: the `cuda` and `jacc` ports ran on an NVIDIA A30 (Julia 1.11). The runs up to T35 used an older STADE. STADE 0.10.1 makes other GPU kernel text for the solver ports (for example `__stade_wa_xor`). The tests of the generated text pass with 0.10.1, and the flow case of T35 ran again on the A30 with it (T36 in `solvers/results.md`, branch `claude`): the GPU and the CPU agree to 1.3e-11 with equal iteration counts. The tests check the generated text and run the GPU program with a mock device on the CPU. The files of a GPU run equal the files of the CPU run, except that the float fields differ by 1.1e-13 at most (relative). The `amdgpu` and `metal` ports have no hardware test.
The measure kernels and `stretch_positions_kernel` write each result as one expression of array reads, with no float temporaries. STADE then makes parallel kernels (one thread for each cell) and not a serial kernel with `threads = 1`. The derivative of the CUDA adjoint for a `kuhn` mesh of 1 296 000 cells fell from 2.10 s to 0.0031 s. The table gives the best call of the derivative on the A30, and the CPU time divided by the GPU time. Details are in `tools/gpu_adjoint_timings.md` (branch `claude`).

| Root | Cells | CUDA adjoint | x CPU | JACC adjoint | x CPU |
|---|---|---|---|---|---|
| `kuhn` | 1 296 000 | 0.0031 s | 35 | 0.0038 s | 28 |
| `kuhn` | 4 374 000 | 0.0083 s | 43 | 0.0090 s | 40 |
| `gridsplit` | 2 000 000 | 0.0023 s | 23 | 0.0024 s | 21 |
| `triangle` | 2 000 000 | 0.0027 s | 23 | 0.0051 s | 12 |
| `tetra` | 4 374 000 | 0.0068 s | 23 | 0.0094 s | 16 |

Limits:

- The mesh program does not run faster on a GPU. The whole run is 0.92 to 1.25 times the CPU time, because the mesh kernels are 0.6 to 3 % of the run. The compressed HDF5 write (key `hdf5_deflate`) and the tables of the mesh (edges, vertex-to-cell, normals, quality) hold the rest. The GPU build of the mesh is slower than the CPU build, because `_dev_call` copies the arrays at each call. The GPU port pays off for the derivative and for repeated evaluations.
- `triangle` and `tetra` call small kernels many times (about 850 and 30 000 calls for small meshes). With a copy of all arrays at each call, these programs are slower on a GPU.
- Metal has no `Float64`. The programs use `Float64`.
- The first call of a mesh program with a GPU port takes 9 to 28 s on the A30, because of compilation.

`tools/kernel_audit.md` lists the functions that could become kernels. `tools/README.md` describes the tools. Both files are in the branch `claude`.

## HDF5 schema

The key `hdf5_deflate` sets the compression of every dataset: an integer from 0 to 9, with 2 as the default. Level 0 writes no compression. A level above 0 uses the shuffle filter, then deflate. The values in the file do not depend on the level. Measured on 750 000 kuhn cells: the earlier setting (deflate 4 with no shuffle) took 2.1 s and made a file of 21.3 MiB. The default (shuffle and deflate 2) takes 1.4 s and makes 3.6 MiB. Level 0 takes 0.8 s and makes 174 MiB. Level 9 is not useful: it takes 30 times longer than level 4. The edge tables use a bucket sort by the lower vertex of each edge, which is 3 to 5 times faster than the earlier global sort and gives the same tables. See `tools/hdf5_compression.md` (branch `claude`).

All matrices are row-major, with the shape (N, k) that XDMF, `h5py` and ParaView expect.
Connectivity is 0-based. In Julia, load a dataset with `_read_ds` to get the array back as `(N, k)`.

| Dataset | Shape | Content |
|---|---|---|
| `points` | (nVertices, 3) | Vertex coordinates (z is 0 in 2-D). |
| `cell_to_vertex` | (nCells, 3 or 4) | Vertices of each cell, positively oriented in 2-D. |
| `cell_to_edge` | (nCells, 3 or 6) | Edges of each cell. |
| `vertex_to_vertex` | (nEdges, 2) | Edge end vertices, smaller first. |
| `vertex_to_cell/offsets`, `.../indices` | (nVertices+1), (nIndices) | Cells around each vertex, in CSR form. |
| `cell_vol`, `vertex_vol` | (nCells), (nVertices) | Cell and dual vertex measures. |
| `cell_vertex_normal` | (nCells, dim+1, 3) | Per cell and local vertex, the area vector of the face opposite that vertex. Not summed onto global vertices. |
| `boundary/point_markers` | (nVertices) | Box side or obstacle marker, 0 inside. |
| `boundary/edge_markers` | (nEdges) | The same for edges; 2-D only. |
| `boundary/face_vertices` | (nBoundaryFaces, 3) | 3-D only. The vertices of each boundary face. They go around the face so that its normal points out of the domain. |
| `boundary/face_cell` | (nBoundaryFaces) | 3-D only. The cell that holds each boundary face. |
| `boundary/face_markers` | (nBoundaryFaces) | 3-D only. The marker of each boundary face (see "Markers"). |
| `layers/wall_distance`, `layers/wall_distance_cell` | (nVertices), (nCells) | Only with `stretching_first_height` or `boundary_layers`. The distance of each vertex and of each cell centroid to the nearest wall. |
| `layers/cell_layer` | (nCells) | Only with `boundary_layers`. The layer number of each cell. It is 0 for the cells of the outer mesh and k for the cells of the layer k from the wall (1 is the first layer). |
| `layers/record_<i>` | group | Only with `boundary_layers`. One group for each record, counted from 0. Its attributes are `walls`, `first_height`, `growth`, `growth_given`, `n_layers`, `thickness` and, if the record has it, `top_size`. |
| `periodicity/*_pairs`, `all_pairs` | (nPairs, 2) | Periodic vertex pairs; only for periodic axes. |
| `periodicity/*_edge_pairs`, `all_edge_pairs` | (nPairs, 2) | Periodic edge pairs: rows of `vertex_to_vertex`. |
| `periodicity/*_face_pairs` | (nPairs, 2) | 3-D only. Periodic face pairs: rows of `boundary/face_vertices`. |
| `periodicity/*_cell_pairs` | (nPairs, 2) | Periodic cell pairs: the cells that touch across a periodic side. Row r belongs to row r of `*_face_pairs` (3-D) or `*_edge_pairs` (2-D). |

Attributes: `schema_version` (1: row-major matrices, 0-based connectivity; it increases when a layout or a meaning changes), `mesh_type` (`triangle` for every 2-D mesh, `tetra` for every 3-D mesh), `dimension`,
`box_length`, `n_vertices`, `n_cells`, `n_edges` and, in 3-D, `n_boundary_faces`.

### Markers

A marker is a whole number that names the part of the boundary where a vertex, an edge or a face lies. 0 means the inside of the domain. The writer says nothing about the boundary condition of a marker: the solver maps each number to a condition.

| Part | 2-D | 3-D |
|---|---|---|
| Box sides | 1 bottom (y = 0), 2 right (x = Lx), 3 top (y = Ly), 4 left (x = 0) | 1 xmin, 2 xmax, 3 ymin, 4 ymax, 5 zmin, 6 zmax |
| Step floor and step face | 5 and 6 | 7 and 8 |
| Obstacle number i, counted from 0 | 10 + i | 100 + i |

Vertex markers (`boundary/point_markers`) and, in 2-D, edge markers (`boundary/edge_markers`) are written for every mesh. In 3-D the boundary faces have their own table: `face_vertices`, `face_cell` and `face_markers`. The faces are in the order of their cells, and inside one cell in the order of the local face.
A face has the marker of the part of the boundary that holds all three of its vertices. A vertex has only one marker, so at a shared vertex (a corner or an edge between two parts) the lowest number wins. A face has no such conflict: it lies on one part. The faces of a box side have the same marker as the vertices inside that side.
A periodic side keeps the marker of its box side. Read the attributes `periodic_x`, `periodic_y` and `periodic_z` of the group `periodicity` before you treat the markers 1 to 6 as walls.
Every boundary edge (2-D) and boundary face (3-D) has a marker, on periodic sides too. An edge or a face with no marker means that the mesh has a gap or a fault. The run then stops with an error that gives the number of them and the place of one, and it does not write that mesh. Versions before 0.0.98 wrote a 3-D mesh with a `[warn]` line, and they did not check the 2-D edges. The run also stops if an edge (2-D) or a face (3-D) belongs to more than two cells, because cells then overlap or the mesh is badly connected there (from 0.0.99). The run stops too if the two cells of an edge or a face lie on the same side of it. The two cells then overlap, or one of them is flat (from 0.0.100).

### Periodic sides

A periodic axis does not wrap the mesh. The low side and the high side keep their own vertices, and the two sides have the same pattern of edges and faces. The group `periodicity` holds the images of one side on the other, for each periodic axis `x`, `y` or `z`. Every number is 0-based.

- `<axis>_pairs`: the vertex pairs (low side, high side).
- `<axis>_edge_pairs`: the edge pairs (low side, high side). The numbers are rows of `vertex_to_vertex`. An edge lies on a side when both of its vertices lie on it. The vertices of its image are the partners of its vertices.
- `<axis>_face_pairs` (3-D): the pairs of boundary faces (low side, high side). The numbers are rows of `boundary/face_vertices`. The two outward normals are opposite.
- `<axis>_cell_pairs`: the cells that touch each other across the periodic side (cell of the low side, cell of the high side). Row r of this list belongs to row r of `<axis>_face_pairs` in 3-D, or of `<axis>_edge_pairs` in 2-D, and holds the cell of each face or edge. A boundary face or edge is in exactly one cell, so the pairing is unambiguous. A cell can appear in several rows, for example a cell at the corner of a mesh that is periodic along two axes (one row for each axis).
- `all_pairs` and `all_edge_pairs`: every pair inside a group of vertices (or edges) that map onto each other over one or more axes. A corner of a mesh that is periodic along x and y gives a group of 4 vertices and 6 pairs. A 3-D mesh that is periodic along all axes has 8 vertices at a corner.

The writer finds the pairs from the coordinates and logs a `[warn]` line when a vertex, an edge or a face has no image. A mesh that comes from `Writer` has none. In 2-D the edge pairs are the pairs of boundary faces. The dataset of a pair list is absent when it has no rows. Cells that touch over two axes at an edge or a vertex (a diagonal neighbor) are not listed. Neighbors inside the mesh are not stored as a list: in 2-D, two cells that hold the same row of `cell_to_edge` are neighbors.
`vertex_vol` holds the total of a group at every member of it.

Quality attributes (floats, angles in degrees; `Writer` computes them and logs them):

| Mesh | Attributes |
|---|---|
| 2-D | `min_angle_deg`, `max_angle_deg`: the smallest and the largest interior angle of the triangles |
| 3-D | `min_dihedral_deg`, `max_dihedral_deg`: the smallest and the largest dihedral angle of the tetrahedra; `max_radius_edge_ratio`: the largest ratio of circumradius to shortest edge (0.612 for a regular tetrahedron) |

A mesh with `boundary_layers` also has the attributes `outer_*` (the figures of the table above for the cells that are not in a layer), `layer_max_aspect_ratio`, `layer_max_growth` (the largest growth of the records), `layer_min_volume_ratio` (the smallest ratio of the volumes of two cells that are neighbors in a column) and `layer_max_column_ratio` (the longest column divided by the thickness of its layers; 1 for straight columns and the square root of 2 at a mitre corner). The plain attributes keep their names and cover all cells.

A mesh with a backward-facing step also has the group `domain`. It has the attributes `kind` (`backward_facing_step`), `step_length` and `step_height`. A mesh without a step has no such group.
Adding attributes or groups does not change `schema_version`.

### Sliver removal in `Writer` (`tetra` only)

After the Delaunay refinement, `Writer` flips faces and edges around the cells whose smallest dihedral angle is below the goal.
A flip changes the connectivity of 2 or 3 cells and moves no vertex. The boundary, the markers and the periodic pairs do not change.
The key `mesh_options: min_dihedral` sets the goal in degrees. The default is 10.0. The value 0 turns the flips off.
The goal is not a guarantee. The log lists, for each pass, the flips done and the candidates rejected, and the number of cells below the goal before and after. A `[warn]` line appears when cells stay below the goal.
A flip is kept only when the new cells fill the same space with a positive volume, the smallest dihedral angle rises by at least 1 degree,
and the radius-edge ratio stays within the larger of the old ratio and `radius_edge_bound`. The smoothing sweeps run after the flips.
In the 10 reference `tetra` meshes the number of cells below 10 degrees fell from 210 to 4.

The key `mesh_options: max_dihedral` sets a goal for the largest dihedral angle, in degrees. The value must be 0 (off, the default) or in [90, 180). The flip pass uses the goal in the same way as `min_dihedral`.
A cell is a candidate when it is below the first goal or above the second goal. The goal for the smallest angle has priority: a flip may not make a cell below it worse to gain on a large angle. Among the other cells, a flip must raise the smaller of the two margins of the cells it replaces by at least 1 degree.
The smoothing sweeps do not make the largest angle worse. The log gives the number of cells above the goal before and after the flips, and a `[warn]` line when cells stay above it.
The value 150 is a reasonable choice, but it is not the default. Without the goal, the 10 reference `tetra` meshes have 1 to 10 cells above 160 degrees and a largest angle of 161 to 169 degrees. With the goal 150:

| Result | Without `max_dihedral` | With `max_dihedral: 150` |
|---|---|---|
| Meshes with no cell above 160 degrees | 0 of 10 | 9 of 10 |
| Largest angle | 161.2 to 169.2 degrees | 144.9 to 162.4 degrees |
| Smallest angle | 7.4 to 12.0 degrees | 8.2 to 21.1 degrees |
| Number of cells | reference | 1 to 3 percent fewer |

The goal helps the multigrid solver only a little. For 4 `tetra` hierarchies of 3 levels (a sphere at 2 mesh sizes, a sphere and a box periodic in `y` and `z` at 2 mesh sizes), the V(2,2) factor for 3 levels fell by 0.00 to 0.04 with the goal 150 and by 0.04 to 0.07 with the goal 140. In every case the angles were as good as without the goal or better. This is why the default stays 0: a default must not change the meshes of existing configs for a small gain.
The mesh `tet_per_ftt` (periodic in `y` and `z`) keeps 2 cells above 160 degrees. A second flip pass after the smoothing sweeps flips at most 2 cells per mesh at the goal 150. The writer does not run this pass.

## Loading a mesh into kernels (`Writer`)

`load_mesh(path)` reads a `.h5` file of either writer and returns a `NamedTuple` with the layout that the kernels expect.
Matrices have the shape `(N, k)`. Every vertex, cell and edge number is 1-based. The file keeps them 0-based.

```julia
import Writer: load_mesh, signed_measure_3d_kernel
m = load_mesh("tet_box.h5")
m.pts      # (N, 3) Float64
m.cells    # (nCells, 4) Int, 1-based
m.c2e      # (nCells, 6) Int, 1-based
meas = zeros(size(m.cells, 1))
signed_measure_3d_kernel(m.cells, m.pts, size(m.cells, 1), meas)
```

The other fields are `edges`, `cellVol`, `cvn`, `vertexVol`, `v2cOff` and `v2cIdx`, `ptMk`, `edgeMk` (2-D only), `faceVerts`, `faceCell` and `faceMk` (3-D only, else `nothing`), `layers` (`nothing`, or the record of the group `layers`), `periodic`, `perPairs`, `allPairs`, `perEdgePairs`, `allEdgePairs`, `perFacePairs`, `perCellPairs`, `obstacles`, `step` (the NamedTuple `(length, height)`, or `nothing`), `quality`, `dim`, `meshType`, `boxLength` and `schemaVersion`.
The cells of vertex `v` are `v2cIdx[v2cOff[v]:v2cOff[v+1]-1]`. The function stops with an error when `schema_version` is not 1. A file of an older writer has no face table and no edge or face pairs, and `load_mesh` gives `nothing` and empty dictionaries for them.

## Wall grading and boundary layers (`Writer`)

This section describes the grading of the grid types toward walls and the layers of thin cells on `triangle` meshes.

### First-height grading on grids

The key `stretching_first_height` (`gridsplit` and `kuhn`) gives the width of the first cell at the end of an axis. It has one number for each axis. The value 0 turns it off on that axis.

```yaml
mesh_type: gridsplit
box_length: [4.0, 2.0]
n_divisions: [8, 40]
periodic: [true, false]
stretching_first_height: [0.0, 0.02]   # the first cell next to each wall is 0.02 high
stretching_symmetric: [false, true]    # both ends of y are walls
```

A positive value grades toward the low end of the axis. A negative value grades toward the high end. With `stretching_symmetric` the value holds at both ends and `n_divisions` must be even. The writer solves for the ratio of consecutive cell widths by bisection. It uses the ratio as `stretching_ratio`, so the kernel `stretch_positions_kernel` and the derivative files do not change. An axis must not have both `stretching_first_height` and a `stretching_ratio` other than 1. The first cell must be smaller than the uniform width, because the cells grow away from the wall. A step is not possible with this key yet.

The writer logs the ratio and the range of the widths. The HDF5 file gets the group `layers`. Its attributes are `kind` (`grid_first_height`), `first_height`, `stretching_ratio`, `stretching_symmetric` (one entry for each axis) and `wall_markers` (the box side markers of the graded ends). Its datasets are `wall_distance` (each vertex) and `wall_distance_cell` (each cell centroid). The distance is the distance to the nearest graded end. The group exists only when the key is present, so the other files do not change.

The derivative of the mesh with respect to the first height is not a separate input. The independent variable of the derivative file stays the ratio. The ratio is a function of the first height, the length and the number of cells. Use the chain rule outside the derivative file.

### Boundary layers on `triangle` and `tetra` meshes

The key `boundary_layers` is a list of records. Each record gives a group of walls and the layer stack at them. The writer builds `triangle` and `tetra` meshes with layers. It does not accept the key for the grid types or for `equilateral`. It works together with `hierarchy` (see below). The 3-D marker numbers are the box sides 1 to 6, the step floor 7, the step face 8, and the obstacles 100, 101, …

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
| `walls` | List of marker numbers: the box sides 1 to 4, the step markers 5 and 6, and the obstacle markers 10, 11, … (see "Markers"). A side with `periodic: true` is not a wall. With a step, the inlet side 4 cannot have layers. With a step, the step floor and the step face are in the same record, or neither has layers. A wall is in one record only. |
| `first_height` | Height of the first layer at the wall. Required. |
| `growth` | Ratio of the heights of two layers. 1 or more. Required. The value 1 gives layers of equal height. |
| `layers` or `thickness` | Give exactly one. With `layers` the thickness is `first_height` times the geometric sum. With `thickness` the writer takes the nearest whole number of layers that fits, and it solves the growth again so that the layers fill the thickness. The log shows the growth that the writer used. It can be larger than the growth you gave. |
| `top_size` | Optional. The size of the outer mesh next to the layer top of a body or a step. The smallest value among such records replaces `mesh_size_obstacle`. The box sides use `mesh_size`. |

The writer meshes a reduced domain with the Delaunay mesher. The wall sides move inward and the bodies grow outward by the thickness. For each vertex on the layer top the writer finds the closest point of the wall. The segment between them is a column. The writer puts the layer points on the column and cuts each quadrilateral into 2 triangles. The cut depends on the vertex numbers only, so that cells of neighbor columns always match. The wall vertices lie on the exact geometry: on the circle, on the sides of the rectangle and on the box sides. The markers are made again on the final mesh from the true geometry.

At a convex corner of a plane wall, for example a rectangle or the meeting of 2 box sides, the columns form a mitre. The corner column has the length of the square root of 2 times the thickness, and the layers form a fan around the corner. In 3-D this holds at the edges of a box, of the step and of a box obstacle. A corner of 3 walls has a column of the square root of 3 times the thickness. The thickness of the 2 records must be the same where 2 walls meet at a vertex. A corner where one of the walls is a circle is an error.

In 3-D each triangle of the layer top is the base of a prism. The writer cuts each prism into 3 tetrahedra. The cut depends on the column numbers only, so neighbor prisms always match. The column number is the same for the 2 images of a vertex on opposite periodic sides. Therefore the faces of the 2 periodic sides still match, and the file has the face pairs and the cell pairs as before. A prism with 2 columns that start in the same corner point gives a tetrahedron with a repeated vertex. The writer drops it. Columns that start in the same corner point get consecutive numbers, so the cut of a prism keeps the faces that its neighbors need.

At a convex edge, a top face can have its 3 columns start on the edge, in 3 different points. The base of the prism is then a segment, and the first layer has a tetrahedron with no volume. When one of the 3 points lies between the other two, the writer drops this tetrahedron. It then cuts every cell around the long edge at that point, so that the mesh has no hanging vertex. The same repair applies when a middle point lies on an edge of a prism that does not have its 3 points on one line.
Such a prism has a valid cut only when its lowest column is one of the right ones. The writer tests the 3 choices for every prism where the 3 columns are not parallel. It then puts the groups of columns in an order that gives each of these prisms a valid cut. It keeps the order of the class numbers wherever that order is valid, so a mesh without such prisms does not change. The line `prisms need a special order` in the log gives the count.
When the order of the numbers still gives a prism that overlaps, or a layer cell with no volume, the writer looks for another order. Each pair of columns then has its own direction. The direction sets the diagonal of the side that two prisms share. A prism needs 3 directions that make an order and not a cycle, and that give a valid cut. The writer tests the 6 orders of each prism, writes the rules as clauses, and solves them. The pairs of the bad prisms are free at first. The writer frees the pairs of the neighbors when no solution exists. The first layer and the other layers have their own directions, because only the first layer has a base on a line. A mesh that the order of the numbers cuts well does not change. The line `cut some prisms badly` in the log gives the count of the faces that changed.
The writer stops with an error when this search finds no solution. A prism then overlaps, or a layer cell has no volume that it cannot repair. Both cases arise when top faces lie inside the fan strip of a convex edge. The strip has the width of the layer thickness. A thinner stack (a smaller first height, a smaller growth or fewer layers) or a finer surface mesh at the edge can remove them. The error message gives the position of the first cell. In a scan of 24 step configurations (mesh size 0.1 to 0.4, obstacle size 0.06 and 0.2, 2 to 5 layers), the version 0.0.59 stopped in 17 and the version 0.0.60 in 8. This version builds all 24, with the exact volume and a boundary of the exact area. In a set of 16 step variants, the version 0.0.59 stopped in 6, and the later versions stop in none.

On a sphere, the mesher puts some vertices on the flat facets of its polyhedron. These vertices lie inside the sphere. Their columns end on the true sphere and are shorter than the thickness, so the first layer there is thinner than `first_height`. The columns on plane walls have exactly the thickness, except at corners. `layer_max_column_ratio` is the longest column divided by the thickness. `layer_min_volume_ratio` shows the effect of short columns on the cells.

The group `layers` of the file has `kind` = `boundary_layers`. See the schema table for its content. `wall_distance` is the distance to the nearest wall of any record. `load_mesh` returns the same data in the field `layers`.

The folder `gallery/` holds 4 layer configs (`layers_*`). Each has a YAML file and an image. The first 3 are 2-D. The `layers_tetra_sphere` image is the cut of the 3-D mesh with the plane z = 0.5. The images come from `render.py` with ParaView. The thin lines show the layers, so the line width is 2 pixels for `layers_channel` and `layers_cylinder`. It is 1 pixel for `layers_step` and `layers_tetra_sphere`. The 3-D image uses the option `--clip-z`.

```bash
pvbatch --force-offscreen-rendering render.py gallery/layers_channel.xdmf 1600 1000 --line-width=2
pvbatch --force-offscreen-rendering render.py gallery/layers_tetra_sphere.xdmf 1600 1000 --clip-z --line-width=1
```

| | |
|---|---|
| ![layers_channel](gallery/layers_channel.png)<br><b>layers_channel</b>: periodic channel, walls 1 and 3 | ![layers_cylinder](gallery/layers_cylinder.png)<br><b>layers_cylinder</b>: the walls and a circle, 2 records |
| ![layers_step](gallery/layers_step.png)<br><b>layers_step</b>: step with a circle, mitre at the step corner | ![layers_tetra_sphere](gallery/layers_tetra_sphere.png)<br><b>layers_tetra_sphere</b>: cut at z = 0.5 |

### Boundary layers with a hierarchy

A config can have both `boundary_layers` and `hierarchy`. The writer builds the layer mesh as level 0 and refines it again and again (see "Mesh hierarchies"). One red refinement halves the height of each layer. The first height of level k is therefore the first height of level 0 divided by 2^k, and the number of layers of level k is 2^k times the number of level 0. The growth and the thickness do not change.

The key `hierarchy: first_height_at` says which level holds the `first_height` of the config.

| Value | Meaning |
|---|---|
| `finest` (default) | `first_height` is the value at the finest level. Level 0 uses 2^(levels - 1) times that value. This keeps the wall units of the finest level, which is the level that the solver uses. |
| `coarsest` | `first_height` is the value at level 0. The finest level has a smaller value. |

The key needs `boundary_layers`. `layers` and `thickness` refer to level 0. The log shows the first height and the number of layers of every level. Each level file has the group `layers`. In the record groups, `first_height` is the value of that level and `first_height_given` is the value of the config. In a refined level, `cell_layer` is the layer number of the level 0 ancestor of each cell, because the children of a prism do not follow the new sublayers. The wall distance goes to the true shape. A refined level keeps the polygon (polyhedron) of level 0 (`boundary: frozen`), so the vertices of a circle or a sphere lie a little inside it.

The aspect ratio of the layer cells does not change over the levels. A multigrid solver with a point smoother converges more slowly when the aspect ratio is high. `tools/hierarchy_multigrid_check.jl` (branch `claude`) has 4 layer hierarchies. A V(2,2)-cycle with a Gauss-Seidel smoother gave the factors 0.30 to 0.66 at first heights of 0.005 to 0.06. A first height of 0.02 on the coarsest level of a box of 4 x 2 with `mesh_size` 0.5 gave 0.73 with 3 levels. The factor of 0.7 or more counts as a failure in that script. A solver for such meshes needs a line smoother or a semi-coarsening.

## Mesh hierarchies (`Writer`)

A config with the key `hierarchy` makes a list of nested meshes for geometric multigrid. You give the coarsest mesh and the number of levels. The writer refines the coarsest mesh again and again.
The writer does not build transfer operators. It writes each level as a normal mesh file and the relation between two levels as two integer arrays. Your kernels can be finite element, vertex-centered finite volume or cell-centered. They build their own operators from the arrays.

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
  levels: 3          # required: the number of levels, coarsest included
  boundary: frozen   # the only value for now
  max_cells: 100000000 # limit on the cells of the finest level (default)
```

- **Levels.** Level 0 is the coarsest mesh. It is the mesh that the other keys describe, and it is the same mesh as without `hierarchy`. Level k comes from k refinements.
- **Refinement.** A triangle gives 4 triangles. A tetrahedron gives 8 tetrahedra (the method of Bey). Every mesh type works, also the stretched and the `alternate` grids.
- **Files.** The files are `<stem>_L0.h5`, `<stem>_L1.h5` and so on, each with an XDMF file. A config without `hierarchy` writes `<stem>.h5`.
- **Provenance.** Level 0 holds the writer source in its XDMF file. The other levels hold the YAML text, the log and a pointer to level 0.
- **Size.** Each level has 4 (2-D) or 8 (3-D) times the cells of the level before. The writer stops with an error, before it refines, when the finest level would have more than `max_cells` cells (default 10^8, at most 2^31 - 1). It also logs an estimate of the peak memory. It stops when the estimate is above the memory of the machine, and it warns when the estimate is above half of it. See `tools/large_meshes.md` (branch `claude`) for the measurements.

### The relation between two levels

Every level file has the group `/hierarchy` with the attributes `level`, `n_levels`, `refinement` (`red`), `boundary` and `children_per_cell`.
A file of level 1 or higher also has two 0-based datasets:

| Dataset | Shape | Meaning |
|---|---|---|
| `fine_vertex_parents` | (n_vertices, 2) | A vertex of the coarse mesh holds its own number twice. A midpoint holds the two ends of its coarse edge. |
| `cell_parent` | (n_cells) | The coarse cell of each cell. |

The order is fixed:
- The fine vertices 1 to nV are the coarse vertices, in the same order.
- The midpoint of coarse edge e is fine vertex nV + e. The coarse edge array gives the order.
- The children of coarse cell k are the rows c (k - 1) + 1 to c k. The number c is 4 in 2-D and 8 in 3-D.

`load_mesh` returns the field `hierarchy` (`nothing` for a plain mesh). `load_hierarchy(yamlPath)` reads all levels, coarsest first.
The next example is not a feature of the writer. It shows how a kernel can read the arrays. It interpolates a nodal field to the next finer level and ran as written:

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

### Boundary of curved obstacles

The key `boundary` has two values. The default is `frozen`.

**`frozen`.** The new boundary vertices are edge midpoints. An obstacle keeps the polygon (2-D) or polyhedron (3-D) of level 0 on every level.
The hierarchy is exactly nested. The volume is the same on every level. The writer needs no code for each obstacle shape, so new shapes will work.
The consequence is that the finest level does not follow a circle or a sphere better than level 0. The log shows the share of the obstacle volume that the mesh captures:

```
obstacle volume captured by the mesh: 96.62 percent of 0.0335103
```

A circle with 12 segments captures 95.5 percent, and a regular 8-gon captures 90.0 percent. The writer writes `[warn] hierarchy:` at level 0 when the share is below 95 percent. This threshold is my choice. A box or a rectangle is captured completely.

**`projected`.** Level 0 is the same as with `frozen`. A level after level 0 moves the midpoint of each refined edge near a circle or a sphere. The new radius is the mean of the radii of the two ends of the edge. The direction from the center stays. A boundary edge between two points on the shape gives a point on the shape. A layer top, which is a circle or sphere of larger radius, follows in the same way. A weight keeps the move at full size up to the layer thickness. It then falls to zero over a distance of one radius. The other midpoints stay where they were. A box, a rectangle and the box sides do not move. A cylinder and an ellipsoid in 3-D follow the rules in "Projected boundary of a cylinder and an ellipsoid (3-D)" below.
The error of the captured share falls by about 4 at each 2-D level. The test case below has a circle of radius 0.3 and 222 cells at level 0.

| Level | `frozen` | `projected` |
|---|---|---|
| 0 | 94.03 % | 94.03 % |
| 1 | 94.03 % | 98.49 % |
| 2 | 94.03 % | 99.62 % |
| 3 | 94.03 % | 99.90 % |

#### Projected boundary of a cylinder and an ellipsoid (3-D)

A cylinder and an ellipsoid move with `boundary: projected` too. The rules are these.
- **Ellipsoid.** A midpoint outside the ellipsoid goes along the normal of its nearest point on the surface. It gets the mean of the distances of the two ends. A wall vertex has the distance 0, so the midpoint of a boundary edge lies on the ellipsoid. A midpoint inside the ellipsoid goes along the ray from the center to the mean ellipsoidal radius of the ends. The nearest point comes from the same kernel as the layers (`closest_point_ellipsoid_kernel`).
- **Cylinder.** A midpoint beside the side goes along the radius from the axis. It gets the radius plus the mean of the distances of the two ends. The vertices of a flat facet that the mesher put inside the cylinder count as on it, so the midpoints do not keep that gap. An edge of a rim goes to the circle. The caps are flat and stay. Above a cap only the midpoints outside the radius move. A ramp switches the move off near the axis.
- **Weight.** The weight is the same as for the circle and the sphere. It is 1 up to the thickness of the layers and falls to 0 over the width of the body. So the layers on a cylinder and an ellipsoid move with the wall.
- **Rim on a face.** The midpoint of an edge of the rim of a body on a face goes to the circle or the ellipse, along the ray from the center of the rim.
- **Pull back.** A sliver cell at the wall can turn inside out when its midpoints move by more than its thickness. The writer halves the move of the midpoints of every flipped cell. It repeats this up to 8 times. The vertices of the coarse mesh never move. Such a midpoint keeps a part of the gap to the wall. The writer stops with the error above when a cell is still flipped after 8 rounds. The 2-D hierarchy has no pull back.
- **Measured.** The test case has a cylinder (radius 0.4, length 0.8) and an ellipsoid (radii 0.5, 0.4, 0.3) in a box of 4 by 3 by 2. With layers all wall vertices of the ellipsoid lie on it within 1e-15 on every level, against 1.2e-2 with `frozen`. The new vertices of the cylinder side lie within 1e-4 of it, against 5e-3 with `frozen`. The volume error of the fluid falls on every level, and the last level has less than half of the error of `frozen`. A cylinder that stands on a face of the box works as well.

The hierarchy is no longer geometrically nested. A fine cell next to the obstacle is not inside its parent. The parent arrays and the numbering do not change, so a transfer operator on the vertices and cells works as before. The volume of the boundary cells changes by a few percent at level 1 and by less at the finer levels.
The writer compares the sign of every fine cell with the sign of the straight child. It stops with an error when a fine cell turns inside out. The cause is a mesh size on the obstacle that is too coarse for the radius. The cure is a smaller `mesh_size_obstacle`, or `frozen`.
A 3-D sphere without boundary layers keeps the vertices of level 0 that the mesher put inside the sphere. The share rises from 87.3 to 91.0 percent in the test case with 3 levels, but it does not reach 100 percent. A sphere with boundary layers has all wall vertices on the sphere at level 0. The share is 96.6, 99.1 and 99.8 percent at the 3 levels.

### Quality on the fine levels

No flip and no smoothing run on a fine level, because either one would break the nesting. The quality of level 0 therefore sets the bound.
- **2-D.** The 4 children of a triangle are similar to the parent. Every level has the angles of level 0.
- **3-D.** The 4 corner children are similar to the parent. The 4 children in the middle depend on the diagonal of the octahedron. The writer tests the 3 diagonals for each cell. It keeps the one whose worst interior child has the best mean-ratio shape (a max-min rule, after Liu and Joe, *Math. Comp.* 65, 1996). A poor rule can degrade the shape without limit.
- **Measured here** (one run for each case, with the script `tools/hierarchy_quality.jl` of the branch `claude`):

| Mesh | Smallest dihedral angle, max-min rule | With one fixed diagonal |
|---|---|---|
| `kuhn`, all 5 diagonal modes, 4 levels | 45.0 degrees on every level | 15.8 to 18.4 degrees at level 3 |
| `tetra` box, 4 levels | 12.87 degrees on every level | 3.0 to 5.1 degrees at level 3 |
| `tetra` with a sphere, 3 levels | 10.9 degrees on every level | 5.4 to 6.7 degrees at level 2 |
| `tetra` with a sphere and a box, 3 levels | 10.1, 10.1, 9.52 degrees | 4.9 to 6.2 degrees at level 2 |

- **Radius-edge ratio.** It grows at level 1 (for example from 1.12 to 2.44 on the `tetra` box) and then stays constant in these runs. The option `radius_edge_bound` applies to level 0 only.
- **Slivers.** A sliver of level 0 stays on every level. The flip pass (`min_dihedral`) runs on level 0, before the refinement.

### Check a hierarchy with a multigrid solver

The script `tools/hierarchy_multigrid_check.jl` (branch `claude`) reads the level files with `load_hierarchy`, like a solver does, and uses only the stored arrays. It makes five checks:

1. The prolongation matrix `P` copies every linear function from level `k` to level `k+1`. The script builds `P` from `fine_vertex_parents`: each fine vertex gets the weight 0.5 from each of its two parents.
2. On a periodic mesh, a periodic function of level `k` is still periodic after `P`. The two images of a fine vertex get the same value. The script takes the periodic images from `all_pairs` and makes them one unknown.
3. The Galerkin product `P' * A_fine * P` equals the stiffness matrix `A_coarse` of the Laplace operator that the script assembles on the coarse mesh. This is true only when the coarse space lies inside the fine space, so one number tests the nesting, the vertex order and the cell order.
4. A fine vertex on the boundary has no free coarse vertex as parent, so the zero values on the boundary nest.
5. A V(2,2)-cycle with Gauss-Seidel smoothing and a direct solve on level 0 solves a Poisson problem with zero values on the obstacles, on the step and on the box sides without periodicity. A mesh that is periodic in every direction and has no obstacle gets a lumped mass term, because the Laplace matrix alone is singular.

Measured here (`julia --project=. tools/hierarchy_multigrid_check.jl` in a checkout of `claude`): on all 14 test hierarchies (2-D and 3-D, with and without periodic directions, with and without a step) the errors of checks 1 and 3 are between 1e-16 and 6e-15 on all levels, the jump between periodic images is 0, and no fine boundary vertex has a free coarse parent.
The convergence factor of the V-cycle, for a hierarchy with level 0 and 1 to 4 finer levels:

| Hierarchy | Factor, 1 finer level | 2 | 3 | 4 |
|---|---|---|---|---|
| `triangle` with a circle | 0.08 | 0.11 | 0.12 | 0.15 |
| `triangle` with a circle and a rectangle, periodic in x and y | 0.10 | 0.15 | 0.18 | |
| `gridsplit` stretched (1.3 and 1.5) | 0.13 | 0.25 | 0.29 | 0.34 |
| `gridsplit`, periodic in x | 0.08 | 0.10 | 0.11 | 0.12 |
| `kuhn` box | 0.06 | 0.16 | 0.21 | |
| `kuhn` box, periodic in x and z | 0.10 | 0.13 | 0.17 | |
| `kuhn` box, periodic in all directions | 0.10 | 0.13 | 0.18 | |
| `gridsplit` with a step | 0.10 | 0.14 | 0.16 | |
| `kuhn` with a step, periodic in z | 0.16 | 0.22 | | |
| `triangle` with a step and a circle | 0.08 | 0.12 | 0.15 | |
| `tetra` with a step (`max_dihedral: 150`) | 0.13 | 0.24 | | |
| `tetra` with a step, periodic in z (`max_dihedral: 150`) | 0.16 | 0.27 | | |
| `tetra` with a sphere (`max_dihedral: 150`) | 0.34 | 0.44 | 0.54 | |
| `tetra` with a sphere and a box, periodic in y and z (`max_dihedral: 150`) | 0.44 | 0.60 | | |

The factor grows a little with the number of levels, and it grows most on the `tetra` meshes. The cause is the smoother and the quality of the coarse mesh, not the hierarchy: checks 1 to 4 show that the nesting and the periodicity are exact.
A stronger smoother or a better coarse mesh lowers the factor. A hierarchy with a wrong vertex order gives a failure in check 1 and check 3. The script ends with a code 1 when a check fails or when a factor is 0.7 or more. The test suite runs the script on 10 of the hierarchies.

### Choosing the coarsest mesh

- **Size.** A direct solver should be able to handle the coarsest mesh. COMSOL uses this rule. PETSc GAMG gives 1000 equations as an example limit. The best number depends on your solver.
- **Geometry.** The coarsest mesh must resolve the obstacles. Use at least 12 segments on a circle. With `frozen`, the finest level has the same boundary as level 0.
- **Factor.** Each level has about half the edge length of the level before.
- **Examples.** A `gridsplit` mesh of 8 x 8 divisions (128 triangles) with 5 levels ends at 128 x 128 divisions. A `kuhn` mesh of 4 x 4 x 4 divisions (384 tetrahedra) with 5 levels ends at 64 x 64 x 64 divisions (1,572,864 tetrahedra).
- **Stretched grids.** The new vertices are exact midpoints. The result is not the stretched grid with doubled `n_divisions`.

### Cost

One run each, on this machine. A `kuhn` hierarchy of 4 levels with 1,572,864 cells at the finest level took 18 s and 1.2 GB of memory in total. A `tetra` hierarchy of 4 levels with a sphere (7,053 cells at level 0, 3,611,136 at the finest level) took 35 s and 2.6 GB.
These two runs set the first default `max_cells: 2000000` for a machine of a few GB. The measurements in `tools/large_meshes.md` (branch `claude`, about 1 KB of peak memory for each tetrahedron) and the memory estimate of the writer replaced it with 10^8 cells. A machine with 800 GB has room for it. The measurement at 10^8 cells is still to do on that machine.

### Gallery of hierarchies

The folder `gallery/` holds 4 hierarchy configs (`hier_*`) and one image for each level.

| Level 0 | Level 1 | Level 2 |
|---|---|---|
| ![hier_triangle_circle_L0](gallery/hier_triangle_circle_L0.png)<br><b>hier_triangle_circle, level 0</b> | ![hier_triangle_circle_L1](gallery/hier_triangle_circle_L1.png)<br><b>level 1</b> | ![hier_triangle_circle_L2](gallery/hier_triangle_circle_L2.png)<br><b>level 2</b> |
| ![hier_kuhn_L0](gallery/hier_kuhn_L0.png)<br><b>hier_kuhn, level 0</b> | ![hier_kuhn_L1](gallery/hier_kuhn_L1.png)<br><b>level 1</b> | ![hier_kuhn_L2](gallery/hier_kuhn_L2.png)<br><b>level 2</b> |
| ![hier_tetra_sphere_L0](gallery/hier_tetra_sphere_L0.png)<br><b>hier_tetra_sphere, level 0</b> | ![hier_tetra_sphere_L1](gallery/hier_tetra_sphere_L1.png)<br><b>level 1</b> | ![hier_tetra_sphere_L2](gallery/hier_tetra_sphere_L2.png)<br><b>level 2</b> |
| ![hier_gridsplit_stretched_L0](gallery/hier_gridsplit_stretched_L0.png)<br><b>hier_gridsplit_stretched, level 0</b> | ![hier_gridsplit_stretched_L1](gallery/hier_gridsplit_stretched_L1.png)<br><b>level 1</b> | ![hier_gridsplit_stretched_L2](gallery/hier_gridsplit_stretched_L2.png)<br><b>level 2</b> |

`hier_gridsplit_stretched` has 4 levels. Its level 3 image is `hier_gridsplit_stretched_L3.png`.

## Backward-facing step (`Writer`)

The key `step` removes a block from the lower-left corner of the box. The rest is the domain of a backward-facing step. The flow goes along +x. The inlet is the side x = 0 above the step. The outlet is the side x = Lx.

```yaml
mesh_type: triangle
box_length: [6.0, 2.0]
step:
  length: 1.3    # xs, the step block is [0, xs] x [0, h]
  height: 0.9    # h
mesh_options:
  mesh_size: 0.3
  mesh_size_obstacle: 0.1   # also the target size on the step walls
```

### Rules

- The mesh types `gridsplit`, `kuhn`, `triangle` and `tetra` accept the key. `equilateral` gives an error, because its rows are offset.
- The values must satisfy 0 < `length` < the first entry of `box_length` and 0 < `height` < the second entry.
- A step needs `periodic` false along x and y, because the inlet and the outlet have different heights. In 3-D, z can be periodic. The block spans the full width along z.
- `gridsplit` and `kuhn` need `length` and `height` on grid lines. A value off the grid gives an error that names the value, the axis and the two nearest grid lines. The writer never moves the step. On a stretched grid, use the grid values.
- `triangle` and `tetra` accept any value. `tetra` moves the step corner to a lattice point. The change is smaller than 1e-10 of the box length, and the file keeps the moved value.
- An obstacle that overlaps or touches the step gives an error. A gap below `mesh_size_obstacle` gives a warning. A body can also stand on the step floor or on the step face (see "A body in a box with a step (2-D)" and "A body in a box with a step (3-D)").
- With `boundary_layers`, the step floor and the step face are in the same record, or neither has layers. The two faces meet at the edge of the step, and the layers cannot end there. Before v0.0.93 the writer accepted one face alone, or two records of different thickness, and made a broken mesh with boundary faces without a marker inside the flow. Make such a mesh again.

### Step markers

The general marker table is in the section "HDF5 schema". This table lists every marker of a mesh with a step:

| Boundary part | 2-D | 3-D |
|---|---|---|
| Bottom (y = 0, downstream of the step) | 1 | 3 |
| Outlet (x = Lx) | 2 | 2 |
| Top (y = Ly) | 3 | 4 |
| Inlet (x = 0, above the step) | 4 | 1 |
| z = 0 and z = Lz | | 5 and 6 |
| Step floor (y = h, x <= xs) | 5 | 7 |
| Step face (x = xs, y <= h) | 6 | 8 |
| Obstacle number i, counted from 0 | 10 + i | 100 + i |

The lowest marker wins at a shared vertex. This has three results:

1. The reentrant corner (xs, h) has the floor marker.
2. The vertex (0, h) has the inlet marker, and the vertex (xs, 0) has the bottom marker.
3. In 3-D with periodic z, a floor or face vertex on the plane z = 0 or z = Lz keeps the marker 5 or 6. This is the rule of every periodic mesh. A solver that needs the wall vertices there can test the coordinates with `step.length` and `step.height`.

The group `domain` of the file has the attributes `kind` (`backward_facing_step`), `step_length` and `step_height`. The values are the exact ones that the mesh uses. `load_mesh` returns them in the field `step`.

### Counts of the grid types

A `gridsplit` mesh with `nx` by `ny` divisions and a step of `ix` by `jy` cells has:

- (nx + 1)(ny + 1) - ix jy vertices and 2 (nx ny - ix jy) triangles
- ix edges with the marker 5, jy edges with the marker 6, ny - jy edges with the marker 4

A `kuhn` mesh with `nx`, `ny` and `nz` divisions has (nx + 1)(ny + 1)(nz + 1) - ix jy (nz + 1) vertices and 6 nz (nx ny - ix jy) tetrahedra.

### Hierarchies

A hierarchy works with a step on all four mesh types. The refinement copies the markers. Level 0 equals the mesh without the key `hierarchy`. The table in the section on the multigrid check has the measured V-cycle factors. The factors are between 0.08 and 0.27.

### Quality

- `triangle`: the smallest angle meets `min_angle` (20 degrees by default). The test meshes have 25 to 31 degrees.
- `tetra`: the flips work as in a box. A sweep over 60 random steps, with and without periodic z, gave no failure. With the default `min_dihedral` of 10, 53 of the 60 meshes keep the smallest dihedral angle above 10 degrees. The other 7 have 3.5 to 9.9 degrees. Box meshes from the same draws gave 3 meshes below 10 degrees and none below 8. Of the 8 cells below 10 degrees in the step meshes, 5 touch the step walls or lie within one mesh size of the reentrant edge. The largest angle was between 157 and 173 degrees. `max_dihedral: 150` lowers it.

### Gallery of steps

The folder `gallery/` holds 4 step configs (`step_*`), one for each mesh type, with one image each. The `triangle` mesh has a circle downstream of the step.

| | |
|---|---|
| ![step_gridsplit](gallery/step_gridsplit.png)<br><b>step_gridsplit</b> | ![step_triangle](gallery/step_triangle.png)<br><b>step_triangle</b> |
| ![step_kuhn](gallery/step_kuhn.png)<br><b>step_kuhn</b> | ![step_tetra](gallery/step_tetra.png)<br><b>step_tetra</b> |

## Julia environment

`Project.toml` and `Manifest.toml` pin the Julia packages: YAML 0.4.17, HDF5 0.17.4 and STADE 0.10.1, with every package they need. STADE comes from the `main` branch of `https://github.com/cerfacs/STADE.jl`, and `[compat]` allows 0.10.
STADE is not in the General registry. The Manifest holds its source: `https://github.com/cerfacs/STADE.jl`.
The Manifest was made with Julia 1.10.11. Run `julia --project=. -e 'import Pkg; Pkg.instantiate()'` once in this folder. It installs the exact versions.
In a clean Julia folder this took about 3 minutes. It needs a network. Without `--project=.`, Julia uses your global environment instead.

### Bodies with a polygon outline (2-D)

A `triangle` obstacle can have a polygon outline. The writer meshes the outline with straight boundary segments. All three shapes give the marker 10 + i, like a circle.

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
| `polygon` | `points`: at least 3 corners, in any order of rotation. `transform` (optional): `scale`, `rotate` in degrees, `translate`. The writer applies the scale, the rotation and the translation in this order. |
| `naca4` | `code`: 4 digits. `chord`, `center`. `angle_of_attack` (default 0), `trailing_edge` (`sharp` by default). The outline follows the closed form of the thickness with the cosine spacing. The spacing follows the size `mesh_size_obstacle`. |
| `ellipse` | `radii` (2 entries), `center`, `angle` (default 0). The polygon is inscribed in the ellipse. |

The writer checks each outline. The polygon must be simple, with no crossing or touching edges. It must have an area. It must not touch another body. A `polygon` can stand on one side of the box, and an `ellipse` can stand there as a half ellipse (see the next section). A corner closer than 0.25 times `mesh_size_obstacle` to its neighbour gives a `[warn]` line. The writer writes the outline in the group of the obstacle, as the attributes `points_x` and `points_y`. For `naca4` and `ellipse` the attribute `curve_error` gives the largest distance from the polygon to the exact curve, measured at the middle of each edge. It falls by about 4 when `mesh_size_obstacle` is halved.

After it builds the mesh, the writer checks that each corner of a `rectangle`, `polygon`, `naca4` or `ellipse` body is on the boundary of the mesh, with and without layers. The corners of a `naca4` or `ellipse` body are the points of its outline. A missing corner means that the cells cover a part of the body or leave a part of the fluid out. The run then stops with an error that gives the body and the corner. Such an error is a fault of the writer, so report it.

A corner with an interior angle below 60 degrees is a tip. The writer splits the 2 edges at a tip into pieces of the same length, and the mesher refines the tip in rings of power-of-two radius. A tip of a body with equal sides, for example a wedge or a sharp trailing edge, gives a minimum angle near 20 degrees or more. A tip with 2 sides of different length and an angle near 14 degrees stops with the error "refinement does not end". Round such a tip or use a blunt trailing edge.

`boundary_layers` work with these shapes (see "Boundary layers on polygon bodies"). A `polygon` body on a wall takes layers when it has a flat edge on the wall (see "Layers on a body on a wall (2-D)"). An `ellipse` with its center on a wall is a half ellipse, and it takes layers too. A `naca4` body cannot stand on a wall.

### Boundary layers on polygon bodies

A record of `boundary_layers` can name the marker of a `polygon`, `naca4` or `ellipse` body. The record has the same keys as for a circle. The writer meshes a reduced domain. The reduced body is the outline at the distance of the layer thickness T from the polygon. At a convex corner the offset outline has an arc with chords of at most `mesh_size_obstacle` and at most 15 degrees. At a concave corner it has the point where the two offset edges meet. The layers fill the space between the reduced body and the polygon. Each vertex on the reduced body has a column of layers down to its foot, the closest point of the polygon. Columns of the vertices on one arc end in the same corner, so the cells of a fan have no area and the writer removes them.

The writer stops with an error when the offset line crosses itself, for example in a narrow concave corner with a large T. The message gives the body and the thickness. A smaller thickness or a smaller `first_height` solves it. The final markers follow the polygon itself: the edges on the polygon have the marker of the body.

### Bodies on a wall (2-D and 3-D)

A `triangle` body can stand on one side of the box, for example a block, a ramp, a half cylinder or a half ellipse on a floor. A `tetra` body of the shape `box`, `cylinder`, `sphere` or `ellipsoid` can stand on one face of the box (see the end of this section). The writer sees the contact from the shape.

| Shape | Contact |
|---|---|
| `rectangle` | One side of the rectangle lies on a side of the box. |
| `polygon` | One edge lies on a side of the box. The points on the side must be one run of edges. A polygon that touches the side at one point is an error. |
| `circle` | The center lies on a side of the box. The body is a half disk. The radius stays the radius of the circle. |
| `ellipse` | The center lies on a side of the box. The body is the half of the ellipse inside the box. The `angle` can have any value. |

```yaml
obstacles:
  - shape: rectangle
    center: [2.0, 0.4]       # the bottom of the rectangle is on y = 0
    half_extents: [0.5, 0.4]
  - shape: circle
    center: [5.0, 0.0]       # a half disk on the floor
    radius: 0.7
```

The mesh has no cell under the footprint. The boundary of the domain runs along the side, over the body and down to the side again. The edges of the body have the marker 10 + i. The edges of the side have the marker of the side. A vertex on the side and on the body has the lower marker, which is the marker of the side. The group of the obstacle has the attribute `wall`, the number of the side (1 bottom, 2 right, 3 top, 4 left). A body that is not on a wall has no such attribute. The captured area in the log is the area of the half disk for a circle.

A half ellipse is a polygon that is inscribed in the curve, as a free ellipse is. Its 2 ends lie exactly on the side. The number of its edges follows `mesh_size_obstacle`, with at least 8. `curve_error` gives the distance to the curve. A hierarchy keeps the polygon of level 0, also with `boundary: projected`. An ellipse that crosses a side and has its center off that side is an error.

Some rules:

- A body can touch one side only. A body in a corner, a body that joins two sides, and a body that crosses a side are errors.
- The body must stay at least `0.5 * mesh_size_obstacle` from a corner of the box and from another body on the same side.
- The side that carries the body cannot be periodic. The other direction can be periodic, and the bodies on a side keep the periodic pairs of the sides.
- If the body has an obtuse corner on the wall, the domain has an acute corner there. The mesher refines it in rings. A corner of 20 degrees meshes, as the tests show.
- Hierarchies work. With `boundary: projected` the points of a half disk go to the circle, and the points on the side stay on the side.
- `boundary_layers` work with a circle, a rectangle, a polygon or a half ellipse on a wall (see "Layers on a body on a wall"). A step works too (see "A body in a box with a step (2-D)").
- A `naca4` body cannot touch the side, because its outline has no flat edge.

**3-D.** A `box` body stands on a face of the box when one face of the body lies on the face of the box, for example a cube on a floor.

```yaml
mesh_type: tetra
box_length: [4.0, 3.0, 2.0]
obstacles:
  - shape: box
    center: [1.5, 1.5, 0.4]      # the bottom of the cube is on z = 0
    half_extents: [0.4, 0.4, 0.4]
```

The face of the box has a hole at the footprint. The body has its 5 other faces with the marker 100 + i. The writer builds one lattice for the box and puts lines on the faces of every body on a wall. So the footprint needs no special size. The cells of the lattice that lie in the extent of a body have the size `mesh_size_obstacle`, and the other cells have the size `mesh_size`. A vertex on the box face and on the body has the marker of the box face. The face markers in `boundary/face_markers` follow the faces. The group of the obstacle has the attribute `wall`, the number of the box face (1 and 2 for x, 3 and 4 for y, 5 and 6 for z, low then high). The rules of the 2-D case hold: one face only and no periodic face. A step works too (see "A body in a box with a step (3-D)"). The body can have `boundary_layers` (see "Layers on a body on a wall (3-D)"). The shapes `cylinder`, `sphere` and `ellipsoid` can also touch a face, as the next paragraphs say. Hierarchies work.

A `cylinder` stands on a face of the box when one end of the cylinder lies on the face and its axis is normal to the face. The footprint is a disk.

```yaml
obstacles:
  - shape: cylinder
    center: [1.5, 1.0, 0.4]      # the bottom end is on z = 0
    radius: 0.35
    length: 0.8
    axis: z
```

The face of the box has a round hole. The lattice has a square around the footprint. The square is larger than the disk by one cell of size `mesh_size_obstacle`, so the body needs a gap of that size to the other sides of the box and to the other bodies. The writer fills the ring between the square and the rim with triangles. The side and the top of the cylinder have the marker 100 + i. A vertex of the rim has the marker of the face. A cylinder that lies along a face is not a contact and is an error. A sphere can stand on a face: its center lies on the face (for example `center: [1.5, 1.0, 0.0]` with `radius: 0.4`), and the body is a half sphere with a round footprint, handled like the cylinder. The rest of the sphere must stay inside the box. An ellipsoid can also stand on a face (see "A half ellipsoid on a face (3-D)" below). Hierarchies work with `boundary: frozen` and `boundary: projected`. A cylinder on a face can have `boundary_layers` (see "Layers on a cylinder (3-D)").

### Layers on a body on a wall (2-D)

A circle, a rectangle, a polygon or a half ellipse on a side of the box can have layers. The side can have layers too. A `polygon` body with a flat edge on a side can have layers too. The writer cuts the offset outline of the body at the side. Each end of the footprint needs an angle of 90 degrees or more between the side and the body, measured in the fluid. A body that meets the side at a sharper angle gives an error. A `naca4` body has no flat edge, so it cannot stand on a side.

The reduced body keeps its place on the side. A half disk gets the radius r + T. A rectangle grows by T along the side and away from it. The columns of the layers start on the reduced body and end on the true body. The column at the side runs along the side. Its edges are boundary edges with the marker of the side. The body meets the side at a right angle, so the columns meet the side at a right angle. The hierarchy works with `boundary: frozen` and `boundary: projected`.

The side that carries the body can have layers too. The body can be a rectangle, a circle, a polygon or a half ellipse. The layers of the side and of the body must have the same thickness, so one record names the side and the body. A rectangle without layers can stand on a side with layers. A half disk, a half ellipse or a polygon on a side with layers needs layers too, and the writer stops with an error if it has none. The polygon is cut at the reduced side, and the corner column of the layers runs from the corner of the polygon on the side to the mitre vertex. This works for any angle between the side and the body. A very sharp angle gives a long corner column. At the corner of the side and the body the layers form a mitre. The corner column runs from the corner of the reduced domain to the corner of the body. The reduced half disk is a circular cap. It has the radius r + T, and its center lies outside the reduced side at the distance T. The cap meets the reduced side at an obtuse angle. The corner column is a little longer than T, about 1.3 T for a half disk of radius 0.5 and T = 0.3.

A half ellipse is cut at the reduced side like a polygon. Each end of its reduced outline lies at the distance T from the body. The body must be higher than T. A body that is not higher than T gives an error.

When the first edges of a body above a side are shorter than the layers are thick, the columns next to the side keep the corners of the body. Versions before 0.0.95 could cut such a corner off under the layers of a `polygon` body, so the area of the mesh was slightly wrong. Make those meshes again.

### Layers on a body on a wall (3-D)

A box, a half sphere, a half ellipsoid or a cylinder on a face of the box can have layers (for the cylinder see the next section). Name its marker (100, 101, …) in a record of `boundary_layers`, as for a free body. The face that carries the body can have layers for all these bodies (see "A box or a cylinder on a face with layers (3-D)" below). The writer meshes a reduced domain. The reduced box grows by T on all sides, except at the face, where it stays flush. The reduced half sphere has the radius r + T and its center on the face. The layers fill the space between the reduced body and the true body. The columns of the layers end on the true body, so the markers, the volume and the boundary area are exact for a box. The dome of a half sphere has the usual facet error. The face of the box keeps the hole of the footprint, and the footprint does not change with the layers. The vertices of the rim of a half sphere have the marker of the box face.

```yaml
obstacles:
  - shape: box
    center: [1.5, 1.0, 0.3]       # the bottom of the box is on z = 0
    half_extents: [0.4, 0.3, 0.3]
boundary_layers:
  - walls: [100]
    first_height: 0.03
    growth: 1.3
    layers: 3
```

Keep the bodies apart by more than two layer thicknesses plus a few cells of `mesh_size_obstacle`. Two bodies that are closer give cells with a dihedral angle below 1 degree. Hierarchies work with `boundary: frozen` and `boundary: projected`.

A half sphere can need more than one try in some cases. The refinement of a facet of the body can run without end for some radius and size combinations. The writer then stops this try and meshes again with another jitter of the half sphere, up to six times. The log shows a `[warn]` line for each failed try.

#### A half ellipsoid on a face (3-D)

An ellipsoid with its center on a face of the box is a half ellipsoid. Give the three radii as for a free ellipsoid:

```yaml
obstacles:
  - shape: ellipsoid
    center: [1.5, 1.0, 0.0]
    radii: [0.45, 0.35, 0.3]
```

The surface is one half of a scaled icosphere. Every surface triangle needs angles of 45 degrees or more. All shapes with the largest radius at most 1.5 times the smallest radius pass. Some flatter shapes also pass. The writer stops with an error for a shape that is too stretched. A half ellipsoid with three equal radii gets the surface of a half sphere.

Layers work on the body alone or on the body and the face, in one record with one thickness. For a face with layers the reduced body is a cap: its radii are r + T, and its center lies outside the reduced face at the distance T. A junction column ends on the ellipse where the true body meets the face.

A coarse surface with thick layers can fail. With `mesh_size_obstacle` near two thirds of the smallest radius and a total layer thickness of half that radius or more, the writer can stop with "layer prisms overlap" or "the refinement of facet ... does not end". Use a smaller `mesh_size_obstacle`.

On a refined level of a hierarchy with `boundary: projected`, each new vertex on the rim of a round body on a face goes onto the true circle or ellipse. This holds for a half sphere, a half ellipsoid and a cylinder. With `frozen` the rim keeps the polygon of level 0. Without layers, a vertex of level 0 can lie inside the true rim by up to the sag of an edge. Such a vertex stays, because the vertices of level 0 never move.

#### A box or a cylinder on a face with layers (3-D)

A box, a cylinder, a half sphere or a half ellipsoid can stand on a face that has layers. Put the face and the body in one record of `boundary_layers`, for example `walls: [5, 100]`. The face and the body need the same thickness. The writer stops with an error when the body has no layers or when the record of the body has another thickness. With a hierarchy and `first_height_at: finest`, level 0 has a first height of 2^(levels - 1) times the value of the config. Two bodies then need a larger gap, because the grown bodies of level 0 must not overlap. For a half sphere the reduced body is a cap. Its center lies outside the reduced face, at the distance T, and its radius is r + T. The layers of the dome and the layers of the face meet in a junction column. The foot of this column is on the face, on the rim of the half sphere. The vertices of the dome stay exactly on the sphere, and the floor stays exactly on the plane. With `boundary: projected`, the hierarchy keeps the vertices of the dome on the sphere.

The reduced domain has the reduced face at the distance T from the true face. The reduced body stands on the reduced face. A box grows by T along the face and away from it. A cylinder has the radius r + T and is T longer at the free end. The two walls meet at the circle (or the rectangle) where the reduced body touches the reduced face. A vertex on this line is on the layer tops of both walls. Its column goes to the corner of the true body and the true face. This is the mitre of a concave corner, as in 2-D. The column makes 45 degrees with both walls and is the square root of 2 times T long. The columns of the vertices on the face go straight down. The columns of the vertices on the body go straight in. So the prisms of the corner fill the space between the true corner and the reduced corner without a gap.

A vertex that splits a segment of the rim lies inside the circle by the sag of the segment. The writer finds the sag from the largest angle between two vertices that lie exactly on the circle. It counts a vertex that lies inside by no more than that sag as a vertex of the rim. This rule also holds for a cylinder on a face without layers.

The tests give a closed boundary with a marker on every face, positive volumes, vertices of the floor on z = 0 and vertices of the side on the cylinder within 1e-9. The volume of a box on the floor is exact. A cylinder on the floor, on the top and on a side face works, and a box works with layers on all 6 sides. A hierarchy works. With `boundary: projected` the vertices of the side lie on the cylinder on level 1 (within 1e-9), against 5e-3 with `frozen` in the example of 3 layers.


### A body in a box with a step (2-D)

A circle, a rectangle, a polygon or a half ellipse can stand on any wall of a box with a step. The walls are the 4 sides of the box, the step floor (marker 5) and the step face (marker 6). A body sees the contact from its shape, as for a side of the box.

```yaml
mesh_type: triangle
box_length: [6.0, 3.0]
periodic: [false, false]
step:
  length: 2.0
  height: 1.0
obstacles:
  - shape: circle              # a half disk on the step floor
    center: [0.9, 1.0]
    radius: 0.4
  - shape: rectangle           # a block on the step face
    center: [2.2, 0.5]
    half_extents: [0.2, 0.2]
mesh_options:
  mesh_size: 0.3
  mesh_size_obstacle: 0.1
```

The group of the obstacle has the attribute `wall` with the value 5 or 6. A vertex on the step wall and on the body has the marker of the step wall.

Rules:

- A body stays on one wall. A body that reaches past the edge of the step is an error.
- A body needs a gap of at least `0.5 * mesh_size_obstacle` to the edge of the step, to the corners and to the other bodies on the same wall.
- A body that is not on a step wall must not touch or cross the step.
- With layers, put the body and its wall in one record with one thickness. When a step wall is in the record, the other step wall is in it too. A rectangle without layers can stand on a step wall with layers. A circle, a polygon or a half ellipse cannot.
- A hierarchy with `boundary: projected` moves the new vertices of a half disk onto the circle, also on the step walls.

### A body in a box with a step (3-D)

A box, a cylinder, a half sphere or a half ellipsoid can stand on any face of a box with a step. The faces are the 6 sides of the box, the step floor (marker 7) and the step face (marker 8). A body sees the contact from its shape, as for a side of the box.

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

Rules:

- A body stays on one face. A body that reaches past the edge of the step is an error.
- A round body needs a gap of `mesh_size_obstacle` to the edges of its face, as on a side of the box.
- On the front or the back, a body can cross the line of the step face or the line of the step floor. A round body across the one line and another round body across the other line, on the same side, are an error.
- With layers, put the body and its face in one record with one thickness. When a step face is in the record, the other step face is in it too.
- A hierarchy with `boundary: projected` moves the new vertices of the rims onto the true circle or ellipse, also on the step faces.

### Layers on a cylinder (3-D)

A cylinder can have layers, free or standing on a face of the box. Name its marker in a record of `boundary_layers`. The reduced cylinder has the radius r + T. It is T longer at each free end. An end on a face of the box stays on the face, and that face must have no layers. The rim of a cylinder is a convex edge, where the layers of the side and of the caps meet. A mitre with feet on the rim would collapse the prisms at the rim, because the rim is a circle and not a line. So the writer maps the reduced cylinder to the true cylinder. A vertex of a cap goes to the true cap, and a vertex of the side goes to the true side. The map is the identity far from the rim. In a strip of the width T along the rim it is linear, and it takes the rim of the reduced cylinder to the true rim. The columns at the rim lean by up to 45 degrees. Every prism keeps its orientation, so no prism collapses. The layers at the rim are thicker than T by up to the factor of the square root of 2. The faces of the true cylinder have the marker 100 + i, and the rim on a face of the box has the marker of the face.

```yaml
obstacles:
  - shape: cylinder
    center: [1.5, 1.0, 0.3]      # the lower cap is on the floor
    radius: 0.3
    length: 0.6
    axis: z
boundary_layers:
  - walls: [100]
    first_height: 0.03
    growth: 1.3
    layers: 3
```

The volume of the body is the one of the flat facets, as without layers.

### Layers on an ellipsoid (3-D)

An ellipsoid can have layers. For an ellipsoid on a face of the box see "A half ellipsoid on a face (3-D)". Name its marker in a record of `boundary_layers`:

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

The mesher meshes a reduced ellipsoid with the radii r + T, where T is the total thickness of the layers. A column goes from a vertex of the reduced surface to the nearest point of the true ellipsoid (`closest_point_ellipsoid_kernel`, a bisection for each vertex). The vertices of the wall lie exactly on the true ellipsoid.

The offset surface of an ellipsoid is not an ellipsoid. So a column is a little shorter than T away from the ends of the axes. The ratio of the column length to T is 1 at the ends of the three axes. The smallest ratio is 0.97 for the radii 0.5, 0.35, 0.3 with the total thickness 0.074, and 0.955 for the radii 0.6, 0.4, 0.3 with the thickness 0.124. A ratio near 0.9 needs a factor of 3 between the radii. The mesher stops before that (see the limit of 1.7 above). The first height of a column is the first height of the record times that ratio, and the other heights scale in the same way. The field `layers/wall_distance` is the true distance to the wall.

### Cylinders and ellipsoids (3-D)

A `tetra` obstacle can be a cylinder or an ellipsoid. Both get the marker 100 + i, like a sphere.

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

The surface of each body is a set of flat triangles with the vertices on the exact surface. The mesh therefore holds a little less than the exact volume of the body. For a cylinder the side is a band of triangles and each cap is one flat facet. For an ellipsoid the surface is a scaled icosphere. The writer moves its vertices so that the triangles have similar edges.

The obstacle group in the HDF5 file has `half_extents`, the half sizes of the bounding box. A cylinder also has the attributes `axis` (1, 2 or 3), `cylinder_radius` and `half_length`.

Limits:

- The axis of a cylinder is one of the 3 coordinate axes.
- Every surface triangle of an ellipsoid needs angles of 45 degrees or more, or the writer stops with an error. All shapes with the largest radius at most 1.5 times the smallest radius pass. Some flatter shapes also pass. A thinner ellipsoid starts a refinement that does not end. The writer tries a finer surface before it stops. On a very fine mesh it also splits the surface of a coarser level.
- Both bodies must lie inside the box. A cylinder can stand on a face of the box (see "Bodies on a wall (3-D)"). An ellipsoid can stand on a face with its center on the face (see "A half ellipsoid on a face (3-D)"). It cannot touch a face in any other way.
- A cylinder or an ellipsoid can have `boundary_layers` (see "Layers on a cylinder (3-D)" and "Layers on an ellipsoid (3-D)").
- A hierarchy with `boundary: projected` moves the midpoints of circles, spheres, cylinders and ellipsoids. A box and a polygon keep the straight edges of level 0.

### Check of corners and rims (3-D)

After it builds a `tetra` mesh, the writer checks the boundary faces of each `box` and `cylinder`, with and without layers. A face of a box lies on one side of the box. A face of a cylinder lies on an end cap or on the side. The side is a band of flat facets, so a vertex on it can lie inside the radius by the sag of one facet. A face that cuts off a corner, an edge or a rim stops the run with an error that gives the body and the place of one face. Such an error is a fault of the writer, so report it. A `sphere` and an `ellipsoid` have no corner and no rim. A cut of a rim that is shallower than the sag of a facet is not found. A hierarchy is checked on level 0.

## Tests

The branch `main` has no tests. The branch `claude` has them, with the tools. In a checkout of `claude`, `julia --project=. test_writer.jl` runs the unit, config, end-to-end and gallery tests of the package `Writer`.
With `WRITER_REF_DIR=<folder>` it also compares the output with stored reference outputs bit by bit.
Make such a folder with `tools/run_writer_on_configs.sh <folder>` of the branch `claude`. It holds 82 outputs: 51 plain meshes and 31 hierarchy levels. The last full run had 4734 checks and no failure (v0.0.100, 118 parts, 82 outputs compared, on 2 cores in about 99 minutes). See `tools/README.md` (branch `claude`) for the other tools.

The whole suite took 61 to 99 minutes on 2 cores in the full runs of v0.0.98 to v0.0.100. To run it in parallel, split it into parts (in a checkout of `claude`). Each part holds the sections that depend on each other, and the parts run as separate Julia processes:

```
julia tools/split_suite.jl parts
WRITER_REF_DIR=<folder> tools/run_parts.sh parts 8
```

The runner prints the counts of each part and the total `passed: N   failed: M`. The total equals the total of `test_writer.jl`. The split is made again from the test file each time, so a new test needs no change in the tools. The suite makes 118 parts. Two sections are split below the level of a section: "Hierarchy" item by item, and "Bodies on a wall (3-D)" by the statements of its block. The regression runs in 6 slices (`WRITER_REF_SLICE=i/6`). On 2 cores the parts took about 99 minutes together. On a node of the partition `gpu` of the cluster (`cpu_parallel_v100`, 36 cores, job 2140762, v0.0.100) all 118 parts took 790 s (13 minutes) from the start of the first part to the end of the last, with no failure and 82 outputs compared. The longest part is "Bodies on a wall (2-D)" (784 s there). `tools/cluster_suite.py` makes the payload of that job. The cluster run skips 10 checks that need a second Julia with the project of the repo. The random tests count 12 more checks with Julia 1.11 than with Julia 1.10. So the cluster run of v0.0.100 has 4736 checks, and the sandbox run has 4734. One rule is fixed in `tools/split_suite.jl`: the section "Generator" reads files of the section "End-to-end tests", so both are in one part. A part that fails for another missing file shows a link of this kind, and the list `FORCED` in the tool takes it.
The comparison is bit by bit, except for the float fields of the configs with `stretching_ratio`. These use a relative tolerance of 1e-13.

### Test solvers (branch `claude`)

The folder `solvers/` holds two small solvers that read the files of the writer like a user would. It exists only on the branch `claude`.
The kernels follow the house style of STADE, so a CUDA port comes from `solvers/make_ports.jl`.

- A diffusion solver (vertex-centered P1, Chebyshev multigrid on the writer hierarchy as a conjugate gradient preconditioner).
- A laminar flow solver (pressure correction, SUPG). `solvers/flow_design.md` describes it.

`julia --project=. solvers/test_solvers.jl` runs 174 checks (T01 to T09 and T17). `julia --project=. solvers/test_flow.jl` runs 47 checks (T11 to T16).
The cluster runs T13, T14, T16, T18, T19 and T20. T16 is a smoke run of a 3-D channel with layers and a Smagorinsky model (`solvers/cases/flow_channel3d.yaml`). `solvers/results.md` lists the measured numbers. It also records the writer defects that the solvers found (finding 9, fixed in v0.0.58 to v0.0.62) and the cylinder benchmark: when the time march runs to a change of 1e-8 or less, c_D and c_L converge into the published ranges (finding 12). `solvers/spike.md` and `solvers/flow_design.md` hold the design notes.

## Gallery

The folder `gallery/` holds one YAML config and one image for each mesh example. The images come from `render.py`, which reads the files that `Writer` writes.
The names show the group: `step_*` are backward-facing steps, `hier_*` are hierarchies with one image for each level, and the other names are plain meshes.
Git tracks the YAML files and the images. Git ignores the `.h5` and `.xdmf` files and the `*-writer-gen/` folders. To make them again:

```bash
julia --project=. -e 'using Writer; for p in writer_file("gallery/"); run(`$(Base.julia_cmd()) --project=. $p`); end'
pvbatch --force-offscreen-rendering render.py gallery/
```

The command above draws every mesh with the default options. The `layers_*` images need the options in the section on boundary layers.

`render.py` has two options. `--clip-z` cuts a 3-D mesh at the middle plane z and keeps the lower half. `--line-width=W` sets the edge line width in pixels. The default is 3.

The images need ParaView (`pvbatch`). The last check ran every gallery config with the current `Writer`. The cells are the same as in the stored files. The points are the same, except for 6e-17 at most in the stretched grids, so the images are still correct.

### Triangle

| | |
|---|---|
| ![triangle_plain](gallery/triangle_plain.png)<br><b><span style="font-size: 1.1em;">triangle_plain</span></b> | ![triangle_circle](gallery/triangle_circle.png)<br><b><span style="font-size: 1.1em;">triangle_circle</span></b> |
| ![triangle_rectangle](gallery/triangle_rectangle.png)<br><b><span style="font-size: 1.1em;">triangle_rectangle</span></b> |  |

### Tetra

| | |
|---|---|
| ![tetra_plain](gallery/tetra_plain.png)<br><b><span style="font-size: 1.1em;">tetra_plain</span></b> |  |

### Equilateral

| | |
|---|---|
| ![equilateral_plain](gallery/equilateral_plain.png)<br><b><span style="font-size: 1.1em;">equilateral_plain</span></b> |  |

### Gridsplit

| | |
|---|---|
| ![gridsplit_backslash](gallery/gridsplit_backslash.png)<br><b><span style="font-size: 1.1em;">gridsplit_backslash</span></b> | ![gridsplit_slash](gallery/gridsplit_slash.png)<br><b><span style="font-size: 1.1em;">gridsplit_slash</span></b> |
| ![gridsplit_alternate](gallery/gridsplit_alternate.png)<br><b><span style="font-size: 1.1em;">gridsplit_alternate</span></b> | ![gridsplit_stretched_onesided](gallery/gridsplit_stretched_onesided.png)<br><b><span style="font-size: 1.1em;">gridsplit_stretched_onesided</span></b> |
| ![gridsplit_stretched_symmetric](gallery/gridsplit_stretched_symmetric.png)<br><b><span style="font-size: 1.1em;">gridsplit_stretched_symmetric</span></b> |  |

### Kuhn

| | |
|---|---|
| ![kuhn_main](gallery/kuhn_main.png)<br><b><span style="font-size: 1.1em;">kuhn_main</span></b> | ![kuhn_flip_x](gallery/kuhn_flip_x.png)<br><b><span style="font-size: 1.1em;">kuhn_flip_x</span></b> |
| ![kuhn_flip_y](gallery/kuhn_flip_y.png)<br><b><span style="font-size: 1.1em;">kuhn_flip_y</span></b> | ![kuhn_flip_z](gallery/kuhn_flip_z.png)<br><b><span style="font-size: 1.1em;">kuhn_flip_z</span></b> |
| ![kuhn_alternate_layers](gallery/kuhn_alternate_layers.png)<br><b><span style="font-size: 1.1em;">kuhn_alternate_layers</span></b> | ![kuhn_stretched_onesided](gallery/kuhn_stretched_onesided.png)<br><b><span style="font-size: 1.1em;">kuhn_stretched_onesided</span></b> |
| ![kuhn_stretched_symmetric](gallery/kuhn_stretched_symmetric.png)<br><b><span style="font-size: 1.1em;">kuhn_stretched_symmetric</span></b> |  |
