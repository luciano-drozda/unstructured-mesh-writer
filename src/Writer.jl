#=
Build a mesh of a box, in 2-D or in 3-D. This file holds five mesh
types. It needs no other file of this project, and it does not use the
Gmsh package. It replaces the three files writer.jl (the old version),
writer_delaunay.jl, and writer_delaunay_3d.jl. The file writer_gmsh.jl
stays separate. The YAML schema, the HDF5 layout, and the XDMF layout
match the layouts of writer_gmsh.jl.

Usage:
    julia --project=. -e 'using Writer; writer_file("config.yaml")'
    julia --project=. -e 'using Writer; writer_file("configs_dir/")'

The key mesh_type selects the method. The default is gridsplit.

    mesh_type    Dim  Method
    gridsplit    2    Grid of rectangles. Each rectangle has 2 triangles.
    equilateral  2    Offset-row lattice of near-equilateral triangles.
    kuhn         3    Grid of boxes. Each box has 6 tetrahedra.
    triangle     2    Delaunay refinement (Ruppert), with obstacles.
    tetra        3    Delaunay refinement (Shewchuk), with obstacles.

Keys in the YAML file:

    Key                 Structured types        triangle and tetra
    box_length          Required. dim entries.  Required. dim entries.
    periodic            Optional. dim entries.  Optional. dim entries.
                        Default: all false.     Default: all false.
    n_divisions         Required. dim entries.  Error.
    diagonal            gridsplit and kuhn.     Error.
                        Default: backslash (gridsplit), main (kuhn).
    stretching_ratio    gridsplit and kuhn.     Error.
    stretching_symmetric  gridsplit and kuhn.   Error.
    stretching_first_height  gridsplit and kuhn. Error.
    boundary_layers     Error.                  Optional.
    obstacles           Error if not empty.     Optional.
    size_boxes          Error.                  Optional.
    mesh_options        Error.                  Required.
    step                Optional. Not for       Optional.
                        equilateral.
    hierarchy           Optional.               Optional.
    extrude             Optional. 2-D types.    Optional. triangle only.
    diff_mode           Optional: adjoint or    Optional: adjoint or
                        tangent. Default:       tangent. Default:
                        adjoint.                adjoint.
    gpu_backend         Optional: cuda, amdgpu, Optional: cuda, amdgpu,
                        metal or jacc. No key:  metal or jacc. No key:
                        no GPU code.            no GPU code.
    hdf5_deflate        Optional: 0 to 9, the    Optional: 0 to 9, the
                        compression level of    compression level of
                        the HDF5 file. Default: the HDF5 file. Default:
                        2. 0: no compression.   2. 0: no compression.
    gmsh_options        Error.                  Error.

A config that has mesh_options and no mesh_type is an error. An error
for a key that does not fit the mesh type names the key and the type.

    diagonal for gridsplit: backslash, slash, alternate.
    diagonal for kuhn: main, flip_x, flip_y, flip_z, alternate_layers.

The key stretching_first_height gives the width of the first cell at
the end of an axis. It has one number for each axis. The value 0 turns
it off on that axis. A positive value grades toward the low end of the
axis. A negative value grades toward the high end. With
stretching_symmetric the value holds at both ends, and n_divisions
must be even. The writer finds the ratio of consecutive cell widths and
uses it as stretching_ratio. An axis that has a first height must not
have a stretching_ratio other than 1. The first cell must be smaller
than the uniform width. The ratio and the first heights go to the group
layers of the HDF5 file.

The key boundary_layers puts layers of thin cells next to walls. It is a
list of records. A record has the keys walls (marker numbers), first_height,
growth and one of layers or thickness. It can also have top_size. The walls
are the box sides, the step markers and the obstacle markers. A box side
with periodic true is not a wall. The writer meshes a smaller domain with
the Delaunay mesher. Then it fills the space between this mesh and the
walls with layers. At a convex corner of plane walls the layers form a
mitre. The file gets the group layers with the cell layer numbers, the
records and the distance to the wall. It also gets the quality attributes
with the prefixes outer_ and layer_. The key does not work for the
structured types.

An obstacle record has the keys shape, center, and one more key.
    triangle: shape circle with radius, or shape rectangle with
              half_extents (2 entries). Three more shapes give a body
              with a polygon outline: polygon with points (and an
              optional transform), naca4 with code and chord, and
              ellipse with radii. See the README, section "Bodies with
              a polygon outline".
    tetra:    shape sphere with radius, or shape box with
              half_extents (3 entries). Two more shapes: cylinder
              with radius, length and axis (x, y or z), and ellipsoid
              with radii (3 entries). See the README, section "Cylinders
              and ellipsoids (3-D)".
An obstacle that crosses the box is an error. Two obstacles with
overlapping bounding boxes are an error. In a triangle mesh, a body can
stand on one side of the box (see the README, section "Bodies on a wall
(2-D)"). A box in a tetra mesh can stand on one face of the box. A body
that touches two sides, or only one point of a side, is an error.

The key step makes a backward-facing step. It has the keys length (xs)
and height (h). The step is the block [0, xs] x [0, h] of the box. In 3-D
the block spans the full width. The flow goes along +x. The inlet is the
side x = 0 above the step. A step needs periodic false along x and y. The
z direction can be periodic. The grid types need xs and h on grid lines.
The type tetra moves xs and h to a lattice point. The change is below
1e-10 of the box length, and the file keeps the moved values.
The step adds two boundary markers, which continue the box sides. The
step floor (y = h, x <= xs) has the marker 5 in 2-D and 7 in 3-D. The
step face (x = xs, y <= h) has the marker 6 in 2-D and 8 in 3-D. The
lowest marker wins at a shared vertex. The file gets a group domain with
the attributes kind, step_length and step_height.

The key extrude makes a 3-D mesh of tetrahedra from the 2-D mesh of a
config. It has the keys length (the span along z) and cells (the number
of equal steps along z, 2 or more). All other keys describe the 2-D
mesh. The writer copies the vertices to cells + 1 levels and splits each
prism into 3 tetrahedra. _extrude_order gives the order that splits
them. The z direction is periodic. The markers become the 3-D markers.
A vertex takes the marker 5 or 6 only when it has no other marker.
An obstacle keeps its 2-D shape name and gets the attribute
extruded_length. A hierarchy works with boundary frozen only.

The key size_boxes makes the cells smaller in parts of the domain. It is
a list of boxes. Each box has the keys min and max (2 numbers for
triangle, 3 for tetra) and size, the target edge length in the box. The
target size at a point is the smallest of mesh_size, the size from the
obstacles and the size from each box. Outside a box its size grows by
grading per unit of distance. A box does not wrap around a periodic side.

Keys in mesh_options:
    mesh_size           Target edge length far from obstacles. Required.
    mesh_size_obstacle  Target edge length on obstacle boundaries.
                        Default: mesh_size.
    grading             Growth of the target size per unit of distance
                        from an obstacle. Default: 0.3.
    min_angle           triangle only. Smallest cell angle in degrees
                        that refinement enforces. The value must be in
                        (0, 20.7]. Default: 20.0.
    radius_edge_bound   tetra only. Largest allowed ratio of the
                        circumradius to the shortest edge. The value
                        must be 2.0 or more. Default: 2.0.
    min_dihedral        tetra only. Goal for the smallest dihedral angle,
                        in degrees. Flips of faces and edges try to
                        remove the cells below the goal. The goal is not
                        a guarantee. The value must be in [0, 60]. The
                        value 0 turns the flips off. Default: 10.0.
    max_dihedral        tetra only. Goal for the largest dihedral angle,
                        in degrees. The flips use it in the same way as
                        min_dihedral. The goal for the smallest angle has
                        priority. The value must be 0 or in [90, 180).
                        The value 0 turns the goal off. Default: 0.
    smoothing_sweeps    Number of Jacobi smoothing sweeps. Default: 3.
    max_vertices        Safety limit on the vertex count.
                        Default: 2000000 for triangle, 1000000 for tetra.

Keys in hierarchy (a mesh hierarchy for geometric multigrid):
    levels              Number of levels, coarsest included. A whole
                        number, 1 or more. Required.
    boundary            frozen or projected. Default: frozen.
                        With frozen the new boundary vertices are edge
                        midpoints, so an obstacle keeps the polygon
                        (polyhedron) of level 0. With projected the
                        midpoints of a circle, a sphere, a cylinder or
                        an ellipsoid move onto it. The boundary layers
                        move with it. Other shapes and the box sides do
                        not move. A fine cell that would turn inside out
                        gets its midpoints pulled back (3-D). The writer
                        stops when the cell still turns inside out.
    max_cells           Limit on the cells of the finest level. The
                        writer stops with an error before it refines
                        when the estimate is above the limit.
                        The estimate of the peak memory must also fit in
                        the memory of the machine. Default: 100000000.
    first_height_at     Only with boundary_layers. The value finest holds
                        the first_height of the config at the finest
                        level. Level 0 gets 2^(levels - 1) times that
                        value. The value coarsest holds it at level 0.
                        Each refinement halves the layer heights.
                        Default: finest.
The mesh that the other keys describe is level 0, the coarsest mesh.
Level k comes from k red refinements. Each triangle gives 4 triangles.
Each tetrahedron gives 8 tetrahedra.
The files are stem_L0.h5, stem_L1.h5, and so on, with one XDMF file
each. Every file has the group hierarchy. A file after level 0 has the
datasets fine_vertex_parents (n_vertices by 2) and cell_parent
(n_cells), 0-based. The fine vertices 1 to nV are the coarse vertices.
The midpoint of coarse edge e is fine vertex nV + e. The children of
coarse cell k are the rows c (k - 1) + 1 to c k. The number c is 4 in
2-D and 8 in 3-D. The writer makes no transfer operator. A tetrahedron
gives 8 tetrahedra (Bey). The writer picks the octahedron diagonal of
each cell with the max-min rule. It keeps the diagonal whose worst
interior child has the best mean-ratio shape.

Markers: the 2-D box sides are 1 bottom, 2 right, 3 top, 4 left. The 3-D
box faces are 1 xmin, 2 xmax, 3 ymin, 4 ymax, 5 zmin, 6 zmax. Obstacle
number i, counted from 0, has the marker 10 + i in 2-D and 100 + i in
3-D. An interior vertex has the marker 0. The lowest marker wins at a
shared vertex.

Output: one HDF5 file and one XDMF file next to each YAML file. The
attribute mesh_type of the HDF5 file names the cell type: triangle for
every 2-D mesh and tetra for every 3-D mesh.
The attribute schema_version is 1: row-major (N, k)
datasets and 0-based connectivity. It increases when a dataset layout or
a dataset meaning changes.
The dataset boundary/edge_markers exists for 2-D meshes only. The group
obstacles exists only when the config has obstacles.

Method of the Delaunay types (triangle and tetra):
    1. Build the boundary vertices and the boundary segments (and, in
       3-D, the facets: each sphere is an icosphere).
    2. Build a Delaunay triangulation of these vertices.
    3. Split segments (and subfacets) until each one is an edge (or a
       face) of the mesh and no vertex encroaches on it.
    4. Set a flag on each cell. A flood fill that stops at the boundary
       sets the flags.
    5. Insert circumcenters of bad cells until every cell in the domain
       has the required shape and size.
    6. Remove the cells outside the domain and renumber.
    7. Smooth the interior vertices with Jacobi sweeps.
Refinement does not remove sliver cells in 3-D. Smoothing improves
them, but it cannot move a boundary vertex.

Index convention: every Julia array here stays 1-based, the normal
Julia way. A stored connectivity value is 0-based in the HDF5 file, to
match the XDMF file. A row of cell_to_vertex, an entry in
vertex_to_vertex, and a CSR index are such values. The conversion
happens in main.

Names: a function of the 2-D Delaunay mesher ends with 2. A function of
the 3-D Delaunay mesher ends with 3. A kernel that works for one
dimension only has 2d or 3d in its name. Code that serves all
dimensions has no suffix.

The file has these parts, in this order.
    1. The computing kernels. They follow the house style in
       skill-stade: no keyword argument, no allocation, positional
       scalar-first indexing, only the allowed math functions, and a
       plain comment header instead of a docstring.
    2. The shared driver code: exact predicates, the queue, and the
       edge and vertex-to-cell helpers.
    3. The 2-D mesher core and the 3-D mesher core.
    4. The builders. Each builder gives one result record to main.
    5. The config check and the periodicity helpers.
    6. The input and output code, main, and the entry point.
Parts 1 to 5 lie between the two "package-free part" markers. A test
script can evaluate that text without the YAML and HDF5 packages.
=#

module Writer

export writer_file

using YAML
using HDF5
using LinearAlgebra
using Random
using STADE

# =====================================================================
# package-free part: begins
# =====================================================================

# Names of the axes.
_dirs() = ("x", "y", "z")

# The mesh types, grouped by how the mesh is built.
_structured_types() = ("gridsplit", "equilateral", "kuhn")
_delaunay_types() = ("triangle", "tetra")
_mesh_types() = ("gridsplit", "equilateral", "kuhn", "triangle", "tetra")

# The modes of the derivative file.
_diff_modes() = ("adjoint", "tangent")

# The GPU backends that the key gpu_backend accepts.
_gpu_backends() = ("cuda", "amdgpu", "metal", "jacc")

# The obstacle shapes that each dimension accepts.
_obstacle_shapes_2d() = ("circle", "rectangle", "polygon", "naca4", "ellipse")
_obstacle_shapes_3d() = ("sphere", "box", "cylinder", "ellipsoid")

# The vertex pairs of the edges of one triangle and of one tetrahedron,
# as local vertex numbers.
_tri_local_edges() = ((1, 2), (1, 3), (2, 3))
_tet_local_edges() = ((1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4))

# The 6 permutations of the 3 axes, 1-based, in the order a cube walks
# corner to corner for the Kuhn decomposition, and each one's parity.
_kuhn_perm_axis() = [1 2 3; 1 3 2; 2 1 3; 2 3 1; 3 1 2; 3 2 1]
_kuhn_perm_parity() = [1, -1, -1, 1, 1, -1]

# Print one line. Keep a copy in logBuf for the provenance record.
function _log(logBuf::IOBuffer, msg::AbstractString)
    println(msg)
    println(logBuf, msg)
end

# =====================================================================
# computing kernels -- house style from skill-stade
# =====================================================================

# ── Grid kernels (structured meshes) ──────────────────────────────────

# stretch_positions_kernel(n, nLeft, nRight, ratio, symmetric, pos)
#
# Fill pos with n+1 breakpoints in [0,1], from a geometric-ratio
# grading, for later scaling by a box length.
#
# The cell k has the width ratio^(k-1), up to a factor. The sum of the
# first i widths is (ratio^i - 1) / (ratio - 1). Every breakpoint then has
# a closed form. So each loop below has independent iterations, and
# STADE can run it as one GPU thread for each point. The closed form
# has three branches. They keep the rounding error near 1e-16:
# - ratio within 1e-10 of 1: first-order expansion around the uniform
#   grid. At ratio = 1 it gives i / n exactly.
# - n * log(ratio) below 1 in size: a sinh form. It has no cancellation.
# - other ratios: the power form (ratio^i - 1) / (ratio^n - 1).
# A ratio of 3 with n = 1000 overflows, as the older loop did.
#
# n: number of cells
# nLeft: number of cells of the left half, div(n, 2). The caller gives
#   it, so that STADE can size its stacks before the kernel runs.
# nRight: number of cells of the right half, n - div(n, 2)
# ratio: ratio between consecutive cell widths, greater than 0 (1.0 gives
#   uniform spacing)
# symmetric: 0 grades from one side to the other. 1 grades from both
#   ends toward the middle. Each side has its own one-sided grading,
#   and the two sides mirror each other. With an odd n the right half
#   has one cell more. With n = 1 the grading is one-sided.
# pos: length n+1 output array; pos[i] is the i-th breakpoint, 1-based
function stretch_positions_kernel(n, nLeft, nRight, ratio, symmetric, pos)
    # log of the ratio, the base of the closed forms
    lr = log(ratio)
    if symmetric == 1 && n >= 2
        pos[1] = 0.0
        pos[n + 1] = 1.0
        if abs(lr) < 1.0e-10
            # left half
            for i = 1:nLeft
                pos[i + 1] = 0.5 * (1.0 * i / nLeft) * (1.0 + 0.5 * (i - nLeft) * lr)
            end
            for i = 1:nRight - 1
                pos[n - i + 1] = 1.0 - 0.5 * (1.0 * i / nRight) * (1.0 + 0.5 * (i - nRight) * lr)
            end
        else
            if abs(nLeft * lr) < 1.0 && abs(nRight * lr) < 1.0
                for i = 1:nLeft
                    pos[i + 1] = 0.5 * sinh(0.5 * i * lr) / sinh(0.5 * nLeft * lr) * exp(0.5 * (i - nLeft) * lr)
                end
                for i = 1:nRight - 1
                    pos[n - i + 1] = 1.0 - 0.5 * sinh(0.5 * i * lr) / sinh(0.5 * nRight * lr) * exp(0.5 * (i - nRight) * lr)
                end
            else
                for i = 1:nLeft
                    pos[i + 1] = 0.5 * (ratio^i - 1.0) / (ratio^nLeft - 1.0)
                end
                for i = 1:nRight - 1
                    pos[n - i + 1] = 1.0 - 0.5 * (ratio^i - 1.0) / (ratio^nRight - 1.0)
                end
            end
        end
    else
        pos[1] = 0.0
        if abs(lr) < 1.0e-10
            for i = 1:n
                pos[i + 1] = (1.0 * i / n) * (1.0 + 0.5 * (i - n) * lr)
            end
        else
            if abs(n * lr) < 1.0
                for i = 1:n
                    pos[i + 1] = sinh(0.5 * i * lr) / sinh(0.5 * n * lr) * exp(0.5 * (i - n) * lr)
                end
            else
                for i = 1:n
                    pos[i + 1] = (ratio^i - 1.0) / (ratio^n - 1.0)
                end
            end
        end
    end
    return nothing
end

# grid_points_2d_kernel(nx, ny, px, py, pts)
#
# Fill pts with every point of a tensor-product grid.
#
# nx: number of cells along x
# ny: number of cells along y
# px: length nx+1 breakpoint array along x
# py: length ny+1 breakpoint array along y
# pts: (nx+1)*(ny+1)-by-2 output array; row order is x fastest
function grid_points_2d_kernel(nx, ny, px, py, pts)
    nCols = nx + 1
    for idx = 1:(ny + 1) * nCols
        j = div(idx - 1, nCols)
        i = mod(idx - 1, nCols)
        pts[idx, 1] = px[i + 1]
        pts[idx, 2] = py[j + 1]
    end
    return nothing
end

# grid_triangles_2d_kernel(nx, ny, diagonalMode, cells)
#
# Fill cells with 2 triangles per grid cell, split along one
# diagonal, over the point grid grid_points_2d_kernel fills for the
# same nx, ny.
#
# nx: number of cells along x
# ny: number of cells along y
# diagonalMode: 0 splits every cell from bottom-right to top-left
#   (backslash). 1 splits every cell from bottom-left to top-right
#   (slash). 2 alternates by checkerboard parity. It uses backslash
#   where i + j is even and slash where i + j is odd.
# cells: (2*nx*ny)-by-3 output array, point rows 1-based
function grid_triangles_2d_kernel(nx, ny, diagonalMode, cells)
    nCols = nx + 1
    for idx = 1:nx * ny
        j = div(idx - 1, nx)
        i = mod(idx - 1, nx)
        bl = j * nCols + i + 1
        br = j * nCols + i + 2
        tl = (j + 1) * nCols + i + 1
        tr = (j + 1) * nCols + i + 2
        cellParity = mod(i + j, 2)
        useSlash = diagonalMode
        if diagonalMode == 2
            useSlash = cellParity
        end
        if useSlash == 1
            cells[2 * idx - 1, 1] = bl
            cells[2 * idx - 1, 2] = br
            cells[2 * idx - 1, 3] = tr
            cells[2 * idx, 1] = bl
            cells[2 * idx, 2] = tr
            cells[2 * idx, 3] = tl
        else
            cells[2 * idx - 1, 1] = bl
            cells[2 * idx - 1, 2] = br
            cells[2 * idx - 1, 3] = tl
            cells[2 * idx, 1] = br
            cells[2 * idx, 2] = tr
            cells[2 * idx, 3] = tl
        end
    end
    return nothing
end

# equilateral_points_kernel(nx, ny, Lx, Ly, pts)
#
# Fill pts with the points of an offset-row triangular lattice. An even
# row (0, 2, ...) has nx+1 points at x = 0, dx, ..., Lx. An odd row has
# nx+2 points: x = 0, then the midpoints dx/2, 3dx/2, ..., then x = Lx.
# The two extra points of an odd row lie on the left and right box
# sides. Row j lies at y = j*dy. The rows follow each other in pts.
#
# nx: number of columns of cells
# ny: number of rows of cells
# Lx: box length along x
# Ly: box length along y
# pts: output array with x in column 1 and y in column 2. It has
#   (ny div 2 + 1)*(nx+1) + ((ny+1) div 2)*(nx+2) rows.
function equilateral_points_kernel(nx, ny, Lx, Ly, pts)
    nEven = div(ny, 2) + 1
    nOdd = div(ny + 1, 2)
    # Even rows: j = 2r. Rows before row j hold j*(nx+1) + div(j, 2) points.
    for idx = 1:nEven * (nx + 1)
        r = div(idx - 1, nx + 1)
        i = mod(idx - 1, nx + 1)
        row = idx + r * (nx + 2)
        pts[row, 1] = Lx * i / nx
        pts[row, 2] = Ly * (2 * r) / ny
    end
    # Odd rows: j = 2r + 1. The row starts after (2r+1)*(nx+1) + r points.
    # Left boundary point of each odd row.
    for r = 0:nOdd - 1
        row = (2 * r + 1) * (nx + 1) + r + 1
        pts[row, 1] = 0.0
        pts[row, 2] = Ly * (2 * r + 1) / ny
    end
    # Interior (midpoint) points of each odd row.
    for idx = 1:nOdd * nx
        r = div(idx - 1, nx)
        i = mod(idx - 1, nx)
        row = (2 * r + 1) * (nx + 1) + r + 2 + i
        pts[row, 1] = Lx * (i + 0.5) / nx
        pts[row, 2] = Ly * (2 * r + 1) / ny
    end
    # Right boundary point of each odd row.
    for r = 0:nOdd - 1
        row = (2 * r + 1) * (nx + 1) + r + nx + 2
        pts[row, 1] = Lx
        pts[row, 2] = Ly * (2 * r + 1) / ny
    end
    return nothing
end

# equilateral_triangles_kernel(nx, ny, cells)
#
# Fill cells with the triangles of the lattice that
# equilateral_points_kernel fills. Each band of cells between two
# rows holds 2*nx+1 triangles. One right-angled triangle lies at each
# box side. nx triangles point one way and nx-1 point the other way.
# Band j starts at cell row j*(2*nx+1). The vertex order is not yet
# oriented, fix_orientation_kernel does that.
#
# nx: number of columns of cells
# ny: number of rows of cells
# cells: (ny*(2*nx+1))-by-3 output array, point rows 1-based
function equilateral_triangles_kernel(nx, ny, cells)
    per = 2 * nx + 1
    nEvenBands = div(ny + 1, 2)
    nOddBands = div(ny, 2)
    # Even band j = 2r. Its lower row is even and its upper row is odd.
    # The variable s0 holds the 0-based number of the first point of
    # the lower row. The variable s1 holds it for the upper row.
    for r = 0:nEvenBands - 1
        s0 = 2 * r * (nx + 1) + r
        s1 = (2 * r + 1) * (nx + 1) + r
        base = 2 * r * per
        cells[base + 1, 1] = s0 + 1
        cells[base + 1, 2] = s1 + 1
        cells[base + 1, 3] = s1 + 2
        cells[base + per, 1] = s0 + nx + 1
        cells[base + per, 2] = s1 + nx + 1
        cells[base + per, 3] = s1 + nx + 2
    end
    for idx = 1:nEvenBands * nx
        r = div(idx - 1, nx)
        i = mod(idx - 1, nx)
        s0 = 2 * r * (nx + 1) + r
        s1 = (2 * r + 1) * (nx + 1) + r
        base = 2 * r * per
        # triangle that points up
        cells[base + 2 + 2 * i, 1] = s0 + i + 1
        cells[base + 2 + 2 * i, 2] = s0 + i + 2
        cells[base + 2 + 2 * i, 3] = s1 + i + 2
    end
    for idx = 1:nEvenBands * (nx - 1)
        r = div(idx - 1, nx - 1)
        i = mod(idx - 1, nx - 1)
        s0 = 2 * r * (nx + 1) + r
        s1 = (2 * r + 1) * (nx + 1) + r
        base = 2 * r * per
        # triangle that points down
        cells[base + 3 + 2 * i, 1] = s0 + i + 2
        cells[base + 3 + 2 * i, 2] = s1 + i + 2
        cells[base + 3 + 2 * i, 3] = s1 + i + 3
    end
    # Odd band j = 2r+1, from an odd row to an even row (nx+1 points).
    for r = 0:nOddBands - 1
        s0 = (2 * r + 1) * (nx + 1) + r
        s1 = (2 * r + 2) * (nx + 1) + r + 1
        base = (2 * r + 1) * per
        cells[base + 1, 1] = s0 + 1
        cells[base + 1, 2] = s1 + 1
        cells[base + 1, 3] = s0 + 2
        cells[base + per, 1] = s0 + nx + 2
        cells[base + per, 2] = s0 + nx + 1
        cells[base + per, 3] = s1 + nx + 1
    end
    for idx = 1:nOddBands * nx
        r = div(idx - 1, nx)
        i = mod(idx - 1, nx)
        s0 = (2 * r + 1) * (nx + 1) + r
        s1 = (2 * r + 2) * (nx + 1) + r + 1
        base = (2 * r + 1) * per
        # triangle that points down
        cells[base + 2 + 2 * i, 1] = s0 + i + 2
        cells[base + 2 + 2 * i, 2] = s1 + i + 1
        cells[base + 2 + 2 * i, 3] = s1 + i + 2
    end
    for idx = 1:nOddBands * (nx - 1)
        r = div(idx - 1, nx - 1)
        i = mod(idx - 1, nx - 1)
        s0 = (2 * r + 1) * (nx + 1) + r
        s1 = (2 * r + 2) * (nx + 1) + r + 1
        base = (2 * r + 1) * per
        # triangle that points up
        cells[base + 3 + 2 * i, 1] = s0 + i + 2
        cells[base + 3 + 2 * i, 2] = s0 + i + 3
        cells[base + 3 + 2 * i, 3] = s1 + i + 2
    end
    return nothing
end

# grid_points_3d_kernel(nx, ny, nz, px, py, pz, pts)
#
# Fill pts with every point of a tensor-product grid.
#
# nx, ny, nz: number of cells along x, y, z
# px, py, pz: breakpoint arrays, length nx+1, ny+1, nz+1
# pts: (nx+1)*(ny+1)*(nz+1)-by-3 output array; x fastest, then y, then z
function grid_points_3d_kernel(nx, ny, nz, px, py, pz, pts)
    nCols = nx + 1
    nRows = ny + 1
    for idx = 1:(nx + 1) * (ny + 1) * (nz + 1)
        rem1 = mod(idx - 1, nCols * nRows)
        k = div(idx - 1, nCols * nRows)
        j = div(rem1, nCols)
        i = mod(rem1, nCols)
        pts[idx, 1] = px[i + 1]
        pts[idx, 2] = py[j + 1]
        pts[idx, 3] = pz[k + 1]
    end
    return nothing
end

# kuhn_tets_kernel(nx, ny, nz, diagonalMode, permAxis, permParity, cells)
#
# Fill cells with 6 Kuhn tetrahedra per cube, over the point grid
# grid_points_3d_kernel fills for the same nx, ny, nz. Each tet is
# already positively oriented. The sign of the walk from the offset
# corner is the parity of that corner times the parity of the
# permutation. The closed form below corrects the sign in place, so no
# later pass is needed.
#
# nx, ny, nz: number of cubes along x, y, z
# diagonalMode: 0 main, 1 flip_x, 2 flip_y, 3 flip_z, 4 alternate_layers
# permAxis: 6-by-3 array. Row p lists the axis (1, 2, or 3) that flips
#   at each of the 3 steps of permutation p, walking corner to corner.
# permParity: length-6 array; +1 for an even permutation, -1 for odd
# cells: (6*nx*ny*nz)-by-4 output array, point rows 1-based
function kuhn_tets_kernel(nx, ny, nz, diagonalMode, permAxis, permParity, cells)
    nCols = nx + 1
    nRows = ny + 1
    for idx = 1:nx * ny * nz * 6
        cube = div(idx - 1, 6)
        p = mod(idx - 1, 6) + 1
        k = div(cube, nx * ny)
        rem1 = mod(cube, nx * ny)
        j = div(rem1, nx)
        i = mod(rem1, nx)

        oX = 0; oY = 0; oZ = 0
        if diagonalMode == 1
            oX = 1
        end
        if diagonalMode == 2
            oY = 1
        end
        if diagonalMode == 3
            oZ = 1
        end
        if diagonalMode == 4
            oX = mod(i, 2)
            oY = mod(j, 2)
            oZ = mod(k, 2)
        end

        vx0 = oX; vy0 = oY; vz0 = oZ
        axis1 = permAxis[p, 1]
        vx1 = vx0; vy1 = vy0; vz1 = vz0
        if axis1 == 1
            vx1 = 1 - vx0
        end
        if axis1 == 2
            vy1 = 1 - vy0
        end
        if axis1 == 3
            vz1 = 1 - vz0
        end

        axis2 = permAxis[p, 2]
        vx2 = vx1; vy2 = vy1; vz2 = vz1
        if axis2 == 1
            vx2 = 1 - vx1
        end
        if axis2 == 2
            vy2 = 1 - vy1
        end
        if axis2 == 3
            vz2 = 1 - vz1
        end

        axis3 = permAxis[p, 3]
        vx3 = vx2; vy3 = vy2; vz3 = vz2
        if axis3 == 1
            vx3 = 1 - vx2
        end
        if axis3 == 2
            vy3 = 1 - vy2
        end
        if axis3 == 3
            vz3 = 1 - vz2
        end

        row0 = (k + vz0) * nCols * nRows + (j + vy0) * nCols + (i + vx0) + 1
        row1 = (k + vz1) * nCols * nRows + (j + vy1) * nCols + (i + vx1) + 1
        row2 = (k + vz2) * nCols * nRows + (j + vy2) * nCols + (i + vx2) + 1
        row3 = (k + vz3) * nCols * nRows + (j + vy3) * nCols + (i + vx3) + 1

        parityO = 1 - 2 * mod(oX + oY + oZ, 2)
        pp = permParity[p]
        if parityO * pp < 0
            cells[idx, 1] = row0
            cells[idx, 2] = row1
            cells[idx, 3] = row3
            cells[idx, 4] = row2
        else
            cells[idx, 1] = row0
            cells[idx, 2] = row1
            cells[idx, 3] = row2
            cells[idx, 4] = row3
        end
    end
    return nothing
end

# point_markers_grid_2d_kernel(nx, ny, ptMk)
#
# Fill ptMk with a box-side marker per point of the tensor grid
# grid_points_2d_kernel fills for the same nx, ny: 1 bottom, 2 right, 3 top, 4 left, 0 interior. The
# lowest marker wins at a corner.
#
# nx: number of cells along x
# ny: number of cells along y
# ptMk: (nx+1)*(ny+1)-length output array
function point_markers_grid_2d_kernel(nx, ny, ptMk)
    nCols = nx + 1
    bigMk = 1000000
    for idx = 1:(ny + 1) * nCols
        j = div(idx - 1, nCols)
        i = mod(idx - 1, nCols)
        mkBottom = bigMk
        if j == 0
            mkBottom = 1
        end
        mkRight = bigMk
        if i == nx
            mkRight = 2
        end
        mkTop = bigMk
        if j == ny
            mkTop = 3
        end
        mkLeft = bigMk
        if i == 0
            mkLeft = 4
        end
        best = min(mkBottom, mkRight)
        best = min(best, mkTop)
        best = min(best, mkLeft)
        mkFinal = best
        if best == bigMk
            mkFinal = 0
        end
        ptMk[idx] = mkFinal
    end
    return nothing
end

# point_markers_grid_3d_kernel(nx, ny, nz, ptMk)
#
# Fill ptMk with a box-face marker per point of the tensor grid
# grid_points_3d_kernel fills for the same nx, ny, nz: 1 xmin, 2
# xmax, 3 ymin, 4 ymax, 5 zmin, 6 zmax, 0 interior. The lowest marker
# wins at a shared edge or corner.
#
# nx, ny, nz: number of cells along x, y, z
# ptMk: (nx+1)*(ny+1)*(nz+1)-length output array
function point_markers_grid_3d_kernel(nx, ny, nz, ptMk)
    nCols = nx + 1
    nRows = ny + 1
    bigMk = 1000000
    for idx = 1:(nx + 1) * (ny + 1) * (nz + 1)
        rem1 = mod(idx - 1, nCols * nRows)
        k = div(idx - 1, nCols * nRows)
        j = div(rem1, nCols)
        i = mod(rem1, nCols)
        mkXmin = bigMk
        if i == 0
            mkXmin = 1
        end
        mkXmax = bigMk
        if i == nx
            mkXmax = 2
        end
        mkYmin = bigMk
        if j == 0
            mkYmin = 3
        end
        mkYmax = bigMk
        if j == ny
            mkYmax = 4
        end
        mkZmin = bigMk
        if k == 0
            mkZmin = 5
        end
        mkZmax = bigMk
        if k == nz
            mkZmax = 6
        end
        best = min(mkXmin, mkXmax)
        best = min(best, mkYmin)
        best = min(best, mkYmax)
        best = min(best, mkZmin)
        best = min(best, mkZmax)
        mkFinal = best
        if best == bigMk
            mkFinal = 0
        end
        ptMk[idx] = mkFinal
    end
    return nothing
end

# point_markers_3d_step_kernel(pts, n, Lx, Ly, Lz, tol, stepL, stepH, ptMk)
#
# Set the marker of each vertex from its coordinates. The markers are
# 1 xmin, 2 xmax, 3 ymin, 4 ymax, 5 zmin, 6 zmax, 7 step floor and
# 8 step face. An interior vertex gets 0. Each write replaces the
# earlier one, and the writes go from the highest marker to the lowest.
# The lowest marker wins at a shared vertex. A box side wins over the
# step. The step block spans the full width along z.
#
# pts: vertex array with x, y, z in the columns 1 to 3
# n: number of vertices
# Lx: box length along x
# Ly: box length along y
# Lz: box length along z
# tol: distance below which a vertex lies on a boundary
# stepL: length of the step block along x, or 0 for a domain without step
# stepH: height of the step block along y
# ptMk: length-n output array
function point_markers_3d_step_kernel(pts, n, Lx, Ly, Lz, tol, stepL, stepH, ptMk)
    for v = 1:n
        x = pts[v, 1]
        y = pts[v, 2]
        z = pts[v, 3]
        mk = 0
        # The step first. The face (8) goes before the floor (7).
        if stepL > 0.0
            if abs(x - stepL) < tol && y < stepH + tol
                mk = 8
            end
            if abs(y - stepH) < tol && x < stepL + tol
                mk = 7
            end
        end
        # Box sides last. Marker 1 is the last write, so it wins.
        if abs(z - Lz) < tol
            mk = 6
        end
        if abs(z) < tol
            mk = 5
        end
        if abs(y - Ly) < tol
            mk = 4
        end
        if abs(y) < tol
            mk = 3
        end
        if abs(x - Lx) < tol
            mk = 2
        end
        if abs(x) < tol
            mk = 1
        end
        ptMk[v] = mk
    end
    return nothing
end

# ── Shared geometry kernels ───────────────────────────────────────────

# signed_measure_2d_kernel(cells, pts, n, meas)
#
# Fill meas with the signed area of each triangle, by the shoelace
# formula. A positive value marks the standard vertex order.
#
# cells: n-by-3 cell-to-vertex array
# pts: point array, x then y
# n: number of cells
# meas: length-n output array
function signed_measure_2d_kernel(cells, pts, n, meas)
    for c = 1:n
        # vertex numbers of the cell
        i0 = cells[c, 1]; i1 = cells[c, 2]; i2 = cells[c, 3]
        # No float temporaries here. A float variable that is set inside the
        # loop makes STADE run the loop of the derivative on one GPU thread.
        meas[c] = 0.5 * (pts[i0, 1] * (pts[i1, 2] - pts[i2, 2]) + pts[i1, 1] * (pts[i2, 2] - pts[i0, 2]) + pts[i2, 1] * (pts[i0, 2] - pts[i1, 2]))
    end
    return nothing
end

# signed_measure_3d_kernel(cells, pts, n, meas)
#
# Fill meas with the signed volume of each tetrahedron, by the scalar
# triple product. A positive value marks the standard vertex order.
#
# cells: n-by-4 cell-to-vertex array
# pts: point array, x, y, z
# n: number of cells
# meas: length-n output array
function signed_measure_3d_kernel(cells, pts, n, meas)
    for c = 1:n
        # vertex numbers of the cell
        i0 = cells[c, 1]; i1 = cells[c, 2]; i2 = cells[c, 3]; i3 = cells[c, 4]
        # Triple product of the three edge vectors from vertex i0. No float
        # temporaries here. A float variable that is set inside the loop
        # makes STADE run the loop of the derivative on one GPU thread.
        meas[c] = ((pts[i1, 1] - pts[i0, 1]) * ((pts[i2, 2] - pts[i0, 2]) * (pts[i3, 3] - pts[i0, 3]) - (pts[i2, 3] - pts[i0, 3]) * (pts[i3, 2] - pts[i0, 2])) + (pts[i1, 2] - pts[i0, 2]) * ((pts[i2, 3] - pts[i0, 3]) * (pts[i3, 1] - pts[i0, 1]) - (pts[i2, 1] - pts[i0, 1]) * (pts[i3, 3] - pts[i0, 3])) + (pts[i1, 3] - pts[i0, 3]) * ((pts[i2, 1] - pts[i0, 1]) * (pts[i3, 2] - pts[i0, 2]) - (pts[i2, 2] - pts[i0, 2]) * (pts[i3, 1] - pts[i0, 1]))) / 6.0
    end
    return nothing
end

# fix_orientation_kernel(meas, n, cellSize, cells)
#
# Force every cell onto the standard, positive vertex order.
# Swapping a cell's last two local vertices always flips its
# measure's sign, for both a triangle and a tetrahedron.
#
# meas: length-n signed measure, from signed_measure_2d_kernel or
#   signed_measure_3d_kernel on the same cells
# n: number of cells
# cellSize: local vertices per cell, 3 for a triangle, 4 for a
#   tetrahedron
# cells: n-by-cellSize cell-to-vertex array, corrected in place
function fix_orientation_kernel(meas, n, cellSize, cells)
    last = cellSize
    secondLast = cellSize - 1
    for c = 1:n
        # compare with a float, so that STADE reads meas as a float array
        if meas[c] < 0.0
            tmp = cells[c, secondLast]
            cells[c, secondLast] = cells[c, last]
            cells[c, last] = tmp
        end
    end
    return nothing
end

# cell_vertex_normal_2d_kernel(cells, pts, n, normal)
#
# Fill normal with one outward edge-normal vector per cell, per local
# vertex: Rot90 of the opposite edge. The sum of the 3 vectors for
# one cell equals zero. The third, z, component is left at zero.
#
# cells: n-by-3 cell-to-vertex array
# pts: point array, x then y
# n: number of cells
# normal: n-by-3-by-3 output array (cell, local vertex, xyz)
function cell_vertex_normal_2d_kernel(cells, pts, n, normal)
    for c = 1:n
        i0 = cells[c, 1]; i1 = cells[c, 2]; i2 = cells[c, 3]
        x0 = pts[i0, 1]; y0 = pts[i0, 2]
        x1 = pts[i1, 1]; y1 = pts[i1, 2]
        x2 = pts[i2, 1]; y2 = pts[i2, 2]
        e0x = x2 - x1; e0y = y2 - y1
        e1x = x0 - x2; e1y = y0 - y2
        e2x = x1 - x0; e2y = y1 - y0
        normal[c, 1, 1] = e0y; normal[c, 1, 2] = -e0x; normal[c, 1, 3] = 0.0
        normal[c, 2, 1] = e1y; normal[c, 2, 2] = -e1x; normal[c, 2, 3] = 0.0
        normal[c, 3, 1] = e2y; normal[c, 3, 2] = -e2x; normal[c, 3, 3] = 0.0
    end
    return nothing
end

# cell_vertex_normal_3d_kernel(cells, pts, n, normal)
#
# Fill normal with one dual-face-normal vector per cell, per local
# vertex, matching the positive-volume convention. The sum of the 4
# vectors for one cell equals zero.
#
# cells: n-by-4 cell-to-vertex array
# pts: point array, x, y, z
# n: number of cells
# normal: n-by-4-by-3 output array (cell, local vertex, xyz)
function cell_vertex_normal_3d_kernel(cells, pts, n, normal)
    for c = 1:n
        i0 = cells[c, 1]; i1 = cells[c, 2]; i2 = cells[c, 3]; i3 = cells[c, 4]
        ax = pts[i1, 1] - pts[i0, 1]; ay = pts[i1, 2] - pts[i0, 2]; az = pts[i1, 3] - pts[i0, 3]
        bx = pts[i2, 1] - pts[i0, 1]; by = pts[i2, 2] - pts[i0, 2]; bz = pts[i2, 3] - pts[i0, 3]
        cx = pts[i3, 1] - pts[i0, 1]; cy = pts[i3, 2] - pts[i0, 2]; cz = pts[i3, 3] - pts[i0, 3]
        s1x = 0.5 * (cy * bz - cz * by); s1y = 0.5 * (cz * bx - cx * bz); s1z = 0.5 * (cx * by - cy * bx)
        s2x = 0.5 * (ay * cz - az * cy); s2y = 0.5 * (az * cx - ax * cz); s2z = 0.5 * (ax * cy - ay * cx)
        s3x = 0.5 * (by * az - bz * ay); s3y = 0.5 * (bz * ax - bx * az); s3z = 0.5 * (bx * ay - by * ax)
        normal[c, 2, 1] = s1x; normal[c, 2, 2] = s1y; normal[c, 2, 3] = s1z
        normal[c, 3, 1] = s2x; normal[c, 3, 2] = s2y; normal[c, 3, 3] = s2z
        normal[c, 4, 1] = s3x; normal[c, 4, 2] = s3y; normal[c, 4, 3] = s3z
        normal[c, 1, 1] = -(s1x + s2x + s3x)
        normal[c, 1, 2] = -(s1y + s2y + s3y)
        normal[c, 1, 3] = -(s1z + s2z + s3z)
    end
    return nothing
end

# triangle_angle_kernel(cells, pts, n, minAng, maxAng)
#
# Fill minAng and maxAng with the smallest and the largest interior angle
# of each triangle, in degrees. The law of cosines gives each angle from
# the squared edge lengths. The cosine falls as the angle grows, so the
# largest cosine gives the smallest angle and the smallest cosine gives
# the largest angle. Only two acos calls are needed per cell.
#
# cells: n-by-3 cell-to-vertex array
# pts: point array, x then y
# n: number of cells
# minAng: length-n output array, smallest angle of each cell
# maxAng: length-n output array, largest angle of each cell
function triangle_angle_kernel(cells, pts, n, minAng, maxAng)
    for c = 1:n
        i0 = cells[c, 1]; i1 = cells[c, 2]; i2 = cells[c, 3]
        x0 = pts[i0, 1]; y0 = pts[i0, 2]
        x1 = pts[i1, 1]; y1 = pts[i1, 2]
        x2 = pts[i2, 1]; y2 = pts[i2, 2]
        # squared length of the edge opposite each vertex
        l0 = (x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1)
        l1 = (x0 - x2) * (x0 - x2) + (y0 - y2) * (y0 - y2)
        l2 = (x1 - x0) * (x1 - x0) + (y1 - y0) * (y1 - y0)
        cos0 = (l1 + l2 - l0) / (2.0 * sqrt(l1 * l2))
        cos1 = (l0 + l2 - l1) / (2.0 * sqrt(l0 * l2))
        cos2 = (l0 + l1 - l2) / (2.0 * sqrt(l0 * l1))
        cosMax = min(1.0, max(cos0, max(cos1, cos2)))
        cosMin = max(-1.0, min(cos0, min(cos1, cos2)))
        minAng[c] = 57.29577951308232 * acos(cosMax)
        maxAng[c] = 57.29577951308232 * acos(cosMin)
    end
    return nothing
end

# vertex_volume_kernel(cells, cellVol, n, nPerCell, vertexVol)
#
# Split each cell's volume into an equal share for each of its own
# vertices. Then scatter-add the shares onto vertexVol. The target
# vertex differs by cell. This is a commutative accumulation, not a
# value-carrying loop. It still runs as one independent pass, one
# thread per (cell, local vertex) pair, per skill-stade rule 1.
#
# cells: n-by-nPerCell cell-to-vertex array
# cellVol: length-n array of cell volumes
# n: number of cells
# nPerCell: vertices per cell, 3 for a triangle, 4 for a tetrahedron
# vertexVol: output array, one entry per point; the caller must
#   pre-zero it before calling
function vertex_volume_kernel(cells, cellVol, n, nPerCell, vertexVol)
    for idx = 1:n * nPerCell
        c = div(idx - 1, nPerCell) + 1
        k = mod(idx - 1, nPerCell) + 1
        v = cells[c, k]
        share = cellVol[c] / nPerCell
        vertexVol[v] += share
    end
    return nothing
end

# count_negative_kernel(meas, n, out)
#
# Count the entries of meas that are below zero. The count does not
# depend on the order of the iterations.
#
# meas: length-n array of signed areas
# n: number of entries
# out: length-1 Int array. The value out[1] must be zero before the call.
function count_negative_kernel(meas, n, out)
    for c = 1:n
        if meas[c] < 0.0
            out[1] += 1
        end
    end
    return nothing
end

# ── 2-D Delaunay kernels ──────────────────────────────────────────────

# size_field_2d_kernel(px, py, n, obsKind, obsCx, obsCy, obsHx, obsHy,
#                      polyStart, polyX, polyY,
#                      nObs, stepL, stepH, hMax, hObs, grading, h)
#
# Compute the target size at each query point. The target size is hObs
# on an obstacle boundary and on the step. It grows with the distance
# to the nearest obstacle or step. It never exceeds hMax.
#
# px: x coordinate of each query point
# py: y coordinate of each query point
# n: number of query points
# obsKind: length-nObs array. 1 means circle. 2 means rectangle. 3 means polygon.
# obsCx: x coordinate of each obstacle center (a point inside a polygon)
# obsCy: y coordinate of each obstacle center (a point inside a polygon)
# obsHx: radius of a circle, or half the x extent of a rectangle (0 for a polygon)
# obsHy: radius of a circle, or half the y extent of a rectangle (0 for a polygon)
# polyStart: length nObs+1. Obstacle k has its polygon points in polyX and
#   polyY from polyStart[k] to polyStart[k+1]-1. The first point is repeated at the end.
# polyX: x coordinate of the polygon points
# polyY: y coordinate of the polygon points
# nObs: number of obstacles
# stepL: length of the step block along x, or 0 for a domain without step
# stepH: height of the step block along y
# hMax: target size far from obstacles
# hObs: target size on obstacle boundaries and on the step
# grading: growth of the target size per unit of distance
# h: length-n output array
function size_field_2d_kernel(px, py, n, obsKind, obsCx, obsCy, obsHx, obsHy, polyStart, polyX, polyY, nObs, stepL, stepH, hMax, hObs, grading, h)
    for i = 1:n
        x = px[i]
        y = py[i]
        d = 1.0e30
        # The loop over obstacles carries a running minimum.
        for k = 1:nObs
            dx = x - obsCx[k]
            dy = y - obsCy[k]
            dk = abs(sqrt(dx * dx + dy * dy) - obsHx[k])
            if obsKind[k] == 2
                qx = abs(dx) - obsHx[k]
                qy = abs(dy) - obsHy[k]
                ox = max(qx, 0.0)
                oy = max(qy, 0.0)
                dk = abs(sqrt(ox * ox + oy * oy) + min(max(qx, qy), 0.0))
            end
            if obsKind[k] == 3
                # Distance to the closed polygon: the minimum over its segments.
                dk = 1.0e30
                for sg = polyStart[k]:polyStart[k + 1] - 2
                    ex = polyX[sg + 1] - polyX[sg]
                    ey = polyY[sg + 1] - polyY[sg]
                    t = ((x - polyX[sg]) * ex + (y - polyY[sg]) * ey) / max(ex * ex + ey * ey, 1.0e-300)
                    t = max(0.0, min(1.0, t))
                    fx = x - polyX[sg] - t * ex
                    fy = y - polyY[sg] - t * ey
                    dk = min(dk, sqrt(fx * fx + fy * fy))
                end
            end
            d = min(d, dk)
        end
        # The step block is the rectangle [0, stepL] x [0, stepH]. A query
        # point lies outside it, so the distance uses the clipped offsets.
        if stepL > 0.0
            ox = max(x - stepL, 0.0)
            oy = max(y - stepH, 0.0)
            d = min(d, sqrt(ox * ox + oy * oy))
        end
        h[i] = min(hMax, hObs + grading * d)
    end
    return nothing
end

# size_box_2d_kernel(px, py, n, boxLo, boxHi, boxSize, nBox, grading, h)
#
# Lower the target size at each query point with the size boxes. Inside a
# box the target size is not above the size of the box. Outside the box this
# limit grows with the distance to the box. The kernel never raises a size.
#
# px: x coordinate of each query point
# py: y coordinate of each query point
# n: number of query points
# boxLo: nBox by 2 array, the low corner of each box
# boxHi: nBox by 2 array, the high corner of each box
# boxSize: target size in each box
# nBox: number of boxes
# grading: growth of the target size per unit of distance
# h: length-n array of target sizes, lowered in place
function size_box_2d_kernel(px, py, n, boxLo, boxHi, boxSize, nBox, grading, h)
    for i = 1:n
        x = px[i]
        y = py[i]
        s = h[i]
        # The loop over boxes carries a running minimum.
        for k = 1:nBox
            ox = max(max(boxLo[k, 1] - x, x - boxHi[k, 1]), 0.0)
            oy = max(max(boxLo[k, 2] - y, y - boxHi[k, 2]), 0.0)
            s = min(s, boxSize[k] + grading * sqrt(ox * ox + oy * oy))
        end
        h[i] = s
    end
    return nothing
end

# box_side_vertices_kernel(nx, ny, px, py, vx, vy)
#
# Fill the vertices on the four box sides. The order is counterclockwise.
# It starts at the bottom-left corner. Each corner belongs to the side
# that starts at that corner. The kernel writes 2*nx + 2*ny vertices.
#
# nx: number of segments on the bottom side and on the top side
# ny: number of segments on the right side and on the left side
# px: length nx+1 breakpoint array along x, scaled to the box
# py: length ny+1 breakpoint array along y, scaled to the box
# vx: output array for the x coordinates
# vy: output array for the y coordinates
function box_side_vertices_kernel(nx, ny, px, py, vx, vy)
    # bottom side, from left to right
    for i = 1:nx
        vx[i] = px[i]
        vy[i] = py[1]
    end
    # right side, from bottom to top
    for j = 1:ny
        idx = nx + j
        vx[idx] = px[nx + 1]
        vy[idx] = py[j]
    end
    # top side, from right to left
    for i = 1:nx
        idx = nx + ny + i
        vx[idx] = px[nx - i + 2]
        vy[idx] = py[ny + 1]
    end
    # left side, from top to bottom
    for j = 1:ny
        idx = 2 * nx + ny + j
        vx[idx] = px[1]
        vy[idx] = py[ny - j + 2]
    end
    return nothing
end

# step_loop_vertices_kernel(Lx, Ly, stepL, stepH, nb, nr, nt, nl, nf, nh, vx, vy)
#
# Fill the vertices on the six sides of a box with a step. The order is
# counterclockwise. It starts at the foot of the step face, (stepL, 0).
# Each corner belongs to the side that starts at that corner. The sides
# are the bottom, the right side, the top, the left side above the
# step, the step floor and the step face. Each side has equal spacing.
#
# Lx: box length along x
# Ly: box length along y
# stepL: length of the step block along x
# stepH: height of the step block along y
# nb: number of segments on the bottom side, from x = stepL to x = Lx
# nr: number of segments on the right side
# nt: number of segments on the top side
# nl: number of segments on the left side, from y = Ly to y = stepH
# nf: number of segments on the step floor
# nh: number of segments on the step face
# vx: output array for the x coordinates
# vy: output array for the y coordinates
function step_loop_vertices_kernel(Lx, Ly, stepL, stepH, nb, nr, nt, nl, nf, nh, vx, vy)
    # bottom side, from left to right
    for i = 1:nb
        vx[i] = stepL + (Lx - stepL) * (i - 1) / nb
        vy[i] = 0.0
    end
    # right side, from bottom to top
    for j = 1:nr
        idx = nb + j
        vx[idx] = Lx
        vy[idx] = Ly * (j - 1) / nr
    end
    # top side, from right to left
    for i = 1:nt
        idx = nb + nr + i
        vx[idx] = Lx - Lx * (i - 1) / nt
        vy[idx] = Ly
    end
    # left side, from top down to the step height
    for j = 1:nl
        idx = nb + nr + nt + j
        vx[idx] = 0.0
        vy[idx] = Ly - (Ly - stepH) * (j - 1) / nl
    end
    # step floor, from left to right
    for i = 1:nf
        idx = nb + nr + nt + nl + i
        vx[idx] = stepL * (i - 1) / nf
        vy[idx] = stepH
    end
    # step face, from the floor down to the bottom
    for j = 1:nh
        idx = nb + nr + nt + nl + nf + j
        vx[idx] = stepL
        vy[idx] = stepH - stepH * (j - 1) / nh
    end
    return nothing
end

# circle_vertices_kernel(cx, cy, r, nSeg, offset, vx, vy)
#
# Fill the vertices of one circle, in counterclockwise order. The first
# vertex lies on the positive x direction from the center.
#
# cx: x coordinate of the center
# cy: y coordinate of the center
# r: radius
# nSeg: number of vertices, equal to the number of segments
# offset: number of entries in vx and vy that come before this circle
# vx: output array for the x coordinates
# vy: output array for the y coordinates
function circle_vertices_kernel(cx, cy, r, nSeg, offset, vx, vy)
    twoPi = 6.283185307179586
    for k = 1:nSeg
        theta = twoPi * (k - 1) / nSeg
        vx[offset + k] = cx + r * cos(theta)
        vy[offset + k] = cy + r * sin(theta)
    end
    return nothing
end

# rectangle_vertices_kernel(cx, cy, hx, hy, mx, my, offset, vx, vy)
#
# Fill the vertices of one rectangle, in counterclockwise order. The
# first vertex is the bottom-left corner. Each corner belongs to the
# side that starts at that corner. The kernel writes 2*mx + 2*my vertices.
#
# cx: x coordinate of the center
# cy: y coordinate of the center
# hx: half the x extent
# hy: half the y extent
# mx: number of segments on the bottom side and on the top side
# my: number of segments on the right side and on the left side
# offset: number of entries in vx and vy that come before this rectangle
# vx: output array for the x coordinates
# vy: output array for the y coordinates
function rectangle_vertices_kernel(cx, cy, hx, hy, mx, my, offset, vx, vy)
    x0 = cx - hx
    x1 = cx + hx
    y0 = cy - hy
    y1 = cy + hy
    # bottom side, from left to right
    for i = 1:mx
        vx[offset + i] = x0 + (x1 - x0) * (i - 1) / mx
        vy[offset + i] = y0
    end
    # right side, from bottom to top
    for j = 1:my
        idx = offset + mx + j
        vx[idx] = x1
        vy[idx] = y0 + (y1 - y0) * (j - 1) / my
    end
    # top side, from right to left
    for i = 1:mx
        idx = offset + mx + my + i
        vx[idx] = x1 - (x1 - x0) * (i - 1) / mx
        vy[idx] = y1
    end
    # left side, from top to bottom
    for j = 1:my
        idx = offset + 2 * mx + my + j
        vx[idx] = x0
        vy[idx] = y1 - (y1 - y0) * (j - 1) / my
    end
    return nothing
end

# cell_circumcenter_2d_kernel(cellV, vx, vy, ids, nIds, ccx, ccy, ccR)
#
# Compute the circumcenter and the circumradius of each listed cell.
# Entry k of the outputs belongs to cell ids[k].
#
# cellV: cell-to-vertex array with 3 columns
# vx: x coordinate of each vertex
# vy: y coordinate of each vertex
# ids: list of cell numbers
# nIds: number of entries in ids
# ccx: output array for the x coordinate of the circumcenter
# ccy: output array for the y coordinate of the circumcenter
# ccR: output array for the circumradius
function cell_circumcenter_2d_kernel(cellV, vx, vy, ids, nIds, ccx, ccy, ccR)
    for k = 1:nIds
        c = ids[k]
        i0 = cellV[c, 1]; i1 = cellV[c, 2]; i2 = cellV[c, 3]
        x0 = vx[i0]
        y0 = vy[i0]
        # Move vertex 0 to the origin. Then solve two linear equations.
        bx = vx[i1] - x0
        by = vy[i1] - y0
        cx = vx[i2] - x0
        cy = vy[i2] - y0
        d = 2.0 * (bx * cy - by * cx)
        b2 = bx * bx + by * by
        c2 = cx * cx + cy * cy
        ux = (cy * b2 - by * c2) / d
        uy = (bx * c2 - cx * b2) / d
        ccx[k] = x0 + ux
        ccy[k] = y0 + uy
        ccR[k] = sqrt(ux * ux + uy * uy)
    end
    return nothing
end

# segment_encroach_2d_kernel(segV, vx, vy, ids, tx, ty, nIds, flag)
#
# Test whether a point encroaches on a segment. A point encroaches on a
# segment when it lies strictly inside the circle that has the segment
# as its diameter. This is the case when the two vectors from the point
# to the two segment ends have a negative dot product.
#
# segV: segment-to-vertex array with 2 columns
# vx: x coordinate of each vertex
# vy: y coordinate of each vertex
# ids: list of segment numbers
# tx: x coordinate of the test point for each entry
# ty: y coordinate of the test point for each entry
# nIds: number of entries in ids
# flag: output array. 1 means the point encroaches on the segment.
function segment_encroach_2d_kernel(segV, vx, vy, ids, tx, ty, nIds, flag)
    for k = 1:nIds
        s = ids[k]
        a = segV[s, 1]
        b = segV[s, 2]
        ax = vx[a] - tx[k]
        ay = vy[a] - ty[k]
        bx = vx[b] - tx[k]
        by = vy[b] - ty[k]
        flag[k] = 0
        if ax * bx + ay * by < 0.0
            flag[k] = 1
        end
    end
    return nothing
end

# segment_split_point_2d_kernel(segV, segCurve, vx, vy, obsCx, obsCy, obsHx,
#                               apexList, nApex, ids, nIds, sx, sy)
#
# Compute the split point of each listed segment. A straight segment
# splits at its midpoint. A segment of a circle splits at its midpoint
# moved onto the circle. The refined boundary then stays an inscribed
# polygon. A straight segment with an acute apex at one end splits at a
# power of two from the apex. The power is the one nearest to half the
# length. The two sides of an acute tip then get points on the same
# concentric circles, and the refinement near the tip ends.
#
# segV: segment-to-vertex array with 2 columns
# segCurve: for each segment, 0 if the segment is straight, or the
#   number of the circle that carries the segment
# vx: x coordinate of each vertex
# vy: y coordinate of each vertex
# obsCx: x coordinate of each obstacle center
# obsCy: y coordinate of each obstacle center
# obsHx: radius of each circle
# apexList: vertex numbers of the acute tips of the input
# nApex: number of entries in apexList
# ids: list of segment numbers
# nIds: number of entries in ids
# sx: output array for the x coordinate of the split point
# sy: output array for the y coordinate of the split point
function segment_split_point_2d_kernel(segV, segCurve, vx, vy, obsCx, obsCy, obsHx, apexList, nApex, ids, nIds, sx, sy)
    for k = 1:nIds
        s = ids[k]
        a = segV[s, 1]
        b = segV[s, 2]
        mx = 0.5 * (vx[a] + vx[b])
        my = 0.5 * (vy[a] + vy[b])
        sx[k] = mx
        sy[k] = my
        curve = segCurve[s]
        if curve > 0
            cx = obsCx[curve]
            cy = obsCy[curve]
            rad = obsHx[curve]
            dx = mx - cx
            dy = my - cy
            dist = sqrt(dx * dx + dy * dy)
            scale = rad / dist
            sx[k] = cx + dx * scale
            sy[k] = cy + dy * scale
        end
        if curve == 0
            # Find out whether an end of the segment is an acute tip. The loop carries a value.
            apexSide = 0
            for q = 1:nApex
                if apexList[q] == a
                    apexSide = 1
                end
                if apexList[q] == b
                    apexSide = 2
                end
            end
            if apexSide > 0
                ox = vx[a]
                oy = vy[a]
                ex = vx[b] - vx[a]
                ey = vy[b] - vy[a]
                if apexSide == 2
                    ox = vx[b]
                    oy = vy[b]
                    ex = vx[a] - vx[b]
                    ey = vy[a] - vy[b]
                end
                len = sqrt(ex * ex + ey * ey)
                # The power of two nearest to half the length, on a logarithmic scale.
                d = exp(0.6931471805599453 * floor(log(0.5 * len) / 0.6931471805599453 + 0.5))
                sx[k] = ox + ex * d / len
                sy[k] = oy + ey * d / len
            end
        end
    end
    return nothing
end

# point_markers_2d_domain_kernel(pts, n, Lx, Ly, tol, obsKind, obsCx,
#                                obsCy, obsHx, obsHy, polyStart, polyX,
#                                polyY, nObs, stepL, stepH, ptMk)
#
# Set the marker of each vertex from its coordinates. The markers are
# 1 bottom, 2 right, 3 top, 4 left, 5 step floor and 6 step face.
# Obstacle number i, counted from 0, has the marker 10 + i. An interior
# vertex gets 0. Each write replaces the earlier one, and the writes go from
# the highest marker to the lowest. The lowest marker wins at a shared
# vertex. A step wins over an obstacle, and a box side wins over a step.
#
# pts: vertex array with x in column 1 and y in column 2
# n: number of vertices
# Lx: box length along x
# Ly: box length along y
# tol: distance below which a vertex lies on a boundary
# obsKind: 1 means circle. 2 means rectangle. 3 means polygon.
# obsCx: x coordinate of each obstacle center
# obsCy: y coordinate of each obstacle center
# obsHx: radius of a circle, or half the x extent of a rectangle
# obsHy: radius of a circle, or half the y extent of a rectangle
# polyStart: length nObs+1. The polygon of obstacle k has its points in
#   polyX and polyY from polyStart[k] to polyStart[k+1]-1. The first point is repeated at the end.
# polyX: x coordinate of the polygon points
# polyY: y coordinate of the polygon points
# nObs: number of obstacles
# stepL: length of the step block along x, or 0 for a domain without step
# stepH: height of the step block along y
# ptMk: length-n output array
function point_markers_2d_domain_kernel(pts, n, Lx, Ly, tol, obsKind, obsCx, obsCy, obsHx, obsHy, polyStart, polyX, polyY, nObs, stepL, stepH, ptMk)
    for v = 1:n
        x = pts[v, 1]
        y = pts[v, 2]
        mk = 0
        # Obstacles first. The highest obstacle number goes first. This
        # loop carries a value, because the last write wins.
        for k = 1:nObs
            i = nObs - k + 1
            dx = x - obsCx[i]
            dy = y - obsCy[i]
            val = abs(sqrt(dx * dx + dy * dy) - obsHx[i])
            if obsKind[i] == 2
                val = abs(max(abs(dx) - obsHx[i], abs(dy) - obsHy[i]))
            end
            if obsKind[i] == 3
                # Distance to the closed polygon: the minimum over its segments.
                val = 1.0e30
                for sg = polyStart[i]:polyStart[i + 1] - 2
                    ex = polyX[sg + 1] - polyX[sg]
                    ey = polyY[sg + 1] - polyY[sg]
                    t = ((x - polyX[sg]) * ex + (y - polyY[sg]) * ey) / max(ex * ex + ey * ey, 1.0e-300)
                    t = max(0.0, min(1.0, t))
                    fx = x - polyX[sg] - t * ex
                    fy = y - polyY[sg] - t * ey
                    val = min(val, sqrt(fx * fx + fy * fy))
                end
            end
            if val < tol
                mk = 9 + i
            end
        end
        # The step after the obstacles. The face (6) goes before the floor (5).
        if stepL > 0.0
            if abs(x - stepL) < tol && y < stepH + tol
                mk = 6
            end
            if abs(y - stepH) < tol && x < stepL + tol
                mk = 5
            end
        end
        # Box sides last. Marker 1 is the last write, so it wins.
        if abs(x) < tol
            mk = 4
        end
        if abs(y - Ly) < tol
            mk = 3
        end
        if abs(x - Lx) < tol
            mk = 2
        end
        if abs(y) < tol
            mk = 1
        end
        ptMk[v] = mk
    end
    return nothing
end

# edge_markers_2d_domain_kernel(pts, edges, isBnd, nEdges, Lx, Ly, tol,
#                               obsKind, obsCx, obsCy, obsHx, obsHy,
#                               polyStart, polyX, polyY, nObs,
#                               stepL, stepH, edgeMk)
#
# Set the marker of each boundary edge. An edge gets the marker of an
# entity when both of its end vertices lie on that entity. The order of
# the writes is the same as in point_markers_2d_domain_kernel. An edge
# that is not a boundary edge gets 0.
#
# pts: vertex array with x in column 1 and y in column 2
# edges: nEdges-by-2 edge-to-vertex array, 1-based
# isBnd: 1 for a boundary edge, 0 for an interior edge
# nEdges: number of edges
# Lx: box length along x
# Ly: box length along y
# tol: distance below which a vertex lies on a boundary
# obsKind: 1 means circle. 2 means rectangle. 3 means polygon.
# obsCx: x coordinate of each obstacle center
# obsCy: y coordinate of each obstacle center
# obsHx: radius of a circle, or half the x extent of a rectangle
# obsHy: radius of a circle, or half the y extent of a rectangle
# polyStart: length nObs+1. The polygon of obstacle k has its points in
#   polyX and polyY from polyStart[k] to polyStart[k+1]-1. The first point is repeated at the end.
# polyX: x coordinate of the polygon points
# polyY: y coordinate of the polygon points
# nObs: number of obstacles
# stepL: length of the step block along x, or 0 for a domain without step
# stepH: height of the step block along y
# edgeMk: length-nEdges output array
function edge_markers_2d_domain_kernel(pts, edges, isBnd, nEdges, Lx, Ly, tol, obsKind, obsCx, obsCy, obsHx, obsHy, polyStart, polyX, polyY, nObs, stepL, stepH, edgeMk)
    for e = 1:nEdges
        u = edges[e, 1]
        w = edges[e, 2]
        xu = pts[u, 1]
        yu = pts[u, 2]
        xw = pts[w, 1]
        yw = pts[w, 2]
        mk = 0
        if isBnd[e] == 1
            # This loop carries a value, because the last write wins.
            for k = 1:nObs
                i = nObs - k + 1
                dxu = xu - obsCx[i]
                dyu = yu - obsCy[i]
                dxw = xw - obsCx[i]
                dyw = yw - obsCy[i]
                valU = abs(sqrt(dxu * dxu + dyu * dyu) - obsHx[i])
                valW = abs(sqrt(dxw * dxw + dyw * dyw) - obsHx[i])
                if obsKind[i] == 2
                    valU = abs(max(abs(dxu) - obsHx[i], abs(dyu) - obsHy[i]))
                    valW = abs(max(abs(dxw) - obsHx[i], abs(dyw) - obsHy[i]))
                end
                if obsKind[i] == 3
                    # Distance of both end vertices to the closed polygon.
                    valU = 1.0e30
                    valW = 1.0e30
                    for sg = polyStart[i]:polyStart[i + 1] - 2
                        ex = polyX[sg + 1] - polyX[sg]
                        ey = polyY[sg + 1] - polyY[sg]
                        den = max(ex * ex + ey * ey, 1.0e-300)
                        tu = max(0.0, min(1.0, ((xu - polyX[sg]) * ex + (yu - polyY[sg]) * ey) / den))
                        tw = max(0.0, min(1.0, ((xw - polyX[sg]) * ex + (yw - polyY[sg]) * ey) / den))
                        fxu = xu - polyX[sg] - tu * ex
                        fyu = yu - polyY[sg] - tu * ey
                        fxw = xw - polyX[sg] - tw * ex
                        fyw = yw - polyY[sg] - tw * ey
                        valU = min(valU, sqrt(fxu * fxu + fyu * fyu))
                        valW = min(valW, sqrt(fxw * fxw + fyw * fyw))
                    end
                end
                # Both end vertices must lie on the obstacle.
                if max(valU, valW) < tol
                    mk = 9 + i
                end
            end
            # The step after the obstacles. Both end vertices must lie on it.
            if stepL > 0.0
                if max(abs(xu - stepL), abs(xw - stepL)) < tol && max(yu, yw) < stepH + tol
                    mk = 6
                end
                if max(abs(yu - stepH), abs(yw - stepH)) < tol && max(xu, xw) < stepL + tol
                    mk = 5
                end
            end
            if max(abs(xu), abs(xw)) < tol
                mk = 4
            end
            if max(abs(yu - Ly), abs(yw - Ly)) < tol
                mk = 3
            end
            if max(abs(xu - Lx), abs(xw - Lx)) < tol
                mk = 2
            end
            if max(abs(yu), abs(yw)) < tol
                mk = 1
            end
        end
        edgeMk[e] = mk
    end
    return nothing
end

# ── 3-D Delaunay kernels ──────────────────────────────────────────────

# size_field_3d_kernel(px, py, pz, n, obsKind, obsCx, obsCy, obsCz,
#                      obsHx, obsHy, obsHz, nObs, stepL, stepH,
#                      hMax, hObs, grading, h)
#
# Compute the target size at each query point. The target size is hObs
# on an obstacle surface and on the step. It grows with the distance to
# the nearest obstacle or step. It never exceeds hMax.
#
# px: x coordinate of each query point
# py: y coordinate of each query point
# pz: z coordinate of each query point
# n: number of query points
# obsKind: length-nObs array. 1 means sphere. 2 means box. 3 means cylinder. 4 means ellipsoid.
# obsCx: x coordinate of each obstacle center
# obsCy: y coordinate of each obstacle center
# obsCz: z coordinate of each obstacle center
# obsHx: radius of a sphere, half the x extent of a box, radius of a cylinder, or x radius of an ellipsoid
# obsHy: radius of a sphere, half the y extent of a box, half length of a cylinder, or y radius of an ellipsoid
# obsHz: radius of a sphere or half the z extent of a box. For a cylinder it is the axis (1, 2 or 3). For an ellipsoid it is the z radius.
# nObs: number of obstacles
# stepL: length of the step block along x, or 0 for a domain without step
# stepH: height of the step block along y
# hMax: target size far from obstacles
# hObs: target size on obstacle surfaces and on the step
# grading: growth of the target size per unit of distance
# h: length-n output array
function size_field_3d_kernel(px, py, pz, n, obsKind, obsCx, obsCy, obsCz, obsHx, obsHy, obsHz, nObs, stepL, stepH, hMax, hObs, grading, h)
    for i = 1:n
        x = px[i]
        y = py[i]
        z = pz[i]
        d = 1.0e30
        # The loop over obstacles carries a running minimum.
        for k = 1:nObs
            dx = x - obsCx[k]
            dy = y - obsCy[k]
            dz = z - obsCz[k]
            dk = abs(sqrt(dx * dx + dy * dy + dz * dz) - obsHx[k])
            if obsKind[k] == 2
                qx = abs(dx) - obsHx[k]
                qy = abs(dy) - obsHy[k]
                qz = abs(dz) - obsHz[k]
                ox = max(qx, 0.0)
                oy = max(qy, 0.0)
                oz = max(qz, 0.0)
                dk = abs(sqrt(ox * ox + oy * oy + oz * oz) + min(max(max(qx, qy), qz), 0.0))
            end
            # Cylinder: the offsets along the axis (da) and across it (d1, d2).
            if obsKind[k] == 3
                da = dz
                d1 = dx
                d2 = dy
                if obsHz[k] == 1.0
                    da = dx
                    d1 = dy
                    d2 = dz
                end
                if obsHz[k] == 2.0
                    da = dy
                    d1 = dx
                    d2 = dz
                end
                qr = sqrt(d1 * d1 + d2 * d2) - obsHx[k]
                ql = abs(da) - obsHy[k]
                oq = max(qr, 0.0)
                ol = max(ql, 0.0)
                dk = abs(sqrt(oq * oq + ol * ol) + min(max(qr, ql), 0.0))
            end
            # Ellipsoid: the distance to first order, with f = |p / radii| - 1 divided by the length of its gradient.
            if obsKind[k] == 4
                ex = dx / obsHx[k]
                ey = dy / obsHy[k]
                ez = dz / obsHz[k]
                rho = max(sqrt(ex * ex + ey * ey + ez * ez), 1.0e-12)
                gx = ex / obsHx[k] / rho
                gy = ey / obsHy[k] / rho
                gz = ez / obsHz[k] / rho
                gl = max(sqrt(gx * gx + gy * gy + gz * gz), 1.0e-12)
                dk = abs(rho - 1.0) / gl
            end
            d = min(d, dk)
        end
        # The step block is [0, stepL] x [0, stepH] x all z. A query point
        # lies outside it, so the distance uses the clipped offsets.
        if stepL > 0.0
            sx = max(x - stepL, 0.0)
            sy = max(y - stepH, 0.0)
            d = min(d, sqrt(sx * sx + sy * sy))
        end
        h[i] = min(hMax, hObs + grading * d)
    end
    return nothing
end

# size_box_3d_kernel(px, py, pz, n, boxLo, boxHi, boxSize, nBox, grading, h)
#
# The 3-D form of size_box_2d_kernel. Lower the target size at each query
# point with the size boxes. The kernel never raises a size.
#
# px: x coordinate of each query point
# py: y coordinate of each query point
# pz: z coordinate of each query point
# n: number of query points
# boxLo: nBox by 3 array, the low corner of each box
# boxHi: nBox by 3 array, the high corner of each box
# boxSize: target size in each box
# nBox: number of boxes
# grading: growth of the target size per unit of distance
# h: length-n array of target sizes, lowered in place
function size_box_3d_kernel(px, py, pz, n, boxLo, boxHi, boxSize, nBox, grading, h)
    for i = 1:n
        x = px[i]
        y = py[i]
        z = pz[i]
        s = h[i]
        # The loop over boxes carries a running minimum.
        for k = 1:nBox
            ox = max(max(boxLo[k, 1] - x, x - boxHi[k, 1]), 0.0)
            oy = max(max(boxLo[k, 2] - y, y - boxHi[k, 2]), 0.0)
            oz = max(max(boxLo[k, 3] - z, z - boxHi[k, 3]), 0.0)
            s = min(s, boxSize[k] + grading * sqrt(ox * ox + oy * oy + oz * oz))
        end
        h[i] = s
    end
    return nothing
end

# line_points_kernel(x0, y0, z0, x1, y1, z1, s, i0, i1, offset, vx, vy, vz)
#
# Fill the points along a straight line. Point k of the line has the
# parameter s[k] in [0,1]. The kernel writes the points for k = i0 up to
# k = i1. The caller keeps the two end points out of the range, so they
# stay exact.
#
# x0, y0, z0: first end of the line
# x1, y1, z1: second end of the line
# s: breakpoint array in [0,1]
# i0: index of the first breakpoint to use
# i1: index of the last breakpoint to use
# offset: number of entries in vx, vy, vz that come before these points
# vx, vy, vz: output arrays for the coordinates
function line_points_kernel(x0, y0, z0, x1, y1, z1, s, i0, i1, offset, vx, vy, vz)
    for k = i0:i1
        t = s[k]
        idx = offset + k - i0 + 1
        vx[idx] = x0 + t * (x1 - x0)
        vy[idx] = y0 + t * (y1 - y0)
        vz[idx] = z0 + t * (z1 - z0)
    end
    return nothing
end

# rect_grid_points_kernel(ox, oy, oz, ux, uy, uz, wx, wy, wz, s1, s2,
#                         n1, n2, offset, vx, vy, vz)
#
# Fill the interior grid points of one rectangle. The rectangle has the
# corner o and the two side vectors u and w. The grid has n1 cells along
# u and n2 cells along w. The kernel writes (n1-1)*(n2-1) points. The
# point with the grid indices i and j, counted from 2, goes to the entry
# offset + (j-2)*(n1-1) + (i-1).
#
# ox, oy, oz: corner of the rectangle
# ux, uy, uz: side vector along the first axis of the grid
# wx, wy, wz: side vector along the second axis of the grid
# s1: length n1+1 breakpoint array along u
# s2: length n2+1 breakpoint array along w
# n1: number of cells along u
# n2: number of cells along w
# offset: number of entries in vx, vy, vz that come before these points
# vx, vy, vz: output arrays for the coordinates
function rect_grid_points_kernel(ox, oy, oz, ux, uy, uz, wx, wy, wz, s1, s2, n1, n2, offset, vx, vy, vz)
    for idx = 1:(n1 - 1) * (n2 - 1)
        i = mod(idx - 1, n1 - 1) + 2
        j = div(idx - 1, n1 - 1) + 2
        a = s1[i]
        b = s2[j]
        vx[offset + idx] = ox + a * ux + b * wx
        vy[offset + idx] = oy + a * uy + b * wy
        vz[offset + idx] = oz + a * uz + b * wz
    end
    return nothing
end

# sphere_project_kernel(cx, cy, cz, r, n, rx, ry, rz, offset, vx, vy, vz)
#
# Move n direction vectors onto a sphere. Vertex k gets the position
# center + r * (direction / length of direction).
#
# cx, cy, cz: center of the sphere
# r: radius of the sphere
# n: number of vectors
# rx, ry, rz: direction vectors
# offset: number of entries in vx, vy, vz that come before these vertices
# vx, vy, vz: output arrays for the coordinates
function sphere_project_kernel(cx, cy, cz, r, n, rx, ry, rz, offset, vx, vy, vz)
    for k = 1:n
        len = sqrt(rx[k] * rx[k] + ry[k] * ry[k] + rz[k] * rz[k])
        scale = r / len
        vx[offset + k] = cx + rx[k] * scale
        vy[offset + k] = cy + ry[k] * scale
        vz[offset + k] = cz + rz[k] * scale
    end
    return nothing
end

# cell_circumcenter_3d_kernel(cellV, vx, vy, vz, ids, nIds, ccx, ccy, ccz, ccR)
#
# Compute the circumcenter and the circumradius of each listed cell.
# Entry k of the outputs belongs to cell ids[k].
#
# cellV: cell-to-vertex array with 4 columns
# vx, vy, vz: coordinates of each vertex
# ids: list of cell numbers
# nIds: number of entries in ids
# ccx, ccy, ccz: output arrays for the circumcenter
# ccR: output array for the circumradius
function cell_circumcenter_3d_kernel(cellV, vx, vy, vz, ids, nIds, ccx, ccy, ccz, ccR)
    for k = 1:nIds
        c = ids[k]
        i0 = cellV[c, 1]; i1 = cellV[c, 2]; i2 = cellV[c, 3]; i3 = cellV[c, 4]
        x0 = vx[i0]
        y0 = vy[i0]
        z0 = vz[i0]
        # Move vertex 0 to the origin. The vectors b, c, d go to the other three.
        bx = vx[i1] - x0; by = vy[i1] - y0; bz = vz[i1] - z0
        cx = vx[i2] - x0; cy = vy[i2] - y0; cz = vz[i2] - z0
        dx = vx[i3] - x0; dy = vy[i3] - y0; dz = vz[i3] - z0
        b2 = bx * bx + by * by + bz * bz
        c2 = cx * cx + cy * cy + cz * cz
        d2 = dx * dx + dy * dy + dz * dz
        cdx = cy * dz - cz * dy; cdy = cz * dx - cx * dz; cdz = cx * dy - cy * dx
        dbx = dy * bz - dz * by; dby = dz * bx - dx * bz; dbz = dx * by - dy * bx
        bcx = by * cz - bz * cy; bcy = bz * cx - bx * cz; bcz = bx * cy - by * cx
        den = 2.0 * (bx * cdx + by * cdy + bz * cdz)
        ux = (b2 * cdx + c2 * dbx + d2 * bcx) / den
        uy = (b2 * cdy + c2 * dby + d2 * bcy) / den
        uz = (b2 * cdz + c2 * dbz + d2 * bcz) / den
        ccx[k] = x0 + ux
        ccy[k] = y0 + uy
        ccz[k] = z0 + uz
        ccR[k] = sqrt(ux * ux + uy * uy + uz * uz)
    end
    return nothing
end

# subfacet_circumcenter_kernel(sfV, vx, vy, vz, ids, nIds, ccx, ccy, ccz, ccR)
#
# Compute the circumcenter and the circumradius of each listed subfacet.
# The circumcenter lies in the plane of the subfacet. It is the center
# of the diametral ball.
#
# sfV: subfacet-to-vertex array with 3 columns
# vx, vy, vz: coordinates of each vertex
# ids: list of subfacet numbers
# nIds: number of entries in ids
# ccx, ccy, ccz: output arrays for the circumcenter
# ccR: output array for the circumradius
function subfacet_circumcenter_kernel(sfV, vx, vy, vz, ids, nIds, ccx, ccy, ccz, ccR)
    for k = 1:nIds
        s = ids[k]
        a = sfV[s, 1]; b = sfV[s, 2]; c = sfV[s, 3]
        # u and v are the two sides from vertex a. w is their cross product.
        ux = vx[b] - vx[a]; uy = vy[b] - vy[a]; uz = vz[b] - vz[a]
        vvx = vx[c] - vx[a]; vvy = vy[c] - vy[a]; vvz = vz[c] - vz[a]
        wx = uy * vvz - uz * vvy
        wy = uz * vvx - ux * vvz
        wz = ux * vvy - uy * vvx
        u2 = ux * ux + uy * uy + uz * uz
        v2 = vvx * vvx + vvy * vvy + vvz * vvz
        w2 = wx * wx + wy * wy + wz * wz
        # The center is a + (v2 * (w x u) + u2 * (v x w)) / (2 * w2).
        wux = wy * uz - wz * uy; wuy = wz * ux - wx * uz; wuz = wx * uy - wy * ux
        vwx = vvy * wz - vvz * wy; vwy = vvz * wx - vvx * wz; vwz = vvx * wy - vvy * wx
        px = (v2 * wux + u2 * vwx) / (2.0 * w2)
        py = (v2 * wuy + u2 * vwy) / (2.0 * w2)
        pz = (v2 * wuz + u2 * vwz) / (2.0 * w2)
        ccx[k] = vx[a] + px
        ccy[k] = vy[a] + py
        ccz[k] = vz[a] + pz
        ccR[k] = sqrt(px * px + py * py + pz * pz)
    end
    return nothing
end

# segment_encroach_3d_kernel(segV, vx, vy, vz, ids, tx, ty, tz, nIds, flag)
#
# Test whether a point encroaches on a segment. A point encroaches on a
# segment when it lies strictly inside the ball that has the segment as
# its diameter. This is the case when the two vectors from the point to
# the two segment ends have a negative dot product. The test uses a
# relative margin of 1e-9. A point on the ball, as in a regular lattice,
# does not count.
#
# segV: segment-to-vertex array with 2 columns
# vx, vy, vz: coordinates of each vertex
# ids: list of segment numbers
# tx, ty, tz: coordinates of the test point for each entry
# nIds: number of entries in ids
# flag: output array. 1 means the point encroaches on the segment.
function segment_encroach_3d_kernel(segV, vx, vy, vz, ids, tx, ty, tz, nIds, flag)
    for k = 1:nIds
        s = ids[k]
        a = segV[s, 1]
        b = segV[s, 2]
        ax = vx[a] - tx[k]; ay = vy[a] - ty[k]; az = vz[a] - tz[k]
        bx = vx[b] - tx[k]; by = vy[b] - ty[k]; bz = vz[b] - tz[k]
        lx = vx[a] - vx[b]; ly = vy[a] - vy[b]; lz = vz[a] - vz[b]
        flag[k] = 0
        if ax * bx + ay * by + az * bz < -1.0e-9 * (lx * lx + ly * ly + lz * lz)
            flag[k] = 1
        end
    end
    return nothing
end

# subfacet_encroach_kernel(sfV, vx, vy, vz, ids, tx, ty, tz, nIds, flag)
#
# Test whether a point encroaches on a subfacet. A point encroaches on a
# subfacet when it lies strictly inside the diametral ball of the
# subfacet. The test uses a relative margin of 1e-9. A point on the ball
# does not count.
#
# sfV: subfacet-to-vertex array with 3 columns
# vx, vy, vz: coordinates of each vertex
# ids: list of subfacet numbers
# tx, ty, tz: coordinates of the test point for each entry
# nIds: number of entries in ids
# flag: output array. 1 means the point encroaches on the subfacet.
function subfacet_encroach_kernel(sfV, vx, vy, vz, ids, tx, ty, tz, nIds, flag)
    for k = 1:nIds
        s = ids[k]
        a = sfV[s, 1]; b = sfV[s, 2]; c = sfV[s, 3]
        ux = vx[b] - vx[a]; uy = vy[b] - vy[a]; uz = vz[b] - vz[a]
        vvx = vx[c] - vx[a]; vvy = vy[c] - vy[a]; vvz = vz[c] - vz[a]
        wx = uy * vvz - uz * vvy
        wy = uz * vvx - ux * vvz
        wz = ux * vvy - uy * vvx
        u2 = ux * ux + uy * uy + uz * uz
        v2 = vvx * vvx + vvy * vvy + vvz * vvz
        w2 = wx * wx + wy * wy + wz * wz
        wux = wy * uz - wz * uy; wuy = wz * ux - wx * uz; wuz = wx * uy - wy * ux
        vwx = vvy * wz - vvz * wy; vwy = vvz * wx - vvx * wz; vwz = vvx * wy - vvy * wx
        px = (v2 * wux + u2 * vwx) / (2.0 * w2)
        py = (v2 * wuy + u2 * vwy) / (2.0 * w2)
        pz = (v2 * wuz + u2 * vwz) / (2.0 * w2)
        r2 = px * px + py * py + pz * pz
        dx = tx[k] - vx[a] - px
        dy = ty[k] - vy[a] - py
        dz = tz[k] - vz[a] - pz
        flag[k] = 0
        if dx * dx + dy * dy + dz * dz < r2 * (1.0 - 1.0e-9)
            flag[k] = 1
        end
    end
    return nothing
end

# segment_midpoint_kernel(segV, vx, vy, vz, ids, nIds, sx, sy, sz)
#
# Compute the midpoint of each listed segment.
#
# segV: segment-to-vertex array with 2 columns
# vx, vy, vz: coordinates of each vertex
# ids: list of segment numbers
# nIds: number of entries in ids
# sx, sy, sz: output arrays for the midpoint
function segment_midpoint_kernel(segV, vx, vy, vz, ids, nIds, sx, sy, sz)
    for k = 1:nIds
        s = ids[k]
        a = segV[s, 1]
        b = segV[s, 2]
        sx[k] = 0.5 * (vx[a] + vx[b])
        sy[k] = 0.5 * (vy[a] + vy[b])
        sz[k] = 0.5 * (vz[a] + vz[b])
    end
    return nothing
end

# ── Smoothing and quality kernels ─────────────────────────────────────

# cell_quality_2d_kernel(cellV, vx, vy, ids, nIds, ccR, hAt, ratio, sizeRatio)
#
# Compute two quality numbers for each listed cell. The first is the
# circumradius divided by the shortest edge. A small value means large
# angles. The second is the circumradius of the cell divided by the
# circumradius of an equilateral cell that has the target size.
#
# cellV: cell-to-vertex array with 3 columns
# vx: x coordinate of each vertex
# vy: y coordinate of each vertex
# ids: list of cell numbers
# nIds: number of entries in ids
# ccR: circumradius of each listed cell, from cell_circumcenter_2d_kernel
# hAt: target size at the circumcenter of each listed cell
# ratio: output array for the radius-edge ratio
# sizeRatio: output array for the size ratio. A value above 1 means
#   the cell is too large.
function cell_quality_2d_kernel(cellV, vx, vy, ids, nIds, ccR, hAt, ratio, sizeRatio)
    sqrt3 = 1.7320508075688772
    for k = 1:nIds
        c = ids[k]
        i0 = cellV[c, 1]; i1 = cellV[c, 2]; i2 = cellV[c, 3]
        ex = vx[i1] - vx[i0]; ey = vy[i1] - vy[i0]
        l01 = ex * ex + ey * ey
        ex = vx[i2] - vx[i1]; ey = vy[i2] - vy[i1]
        l12 = ex * ex + ey * ey
        ex = vx[i0] - vx[i2]; ey = vy[i0] - vy[i2]
        l20 = ex * ex + ey * ey
        shortest = sqrt(min(min(l01, l12), l20))
        ratio[k] = ccR[k] / shortest
        sizeRatio[k] = ccR[k] * sqrt3 / hAt[k]
    end
    return nothing
end

# smooth_jacobi_2d_kernel(pts, nbrOff, nbrIdx, n, avgPts)
#
# Compute the average position of the neighbors of each vertex. The
# kernel reads pts and writes avgPts. This is a Jacobi step, so no
# iteration reads a value that another iteration wrote. A vertex
# without neighbors keeps its position.
#
# pts: vertex array with x in column 1 and y in column 2
# nbrOff: length n+1 array. The neighbors of vertex v are
#   nbrIdx[nbrOff[v]] up to nbrIdx[nbrOff[v+1]-1].
# nbrIdx: list of neighbor vertex numbers
# n: number of vertices
# avgPts: n-by-2 output array
function smooth_jacobi_2d_kernel(pts, nbrOff, nbrIdx, n, avgPts)
    for v = 1:n
        k0 = nbrOff[v]
        k1 = nbrOff[v + 1]
        cnt = k1 - k0
        sx = 0.0
        sy = 0.0
        # The loop over the neighbors of one vertex carries a running sum.
        for k = k0:k1 - 1
            w = nbrIdx[k]
            sx += pts[w, 1]
            sy += pts[w, 2]
        end
        avgPts[v, 1] = pts[v, 1]
        avgPts[v, 2] = pts[v, 2]
        if cnt > 0
            avgPts[v, 1] = sx / cnt
            avgPts[v, 2] = sy / cnt
        end
    end
    return nothing
end

# blend_positions_2d_kernel(oldPts, avgPts, ptMk, n, omega, newPts)
#
# Move each interior vertex by the fraction omega of the way from its
# old position to its neighbor average. A vertex with a marker above 0
# is on the boundary and does not move.
#
# oldPts: n-by-2 array of the old positions
# avgPts: n-by-2 array of the neighbor averages
# ptMk: length-n array of vertex markers
# n: number of vertices
# omega: fraction of the move to apply
# newPts: n-by-2 output array
function blend_positions_2d_kernel(oldPts, avgPts, ptMk, n, omega, newPts)
    for v = 1:n
        x = oldPts[v, 1]
        y = oldPts[v, 2]
        if ptMk[v] == 0
            x += omega * (avgPts[v, 1] - x)
            y += omega * (avgPts[v, 2] - y)
        end
        newPts[v, 1] = x
        newPts[v, 2] = y
    end
    return nothing
end

# cell_quality_3d_kernel(cellV, vx, vy, vz, ids, nIds, ccR, hAt, ratio, sizeRatio)
#
# Compute two quality numbers for each listed cell. The first is the
# circumradius divided by the shortest edge. The second is the
# circumradius of the cell divided by the circumradius of a regular cell
# that has the target size as its edge length.
#
# cellV: cell-to-vertex array with 4 columns
# vx, vy, vz: coordinates of each vertex
# ids: list of cell numbers
# nIds: number of entries in ids
# ccR: circumradius of each listed cell, from cell_circumcenter_3d_kernel
# hAt: target size at the circumcenter of each listed cell
# ratio: output array for the radius-edge ratio
# sizeRatio: output array for the size ratio. A value above 1 means
#   the cell is too large.
function cell_quality_3d_kernel(cellV, vx, vy, vz, ids, nIds, ccR, hAt, ratio, sizeRatio)
    regular = 0.6123724356957945
    for k = 1:nIds
        c = ids[k]
        i0 = cellV[c, 1]; i1 = cellV[c, 2]; i2 = cellV[c, 3]; i3 = cellV[c, 4]
        ex = vx[i1] - vx[i0]; ey = vy[i1] - vy[i0]; ez = vz[i1] - vz[i0]
        m = ex * ex + ey * ey + ez * ez
        ex = vx[i2] - vx[i0]; ey = vy[i2] - vy[i0]; ez = vz[i2] - vz[i0]
        m = min(m, ex * ex + ey * ey + ez * ez)
        ex = vx[i3] - vx[i0]; ey = vy[i3] - vy[i0]; ez = vz[i3] - vz[i0]
        m = min(m, ex * ex + ey * ey + ez * ez)
        ex = vx[i2] - vx[i1]; ey = vy[i2] - vy[i1]; ez = vz[i2] - vz[i1]
        m = min(m, ex * ex + ey * ey + ez * ez)
        ex = vx[i3] - vx[i1]; ey = vy[i3] - vy[i1]; ez = vz[i3] - vz[i1]
        m = min(m, ex * ex + ey * ey + ez * ez)
        ex = vx[i3] - vx[i2]; ey = vy[i3] - vy[i2]; ez = vz[i3] - vz[i2]
        m = min(m, ex * ex + ey * ey + ez * ez)
        ratio[k] = ccR[k] / sqrt(m)
        sizeRatio[k] = ccR[k] / (regular * hAt[k])
    end
    return nothing
end

# tet_dihedral_kernel(cells, pts, n, minD, maxD)
#
# Compute the smallest and the largest dihedral angle of each cell, in
# radians. The cells must have the standard vertex order. The outward
# normals of the four faces give the angles.
#
# cells: n-by-4 cell-to-vertex array
# pts: vertex array with x, y, z in columns 1 to 3
# n: number of cells
# minD: length-n output array for the smallest angle
# maxD: length-n output array for the largest angle
function tet_dihedral_kernel(cells, pts, n, minD, maxD)
    for c = 1:n
        i0 = cells[c, 1]; i1 = cells[c, 2]; i2 = cells[c, 3]; i3 = cells[c, 4]
        ax = pts[i1, 1] - pts[i0, 1]; ay = pts[i1, 2] - pts[i0, 2]; az = pts[i1, 3] - pts[i0, 3]
        bx = pts[i2, 1] - pts[i0, 1]; by = pts[i2, 2] - pts[i0, 2]; bz = pts[i2, 3] - pts[i0, 3]
        cx = pts[i3, 1] - pts[i0, 1]; cy = pts[i3, 2] - pts[i0, 2]; cz = pts[i3, 3] - pts[i0, 3]
        # Outward normals, scaled by twice the face area.
        # Face 1 is opposite vertex 0 and so on.
        n1x = (by - ay) * (cz - az) - (bz - az) * (cy - ay)
        n1y = (bz - az) * (cx - ax) - (bx - ax) * (cz - az)
        n1z = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)
        n2x = cy * bz - cz * by
        n2y = cz * bx - cx * bz
        n2z = cx * by - cy * bx
        n3x = ay * cz - az * cy
        n3y = az * cx - ax * cz
        n3z = ax * cy - ay * cx
        n4x = by * az - bz * ay
        n4y = bz * ax - bx * az
        n4z = bx * ay - by * ax
        l1 = sqrt(n1x * n1x + n1y * n1y + n1z * n1z)
        l2 = sqrt(n2x * n2x + n2y * n2y + n2z * n2z)
        l3 = sqrt(n3x * n3x + n3y * n3y + n3z * n3z)
        l4 = sqrt(n4x * n4x + n4y * n4y + n4z * n4z)
        # cos of the dihedral angle between two faces is minus the dot
        # product of their unit outward normals.
        d12 = -(n1x * n2x + n1y * n2y + n1z * n2z) / (l1 * l2)
        d13 = -(n1x * n3x + n1y * n3y + n1z * n3z) / (l1 * l3)
        d14 = -(n1x * n4x + n1y * n4y + n1z * n4z) / (l1 * l4)
        d23 = -(n2x * n3x + n2y * n3y + n2z * n3z) / (l2 * l3)
        d24 = -(n2x * n4x + n2y * n4y + n2z * n4z) / (l2 * l4)
        d34 = -(n3x * n4x + n3y * n4y + n3z * n4z) / (l3 * l4)
        cmax = max(max(max(d12, d13), max(d14, d23)), max(d24, d34))
        cmin = min(min(min(d12, d13), min(d14, d23)), min(d24, d34))
        minD[c] = acos(min(max(cmax, -1.0), 1.0))
        maxD[c] = acos(min(max(cmin, -1.0), 1.0))
    end
    return nothing
end

# group_extrema_kernel(vals, idx, start, count, nG, outMin, outMax, outSum)
#
# Reduce each group of numbers to its smallest value, its largest value
# and its sum. Group g holds the numbers vals[idx[k]], with k from
# start[g] up to start[g] + count[g] - 1. Each group has at least one
# member. The groups are independent of each other.
#
# vals: array of numbers
# idx: list of positions in vals, group after group
# start: length-nG array, position in idx of the first member of each group
# count: length-nG array, number of members of each group
# nG: number of groups
# outMin: length-nG output array for the smallest value of each group
# outMax: length-nG output array for the largest value of each group
# outSum: length-nG output array for the sum of each group
function group_extrema_kernel(vals, idx, start, count, nG, outMin, outMax, outSum)
    for g = 1:nG
        k0 = start[g]
        j0 = idx[k0]
        lo = vals[j0]
        hi = vals[j0]
        total = 0.0
        # running reduction over the members of one group, carried
        # between the inner iterations
        for k = k0:k0 + count[g] - 1
            j = idx[k]
            v = vals[j]
            lo = min(lo, v)
            hi = max(hi, v)
            total += v
        end
        outMin[g] = lo
        outMax[g] = hi
        outSum[g] = total
    end
    return nothing
end

# edge_midpoint_kernel(pts, edges, nV, nE, nd, out)
#
# Write the midpoint of every edge into out. The midpoint of edge e goes
# to row nV + e. The rows 1 to nV of out stay as the caller set them.
#
# pts: vertex array with nd columns
# edges: nE-by-2 edge-to-vertex array, 1-based
# nV: number of vertices in pts
# nE: number of edges
# nd: number of columns of pts, 2 or 3
# out: (nV + nE)-by-nd output array
function edge_midpoint_kernel(pts, edges, nV, nE, nd, out)
    # One fused loop over the edges and the columns.
    for idx = 1:nE * nd
        e = div(idx - 1, nd) + 1
        d = mod(idx - 1, nd) + 1
        a = edges[e, 1]
        b = edges[e, 2]
        out[nV + e, d] = 0.5 * (pts[a, d] + pts[b, d])
    end
    return nothing
end

# project_midpoints_kernel(ptsF, ptMk, edges, obs, nV, nE, nd, nObs, flatMax)
#
# Move the midpoint of each edge toward a curved obstacle. The new radius
# is the mean of the radii of the two ends of the edge. The direction from
# the center stays. A weight keeps the move at full size up to the
# distance s0 from the obstacle and lowers it to zero over the width W.
# An edge with both ends on a box side or on a step face stays as it is.
#
# ptsF: vertex array with the midpoints in the rows nV + 1 to nV + nE
# ptMk: marker of each vertex of the coarse mesh
# edges: nE-by-2 edge-to-vertex array, 1-based
# obs: one row per obstacle, columns center (nd values), radius, s0, W
# nV: number of coarse vertices
# nE: number of edges
# nd: number of columns of ptsF, 2 or 3
# nObs: number of rows of obs
# flatMax: markers 1 to flatMax - 1 belong to flat sides
function project_midpoints_kernel(ptsF, ptMk, edges, obs, nV, nE, nd, nObs, flatMax)
    for e = 1:nE
        a = edges[e, 1]
        b = edges[e, 2]
        mkA = ptMk[a]
        mkB = ptMk[b]
        # Both ends on a flat side: the edge lies in that side.
        flat = 0
        if min(mkA, mkB) >= 1
            if max(mkA, mkB) < flatMax
                flat = 1
            end
        end
        # The obstacle with the smallest distance from the midpoint.
        best = 0
        bestS = 1.0e300
        rm = 0.0
        for o = 1:nObs
            sq = 0.0
            for d = 1:nd
                dm = ptsF[nV + e, d] - obs[o, d]
                sq += dm * dm
            end
            s = sqrt(sq) - obs[o, nd + 1]
            if s < bestS
                bestS = s
                best = o
                rm = sqrt(sq)
            end
        end
        if best > 0
            if flat == 0
                if rm > 0.0
                    ra = 0.0
                    rb = 0.0
                    for d = 1:nd
                        da = ptsF[a, d] - obs[best, d]
                        db = ptsF[b, d] - obs[best, d]
                        ra += da * da
                        rb += db * db
                    end
                    target = 0.5 * (sqrt(ra) + sqrt(rb))
                    # Smooth weight: 1 near the obstacle, 0 far away.
                    t = min(1.0, max(0.0, (bestS - obs[best, nd + 2]) / obs[best, nd + 3]))
                    w = 1.0 - t * t * (3.0 - 2.0 * t)
                    scale = 1.0 + w * (target / rm - 1.0)
                    for d = 1:nd
                        c = obs[best, d]
                        ptsF[nV + e, d] = c + (ptsF[nV + e, d] - c) * scale
                    end
                end
            end
        end
    end
    return nothing
end

# refine_triangles_2d_kernel(cells, c2e, nV, nCells, out)
#
# Split each triangle into 4 triangles. Three corner triangles and one
# center triangle make the children. The children of cell k are the rows
# 4k-3 to 4k of out. A midpoint has the vertex number nV + 1 + c2e[k, j],
# where c2e holds 0-based edge numbers. The local edges 1, 2 and 3 join
# the local vertices (1, 2), (1, 3) and (2, 3).
#
# cells: nCells-by-3 cell-to-vertex array, 1-based
# c2e: nCells-by-3 cell-to-edge array, 0-based
# nV: number of vertices of the coarse mesh
# nCells: number of coarse cells
# out: 4 nCells-by-3 output array
function refine_triangles_2d_kernel(cells, c2e, nV, nCells, out)
    for k = 1:nCells
        a = cells[k, 1]
        b = cells[k, 2]
        c = cells[k, 3]
        mab = nV + 1 + c2e[k, 1]
        mac = nV + 1 + c2e[k, 2]
        mbc = nV + 1 + c2e[k, 3]
        r = 4 * (k - 1)
        # corner at a
        out[r + 1, 1] = a
        out[r + 1, 2] = mab
        out[r + 1, 3] = mac
        # corner at b
        out[r + 2, 1] = mab
        out[r + 2, 2] = b
        out[r + 2, 3] = mbc
        # corner at c
        out[r + 3, 1] = mac
        out[r + 3, 2] = mbc
        out[r + 3, 3] = c
        # center
        out[r + 4, 1] = mab
        out[r + 4, 2] = mbc
        out[r + 4, 3] = mac
    end
    return nothing
end

# tet_shape_kernel(cells, pts, n, out)
#
# Write the cube of the mean-ratio shape measure of each tetrahedron.
# The measure is 12 (3 V)^(2/3) divided by the sum of the squared edge
# lengths. It is 1 for a regular tetrahedron and goes to 0 for a sliver.
# The cube is 432 D^2 / S^3. D is the determinant of the 3 edge vectors
# from vertex 1. S is the sum of the 6 squared edge lengths. The cube
# keeps the order of the measure and needs no fractional power. The sign
# of D does not matter.
#
# cells: n-by-4 cell-to-vertex array, 1-based
# pts: vertex array with x, y, z in columns 1 to 3
# n: number of cells
# out: length-n output array
function tet_shape_kernel(cells, pts, n, out)
    for c = 1:n
        a = cells[c, 1]
        b = cells[c, 2]
        d = cells[c, 3]
        e = cells[c, 4]
        # edge vectors from vertex 1
        ux = pts[b, 1] - pts[a, 1]
        uy = pts[b, 2] - pts[a, 2]
        uz = pts[b, 3] - pts[a, 3]
        vx = pts[d, 1] - pts[a, 1]
        vy = pts[d, 2] - pts[a, 2]
        vz = pts[d, 3] - pts[a, 3]
        wx = pts[e, 1] - pts[a, 1]
        wy = pts[e, 2] - pts[a, 2]
        wz = pts[e, 3] - pts[a, 3]
        det = ux * (vy * wz - vz * wy) - uy * (vx * wz - vz * wx) + uz * (vx * wy - vy * wx)
        # sum of the 6 squared edge lengths
        s = ux * ux + uy * uy + uz * uz
        s += vx * vx + vy * vy + vz * vz
        s += wx * wx + wy * wy + wz * wz
        s += (vx - ux) * (vx - ux) + (vy - uy) * (vy - uy) + (vz - uz) * (vz - uz)
        s += (wx - ux) * (wx - ux) + (wy - uy) * (wy - uy) + (wz - uz) * (wz - uz)
        s += (wx - vx) * (wx - vx) + (wy - vy) * (wy - vy) + (wz - vz) * (wz - vz)
        out[c] = 432.0 * det * det / (s * s * s)
    end
    return nothing
end

# refine_tets_3d_kernel(cells, c2e, bey, dgSel, nV, nCells, out)
#
# Split each tetrahedron into 8 tetrahedra (the method of Bey). Four
# corner children keep one vertex of the parent each. An octahedron stays
# between them. The diagonal dgSel[k] cuts it into 4 children. The
# children of cell k are the rows 8k-7 to 8k of out. The table bey holds
# a code for each vertex of each child. The codes 1 to 4 are the vertices
# of the parent. The codes 5 to 10 are the midpoints of the local edges 1
# to 6. A midpoint has the vertex number nV + 1 + c2e[k, code - 4].
# The orientation of a child is not fixed here.
#
# cells: nCells-by-4 cell-to-vertex array, 1-based
# c2e: nCells-by-6 cell-to-edge array, 0-based
# bey: 3-by-8-by-4 table of codes (diagonal, child, vertex)
# dgSel: diagonal (1, 2 or 3) of each cell
# nV: number of vertices of the coarse mesh
# nCells: number of coarse cells
# out: 8 nCells-by-4 output array
function refine_tets_3d_kernel(cells, c2e, bey, dgSel, nV, nCells, out)
    # One fused loop over the cells, the 8 children and the 4 vertices.
    for idx = 1:nCells * 32
        k = div(idx - 1, 32) + 1
        r = mod(idx - 1, 32)
        j = div(r, 4) + 1
        i = mod(r, 4) + 1
        dg = dgSel[k]
        code = bey[dg, j, i]
        # 0 for a vertex code, 1 for a midpoint code
        isMid = min(div(code - 1, 4), 1)
        cv = min(code, 4)
        cm = max(code - 4, 1)
        va = cells[k, cv]
        me = c2e[k, cm]
        out[8 * (k - 1) + j, i] = (1 - isMid) * va + isMid * (nV + 1 + me)
    end
    return nothing
end

# diagonal_choice_kernel(eta1, eta2, eta3, nCells, dgSel)
#
# Choose the diagonal of each octahedron by the max-min rule. For each
# diagonal, take the smallest shape value of the 4 interior children.
# Keep the diagonal with the largest of these values. A tie goes to the
# lowest diagonal number.
#
# eta1: shape values of the 8 children of each cell, for diagonal 1
# eta2: the same for diagonal 2
# eta3: the same for diagonal 3
# nCells: number of coarse cells
# dgSel: length-nCells output array with the chosen diagonal
function diagonal_choice_kernel(eta1, eta2, eta3, nCells, dgSel)
    for k = 1:nCells
        r = 8 * (k - 1)
        # the children 5 to 8 are the interior children
        w1 = min(min(eta1[r + 5], eta1[r + 6]), min(eta1[r + 7], eta1[r + 8]))
        w2 = min(min(eta2[r + 5], eta2[r + 6]), min(eta2[r + 7], eta2[r + 8]))
        w3 = min(min(eta3[r + 5], eta3[r + 6]), min(eta3[r + 7], eta3[r + 8]))
        best = 1
        wBest = w1
        if w2 > wBest
            best = 2
            wBest = w2
        end
        if w3 > wBest
            best = 3
        end
        dgSel[k] = best
    end
    return nothing
end

# smooth_jacobi_3d_kernel(pts, nbrOff, nbrIdx, n, avgPts)
#
# Compute the average position of the neighbors of each vertex. The
# kernel reads pts and writes avgPts. This is a Jacobi step, so no
# iteration reads a value that another iteration wrote. A vertex
# without neighbors keeps its position.
#
# pts: vertex array with x, y, z in columns 1 to 3
# nbrOff: length n+1 array. The neighbors of vertex v are
#   nbrIdx[nbrOff[v]] up to nbrIdx[nbrOff[v+1]-1].
# nbrIdx: list of neighbor vertex numbers
# n: number of vertices
# avgPts: n-by-3 output array
function smooth_jacobi_3d_kernel(pts, nbrOff, nbrIdx, n, avgPts)
    for v = 1:n
        k0 = nbrOff[v]
        k1 = nbrOff[v + 1]
        cnt = k1 - k0
        sx = 0.0
        sy = 0.0
        sz = 0.0
        # The loop over the neighbors of one vertex carries a running sum.
        for k = k0:k1 - 1
            w = nbrIdx[k]
            sx += pts[w, 1]
            sy += pts[w, 2]
            sz += pts[w, 3]
        end
        avgPts[v, 1] = pts[v, 1]
        avgPts[v, 2] = pts[v, 2]
        avgPts[v, 3] = pts[v, 3]
        if cnt > 0
            avgPts[v, 1] = sx / cnt
            avgPts[v, 2] = sy / cnt
            avgPts[v, 3] = sz / cnt
        end
    end
    return nothing
end

# smooth_accept_3d_kernel(oldPts, avgPts, ptMk, v2cOff, v2cIdx, cells, n, omega, newPts)
#
# Move each interior vertex toward its neighbor average, but only when
# the move does not make its cells worse. The kernel moves the vertex by
# the fraction omega of the way. It then measures the shape of each cell
# around the vertex before and after the move. The shape measure is
# 432 * W * abs(W) / S^3. W is six times the volume. S is the sum of
# the six squared edge lengths. The measure is 1 for a regular cell and
# near 0 for a flat cell. It is negative for an inverted cell. The vertex
# keeps the move when the worst measure of its cells does not fall. The
# worst measure must also stay positive. A vertex with a marker above 0 is on the boundary and does
# not move. The neighbors use their old positions.
#
# oldPts: n-by-3 array of the old positions
# avgPts: n-by-3 array of the neighbor averages
# ptMk: length-n array of vertex markers
# v2cOff: length n+1 array. The cells of vertex v are
#   v2cIdx[v2cOff[v] + 1] up to v2cIdx[v2cOff[v + 1]]. Each stored
#   cell number is 0-based.
# v2cIdx: list of cell numbers
# cells: cell-to-vertex array with 4 columns
# n: number of vertices
# omega: fraction of the move to try
# newPts: n-by-3 output array
function smooth_accept_3d_kernel(oldPts, avgPts, ptMk, v2cOff, v2cIdx, cells, n, omega, newPts)
    for v = 1:n
        x = oldPts[v, 1]
        y = oldPts[v, 2]
        z = oldPts[v, 3]
        qx = x
        qy = y
        qz = z
        if ptMk[v] == 0
            qx = x + omega * (avgPts[v, 1] - x)
            qy = y + omega * (avgPts[v, 2] - y)
            qz = z + omega * (avgPts[v, 3] - z)
            qOld = 1.0e30
            qNew = 1.0e30
            # The loop over the cells of one vertex carries two running minima.
            for k = v2cOff[v] + 1:v2cOff[v + 1]
                c = v2cIdx[k] + 1
                a0 = cells[c, 1]; a1 = cells[c, 2]; a2 = cells[c, 3]; a3 = cells[c, 4]
                for pass = 1:2
                    sx = x
                    sy = y
                    sz = z
                    if pass == 2
                        sx = qx
                        sy = qy
                        sz = qz
                    end
                    x0 = oldPts[a0, 1]; y0 = oldPts[a0, 2]; z0 = oldPts[a0, 3]
                    x1 = oldPts[a1, 1]; y1 = oldPts[a1, 2]; z1 = oldPts[a1, 3]
                    x2 = oldPts[a2, 1]; y2 = oldPts[a2, 2]; z2 = oldPts[a2, 3]
                    x3 = oldPts[a3, 1]; y3 = oldPts[a3, 2]; z3 = oldPts[a3, 3]
                    if a0 == v
                        x0 = sx; y0 = sy; z0 = sz
                    end
                    if a1 == v
                        x1 = sx; y1 = sy; z1 = sz
                    end
                    if a2 == v
                        x2 = sx; y2 = sy; z2 = sz
                    end
                    if a3 == v
                        x3 = sx; y3 = sy; z3 = sz
                    end
                    ax = x1 - x0; ay = y1 - y0; az = z1 - z0
                    bx = x2 - x0; by = y2 - y0; bz = z2 - z0
                    cx = x3 - x0; cy = y3 - y0; cz = z3 - z0
                    vol6 = ax * (by * cz - bz * cy) + ay * (bz * cx - bx * cz) + az * (bx * cy - by * cx)
                    s = ax * ax + ay * ay + az * az + bx * bx + by * by + bz * bz + cx * cx + cy * cy + cz * cz
                    s = s + (bx - ax) * (bx - ax) + (by - ay) * (by - ay) + (bz - az) * (bz - az)
                    s = s + (cx - ax) * (cx - ax) + (cy - ay) * (cy - ay) + (cz - az) * (cz - az)
                    s = s + (cx - bx) * (cx - bx) + (cy - by) * (cy - by) + (cz - bz) * (cz - bz)
                    quality = 432.0 * vol6 * abs(vol6) / (s * s * s)
                    if pass == 1
                        qOld = min(qOld, quality)
                    else
                        qNew = min(qNew, quality)
                    end
                end
            end
            if qNew < qOld
                qx = x
                qy = y
                qz = z
            end
            if qNew <= 0.0
                qx = x
                qy = y
                qz = z
            end
        end
        newPts[v, 1] = qx
        newPts[v, 2] = qy
        newPts[v, 3] = qz
    end
    return nothing
end

# ── Scaling kernel and root kernels ─────────────────────────────────────

# abs_values_kernel(x, n)
#
# Replace each of the first n values of x by its absolute value.
#
# x: array of at least n values, changed in place
# n: number of values
function abs_values_kernel(x, n)
    # one independent update for each value
    for c = 1:n
        x[c] = abs(x[c])
    end
    return nothing
end

# scale_positions_kernel(pos, n, nd, scale)
#
# Multiply the coordinates of every point by one factor for each axis.
# Row i of pos holds one point. Column j holds axis j.
#
# pos: n-by-nd array of coordinates, scaled in place. A vector counts as
#      an array with one column.
# n: number of points
# nd: number of axes to scale
# scale: array of length nd with the factor of each axis
function scale_positions_kernel(pos, n, nd, scale)
    # one independent update for each coordinate
    for idx = 1:n * nd
        i = div(idx - 1, nd) + 1
        j = mod(idx - 1, nd) + 1
        pos[i, j] = pos[i, j] * scale[j]
    end
    return nothing
end

# root_gridsplit_areas(nx, ny, lx, ly, ratioX, ratioY, symmetric, diagonalMode, posX, posY, px, py, pts, cells, meas)
#
# Root kernel of the mesh type gridsplit. It maps the box lengths and the
# grading ratios to the signed area of each triangle. A root kernel is the
# entry point of the derivative file. It may call other kernels.
#
# nx, ny: number of cells along x, y
# lx, ly: box lengths
# ratioX, ratioY: grading ratios
# symmetric: 0 one-sided grading, 1 grading from both ends
# diagonalMode: 0 backslash, 1 slash, 2 alternate
# posX, posY: work arrays for the breakpoints in [0,1]
# px, py: work arrays for the breakpoints in [0,L]
# pts: point array
# cells: cell-to-vertex array
# meas: length-2*nx*ny output array of signed areas
function root_gridsplit_areas(nx, ny, lx, ly, ratioX, ratioY, symmetric, diagonalMode, posX, posY, px, py, pts, cells, meas)
    # half widths of each axis, for the grading
    nLeftX = div(nx, 2)
    nRightX = nx - nLeftX
    nLeftY = div(ny, 2)
    nRightY = ny - nLeftY
    # breakpoints in [0,1] for each axis
    stretch_positions_kernel(nx, nLeftX, nRightX, ratioX, symmetric, posX)
    stretch_positions_kernel(ny, nLeftY, nRightY, ratioY, symmetric, posY)
    # scale the breakpoints to the box
    for i = 1:nx + 1
        px[i] = lx * posX[i]
    end
    for j = 1:ny + 1
        py[j] = ly * posY[j]
    end
    grid_points_2d_kernel(nx, ny, px, py, pts)
    grid_triangles_2d_kernel(nx, ny, diagonalMode, cells)
    signed_measure_2d_kernel(cells, pts, 2 * nx * ny, meas)
    return nothing
end

# root_kuhn_volumes(nx, ny, nz, lx, ly, lz, ratioX, ratioY, ratioZ, symmetric, diagonalMode, permAxis, permParity, posX, posY, posZ, px, py, pz, pts, cells, meas)
#
# Root kernel of the mesh type kuhn. It maps the box lengths and the
# grading ratios to the signed volume of each tetrahedron.
#
# nx, ny, nz: number of cubes along x, y, z
# lx, ly, lz: box lengths
# ratioX, ratioY, ratioZ: grading ratios
# symmetric: 0 one-sided grading, 1 grading from both ends
# diagonalMode: 0 main, 1 flip_x, 2 flip_y, 3 flip_z, 4 alternate_layers
# permAxis: 6-by-3 permutation array of kuhn_tets_kernel
# permParity: length-6 permutation parity array
# posX, posY, posZ: work arrays for the breakpoints in [0,1]
# px, py, pz: work arrays for the breakpoints in [0,L]
# pts: point array
# cells: cell-to-vertex array
# meas: length-6*nx*ny*nz output array of signed volumes
function root_kuhn_volumes(nx, ny, nz, lx, ly, lz, ratioX, ratioY, ratioZ, symmetric, diagonalMode, permAxis, permParity, posX, posY, posZ, px, py, pz, pts, cells, meas)
    # half widths of each axis, for the grading
    nLeftX = div(nx, 2)
    nRightX = nx - nLeftX
    nLeftY = div(ny, 2)
    nRightY = ny - nLeftY
    nLeftZ = div(nz, 2)
    nRightZ = nz - nLeftZ
    # breakpoints in [0,1] for each axis
    stretch_positions_kernel(nx, nLeftX, nRightX, ratioX, symmetric, posX)
    stretch_positions_kernel(ny, nLeftY, nRightY, ratioY, symmetric, posY)
    stretch_positions_kernel(nz, nLeftZ, nRightZ, ratioZ, symmetric, posZ)
    # scale the breakpoints to the box
    for i = 1:nx + 1
        px[i] = lx * posX[i]
    end
    for j = 1:ny + 1
        py[j] = ly * posY[j]
    end
    for k = 1:nz + 1
        pz[k] = lz * posZ[k]
    end
    grid_points_3d_kernel(nx, ny, nz, px, py, pz, pts)
    kuhn_tets_kernel(nx, ny, nz, diagonalMode, permAxis, permParity, cells)
    signed_measure_3d_kernel(cells, pts, nx * ny * nz * 6, meas)
    return nothing
end

# root_equilateral_areas(nx, ny, lx, ly, pts, cells, meas)
#
# Root kernel of the mesh type equilateral. It maps the box lengths to the
# area of each triangle. The areas are positive, as in the builder. The
# builder swaps two vertices of each negative cell. This changes the sign
# of the signed area and nothing else, so the root takes the absolute
# value. The root does not change the cell-to-vertex array, because STADE
# cannot restore an integer array that changes in a loop.
#
# nx, ny: number of cells along x, y
# lx, ly: box lengths
# pts: point array
# cells: cell-to-vertex array
# meas: length-ny*(2*nx+1) output array of signed areas
function root_equilateral_areas(nx, ny, lx, ly, pts, cells, meas)
    equilateral_points_kernel(nx, ny, lx, ly, pts)
    equilateral_triangles_kernel(nx, ny, cells)
    # measure the cells, and take the absolute value of each area
    signed_measure_2d_kernel(cells, pts, ny * (2 * nx + 1), meas)
    abs_values_kernel(meas, ny * (2 * nx + 1))
    return nothing
end

# root_triangle_areas(pts0, cells, nPts, nCells, scale, pts, meas)
#
# Root kernel of the mesh type triangle. It scales the x and y
# coordinates of the points of the mesh by one factor for each axis. It
# returns the signed area of each triangle. The connectivity is fixed.
# The derivative at scale = 1 gives the sensitivity of each area to the
# stretch of the box.
#
# pts0: nPts-by-3 array with the points of the mesh
# cells: nCells-by-3 cell-to-vertex array, 1-based
# nPts: number of points
# nCells: number of cells
# scale: length-2 array with the factor of x and y
# pts: nPts-by-3 work array for the scaled points
# meas: length-nCells output array of signed areas
function root_triangle_areas(pts0, cells, nPts, nCells, scale, pts, meas)
    # copy the points of the mesh
    for idx = 1:nPts * 3
        i = div(idx - 1, 3) + 1
        j = mod(idx - 1, 3) + 1
        pts[i, j] = pts0[i, j]
    end
    scale_positions_kernel(pts, nPts, 2, scale)
    signed_measure_2d_kernel(cells, pts, nCells, meas)
    return nothing
end

# root_tetra_volumes(pts0, cells, nPts, nCells, scale, pts, meas)
#
# Root kernel of the mesh type tetra. It scales the coordinates of the
# points of the mesh by one factor for each axis. It returns the signed
# volume of each tetrahedron. The connectivity is fixed. The derivative at
# scale = 1 gives the sensitivity of each volume to the stretch of the box.
#
# pts0: nPts-by-3 array with the points of the mesh
# cells: nCells-by-4 cell-to-vertex array, 1-based
# nPts: number of points
# nCells: number of cells
# scale: length-3 array with the factor of x, y and z
# pts: nPts-by-3 work array for the scaled points
# meas: length-nCells output array of signed volumes
function root_tetra_volumes(pts0, cells, nPts, nCells, scale, pts, meas)
    # copy the points of the mesh
    for idx = 1:nPts * 3
        i = div(idx - 1, 3) + 1
        j = mod(idx - 1, 3) + 1
        pts[i, j] = pts0[i, j]
    end
    scale_positions_kernel(pts, nPts, 3, scale)
    signed_measure_3d_kernel(cells, pts, nCells, meas)
    return nothing
end

# ── Wall distance kernels ─────────────────────────────────────────────

# wall_distance_box_kernel(nPts, dim, pts, boxLength, wallLow, wallHigh, wd)
#
# Compute the distance of each vertex to the nearest wall side of a box.
# The box is [0, boxLength[a]] along each axis a. A side is a wall when
# its flag is 1. A side that is not a wall adds 1e300 to the distance, so
# the minimum skips it. The caller gives at least one wall side.
#
# nPts: number of vertices
# dim: number of axes, 2 or 3
# pts: nPts-by-3 vertex coordinates
# boxLength: box length along each axis
# wallLow: length-dim flags. 1 when the side at coordinate 0 is a wall
# wallHigh: length-dim flags. 1 when the side at the box length is a wall
# wd: length-nPts output array of distances
function wall_distance_box_kernel(nPts, dim, pts, boxLength, wallLow, wallHigh, wd)
    for i = 1:nPts
        d = 1.0e300
        # The loop over the axes carries a running minimum.
        for a = 1:dim
            dLow = pts[i, a] + (1 - wallLow[a]) * 1.0e300
            dHigh = boxLength[a] - pts[i, a] + (1 - wallHigh[a]) * 1.0e300
            d = min(d, min(dLow, dHigh))
        end
        # Rounding can give a tiny negative value on a wall.
        wd[i] = max(d, 0.0)
    end
    return nothing
end

# wall_distance_box_cell_kernel(nCells, dim, cells, pts, boxLength, wallLow, wallHigh, wd)
#
# Compute the distance of each cell centroid to the nearest wall side of
# a box. The centroid is the mean of the dim + 1 vertices of the cell.
# The sides and the flags are the same as in wall_distance_box_kernel.
#
# nCells: number of cells
# dim: number of axes, 2 or 3
# cells: nCells-by-(dim+1) array of 1-based vertex numbers
# pts: nPts-by-3 vertex coordinates
# boxLength: box length along each axis
# wallLow: length-dim flags. 1 when the side at coordinate 0 is a wall
# wallHigh: length-dim flags. 1 when the side at the box length is a wall
# wd: length-nCells output array of distances
function wall_distance_box_cell_kernel(nCells, dim, cells, pts, boxLength, wallLow, wallHigh, wd)
    for c = 1:nCells
        d = 1.0e300
        # The loop over the axes carries a running minimum.
        for a = 1:dim
            s = 0.0
            for k = 1:dim + 1
                v = cells[c, k]
                s = s + pts[v, a]
            end
            x = s / (dim + 1)
            dLow = x + (1 - wallLow[a]) * 1.0e300
            dHigh = boxLength[a] - x + (1 - wallHigh[a]) * 1.0e300
            d = min(d, min(dLow, dHigh))
        end
        wd[c] = max(d, 0.0)
    end
    return nothing
end

# ── Boundary layer kernels ────────────────────────────────────────────

# closest_point_plane_kernel(n, dim, pts, axis, coord, lo, hi, feet, dist)
#
# Find the closest point of a plane piece for each query point. The piece
# is the part of the plane with the coordinate coord along the axis. The
# other coordinates are limited to [lo, hi]. The foot is the point of the
# piece that is closest to the query point. The distance is the length of
# the segment from the query point to the foot.
#
# n: number of query points
# dim: number of axes, 2 or 3
# pts: n-by-3 query points
# axis: axis of the plane normal, 1 to dim
# coord: coordinate of the plane along the axis
# lo: length-dim lower limit of the piece. The entry of the axis is not used
# hi: length-dim upper limit of the piece. The entry of the axis is not used
# feet: n-by-3 output array of feet
# dist: length-n output array of distances
function closest_point_plane_kernel(n, dim, pts, axis, coord, lo, hi, feet, dist)
    for i = 1:n
        # clip each coordinate to the piece, then set the one of the axis
        for a = 1:dim
            feet[i, a] = min(max(pts[i, a], lo[a]), hi[a])
        end
        feet[i, axis] = coord
        s = 0.0
        for a = 1:dim
            d = pts[i, a] - feet[i, a]
            s = s + d * d
        end
        dist[i] = sqrt(s)
    end
    return nothing
end

# closest_point_polygon_kernel(n, pts, nSeg, px, py, feet, dist)
#
# Closest point of a closed polygon to each query point, in 2-D. The polygon has nSeg edges. The
# first point is repeated at the end of px and py. The foot of a point is the closest point on the
# polygon. A point at the same distance from two edges that meet at a corner has the corner as foot.
# This is the point of the mitre at a concave corner.
#
# n: number of query points
# pts: n-by-3 query points. Only x and y are read
# nSeg: number of polygon edges
# px: length nSeg + 1, x of the polygon points with the first point repeated
# py: length nSeg + 1, y of the polygon points with the first point repeated
# feet: n-by-3 output array of feet
# dist: length-n output array. The distance to the polygon
function closest_point_polygon_kernel(n, pts, nSeg, px, py, feet, dist)
    for i = 1:n
        best = 1.0e300
        bestE = 1
        fx = px[1]
        fy = py[1]
        # Each query point looks at every edge. The running minimum runs over the edges.
        for e = 1:nSeg
            ex = px[e + 1] - px[e]
            ey = py[e + 1] - py[e]
            u = ((pts[i, 1] - px[e]) * ex + (pts[i, 2] - py[e]) * ey) / (ex * ex + ey * ey + 1.0e-300)
            # The foot stays on the edge.
            u = max(0.0, min(1.0, u))
            cx = px[e] + u * ex
            cy = py[e] + u * ey
            d2 = (pts[i, 1] - cx) * (pts[i, 1] - cx) + (pts[i, 2] - cy) * (pts[i, 2] - cy)
            if d2 < best
                best = d2
                bestE = e
                fx = cx
                fy = cy
            end
        end
        # An edge next to the best edge, at the same distance, but with another foot: use the corner.
        for e = 1:nSeg
            ex = px[e + 1] - px[e]
            ey = py[e + 1] - py[e]
            u = ((pts[i, 1] - px[e]) * ex + (pts[i, 2] - py[e]) * ey) / (ex * ex + ey * ey + 1.0e-300)
            u = max(0.0, min(1.0, u))
            cx = px[e] + u * ex
            cy = py[e] + u * ey
            d2 = (pts[i, 1] - cx) * (pts[i, 1] - cx) + (pts[i, 2] - cy) * (pts[i, 2] - cy)
            apart = abs(cx - fx) + abs(cy - fy)
            if abs(d2 - best) <= 1.0e-10 * best && apart > 1.0e-10 * (sqrt(best) + 1.0e-300)
                # The edge after the best edge shares the point e. The edge before it shares the point bestE.
                if e == bestE + 1
                    fx = px[e]
                    fy = py[e]
                end
                if e == bestE - 1
                    fx = px[bestE]
                    fy = py[bestE]
                end
            end
        end
        feet[i, 1] = fx
        feet[i, 2] = fy
        feet[i, 3] = 0.0
        dist[i] = sqrt(best)
    end
    return nothing
end

# closest_point_sphere_kernel(n, dim, pts, center, radius, feet, dist)
#
# Find the closest point on a circle (dim 2) or a sphere (dim 3). A query
# point at the center gets the foot on the positive first axis.
#
# n: number of query points
# dim: number of axes, 2 or 3
# pts: n-by-3 query points
# center: length-dim center
# radius: radius of the circle or the sphere
# feet: n-by-3 output array of feet
# dist: length-n output array. The distance to the surface
function closest_point_sphere_kernel(n, dim, pts, center, radius, feet, dist)
    for i = 1:n
        s = 0.0
        for a = 1:dim
            d = pts[i, a] - center[a]
            s = s + d * d
        end
        r = sqrt(s)
        for a = 1:dim
            feet[i, a] = center[a]
        end
        if r > 1.0e-300
            for a = 1:dim
                feet[i, a] = center[a] + radius * (pts[i, a] - center[a]) / r
            end
        else
            feet[i, 1] = center[1] + radius
        end
        dist[i] = abs(r - radius)
    end
    return nothing
end

# closest_point_box_kernel(n, dim, pts, center, half, feet, dist)
#
# Find the closest point on the surface of a rectangle (dim 2) or a box
# (dim 3) for a query point on or outside it. The foot is the point of
# the box that is closest to the query point. A query point inside the
# box is not expected. It gets itself as the foot and the distance 0.
#
# n: number of query points
# dim: number of axes, 2 or 3
# pts: n-by-3 query points
# center: length-dim center
# half: length-dim half extents
# feet: n-by-3 output array of feet
# dist: length-n output array of distances
function closest_point_box_kernel(n, dim, pts, center, half, feet, dist)
    for i = 1:n
        s = 0.0
        for a = 1:dim
            feet[i, a] = center[a] + min(max(pts[i, a] - center[a], -half[a]), half[a])
            d = pts[i, a] - feet[i, a]
            s = s + d * d
        end
        dist[i] = sqrt(s)
    end
    return nothing
end

# closest_point_cylinder_kernel(n, pts, center, ax, radius, halfLen, tLo, tHi, tRad, tol, feet, dist)
#
# Find the foot of the column of each top vertex of the layers of a solid
# cylinder with its axis along a coordinate axis. The reduced cylinder is
# longer by tLo and tHi at its two ends and wider by tRad. A map takes it
# to the true cylinder. A vertex of a cap goes to the true cap and a
# vertex of the side goes to the true side. The map is the identity far
# from the rim. It is linear on a strip of the width of the layers along
# the rim. The rim of the reduced cylinder goes to the rim of the true
# cylinder. So the feet of three vertices of one face never lie on one
# line, and the layer cells at the rim have no collapsed prism. Also find
# the distance of each vertex to the true cylinder. A vertex that is
# inside gets the distance 0.
#
# n: number of query points
# pts: n-by-3 query points
# center: length-3 center of the true cylinder
# ax: axis of the cylinder, 1, 2 or 3
# radius: radius of the true cylinder
# halfLen: half of the length of the true cylinder
# tLo: thickness of the layer at the end on the low side of the axis, 0 for an end on a wall
# tHi: thickness of the layer at the end on the high side of the axis
# tRad: thickness of the layer on the side
# tol: tolerance for the test of the plane of a cap
# feet: n-by-3 output array of feet
# dist: length-n output array of distances to the true cylinder
function closest_point_cylinder_kernel(n, pts, center, ax, radius, halfLen, tLo, tHi, tRad, tol, feet, dist)
    for i = 1:n
        # Distance of the query point to the axis and place along the axis.
        s = 0.0
        for a = 1:3
            if a != ax
                d = pts[i, a] - center[a]
                s = s + d * d
            end
        end
        rho = sqrt(s)
        da = pts[i, ax] - center[ax]
        aa = abs(da)
        sg = 1.0
        tA = tHi
        if da < 0.0
            sg = -1.0
            tA = tLo
        end
        # The closest point of the true cylinder gives the distance.
        sc = 1.0
        if rho > radius
            sc = radius / rho
        end
        dax = aa - min(aa, halfLen)
        drad = rho * (1.0 - sc)
        dist[i] = sqrt(dax * dax + drad * drad)
        # The radius and the place along the axis of the foot.
        rhoF = radius
        aF = aa
        if aa >= halfLen + tA - tol
            # A vertex of a cap goes to the true cap. The radius shrinks on a strip along the rim.
            aF = halfLen
            rho0 = max(radius - tRad, 0.0)
            rhoF = rho
            if rho > rho0
                rhoF = rho0 + (rho - rho0) * (radius - rho0) / (radius + tRad - rho0)
            end
        else
            # A vertex of the side goes to the true side. The place along the axis shrinks on a strip along the rim.
            z0 = max(halfLen - tA, 0.0)
            if aa > z0
                aF = z0 + (aa - z0) * (halfLen - z0) / (halfLen + tA - z0)
            end
        end
        # Scale of the radial part. A vertex on the axis keeps its place.
        sF = 1.0
        if rho > 1.0e-300
            sF = rhoF / rho
        end
        for a = 1:3
            d = pts[i, a] - center[a]
            if a == ax
                feet[i, a] = center[a] + sg * aF
            else
                feet[i, a] = center[a] + sF * d
            end
        end
    end
    return nothing
end

# closest_point_ellipsoid_kernel(n, pts, center, radii, feet, dist)
#
# Find the point of a solid ellipsoid that is nearest to each query point,
# and the distance to it. The ellipsoid has its axes along the coordinate
# axes. The kernel works in the first octant around the center. The foot
# at the parameter t is x_i = r_i^2 e_i / (t + r_i^2). Here e_i is the
# distance of the point to the center along the axis i. The right t is the
# root of the sum of (r_i e_i / (t + r_i^2))^2 minus 1. The sum falls as t
# grows, so a bisection finds the root. The root is not below 0 for a
# point outside the ellipsoid. A point inside gets itself as foot and the
# distance 0.
#
# n: number of query points
# pts: n-by-3 query points
# center: length-3 center of the ellipsoid
# radii: length-3 semi-axes of the ellipsoid
# feet: n-by-3 output array of feet
# dist: length-n output array of distances to the ellipsoid
function closest_point_ellipsoid_kernel(n, pts, center, radii, feet, dist)
    r1 = radii[1]
    r2 = radii[2]
    r3 = radii[3]
    for i = 1:n
        d1 = pts[i, 1] - center[1]
        d2 = pts[i, 2] - center[2]
        d3 = pts[i, 3] - center[3]
        e1 = abs(d1)
        e2 = abs(d2)
        e3 = abs(d3)
        # The root lies between a lower bound, where one term is at least 1, and an upper bound, where the sum is at most 1.
        lo = max(max(r1 * e1 - r1 * r1, r2 * e2 - r2 * r2), max(r3 * e3 - r3 * r3, 0.0))
        hi = sqrt((r1 * e1)^2 + (r2 * e2)^2 + (r3 * e3)^2)
        # Bisection on the sum. A term with e = 0 does not count.
        for it = 1:100
            t = 0.5 * (lo + hi)
            g = 0.0
            if e1 > 0.0
                q1 = r1 * e1 / (t + r1 * r1)
                g = g + q1 * q1
            end
            if e2 > 0.0
                q2 = r2 * e2 / (t + r2 * r2)
                g = g + q2 * q2
            end
            if e3 > 0.0
                q3 = r3 * e3 / (t + r3 * r3)
                g = g + q3 * q3
            end
            if g > 1.0
                lo = t
            else
                hi = t
            end
        end
        t = 0.5 * (lo + hi)
        x1 = r1 * r1 * e1 / (t + r1 * r1)
        x2 = r2 * r2 * e2 / (t + r2 * r2)
        x3 = r3 * r3 * e3 / (t + r3 * r3)
        # The signs of the foot follow the signs of the point.
        s1 = 1.0
        s2 = 1.0
        s3 = 1.0
        if d1 < 0.0
            s1 = -1.0
        end
        if d2 < 0.0
            s2 = -1.0
        end
        if d3 < 0.0
            s3 = -1.0
        end
        feet[i, 1] = center[1] + s1 * x1
        feet[i, 2] = center[2] + s2 * x2
        feet[i, 3] = center[3] + s3 * x3
        dist[i] = sqrt((e1 - x1)^2 + (e2 - x2)^2 + (e3 - x3)^2)
    end
    return nothing
end

# layer_column_points_kernel(nCols, nLayers, dim, tops, feet, frac, idBase, pts)
#
# Place the inner points of the columns. Column j goes from its foot to
# its top vertex. The point k of a column is at the fraction frac[k + 1]
# of that segment. The points 0 and nLayers are the foot and the top
# vertex. The kernel writes the points 1 to nLayers - 1 into pts. The
# point k of column j goes to the row idBase + (j - 1) * (nLayers - 1) + k.
#
# nCols: number of columns
# nLayers: number of layers
# dim: number of axes, 2 or 3
# tops: nCols-by-3 coordinates of the top vertices
# feet: nCols-by-3 coordinates of the feet
# frac: length nLayers + 1 fractions, from 0 to 1
# idBase: number of rows of pts before the first inner point
# pts: output array of vertex coordinates, 3 columns
function layer_column_points_kernel(nCols, nLayers, dim, tops, feet, frac, idBase, pts)
    nInner = nLayers - 1
    for idx = 1:nCols * nInner
        j = div(idx - 1, nInner) + 1
        k = mod(idx - 1, nInner) + 1
        for a = 1:dim
            pts[idBase + idx, a] = feet[j, a] + frac[k + 1] * (tops[j, a] - feet[j, a])
        end
    end
    return nothing
end

# layer_split_quads_2d_kernel(nEdges, nLayers, edgeCols, colIds, colNum, tris, triLayer)
#
# Cut each quadrilateral of a 2-D layer into 2 triangles. The layer k of
# a top edge lies between the points k - 1 and k of its 2 columns. The
# diagonal goes from the wall-side point of the column with the lower
# number to the top-side point of the column with the higher number.
# A quadrilateral with 2 equal wall-side points gives one real triangle
# and one triangle with a repeated vertex. The caller removes it.
#
# nEdges: number of top edges
# nLayers: number of layers
# edgeCols: nEdges-by-2 column numbers of the end vertices
# colIds: array with one row for each column. Entry k + 1 is the vertex number of the point k
# colNum: for each column, the number that sets the diagonal
# tris: 2 * nEdges * nLayers-by-3 output array of vertex numbers
# triLayer: length 2 * nEdges * nLayers output array of layer numbers
function layer_split_quads_2d_kernel(nEdges, nLayers, edgeCols, colIds, colNum, tris, triLayer)
    for idx = 1:nEdges * nLayers
        e = div(idx - 1, nLayers) + 1
        k = mod(idx - 1, nLayers) + 1
        ca = edgeCols[e, 1]
        cb = edgeCols[e, 2]
        a0 = colIds[ca, k]
        a1 = colIds[ca, k + 1]
        b0 = colIds[cb, k]
        b1 = colIds[cb, k + 1]
        t1 = 2 * idx - 1
        t2 = 2 * idx
        if colNum[ca] < colNum[cb]
            # the diagonal joins a0 and b1
            tris[t1, 1] = a0; tris[t1, 2] = b0; tris[t1, 3] = b1
            tris[t2, 1] = a0; tris[t2, 2] = b1; tris[t2, 3] = a1
        else
            # the diagonal joins b0 and a1
            tris[t1, 1] = a0; tris[t1, 2] = b0; tris[t1, 3] = a1
            tris[t2, 1] = b0; tris[t2, 2] = b1; tris[t2, 3] = a1
        end
        triLayer[t1] = k
        triLayer[t2] = k
    end
    return nothing
end

# layer_split_prisms_3d_kernel(nFaces, nLayers, faceCols, colIds, colNum, tets, tetLayer)
#
# Cut each prism of a 3-D layer into 3 tetrahedra. The layer k of a top
# face lies between the points k - 1 and k of its 3 columns. The kernel
# sorts the 3 columns by their numbers, from a to c. The tetrahedra are
# (a0, b0, c0, c1), (a0, b0, b1, c1) and (a0, a1, b1, c1). The index 0
# is the wall-side point and the index 1 is the top-side point. Each
# quadrilateral side has the diagonal from the wall-side point of the
# column with the lower number to the top-side point of the other one.
# This rule depends on the column numbers only, so the prisms that share
# a side always agree. A prism with equal wall-side points gives
# tetrahedra with a repeated vertex. The caller removes them.
#
# nFaces: number of top faces
# nLayers: number of layers
# faceCols: nFaces-by-3 column numbers of the 3 vertices
# colIds: array with one row for each column. Entry k + 1 is the vertex number of the point k
# colNum: for each column, the number that sets the diagonals
# tets: 3 * nFaces * nLayers-by-4 output array of vertex numbers
# tetLayer: length 3 * nFaces * nLayers output array of layer numbers
function layer_split_prisms_3d_kernel(nFaces, nLayers, faceCols, colIds, colNum, tets, tetLayer)
    for idx = 1:nFaces * nLayers
        f = div(idx - 1, nLayers) + 1
        k = mod(idx - 1, nLayers) + 1
        ca = faceCols[f, 1]
        cb = faceCols[f, 2]
        cc = faceCols[f, 3]
        # sort the 3 columns by number with 3 compare-and-swap steps
        if colNum[ca] > colNum[cb]
            ct = ca
            ca = cb
            cb = ct
        end
        if colNum[cb] > colNum[cc]
            ct = cb
            cb = cc
            cc = ct
        end
        if colNum[ca] > colNum[cb]
            ct = ca
            ca = cb
            cb = ct
        end
        a0 = colIds[ca, k]
        a1 = colIds[ca, k + 1]
        b0 = colIds[cb, k]
        b1 = colIds[cb, k + 1]
        c0 = colIds[cc, k]
        c1 = colIds[cc, k + 1]
        t1 = 3 * idx - 2
        t2 = 3 * idx - 1
        t3 = 3 * idx
        tets[t1, 1] = a0; tets[t1, 2] = b0; tets[t1, 3] = c0; tets[t1, 4] = c1
        tets[t2, 1] = a0; tets[t2, 2] = b0; tets[t2, 3] = b1; tets[t2, 4] = c1
        tets[t3, 1] = a0; tets[t3, 2] = a1; tets[t3, 3] = b1; tets[t3, 4] = c1
        tetLayer[t1] = k
        tetLayer[t2] = k
        tetLayer[t3] = k
    end
    return nothing
end

# layer_split_prisms_ordered_3d_kernel(nFaces, nLayers, cols, colIds, tets, tetLayer)
#
# Cut each prism of a 3-D layer into 3 tetrahedra, like layer_split_prisms_3d_kernel.
# The columns are not sorted here. The 3 columns of a face come in the order of the cut,
# from a to c. The rows 1 to nFaces of cols give the order for the first layer. The rows
# nFaces + 1 to 2 nFaces give the order for the other layers. So the cut of the first layer,
# where the wall-side points can lie on a line, may differ from the cut of the others.
#
# nFaces: number of top faces
# nLayers: number of layers
# cols: 2 * nFaces-by-3 column numbers, in the order of the cut
# colIds: array with one row for each column. Entry k + 1 is the vertex number of the point k
# tets: 3 * nFaces * nLayers-by-4 output array of vertex numbers
# tetLayer: length 3 * nFaces * nLayers output array of layer numbers
function layer_split_prisms_ordered_3d_kernel(nFaces, nLayers, cols, colIds, tets, tetLayer)
    for idx = 1:nFaces * nLayers
        f = div(idx - 1, nLayers) + 1
        k = mod(idx - 1, nLayers) + 1
        # row of the first layer, or the row of the other layers
        row = f + nFaces * min(k - 1, 1)
        ca = cols[row, 1]
        cb = cols[row, 2]
        cc = cols[row, 3]
        a0 = colIds[ca, k]
        a1 = colIds[ca, k + 1]
        b0 = colIds[cb, k]
        b1 = colIds[cb, k + 1]
        c0 = colIds[cc, k]
        c1 = colIds[cc, k + 1]
        t1 = 3 * idx - 2
        t2 = 3 * idx - 1
        t3 = 3 * idx
        tets[t1, 1] = a0; tets[t1, 2] = b0; tets[t1, 3] = c0; tets[t1, 4] = c1
        tets[t2, 1] = a0; tets[t2, 2] = b0; tets[t2, 3] = b1; tets[t2, 4] = c1
        tets[t3, 1] = a0; tets[t3, 2] = a1; tets[t3, 3] = b1; tets[t3, 4] = c1
        tetLayer[t1] = k
        tetLayer[t2] = k
        tetLayer[t3] = k
    end
    return nothing
end

# layer_prism_check_kernel(nPrisms, meas, bad)
#
# Find the prisms of a 3-D layer whose 3 tetrahedra overlap. The 3 tetrahedra
# of a good prism have the signed volumes with alternating signs. The first
# and the third have one sign, and the second has the other sign. A tetrahedron
# with no volume has no sign and does not count. Two tetrahedra with the same
# sign, in the wrong places, lie on the same side of their common face. They
# overlap. This happens at a convex edge when the 3 wall-side points of a
# prism lie on one line.
#
# nPrisms: number of prisms. Prism g owns the entries 3 g - 2 to 3 g of meas
# meas: signed volume of each tetrahedron before the orientation is fixed
# bad: length-nPrisms output array. It holds 1 for a prism that overlaps, and 0 for the others
function layer_prism_check_kernel(nPrisms, meas, bad)
    for g = 1:nPrisms
        v1 = meas[3 * g - 2]
        v2 = meas[3 * g - 1]
        v3 = meas[3 * g]
        # a volume below the rounding level of the largest one counts as zero
        tol = 1.0e-9 * max(abs(v1), max(abs(v2), abs(v3)))
        s1 = 0.0
        s2 = 0.0
        s3 = 0.0
        if abs(v1) > tol
            s1 = sign(v1)
        end
        if abs(v2) > tol
            s2 = sign(v2)
        end
        if abs(v3) > tol
            s3 = sign(v3)
        end
        bad[g] = 0
        if s1 * s2 > 0.0 || s2 * s3 > 0.0 || s1 * s3 < 0.0
            bad[g] = 1
        end
    end
    return nothing
end

# point_markers_3d_domain_kernel(pts, n, Lx, Ly, Lz, tol, obsKind, obsCx, obsCy,
#                                obsCz, obsHx, obsHy, obsHz, nObs, stepL, stepH, ptMk)
#
# Set the marker of each vertex from its coordinates. The markers are
# 1 xmin, 2 xmax, 3 ymin, 4 ymax, 5 zmin, 6 zmax, 7 step floor and 8 step
# face. Obstacle number i, counted from 0, has the marker 100 + i. An
# interior vertex gets 0. Each write replaces the earlier one, and the
# writes go from the highest marker to the lowest. The lowest marker wins
# at a shared vertex. A step wins over an obstacle, and a box side wins
# over a step. The step block spans the full width along z.
#
# pts: vertex array with x, y, z in the columns 1 to 3
# n: number of vertices
# Lx: box length along x
# Ly: box length along y
# Lz: box length along z
# tol: distance below which a vertex lies on a boundary
# obsKind: 1 means sphere. 2 means box.
# obsCx: x coordinate of each obstacle center
# obsCy: y coordinate of each obstacle center
# obsCz: z coordinate of each obstacle center
# obsHx: radius of a sphere, or half the x extent of a box
# obsHy: radius of a sphere, or half the y extent of a box
# obsHz: radius of a sphere, or half the z extent of a box
# nObs: number of obstacles
# stepL: length of the step block along x, or 0 for a domain without step
# stepH: height of the step block along y
# ptMk: length-n output array
function point_markers_3d_domain_kernel(pts, n, Lx, Ly, Lz, tol, obsKind, obsCx, obsCy, obsCz, obsHx, obsHy, obsHz, nObs, stepL, stepH, ptMk)
    for v = 1:n
        x = pts[v, 1]
        y = pts[v, 2]
        z = pts[v, 3]
        mk = 0
        # Obstacles first. The highest obstacle number goes first. This
        # loop carries a value, because the last write wins.
        for k = 1:nObs
            i = nObs - k + 1
            dx = x - obsCx[i]
            dy = y - obsCy[i]
            dz = z - obsCz[i]
            val = abs(sqrt(dx * dx + dy * dy + dz * dz) - obsHx[i])
            if obsKind[i] == 2
                val = abs(max(abs(dx) - obsHx[i], max(abs(dy) - obsHy[i], abs(dz) - obsHz[i])))
            end
            if val < tol
                mk = 99 + i
            end
        end
        # The step after the obstacles. The face (8) goes before the floor (7).
        if stepL > 0.0
            if abs(x - stepL) < tol && y < stepH + tol
                mk = 8
            end
            if abs(y - stepH) < tol && x < stepL + tol
                mk = 7
            end
        end
        # Box sides last. Marker 1 is the last write, so it wins.
        if abs(z - Lz) < tol
            mk = 6
        end
        if abs(z) < tol
            mk = 5
        end
        if abs(y - Ly) < tol
            mk = 4
        end
        if abs(y) < tol
            mk = 3
        end
        if abs(x - Lx) < tol
            mk = 2
        end
        if abs(x) < tol
            mk = 1
        end
        ptMk[v] = mk
    end
    return nothing
end

# point_edge_distance_2d_kernel(n, x, y, nE, list, edges, pts, dist)
#
# The distance from each point to the nearest of the listed edges, in 2-D.
#
# n: the number of points
# x, y: the coordinates of the points
# nE: the number of listed edges, at least 1
# list: the numbers of the edges to use
# edges: the 2 vertices of each edge
# pts: the coordinates of the vertices
# dist: the distance of each point, filled in place
function point_edge_distance_2d_kernel(n::Int64, x, y, nE::Int64, list, edges, pts, dist)
    for i = 1:n
        # The smallest squared distance so far. It is carried over the edges.
        best = 1.0e300
        for k = 1:nE
            e = list[k]
            a = edges[e, 1]
            b = edges[e, 2]
            ax = pts[a, 1]
            ay = pts[a, 2]
            ex = pts[b, 1] - ax
            ey = pts[b, 2] - ay
            # The closest point of the edge is at the fraction t, held between 0 and 1.
            t = max(0.0, min(1.0, ((x[i] - ax) * ex + (y[i] - ay) * ey) / max(ex * ex + ey * ey, 1.0e-300)))
            dx = x[i] - ax - t * ex
            dy = y[i] - ay - t * ey
            best = min(best, dx * dx + dy * dy)
        end
        dist[i] = sqrt(best)
    end
    return nothing
end

# box_face_deviation_3d_kernel(nF, list, faces, pts, cx, cy, cz, hx, hy, hz, dev)
#
# How far each listed face is from the surface of a box. The value is 0 when the face lies on one
# side of the box. A face that cuts off a corner or an edge of the box has a value above 0.
#
# nF: the number of listed faces
# list: the numbers of the faces
# faces: the 3 vertices of each face
# pts: the coordinates of the vertices
# cx, cy, cz: the center of the box
# hx, hy, hz: the half sizes of the box
# dev: the value of each listed face, filled in place
function box_face_deviation_3d_kernel(nF::Int64, list, faces, pts, cx, cy, cz, hx, hy, hz, dev)
    for i = 1:nF
        f = list[i]
        a = faces[f, 1]
        b = faces[f, 2]
        c = faces[f, 3]
        ax = pts[a, 1] - cx
        ay = pts[a, 2] - cy
        az = pts[a, 3] - cz
        bx = pts[b, 1] - cx
        by = pts[b, 2] - cy
        bz = pts[b, 3] - cz
        dx = pts[c, 1] - cx
        dy = pts[c, 2] - cy
        dz = pts[c, 3] - cz
        # The largest distance of the 3 vertices from each of the 6 planes. The nearest plane counts.
        onX = min(max(abs(ax - hx), abs(bx - hx), abs(dx - hx)), max(abs(ax + hx), abs(bx + hx), abs(dx + hx)))
        onY = min(max(abs(ay - hy), abs(by - hy), abs(dy - hy)), max(abs(ay + hy), abs(by + hy), abs(dy + hy)))
        onZ = min(max(abs(az - hz), abs(bz - hz), abs(dz - hz)), max(abs(az + hz), abs(bz + hz), abs(dz + hz)))
        # No vertex may lie outside the box.
        out = max(abs(ax) - hx, abs(bx) - hx, abs(dx) - hx, abs(ay) - hy, abs(by) - hy, abs(dy) - hy,
                  abs(az) - hz, abs(bz) - hz, abs(dz) - hz, 0.0)
        dev[i] = max(min(onX, onY, onZ), out)
    end
    return nothing
end

# cylinder_face_deviation_3d_kernel(nF, list, faces, pts, c1, c2, c3, a1, a2, a3, radius, halfLength, inner, dev)
#
# How far each listed face is from the surface of a cylinder. The value is 0 when the face lies on an
# end cap. It is 0 too when the vertices lie between the radius inner and the radius of the cylinder.
# A face that cuts off a rim goes from the inside of a cap to the side, so its value is above 0.
#
# nF: the number of listed faces
# list: the numbers of the faces
# faces: the 3 vertices of each face
# pts: the coordinates of the vertices
# c1, c2, c3: the center along the two directions across the axis and along the axis
# a1, a2, a3: the numbers of those directions, a3 for the axis
# radius, halfLength: the size of the cylinder
# inner: the smallest radius of a point on a flat facet of the side
# dev: the value of each listed face, filled in place
function cylinder_face_deviation_3d_kernel(nF::Int64, list, faces, pts, c1, c2, c3, a1::Int64, a2::Int64, a3::Int64, radius, halfLength, inner, dev)
    for i = 1:nF
        f = list[i]
        low = 0.0
        high = 0.0
        side = 0.0
        out = 0.0
        # The largest deviation over the 3 vertices of the face.
        for k = 1:3
            v = faces[f, k]
            r = sqrt((pts[v, a1] - c1)^2 + (pts[v, a2] - c2)^2)
            z = pts[v, a3] - c3
            low = max(low, abs(z + halfLength))
            high = max(high, abs(z - halfLength))
            side = max(side, inner - r)
            out = max(out, r - radius, abs(z) - halfLength)
        end
        dev[i] = max(min(low, high, side), out)
    end
    return nothing
end

# extrude_points_kernel(pts2, nV, nz, lz, out)
#
# Copy the points of a 2-D mesh to nz + 1 levels along z. Level k,
# counted from 0, holds the rows k nV + 1 to (k + 1) nV. Level 0 is at
# z = 0 and level nz is at z = lz.
#
# pts2: array of the 2-D points, x then y
# nV: number of 2-D points
# nz: number of equal steps along z
# lz: length of the extrusion along z
# out: nV (nz + 1)-by-3 output array
function extrude_points_kernel(pts2, nV, nz, lz, out)
    for idx = 1:nV * (nz + 1)
        k = div(idx - 1, nV)
        a = mod(idx - 1, nV) + 1
        out[idx, 1] = pts2[a, 1]
        out[idx, 2] = pts2[a, 2]
        # k / nz is 1 at the last level, so its z is lz with no rounding
        out[idx, 3] = lz * (k / nz)
    end
    return nothing
end

# extrude_cells_kernel(tri, key, nV, nC, nz, cells)
#
# Split the prisms of an extruded triangle mesh into tetrahedra, 3 for
# each prism. The points of one 2-D vertex form a column. The keys order
# the columns. For the columns a, b, d of a triangle in increasing order
# of their keys, with 0 for the lower end and 1 for the upper end of a
# prism, the tetrahedra are (a0, b0, d0, d1), (a0, b0, b1, d1) and
# (a0, a1, b1, d1). The diagonal of a side face of a prism then goes from
# the lower end of the column with the smaller key to the upper end of
# the other. It depends on the two columns only, so two prisms that share
# a side face split it in the same way. The orientation of the
# tetrahedra is not fixed here.
#
# tri: nC-by-3 cell-to-vertex array of the 2-D mesh, 1-based
# key: length-nV array. key[a] is m nV + a for a whole number m of 0 or more
# nV: number of 2-D points
# nC: number of 2-D cells
# nz: number of steps along z
# cells: 3 nC nz-by-4 output array. The prisms of step k of cell c are
#     the rows 3 (k nC + c) - 2 to 3 (k nC + c)
function extrude_cells_kernel(tri, key, nV, nC, nz, cells)
    for idx = 1:nC * nz
        k = div(idx - 1, nC)
        c = mod(idx - 1, nC) + 1
        i = tri[c, 1]
        j = tri[c, 2]
        m = tri[c, 3]
        keyI = key[i]
        keyJ = key[j]
        keyM = key[m]
        # sort the three keys, then take the column number out of each
        low = min(keyI, keyJ, keyM)
        high = max(keyI, keyJ, keyM)
        mid = keyI + keyJ + keyM - low - high
        a0 = k * nV + mod(low - 1, nV) + 1
        b0 = k * nV + mod(mid - 1, nV) + 1
        d0 = k * nV + mod(high - 1, nV) + 1
        a1 = a0 + nV
        b1 = b0 + nV
        d1 = d0 + nV
        r = 3 * idx - 2
        cells[r, 1] = a0
        cells[r, 2] = b0
        cells[r, 3] = d0
        cells[r, 4] = d1
        cells[r + 1, 1] = a0
        cells[r + 1, 2] = b0
        cells[r + 1, 3] = b1
        cells[r + 1, 4] = d1
        cells[r + 2, 1] = a0
        cells[r + 2, 2] = a1
        cells[r + 2, 3] = b1
        cells[r + 2, 4] = d1
    end
    return nothing
end

# extrude_markers_kernel(colMk, nV, nz, ptMk)
#
# Give the points of an extruded mesh their markers. A point takes the
# marker of its column. A point of a column with no marker takes the
# marker 5 on the level z = 0 and the marker 6 on the last level. The z
# direction is periodic, so the markers 5 and 6 never hide the marker of
# a side, a step or a body. The marker 0 means no marker.
#
# colMk: length-nV array with the marker of each column, in 3-D numbers
# nV: number of 2-D points
# nz: number of steps along z
# ptMk: length nV (nz + 1) output array
function extrude_markers_kernel(colMk, nV, nz, ptMk)
    for idx = 1:nV * (nz + 1)
        k = div(idx - 1, nV)
        a = mod(idx - 1, nV) + 1
        mk = colMk[a]
        if mk == 0
            if k == 0
                mk = 5
            end
            if k == nz
                mk = 6
            end
        end
        ptMk[idx] = mk
    end
    return nothing
end

# =====================================================================
# end of computing kernels
# =====================================================================

# =====================================================================
# shared driver code -- no package needed
# =====================================================================

# ── Exact predicates ─────────────────────────────────────────────────────
#
# The 2-D mesher needs two predicates: orient2d and incircle. Each one
# returns the exact sign as an Int. A plain Float64 test gives wrong
# signs on the collinear and cocircular vertices of a structured
# boundary. Each predicate has two stages. The filter stage computes the
# value in Float64 and compares it with an error bound. The exact stage
# computes the value with floating-point expansions.
#
# An expansion is a vector of Float64 values. The values do not overlap.
# They increase in magnitude. Their exact sum is the number that the
# expansion stands for. The sign of the number is the sign of the last
# value.

# The unit round-off of Float64 with round-to-nearest, 2^-53. The error
# bounds of the filtered predicates are small functions of it. The
# compiler folds each call to a number.
@inline _eps53() = 1.1102230246251565e-16
@inline _o2d_errbound() = (3.0 + 16.0 * _eps53()) * _eps53()
@inline _icc_errbound() = (10.0 + 96.0 * _eps53()) * _eps53()

# Return x and y such that x + y equals a + b exactly. x is the rounded sum.
@inline function _two_sum(a::Float64, b::Float64)
    x = a + b
    bv = x - a
    av = x - bv
    return x, (a - av) + (b - bv)
end

# Return x and y such that x + y equals a * b exactly. x is the rounded product.
@inline function _two_prod(a::Float64, b::Float64)
    x = a * b
    return x, fma(a, b, -x)
end

# Add one Float64 to an expansion. The result is an expansion.
function _exp_grow(e::Vector{Float64}, b::Float64)
    h = Float64[]
    q = b
    for ei in e
        q, hh = _two_sum(q, ei)
        hh != 0.0 && push!(h, hh)
    end
    (q != 0.0 || isempty(h)) && push!(h, q)
    return h
end

# Add two expansions.
function _exp_sum(e::Vector{Float64}, f::Vector{Float64})
    h = e
    for fi in f
        h = _exp_grow(h, fi)
    end
    return h
end

# Multiply an expansion by one Float64.
function _exp_scale(e::Vector{Float64}, b::Float64)
    h = Float64[]
    isempty(e) && return [0.0]
    q, hh = _two_prod(e[1], b)
    hh != 0.0 && push!(h, hh)
    for i in 2:length(e)
        t1, t0 = _two_prod(e[i], b)
        s, err = _two_sum(q, t0)
        err != 0.0 && push!(h, err)
        q, err2 = _two_sum(t1, s)
        err2 != 0.0 && push!(h, err2)
    end
    (q != 0.0 || isempty(h)) && push!(h, q)
    return h
end

# Multiply two expansions.
function _exp_mul(e::Vector{Float64}, f::Vector{Float64})
    h = Float64[0.0]
    for fj in f
        h = _exp_sum(h, _exp_scale(e, fj))
    end
    return h
end

# Return the expansion of a - b, exact.
function _exp_diff(a::Float64, b::Float64)
    x, y = _two_sum(a, -b)
    return y != 0.0 ? [y, x] : [x]
end

# Return the sign of an expansion as -1, 0, or 1.
function _exp_sign(e::Vector{Float64})
    s = e[end]
    return s > 0.0 ? 1 : (s < 0.0 ? -1 : 0)
end

# Exact stage of orient2d.
function _orient2d_exact(ax, ay, bx, by, cx, cy)
    acx = _exp_diff(ax, cx)
    bcy = _exp_diff(by, cy)
    acy = _exp_diff(ay, cy)
    bcx = _exp_diff(bx, cx)
    left = _exp_mul(acx, bcy)
    right = _exp_mul(acy, bcx)
    return _exp_sign(_exp_sum(left, -right))
end

# Return 1 if a, b, c turn counterclockwise, -1 if clockwise, and 0 if
# the three points are collinear.
function _orient2d(ax::Float64, ay::Float64, bx::Float64, by::Float64, cx::Float64, cy::Float64)
    detleft = (ax - cx) * (by - cy)
    detright = (ay - cy) * (bx - cx)
    # Both products are zero when one factor of each is exactly zero.
    # Then the determinant is exactly zero.
    if detleft == 0.0 && detright == 0.0
        return 0
    end
    det = detleft - detright
    errbound = _o2d_errbound() * (abs(detleft) + abs(detright))
    det > errbound && return 1
    -det > errbound && return -1
    return _orient2d_exact(ax, ay, bx, by, cx, cy)
end

# Exact stage of incircle.
function _incircle_exact(ax, ay, bx, by, cx, cy, dx, dy)
    adx = _exp_diff(ax, dx); ady = _exp_diff(ay, dy)
    bdx = _exp_diff(bx, dx); bdy = _exp_diff(by, dy)
    cdx = _exp_diff(cx, dx); cdy = _exp_diff(cy, dy)
    alift = _exp_sum(_exp_mul(adx, adx), _exp_mul(ady, ady))
    blift = _exp_sum(_exp_mul(bdx, bdx), _exp_mul(bdy, bdy))
    clift = _exp_sum(_exp_mul(cdx, cdx), _exp_mul(cdy, cdy))
    t1 = _exp_sum(_exp_mul(bdx, cdy), -_exp_mul(cdx, bdy))
    t2 = _exp_sum(_exp_mul(cdx, ady), -_exp_mul(adx, cdy))
    t3 = _exp_sum(_exp_mul(adx, bdy), -_exp_mul(bdx, ady))
    det = _exp_sum(_exp_sum(_exp_mul(alift, t1), _exp_mul(blift, t2)), _exp_mul(clift, t3))
    return _exp_sign(det)
end

# Return 1 if d lies strictly inside the circle through a, b, c. Return
# -1 if d lies strictly outside. Return 0 if d lies on the circle. The
# points a, b, c must turn counterclockwise.
function _incircle(ax::Float64, ay::Float64, bx::Float64, by::Float64, cx::Float64, cy::Float64, dx::Float64, dy::Float64)
    adx = ax - dx; ady = ay - dy
    bdx = bx - dx; bdy = by - dy
    cdx = cx - dx; cdy = cy - dy
    bdxcdy = bdx * cdy; cdxbdy = cdx * bdy
    cdxady = cdx * ady; adxcdy = adx * cdy
    adxbdy = adx * bdy; bdxady = bdx * ady
    alift = adx * adx + ady * ady
    blift = bdx * bdx + bdy * bdy
    clift = cdx * cdx + cdy * cdy
    det = alift * (bdxcdy - cdxbdy) + blift * (cdxady - adxcdy) + clift * (adxbdy - bdxady)
    permanent = (abs(bdxcdy) + abs(cdxbdy)) * alift +
                (abs(cdxady) + abs(adxcdy)) * blift +
                (abs(adxbdy) + abs(bdxady)) * clift
    errbound = _icc_errbound() * permanent
    det > errbound && return 1
    -det > errbound && return -1
    return _incircle_exact(ax, ay, bx, by, cx, cy, dx, dy)
end

# ── 3-D predicates ───────────────────────────────────────────────────────
#
# The 3-D mesher needs two more predicates: orient3d and insphere. Each
# one has the same two stages as the 2-D predicates. The sign convention
# matches the standard vertex order of a cell. The function _orient3d
# returns 1 when the determinant of (b - a, c - a, d - a) is positive.
# This is the sign of the signed volume of the cell (a, b, c, d). The
# function _insphere returns 1 when e lies strictly inside the sphere
# through a, b, c, d. The four points a, b, c, d must have a positive
# _orient3d.

@inline _o3d_errbound() = (7.0 + 56.0 * _eps53()) * _eps53()
@inline _isp_errbound() = (16.0 + 224.0 * _eps53()) * _eps53()

# Exact stage of orient3d. The function returns the sign of the
# determinant of (a - d, b - d, c - d). This is the opposite sign of the
# standard orientation.
function _orient3d_exact(ax, ay, az, bx, by, bz, cx, cy, cz, dx, dy, dz)
    adx = _exp_diff(ax, dx); ady = _exp_diff(ay, dy); adz = _exp_diff(az, dz)
    bdx = _exp_diff(bx, dx); bdy = _exp_diff(by, dy); bdz = _exp_diff(bz, dz)
    cdx = _exp_diff(cx, dx); cdy = _exp_diff(cy, dy); cdz = _exp_diff(cz, dz)
    t1 = _exp_sum(_exp_mul(bdx, cdy), -_exp_mul(cdx, bdy))
    t2 = _exp_sum(_exp_mul(cdx, ady), -_exp_mul(adx, cdy))
    t3 = _exp_sum(_exp_mul(adx, bdy), -_exp_mul(bdx, ady))
    det = _exp_sum(_exp_sum(_exp_mul(adz, t1), _exp_mul(bdz, t2)), _exp_mul(cdz, t3))
    return _exp_sign(det)
end

# Return 1 when the cell (a, b, c, d) has a positive volume. Return -1
# when it has a negative volume. Return 0 when the four points lie in
# one plane.
function _orient3d(ax::Float64, ay::Float64, az::Float64, bx::Float64, by::Float64, bz::Float64,
                   cx::Float64, cy::Float64, cz::Float64, dx::Float64, dy::Float64, dz::Float64)
    adx = ax - dx; ady = ay - dy; adz = az - dz
    bdx = bx - dx; bdy = by - dy; bdz = bz - dz
    cdx = cx - dx; cdy = cy - dy; cdz = cz - dz
    bdxcdy = bdx * cdy; cdxbdy = cdx * bdy
    cdxady = cdx * ady; adxcdy = adx * cdy
    adxbdy = adx * bdy; bdxady = bdx * ady
    det = adz * (bdxcdy - cdxbdy) + bdz * (cdxady - adxcdy) + cdz * (adxbdy - bdxady)
    permanent = (abs(bdxcdy) + abs(cdxbdy)) * abs(adz) +
                (abs(cdxady) + abs(adxcdy)) * abs(bdz) +
                (abs(adxbdy) + abs(bdxady)) * abs(cdz)
    errbound = _o3d_errbound() * permanent
    det > errbound && return -1
    -det > errbound && return 1
    return -_orient3d_exact(ax, ay, az, bx, by, bz, cx, cy, cz, dx, dy, dz)
end

# Exact stage of insphere. The function returns the sign of the
# determinant of Shewchuk. This sign is positive when e lies inside the
# sphere and (a, b, c, d) has a negative standard orientation.
function _insphere_exact(ax, ay, az, bx, by, bz, cx, cy, cz, dx, dy, dz, ex, ey, ez)
    aex = _exp_diff(ax, ex); aey = _exp_diff(ay, ey); aez = _exp_diff(az, ez)
    bex = _exp_diff(bx, ex); bey = _exp_diff(by, ey); bez = _exp_diff(bz, ez)
    cex = _exp_diff(cx, ex); cey = _exp_diff(cy, ey); cez = _exp_diff(cz, ez)
    dex = _exp_diff(dx, ex); dey = _exp_diff(dy, ey); dez = _exp_diff(dz, ez)
    ab = _exp_sum(_exp_mul(aex, bey), -_exp_mul(bex, aey))
    bc = _exp_sum(_exp_mul(bex, cey), -_exp_mul(cex, bey))
    cd = _exp_sum(_exp_mul(cex, dey), -_exp_mul(dex, cey))
    da = _exp_sum(_exp_mul(dex, aey), -_exp_mul(aex, dey))
    ac = _exp_sum(_exp_mul(aex, cey), -_exp_mul(cex, aey))
    bd = _exp_sum(_exp_mul(bex, dey), -_exp_mul(dex, bey))
    abc = _exp_sum(_exp_sum(_exp_mul(aez, bc), -_exp_mul(bez, ac)), _exp_mul(cez, ab))
    bcd = _exp_sum(_exp_sum(_exp_mul(bez, cd), -_exp_mul(cez, bd)), _exp_mul(dez, bc))
    cda = _exp_sum(_exp_sum(_exp_mul(cez, da), _exp_mul(dez, ac)), _exp_mul(aez, cd))
    dab = _exp_sum(_exp_sum(_exp_mul(dez, ab), _exp_mul(aez, bd)), _exp_mul(bez, da))
    alift = _exp_sum(_exp_sum(_exp_mul(aex, aex), _exp_mul(aey, aey)), _exp_mul(aez, aez))
    blift = _exp_sum(_exp_sum(_exp_mul(bex, bex), _exp_mul(bey, bey)), _exp_mul(bez, bez))
    clift = _exp_sum(_exp_sum(_exp_mul(cex, cex), _exp_mul(cey, cey)), _exp_mul(cez, cez))
    dlift = _exp_sum(_exp_sum(_exp_mul(dex, dex), _exp_mul(dey, dey)), _exp_mul(dez, dez))
    left = _exp_sum(_exp_mul(dlift, abc), -_exp_mul(clift, dab))
    right = _exp_sum(_exp_mul(blift, cda), -_exp_mul(alift, bcd))
    return _exp_sign(_exp_sum(left, right))
end

# Floating-point stage of the insphere test. Return 1 when e lies
# strictly inside the sphere through a, b, c, d. Return -1 when e lies
# strictly outside. Return 2 when the rounding error bound cannot decide.
function _insphere_fast(ax::Float64, ay::Float64, az::Float64, bx::Float64, by::Float64, bz::Float64,
                   cx::Float64, cy::Float64, cz::Float64, dx::Float64, dy::Float64, dz::Float64,
                   ex::Float64, ey::Float64, ez::Float64)
    aex = ax - ex; bex = bx - ex; cex = cx - ex; dex = dx - ex
    aey = ay - ey; bey = by - ey; cey = cy - ey; dey = dy - ey
    aez = az - ez; bez = bz - ez; cez = cz - ez; dez = dz - ez
    aexbey = aex * bey; bexaey = bex * aey; ab = aexbey - bexaey
    bexcey = bex * cey; cexbey = cex * bey; bc = bexcey - cexbey
    cexdey = cex * dey; dexcey = dex * cey; cd = cexdey - dexcey
    dexaey = dex * aey; aexdey = aex * dey; da = dexaey - aexdey
    aexcey = aex * cey; cexaey = cex * aey; ac = aexcey - cexaey
    bexdey = bex * dey; dexbey = dex * bey; bd = bexdey - dexbey
    abc = aez * bc - bez * ac + cez * ab
    bcd = bez * cd - cez * bd + dez * bc
    cda = cez * da + dez * ac + aez * cd
    dab = dez * ab + aez * bd + bez * da
    alift = aex * aex + aey * aey + aez * aez
    blift = bex * bex + bey * bey + bez * bez
    clift = cex * cex + cey * cey + cez * cez
    dlift = dex * dex + dey * dey + dez * dez
    det = (dlift * abc - clift * dab) + (blift * cda - alift * bcd)
    permanent = ((abs(cexdey) + abs(dexcey)) * abs(bez) +
                 (abs(dexbey) + abs(bexdey)) * abs(cez) +
                 (abs(bexcey) + abs(cexbey)) * abs(dez)) * alift +
                ((abs(dexaey) + abs(aexdey)) * abs(cez) +
                 (abs(aexcey) + abs(cexaey)) * abs(dez) +
                 (abs(cexdey) + abs(dexcey)) * abs(aez)) * blift +
                ((abs(aexbey) + abs(bexaey)) * abs(dez) +
                 (abs(bexdey) + abs(dexbey)) * abs(aez) +
                 (abs(dexaey) + abs(aexdey)) * abs(bez)) * clift +
                ((abs(bexcey) + abs(cexbey)) * abs(aez) +
                 (abs(cexaey) + abs(aexcey)) * abs(bez) +
                 (abs(aexbey) + abs(bexaey)) * abs(cez)) * dlift
    errbound = _isp_errbound() * permanent
    det > errbound && return -1
    -det > errbound && return 1
    return 2
end

# Return 1 when e lies strictly inside the sphere through a, b, c, d.
# Return -1 when e lies strictly outside. Return 0 when e lies on the
# sphere. The cell (a, b, c, d) must have a positive volume.
function _insphere(ax::Float64, ay::Float64, az::Float64, bx::Float64, by::Float64, bz::Float64,
                   cx::Float64, cy::Float64, cz::Float64, dx::Float64, dy::Float64, dz::Float64,
                   ex::Float64, ey::Float64, ez::Float64)
    s = _insphere_fast(ax, ay, az, bx, by, bz, cx, cy, cz, dx, dy, dz, ex, ey, ez)
    s != 2 && return s
    return -_insphere_exact(ax, ay, az, bx, by, bz, cx, cy, cz, dx, dy, dz, ex, ey, ez)
end

# ── Queue ────────────────────────────────────────────────────────────────

# A first-in first-out queue of Int values. The queue is a NamedTuple.
# The field items holds the values. The field head is a Ref that holds
# the index of the front value.
function _new_queue()
    return (items = Int[], head = Ref(1))
end
_qpush!(q::NamedTuple, x::Int) = push!(q.items, x)
_qempty(q::NamedTuple) = q.head[] > length(q.items)
function _qpop!(q::NamedTuple)
    x = q.items[q.head[]]
    q.head[] += 1
    # Remove the consumed front part when it becomes large.
    if q.head[] > 100000 && 2 * q.head[] > length(q.items)
        deleteat!(q.items, 1:q.head[] - 1)
        q.head[] = 1
    end
    return x
end

# Return a copy of A with newRows rows. The first rows hold the old values.
function _grow_matrix(A::Matrix{Int}, newRows::Int)
    B = zeros(Int, newRows, size(A, 2))
    B[1:size(A, 1), :] = A
    return B
end

# ── Edges, cell-to-edge, vertex-to-cell ──────────────────────────────────
#
# These functions are ordinary driver code, not kernels. They sort and
# count integer keys. This is not the fixed-shape loop style of
# skill-stade. The edge numbers that they store are 0-based. The cell
# numbers and vertex numbers are 1-based. The order of the edges is the
# order in which they first appear when the loop goes over the cells,
# then over the local edges. One loop serves a triangle (3 vertices per
# cell) and a tetrahedron (4 vertices per cell).

# Build the edge-to-vertex array and the cell-to-edge array of a mesh of
# triangles (dim 2) or of tetrahedra (dim 3).
#
# Method, with m = nLocal * nCells pairs of a cell and a local edge:
# 1. Each pair has a position p = nLocal * (cell - 1) + local edge. The
#    pair goes into the bucket of the lower vertex of its edge. One pass
#    counts the bucket sizes. A second pass fills the buckets with the
#    key (higher vertex, p) packed in one integer.
# 2. In a bucket, the pairs are sorted by the key (higher vertex, p). A
#    run of equal higher vertices is one edge, and the first pair of the
#    run has the lowest p. That p is the first appearance of the edge.
# 3. The number of an edge is the count of first appearances up to its p,
#    minus 1. This is the order in which the edges first appear.
# The work is O(m) plus the sorts of the buckets, which are short. The
# vertex numbers must be less than 2^31 and m less than 2^32.
function _build_edge_registry(cells::Matrix{Int}, dim::Int)
    localEdges = dim == 2 ? _tri_local_edges() : _tet_local_edges()
    nLocal = length(localEdges)
    nC = size(cells, 1)
    m = nLocal * nC
    mask = 0xffffffff
    nV = m == 0 ? 0 : maximum(cells)
    # The keys pack a vertex number below 2^31 and a position below 2^32 in one integer.
    nV < 2^31 || error("the mesh has $nV vertices. The edge keys allow fewer than 2^31 vertices")
    m < 2^32 || error("the mesh has $nC cells. The edge keys allow fewer than $(2^32 ÷ nLocal) cells")
    # Count the pairs of each bucket, then find the first slot of each bucket.
    # The loops run over the columns of cells, which is the fast order for
    # a column-major matrix. Two passes (count, then fill) need no array
    # for the lower and higher vertex of each pair. This saves memory.
    start = zeros(Int, nV + 1)
    for li in 1:nLocal
        a, b = localEdges[li]
        for c in 1:nC
            va = cells[c, a]
            vb = cells[c, b]
            start[min(va, vb) + 1] += 1
        end
    end
    start[1] = 1
    for v in 1:nV
        start[v + 1] += start[v]
    end
    # Fill the buckets. The order inside a bucket does not matter, because
    # the sort below puts it right.
    slot = start[1:nV]
    skeys = Vector{Int}(undef, m)
    for li in 1:nLocal
        a, b = localEdges[li]
        for c in 1:nC
            va = cells[c, a]
            vb = cells[c, b]
            v = min(va, vb)
            skeys[slot[v]] = (max(va, vb) << 32) | (nLocal * (c - 1) + li)
            slot[v] += 1
        end
    end
    # Sort each bucket by (higher vertex, p). Mark the first pair of each
    # edge in rank at the position p of that pair.
    rank = zeros(Int, m)
    nE = 0
    for v in 1:nV
        first = start[v]
        last = start[v + 1] - 1
        first < last && sort!(view(skeys, first:last))
        for k in first:last
            if k == first || (skeys[k] >> 32) != (skeys[k - 1] >> 32)
                nE += 1
                rank[skeys[k] & mask] = 1
            end
        end
    end
    # Running sum in place: rank[p] is now the number of the edge that first
    # appears at p, plus 1.
    for p in 2:m
        rank[p] += rank[p - 1]
    end
    edges = Matrix{Int}(undef, nE, 2)
    c2e = Matrix{Int}(undef, nC, nLocal)
    for v in 1:nV
        first = start[v]
        cur = -1
        for k in first:start[v + 1] - 1
            key = skeys[k]
            p = key & mask
            if k == first || (key >> 32) != (skeys[k - 1] >> 32)
                cur = rank[p] - 1
                edges[cur + 1, 1] = v
                edges[cur + 1, 2] = key >> 32
            end
            c = div(p - 1, nLocal) + 1
            c2e[c, p - nLocal * (c - 1)] = cur
        end
    end
    return edges, c2e
end

# Build the vertex-to-cell lists in compressed form. The function counts
# the cells of each vertex, then fills one flat array. The stored cell
# numbers are 0-based, to match the HDF5 file.
function _vertex_to_cell(nPts::Int, cells::Matrix{Int})
    counts = zeros(Int, nPts)
    for c in 1:size(cells, 1), k in 1:size(cells, 2)
        counts[cells[c, k]] += 1
    end
    offsets = zeros(Int, nPts + 1)
    for i in 1:nPts
        offsets[i + 1] = offsets[i] + counts[i]
    end
    fill = copy(offsets[1:nPts])
    indices = Vector{Int}(undef, offsets[nPts + 1])
    for c in 1:size(cells, 1), k in 1:size(cells, 2)
        v = cells[c, k]
        fill[v] += 1
        indices[fill[v]] = c - 1
    end
    return offsets, indices
end

# =====================================================================
# 2-D mesher core -- driver code, no package needed
# =====================================================================

# ── The mesher state ───────────────────────────────────────────────
#
# Local vertex i of a cell is opposite to local edge i. Local edge i
# joins local vertices i+1 and i+2, counting around 1, 2, 3. The cell
# lists its vertices in counterclockwise order.
#   cellV[c, i]  vertex number of local vertex i
#   cellN[c, i]  neighbor cell across local edge i. 0 means none.
#   cellS[c, i]  segment number on local edge i. 0 means none.
#   cellIn[c]    1 if the cell is in the domain, 0 if not
# The vertices 1, 2, 3 are the corners of the bounding triangle.

# Return a new, empty mesher with room for the given counts. The mesher is a
# NamedTuple. A field that the code rebinds later is a Ref. Read it as
# M.name[] and set it as M.name[] = value.
function _new_mesher2(capV::Int, capC::Int, capS::Int, maxVertices::Int)
    return (
        obsTouch = Ref{Vector{Int}}(Int[]),
        nV = Ref{Int}(0),
        nC = Ref{Int}(0),
        nS = Ref{Int}(0),
        capV = Ref{Int}(capV),
        capC = Ref{Int}(capC),
        capS = Ref{Int}(capS),
        maxVertices = maxVertices,
        vx = zeros(Float64, capV),
        vy = zeros(Float64, capV),
        vCell = zeros(Int, capV),
        tmpStart = zeros(Int, capV),
        lastVertex = Ref{Int}(0),
        cellV = Ref{Matrix{Int}}(zeros(Int, capC, 3)),
        cellN = Ref{Matrix{Int}}(zeros(Int, capC, 3)),
        cellS = Ref{Matrix{Int}}(zeros(Int, capC, 3)),
        cellAlive = zeros(Int, capC),
        cellIn = zeros(Int, capC),
        cellMark = zeros(Int, capC),
        freeCells = Int[],
        segV = Ref{Matrix{Int}}(zeros(Int, capS, 2)),
        segMate = zeros(Int, capS),
        segCurve = zeros(Int, capS),
        segAxis = zeros(Int, capS),
        segAlive = zeros(Int, capS),
        obsKind = Ref{Vector{Int}}(Int[]),
        obsCx = Ref{Vector{Float64}}(Float64[]),
        obsCy = Ref{Vector{Float64}}(Float64[]),
        obsHx = Ref{Vector{Float64}}(Float64[]),
        obsHy = Ref{Vector{Float64}}(Float64[]),
        polyStart = Ref{Vector{Int}}(Int[1]),
        polyX = Ref{Vector{Float64}}(Float64[]),
        polyY = Ref{Vector{Float64}}(Float64[]),
        apexList = Ref{Vector{Int}}(Int[]),
        nObs = Ref{Int}(0),
        hMax = Ref{Float64}(1.0),
        hObs = Ref{Float64}(1.0),
        boxLo = Ref{Matrix{Float64}}(zeros(0, 2)),
        boxHi = Ref{Matrix{Float64}}(zeros(0, 2)),
        boxSize = Ref{Vector{Float64}}(Float64[]),
        stepL = Ref{Float64}(0.0),
        stepH = Ref{Float64}(0.0),
        grading = Ref{Float64}(0.0),
        ratioBound = Ref{Float64}(1.0),
        doBad = Ref{Bool}(false),
        stamp = Ref{Int}(0),
        cav = Int[],
        stack = Int[],
        viol = Int[],
        newCells = Int[],
        qA = _new_queue(),
        qB = _new_queue(),
        wSeg = Int[],
        wCell = Int[],
        wFlag = Int[],
        wTx = Float64[],
        wTy = Float64[],
        ccx = Float64[],
        ccy = Float64[],
        ccR = Float64[],
        hAt = Float64[],
        ratio = Float64[],
        sizeRatio = Float64[],
        iterLimit = 100 * maxVertices + 10_000_000,
    )
end


# Make sure the work arrays of the kernels hold at least n entries.
function _ws2!(M::NamedTuple, n::Int)
    if length(M.wSeg) < n
        m = max(n, 2 * length(M.wSeg), 64)
        resize!(M.wSeg, m); resize!(M.wCell, m); resize!(M.wFlag, m)
        resize!(M.wTx, m); resize!(M.wTy, m)
        resize!(M.ccx, m); resize!(M.ccy, m); resize!(M.ccR, m)
        resize!(M.hAt, m); resize!(M.ratio, m); resize!(M.sizeRatio, m)
    end
    return nothing
end

# Add one vertex. Return its number.
function _add_vertex2!(M::NamedTuple, x::Float64, y::Float64)
    if M.nV[] - 3 >= M.maxVertices
        error("the mesh needs more than max_vertices = $(M.maxVertices) vertices. " *
              "Increase mesh_size or increase max_vertices.")
    end
    M.nV[] += 1
    if M.nV[] > M.capV[]
        M.capV[] = 2 * M.capV[]
        resize!(M.vx, M.capV[]); resize!(M.vy, M.capV[])
        resize!(M.vCell, M.capV[]); resize!(M.tmpStart, M.capV[])
    end
    M.vx[M.nV[]] = x
    M.vy[M.nV[]] = y
    M.vCell[M.nV[]] = 0
    return M.nV[]
end

# Take one cell slot. Reuse a free slot if one exists.
function _alloc_cell2!(M::NamedTuple)
    if !isempty(M.freeCells)
        c = pop!(M.freeCells)
    else
        M.nC[] += 1
        if M.nC[] > M.capC[]
            newCap = 2 * M.capC[]
            M.cellV[] = _grow_matrix(M.cellV[], newCap)
            M.cellN[] = _grow_matrix(M.cellN[], newCap)
            M.cellS[] = _grow_matrix(M.cellS[], newCap)
            resize!(M.cellAlive, newCap)
            resize!(M.cellIn, newCap)
            resize!(M.cellMark, newCap)
            M.capC[] = newCap
        end
        c = M.nC[]
    end
    M.cellAlive[c] = 1
    M.cellIn[c] = 1
    M.cellMark[c] = 0
    for i in 1:3
        M.cellN[][c, i] = 0
        M.cellS[][c, i] = 0
    end
    return c
end

# Add one segment from vertex a to vertex b. Return its number.
function _add_segment2!(M::NamedTuple, a::Int, b::Int, curve::Int, axis::Int)
    M.nS[] += 1
    if M.nS[] > M.capS[]
        newCap = 2 * M.capS[]
        M.segV[] = _grow_matrix(M.segV[], newCap)
        resize!(M.segMate, newCap); resize!(M.segCurve, newCap)
        resize!(M.segAxis, newCap); resize!(M.segAlive, newCap)
        M.capS[] = newCap
    end
    s = M.nS[]
    M.segV[][s, 1] = a
    M.segV[][s, 2] = b
    M.segMate[s] = 0
    M.segCurve[s] = curve
    M.segAxis[s] = axis
    M.segAlive[s] = 1
    return s
end

# Return the local index of the neighbor slot of cell n that points to cell c.
function _slot_of2(M::NamedTuple, n::Int, c::Int)
    for j in 1:3
        M.cellN[][n, j] == c && return j
    end
    error("internal error: the cell adjacency is broken")
end

# ── Point location ───────────────────────────────────────────────────────

# Walk from cell start to the cell that holds the point (x, y). The walk
# crosses an edge when the point lies on the other side of that edge.
# Return a code and a number.
#   1, c   the point lies in cell c or on its boundary
#   2, s   the walk reached an edge of segment s and stopAtSeg is true
#   3, v   the point equals vertex v
#   4, 0   the point lies outside the bounding triangle
function _locate2(M::NamedTuple, x::Float64, y::Float64, start::Int, stopAtSeg::Bool)
    c = start
    steps = 0
    limit = 10 * M.nC[] + 1000
    while true
        steps += 1
        steps > limit && error("internal error: point location does not end")
        moved = false
        for k in 0:2
            i = mod(steps + k, 3) + 1
            u = M.cellV[][c, i % 3 + 1]
            w = M.cellV[][c, (i + 1) % 3 + 1]
            if _orient2d(M.vx[u], M.vy[u], M.vx[w], M.vy[w], x, y) < 0
                n = M.cellN[][c, i]
                n == 0 && return 4, 0
                if stopAtSeg && M.cellS[][c, i] != 0
                    return 2, M.cellS[][c, i]
                end
                c = n
                moved = true
                break
            end
        end
        if !moved
            for i in 1:3
                v = M.cellV[][c, i]
                if M.vx[v] == x && M.vy[v] == y
                    return 3, v
                end
            end
            return 1, c
        end
    end
end

# Find the edge from vertex a to vertex b. Return the cell and the local
# edge index. Return 0, 0 when the edge does not exist.
function _find_edge2(M::NamedTuple, a::Int, b::Int)
    c0 = M.vCell[a]
    c0 == 0 && return 0, 0
    c = c0
    while true
        k = M.cellV[][c, 1] == a ? 1 : (M.cellV[][c, 2] == a ? 2 : 3)
        # Edge (a, u) is opposite the third vertex of the cell.
        if M.cellV[][c, k % 3 + 1] == b
            return c, (k + 1) % 3 + 1
        end
        # Edge (w, a) is opposite the second vertex of the cell.
        if M.cellV[][c, (k + 1) % 3 + 1] == b
            return c, k % 3 + 1
        end
        # Turn counterclockwise around a, across the edge (w, a).
        c = M.cellN[][c, k % 3 + 1]
        (c == 0 || c == c0) && return 0, 0
    end
end

# Set the segment number on both sides of the edge of segment s. Return
# false when the edge does not exist.
function _mark_segment2!(M::NamedTuple, s::Int)
    c, i = _find_edge2(M, M.segV[][s, 1], M.segV[][s, 2])
    c == 0 && return false
    M.cellS[][c, i] = s
    n = M.cellN[][c, i]
    if n != 0
        M.cellS[][n, _slot_of2(M, n, c)] = s
    end
    return true
end

# ── Insertion of one vertex (Bowyer-Watson) ──────────────────────────────

# Return the sign of the incircle test of cell c and the point (x, y).
function _incircle_cell2(M::NamedTuple, c::Int, x::Float64, y::Float64)
    a = M.cellV[][c, 1]; b = M.cellV[][c, 2]; d = M.cellV[][c, 3]
    return _incircle(M.vx[a], M.vy[a], M.vx[b], M.vy[b], M.vx[d], M.vy[d], x, y)
end

# Find the cavity of the point (x, y). The cavity is the set of cells
# whose circumcircle holds the point strictly. The function fills M.cav.
# mode 0: plain insertion. The function never rejects.
# mode 1: insertion of a circumcenter. The function rejects in two
#   cases. A segment lies inside the cavity. Or the point encroaches on
#   a segment on the cavity boundary.
# mode 2: insertion of the split point of segment splitSeg. The function
#   rejects when a segment other than splitSeg lies inside the cavity.
# A rejection returns 1. M.viol then holds the segments to split first.
# A success returns 0.
function _cavity2!(M::NamedTuple, x::Float64, y::Float64, c0::Int, mode::Int, splitSeg::Int)
    empty!(M.viol)
    empty!(M.cav)
    empty!(M.stack)
    M.stamp[] += 1
    st = M.stamp[]
    push!(M.cav, c0)
    push!(M.stack, c0)
    M.cellMark[c0] = st
    while !isempty(M.stack)
        c = pop!(M.stack)
        for i in 1:3
            n = M.cellN[][c, i]
            n == 0 && continue
            mk = M.cellMark[n]
            if mk != st && mk != -st
                if _incircle_cell2(M, n, x, y) > 0
                    M.cellMark[n] = st
                    push!(M.cav, n)
                    push!(M.stack, n)
                    mk = st
                else
                    M.cellMark[n] = -st
                    mk = -st
                end
            end
            # A segment between two cells of the cavity would disappear.
            if mk == st
                s = M.cellS[][c, i]
                if s != 0 && (mode == 1 || (mode == 2 && s != splitSeg))
                    push!(M.viol, s)
                end
            end
        end
    end
    if mode == 1
        # Test the segments on the cavity boundary for encroachment.
        nb = 0
        for c in M.cav
            for i in 1:3
                s = M.cellS[][c, i]
                s == 0 && continue
                n = M.cellN[][c, i]
                if n == 0 || M.cellMark[n] != st
                    nb += 1
                    _ws2!(M, nb)
                    M.wSeg[nb] = s
                    M.wTx[nb] = x
                    M.wTy[nb] = y
                end
            end
        end
        if nb > 0
            segment_encroach_2d_kernel(M.segV[], M.vx, M.vy, M.wSeg, M.wTx, M.wTy, nb, M.wFlag)
            for k in 1:nb
                M.wFlag[k] == 1 && push!(M.viol, M.wSeg[k])
            end
        end
    end
    return isempty(M.viol) ? 0 : 1
end

# Replace the cavity in M.cav by a fan of new cells around a new vertex
# at (x, y). The new cells are in M.newCells. A new cell keeps the
# in-domain flag of the cavity cell that it replaces. One case differs.
# The edge of the segment splitSeg can lie on the cavity boundary. This
# happens when the split point lies slightly off the old edge. The new
# cell next to that edge then takes the flag of the cell on the other
# side of the old edge. The old edge stops being a segment.
function _commit2!(M::NamedTuple, x::Float64, y::Float64, splitSeg::Int)
    st = M.stamp[]
    v = _add_vertex2!(M, x, y)
    empty!(M.newCells)
    for c in M.cav
        for i in 1:3
            n = M.cellN[][c, i]
            if n != 0 && M.cellMark[n] == st
                continue
            end
            a = M.cellV[][c, i % 3 + 1]
            b = M.cellV[][c, (i + 1) % 3 + 1]
            s = M.cellS[][c, i]
            flag = M.cellIn[c]
            slot = n == 0 ? 0 : _slot_of2(M, n, c)
            if s != 0 && s == splitSeg
                s = 0
                if n != 0
                    flag = M.cellIn[n]
                    M.cellS[][n, slot] = 0
                end
            end
            nc = _alloc_cell2!(M)
            M.cellV[][nc, 1] = v
            M.cellV[][nc, 2] = a
            M.cellV[][nc, 3] = b
            M.cellN[][nc, 1] = n
            M.cellS[][nc, 1] = s
            M.cellIn[nc] = flag
            if n != 0
                M.cellN[][n, slot] = nc
            end
            M.tmpStart[a] = nc
            push!(M.newCells, nc)
        end
    end
    # Link the new cells to each other around the new vertex.
    for nc in M.newCells
        b = M.cellV[][nc, 3]
        t = M.tmpStart[b]
        M.cellN[][nc, 2] = t
        M.cellN[][t, 3] = nc
    end
    for nc in M.newCells
        M.vCell[M.cellV[][nc, 1]] = nc
        M.vCell[M.cellV[][nc, 2]] = nc
        M.vCell[M.cellV[][nc, 3]] = nc
    end
    for c in M.cav
        M.cellAlive[c] = 0
        push!(M.freeCells, c)
    end
    M.lastVertex[] = v
    return v
end

# Locate the point and find its cavity. Do not change the mesh. Return 0
# when the insertion can happen and 1 when it cannot. In the second case
# M.viol holds the segments to split first. The cell number of the
# located cell is in M.stack[1] only during the call.
function _dry_run2!(M::NamedTuple, x::Float64, y::Float64, start::Int, mode::Int, splitSeg::Int)
    code, id = _locate2(M, x, y, start, mode == 1)
    if code == 2
        empty!(M.viol)
        push!(M.viol, id)
        return 1
    elseif code == 3
        error("two vertices coincide at ($x, $y). Increase mesh_size or check the obstacles.")
    elseif code == 4
        error("internal error: a vertex lies outside the bounding triangle")
    end
    return _cavity2!(M, x, y, id, mode, splitSeg)
end

# Insert the vertex (x, y). Return 0 on success and 1 on rejection. The
# new vertex number is M.lastVertex after a success.
function _insert2!(M::NamedTuple, x::Float64, y::Float64, start::Int, mode::Int, splitSeg::Int)
    _dry_run2!(M, x, y, start, mode, splitSeg) != 0 && return 1
    _commit2!(M, x, y, splitSeg)
    return 0
end

# ── Scan new cells for work ──────────────────────────────────────────────

# Examine the cells ids[1:n]. Queue each segment that an apex vertex
# encroaches on. When M.doBad is true, queue each cell in the domain
# that is too large or has an angle that is too small.
function _scan_cells2!(M::NamedTuple, ids::Vector{Int}, n::Int)
    nPair = 0
    for k in 1:n
        c = ids[k]
        for i in 1:3
            s = M.cellS[][c, i]
            if s != 0
                nPair += 1
                _ws2!(M, nPair)
                apex = M.cellV[][c, i]
                M.wSeg[nPair] = s
                M.wTx[nPair] = M.vx[apex]
                M.wTy[nPair] = M.vy[apex]
            end
        end
    end
    if nPair > 0
        segment_encroach_2d_kernel(M.segV[], M.vx, M.vy, M.wSeg, M.wTx, M.wTy, nPair, M.wFlag)
        for k in 1:nPair
            M.wFlag[k] == 1 && _qpush!(M.qA, 2 * M.wSeg[k])
        end
    end
    if M.doBad[]
        nIn = 0
        for k in 1:n
            c = ids[k]
            if M.cellAlive[c] == 1 && M.cellIn[c] == 1
                nIn += 1
                _ws2!(M, nIn)
                M.wCell[nIn] = c
            end
        end
        if nIn > 0
            _bad_cells2!(M, nIn, true)
        end
    end
    return nothing
end

# Compute the quality of the cells M.wCell[1:n]. Queue the bad cells
# when push is true. Return the number of bad cells.
function _bad_cells2!(M::NamedTuple, n::Int, push::Bool)
    cell_circumcenter_2d_kernel(M.cellV[], M.vx, M.vy, M.wCell, n, M.ccx, M.ccy, M.ccR)
    size_field_2d_kernel(M.ccx, M.ccy, n, M.obsKind[], M.obsCx[], M.obsCy[], M.obsHx[], M.obsHy[],
                         M.polyStart[], M.polyX[], M.polyY[], M.nObs[], M.stepL[], M.stepH[], M.hMax[], M.hObs[], M.grading[], M.hAt)
    if !isempty(M.boxSize[])
        size_box_2d_kernel(M.ccx, M.ccy, n, M.boxLo[], M.boxHi[], M.boxSize[], length(M.boxSize[]), M.grading[], M.hAt)
    end
    cell_quality_2d_kernel(M.cellV[], M.vx, M.vy, M.wCell, n, M.ccR, M.hAt, M.ratio, M.sizeRatio)
    nBad = 0
    hasApex = !isempty(M.apexList[])
    for k in 1:n
        if M.ratio[k] > M.ratioBound[] || M.sizeRatio[k] > 1.0
            # A cell at an acute tip can have a bad ratio that no refinement removes.
            # It stays when only its ratio is bad and its shortest edge joins the two sides of the tip.
            if hasApex && M.sizeRatio[k] <= 1.0 && _tip_cell2(M, M.wCell[k])
                continue
            end
            nBad += 1
            push && _qpush!(M.qB, M.wCell[k])
        end
    end
    return nBad
end

# Return true when the shortest edge of cell c joins two vertices at equal
# distance from a tip. The angle at the tip must be below 60 degrees.
# Refinement cannot improve such a cell.
function _tip_cell2(M::NamedTuple, c::Int)
    bestL = Inf; u = 0; w = 0
    for (i, j) in ((1, 2), (2, 3), (3, 1))
        a = M.cellV[][c, i]; b = M.cellV[][c, j]
        len = hypot(M.vx[a] - M.vx[b], M.vy[a] - M.vy[b])
        if len < bestL
            bestL = len; u = a; w = b
        end
    end
    for t in M.apexList[]
        du = hypot(M.vx[u] - M.vx[t], M.vy[u] - M.vy[t])
        dw = hypot(M.vx[w] - M.vx[t], M.vy[w] - M.vy[t])
        (u == t || w == t) && continue
        abs(du - dw) <= 1.0e-6 * max(du, dw) || continue
        c1 = ((M.vx[u] - M.vx[t]) * (M.vx[w] - M.vx[t]) + (M.vy[u] - M.vy[t]) * (M.vy[w] - M.vy[t])) / (du * dw)
        c1 > cos(pi / 3.0) && return true
    end
    return false
end

# ── Segments ─────────────────────────────────────────────────────────────

# Return true when a vertex encroaches on segment s. Test the apex
# vertex of each of the two cells next to the segment.
function _segment_encroached2(M::NamedTuple, s::Int)
    c, i = _find_edge2(M, M.segV[][s, 1], M.segV[][s, 2])
    c == 0 && return false
    _ws2!(M, 2)
    nPair = 1
    M.wSeg[1] = s
    M.wTx[1] = M.vx[M.cellV[][c, i]]
    M.wTy[1] = M.vy[M.cellV[][c, i]]
    n = M.cellN[][c, i]
    if n != 0
        nPair = 2
        apex = M.cellV[][n, _slot_of2(M, n, c)]
        M.wSeg[2] = s
        M.wTx[2] = M.vx[apex]
        M.wTy[2] = M.vy[apex]
    end
    segment_encroach_2d_kernel(M.segV[], M.vx, M.vy, M.wSeg, M.wTx, M.wTy, nPair, M.wFlag)
    return M.wFlag[1] == 1 || (nPair == 2 && M.wFlag[2] == 1)
end

# Return a cell to start a walk toward a point on segment s.
function _start_cell2(M::NamedTuple, s::Int)
    a = M.segV[][s, 1]
    c, _ = _find_edge2(M, a, M.segV[][s, 2])
    return c != 0 ? c : M.vCell[a]
end

# Return the coordinate of vertex v along the axis of a periodic pair.
# Axis 1 means x. Axis 2 means y.
_along(M::NamedTuple, v::Int, axis::Int) = axis == 1 ? M.vx[v] : M.vy[v]

# Split segment s at the point (px, py). The first half keeps the number
# s. The second half gets a new number. Return the number of the second
# half. The function inserts the vertex, then sets the segment flags on
# the edges, then scans the new cells.
function _split_commit2!(M::NamedTuple, s::Int, px::Float64, py::Float64)
    a = M.segV[][s, 1]
    b = M.segV[][s, 2]
    start = _start_cell2(M, s)
    _insert2!(M, px, py, start, 2, s) != 0 &&
        error("internal error: a split insertion failed after a successful dry run")
    v = M.lastVertex[]
    sB = _add_segment2!(M, v, b, M.segCurve[s], M.segAxis[s])
    M.segV[][s, 2] = v
    foundA, foundB = _mark_halves2!(M, v, a, b, s, sB)
    # A half that is not an edge yet returns to the queue. The entry is forced.
    foundA || _qpush!(M.qA, 2 * s + 1)
    foundB || _qpush!(M.qA, 2 * sB + 1)
    _scan_cells2!(M, M.newCells, length(M.newCells))
    return sB
end

# Set the segment numbers sA and sB on the new edges that join the new
# vertex v to the old ends a and b. Return whether each edge exists.
function _mark_halves2!(M::NamedTuple, v::Int, a::Int, b::Int, sA::Int, sB::Int)
    foundA = false
    foundB = false
    for nc in M.newCells
        x = M.cellV[][nc, 2]
        y = M.cellV[][nc, 3]
        # Local edge 3 joins v and x. Local edge 2 joins y and v.
        if x == a
            M.cellS[][nc, 3] = sA; foundA = true
        elseif x == b
            M.cellS[][nc, 3] = sB; foundB = true
        end
        if y == a
            M.cellS[][nc, 2] = sA; foundA = true
        elseif y == b
            M.cellS[][nc, 2] = sB; foundB = true
        end
    end
    return foundA, foundB
end

# Process one entry of queue A. The entry is 2*s + force. A forced
# entry always splits. An entry that is not forced splits only when a
# vertex still encroaches on the segment, or when the segment is not
# an edge.
function _process_segment2!(M::NamedTuple, item::Int)
    s = div(item, 2)
    force = mod(item, 2)
    M.segAlive[s] == 1 || return nothing
    present = _mark_segment2!(M, s)
    if present && force == 0 && !_segment_encroached2(M, s)
        return nothing
    end
    # Compute the split point of segment s, and of its mate when it has one.
    _ws2!(M, 2)
    M.wSeg[1] = s
    segment_split_point_2d_kernel(M.segV[], M.segCurve, M.vx, M.vy, M.obsCx[], M.obsCy[], M.obsHx[], M.apexList[], length(M.apexList[]), M.wSeg, 1, M.wTx, M.wTy)
    px = M.wTx[1]
    py = M.wTy[1]
    m = M.segMate[s]
    hasMate = m != 0 && M.segAlive[m] == 1
    qx = 0.0
    qy = 0.0
    if hasMate
        mv = M.segV[][m, 1]
        if M.segAxis[s] == 1
            qx = px
            qy = M.vy[mv]
        else
            qx = M.vx[mv]
            qy = py
        end
    end
    # Test both insertions before the first one changes the mesh.
    viol = Int[]
    code = _dry_run2!(M, px, py, _start_cell2(M, s), 2, s)
    append!(viol, M.viol)
    if hasMate
        code2 = _dry_run2!(M, qx, qy, _start_cell2(M, m), 2, m)
        append!(viol, M.viol)
        code = max(code, code2)
    end
    if code != 0
        # Split the segments that block the insertion first. Try again later.
        for t in unique(viol)
            _qpush!(M.qA, 2 * t + 1)
        end
        _qpush!(M.qA, item)
        return nothing
    end
    sB = _split_commit2!(M, s, px, py)
    if hasMate
        mB = _split_commit2!(M, m, qx, qy)
        _pair_halves2!(M, s, sB, m, mB)
    end
    return nothing
end

# Set the mate links between the halves of two segments that split in
# the same way. The halves that cover the same range along the axis are
# mates. The numbers sA and mA are the first halves. The numbers sB and
# mB are the second halves.
function _pair_halves2!(M::NamedTuple, sA::Int, sB::Int, mA::Int, mB::Int)
    axis = M.segAxis[sA]
    outerS = _along(M, M.segV[][sA, 1], axis)
    outerM = _along(M, M.segV[][mA, 1], axis)
    if abs(outerS - outerM) <= 1.0e-12 * (1.0 + abs(outerS))
        M.segMate[sA] = mA; M.segMate[mA] = sA
        M.segMate[sB] = mB; M.segMate[mB] = sB
    else
        M.segMate[sA] = mB; M.segMate[mB] = sA
        M.segMate[sB] = mA; M.segMate[mA] = sB
    end
    return nothing
end

# ── Bad cells ────────────────────────────────────────────────────────────

# Process one cell of queue B. Insert its circumcenter when the cell is
# still bad. When the insertion is not allowed, queue the segments that
# block it and put the cell back at the end of queue B.
function _process_cell2!(M::NamedTuple, c::Int)
    (M.cellAlive[c] == 1 && M.cellIn[c] == 1) || return nothing
    _ws2!(M, 1)
    M.wCell[1] = c
    _bad_cells2!(M, 1, false) == 0 && return nothing
    px = M.ccx[1]
    py = M.ccy[1]
    if !(isfinite(px) && isfinite(py))
        return nothing
    end
    if _insert2!(M, px, py, c, 1, 0) == 0
        _scan_cells2!(M, M.newCells, length(M.newCells))
    else
        for t in unique(M.viol)
            _qpush!(M.qA, 2 * t + 1)
        end
        _qpush!(M.qB, c)
    end
    return nothing
end

# Process queue A until it is empty.
function _run_segment_queue2!(M::NamedTuple)
    iter = 0
    while !_qempty(M.qA)
        _process_segment2!(M, _qpop!(M.qA))
        iter += 1
        iter > M.iterLimit && error("segment recovery does not end. Check the obstacles and mesh_size.")
    end
    return nothing
end

# Process both queues until both are empty. Queue A has priority.
function _run_refinement2!(M::NamedTuple)
    iter = 0
    while true
        if !_qempty(M.qA)
            _process_segment2!(M, _qpop!(M.qA))
        elseif !_qempty(M.qB)
            _process_cell2!(M, _qpop!(M.qB))
        else
            break
        end
        iter += 1
        iter > M.iterLimit && error("refinement does not end. Check the obstacles, mesh_size, and min_angle.")
    end
    return nothing
end

# ── Domain flags ─────────────────────────────────────────────────────────

# Spread the flag 0 from the cells on the stack to their neighbors. The
# spread does not cross an edge of a segment.
function _flood2!(M::NamedTuple, stack::Vector{Int})
    while !isempty(stack)
        c = pop!(stack)
        for i in 1:3
            n = M.cellN[][c, i]
            (n == 0 || M.cellS[][c, i] != 0) && continue
            if M.cellIn[n] == 1
                M.cellIn[n] = 0
                push!(stack, n)
            end
        end
    end
    return nothing
end

# Set cellIn to 1 for each cell in the domain and to 0 for each cell
# outside it. A cell is outside when the flood from the bounding
# triangle or from an obstacle center reaches it.
function _classify_cells2!(M::NamedTuple)
    for c in 1:M.nC[]
        M.cellIn[c] = M.cellAlive[c]
    end
    stack = Int[]
    for c in 1:M.nC[]
        M.cellAlive[c] == 1 || continue
        if M.cellV[][c, 1] <= 3 || M.cellV[][c, 2] <= 3 || M.cellV[][c, 3] <= 3
            M.cellIn[c] = 0
            push!(stack, c)
        end
    end
    _flood2!(M, stack)
    for k in 1:M.nObs[]
        # A body on a wall is open to the outside, so the first flood reaches it. Its center can lie on an edge.
        k <= length(M.obsTouch[]) && M.obsTouch[][k] != 0 && continue
        code, id = _locate2(M, M.obsCx[][k], M.obsCy[][k], M.vCell[4], false)
        c = code == 3 ? M.vCell[id] : id
        if M.cellIn[c] == 1
            M.cellIn[c] = 0
            push!(stack, c)
            _flood2!(M, stack)
        end
    end
    return nothing
end

# ── Output of the mesher ─────────────────────────────────────────────────

# Collect the cells in the domain. Renumber the vertices that these cells
# use. Return the vertex array and the cell array.
function _compact2(M::NamedTuple)
    used = zeros(Int, M.nV[])
    nCells = 0
    for c in 1:M.nC[]
        (M.cellAlive[c] == 1 && M.cellIn[c] == 1) || continue
        nCells += 1
        for k in 1:3
            used[M.cellV[][c, k]] = 1
        end
    end
    (used[1] + used[2] + used[3]) == 0 || error("internal error: a cell in the domain uses a corner of the bounding triangle")
    newIdx = zeros(Int, M.nV[])
    nPts = 0
    for v in 1:M.nV[]
        if used[v] == 1
            nPts += 1
            newIdx[v] = nPts
        end
    end
    pts = zeros(Float64, nPts, 2)
    for v in 1:M.nV[]
        if used[v] == 1
            pts[newIdx[v], 1] = M.vx[v]
            pts[newIdx[v], 2] = M.vy[v]
        end
    end
    cells = zeros(Int, nCells, 3)
    k = 0
    for c in 1:M.nC[]
        (M.cellAlive[c] == 1 && M.cellIn[c] == 1) || continue
        k += 1
        for j in 1:3
            cells[k, j] = newIdx[M.cellV[][c, j]]
        end
    end
    return pts, cells
end

# ── Options and obstacles ────────────────────────────────────────────────

# Check the mesh_options record. Set the defaults. Return a NamedTuple.
function _resolve_mesh_options2(raw)
    raw isa AbstractDict || error("'mesh_options' must be a mapping")
    known = ("mesh_size", "mesh_size_obstacle", "grading", "min_angle", "smoothing_sweeps", "max_vertices")
    for k in keys(raw)
        k in known || error("mesh_options: unknown key '$k'. Valid keys: $(join(known, ", "))")
    end
    haskey(raw, "mesh_size") || error("mesh_options: 'mesh_size' is required")
    num(key, default) = begin
        v = get(raw, key, default)
        v isa Real || error("mesh_options['$key'] must be a number, got $(repr(v))")
        Float64(v)
    end
    meshSize = num("mesh_size", nothing)
    meshSize > 0 || error("mesh_options['mesh_size'] must be greater than 0")
    meshSizeObs = num("mesh_size_obstacle", meshSize)
    meshSizeObs > 0 || error("mesh_options['mesh_size_obstacle'] must be greater than 0")
    grading = num("grading", 0.3)
    grading >= 0 || error("mesh_options['grading'] must be 0 or more")
    minAngle = num("min_angle", 20.0)
    (minAngle > 0 && minAngle <= 20.7) || error("mesh_options['min_angle'] must be in (0, 20.7]")
    sweeps = num("smoothing_sweeps", 3)
    (sweeps >= 0 && sweeps == floor(sweeps)) || error("mesh_options['smoothing_sweeps'] must be a whole number, 0 or more")
    maxVertices = num("max_vertices", 2000000)
    (maxVertices >= 100 && maxVertices == floor(maxVertices)) || error("mesh_options['max_vertices'] must be a whole number, 100 or more")
    return (meshSize = meshSize, meshSizeObstacle = meshSizeObs, grading = grading,
            minAngle = minAngle, smoothingSweeps = Int(sweeps), maxVertices = Int(maxVertices))
end

# Check the config value of the key size_boxes. L is the box of the domain. Return a NamedTuple
# with the low corners, the high corners and the sizes, or nothing when the list is empty.
function _resolve_size_boxes(raw, L::Tuple)
    raw isa AbstractVector || error("'size_boxes' must be a list of boxes, each with the keys min, max and size")
    isempty(raw) && return nothing
    dim = length(L)
    lo = zeros(Float64, length(raw), dim)
    hi = zeros(Float64, length(raw), dim)
    sz = zeros(Float64, length(raw))
    finite(v) = v isa Real && !(v isa Bool) && isfinite(v)
    for (i, box) in enumerate(raw)
        box isa AbstractDict || error("size_boxes[$i] must be a mapping with the keys min, max and size")
        for k in keys(box)
            k in ("min", "max", "size") || error("size_boxes[$i]: unknown key '$k'. Valid keys: min, max, size")
        end
        for k in ("min", "max", "size")
            haskey(box, k) || error("size_boxes[$i]: '$k' is required")
        end
        for (key, out) in (("min", lo), ("max", hi))
            v = box[key]
            (v isa AbstractVector && length(v) == dim && all(finite, v)) ||
                error("size_boxes[$i]: '$key' needs $dim numbers, got $(repr(v))")
            for d in 1:dim
                out[i, d] = v[d]
            end
        end
        v = box["size"]
        (finite(v) && v > 0) || error("size_boxes[$i]: 'size' must be a number greater than 0, got $(repr(v))")
        sz[i] = v
        for d in 1:dim
            lo[i, d] < hi[i, d] || error("size_boxes[$i]: 'min' must be below 'max' on every axis")
            (lo[i, d] < L[d] && hi[i, d] > 0) || error("size_boxes[$i]: the box does not overlap the domain")
        end
    end
    return (lo = lo, hi = hi, size = sz)
end

# Return the size boxes of a config in the coordinates of the mesher, or nothing. The mesher
# coordinates are the config coordinates minus shift.
function _size_boxes(cfg, shift)
    haskey(cfg, "size_boxes") || return nothing
    B = cfg["size_boxes"]
    lo = copy(B.lo)
    hi = copy(B.hi)
    for i in axes(lo, 1), d in axes(lo, 2)
        lo[i, d] -= shift[d]
        hi[i, d] -= shift[d]
    end
    return (lo = lo, hi = hi, size = copy(B.size))
end

# ── Polygon bodies in 2-D ───────────────────────────────────────────────
#
# A body of shape polygon, naca4 or ellipse is a closed polygon. The
# driver builds its outline from the config. The outline runs
# counterclockwise and does not repeat its first point. The mesher gets
# the outline after a split of each edge into equal pieces that are not
# longer than mesh_size_obstacle.

_polygon_shapes_2d() = ("polygon", "naca4", "ellipse")

# Return the twice signed area of the polygon with the points px and py.
function _polygon_area2x(px::Vector{Float64}, py::Vector{Float64})
    n = length(px)
    a = 0.0
    for i in 1:n
        j = i == n ? 1 : i + 1
        a += px[i] * py[j] - px[j] * py[i]
    end
    return a
end

# Return true when the segments a-b and c-d have a point in common.
function _segments_touch2(ax, ay, bx, by, cx, cy, dx, dy)
    o(px, py, qx, qy, rx, ry) = (qx - px) * (ry - py) - (qy - py) * (rx - px)
    o1 = o(ax, ay, bx, by, cx, cy); o2 = o(ax, ay, bx, by, dx, dy)
    o3 = o(cx, cy, dx, dy, ax, ay); o4 = o(cx, cy, dx, dy, bx, by)
    scale = max(abs(ax) + abs(bx) + abs(cx) + abs(dx), 1.0e-300)
    tiny = 1.0e-12 * scale * scale
    if ((o1 > tiny && o2 < -tiny) || (o1 < -tiny && o2 > tiny)) && ((o3 > tiny && o4 < -tiny) || (o3 < -tiny && o4 > tiny))
        return true
    end
    onseg(px, py, qx, qy, rx, ry) = min(px, qx) - 1.0e-12 * scale <= rx <= max(px, qx) + 1.0e-12 * scale &&
                                    min(py, qy) - 1.0e-12 * scale <= ry <= max(py, qy) + 1.0e-12 * scale
    (abs(o1) <= tiny && onseg(ax, ay, bx, by, cx, cy)) && return true
    (abs(o2) <= tiny && onseg(ax, ay, bx, by, dx, dy)) && return true
    (abs(o3) <= tiny && onseg(cx, cy, dx, dy, ax, ay)) && return true
    (abs(o4) <= tiny && onseg(cx, cy, dx, dy, bx, by)) && return true
    return false
end

# Return the outline of a NACA 4-digit airfoil with the chord 1, with the
# leading edge at x = 0. The outline starts at the trailing edge. It goes
# along the upper side to the leading edge, then along the lower side. nHalf is
# the number of points on each side. A sharp edge closes the section at x = 1.
# A blunt edge keeps a flat base. The points follow a cosine spacing.
function _naca4_unit_outline(code::AbstractString, nHalf::Int, sharp::Bool)
    mc = parse(Int, code[1:1]) / 100.0
    pc = parse(Int, code[2:2]) / 10.0
    tc = parse(Int, code[3:4]) / 100.0
    a4 = sharp ? -0.1036 : -0.1015
    xs = [0.5 * (1.0 - cos(pi * i / nHalf)) for i in 0:nHalf]
    up = Tuple{Float64,Float64}[]
    lo = Tuple{Float64,Float64}[]
    for x in xs
        yt = 5.0 * tc * (0.2969 * sqrt(x) - 0.1260 * x - 0.3516 * x^2 + 0.2843 * x^3 + a4 * x^4)
        yc = 0.0
        dyc = 0.0
        if mc > 0 && pc > 0
            if x < pc
                yc = mc / pc^2 * (2.0 * pc * x - x^2)
                dyc = 2.0 * mc / pc^2 * (pc - x)
            else
                yc = mc / (1.0 - pc)^2 * ((1.0 - 2.0 * pc) + 2.0 * pc * x - x^2)
                dyc = 2.0 * mc / (1.0 - pc)^2 * (pc - x)
            end
        end
        th = atan(dyc)
        push!(up, (x - yt * sin(th), yc + yt * cos(th)))
        push!(lo, (x + yt * sin(th), yc - yt * cos(th)))
    end
    # From the trailing edge to the leading edge on the upper side, then
    # from the leading edge to the trailing edge on the lower side.
    outline = vcat(reverse(up), lo[2:end])
    if sharp
        # The two trailing-edge points are the same point.
        pop!(outline)
    end
    return outline
end

# Return the largest distance from the polygon to the exact curve of a
# naca4 or ellipse body. The function measures the distance at the middle
# of each polygon edge. The exact curve is a polyline with 20 times more
# points. A polygon body has no exact curve, so the function returns 0.
#
# obs: the obstacle record from the config
# idx: the obstacle number, for the error messages
# px, py: the polygon of the body
# hObs: the target size on the body
function _curve_error2(obs, idx::Int, px::Vector{Float64}, py::Vector{Float64}, hObs::Float64)
    obs["shape"] in ("naca4", "ellipse") || return 0.0
    dx, dy = _obstacle_outline2(obs, idx, hObs / 20.0)
    nd = length(dx)
    n = length(px)
    worst = 0.0
    for i in 1:n
        j = i == n ? 1 : i + 1
        mx = 0.5 * (px[i] + px[j]); my = 0.5 * (py[i] + py[j])
        best = Inf
        for k in 1:nd
            l = k == nd ? 1 : k + 1
            ex = dx[l] - dx[k]; ey = dy[l] - dy[k]
            len2 = ex * ex + ey * ey
            t = len2 > 0 ? clamp(((mx - dx[k]) * ex + (my - dy[k]) * ey) / len2, 0.0, 1.0) : 0.0
            best = min(best, hypot(mx - dx[k] - t * ex, my - dy[k] - t * ey))
        end
        worst = max(worst, best)
    end
    return worst
end

# Return the outline (two vectors) of obstacle idx, for a body of shape
# polygon, naca4 or ellipse. The points are in the box frame. The outline
# runs counterclockwise. The function raises an error that names the
# obstacle. The faults are a bad field, a polygon that is not simple, and a
# polygon with no area. The size hObs sets the points of a curved shape.
function _obstacle_outline2(obs, idx::Int, hObs::Float64)
    shape = obs["shape"]
    px = Float64[]; py = Float64[]
    num(key) = begin
        v = get(obs, key, nothing)
        (v isa Real && isfinite(v)) || error("obstacle $idx: '$key' must be a number")
        Float64(v)
    end
    if shape == "polygon"
        pts = get(obs, "points", nothing)
        (pts isa AbstractVector && length(pts) >= 3) || error("obstacle $idx: 'points' must be a list of at least 3 points")
        for q in pts
            (q isa AbstractVector && length(q) == 2 && all(v -> v isa Real && isfinite(v), q)) ||
                error("obstacle $idx: each entry of 'points' must have 2 finite numbers")
            push!(px, Float64(q[1])); push!(py, Float64(q[2]))
        end
        tr = get(obs, "transform", nothing)
        if tr !== nothing
            sc = Float64(get(tr, "scale", 1.0))
            sc > 0 || error("obstacle $idx: transform 'scale' must be positive")
            ang = deg2rad(Float64(get(tr, "rotate", 0.0)))
            tx, ty = Float64.(get(tr, "translate", [0.0, 0.0]))
            for i in eachindex(px)
                x = sc * px[i]; y = sc * py[i]
                px[i] = tx + cos(ang) * x - sin(ang) * y
                py[i] = ty + sin(ang) * x + cos(ang) * y
            end
        end
    else
        c = get(obs, "center", nothing)
        (c === nothing || length(c) != 2) && error("obstacle $idx: 'center' must have 2 entries")
        cx, cy = Float64.(c)
        if shape == "naca4"
            code = get(obs, "code", nothing)
            code isa Integer && (code = lpad(string(code), 4, '0'))
            (code isa AbstractString && occursin(r"^[0-9]{4}$", code)) || error("obstacle $idx: 'code' must be 4 digits, for example \"0012\"")
            chord = num("chord")
            chord > 0 || error("obstacle $idx: 'chord' must be positive")
            ang = deg2rad(Float64(get(obs, "angle_of_attack", 0.0)))
            te = get(obs, "trailing_edge", "sharp")
            te in ("sharp", "blunt") || error("obstacle $idx: 'trailing_edge' must be 'sharp' or 'blunt'")
            nHalf = max(20, ceil(Int, 0.7 * chord / hObs))
            out = _naca4_unit_outline(code, nHalf, te == "sharp")
            for (x, y) in out
                # The reference point is the quarter chord. A positive angle turns the nose up.
                u = (x - 0.25) * chord; w = y * chord
                push!(px, cx + cos(ang) * u + sin(ang) * w)
                push!(py, cy - sin(ang) * u + cos(ang) * w)
            end
        else
            r = get(obs, "radii", nothing)
            (r isa AbstractVector && length(r) == 2 && all(v -> v isa Real && v > 0, r)) || error("obstacle $idx: 'radii' must have 2 positive entries")
            a, b = Float64.(r)
            ang = deg2rad(Float64(get(obs, "angle", 0.0)))
            perim = pi * (3.0 * (a + b) - sqrt((3.0 * a + b) * (a + 3.0 * b)))
            cut = get(obs, "_wall_cut", nothing)
            if cut === nothing
                n = max(16, ceil(Int, perim / hObs))
                for i in 0:n - 1
                    th = 2.0 * pi * i / n
                    u = a * cos(th); w = b * sin(th)
                    push!(px, cx + cos(ang) * u - sin(ang) * w)
                    push!(py, cy + sin(ang) * u + cos(ang) * w)
                end
            else
                # A half ellipse on a wall (see _mark_half_ellipses2!). The height above the wall is
                # A cos(th) + B sin(th). The half with a height of 0 or more stays. Its chord is the footprint.
                axisW, sgn, coordW = cut
                A = sgn * a * (axisW == 1 ? cos(ang) : sin(ang))
                B = sgn * b * (axisW == 1 ? -sin(ang) : cos(ang))
                th0 = atan(B, A) - 0.5 * pi
                n = max(8, ceil(Int, 0.5 * perim / hObs))
                for i in 0:n
                    th = th0 + pi * i / n
                    u = a * cos(th); w = b * sin(th)
                    x = cx + cos(ang) * u - sin(ang) * w
                    y = cy + sin(ang) * u + cos(ang) * w
                    # The two ends lie exactly on the wall.
                    if i == 0 || i == n
                        axisW == 1 ? (x = coordW) : (y = coordW)
                    end
                    push!(px, x); push!(py, y)
                end
            end
        end
    end
    # Drop a repeated closing point and consecutive duplicates.
    scale = max(maximum(px) - minimum(px), maximum(py) - minimum(py), 1.0e-300)
    keep = trues(length(px))
    for i in eachindex(px)
        j = i == length(px) ? 1 : i + 1
        hypot(px[j] - px[i], py[j] - py[i]) <= 1.0e-12 * scale && (keep[i] = false)
    end
    px = px[keep]; py = py[keep]
    length(px) >= 3 || error("obstacle $idx: the polygon has fewer than 3 different points")
    # A simple polygon has no two edges in common point, except the neighbors at their shared end.
    n = length(px)
    for i in 1:n, j in (i + 1):n
        (j == i + 1 || (i == 1 && j == n)) && continue
        i2 = i == n ? 1 : i + 1; j2 = j == n ? 1 : j + 1
        if _segments_touch2(px[i], py[i], px[i2], py[i2], px[j], py[j], px[j2], py[j2])
            error("obstacle $idx: the polygon is not simple. The edges $i and $j touch or cross")
        end
    end
    a2 = _polygon_area2x(px, py)
    abs(a2) <= 1.0e-12 * scale^2 && error("obstacle $idx: the polygon has no area")
    if a2 < 0
        reverse!(px); reverse!(py)
    end
    return px, py
end

# Return the polygon with each edge split into pieces that are not
# longer than h. The first point is repeated at the end. The caller gets
# the vectors that the mesher takes as polyX and polyY of one obstacle.
# An edge is split into equal pieces. A tip is a vertex with an interior
# angle below 60 degrees. The two edges at a tip get pieces of one length,
# measured from the tip. The mesher can fail when the pieces at a small
# angle differ. The last piece of such an edge takes the remainder.
function _presplit_polygon2(px::Vector{Float64}, py::Vector{Float64}, h::Float64)
    n = length(px)
    len = zeros(Float64, n)
    for i in 1:n
        j = i == n ? 1 : i + 1
        len[i] = hypot(px[j] - px[i], py[j] - py[i])
    end
    # tipLen[v] is the common piece length at vertex v, or 0 when v is not a tip.
    tipLen = zeros(Float64, n)
    for v in 1:n
        a = v == 1 ? n : v - 1
        b = v == n ? 1 : v + 1
        e1x = px[a] - px[v]; e1y = py[a] - py[v]
        e2x = px[b] - px[v]; e2y = py[b] - py[v]
        c = (e1x * e2x + e1y * e2y) / max(len[a] * len[v], 1.0e-300)
        angle = acos(max(-1.0, min(1.0, c)))
        # The interior angle is the smaller one for a convex vertex. A reflex vertex has an angle above 180 degrees.
        cross = e2x * e1y - e2y * e1x
        interior = cross > 0 ? angle : 2.0 * pi - angle
        if interior < pi / 3.0
            tipLen[v] = min(len[a] / ceil(Int, len[a] / h - 1.0e-9), len[v] / ceil(Int, len[v] / h - 1.0e-9))
        end
    end
    ox = Float64[]; oy = Float64[]
    for i in 1:n
        j = i == n ? 1 : i + 1
        L = len[i]
        ts = Float64[]
        if tipLen[i] > 0
            s = tipLen[i]
            m = max(1, floor(Int, L / s + 1.0e-9))
            ts = [k * s / L for k in 0:m - 1]
        elseif tipLen[j] > 0
            s = tipLen[j]
            m = max(1, floor(Int, L / s + 1.0e-9))
            ts = vcat(0.0, [1.0 - k * s / L for k in m - 1:-1:1])
        else
            m = max(1, ceil(Int, L / h - 1.0e-9))
            ts = [k / m for k in 0:m - 1]
        end
        for t in ts
            push!(ox, px[i] + t * (px[j] - px[i]))
            push!(oy, py[i] + t * (py[j] - py[i]))
        end
    end
    push!(ox, ox[1]); push!(oy, oy[1])
    return ox, oy
end

# Return a point inside the polygon. The point lies in the middle of the
# longest part of a horizontal line that is inside the polygon.
function _polygon_interior_point2(px::Vector{Float64}, py::Vector{Float64})
    n = length(px)
    ymin = minimum(py); ymax = maximum(py)
    best = (0.0, 0.0); bestLen = -1.0
    for f in (0.5, 0.37, 0.63, 0.23, 0.77, 0.11, 0.89)
        y0 = ymin + f * (ymax - ymin)
        xs = Float64[]
        for i in 1:n
            j = i == n ? 1 : i + 1
            ya = py[i]; yb = py[j]
            ((ya <= y0) != (yb <= y0)) || continue
            push!(xs, px[i] + (y0 - ya) / (yb - ya) * (px[j] - px[i]))
        end
        sort!(xs)
        for k in 1:2:length(xs) - 1
            len = xs[k + 1] - xs[k]
            if len > bestLen
                bestLen = len
                best = (0.5 * (xs[k] + xs[k + 1]), y0)
            end
        end
    end
    bestLen > 0 || error("internal error: no interior point found for a polygon")
    return best
end

# Check each obstacle record. Raise an error for a bad field, for an
# obstacle that crosses or touches the box, and for two obstacles whose
# bounding boxes overlap. Warn when a gap is smaller than hObs.
# Return the box side that a 2-D body touches, or 0 for a body with no contact. The sides are
# 1 bottom, 2 right, 3 top and 4 left. With a step, 5 is the step floor and 6 is the step face.
# A body may touch one side only. A circle touches a side when its center lies on the side. It
# is then a half disk. Every other shape touches a side when its bounding box reaches the side.
# The function returns the sides in a Vector.
function _wall_contacts2(obs, idx::Int, hObs::Float64, box::Tuple, step = nothing)
    shape = get(obs, "shape", nothing)
    tol = 1.0e-9 * max(box[1], box[2])
    sides = Int[]
    if shape == "circle"
        c = get(obs, "center", nothing)
        (c === nothing || length(c) != 2) && return sides
        # The reduced domain of boundary layers has a circle with its center outside the side. The key wall_offset is that distance.
        off = Float64(get(obs, "wall_offset", 0.0))
        for d in 1:2
            abs(c[d] + off) <= tol && push!(sides, d == 1 ? 4 : 1)
            abs(c[d] - box[d] - off) <= tol && push!(sides, d == 1 ? 2 : 3)
        end
        # The floor and the face of the step end at the edge of the step.
        if step !== nothing
            abs(c[2] + off - step.height) <= tol && c[1] < step.length && push!(sides, 5)
            abs(c[1] + off - step.length) <= tol && c[2] < step.height && push!(sides, 6)
        end
        return sides
    end
    if shape in _polygon_shapes_2d()
        px, py = _obstacle_outline2(obs, idx, hObs)
        lo = [minimum(px), minimum(py)]; hi = [maximum(px), maximum(py)]
    elseif shape == "rectangle"
        c = get(obs, "center", nothing); he = get(obs, "half_extents", nothing)
        (c === nothing || he === nothing || length(c) != 2 || length(he) != 2) && return sides
        lo = Float64.(c) .- Float64.(he); hi = Float64.(c) .+ Float64.(he)
    else
        return sides
    end
    for d in 1:2
        abs(lo[d]) <= tol && push!(sides, d == 1 ? 4 : 1)
        abs(hi[d] - box[d]) <= tol && push!(sides, d == 1 ? 2 : 3)
    end
    if step !== nothing
        abs(lo[2] - step.height) <= tol && 0.5 * (lo[1] + hi[1]) < step.length && push!(sides, 5)
        abs(lo[1] - step.length) <= tol && 0.5 * (lo[2] + hi[2]) < step.height && push!(sides, 6)
    end
    return sides
end

# The walls 1 to 6 of a 2-D domain. Return the axis normal to the wall, whether the domain lies on
# the high side of the wall, and the coordinate of the wall. Without a step, sL and sH are 0.
_wall_axis2(side::Int) = side == 1 || side == 3 || side == 5 ? 2 : 1
_wall_low2(side::Int) = !(side == 2 || side == 3)
function _wall_coord2(side::Int, Lx::Float64, Ly::Float64, sL::Float64, sH::Float64)
    side == 2 && return Lx
    side == 3 && return Ly
    side == 5 && return sH
    side == 6 && return sL
    return 0.0
end
_wall_name2(side::Int) = side == 5 ? "the step floor (5)" : side == 6 ? "the step face (6)" : "the box side $side"


# An ellipse with its center on a wall is a half ellipse. Give its record the hidden key _wall_cut,
# so that every later outline of the body is the half that lies in the domain. The key holds the
# axis normal to the wall, the direction of the domain (+1 or -1) and the coordinate of the wall.
# A record with other faults is left as it is. The check of the bodies reports them.
function _mark_half_ellipses2!(obstacles, box::Tuple, step = nothing)
    tol = 1.0e-9 * max(box[1], box[2])
    sL = step === nothing ? 0.0 : Float64(step.length)
    sH = step === nothing ? 0.0 : Float64(step.height)
    for (i, obs) in enumerate(obstacles)
        delete!(obs, "_wall_cut")
        get(obs, "shape", nothing) == "ellipse" || continue
        c = get(obs, "center", nothing)
        (c isa AbstractVector && length(c) == 2 && all(v -> v isa Real, c)) || continue
        sides = Int[]
        for side in 1:(step === nothing ? 4 : 6)
            d = _wall_axis2(side)
            abs(c[d] - _wall_coord2(side, box[1], box[2], sL, sH)) <= tol || continue
            # The floor and the face of the step end at the edge of the step.
            side == 5 && !(c[1] < sL) && continue
            side == 6 && !(c[2] < sH) && continue
            push!(sides, side)
        end
        length(sides) > 1 && error("obstacle $(i - 1): touches more than one side of the box (sides $(join(sides, ", "))). A body may touch one side only")
        isempty(sides) && continue
        side = sides[1]
        obs["_wall_cut"] = (_wall_axis2(side), _wall_low2(side) ? 1.0 : -1.0, _wall_coord2(side, box[1], box[2], sL, sH))
    end
    return nothing
end

# Check the bodies of a 2-D mesh. Return a Vector with the box side that each body touches (0 for
# none). per tells which box directions are periodic.
function _validate_obstacles2(logBuf::IOBuffer, obstacles, box::Tuple, hObs::Float64, step = nothing, per = (false, false))
    touch = zeros(Int, length(obstacles))
    isempty(obstacles) && return touch
    lo = Vector{Vector{Float64}}()
    hi = Vector{Vector{Float64}}()
    for (i, obs) in enumerate(obstacles)
        idx = i - 1
        shape = get(obs, "shape", nothing)
        if !(shape in _obstacle_shapes_2d())
            error("obstacle $idx: shape must be one of $(_obstacle_shapes_2d()) for a 2-D mesh, got '$shape'")
        end
        local c, half
        if shape in _polygon_shapes_2d()
            px, py = _obstacle_outline2(obs, idx, hObs)
            lo0 = [minimum(px), minimum(py)]; hi0 = [maximum(px), maximum(py)]
            c = 0.5 .* (lo0 .+ hi0); half = 0.5 .* (hi0 .- lo0)
            # The shortest edge of the outline shows a feature that is smaller than the mesh size.
            minEdge = minimum(hypot(px[i == length(px) ? 1 : i + 1] - px[i], py[i == length(px) ? 1 : i + 1] - py[i]) for i in eachindex(px))
            minEdge < 0.25 * hObs && _log(logBuf, "  [warn] obstacle $idx: the shortest edge of the polygon is smaller than a quarter of mesh_size_obstacle")
        else
        c = get(obs, "center", nothing)
        (c === nothing || length(c) != 2) && error("obstacle $idx: 'center' must have 2 entries")
        c = Float64.(c)
        if shape == "circle"
            r = get(obs, "radius", nothing)
            (r === nothing || r <= 0) && error("obstacle $idx: 'radius' must be a positive number")
            half = fill(Float64(r), 2)
        else
            he = get(obs, "half_extents", nothing)
            (he === nothing || length(he) != 2 || any(<=(0), he)) && error("obstacle $idx: 'half_extents' must have 2 positive entries")
            half = Float64.(he)
        end
        end
        sides = _wall_contacts2(obs, idx, hObs, box, step)
        length(sides) > 1 && error("obstacle $idx: touches more than one side of the box (sides $(join(sides, ", "))). A body may touch one side only")
        if length(sides) == 1
            side = sides[1]
            per[_wall_axis2(side)] && error("obstacle $idx: touches the box side $side, which is periodic")
            touch[i] = side
            # The box side cuts the body. A circle becomes a half disk. Use the bounding box of the part in the box.
            dW = _wall_axis2(side)
            if shape == "circle"
                # A circle with its center outside the side (wall_offset) is a cap. Its height is r - offset.
                off = Float64(get(obs, "wall_offset", 0.0))
                off < half[dW] || error("obstacle $idx: the circle does not reach into the box")
                half[3 - dW] = sqrt(half[3 - dW]^2 - off^2)
                half[dW] = 0.5 * (half[dW] - off)
                wc = _wall_coord2(side, box[1], box[2], step === nothing ? 0.0 : step.length, step === nothing ? 0.0 : step.height)
                c[dW] = _wall_low2(side) ? wc + half[dW] : wc - half[dW]
            end
        end
        # The axis of the contact: the body ends on the side, which is allowed.
        dContact = touch[i] == 0 ? 0 : _wall_axis2(touch[i])
        for d in 1:2
            d == dContact && continue
            if c[d] - half[d] <= 0 || c[d] + half[d] >= box[d]
                error("obstacle $idx: crosses or touches the box boundary along axis $(_dirs()[d])")
            end
            gap = min(c[d] - half[d], box[d] - c[d] - half[d])
            gap < hObs && _log(logBuf, "  [warn] obstacle $idx: the gap to the box along axis $(_dirs()[d]) is smaller than mesh_size_obstacle")
        end
        if touch[i] != 0
            # A body on a wall must not cross the wall. The other end must stay inside the box.
            dW = _wall_axis2(touch[i])
            tol = 1.0e-9 * max(box[1], box[2])
            (c[dW] - half[dW] < -tol || c[dW] + half[dW] > box[dW] + tol) && error("obstacle $idx: crosses the box boundary along axis $(_dirs()[dW])")
            far = _wall_low2(touch[i]) ? c[dW] + half[dW] : box[dW] - (c[dW] - half[dW])
            far >= box[dW] && error("obstacle $idx: the body reaches the opposite side of the box")
            # A body on the floor or on the face of the step must not reach past the edge of the step.
            if touch[i] >= 5
                reach = touch[i] == 5 ? c[1] + half[1] - step.length : c[2] + half[2] - step.height
                reach < 0 || error("obstacle $idx: the body is too close to the edge of the step, or reaches past it. It must stay on one face")
            end
        end
        push!(lo, c .- half)
        push!(hi, c .+ half)
    end
    n = length(lo)
    for i in 1:n, j in (i + 1):n
        separation = maximum(max(lo[j][d] - hi[i][d], lo[i][d] - hi[j][d]) for d in 1:2)
        if separation <= 0
            error("obstacles $(i-1) and $(j-1): the bounding boxes overlap")
        elseif separation < hObs
            _log(logBuf, "  [warn] obstacles $(i-1) and $(j-1): the gap is smaller than mesh_size_obstacle")
        end
    end
    # The step block [0, length] x [0, height] is one more bounding box.
    if step !== nothing
        for i in 1:n
            # A body on a face of the step touches it. The check above keeps it on the face.
            touch[i] >= 5 && continue
            separation = max(lo[i][1] - step.length, lo[i][2] - step.height)
            if separation <= 0
                error("obstacle $(i-1): the bounding box overlaps or touches the step")
            elseif separation < hObs
                _log(logBuf, "  [warn] obstacle $(i-1): the gap to the step is smaller than mesh_size_obstacle")
            end
        end
    end
    return touch
end

# Build the record of one obstacle for the HDF5 file.
function _obstacle_record2(obs, marker::Int, hObs::Float64 = 0.0, idx::Int = 0, wall::Int = 0)
    # A body on a wall has the extra field wall, the number of the box side. Other bodies have no such field.
    extra = wall == 0 ? NamedTuple() : (wall=wall,)
    if obs["shape"] in _polygon_shapes_2d()
        px, py = _obstacle_outline2(obs, idx, hObs)
        lo0 = (minimum(px), minimum(py)); hi0 = (maximum(px), maximum(py))
        return merge((shape=obs["shape"], center=(0.5 * (lo0[1] + hi0[1]), 0.5 * (lo0[2] + hi0[2])),
                half_extents=(0.5 * (hi0[1] - lo0[1]), 0.5 * (hi0[2] - lo0[2])), marker=marker, outline=(x=px, y=py),
                curve_error=_curve_error2(obs, idx, px, py, hObs)), extra)
    end
    center = Tuple(Float64.(obs["center"]))
    if obs["shape"] == "circle"
        return merge((shape=obs["shape"], center=center, radius=Float64(obs["radius"]), marker=marker), extra)
    else
        return merge((shape=obs["shape"], center=center, half_extents=Tuple(Float64.(obs["half_extents"])), marker=marker), extra)
    end
end

# ── The 2-D mesh builder ─────────────────────────────────────────────────

# Return the largest radius-edge ratio of all cells. The caller passes the
# vertex array and the cell array.
function _max_ratio2(pts::Matrix{Float64}, cells::Matrix{Int})
    m = size(cells, 1)
    vx = pts[:, 1]
    vy = pts[:, 2]
    ids = collect(1:m)
    ccx = zeros(Float64, m); ccy = zeros(Float64, m); ccR = zeros(Float64, m)
    hAt = ones(Float64, m); ratio = zeros(Float64, m); sizeRatio = zeros(Float64, m)
    cell_circumcenter_2d_kernel(cells, vx, vy, ids, m, ccx, ccy, ccR)
    cell_quality_2d_kernel(cells, vx, vy, ids, m, ccR, hAt, ratio, sizeRatio)
    return maximum(ratio)
end

# ── Bodies on a wall (2-D) ─────────────────────────────────────────
#
# A body on a wall has a flat footprint on one box side. The mesher gets no segment along
# the footprint. The box ring gets the chain of the body in place of the footprint. The
# boundary of the domain then runs along the side, up the body, over it, and down to the
# side again. The body is open to the outside, so the flood fill reaches its inside.

# Return true when the point lies on the line of the wall. The walls are the box sides 1 to 4, the
# step floor 5 and the step face 6. The step has the length sL and the height sH.
function _on_wall2(side::Int, x::Float64, y::Float64, Lx::Float64, Ly::Float64, tol::Float64, sL::Float64 = 0.0, sH::Float64 = 0.0)
    return abs((_wall_axis2(side) == 1 ? x : y) - _wall_coord2(side, Lx, Ly, sL, sH)) <= tol
end

# Return the position of a point along the wall, in the direction of the box ring. The ring runs
# along the walls 1 to 4, or 1 to 6 with a step, with the domain on its left.
function _wall_u2(side::Int, x::Float64, y::Float64, Lx::Float64, Ly::Float64, sH::Float64 = 0.0)
    side == 1 && return x
    side == 2 && return y
    side == 3 && return Lx - x
    side == 5 && return x
    side == 6 && return sH - y
    return Ly - y
end

# Return the point moved exactly onto the wall.
function _wall_snap2(side::Int, x::Float64, y::Float64, Lx::Float64, Ly::Float64, sL::Float64 = 0.0, sH::Float64 = 0.0)
    w = _wall_coord2(side, Lx, Ly, sL, sH)
    return _wall_axis2(side) == 1 ? (w, y) : (x, w)
end

# Return the angle of the domain at the vertex pv. The domain lies on the left when one goes from pa
# through pv to pb. The angle is in radians, from 0 to 2 pi.
function _left_angle2(pa, pv, pb)
    e1 = (pa[1] - pv[1], pa[2] - pv[2])
    e2 = (pb[1] - pv[1], pb[2] - pv[2])
    n1 = hypot(e1[1], e1[2]); n2 = hypot(e2[1], e2[2])
    (n1 > 0 && n2 > 0) || return pi
    ang = acos(max(-1.0, min(1.0, (e1[1] * e2[1] + e1[2] * e2[2]) / (n1 * n2))))
    cr = e2[1] * e1[2] - e2[2] * e1[1]
    return cr > 0 ? ang : 2.0 * pi - ang
end

# Return the chain of a body that has a flat footprint on the box side. The loop (lx, ly) is the
# closed outline of the body, and the first point is not repeated. The chain starts at the end of
# the footprint with the lower position along the side and ends at the other end.
function _loop_chain2(lx::Vector{Float64}, ly::Vector{Float64}, side::Int, Lx::Float64, Ly::Float64, tol::Float64, idx::Int,
                      sL::Float64 = 0.0, sH::Float64 = 0.0)
    n = length(lx)
    on = [_on_wall2(side, lx[i], ly[i], Lx, Ly, tol, sL, sH) for i in 1:n]
    cnt = count(on)
    (cnt >= 2 && cnt < n) || error("obstacle $idx: touches $(_wall_name2(side)) at a point. The body needs a flat edge on the side")
    prev(i) = i == 1 ? n : i - 1
    nxt(i) = i == n ? 1 : i + 1
    starts = [i for i in 1:n if on[i] && !on[prev(i)]]
    length(starts) == 1 || error("obstacle $idx: the points on $(_wall_name2(side)) are not one edge")
    s0 = starts[1]
    e0 = s0
    while on[nxt(e0)]
        e0 = nxt(e0)
    end
    # Walk forward from the end of the footprint to its start. This path leaves the side.
    cx = Float64[]; cy = Float64[]
    i = e0
    while true
        x, y = lx[i], ly[i]
        on[i] && ((x, y) = _wall_snap2(side, x, y, Lx, Ly, sL, sH))
        push!(cx, x); push!(cy, y)
        i == s0 && break
        i = nxt(i)
    end
    u1 = _wall_u2(side, cx[1], cy[1], Lx, Ly, sH)
    u2 = _wall_u2(side, cx[end], cy[end], Lx, Ly, sH)
    u1 == u2 && error("obstacle $idx: the footprint on $(_wall_name2(side)) has no length")
    u1 > u2 && (reverse!(cx); reverse!(cy))
    return cx, cy
end

# Return the half disk of a circle with its center on the box side, as a chain. The chain starts
# at the end of the footprint with the lower position. m is the number of pieces.
function _half_disk_chain2(cx::Float64, cy::Float64, r::Float64, m::Int, side::Int, Lx::Float64, Ly::Float64,
                           sL::Float64 = 0.0, sH::Float64 = 0.0)
    # The step floor runs like the bottom side. The step face runs like the left side.
    like = side == 5 ? 1 : side == 6 ? 4 : side
    tdir = like == 1 ? (1.0, 0.0) : like == 2 ? (0.0, 1.0) : like == 3 ? (-1.0, 0.0) : (0.0, -1.0)
    ndir = like == 1 ? (0.0, 1.0) : like == 2 ? (-1.0, 0.0) : like == 3 ? (0.0, -1.0) : (1.0, 0.0)
    xs = zeros(Float64, m + 1); ys = zeros(Float64, m + 1)
    # The center may lie outside the side (a cap, in a domain with boundary layers). Then the arc starts at phi0.
    wc = _wall_coord2(side, Lx, Ly, sL, sH)
    cn = _wall_axis2(side) == 1 ? cx : cy
    off = _wall_low2(side) ? wc - cn : cn - wc
    phi0 = off > 1.0e-9 * max(Lx, Ly) ? asin(min(1.0, off / r)) : 0.0
    for i in 0:m
        phi = phi0 + (pi - 2.0 * phi0) * i / m
        x = cx - r * cos(phi) * tdir[1] + r * sin(phi) * ndir[1]
        y = cy - r * cos(phi) * tdir[2] + r * sin(phi) * ndir[2]
        (i == 0 || i == m) && ((x, y) = _wall_snap2(side, x, y, Lx, Ly, sL, sH))
        xs[i + 1] = x; ys[i + 1] = y
    end
    return xs, ys
end

# Build the box ring with the bodies on the walls. The arrays bx and by hold the plain ring.
# The plain ring is in their first sum(counts) entries. counts has the number of segments of each
# wall: 4 walls, or 6 with a step of length sL and height sH. Return the new ring as a cycle of vertices.
# Each vertex has the data of the segment that leaves it. These data are the axis, the curve
# number, and the box side (0 for a body). The list apex has the vertices with an acute corner.
function _wall_ring2(Lx::Float64, Ly::Float64, nx::Int, ny::Int, bx::Vector{Float64}, by::Vector{Float64},
                     obsKind::Vector{Int}, obsCx::Vector{Float64}, obsCy::Vector{Float64},
                     obsHx::Vector{Float64}, obsHy::Vector{Float64}, mxs::Vector{Int}, mys::Vector{Int},
                     polyStart::Vector{Int}, polyX::Vector{Float64}, polyY::Vector{Float64},
                     touch::Vector{Int}, hObs::Float64, sL::Float64 = 0.0, sH::Float64 = 0.0,
                     counts::Vector{Int} = [nx, ny, nx, ny])
    nBox = sum(counts)
    nSides = length(counts)
    tol = 1.0e-9 * max(Lx, Ly)
    g = 0.5 * hObs
    # The positions along each wall where it starts and ends. With a step, the bottom side starts at the step.
    uStart = [sL, 0.0, 0.0, 0.0, 0.0, 0.0]
    uEnd = [Lx, Ly, Lx, Ly - sH, sL, sH]
    bodies = [NamedTuple[] for _ in 1:nSides]
    for k in eachindex(touch)
        side = touch[k]
        side == 0 && continue
        local xs, ys, curve
        if obsKind[k] == 1
            wc = _wall_coord2(side, Lx, Ly, sL, sH)
            cn = _wall_axis2(side) == 1 ? obsCx[k] : obsCy[k]
            offK = _wall_low2(side) ? wc - cn : cn - wc
            phiK = offK > tol ? asin(min(1.0, offK / obsHx[k])) : 0.0
            m = max(4, ceil(Int, (pi - 2.0 * phiK) * obsHx[k] / hObs))
            xs, ys = _half_disk_chain2(obsCx[k], obsCy[k], obsHx[k], m, side, Lx, Ly, sL, sH)
            curve = k
        else
            if obsKind[k] == 3
                n = polyStart[k + 1] - polyStart[k] - 1
                lx = [polyX[polyStart[k] + i - 1] for i in 1:n]
                ly = [polyY[polyStart[k] + i - 1] for i in 1:n]
            else
                n = 2 * mxs[k] + 2 * mys[k]
                lx = zeros(Float64, n); ly = zeros(Float64, n)
                rectangle_vertices_kernel(obsCx[k], obsCy[k], obsHx[k], obsHy[k], mxs[k], mys[k], 0, lx, ly)
            end
            xs, ys = _loop_chain2(lx, ly, side, Lx, Ly, tol, k - 1, sL, sH)
            curve = 0
        end
        uF = _wall_u2(side, xs[1], ys[1], Lx, Ly, sH)
        uL = _wall_u2(side, xs[end], ys[end], Lx, Ly, sH)
        (uF - uStart[side] >= g && uEnd[side] - uL >= g) ||
            error("obstacle $(k - 1): the body is too close to a corner of the box$(sL > 0 ? " or of the step" : ""). The distance must be at least half of mesh_size_obstacle")
        push!(bodies[side], (uF = uF, uL = uL, xs = xs, ys = ys, curve = curve))
    end
    for side in 1:nSides
        sort!(bodies[side], by = b -> b.uF)
        for i in 2:length(bodies[side])
            bodies[side][i].uF - bodies[side][i - 1].uL >= g || error("two bodies on $(_wall_name2(side)) are closer than half of mesh_size_obstacle")
        end
    end
    endOf = cumsum(counts)
    startOf = endOf .- counts .+ 1
    cx = Float64[]; cy = Float64[]
    axisOf = Int[]; curveOf = Int[]; sideOf = Int[]; tagOf = Int[]
    # The axis of a segment is the axis along which it runs.
    emitRing(x, y, side) = (push!(cx, x); push!(cy, y); push!(axisOf, 3 - _wall_axis2(side)); push!(curveOf, 0); push!(sideOf, side); push!(tagOf, 0))
    function emitChain(b, side)
        m = length(b.xs)
        for j in 1:m
            push!(cx, b.xs[j]); push!(cy, b.ys[j])
            if j < m
                push!(axisOf, 0); push!(curveOf, b.curve); push!(sideOf, 0)
            else
                push!(axisOf, 3 - _wall_axis2(side)); push!(curveOf, 0); push!(sideOf, side)
            end
            push!(tagOf, b.curve > 0 ? 0 : ((j == 1 || j == m) ? 2 : 1))
        end
    end
    for side in 1:nSides
        bi = 1
        nb = length(bodies[side])
        for k in startOf[side]:endOf[side]
            x = bx[k]; y = by[k]
            if k != startOf[side]
                u = _wall_u2(side, x, y, Lx, Ly, sH)
                while bi <= nb && u > bodies[side][bi].uF
                    emitChain(bodies[side][bi], side)
                    bi += 1
                end
                any(b -> b.uF - g <= u <= b.uL + g, bodies[side]) && continue
            end
            emitRing(x, y, side)
        end
        while bi <= nb
            emitChain(bodies[side][bi], side)
            bi += 1
        end
    end
    # Acute corners of the domain. At the end of a chain, the corner is between the side and the body.
    # In the chain, a tip of the body that is sharper than 60 degrees counts too.
    n = length(cx)
    apex = Int[]
    for i in 1:n
        tagOf[i] == 0 && continue
        ia = i == 1 ? n : i - 1
        ib = i == n ? 1 : i + 1
        left = _left_angle2((cx[ia], cy[ia]), (cx[i], cy[i]), (cx[ib], cy[ib]))
        if tagOf[i] == 2
            left < pi / 3.0 - 1.0e-9 && push!(apex, i)
        else
            2.0 * pi - left < pi / 3.0 - 1.0e-9 && push!(apex, i)
        end
    end
    return (x = cx, y = cy, axis = axisOf, curve = curveOf, side = sideOf, apex = apex)
end

# Build the triangle mesh of a box with obstacles. Return the vertex
# array, the cell array, the edge array, the cell-to-edge array, the
# vertex markers, the edge markers, and a NamedTuple of statistics. The function needs no package.
#
# Lx, Ly: box lengths
# perX, perY: true when the box is periodic along x or y
# obsKind, obsCx, obsCy, obsHx, obsHy: flat obstacle arrays. Kind 1 is a
#   circle. Kind 2 is a rectangle.
# hMax, hObs, grading, minAngle, sweeps, maxVertices: the mesh options
function _triangulate_domain2(logBuf::IOBuffer, Lx::Float64, Ly::Float64, perX::Bool, perY::Bool,
                             obsKind::Vector{Int}, obsCx::Vector{Float64}, obsCy::Vector{Float64},
                             obsHx::Vector{Float64}, obsHy::Vector{Float64},
                             hMax::Float64, hObs::Float64, grading::Float64,
                             minAngle::Float64, sweeps::Int, maxVertices::Int,
                             stepL::Float64 = 0.0, stepH::Float64 = 0.0,
                             polyStart::Vector{Int} = ones(Int, length(obsKind) + 1),
                             polyX::Vector{Float64} = Float64[], polyY::Vector{Float64} = Float64[],
                             touch::Vector{Int} = zeros(Int, length(obsKind)),
                             sizeBoxes = nothing)
    nObs = length(obsKind)
    hasStep = stepL > 0.0
    hasStep && (perX || perY) && error("internal error: a step needs a domain that is not periodic along x and y")
    hObsUsed = (nObs == 0 && !hasStep) ? hMax : hObs

    # ---- Count the boundary vertices.
    nx = max(1, ceil(Int, Lx / hMax))
    ny = max(1, ceil(Int, Ly / hMax))
    nBox = 2 * nx + 2 * ny
    # A box with a step has six sides. The right side and the top side keep
    # the counts ny and nx.
    nsb = hasStep ? max(1, ceil(Int, (Lx - stepL) / hMax)) : 0
    nsl = hasStep ? max(1, ceil(Int, (Ly - stepH) / hMax)) : 0
    nsf = hasStep ? max(1, ceil(Int, stepL / hMax)) : 0
    nsh = hasStep ? max(1, ceil(Int, stepH / hMax)) : 0
    hasStep && (nBox = nsb + ny + nx + nsl + nsf + nsh)
    nPer = zeros(Int, nObs)
    mxs = zeros(Int, nObs)
    mys = zeros(Int, nObs)
    for k in 1:nObs
        if obsKind[k] == 1
            nPer[k] = max(8, ceil(Int, 2.0 * pi * obsHx[k] / hObsUsed))
        elseif obsKind[k] == 3
            # The caller gives the polygon points already split. The first point is repeated at the end.
            nPer[k] = polyStart[k + 1] - polyStart[k] - 1
        else
            mxs[k] = max(1, ceil(Int, 2.0 * obsHx[k] / hObsUsed))
            mys[k] = max(1, ceil(Int, 2.0 * obsHy[k] / hObsUsed))
            nPer[k] = 2 * mxs[k] + 2 * mys[k]
        end
    end
    nBnd = nBox + sum(nPer)

    # ---- Fill the boundary vertices with the kernels.
    px = zeros(Float64, nx + 1)
    py = zeros(Float64, ny + 1)
    stretch_positions_kernel(nx, div(nx, 2), nx - div(nx, 2), 1.0, 0, px)
    stretch_positions_kernel(ny, div(ny, 2), ny - div(ny, 2), 1.0, 0, py)
    for i in 1:nx + 1
        px[i] *= Lx
    end
    for j in 1:ny + 1
        py[j] *= Ly
    end
    bx = zeros(Float64, nBnd)
    by = zeros(Float64, nBnd)
    if hasStep
        step_loop_vertices_kernel(Lx, Ly, stepL, stepH, nsb, ny, nx, nsl, nsf, nsh, bx, by)
    else
        box_side_vertices_kernel(nx, ny, px, py, bx, by)
    end
    # A body on a wall takes the place of a part of the box ring.
    wallRing = nothing
    if any(!=(0), touch)
        wallRing = _wall_ring2(Lx, Ly, nx, ny, bx, by, obsKind, obsCx, obsCy, obsHx, obsHy, mxs, mys,
                               polyStart, polyX, polyY, touch, hObsUsed, hasStep ? stepL : 0.0, hasStep ? stepH : 0.0,
                               hasStep ? [nsb, ny, nx, nsl, nsf, nsh] : [nx, ny, nx, ny])
        nBox = length(wallRing.x)
        for k in 1:nObs
            touch[k] != 0 && (nPer[k] = 0)
        end
        nBnd = nBox + sum(nPer)
        bx = zeros(Float64, nBnd)
        by = zeros(Float64, nBnd)
        for i in 1:nBox
            bx[i] = wallRing.x[i]; by[i] = wallRing.y[i]
        end
    end
    offset = nBox
    for k in 1:nObs
        # The chain of a body on a wall is already part of the ring.
        touch[k] != 0 && continue
        if obsKind[k] == 1
            circle_vertices_kernel(obsCx[k], obsCy[k], obsHx[k], nPer[k], offset, bx, by)
        elseif obsKind[k] == 3
            for i in 1:nPer[k]
                bx[offset + i] = polyX[polyStart[k] + i - 1]
                by[offset + i] = polyY[polyStart[k] + i - 1]
            end
        else
            rectangle_vertices_kernel(obsCx[k], obsCy[k], obsHx[k], obsHy[k], mxs[k], mys[k], offset, bx, by)
        end
        offset += nPer[k]
    end

    # ---- Start the mesher with the bounding triangle.
    M = _new_mesher2(max(1024, 8 * nBnd), max(2048, 16 * nBnd), max(256, 4 * nBnd), maxVertices)
    M.obsKind[] = obsKind; M.obsCx[] = obsCx; M.obsCy[] = obsCy; M.obsHx[] = obsHx; M.obsHy[] = obsHy
    M.polyStart[] = polyStart; M.polyX[] = polyX; M.polyY[] = polyY
    M.nObs[] = nObs
    M.obsTouch[] = touch
    M.hMax[] = hMax; M.hObs[] = hObsUsed; M.grading[] = grading
    M.stepL[] = stepL; M.stepH[] = stepH
    if sizeBoxes !== nothing
        M.boxLo[] = sizeBoxes.lo; M.boxHi[] = sizeBoxes.hi; M.boxSize[] = sizeBoxes.size
    end
    M.ratioBound[] = 1.0 / (2.0 * sind(minAngle))
    ccx = 0.5 * Lx
    ccy = 0.5 * Ly
    bigR = 1000.0 * hypot(Lx, Ly)
    _add_vertex2!(M, ccx - 4.0 * bigR, ccy - 3.0 * bigR)
    _add_vertex2!(M, ccx + 4.0 * bigR, ccy - 3.0 * bigR)
    _add_vertex2!(M, ccx, ccy + 5.0 * bigR)
    c1 = _alloc_cell2!(M)
    M.cellV[][c1, 1] = 1; M.cellV[][c1, 2] = 2; M.cellV[][c1, 3] = 3
    M.vCell[1] = c1; M.vCell[2] = c1; M.vCell[3] = c1

    # ---- Insert the boundary vertices. Vertex 3 + i is boundary vertex i.
    start = c1
    for i in 1:nBnd
        _insert2!(M, bx[i], by[i], start, 0, 0) == 0 || error("internal error: plain insertion failed")
        start = M.vCell[M.lastVertex[]]
    end

    # ---- Build the segments. Each loop closes on its first vertex.
    for k in 1:nBox
        a = 3 + k
        b = 3 + (k == nBox ? 1 : k + 1)
        axis = (k <= nx || (k > nx + ny && k <= 2 * nx + ny)) ? 1 : 2
        # In a box with a step the sides have other counts. A horizontal
        # side has equal y at its two ends.
        hasStep && (axis = abs(by[k] - by[k == nBox ? 1 : k + 1]) <= 1.0e-12 * Ly ? 1 : 2)
        if wallRing === nothing
            _add_segment2!(M, a, b, 0, axis)
        else
            _add_segment2!(M, a, b, wallRing.curve[k], wallRing.axis[k])
        end
    end
    if wallRing !== nothing
        # The sides that carry a body have other counts. The mates come from the lists of segments.
        # Segment k of the ring is segment number k.
        for (s1, s2, isPer) in ((1, 3, perY), (2, 4, perX))
            isPer || continue
            l1 = [k for k in 1:nBox if wallRing.side[k] == s1]
            l2 = [k for k in 1:nBox if wallRing.side[k] == s2]
            length(l1) == length(l2) || error("internal error: periodic sides have different counts")
            for j in eachindex(l1)
                s = l1[j]; m = l2[length(l2) - j + 1]
                M.segMate[s] = m; M.segMate[m] = s
            end
        end
    end
    if perY && wallRing === nothing
        for k in 1:nx
            s = k
            m = nx + ny + (nx - k + 1)
            M.segMate[s] = m; M.segMate[m] = s
        end
    end
    if perX && wallRing === nothing
        for j in 1:ny
            s = nx + j
            m = 2 * nx + ny + (ny - j + 1)
            M.segMate[s] = m; M.segMate[m] = s
        end
    end
    base = nBox
    apex = Int[]
    wallRing === nothing || append!(apex, 3 .+ wallRing.apex)
    for k in 1:nObs
        for i in 1:nPer[k]
            a = 3 + base + i
            b = 3 + base + (i == nPer[k] ? 1 : i + 1)
            _add_segment2!(M, a, b, obsKind[k] == 1 ? k : 0, 0)
            if obsKind[k] == 3
                # A vertex of a polygon with an interior angle below 60 degrees is an acute tip.
                ia = i == 1 ? nPer[k] : i - 1
                pa = (bx[base + ia], by[base + ia]); pv = (bx[base + i], by[base + i])
                pb = (bx[base + (i == nPer[k] ? 1 : i + 1)], by[base + (i == nPer[k] ? 1 : i + 1)])
                e1 = (pa[1] - pv[1], pa[2] - pv[2]); e2 = (pb[1] - pv[1], pb[2] - pv[2])
                n1 = hypot(e1...); n2 = hypot(e2...)
                if n1 > 0 && n2 > 0
                    cosang = (e1[1] * e2[1] + e1[2] * e2[2]) / (n1 * n2)
                    cr = e2[1] * e1[2] - e2[2] * e1[1]
                    ang = acos(max(-1.0, min(1.0, cosang)))
                    interior = cr > 0 ? ang : 2.0 * pi - ang
                    interior < pi / 3.0 - 1.0e-9 && push!(apex, a)
                end
            end
        end
        base += nPer[k]
    end
    M.apexList[] = apex

    # ---- Make every segment an edge of the mesh. Remove encroachment.
    for s in 1:M.nS[]
        _mark_segment2!(M, s) || _qpush!(M.qA, 2 * s + 1)
    end
    ids = Int[c for c in 1:M.nC[] if M.cellAlive[c] == 1]
    _scan_cells2!(M, ids, length(ids))
    while true
        _run_segment_queue2!(M)
        nMissing = 0
        for s in 1:M.nS[]
            M.segAlive[s] == 1 || continue
            if !_mark_segment2!(M, s)
                _qpush!(M.qA, 2 * s + 1)
                nMissing += 1
            end
        end
        nMissing == 0 && break
    end

    # ---- Set the domain flags. Then refine the cells in the domain.
    _classify_cells2!(M)
    M.doBad[] = true
    ids = Int[c for c in 1:M.nC[] if M.cellAlive[c] == 1 && M.cellIn[c] == 1]
    isempty(ids) && error("the domain has no cell. Check the box and the obstacles.")
    _scan_cells2!(M, ids, length(ids))
    _run_refinement2!(M)
    for s in 1:M.nS[]
        M.segAlive[s] == 1 || continue
        _mark_segment2!(M, s) || error("internal error: a segment is not an edge after refinement")
    end

    # ---- Remove the cells outside the domain.
    pts, cells = _compact2(M)
    nPts = size(pts, 1)
    nCells = size(cells, 1)
    meas = zeros(Float64, nCells)
    signed_measure_2d_kernel(cells, pts, nCells, meas)
    nNeg = zeros(Int, 1)
    count_negative_kernel(meas, nCells, nNeg)
    if nNeg[1] > 0
        _log(logBuf, "  [warn] triangle: $(nNeg[1]) cells had a negative area. The writer reordered them.")
        fix_orientation_kernel(meas, nCells, 3, cells)
    end

    # ---- Edges, boundary edges, and vertex markers.
    edges, c2e = _build_edge_registry(cells, 2)
    nEdges = size(edges, 1)
    edgeCount = zeros(Int, nEdges)
    for ci in 1:nCells, li in 1:3
        edgeCount[c2e[ci, li] + 1] += 1
    end
    isBnd = zeros(Int, nEdges)
    for e in 1:nEdges
        edgeCount[e] == 1 && (isBnd[e] = 1)
    end
    tol = 1.0e-9 * max(Lx, Ly)
    ptMk = zeros(Int32, nPts)
    point_markers_2d_domain_kernel(pts, nPts, Lx, Ly, tol, obsKind, obsCx, obsCy, obsHx, obsHy, polyStart, polyX, polyY, nObs, stepL, stepH, ptMk)

    # ---- Smooth the interior vertices with Jacobi sweeps. A sweep stays
    # only when no cell flips and the worst radius-edge ratio does not grow.
    deg = zeros(Int, nPts)
    for e in 1:nEdges
        deg[edges[e, 1]] += 1
        deg[edges[e, 2]] += 1
    end
    nbrOff = ones(Int, nPts + 1)
    for v in 1:nPts
        nbrOff[v + 1] = nbrOff[v] + deg[v]
    end
    nbrIdx = zeros(Int, nbrOff[nPts + 1] - 1)
    cursor = copy(nbrOff[1:nPts])
    for e in 1:nEdges
        u = edges[e, 1]; w = edges[e, 2]
        nbrIdx[cursor[u]] = w; cursor[u] += 1
        nbrIdx[cursor[w]] = u; cursor[w] += 1
    end
    avgPts = zeros(Float64, nPts, 2)
    newPts = zeros(Float64, nPts, 2)
    worst = _max_ratio2(pts, cells)
    sweepsDone = 0
    for _ in 1:sweeps
        smooth_jacobi_2d_kernel(pts, nbrOff, nbrIdx, nPts, avgPts)
        blend_positions_2d_kernel(pts, avgPts, ptMk, nPts, 0.5, newPts)
        signed_measure_2d_kernel(cells, newPts, nCells, meas)
        nNeg[1] = 0
        count_negative_kernel(meas, nCells, nNeg)
        nNeg[1] > 0 && break
        worstNew = _max_ratio2(newPts, cells)
        worstNew > worst && break
        pts, newPts = newPts, pts
        worst = worstNew
        sweepsDone += 1
    end

    # ---- Edge markers.
    edgeMk = zeros(Int32, nEdges)
    edge_markers_2d_domain_kernel(pts, edges, isBnd, nEdges, Lx, Ly, tol, obsKind, obsCx, obsCy, obsHx, obsHy, polyStart, polyX, polyY, nObs, stepL, stepH, edgeMk)

    info = (nVertices = nPts, nCells = nCells, nEdges = nEdges, maxRatio = worst,
            minAngleDeg = asind(1.0 / (2.0 * worst)), sweepsDone = sweepsDone)
    return pts, cells, edges, c2e, ptMk, edgeMk, info
end

# =====================================================================
# 3-D mesher core -- driver code, no package needed
# =====================================================================

# ── The mesher state ───────────────────────────────────────────────
#
# Local vertex i of a cell is opposite to local face i. The cell lists
# its vertices so that _orient3d is positive. The function _face3 lists the
# vertices of each face. Local face i has the vertices _face3(i) in an
# order that gives its normal a direction away from the cell.
#   cellV[c, i]  vertex number of local vertex i
#   cellN[c, i]  neighbor cell across local face i. 0 means none.
#   cellF[c, i]  number of the subfacet on local face i. 0 means none.
#   cellIn[c]    1 if the cell is in the domain, 0 if not
# The vertices 1 to 4 are the corners of the bounding tetrahedron.

# Return the local vertices of local face i (1 to 4) of a tetrahedron.
@inline function _face3(i::Int)
    i == 1 && return (2, 3, 4)
    i == 2 && return (1, 4, 3)
    i == 3 && return (1, 2, 4)
    return (1, 3, 2)
end

# Return a new, empty mesher with room for the given counts. The mesher is a
# NamedTuple. A field that the code rebinds later is a Ref. Read it as
# M.name[] and set it as M.name[] = value.
function _new_mesher3(capV::Int, capC::Int, capS::Int, capSF::Int, maxVertices::Int)
    return (
        insCount = zeros(Int, 2),
        nV = Ref{Int}(0),
        nC = Ref{Int}(0),
        nS = Ref{Int}(0),
        nSF = Ref{Int}(0),
        capV = Ref{Int}(capV),
        capC = Ref{Int}(capC),
        capS = Ref{Int}(capS),
        capSF = Ref{Int}(capSF),
        maxVertices = maxVertices,
        facCount = Dict{Int,Int}(),
        vx = zeros(Float64, capV),
        vy = zeros(Float64, capV),
        vz = zeros(Float64, capV),
        vCell = zeros(Int, capV),
        vLabel = zeros(Int, capV),
        vOnSeg = zeros(Int, capV),
        tmpSF = zeros(Int, capV),
        lastVertex = Ref{Int}(0),
        cellV = Ref{Matrix{Int}}(zeros(Int, capC, 4)),
        cellN = Ref{Matrix{Int}}(zeros(Int, capC, 4)),
        cellF = Ref{Matrix{Int}}(zeros(Int, capC, 4)),
        cellAlive = zeros(Int, capC),
        cellIn = zeros(Int, capC),
        cellMark = zeros(Int, capC),
        freeCells = Int[],
        segV = Ref{Matrix{Int}}(zeros(Int, capS, 2)),
        segFac = Ref{Matrix{Int}}(zeros(Int, capS, 2)),
        segAxis = zeros(Int, capS),
        segGroup = zeros(Int, capS),
        segAlive = zeros(Int, capS),
        segOf = Dict{Tuple{Int,Int},Int}(),
        groups = Vector{Int}[],
        facLabel = Int[],
        facDrop = Int[],
        facMate = Int[],
        facMateAxis = Int[],
        facMateCoord = Float64[],
        facSF = Int[],
        sfV = Ref{Matrix{Int}}(zeros(Int, capSF, 3)),
        sfN = Ref{Matrix{Int}}(zeros(Int, capSF, 3)),
        sfFac = zeros(Int, capSF),
        sfAlive = zeros(Int, capSF),
        sfMark = zeros(Int, capSF),
        obsKind = Ref{Vector{Int}}(Int[]),
        obsCx = Ref{Vector{Float64}}(Float64[]),
        obsCy = Ref{Vector{Float64}}(Float64[]),
        obsCz = Ref{Vector{Float64}}(Float64[]),
        obsHx = Ref{Vector{Float64}}(Float64[]),
        obsHy = Ref{Vector{Float64}}(Float64[]),
        obsHz = Ref{Vector{Float64}}(Float64[]),
        nObs = Ref{Int}(0),
        hMax = Ref{Float64}(1.0),
        hObs = Ref{Float64}(1.0),
        boxLo = Ref{Matrix{Float64}}(zeros(0, 3)),
        boxHi = Ref{Matrix{Float64}}(zeros(0, 3)),
        boxSize = Ref{Vector{Float64}}(Float64[]),
        stepL = Ref{Float64}(0.0),
        stepH = Ref{Float64}(0.0),
        grading = Ref{Float64}(0.0),
        ratioBound = Ref{Float64}(2.0),
        doBad = Ref{Bool}(false),
        stamp = Ref{Int}(0),
        cav = Int[],
        stack = Int[],
        star = Int[],
        violSeg = Int[],
        violSF = Int[],
        lostSeg = Int[],
        lostSF = Int[],
        newCells = Int[],
        newSF = Int[],
        cavSF = Int[],
        hBits = Ref{Int}(10),
        hK = Ref{Vector{Int}}(zeros(Int, 1 << 10)),
        hT = Ref{Vector{Int}}(zeros(Int, 1 << 10)),
        hL = Ref{Vector{Int}}(zeros(Int, 1 << 10)),
        hS = Ref{Vector{Int}}(zeros(Int, 1 << 10)),
        hStamp = Ref{Int}(0),
        qA = _new_queue(),
        qB = _new_queue(),
        qC = _new_queue(),
        wSeg = Int[],
        wCell = Int[],
        wFlag = Int[],
        wTx = Float64[],
        wTy = Float64[],
        wTz = Float64[],
        ccx = Float64[],
        ccy = Float64[],
        ccz = Float64[],
        ccR = Float64[],
        hAt = Float64[],
        ratio = Float64[],
        sizeRatio = Float64[],
        iterLimit = 200 * maxVertices + 10_000_000,
        qFine = Ref{Float64}(0.0),
    )
end

# Round a coordinate to the fine grid. The grid spacing is a power of two.
# The fine grid is much finer than the lattice of the input, but much
# coarser than the rounding error of a computed circumcenter. A value
# that is exactly on the grid in exact arithmetic stays exactly on it.
# Mathematically degenerate configurations, such as four coplanar or
# cospherical lattice points, then stay exactly degenerate in floating
# point. A flat cell cannot appear from a rounding error.
@inline function _quantize3(M::NamedTuple, x::Float64)
    return round(x / M.qFine[]) * M.qFine[]
end

# Round the three coordinates of a point to the fine grid.
@inline function _quantize_point3(M::NamedTuple, x::Float64, y::Float64, z::Float64)
    return _quantize3(M, x), _quantize3(M, y), _quantize3(M, z)
end


# Make the hash table for the linking of new cells hold 2^bits slots.
function _hash_resize3!(M::NamedTuple, bits::Int)
    M.hBits[] = bits
    n = 1 << bits
    M.hK[] = zeros(Int, n)
    M.hT[] = zeros(Int, n)
    M.hL[] = zeros(Int, n)
    M.hS[] = zeros(Int, n)
    return nothing
end

# Make sure the work arrays of the kernels hold at least n entries.
function _ws3!(M::NamedTuple, n::Int)
    if length(M.wSeg) < n
        m = max(n, 2 * length(M.wSeg), 64)
        resize!(M.wSeg, m); resize!(M.wCell, m); resize!(M.wFlag, m)
        resize!(M.wTx, m); resize!(M.wTy, m); resize!(M.wTz, m)
        resize!(M.ccx, m); resize!(M.ccy, m); resize!(M.ccz, m); resize!(M.ccR, m)
        resize!(M.hAt, m); resize!(M.ratio, m); resize!(M.sizeRatio, m)
    end
    return nothing
end

# Add one vertex. Return its number.
function _add_vertex3!(M::NamedTuple, x::Float64, y::Float64, z::Float64, label::Int, onSeg::Int)
    if M.nV[] - 4 >= M.maxVertices
        error("the mesh needs more than max_vertices = $(M.maxVertices) vertices. " *
              "Increase mesh_size or increase max_vertices.")
    end
    M.nV[] += 1
    if M.nV[] > M.capV[]
        M.capV[] = 2 * M.capV[]
        resize!(M.vx, M.capV[]); resize!(M.vy, M.capV[]); resize!(M.vz, M.capV[])
        resize!(M.vCell, M.capV[]); resize!(M.vLabel, M.capV[])
        resize!(M.vOnSeg, M.capV[]); resize!(M.tmpSF, M.capV[])
    end
    v = M.nV[]
    M.vx[v] = x
    M.vy[v] = y
    M.vz[v] = z
    M.vCell[v] = 0
    M.vLabel[v] = label
    M.vOnSeg[v] = onSeg
    M.tmpSF[v] = 0
    return v
end

# Take one cell slot. Reuse a free slot if one exists.
function _alloc_cell3!(M::NamedTuple)
    if !isempty(M.freeCells)
        c = pop!(M.freeCells)
    else
        M.nC[] += 1
        if M.nC[] > M.capC[]
            newCap = 2 * M.capC[]
            M.cellV[] = _grow_matrix(M.cellV[], newCap)
            M.cellN[] = _grow_matrix(M.cellN[], newCap)
            M.cellF[] = _grow_matrix(M.cellF[], newCap)
            resize!(M.cellAlive, newCap)
            resize!(M.cellIn, newCap)
            resize!(M.cellMark, newCap)
            M.capC[] = newCap
        end
        c = M.nC[]
    end
    M.cellAlive[c] = 1
    M.cellIn[c] = 1
    M.cellMark[c] = 0
    for i in 1:4
        M.cellN[][c, i] = 0
        M.cellF[][c, i] = 0
    end
    return c
end

# Return the local index of the neighbor slot of cell n that points to cell c.
function _slot_of3(M::NamedTuple, n::Int, c::Int)
    for j in 1:4
        M.cellN[][n, j] == c && return j
    end
    error("internal error: the cell adjacency is broken")
end

# Return the number of the live subfacet on local face i of cell c.
# Return 0 when the face has none. A number that points to a dead
# subfacet is stale. The function clears a stale number.
function _live_sf3(M::NamedTuple, c::Int, i::Int)
    s = M.cellF[][c, i]
    s == 0 && return 0
    if M.sfAlive[s] == 1
        return s
    end
    M.cellF[][c, i] = 0
    return 0
end

# Return the sign of orient3d for the face (a, b, d) of vertices and the point (x, y, z).
@inline function _o3v3(M::NamedTuple, a::Int, b::Int, d::Int, x::Float64, y::Float64, z::Float64)
    return _orient3d(M.vx[a], M.vy[a], M.vz[a], M.vx[b], M.vy[b], M.vz[b],
                     M.vx[d], M.vy[d], M.vz[d], x, y, z)
end

# Return the sign of the insphere test of cell c and the point (x, y, z).
@inline function _insphere_cell3(M::NamedTuple, c::Int, x::Float64, y::Float64, z::Float64)
    a = M.cellV[][c, 1]; b = M.cellV[][c, 2]; d = M.cellV[][c, 3]; e = M.cellV[][c, 4]
    # insCount[1] counts the calls. insCount[2] counts the calls that
    # needed the exact stage.
    M.insCount[1] += 1
    s = _insphere_fast(M.vx[a], M.vy[a], M.vz[a], M.vx[b], M.vy[b], M.vz[b],
                       M.vx[d], M.vy[d], M.vz[d], M.vx[e], M.vy[e], M.vz[e], x, y, z)
    s != 2 && return s
    M.insCount[2] += 1
    return -_insphere_exact(M.vx[a], M.vy[a], M.vz[a], M.vx[b], M.vy[b], M.vz[b],
                            M.vx[d], M.vy[d], M.vz[d], M.vx[e], M.vy[e], M.vz[e], x, y, z)
end

# ── Point location ───────────────────────────────────────────────────────

# Walk from cell start to the cell that holds the point (x, y, z). The
# walk crosses a face when the point lies on the outer side of that face.
# Return a code and a number.
#   1, c   the point lies in cell c or on its boundary
#   2, s   the walk reached a face of subfacet s and stopAtFace is true
#   3, v   the point equals vertex v
#   4, 0   the point lies outside the bounding tetrahedron
function _locate3(M::NamedTuple, x::Float64, y::Float64, z::Float64, start::Int, stopAtFace::Bool)
    c = start
    steps = 0
    limit = 10 * M.nC[] + 1000
    while true
        steps += 1
        steps > limit && error("internal error: point location does not end")
        moved = false
        for k in 0:3
            i = mod(steps + k, 4) + 1
            f = _face3(i)
            if _o3v3(M, M.cellV[][c, f[1]], M.cellV[][c, f[2]], M.cellV[][c, f[3]], x, y, z) > 0
                n = M.cellN[][c, i]
                n == 0 && return 4, 0
                if stopAtFace
                    s = _live_sf3(M, c, i)
                    s != 0 && return 2, s
                end
                c = n
                moved = true
                break
            end
        end
        if !moved
            for i in 1:4
                v = M.cellV[][c, i]
                if M.vx[v] == x && M.vy[v] == y && M.vz[v] == z
                    return 3, v
                end
            end
            return 1, c
        end
    end
end

# Collect the cells that hold vertex a. The result is in M.star.
function _star3!(M::NamedTuple, a::Int)
    empty!(M.star)
    c0 = M.vCell[a]
    c0 == 0 && return nothing
    M.stamp[] += 1
    st = M.stamp[]
    push!(M.star, c0)
    M.cellMark[c0] = st
    k = 1
    while k <= length(M.star)
        c = M.star[k]
        k += 1
        for i in 1:4
            M.cellV[][c, i] == a && continue
            n = M.cellN[][c, i]
            if n != 0 && M.cellMark[n] != st
                M.cellMark[n] = st
                push!(M.star, n)
            end
        end
    end
    return nothing
end

# Find a cell that holds both vertices a and b. Return 0 if none exists.
function _find_edge3(M::NamedTuple, a::Int, b::Int)
    _star3!(M, a)
    for c in M.star
        for i in 1:4
            M.cellV[][c, i] == b && return c
        end
    end
    return 0
end

# Find the cell face with the vertices a, b, c. Return the cell and the
# local index of the face. Return 0, 0 if no such face exists.
function _find_face3(M::NamedTuple, a::Int, b::Int, d::Int)
    _star3!(M, a)
    for c in M.star
        hasB = 0
        hasD = 0
        for i in 1:4
            v = M.cellV[][c, i]
            v == b && (hasB = i)
            v == d && (hasD = i)
        end
        if hasB != 0 && hasD != 0
            # The face is opposite the one vertex that is not a, b, or d.
            for i in 1:4
                v = M.cellV[][c, i]
                (v != a && v != b && v != d) && return c, i
            end
        end
    end
    return 0, 0
end

# Return the segment number of the edge (u, w). Return 0 if the edge is
# not a segment. The flags filter out nearly all edges before the lookup.
@inline function _seg_of_edge3(M::NamedTuple, u::Int, w::Int)
    (M.vOnSeg[u] == 1 && M.vOnSeg[w] == 1) || return 0
    key = u < w ? (u, w) : (w, u)
    return get(M.segOf, key, 0)
end

# Return true when every cell around the edge (u, w) belongs to the
# cavity of the current stamp st. The cell c holds the edge.
function _ring_interior3(M::NamedTuple, c::Int, u::Int, w::Int, st::Int)
    cur = c
    x = 0
    y = 0
    for i in 1:4
        v = M.cellV[][cur, i]
        if v != u && v != w
            x == 0 ? (x = v) : (y = v)
        end
    end
    count = 0
    while true
        count += 1
        count > 1000 && error("internal error: the ring around an edge does not close")
        lx = 0
        for i in 1:4
            M.cellV[][cur, i] == x && (lx = i)
        end
        n = M.cellN[][cur, lx]
        n == 0 && return false
        M.cellMark[n] != st && return false
        n == c && return true
        z = 0
        for i in 1:4
            v = M.cellV[][n, i]
            (v != u && v != w && v != y) && (z = v)
        end
        x = y
        y = z
        cur = n
    end
end

# ── Insertion of one vertex (Bowyer-Watson) ──────────────────────────────

# Make a place for the keys of n new faces in the hash table.
function _hash_prepare3!(M::NamedTuple, n::Int)
    bits = M.hBits[]
    while (1 << bits) < 4 * n + 16
        bits += 1
    end
    bits != M.hBits[] && _hash_resize3!(M, bits)
    M.hStamp[] += 1
    return nothing
end

# Link the cell nc through the face li to the other new cell that holds
# the same edge (a, b). The first cell that holds an edge stores it. The
# second cell finds it and links both.
function _hash_link3!(M::NamedTuple, nc::Int, li::Int, a::Int, b::Int)
    key = a < b ? (a << 32) | b : (b << 32) | a
    mask = (1 << M.hBits[]) - 1
    h = Int((UInt64(key) * 0x9E3779B97F4A7C15) >> (64 - M.hBits[])) & mask
    while true
        if M.hS[][h + 1] != M.hStamp[]
            M.hS[][h + 1] = M.hStamp[]
            M.hK[][h + 1] = key
            M.hT[][h + 1] = nc
            M.hL[][h + 1] = li
            return nothing
        end
        if M.hK[][h + 1] == key
            other = M.hT[][h + 1]
            ol = M.hL[][h + 1]
            M.cellN[][nc, li] = other
            M.cellN[][other, ol] = nc
            return nothing
        end
        h = (h + 1) & mask
    end
end

# Find the cavity of the point (x, y, z). The cavity is the set of cells
# whose circumsphere holds the point strictly. The function fills M.cav.
# mode 0: plain insertion. The function never rejects.
# mode 1: circumcenter of a cell. A deleted segment or subfacet is
#   forbidden. The function also rejects when the point encroaches on a
#   segment or subfacet on the cavity boundary.
# mode 2: midpoint of the segment splitSeg. The function never rejects.
#   The insertion has priority. A segment or a subfacet that the cavity
#   deletes goes to the lists M.lostSeg and M.lostSF. The caller queues
#   them for recovery. A deleted subfacet is a subfacet that the point
#   encroaches on.
# mode 3: circumcenter of a subfacet of the facet fa1. A deleted segment
#   is forbidden. The function also rejects when the point encroaches on
#   a segment on the cavity boundary. A deleted subfacet goes to the list
#   M.lostSF.
# A rejection returns 1. The lists M.violSeg and M.violSF then hold the
# segments and subfacets to split first. A success returns 0.
function _cavity3!(M::NamedTuple, x::Float64, y::Float64, z::Float64, c0::Int,
                   mode::Int, splitSeg::Int, fa1::Int, fa2::Int)
    empty!(M.violSeg)
    empty!(M.violSF)
    empty!(M.lostSeg)
    empty!(M.lostSF)
    empty!(M.cav)
    empty!(M.stack)
    M.stamp[] += 1
    st = M.stamp[]
    push!(M.cav, c0)
    push!(M.stack, c0)
    M.cellMark[c0] = st
    while !isempty(M.stack)
        c = pop!(M.stack)
        for i in 1:4
            n = M.cellN[][c, i]
            n == 0 && continue
            mk = M.cellMark[n]
            if mk != st && mk != -st
                if _insphere_cell3(M, n, x, y, z) > 0
                    M.cellMark[n] = st
                    push!(M.cav, n)
                    push!(M.stack, n)
                    mk = st
                else
                    M.cellMark[n] = -st
                    mk = -st
                end
            end
        end
    end
    mode == 0 && return 0
    # Deleted subfacets: a face with a subfacet between two cavity cells.
    for c in M.cav
        for i in 1:4
            n = M.cellN[][c, i]
            (n != 0 && M.cellMark[n] == st) || continue
            s = _live_sf3(M, c, i)
            s == 0 && continue
            mode == 1 ? push!(M.violSF, s) : push!(M.lostSF, s)
        end
    end
    nb = 0
    for c in M.cav
        for (la, lb) in _tet_local_edges()
            u = M.cellV[][c, la]
            w = M.cellV[][c, lb]
            s = _seg_of_edge3(M, u, w)
            s == 0 && continue
            if _ring_interior3(M, c, u, w, st)
                if mode == 2
                    s == splitSeg || push!(M.lostSeg, s)
                else
                    push!(M.violSeg, s)
                end
            elseif mode == 1 || mode == 3
                nb += 1
                _ws3!(M, nb)
                M.wSeg[nb] = s
                M.wTx[nb] = x; M.wTy[nb] = y; M.wTz[nb] = z
            end
        end
    end
    if nb > 0
        segment_encroach_3d_kernel(M.segV[], M.vx, M.vy, M.vz, M.wSeg, M.wTx, M.wTy, M.wTz, nb, M.wFlag)
        for k in 1:nb
            M.wFlag[k] == 1 && push!(M.violSeg, M.wSeg[k])
        end
    end
    if mode == 1
        # Subfacets on the cavity boundary that the point encroaches on.
        nb = 0
        for c in M.cav
            for i in 1:4
                n = M.cellN[][c, i]
                (n == 0 || M.cellMark[n] != st) || continue
                s = _live_sf3(M, c, i)
                s == 0 && continue
                nb += 1
                _ws3!(M, nb)
                M.wSeg[nb] = s
                M.wTx[nb] = x; M.wTy[nb] = y; M.wTz[nb] = z
            end
        end
        if nb > 0
            subfacet_encroach_kernel(M.sfV[], M.vx, M.vy, M.vz, M.wSeg, M.wTx, M.wTy, M.wTz, nb, M.wFlag)
            for k in 1:nb
                M.wFlag[k] == 1 && push!(M.violSF, M.wSeg[k])
            end
        end
    end
    return (isempty(M.violSeg) && isempty(M.violSF)) ? 0 : 1
end

# Replace the cavity in M.cav by a fan of new cells around the vertex v.
# The new cells are in M.newCells. A new cell keeps the in-domain flag
# and the subfacet number of the cavity cell that it replaces.
function _commit3!(M::NamedTuple, v::Int)
    st = M.stamp[]
    x = M.vx[v]; y = M.vy[v]; z = M.vz[v]
    empty!(M.newCells)
    _hash_prepare3!(M, 4 * length(M.cav))
    for c in M.cav
        for i in 1:4
            n = M.cellN[][c, i]
            if n != 0 && M.cellMark[n] == st
                continue
            end
            f = _face3(i)
            a = M.cellV[][c, f[1]]
            b = M.cellV[][c, f[2]]
            d = M.cellV[][c, f[3]]
            s = _live_sf3(M, c, i)
            flag = M.cellIn[c]
            slot = n == 0 ? 0 : _slot_of3(M, n, c)
            nc = _alloc_cell3!(M)
            M.cellV[][nc, 1] = v
            M.cellV[][nc, 2] = a
            M.cellV[][nc, 3] = b
            M.cellV[][nc, 4] = d
            M.cellN[][nc, 1] = n
            M.cellF[][nc, 1] = s
            M.cellIn[nc] = flag
            if n != 0
                M.cellN[][n, slot] = nc
            end
            # The faces next to v. Face 2 holds the edge (b, d). Face 3
            # holds the edge (a, d). Face 4 holds the edge (a, b).
            _hash_link3!(M, nc, 2, b, d)
            _hash_link3!(M, nc, 3, a, d)
            _hash_link3!(M, nc, 4, a, b)
            push!(M.newCells, nc)
        end
    end
    for nc in M.newCells
        M.vCell[M.cellV[][nc, 1]] = nc
        M.vCell[M.cellV[][nc, 2]] = nc
        M.vCell[M.cellV[][nc, 3]] = nc
        M.vCell[M.cellV[][nc, 4]] = nc
    end
    for c in M.cav
        M.cellAlive[c] = 0
        push!(M.freeCells, c)
    end
    M.lastVertex[] = v
    return nothing
end

# Locate the point and find its cavity. Do not change the mesh. Return 0
# when the insertion can happen and 1 when it cannot. In the second case
# the lists M.violSeg and M.violSF hold the items to split first.
function _dry3!(M::NamedTuple, x::Float64, y::Float64, z::Float64, start::Int,
                mode::Int, splitSeg::Int, fa1::Int, fa2::Int)
    code, id = _locate3(M, x, y, z, start, mode == 1)
    if code == 2
        empty!(M.violSeg)
        empty!(M.violSF)
        push!(M.violSF, id)
        return 1
    elseif code == 3
        error("two vertices coincide at ($x, $y, $z). Increase mesh_size or check the obstacles.")
    elseif code == 4
        error("internal error: a vertex lies outside the bounding tetrahedron")
    end
    return _cavity3!(M, x, y, z, id, mode, splitSeg, fa1, fa2)
end

# Insert the existing vertex v. Return 0 on success and 1 on rejection.
function _insert3!(M::NamedTuple, v::Int, start::Int, mode::Int, splitSeg::Int, fa1::Int, fa2::Int)
    _dry3!(M, M.vx[v], M.vy[v], M.vz[v], start, mode, splitSeg, fa1, fa2) != 0 && return 1
    _commit3!(M, v)
    return 0
end

# Start the mesher with a bounding tetrahedron around the box. The box
# has the corner lo and the corner hi.
function _start_bounding_tetra3!(M::NamedTuple, lox, loy, loz, hix, hiy, hiz)
    cx = 0.5 * (lox + hix); cy = 0.5 * (loy + hiy); cz = 0.5 * (loz + hiz)
    diag = sqrt((hix - lox)^2 + (hiy - loy)^2 + (hiz - loz)^2)
    s = 600.0 * diag
    v1 = _add_vertex3!(M, cx + s, cy + s, cz + s, 0, 0)
    v2 = _add_vertex3!(M, cx + s, cy - s, cz - s, 0, 0)
    v3 = _add_vertex3!(M, cx - s, cy + s, cz - s, 0, 0)
    v4 = _add_vertex3!(M, cx - s, cy - s, cz + s, 0, 0)
    c1 = _alloc_cell3!(M)
    M.cellV[][c1, 1] = v1; M.cellV[][c1, 2] = v2; M.cellV[][c1, 3] = v3; M.cellV[][c1, 4] = v4
    if _o3v3(M, v1, v2, v3, M.vx[v4], M.vy[v4], M.vz[v4]) < 0
        M.cellV[][c1, 3] = v4
        M.cellV[][c1, 4] = v3
    end
    for v in 1:4
        M.vCell[v] = c1
    end
    return c1
end

# ── The facet layer ──────────────────────────────────────────────────────
#
# Each facet has its own triangulation. A triangle of that triangulation
# is a subfacet. The layer projects a facet to 2-D by dropping one axis.
# The axis facDrop[f] is the axis with the largest normal component.
# The drop values 1, 2, and 3 keep (y, z), (x, z), and (x, y).
# The subfacets list their vertices in counterclockwise order in the
# projection. Local edge i of a subfacet joins local vertices i+1 and
# i+2. The neighbor sfN[k, i] lies across local edge i. The value 0
# means a facet boundary. The boundary edges are segments.
# The layer never reuses a subfacet number. A dead subfacet keeps its
# number, so a stale number on a cell face stays harmless.

# Return the first projected coordinate of the point (x, y, z) in facet f.
@inline function _proj_u3(M::NamedTuple, f::Int, x::Float64, y::Float64, z::Float64)
    d = M.facDrop[f]
    return d == 1 ? y : x
end

# Return the second projected coordinate of the point (x, y, z) in facet f.
@inline function _proj_w3(M::NamedTuple, f::Int, x::Float64, y::Float64, z::Float64)
    d = M.facDrop[f]
    return d == 3 ? y : z
end

# Return the sign of the 2-D orientation of the projected vertices a, b and
# the projected point (pu, pw) in facet f.
@inline function _o2f3(M::NamedTuple, f::Int, a::Int, b::Int, pu::Float64, pw::Float64)
    return _orient2d(_proj_u3(M, f, M.vx[a], M.vy[a], M.vz[a]), _proj_w3(M, f, M.vx[a], M.vy[a], M.vz[a]),
                     _proj_u3(M, f, M.vx[b], M.vy[b], M.vz[b]), _proj_w3(M, f, M.vx[b], M.vy[b], M.vz[b]),
                     pu, pw)
end

# Return the sign of the 2-D incircle test of subfacet k and the projected
# point (pu, pw).
@inline function _incircle_sf3(M::NamedTuple, k::Int, pu::Float64, pw::Float64)
    f = M.sfFac[k]
    a = M.sfV[][k, 1]; b = M.sfV[][k, 2]; c = M.sfV[][k, 3]
    return _incircle(_proj_u3(M, f, M.vx[a], M.vy[a], M.vz[a]), _proj_w3(M, f, M.vx[a], M.vy[a], M.vz[a]),
                     _proj_u3(M, f, M.vx[b], M.vy[b], M.vz[b]), _proj_w3(M, f, M.vx[b], M.vy[b], M.vz[b]),
                     _proj_u3(M, f, M.vx[c], M.vy[c], M.vz[c]), _proj_w3(M, f, M.vx[c], M.vy[c], M.vz[c]),
                     pu, pw)
end

# Return true when the projected point (pu, pw) is very near the line
# through the vertices a and b of facet f. The distance limit is 1e-10
# of the edge length.
# Two halves of a split segment are collinear in exact arithmetic. A
# rounding error can still put a new point on the wrong side of one
# half. This test treats such a point as lying on the boundary.
function _near_line3(M::NamedTuple, f::Int, a::Int, b::Int, pu::Float64, pw::Float64)
    au = _proj_u3(M, f, M.vx[a], M.vy[a], M.vz[a]); aw = _proj_w3(M, f, M.vx[a], M.vy[a], M.vz[a])
    bu = _proj_u3(M, f, M.vx[b], M.vy[b], M.vz[b]); bw = _proj_w3(M, f, M.vx[b], M.vy[b], M.vz[b])
    len = hypot(bu - au, bw - aw)
    cross = (bu - au) * (pw - aw) - (bw - aw) * (pu - au)
    return abs(cross) <= 1.0e-10 * len * len
end

# Add one facet. Return its number.
function _add_facet3!(M::NamedTuple, label::Int, drop::Int)
    push!(M.facLabel, label)
    push!(M.facDrop, drop)
    push!(M.facMate, 0)
    push!(M.facMateAxis, 0)
    push!(M.facMateCoord, 0.0)
    push!(M.facSF, 0)
    return length(M.facLabel)
end

# Add one subfacet with the vertices a, b, c to facet f. The function
# reorders the vertices so that they run counterclockwise in the
# projection. Return the subfacet number.
function _new_sf3!(M::NamedTuple, a::Int, b::Int, c::Int, f::Int)
    M.nSF[] += 1
    if M.nSF[] > M.capSF[]
        newCap = 2 * M.capSF[]
        M.sfV[] = _grow_matrix(M.sfV[], newCap)
        M.sfN[] = _grow_matrix(M.sfN[], newCap)
        resize!(M.sfFac, newCap); resize!(M.sfAlive, newCap); resize!(M.sfMark, newCap)
        M.capSF[] = newCap
    end
    k = M.nSF[]
    pu = _proj_u3(M, f, M.vx[c], M.vy[c], M.vz[c])
    pw = _proj_w3(M, f, M.vx[c], M.vy[c], M.vz[c])
    if _o2f3(M, f, a, b, pu, pw) < 0
        b, c = c, b
    end
    M.sfV[][k, 1] = a; M.sfV[][k, 2] = b; M.sfV[][k, 3] = c
    M.sfN[][k, 1] = 0; M.sfN[][k, 2] = 0; M.sfN[][k, 3] = 0
    M.sfFac[k] = f
    M.sfAlive[k] = 1
    M.sfMark[k] = 0
    return k
end

# Add one segment from vertex a to vertex b. The facets fa and fb share it.
# For an axis-aligned segment the function stores the vertex with the
# smaller coordinate first. Return the segment number.
function _add_segment3!(M::NamedTuple, a::Int, b::Int, fa::Int, fb::Int)
    axis = 0
    dx = M.vx[a] != M.vx[b]
    dy = M.vy[a] != M.vy[b]
    dz = M.vz[a] != M.vz[b]
    if dx && !dy && !dz
        axis = 1
        M.vx[a] > M.vx[b] && ((a, b) = (b, a))
    elseif dy && !dx && !dz
        axis = 2
        M.vy[a] > M.vy[b] && ((a, b) = (b, a))
    elseif dz && !dx && !dy
        axis = 3
        M.vz[a] > M.vz[b] && ((a, b) = (b, a))
    end
    M.nS[] += 1
    if M.nS[] > M.capS[]
        newCap = 2 * M.capS[]
        M.segV[] = _grow_matrix(M.segV[], newCap)
        M.segFac[] = _grow_matrix(M.segFac[], newCap)
        resize!(M.segAxis, newCap); resize!(M.segGroup, newCap); resize!(M.segAlive, newCap)
        M.capS[] = newCap
    end
    s = M.nS[]
    M.segV[][s, 1] = a; M.segV[][s, 2] = b
    M.segFac[][s, 1] = fa; M.segFac[][s, 2] = fb
    M.segAxis[s] = axis
    M.segGroup[s] = 0
    M.segAlive[s] = 1
    M.segOf[a < b ? (a, b) : (b, a)] = s
    M.vOnSeg[a] = 1
    M.vOnSeg[b] = 1
    return s
end

# Build the subfacets of facet f from a list of vertex triples. Link the
# subfacets across shared edges. Make a segment for each boundary edge,
# or add the facet to the segment that exists.
function _facet_build3!(M::NamedTuple, f::Int, tris::Vector{NTuple{3,Int}})
    first = 0
    edgeOwner = Dict{Tuple{Int,Int},Tuple{Int,Int}}()
    ids = Int[]
    for (a, b, c) in tris
        k = _new_sf3!(M, a, b, c, f)
        first == 0 && (first = k)
        push!(ids, k)
    end
    for k in ids
        for i in 1:3
            u = M.sfV[][k, i % 3 + 1]
            w = M.sfV[][k, (i + 1) % 3 + 1]
            key = u < w ? (u, w) : (w, u)
            if haskey(edgeOwner, key)
                k2, i2 = edgeOwner[key]
                M.sfN[][k, i] = k2
                M.sfN[][k2, i2] = k
            else
                edgeOwner[key] = (k, i)
            end
        end
    end
    M.facSF[f] = first
    for k in ids
        for i in 1:3
            M.sfN[][k, i] == 0 || continue
            u = M.sfV[][k, i % 3 + 1]
            w = M.sfV[][k, (i + 1) % 3 + 1]
            key = u < w ? (u, w) : (w, u)
            s = get(M.segOf, key, 0)
            if s == 0
                _add_segment3!(M, u, w, f, 0)
            else
                M.segFac[][s, 2] == 0 || error("internal error: a segment has more than two facets")
                M.segFac[][s, 2] = f
            end
        end
    end
    return nothing
end

# Walk inside facet f from subfacet start to the subfacet that holds the
# projected point (pu, pw). The walk crosses an edge when the point lies
# beyond it. A boundary edge with the end vertices hintA and hintB does
# not stop the walk as an error. The point lies on that edge.
# Return a code and a number.
#   1, k   the point lies in subfacet k or on its boundary
#   2, s   the walk reached a boundary edge of segment s
#   3, v   the point equals a vertex v
function _facet_locate3(M::NamedTuple, f::Int, pu::Float64, pw::Float64, start::Int, hintA::Int, hintB::Int)
    code, id = _facet_walk3(M, f, pu, pw, start, hintA, hintB)
    code == 2 || return code, id
    # A facet with a hole is not convex. The walk can stop at the edge of the hole although the point
    # lies in the facet. Search all subfacets of the facet for the point.
    for k in 1:M.nSF[]
        (M.sfAlive[k] == 1 && M.sfFac[k] == f) || continue
        inside = true
        for i in 1:3
            u = M.sfV[][k, i]
            w = M.sfV[][k, i % 3 + 1]
            if _o2f3(M, f, u, w, pu, pw) < 0
                # The point of a segment split lies on its segment, which can be an edge of the subfacet.
                if (u == hintA && w == hintB) || (u == hintB && w == hintA) || _near_line3(M, f, u, w, pu, pw)
                    continue
                end
                inside = false
                break
            end
        end
        inside || continue
        for i in 1:3
            v = M.sfV[][k, i]
            if _proj_u3(M, f, M.vx[v], M.vy[v], M.vz[v]) == pu && _proj_w3(M, f, M.vx[v], M.vy[v], M.vz[v]) == pw
                return 3, v
            end
        end
        return 1, k
    end
    return code, id
end

# The walk of _facet_locate3 without the search of the whole facet.
function _facet_walk3(M::NamedTuple, f::Int, pu::Float64, pw::Float64, start::Int, hintA::Int, hintB::Int)
    k = start
    steps = 0
    limit = 10 * M.nSF[] + 1000
    while true
        steps += 1
        steps > limit && error("internal error: facet location does not end")
        moved = false
        for j in 0:2
            i = mod(steps + j, 3) + 1
            u = M.sfV[][k, i % 3 + 1]
            w = M.sfV[][k, (i + 1) % 3 + 1]
            if _o2f3(M, f, u, w, pu, pw) < 0
                n = M.sfN[][k, i]
                if n == 0
                    if (u == hintA && w == hintB) || (u == hintB && w == hintA) || _near_line3(M, f, u, w, pu, pw)
                        continue
                    end
                    key = u < w ? (u, w) : (w, u)
                    return 2, get(M.segOf, key, 0)
                end
                k = n
                moved = true
                break
            end
        end
        if !moved
            for i in 1:3
                v = M.sfV[][k, i]
                if _proj_u3(M, f, M.vx[v], M.vy[v], M.vz[v]) == pu && _proj_w3(M, f, M.vx[v], M.vy[v], M.vz[v]) == pw
                    return 3, v
                end
            end
            return 1, k
        end
    end
end

# Insert the vertex v into facet f. The subfacet k0 holds the point or is
# next to it. A boundary edge with the end vertices hintA and hintB holds
# the point exactly. The function never makes a flat subfacet on a
# boundary edge that holds the point. The new subfacets are in M.newSF.
function _facet_insert3!(M::NamedTuple, f::Int, v::Int, k0::Int, hintA::Int, hintB::Int)
    pu = _proj_u3(M, f, M.vx[v], M.vy[v], M.vz[v])
    pw = _proj_w3(M, f, M.vx[v], M.vy[v], M.vz[v])
    empty!(M.cavSF)
    empty!(M.stack)
    M.stamp[] += 1
    st = M.stamp[]
    push!(M.cavSF, k0)
    push!(M.stack, k0)
    M.sfMark[k0] = st
    while !isempty(M.stack)
        k = pop!(M.stack)
        for i in 1:3
            n = M.sfN[][k, i]
            n == 0 && continue
            mk = M.sfMark[n]
            (mk == st || mk == -st) && continue
            if _incircle_sf3(M, n, pu, pw) > 0
                M.sfMark[n] = st
                push!(M.cavSF, n)
                push!(M.stack, n)
            else
                M.sfMark[n] = -st
            end
        end
    end
    empty!(M.newSF)
    for k in M.cavSF
        for i in 1:3
            n = M.sfN[][k, i]
            if n != 0 && M.sfMark[n] == st
                continue
            end
            a = M.sfV[][k, i % 3 + 1]
            b = M.sfV[][k, (i + 1) % 3 + 1]
            if n == 0
                onHint = (a == hintA && b == hintB) || (a == hintB && b == hintA)
                if onHint || _o2f3(M, f, a, b, pu, pw) == 0 || _near_line3(M, f, a, b, pu, pw)
                    continue
                end
            end
            nn = _new_sf3!(M, v, a, b, f)
            M.sfN[][nn, 1] = n
            if n != 0
                for j in 1:3
                    M.sfN[][n, j] == k && (M.sfN[][n, j] = nn)
                end
            end
            M.tmpSF[a] = nn
            push!(M.newSF, nn)
        end
    end
    for nn in M.newSF
        b = M.sfV[][nn, 3]
        t = M.tmpSF[b]
        if t != 0
            M.sfN[][nn, 2] = t
            M.sfN[][t, 3] = nn
        end
    end
    for nn in M.newSF
        M.tmpSF[M.sfV[][nn, 2]] = 0
    end
    for k in M.cavSF
        M.sfAlive[k] = 0
    end
    isempty(M.newSF) && error("internal error: a facet insertion made no subfacet")
    M.facSF[f] = M.newSF[1]
    return nothing
end

# Set the subfacet number on the faces of the cells M.newCells. A new
# subfacet that is not a face of the 3-D triangulation goes to queue B as
# a forced entry. Call the function after a facet insertion.
function _link_subfacets3!(M::NamedTuple)
    for nn in M.newSF
        a = M.sfV[][nn, 1]; b = M.sfV[][nn, 2]; d = M.sfV[][nn, 3]
        found = false
        for c in M.newCells
            ha = 0; hb = 0; hd = 0
            for i in 1:4
                v = M.cellV[][c, i]
                v == a && (ha = i)
                v == b && (hb = i)
                v == d && (hd = i)
            end
            (ha != 0 && hb != 0 && hd != 0) || continue
            li = 10 - ha - hb - hd
            M.cellF[][c, li] = nn
            n = M.cellN[][c, li]
            n != 0 && (M.cellF[][n, _slot_of3(M, n, c)] = nn)
            found = true
            break
        end
        found || _qpush!(M.qB, 2 * nn + 1)
    end
    return nothing
end

# ── Input geometry ───────────────────────────────────────────────────────

# Return the two axes that lie in a face with the normal axis a.
@inline _plane_axes(a::Int) = a == 1 ? (2, 3) : (a == 2 ? (1, 3) : (1, 2))

# Build the vertices, the facets, and the segments of an axis-aligned
# box. The box has the corner lo and n cells along each axis. A cell has
# the width delta[a] along the axis a. The numbers lo and delta must be
# multiples of one power of two, so that every lattice coordinate is
# exact. The array labels holds the label of each face in the order xmin,
# xmax, ymin, ymax, zmin, zmax. A vertex gets the lowest label of the
# faces that it lies on. The function does not insert the vertices into
# the 3-D triangulation. It returns the opposite corner of the box.
function _build_box_plc3!(M::NamedTuple, lo::NTuple{3,Float64}, delta::NTuple{3,Float64},
                         n::NTuple{3,Int}, labels::NTuple{6,Int})
    hi = (lo[1] + n[1] * delta[1], lo[2] + n[2] * delta[2], lo[3] + n[3] * delta[3])
    s = [collect(0.0:Float64(n[a])) for a in 1:3]
    lattice = Dict{NTuple{3,Int},Int}()
    # The label of a boundary lattice point is the lowest label of its faces.
    function label_of(idx::NTuple{3,Int})
        best = typemax(Int)
        for a in 1:3
            if idx[a] == 0
                best = min(best, labels[2 * (a - 1) + 1])
            end
            if idx[a] == n[a]
                best = min(best, labels[2 * (a - 1) + 2])
            end
        end
        return best
    end
    function add_point!(idx::NTuple{3,Int}, x::Float64, y::Float64, z::Float64)
        lattice[idx] = _add_vertex3!(M, x, y, z, label_of(idx), 0)
    end
    # Corners.
    for iz in 0:1, iy in 0:1, ix in 0:1
        idx = (ix * n[1], iy * n[2], iz * n[3])
        add_point!(idx, ix == 0 ? lo[1] : hi[1], iy == 0 ? lo[2] : hi[2], iz == 0 ? lo[3] : hi[3])
    end
    # Points inside the 12 edges. Point k is lo + k * delta.
    for a in 1:3
        b, c = _plane_axes(a)
        for p in 0:1, q in 0:1
            n[a] >= 2 || continue
            cnt = n[a] - 1
            xs = zeros(Float64, cnt); ys = zeros(Float64, cnt); zs = zeros(Float64, cnt)
            p0 = [0.0, 0.0, 0.0]
            p0[a] = lo[a]
            p0[b] = p == 0 ? lo[b] : hi[b]
            p0[c] = q == 0 ? lo[c] : hi[c]
            p1 = copy(p0)
            p1[a] = lo[a] + delta[a]
            line_points_kernel(p0[1], p0[2], p0[3], p1[1], p1[2], p1[3], s[a], 2, n[a], 0, xs, ys, zs)
            for k in 1:cnt
                idx = [0, 0, 0]
                idx[a] = k; idx[b] = p * n[b]; idx[c] = q * n[c]
                add_point!((idx[1], idx[2], idx[3]), xs[k], ys[k], zs[k])
            end
        end
    end
    # Interior grid points of the 6 faces, and the facets.
    for a in 1:3, side in 0:1
        b, c = _plane_axes(a)
        n1 = n[b]; n2 = n[c]
        if n1 >= 2 && n2 >= 2
            cnt = (n1 - 1) * (n2 - 1)
            xs = zeros(Float64, cnt); ys = zeros(Float64, cnt); zs = zeros(Float64, cnt)
            o = [lo[1], lo[2], lo[3]]
            o[a] = side == 0 ? lo[a] : hi[a]
            u = [0.0, 0.0, 0.0]; w = [0.0, 0.0, 0.0]
            u[b] = delta[b]; w[c] = delta[c]
            rect_grid_points_kernel(o[1], o[2], o[3], u[1], u[2], u[3], w[1], w[2], w[3], s[b], s[c], n1, n2, 0, xs, ys, zs)
            for jl in 1:n2 - 1, il in 1:n1 - 1
                idx = [0, 0, 0]
                idx[a] = side * n[a]; idx[b] = il; idx[c] = jl
                k = (jl - 1) * (n1 - 1) + il
                add_point!((idx[1], idx[2], idx[3]), xs[k], ys[k], zs[k])
            end
        end
        fid = _add_facet3!(M, labels[2 * (a - 1) + side + 1], a)
        tris = NTuple{3,Int}[]
        vid(i, j) = begin
            idx = [0, 0, 0]
            idx[a] = side * n[a]; idx[b] = i; idx[c] = j
            lattice[(idx[1], idx[2], idx[3])]
        end
        for j in 0:n2 - 1, i in 0:n1 - 1
            push!(tris, (vid(i, j), vid(i + 1, j), vid(i + 1, j + 1)))
            push!(tris, (vid(i, j), vid(i + 1, j + 1), vid(i, j + 1)))
        end
        _facet_build3!(M, fid, tris)
    end
    return hi
end

# Return the number of cells and the cell width of one piece of a lattice
# axis. The piece has the length len. The width is a multiple of qLat, so
# that every lattice coordinate is exact.
function _lattice_piece3(len::Float64, hMax::Float64, qLat::Float64)
    n = max(1, ceil(Int, len / hMax))
    return n, round(len / n / qLat) * qLat
end

# Build the lattice coordinates of a box with a step. Each axis has the
# coordinate array X, Y or Z. The step corner lies on the lattice. Return
# the three arrays and the lattice indices ix0 and jy0 of the corner. The
# box size changes by less than 1e-11 of its length.
function _step_lattice3(qLat::Float64, L::NTuple{3,Float64}, xs::Float64, h::Float64, hMax::Float64)
    nx1, dx1 = _lattice_piece3(xs, hMax, qLat)
    xsq = nx1 * dx1
    nx2, dx2 = _lattice_piece3(L[1] - xsq, hMax, qLat)
    ny1, dy1 = _lattice_piece3(h, hMax, qLat)
    hq = ny1 * dy1
    ny2, dy2 = _lattice_piece3(L[2] - hq, hMax, qLat)
    nz, dz = _lattice_piece3(L[3], hMax, qLat)
    X = vcat([i * dx1 for i in 0:nx1], [xsq + k * dx2 for k in 1:nx2])
    Y = vcat([j * dy1 for j in 0:ny1], [hq + k * dy2 for k in 1:ny2])
    Z = [k * dz for k in 0:nz]
    return X, Y, Z, nx1, ny1
end

# Build the vertices, the facets, and the segments of a box with a step.
# The domain is the box minus the block [0, xs] x [0, h] x all z. The
# lattice has the coordinates X, Y and Z. The corner of the step has the
# lattice indices ix0 and jy0. The boundary has 10 rectangular facets. The
# front and the back each have 2 facets, because an L shape is not
# convex. The labels are 1 to 6 for the box sides, 7 for the step floor
# and 8 for the step face. A vertex gets the lowest label of the facets
# that it lies on. The function does not insert the vertices into the
# 3-D triangulation.
function _build_step_plc3!(M::NamedTuple, X::Vector{Float64}, Y::Vector{Float64}, Z::Vector{Float64}, ix0::Int, jy0::Int)
    nn = (length(X) - 1, length(Y) - 1, length(Z) - 1)
    ax = (X, Y, Z)
    NX, NY, NZ = nn
    # One facet: the normal axis a, its lattice index ia, the ranges b0:b1
    # and c0:c1 along the two other axes, and the label.
    facets = [(1, 0, jy0, NY, 0, NZ, 1),       # xmin, above the step
              (1, NX, 0, NY, 0, NZ, 2),        # xmax
              (2, 0, ix0, NX, 0, NZ, 3),       # ymin, behind the step
              (2, NY, 0, NX, 0, NZ, 4),        # ymax
              (3, 0, ix0, NX, 0, NY, 5),       # zmin, rectangle behind the step
              (3, 0, 0, ix0, jy0, NY, 5),      # zmin, rectangle above the step
              (3, NZ, ix0, NX, 0, NY, 6),      # zmax, rectangle behind the step
              (3, NZ, 0, ix0, jy0, NY, 6),     # zmax, rectangle above the step
              (2, jy0, 0, ix0, 0, NZ, 7),      # step floor
              (1, ix0, 0, jy0, 0, NZ, 8)]      # step face
    function lattice_index(a::Int, ia::Int, ib::Int, ic::Int)
        b, c = _plane_axes(a)
        idx = [0, 0, 0]
        idx[a] = ia; idx[b] = ib; idx[c] = ic
        return (idx[1], idx[2], idx[3])
    end
    # The label of a lattice point is the lowest label of its facets.
    label = Dict{NTuple{3,Int},Int}()
    for (a, ia, b0, b1, c0, c1, lab) in facets
        for ic in c0:c1, ib in b0:b1
            key = lattice_index(a, ia, ib, ic)
            label[key] = min(get(label, key, typemax(Int)), lab)
        end
    end
    lattice = Dict{NTuple{3,Int},Int}()
    for key in sort(collect(keys(label)))
        lattice[key] = _add_vertex3!(M, X[key[1] + 1], Y[key[2] + 1], Z[key[3] + 1], label[key], 0)
    end
    for (a, ia, b0, b1, c0, c1, lab) in facets
        fid = _add_facet3!(M, lab, a)
        tris = NTuple{3,Int}[]
        vid(ib, ic) = lattice[lattice_index(a, ia, ib, ic)]
        for jc in c0:c1 - 1, ib in b0:b1 - 1
            push!(tris, (vid(ib, jc), vid(ib + 1, jc), vid(ib + 1, jc + 1)))
            push!(tris, (vid(ib, jc), vid(ib + 1, jc + 1), vid(ib, jc + 1)))
        end
        _facet_build3!(M, fid, tris)
    end
    return nothing
end

# Build the lattice of a box with bodies on its faces. Each axis has breakpoints at the two ends
# of the box and at the two faces of every body on a wall. Between two breakpoints the cells have
# the same width. A box with a step has one more breakpoint on the axes x and y, at the two faces of the
# step in stepLines. The width is a multiple of qLat. A piece that lies in the extent of a body has cells
# of about hObs. The other pieces have cells of about hMax. Return the coordinate arrays X, Y, Z
# and a list with the lattice indices of each body on a wall.
function _wall_lattice3(qLat::Float64, L::NTuple{3,Float64}, hMax::Float64, hObs::Float64,
                        obsCx::Vector{Float64}, obsCy::Vector{Float64}, obsCz::Vector{Float64},
                        obsHx::Vector{Float64}, obsHy::Vector{Float64}, obsHz::Vector{Float64}, touch::Vector{Int},
                        stepLines::NTuple{2,Float64} = (0.0, 0.0))
    ctr = (obsCx, obsCy, obsCz)
    hlf = (obsHx, obsHy, obsHz)
    wallIds = [k for k in eachindex(touch) if touch[k] != 0]
    tol = 1.0e-9 * maximum(L)
    coords = Vector{Vector{Float64}}()
    breakVal = Vector{Vector{Float64}}()
    breakIdx = Vector{Vector{Int}}()
    for a in 1:3
        brk = Float64[0.0, L[a]]
        # The line of the step on the axes x and y.
        a <= 2 && stepLines[a] > 0.0 && push!(brk, stepLines[a])
        for k in wallIds
            push!(brk, ctr[a][k] - hlf[a][k]); push!(brk, ctr[a][k] + hlf[a][k])
        end
        sort!(brk)
        uniq = Float64[brk[1]]
        for v in brk[2:end]
            v - uniq[end] > tol && push!(uniq, v)
        end
        xs = Float64[0.0]
        idxOf = Int[0]
        for q in 1:length(uniq) - 1
            len = uniq[q + 1] - uniq[q]
            mid = 0.5 * (uniq[q] + uniq[q + 1])
            fine = any(k -> ctr[a][k] - hlf[a][k] < mid < ctr[a][k] + hlf[a][k], wallIds)
            h = fine ? hObs : hMax
            n = max(1, ceil(Int, len / h - 1.0e-9))
            d = round(len / n / qLat) * qLat
            for m in 1:n
                push!(xs, xs[end] + d)
            end
            push!(idxOf, length(xs) - 1)
        end
        push!(coords, xs)
        push!(breakVal, uniq)
        push!(breakIdx, idxOf)
    end
    X = coords[1]; Y = coords[2]; Z = coords[3]
    brkAll = ((breakVal[1], breakIdx[1]), (breakVal[2], breakIdx[2]), (breakVal[3], breakIdx[3]))
    boxes = NamedTuple[]
    for k in wallIds
        lo = zeros(Int, 3); hi = zeros(Int, 3)
        for a in 1:3
            vals, idx = brkAll[a]
            lo[a] = idx[argmin(abs.(vals .- (ctr[a][k] - hlf[a][k])))]
            hi[a] = idx[argmin(abs.(vals .- (ctr[a][k] + hlf[a][k])))]
        end
        push!(boxes, (lo = (lo[1], lo[2], lo[3]), hi = (hi[1], hi[2], hi[3]), label = 100 + (k - 1), face = touch[k], body = k))
    end
    return X, Y, Z, boxes
end

# Build the vertices, the facets and the segments of a box with bodies on its faces. The lattice
# has the coordinates X, Y and Z. The outer facets 1 to 6 are the faces of the box in the order
# xmin, xmax, ymin, ymax, zmin, zmax. With a step, ix0 and jy0 are the lattice indices of its corner.
# The facets are then those of the box with a step, and 7 and 8 are the step floor and the step face.
# A face that carries a body has a hole at the footprint. Each body has the 5 facets that are not on
# the face. Both sides of the footprint edge use the same vertices.
# A vertex gets the lowest label of the facets that it lies on. The function does not insert the
# vertices into the 3-D triangulation.
function _build_wall_plc3!(M::NamedTuple, X::Vector{Float64}, Y::Vector{Float64}, Z::Vector{Float64}, boxes,
                           rounds::Dict{Int,NamedTuple} = Dict{Int,NamedTuple}(), ix0::Int = 0, jy0::Int = 0)
    nn = (length(X) - 1, length(Y) - 1, length(Z) - 1)
    ax = (X, Y, Z)
    # One facet has the normal axis a, the lattice index ia and the label. It also has the ranges of
    # the two other axes. The list holes has the cells to skip, each as (ib0, ib1, ic0, ic1).
    facets = NamedTuple[]
    function add_facet_of!(a::Int, ia::Int, lab::Int, b0::Int, b1::Int, c0::Int, c1::Int)
        b, c = _plane_axes(a)
        holes = NTuple{4,Int}[(bx.lo[b], bx.hi[b], bx.lo[c], bx.hi[c]) for bx in boxes if bx.face == lab]
        push!(facets, (a = a, ia = ia, label = lab, holes = holes, b0 = b0, b1 = b1, c0 = c0, c1 = c1))
        return nothing
    end
    if ix0 == 0
        for a in 1:3, side in 0:1
            b, c = _plane_axes(a)
            add_facet_of!(a, side * nn[a], 2 * (a - 1) + side + 1, 0, nn[b], 0, nn[c])
        end
    else
        NX, NY, NZ = nn
        add_facet_of!(1, 0, 1, jy0, NY, 0, NZ)     # xmin, above the step
        add_facet_of!(1, NX, 2, 0, NY, 0, NZ)      # xmax
        add_facet_of!(2, 0, 3, ix0, NX, 0, NZ)     # ymin, behind the step
        add_facet_of!(2, NY, 4, 0, NX, 0, NZ)      # ymax
        # The front and the back are L shapes. Each is 2 rectangles. The ring of a round body goes into one
        # rectangle, so the line between the two must not cross the square of its footprint.
        for (lab, ia) in ((5, 0), (6, NZ))
            needX = false
            needY = false
            for bx in boxes
                (bx.face == lab && haskey(rounds, bx.body)) || continue
                needY = needY || bx.lo[1] < ix0 < bx.hi[1]
                needX = needX || bx.lo[2] < jy0 < bx.hi[2]
            end
            needX && needY && error("a round body across the line of the step and another one across the line of the step floor, both on the face $lab, are not possible yet. Move one of them")
            if needY
                add_facet_of!(3, ia, lab, 0, NX, jy0, NY)     # above the line of the floor
                add_facet_of!(3, ia, lab, ix0, NX, 0, jy0)    # behind the step, below that line
            else
                add_facet_of!(3, ia, lab, ix0, NX, 0, NY)     # behind the step
                add_facet_of!(3, ia, lab, 0, ix0, jy0, NY)    # above the step
            end
        end
        add_facet_of!(2, jy0, 7, 0, ix0, 0, NZ)    # step floor
        add_facet_of!(1, ix0, 8, 0, jy0, 0, NZ)    # step face
    end
    for bx in boxes
        # A round body has no box facets. Its surface comes from the cylinder builder.
        haskey(rounds, bx.body) && continue
        for a in 1:3, side in 0:1
            a == _face_axis(bx.face) && side == (_face_low(bx.face) ? 0 : 1) && continue
            b, c = _plane_axes(a)
            push!(facets, (a = a, ia = side == 0 ? bx.lo[a] : bx.hi[a], label = bx.label, holes = NTuple{4,Int}[],
                           b0 = bx.lo[b], b1 = bx.hi[b], c0 = bx.lo[c], c1 = bx.hi[c]))
        end
    end
    function lattice_index(a::Int, ia::Int, ib::Int, ic::Int)
        b, c = _plane_axes(a)
        idx = [0, 0, 0]
        idx[a] = ia; idx[b] = ib; idx[c] = ic
        return (idx[1], idx[2], idx[3])
    end
    inHole(f, ib, ic) = any(h -> h[1] <= ib < h[2] && h[3] <= ic < h[4], f.holes)
    # The triangles of each facet, as lattice keys. The label of a vertex is the lowest label of its facets.
    label = Dict{NTuple{3,Int},Int}()
    triKeys = Vector{Vector{NTuple{3,NTuple{3,Int}}}}()
    for f in facets
        keys3 = NTuple{3,NTuple{3,Int}}[]
        k(ib, ic) = lattice_index(f.a, f.ia, ib, ic)
        for jc in f.c0:f.c1 - 1, ib in f.b0:f.b1 - 1
            inHole(f, ib, jc) && continue
            push!(keys3, (k(ib, jc), k(ib + 1, jc), k(ib + 1, jc + 1)))
            push!(keys3, (k(ib, jc), k(ib + 1, jc + 1), k(ib, jc + 1)))
        end
        for t in keys3, key in t
            label[key] = min(get(label, key, typemax(Int)), f.label)
        end
        push!(triKeys, keys3)
    end
    lattice = Dict{NTuple{3,Int},Int}()
    for key in sort(collect(keys(label)))
        lattice[key] = _add_vertex3!(M, X[key[1] + 1], Y[key[2] + 1], Z[key[3] + 1], label[key], 0)
    end
    # A round body: its surface and the ring of triangles between the footprint and the rim. The
    # ring of triangles belongs to the facet of the box face.
    extra = Dict{Int,Vector{NTuple{3,Int}}}()
    for bx in boxes
        haskey(rounds, bx.body) || continue
        rd = rounds[bx.body]
        a = _face_axis(bx.face)
        side = _face_low(bx.face) ? 0 : 1
        # The lattice index of the face that carries the body.
        iaFace = bx.face == 7 ? jy0 : (bx.face == 8 ? ix0 : side * nn[a])
        wallCoord = ax[a][iaFace + 1]
        rim = rd.kind == 3 ?
              _build_cylinder_plc3!(M, rd.cx, rd.cy, rd.cz, a, rd.R, rd.HL, rd.h, bx.label, side == 0 ? -1 : 1, bx.face, wallCoord) :
              _build_half_ellipsoid_plc3!(M, rd.cx, rd.cy, rd.cz, a, side, rd.ra, rd.h, bx.label, bx.face, wallCoord, rd.off)
        b, c = _plane_axes(a)
        ia = iaFace
        # The ring of lattice vertices around the footprint, in the angular frame of the cylinder.
        ctr = (rd.cx, rd.cy, rd.cz)
        keys = NTuple{3,Int}[]
        for ib in bx.lo[b]:bx.hi[b], ic in bx.lo[c]:bx.hi[c]
            (ib == bx.lo[b] || ib == bx.hi[b] || ic == bx.lo[c] || ic == bx.hi[c]) && push!(keys, lattice_index(a, ia, ib, ic))
        end
        angC = Float64[]
        for key in keys
            dx1 = ax[rim.a1][key[rim.a1] + 1] - ctr[rim.a1]
            dx2 = ax[rim.a2][key[rim.a2] + 1] - ctr[rim.a2]
            push!(angC, mod(atan(dx2, dx1), 2.0 * pi))
        end
        perm = sortperm(angC)
        holds(f) = f.a == a && f.ia == ia && f.label == bx.face && f.b0 <= bx.lo[b] && bx.hi[b] <= f.b1 && f.c0 <= bx.lo[c] && bx.hi[c] <= f.c1
        append!(get!(extra, findfirst(holds, facets), NTuple{3,Int}[]),
                _ring_band3(angC[perm], Int[lattice[keys[q]] for q in perm], rim.ang, rim.ids))
    end
    for (fi, f) in enumerate(facets)
        fid = _add_facet3!(M, f.label, f.a)
        tris = NTuple{3,Int}[(lattice[t[1]], lattice[t[2]], lattice[t[3]]) for t in triKeys[fi]]
        haskey(extra, fi) && append!(tris, extra[fi])
        _facet_build3!(M, fid, tris)
    end
    return nothing
end

# Build an icosphere with the given number of subdivisions. Return the
# direction vectors of the vertices (n-by-3) and the triangles.
function _icosphere3(level::Int)
    t = (1.0 + sqrt(5.0)) / 2.0
    dirs = Vector{NTuple{3,Float64}}()
    for (x, y, z) in ((-1.0, t, 0.0), (1.0, t, 0.0), (-1.0, -t, 0.0), (1.0, -t, 0.0),
                      (0.0, -1.0, t), (0.0, 1.0, t), (0.0, -1.0, -t), (0.0, 1.0, -t),
                      (t, 0.0, -1.0), (t, 0.0, 1.0), (-t, 0.0, -1.0), (-t, 0.0, 1.0))
        len = sqrt(x * x + y * y + z * z)
        push!(dirs, (x / len, y / len, z / len))
    end
    tris = NTuple{3,Int}[(1, 12, 6), (1, 6, 2), (1, 2, 8), (1, 8, 11), (1, 11, 12),
                         (2, 6, 10), (6, 12, 5), (12, 11, 3), (11, 8, 7), (8, 2, 9),
                         (4, 10, 5), (4, 5, 3), (4, 3, 7), (4, 7, 9), (4, 9, 10),
                         (5, 10, 6), (3, 5, 12), (7, 3, 11), (9, 7, 8), (10, 9, 2)]
    for _ in 1:level
        cache = Dict{Tuple{Int,Int},Int}()
        function midpoint(i::Int, j::Int)
            key = i < j ? (i, j) : (j, i)
            haskey(cache, key) && return cache[key]
            p = dirs[i]; q = dirs[j]
            mx = p[1] + q[1]; my = p[2] + q[2]; mz = p[3] + q[3]
            len = sqrt(mx * mx + my * my + mz * mz)
            push!(dirs, (mx / len, my / len, mz / len))
            cache[key] = length(dirs)
            return length(dirs)
        end
        newTris = NTuple{3,Int}[]
        for (a, b, c) in tris
            ab = midpoint(a, b); bc = midpoint(b, c); ca = midpoint(c, a)
            push!(newTris, (a, ab, ca)); push!(newTris, (b, bc, ab))
            push!(newTris, (c, ca, bc)); push!(newTris, (ab, bc, ca))
        end
        tris = newTris
    end
    out = zeros(Float64, length(dirs), 3)
    for (i, d) in enumerate(dirs)
        out[i, 1] = d[1]; out[i, 2] = d[2]; out[i, 3] = d[3]
    end
    return out, tris
end

# Return the number of icosphere subdivisions for a sphere of radius r and
# the target edge length h. The edge of an icosphere with L subdivisions
# is about 1.0515 * r / 2^L.
function _sphere_level3(r::Float64, h::Float64)
    level = 1
    while level < 6 && 1.0515 * r / 2^level > h
        level += 1
    end
    return level
end

# Return n numbers in [0, 1) from the generator SplitMix64 that starts at the given seed. Its stream is
# fixed by the code below. The stream of MersenneTwister changed between Julia 1.10 and Julia 1.11, so
# the same sphere gave two different meshes.
function _uniform_stream(seed::Int, n::Int)
    out = zeros(Float64, n)
    state = UInt64(seed)
    for i in 1:n
        state += 0x9e3779b97f4a7c15
        z = state
        z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
        z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
        z = z ⊻ (z >> 31)
        out[i] = Float64(z >> 11) * 2.0^-53
    end
    return out
end

# Build the vertices, the facets, and the segments of a sphere as an
# icosphere. Each triangle is one facet with the given label.
function _build_sphere_plc3!(M::NamedTuple, cx::Float64, cy::Float64, cz::Float64, r::Float64, level::Int, label::Int)
    dirs, tris = _icosphere3(level)
    n = size(dirs, 1)
    # The icosphere is exactly symmetric. Four of its vertices can lie on
    # one circle in one plane. A rounding error on a tilted facet then
    # makes a flat cell between the two ways to triangulate the circle.
    # A small jitter of the directions removes such circles. The
    # jitter is 0.2 percent of an edge. It is the same for every run, on
    # every machine and on every version of Julia.
    jitter = 0.002 * 1.0515 / 2^level
    u = _uniform_stream(1000 + label, 3 * n)
    rx = dirs[:, 1] .+ jitter .* (2.0 .* u[1:n] .- 1.0)
    ry = dirs[:, 2] .+ jitter .* (2.0 .* u[n+1:2n] .- 1.0)
    rz = dirs[:, 3] .+ jitter .* (2.0 .* u[2n+1:3n] .- 1.0)
    xs = zeros(Float64, n); ys = zeros(Float64, n); zs = zeros(Float64, n)
    sphere_project_kernel(cx, cy, cz, r, n, rx, ry, rz, 0, xs, ys, zs)
    ids = zeros(Int, n)
    for k in 1:n
        qx, qy, qz = _quantize_point3(M, xs[k], ys[k], zs[k])
        ids[k] = _add_vertex3!(M, qx, qy, qz, label, 0)
    end
    for (a, b, c) in tris
        va = ids[a]; vb = ids[b]; vc = ids[c]
        ux = M.vx[vb] - M.vx[va]; uy = M.vy[vb] - M.vy[va]; uz = M.vz[vb] - M.vz[va]
        wx = M.vx[vc] - M.vx[va]; wy = M.vy[vc] - M.vy[va]; wz = M.vz[vc] - M.vz[va]
        nx = abs(uy * wz - uz * wy); ny = abs(uz * wx - ux * wz); nz = abs(ux * wy - uy * wx)
        drop = (nx >= ny && nx >= nz) ? 1 : (ny >= nz ? 2 : 3)
        fid = _add_facet3!(M, label, drop)
        _facet_build3!(M, fid, [(va, vb, vc)])
    end
    return nothing
end

# Add the triangle (a, b, c) of vertex numbers as its own facet with the
# given label. The facet drops the axis along which its normal is the
# largest.
function _add_triangle_facet3!(M::NamedTuple, a::Int, b::Int, c::Int, label::Int)
    ux = M.vx[b] - M.vx[a]; uy = M.vy[b] - M.vy[a]; uz = M.vz[b] - M.vz[a]
    wx = M.vx[c] - M.vx[a]; wy = M.vy[c] - M.vy[a]; wz = M.vz[c] - M.vz[a]
    nx = abs(uy * wz - uz * wy); ny = abs(uz * wx - ux * wz); nz = abs(ux * wy - uy * wx)
    drop = (nx >= ny && nx >= nz) ? 1 : (ny >= nz ? 2 : 3)
    fid = _add_facet3!(M, label, drop)
    _facet_build3!(M, fid, [(a, b, c)])
    return nothing
end

# Return the vertex positions of an ellipsoid with the semi-axes ax, ay and
# az, from the direction vectors and the triangles of an icosphere. A scaled
# icosphere has small angles. The function treats each edge as a spring
# with the mean length, and puts each vertex back on the surface after a
# step. The function returns the positions and the smallest angle of the
# triangles in degrees. A triangle that turns over gives the angle 0.
function _relax_ellipsoid3(dirs::Matrix{Float64}, tris::Vector{NTuple{3,Int}}, ax::Float64, ay::Float64, az::Float64)
    n = size(dirs, 1)
    px = ax .* dirs[:, 1]; py = ay .* dirs[:, 2]; pz = az .* dirs[:, 3]
    edgeA = Int[]; edgeB = Int[]
    seen = Set{Tuple{Int,Int}}()
    for (a, b, c) in tris, (i, j) in ((a, b), (b, c), (c, a))
        key = i < j ? (i, j) : (j, i)
        key in seen && continue
        push!(seen, key)
        push!(edgeA, key[1]); push!(edgeB, key[2])
    end
    nE = length(edgeA)
    len = zeros(Float64, nE)
    fx = zeros(Float64, n); fy = zeros(Float64, n); fz = zeros(Float64, n)
    for _ in 1:300
        total = 0.0
        for e in 1:nE
            i = edgeA[e]; j = edgeB[e]
            len[e] = sqrt((px[j] - px[i])^2 + (py[j] - py[i])^2 + (pz[j] - pz[i])^2)
            total += len[e]
        end
        mean = total / nE
        fill!(fx, 0.0); fill!(fy, 0.0); fill!(fz, 0.0)
        for e in 1:nE
            i = edgeA[e]; j = edgeB[e]
            f = (len[e] - mean) / len[e]
            dx = f * (px[j] - px[i]); dy = f * (py[j] - py[i]); dz = f * (pz[j] - pz[i])
            fx[i] += dx; fy[i] += dy; fz[i] += dz
            fx[j] -= dx; fy[j] -= dy; fz[j] -= dz
        end
        for k in 1:n
            qx = px[k] + 0.3 * fx[k]; qy = py[k] + 0.3 * fy[k]; qz = pz[k] + 0.3 * fz[k]
            r = sqrt((qx / ax)^2 + (qy / ay)^2 + (qz / az)^2)
            px[k] = qx / r; py[k] = qy / r; pz[k] = qz / r
        end
    end
    for (a, b, c) in tris
        nx = (py[b] - py[a]) * (pz[c] - pz[a]) - (pz[b] - pz[a]) * (py[c] - py[a])
        ny = (pz[b] - pz[a]) * (px[c] - px[a]) - (px[b] - px[a]) * (pz[c] - pz[a])
        nz = (px[b] - px[a]) * (py[c] - py[a]) - (py[b] - py[a]) * (px[c] - px[a])
        nx * (px[a] + px[b] + px[c]) + ny * (py[a] + py[b] + py[c]) + nz * (pz[a] + pz[b] + pz[c]) > 0 ||
            return nothing, 0.0
    end
    # The mesher needs triangles without small angles. A triangle with an angle below 45 degrees
    # can start a refinement that does not end near its corner.
    minCos = -1.0; maxCos = 0.0
    for (a, b, c) in tris, (i, j, k) in ((a, b, c), (b, c, a), (c, a, b))
        ux = px[j] - px[i]; uy = py[j] - py[i]; uz = pz[j] - pz[i]
        wx = px[k] - px[i]; wy = py[k] - py[i]; wz = pz[k] - pz[i]
        cosA = (ux * wx + uy * wy + uz * wz) / (sqrt(ux * ux + uy * uy + uz * uz) * sqrt(wx * wx + wy * wy + wz * wz))
        maxCos = max(maxCos, cosA)
    end
    pos = zeros(Float64, n, 3)
    pos[:, 1] = px; pos[:, 2] = py; pos[:, 3] = pz
    return pos, rad2deg(acos(maxCos))
end

# Build the vertices, the facets, and the segments of an ellipsoid with
# the semi-axes ax, ay and az along the axes x, y and z. The surface is
# an icosphere that the writer scales along the axes and relaxes. Each
# triangle is one facet with the given label. The mesher needs triangles
# without an angle below 45 degrees, because a smaller angle can start a
# refinement that does not end near its corner. The function takes the
# next subdivision level, up to 5, when the angle is smaller. A fine level can still be too small. Then,
# if the first level is above 3, the surface of level 3 is split up to the first level.
function _build_ellipsoid_plc3!(M::NamedTuple, cx::Float64, cy::Float64, cz::Float64,
                                ax::Float64, ay::Float64, az::Float64, level::Int, label::Int)
    startLevel = level
    dirs, tris = _icosphere3(level)
    pos, minAngle = _relax_ellipsoid3(dirs, tris, ax, ay, az)
    while minAngle < 45.0 && level < 5
        level += 1
        dirs, tris = _icosphere3(level)
        pos, minAngle = _relax_ellipsoid3(dirs, tris, ax, ay, az)
    end
    if minAngle < 45.0 && startLevel > 3
        # The springs distort a fine surface of a long body. Relax at level 3 and split each triangle in 4.
        coarseDirs, coarseTris = _icosphere3(3)
        coarsePos, _ = _relax_ellipsoid3(coarseDirs, coarseTris, ax, ay, az)
        p1 = coarsePos[:, 1]; p2 = coarsePos[:, 2]; p3 = coarsePos[:, 3]
        splitTris = NTuple{3,Int}[Tuple(t) for t in coarseTris]
        for _ in 4:startLevel
            splitTris = _split_surface3!(p1, p2, p3, splitTris, ax, ay, az)
        end
        splitAngle = _smallest_angle_surface3(p1, p2, p3, splitTris)
        if splitAngle >= 45.0
            level = startLevel
            pos = hcat(p1, p2, p3)
            tris = splitTris
            dirs = pos
            minAngle = splitAngle
        end
    end
    minAngle >= 45.0 ||
        error("the ellipsoid is too stretched for the writer. " *
              (minAngle == 0.0 ? "A triangle of its surface turns over." : "The smallest angle of a surface triangle is $(round(minAngle, digits = 1)) degrees and the limit is 45.") *
              " Use radii that differ by a factor of 1.5 or less.")
    n = size(dirs, 1)
    # The jitter is 0.2 percent of the mean edge, and the same for every run.
    jitter = 0.002 * 1.0515 / 2^level * max(ax, ay, az)
    u = _uniform_stream(1000 + label, 3 * n)
    ids = zeros(Int, n)
    for k in 1:n
        # Move the point along each axis by the jitter, then put it back on the surface.
        qx = pos[k, 1] + jitter * (2.0 * u[k] - 1.0)
        qy = pos[k, 2] + jitter * (2.0 * u[n + k] - 1.0)
        qz = pos[k, 3] + jitter * (2.0 * u[2n + k] - 1.0)
        len = sqrt((qx / ax)^2 + (qy / ay)^2 + (qz / az)^2)
        qx, qy, qz = _quantize_point3(M, cx + qx / len, cy + qy / len, cz + qz / len)
        ids[k] = _add_vertex3!(M, qx, qy, qz, label, 0)
    end
    for (a, b, c) in tris
        _add_triangle_facet3!(M, ids[a], ids[b], ids[c], label)
    end
    return nothing
end

# Return the triangles of the band between two rings of vertices. The
# rings ring a and ring b have the angles angA and angB, in increasing
# order, and the vertex numbers idsA and idsB. The function advances
# along the ring with the next smaller angle, so the band has no
# crossing edge for any two counts of vertices.
function _ring_band3(angA::Vector{Float64}, idsA::Vector{Int}, angB::Vector{Float64}, idsB::Vector{Int})
    na = length(angA); nb = length(angB)
    tris = NTuple{3,Int}[]
    ia = 0; ib = 0
    while ia < na || ib < nb
        # The angle of the next vertex of a ring is the angle in the list, plus 2 pi after a wrap.
        tA = ia < na ? angA[(ia + 1) % na + 1] + (ia + 1 >= na ? 2.0 * pi : 0.0) : Inf
        tB = ib < nb ? angB[(ib + 1) % nb + 1] + (ib + 1 >= nb ? 2.0 * pi : 0.0) : Inf
        if ia < na && (ib >= nb || tA <= tB)
            push!(tris, (idsA[ia % na + 1], idsA[(ia + 1) % na + 1], idsB[ib % nb + 1]))
            ia += 1
        else
            push!(tris, (idsB[ib % nb + 1], idsB[(ib + 1) % nb + 1], idsA[ia % na + 1]))
            ib += 1
        end
    end
    return tris
end

# Build the vertices, the facets, and the segments of a cylinder. The
# axis of the cylinder is along the axis number axis (1, 2 or 3). R is
# the radius and HL is the half length. h is the target edge length.
# The side is a band of triangles. Each ring turns by half a step from
# the ring before it, so no 2 triangles are coplanar. Each side triangle
# is one facet. Each cap is one facet with rings of vertices at the
# radii R m / M. All the facets have the given label.
function _build_cylinder_plc3!(M::NamedTuple, cx::Float64, cy::Float64, cz::Float64, axis::Int,
                               R::Float64, HL::Float64, h::Float64, label::Int,
                               skipCap::Int = 0, rimLabel::Int = label, wallCoord::Float64 = 0.0)
    c = (cx, cy, cz)
    a1 = axis == 1 ? 2 : 1
    a2 = axis == 3 ? 2 : 3
    n = max(8, ceil(Int, 2.0 * pi * R / h))
    nz = max(1, ceil(Int, 2.0 * HL / h))
    nr = max(1, round(Int, R / h))
    dTheta = 2.0 * pi / n
    dz = 2.0 * HL / nz
    # The jitter is 0.2 percent of a step. It is the same on every machine.
    u = _uniform_stream(2000 + label, 2 * n * (nz + 1) + 4 * n * (nr + 1))
    ucur = 0
    nextU() = (ucur += 1; u[ucur])
    function addPoint(theta::Float64, rad::Float64, s::Float64, lab::Int = label, onWall::Bool = false)
        p = [c[1], c[2], c[3]]
        p[axis] += s
        # A vertex of the rim on a wall lies exactly on the plane of the wall.
        onWall && (p[axis] = wallCoord)
        p[a1] += rad * cos(theta)
        p[a2] += rad * sin(theta)
        qx, qy, qz = _quantize_point3(M, p[1], p[2], p[3])
        return _add_vertex3!(M, qx, qy, qz, lab, 0)
    end
    # Rings of the side. The rings 0 and nz are the rims of the caps.
    sideAng = Vector{Vector{Float64}}(); sideIds = Vector{Vector{Int}}()
    for k in 0:nz
        s = -HL + k * dz
        if k > 0 && k < nz
            s += 0.002 * dz * (2.0 * nextU() - 1.0)
        end
        ang = Float64[(j + 0.5 * (k % 2)) * dTheta + 0.002 * dTheta * (2.0 * nextU() - 1.0) for j in 0:n - 1]
        push!(sideAng, ang)
        onWall = (skipCap == -1 && k == 0) || (skipCap == 1 && k == nz)
        push!(sideIds, Int[addPoint(ang[j + 1], R, s, onWall ? rimLabel : label, onWall) for j in 0:n - 1])
    end
    for k in 1:nz
        for (a, b, cc) in _ring_band3(sideAng[k], sideIds[k], sideAng[k + 1], sideIds[k + 1])
            _add_triangle_facet3!(M, a, b, cc, label)
        end
    end
    # The caps. Each cap has a center vertex, nr - 1 inner rings, and the rim.
    for (kRim, sgn) in ((1, -1.0), (nz + 1, 1.0))
        # A cap on a wall is not part of the surface.
        ((skipCap == -1 && kRim == 1) || (skipCap == 1 && kRim == nz + 1)) && continue
        s = sgn * HL
        centerId = addPoint(0.0, 0.0, s)
        tris = NTuple{3,Int}[]
        prevAng = Float64[]; prevIds = [centerId]
        for m in 1:nr
            if m == nr
                ang = sideAng[kRim]; ids = sideIds[kRim]
            else
                nm = max(6, round(Int, n * m / nr))
                ang = Float64[(j + 0.5 * (m % 2)) * 2.0 * pi / nm + 0.002 * 2.0 * pi / nm * (2.0 * nextU() - 1.0) for j in 0:nm - 1]
                ids = Int[addPoint(ang[j + 1], R * m / nr, s) for j in 0:nm - 1]
            end
            if m == 1
                # The first ring joins the center vertex.
                for j in 1:length(ids)
                    push!(tris, (centerId, ids[j], ids[j % length(ids) + 1]))
                end
            else
                append!(tris, _ring_band3(prevAng, prevIds, ang, ids))
            end
            prevAng = ang; prevIds = ids
        end
        fid = _add_facet3!(M, label, axis)
        _facet_build3!(M, fid, tris)
    end
    skipCap == 0 && return nothing
    kWall = skipCap == -1 ? 1 : nz + 1
    return (ang = sideAng[kWall], ids = sideIds[kWall], a1 = a1, a2 = a2)
end

# Return the unit directions and the triangles of one half of an icosphere. The half is cut at a
# great circle that is normal to a vertex of the icosahedron. With 1 or more subdivisions, edges
# lie exactly on that circle, so no triangle is cut. The third component of a direction is 0 on the
# circle and positive elsewhere.
function _half_icosphere3(level::Int)
    dirs, tris = _icosphere3(level)
    t = (1.0 + sqrt(5.0)) / 2.0
    len = sqrt(1.0 + t * t)
    # The frame e1, e2, en. The vector en is the direction of the first vertex of the icosahedron.
    en = (-1.0 / len, t / len, 0.0)
    e1 = (0.0, 0.0, 1.0)
    e2 = (en[2] * e1[3] - en[3] * e1[2], en[3] * e1[1] - en[1] * e1[3], en[1] * e1[2] - en[2] * e1[1])
    idOf = zeros(Int, size(dirs, 1))
    out = NTuple{3,Float64}[]
    for k in 1:size(dirs, 1)
        un = dirs[k, 1] * en[1] + dirs[k, 2] * en[2] + dirs[k, 3] * en[3]
        un > -1.0e-9 || continue
        push!(out, (dirs[k, 1] * e1[1] + dirs[k, 2] * e1[2] + dirs[k, 3] * e1[3],
                    dirs[k, 1] * e2[1] + dirs[k, 2] * e2[2] + dirs[k, 3] * e2[3],
                    un < 1.0e-9 ? 0.0 : un))
        idOf[k] = length(out)
    end
    half = NTuple{3,Int}[(idOf[a], idOf[b], idOf[c]) for (a, b, c) in tris if idOf[a] != 0 && idOf[b] != 0 && idOf[c] != 0]
    return out, half
end

# Relax the surface of a half ellipsoid with the semi-axes q1, q2 (along the wall) and qn (normal
# to the wall). Each edge is a spring with the mean length. A vertex of the rim stays on the wall.
# Change p1, p2 and pn in place. Return the smallest angle of the triangles in degrees. A triangle
# that turns over gives the angle 0.
function _relax_half3!(p1::Vector{Float64}, p2::Vector{Float64}, pn::Vector{Float64}, onRim::AbstractVector{Bool},
                       tris::Vector{NTuple{3,Int}}, q1::Float64, q2::Float64, qn::Float64)
    n = length(p1)
    edgeA = Int[]; edgeB = Int[]
    seen = Set{Tuple{Int,Int}}()
    for (ia, ib, ic) in tris, (i, j) in ((ia, ib), (ib, ic), (ic, ia))
        key = i < j ? (i, j) : (j, i)
        key in seen && continue
        push!(seen, key)
        push!(edgeA, key[1]); push!(edgeB, key[2])
    end
    nE = length(edgeA)
    len = zeros(Float64, nE)
    f1 = zeros(Float64, n); f2 = zeros(Float64, n); fn = zeros(Float64, n)
    for _ in 1:300
        total = 0.0
        for e in 1:nE
            i = edgeA[e]; j = edgeB[e]
            len[e] = sqrt((p1[j] - p1[i])^2 + (p2[j] - p2[i])^2 + (pn[j] - pn[i])^2)
            total += len[e]
        end
        mean = total / nE
        fill!(f1, 0.0); fill!(f2, 0.0); fill!(fn, 0.0)
        for e in 1:nE
            i = edgeA[e]; j = edgeB[e]
            f = (len[e] - mean) / len[e]
            d1 = f * (p1[j] - p1[i]); d2 = f * (p2[j] - p2[i]); dn = f * (pn[j] - pn[i])
            f1[i] += d1; f2[i] += d2; fn[i] += dn
            f1[j] -= d1; f2[j] -= d2; fn[j] -= dn
        end
        for k in 1:n
            r1 = p1[k] + 0.3 * f1[k]; r2 = p2[k] + 0.3 * f2[k]
            # A vertex of the rim stays on the wall.
            rn = onRim[k] ? 0.0 : pn[k] + 0.3 * fn[k]
            rr = sqrt((r1 / q1)^2 + (r2 / q2)^2 + (rn / qn)^2)
            p1[k] = r1 / rr; p2[k] = r2 / rr; pn[k] = rn / rr
        end
    end
    for (a, b, c) in tris
        nx = (p2[b] - p2[a]) * (pn[c] - pn[a]) - (pn[b] - pn[a]) * (p2[c] - p2[a])
        ny = (pn[b] - pn[a]) * (p1[c] - p1[a]) - (p1[b] - p1[a]) * (pn[c] - pn[a])
        nz = (p1[b] - p1[a]) * (p2[c] - p2[a]) - (p2[b] - p2[a]) * (p1[c] - p1[a])
        nx * (p1[a] + p1[b] + p1[c]) + ny * (p2[a] + p2[b] + p2[c]) + nz * (pn[a] + pn[b] + pn[c]) > 0 || return 0.0
    end
    return _smallest_angle_surface3(p1, p2, pn, tris)
end

# Return the smallest angle of the triangles of a surface, in degrees.
function _smallest_angle_surface3(p1::Vector{Float64}, p2::Vector{Float64}, pn::Vector{Float64}, tris::Vector{NTuple{3,Int}})
    maxCos = 0.0
    for (ia, ib, ic) in tris, (i, j, k) in ((ia, ib, ic), (ib, ic, ia), (ic, ia, ib))
        ux = p1[j] - p1[i]; uy = p2[j] - p2[i]; uz = pn[j] - pn[i]
        wx = p1[k] - p1[i]; wy = p2[k] - p2[i]; wz = pn[k] - pn[i]
        maxCos = max(maxCos, (ux * wx + uy * wy + uz * wz) / (sqrt(ux * ux + uy * uy + uz * uz) * sqrt(wx * wx + wy * wy + wz * wz)))
    end
    return rad2deg(acos(maxCos))
end

# Split each triangle of the surface of an ellipsoid, or of a half of it, in 4. A new vertex is the midpoint of an edge. It
# moves along the ray from the center onto the ellipsoid with the semi-axes q1, q2 and qn. Append the new
# vertices to p1, p2 and pn. Return the new triangles. An edge of the rim gives a vertex of the rim.
function _split_surface3!(p1::Vector{Float64}, p2::Vector{Float64}, pn::Vector{Float64}, tris::Vector{NTuple{3,Int}},
                       q1::Float64, q2::Float64, qn::Float64)
    cache = Dict{Tuple{Int,Int},Int}()
    function midpoint(i::Int, j::Int)
        return get!(cache, i < j ? (i, j) : (j, i)) do
            m1 = 0.5 * (p1[i] + p1[j]); m2 = 0.5 * (p2[i] + p2[j]); mn = 0.5 * (pn[i] + pn[j])
            r = sqrt((m1 / q1)^2 + (m2 / q2)^2 + (mn / qn)^2)
            push!(p1, m1 / r); push!(p2, m2 / r); push!(pn, mn / r)
            length(p1)
        end
    end
    out = NTuple{3,Int}[]
    for (a, b, c) in tris
        ab = midpoint(a, b); bc = midpoint(b, c); ca = midpoint(c, a)
        push!(out, (a, ab, ca)); push!(out, (b, bc, ab))
        push!(out, (c, ca, bc)); push!(out, (ab, bc, ca))
    end
    return out
end

# Build the vertices and the facets of a half ellipsoid. The center lies on the wall. The semi-axes
# ra are in the order x, y, z. The axis number axis is normal to the wall. The value side is 0 for
# a wall at the low end of the axis. It is 1 for the high end. For a half sphere the surface is an
# octahedron of the half space. Each edge has m parts. The vertices go on the unit sphere and are
# then scaled. For unequal radii the surface is one half of a scaled icosphere. The mesher
# needs triangles without small angles. A half sphere needs 35 degrees. A half ellipsoid needs 45
# degrees, because with smaller angles the refinement made cells with no volume near the top. The
# function takes the next subdivision level, up to 5, when the angle is smaller. The vertices of the
# rim lie on the wall. They have the label rimLabel and the exact wall coordinate. A positive
# capOffset turns the half body into a cap with its center that distance outside the wall. Return the
# angles and the numbers of the rim vertices, in the order of increasing angle.
function _build_half_ellipsoid_plc3!(M::NamedTuple, cx::Float64, cy::Float64, cz::Float64, axis::Int, side::Int,
                                     ra::NTuple{3,Float64}, h::Float64, label::Int, rimLabel::Int, wallCoord::Float64,
                                     capOffset::Float64 = 0.0)
    c = (cx, cy, cz)
    a1 = axis == 1 ? 2 : 1
    a2 = axis == 3 ? 2 : 3
    sg = side == 0 ? 1.0 : -1.0
    q1 = ra[a1]; q2 = ra[a2]; qn = ra[axis]
    isSphere = ra[1] == ra[2] == ra[3]
    tris = NTuple{3,Int}[]
    p1 = Float64[]; p2 = Float64[]; pn = Float64[]
    onRim = falses(0)
    edgeSize = 0.0
    if isSphere
        m = max(2, ceil(Int, 0.5 * pi * max(q1, q2, qn) / h))
        # The lattice of the octahedron: the vertex keys and the triangles.
        index = Dict{NTuple{3,Int},Int}()
        keysList = NTuple{3,Int}[]
        function keyId(X::Int, Y::Int, Z::Int)
            key = (X, Y, Z)
            haskey(index, key) && return index[key]
            push!(keysList, key)
            index[key] = length(keysList)
            return length(keysList)
        end
        for sx in (1, -1), sy in (1, -1)
            vid(i, j) = keyId(sx * i, sy * j, m - i - j)
            # A mirrored quadrant gets the reverse order, so every triangle has its normal on the outside.
            for i in 0:m - 1, j in 0:m - 1 - i
                t1 = (vid(i, j), vid(i + 1, j), vid(i, j + 1))
                push!(tris, sx * sy > 0 ? t1 : (t1[1], t1[3], t1[2]))
                if i + j <= m - 2
                    t2 = (vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1))
                    push!(tris, sx * sy > 0 ? t2 : (t2[1], t2[3], t2[2]))
                end
            end
        end
        n = length(keysList)
        p1 = zeros(Float64, n); p2 = zeros(Float64, n); pn = zeros(Float64, n)
        onRim = falses(n)
        for k in 1:n
            X, Y, Z = keysList[k]
            len = sqrt(Float64(X * X + Y * Y + Z * Z))
            p1[k] = q1 * X / len; p2[k] = q2 * Y / len; pn[k] = qn * Z / len
            onRim[k] = Z == 0
        end
        minAngle = _relax_half3!(p1, p2, pn, onRim, tris, q1, q2, qn)
        minAngle >= 35.0 ||
            error("the half sphere surface has an angle of $(round(minAngle, digits = 1)) degrees and the limit is 35.")
        edgeSize = 0.5 * pi / m * max(q1, q2, qn)
    else
        level = _sphere_level3(max(q1, q2, qn), h)
        minAngle = 0.0
        while true
            # The springs distort a fine surface of a long body. So they act up to level 3 only. A finer
            # surface comes from splitting each triangle of the relaxed surface in 4.
            level0 = min(level, 3)
            dirs, tris = _half_icosphere3(level0)
            p1 = Float64[q1 * d[1] for d in dirs]; p2 = Float64[q2 * d[2] for d in dirs]; pn = Float64[qn * d[3] for d in dirs]
            onRim = BitVector([d[3] == 0.0 for d in dirs])
            minAngle = _relax_half3!(p1, p2, pn, onRim, tris, q1, q2, qn)
            for _ in level0 + 1:level
                tris = _split_surface3!(p1, p2, pn, tris, q1, q2, qn)
            end
            if level > level0
                onRim = BitVector([v == 0.0 for v in pn])
                minAngle = min(minAngle, _smallest_angle_surface3(p1, p2, pn, tris))
            end
            (minAngle >= 45.0 || level >= 5) && break
            level += 1
        end
        minAngle >= 45.0 ||
            error("the half ellipsoid is too stretched for the writer. " *
                  (minAngle == 0.0 ? "A triangle of its surface turns over." : "The smallest angle of a surface triangle is $(round(minAngle, digits = 1)) degrees and the limit is 45.") *
                  " Use radii with a largest to smallest ratio of 1.5 or less.")
        edgeSize = 1.0515 / 2^level * max(q1, q2, qn)
    end
    n = length(p1)
    # The jitter is 0.2 percent of the mean edge, and the same for every run.
    jitter = 0.002 * edgeSize
    u = _uniform_stream(3000 + label + 7 * _WALL_SEED[], 3 * n)
    ids = zeros(Int, n)
    for k in 1:n
        r1 = p1[k] + jitter * (2.0 * u[k] - 1.0)
        r2 = p2[k] + jitter * (2.0 * u[n + k] - 1.0)
        rn = onRim[k] ? 0.0 : pn[k] + jitter * (2.0 * u[2n + k] - 1.0)
        rr = sqrt((r1 / q1)^2 + (r2 / q2)^2 + (rn / qn)^2)
        r1 /= rr; r2 /= rr; rn /= rr
        if capOffset > 0.0
            # A cap with its center outside the face. Scale the polar angle of each vertex so that the rim
            # reaches the face. Use the frame where the body is a unit sphere. The lateral coordinates follow.
            Rc = qn
            thMax = acos(capOffset / Rc)
            th = acos(min(1.0, max(-1.0, rn / Rc)))
            thNew = th * thMax / (0.5 * pi)
            sinOld = sin(th)
            sc = sinOld > 1.0e-12 ? sin(thNew) / sinOld : thMax / (0.5 * pi)
            r1 *= sc; r2 *= sc
            rn = Rc * cos(thNew) - capOffset
        end
        p = [c[1], c[2], c[3]]
        p[a1] += r1
        p[a2] += r2
        p[axis] = onRim[k] ? wallCoord : wallCoord + sg * rn
        qx, qy, qz = _quantize_point3(M, p[1], p[2], p[3])
        ids[k] = _add_vertex3!(M, qx, qy, qz, onRim[k] ? rimLabel : label, 0)
    end
    for (ia, ib, ic) in tris
        _add_triangle_facet3!(M, ids[ia], ids[ib], ids[ic], label)
    end
    # The rim, sorted by the angle around the center.
    rimList = [k for k in 1:n if onRim[k]]
    coordOf(v::Int, d::Int) = d == 1 ? M.vx[v] : (d == 2 ? M.vy[v] : M.vz[v])
    angs = Float64[mod(atan(coordOf(ids[k], a2) - c[a2], coordOf(ids[k], a1) - c[a1]), 2.0 * pi) for k in rimList]
    perm = sortperm(angs)
    return (ang = angs[perm], ids = Int[ids[rimList[q]] for q in perm], a1 = a1, a2 = a2)
end

# Link the opposite faces and the box edges of the outer boundary that
# mirror each other. A plain box has the outer facets 1 to 6. Each
# periodic axis links the two faces that are normal to it. A box with a
# step (withStep true) has the outer facets 1 to 10, and only the axis z
# can be periodic. The facets 5 and 6 at z = lo link to the facets 7 and 8
# at z = hi. Segments on the outer edges that map onto each other form a
# group.
function _setup_periodic3!(M::NamedTuple, lo::NTuple{3,Float64}, hi::NTuple{3,Float64}, per::NTuple{3,Bool}, withStep::Bool = false)
    nOuter = withStep ? 10 : 6
    if withStep
        if per[3]
            for (f0, f1) in ((5, 7), (6, 8))
                M.facMate[f0] = f1; M.facMate[f1] = f0
                M.facMateAxis[f0] = 3; M.facMateAxis[f1] = 3
                M.facMateCoord[f0] = hi[3]; M.facMateCoord[f1] = lo[3]
            end
        end
    else
        for a in 1:3
            per[a] || continue
            f0 = 2 * (a - 1) + 1
            f1 = f0 + 1
            M.facMate[f0] = f1; M.facMate[f1] = f0
            M.facMateAxis[f0] = a; M.facMateAxis[f1] = a
            M.facMateCoord[f0] = hi[a]; M.facMateCoord[f1] = lo[a]
        end
    end
    keyOf = Dict{NTuple{5,Float64},Int}()
    empty!(M.groups)
    for s in 1:M.nS[]
        ax = M.segAxis[s]
        ax == 0 && continue
        (M.segFac[][s, 1] in 1:nOuter && M.segFac[][s, 2] in 1:nOuter) || continue
        a = M.segV[][s, 1]; b = M.segV[][s, 2]
        pa = (M.vx[a], M.vy[a], M.vz[a])
        pb = (M.vx[b], M.vy[b], M.vz[b])
        b1, c1 = _plane_axes(ax)
        canon(d, val) = (per[d] && val == hi[d]) ? lo[d] : val
        key = (Float64(ax), pa[ax], pb[ax], canon(b1, pa[b1]), canon(c1, pa[c1]))
        g = get(keyOf, key, 0)
        if g == 0
            push!(M.groups, Int[])
            g = length(M.groups)
            keyOf[key] = g
        end
        push!(M.groups[g], s)
        M.segGroup[s] = g
    end
    return nothing
end

# ── Scanning for work ────────────────────────────────────────────────────

# Examine the cells ids[1:n]. Queue each segment that an apex vertex
# encroaches on, and each subfacet that an apex vertex encroaches on.
# When M.doBad is true, queue each cell in the domain that is too large
# or has a shape that is too poor.
function _scan3!(M::NamedTuple, ids::Vector{Int}, n::Int)
    nPair = 0
    for k in 1:n
        c = ids[k]
        for (la, lb) in _tet_local_edges()
            s = _seg_of_edge3(M, M.cellV[][c, la], M.cellV[][c, lb])
            s == 0 && continue
            for l in 1:4
                (l == la || l == lb) && continue
                nPair += 1
                _ws3!(M, nPair)
                t = M.cellV[][c, l]
                M.wSeg[nPair] = s
                M.wTx[nPair] = M.vx[t]; M.wTy[nPair] = M.vy[t]; M.wTz[nPair] = M.vz[t]
            end
        end
    end
    if nPair > 0
        segment_encroach_3d_kernel(M.segV[], M.vx, M.vy, M.vz, M.wSeg, M.wTx, M.wTy, M.wTz, nPair, M.wFlag)
        for k in 1:nPair
            M.wFlag[k] == 1 && _qpush!(M.qA, 2 * M.wSeg[k])
        end
    end
    nPair = 0
    for k in 1:n
        c = ids[k]
        for i in 1:4
            s = _live_sf3(M, c, i)
            s == 0 && continue
            nPair += 1
            _ws3!(M, nPair)
            t = M.cellV[][c, i]
            M.wSeg[nPair] = s
            M.wTx[nPair] = M.vx[t]; M.wTy[nPair] = M.vy[t]; M.wTz[nPair] = M.vz[t]
        end
    end
    if nPair > 0
        subfacet_encroach_kernel(M.sfV[], M.vx, M.vy, M.vz, M.wSeg, M.wTx, M.wTy, M.wTz, nPair, M.wFlag)
        for k in 1:nPair
            M.wFlag[k] == 1 && _qpush!(M.qB, 2 * M.wSeg[k])
        end
    end
    if M.doBad[]
        nIn = 0
        for k in 1:n
            c = ids[k]
            if M.cellAlive[c] == 1 && M.cellIn[c] == 1
                nIn += 1
                _ws3!(M, nIn)
                M.wCell[nIn] = c
            end
        end
        nIn > 0 && _bad_cells3!(M, nIn, true)
    end
    return nothing
end

# Compute the quality of the cells M.wCell[1:n]. Queue the bad cells
# when push is true. Return the number of bad cells.
function _bad_cells3!(M::NamedTuple, n::Int, push::Bool)
    cell_circumcenter_3d_kernel(M.cellV[], M.vx, M.vy, M.vz, M.wCell, n, M.ccx, M.ccy, M.ccz, M.ccR)
    size_field_3d_kernel(M.ccx, M.ccy, M.ccz, n, M.obsKind[], M.obsCx[], M.obsCy[], M.obsCz[],
                         M.obsHx[], M.obsHy[], M.obsHz[], M.nObs[], M.stepL[], M.stepH[], M.hMax[], M.hObs[], M.grading[], M.hAt)
    if !isempty(M.boxSize[])
        size_box_3d_kernel(M.ccx, M.ccy, M.ccz, n, M.boxLo[], M.boxHi[], M.boxSize[], length(M.boxSize[]), M.grading[], M.hAt)
    end
    cell_quality_3d_kernel(M.cellV[], M.vx, M.vy, M.vz, M.wCell, n, M.ccR, M.hAt, M.ratio, M.sizeRatio)
    nBad = 0
    for k in 1:n
        if M.ratio[k] > M.ratioBound[] || M.sizeRatio[k] > 1.0
            nBad += 1
            push && _qpush!(M.qC, M.wCell[k])
        end
    end
    return nBad
end

# Return true when a vertex encroaches on segment s. Test the vertices
# of the cells around the segment.
function _seg_encroached3(M::NamedTuple, s::Int)
    a = M.segV[][s, 1]
    b = M.segV[][s, 2]
    _star3!(M, a)
    nPair = 0
    for c in M.star
        hasB = false
        for i in 1:4
            M.cellV[][c, i] == b && (hasB = true)
        end
        hasB || continue
        for i in 1:4
            t = M.cellV[][c, i]
            (t == a || t == b) && continue
            nPair += 1
            _ws3!(M, nPair)
            M.wSeg[nPair] = s
            M.wTx[nPair] = M.vx[t]; M.wTy[nPair] = M.vy[t]; M.wTz[nPair] = M.vz[t]
        end
    end
    nPair == 0 && return false
    segment_encroach_3d_kernel(M.segV[], M.vx, M.vy, M.vz, M.wSeg, M.wTx, M.wTy, M.wTz, nPair, M.wFlag)
    for k in 1:nPair
        M.wFlag[k] == 1 && return true
    end
    return false
end

# Return true when a vertex encroaches on subfacet k. The cell c holds
# the face i of the subfacet. Test the apex vertex of each side.
function _sf_encroached3(M::NamedTuple, k::Int, c::Int, i::Int)
    _ws3!(M, 2)
    t = M.cellV[][c, i]
    M.wSeg[1] = k
    M.wTx[1] = M.vx[t]; M.wTy[1] = M.vy[t]; M.wTz[1] = M.vz[t]
    nPair = 1
    n = M.cellN[][c, i]
    if n != 0
        t2 = M.cellV[][n, _slot_of3(M, n, c)]
        nPair = 2
        M.wSeg[2] = k
        M.wTx[2] = M.vx[t2]; M.wTy[2] = M.vy[t2]; M.wTz[2] = M.vz[t2]
    end
    subfacet_encroach_kernel(M.sfV[], M.vx, M.vy, M.vz, M.wSeg, M.wTx, M.wTy, M.wTz, nPair, M.wFlag)
    return M.wFlag[1] == 1 || (nPair == 2 && M.wFlag[2] == 1)
end

# Queue the segments and subfacets that the last insertion deleted. A
# forced entry always splits. A subfacet that is still alive after the
# facet insertion is missing from the 3-D triangulation.
function _queue_lost3!(M::NamedTuple)
    for t in unique(M.lostSeg)
        M.segAlive[t] == 1 && _qpush!(M.qA, 2 * t + 1)
    end
    for k in unique(M.lostSF)
        M.sfAlive[k] == 1 && _qpush!(M.qB, 2 * k + 1)
    end
    empty!(M.lostSeg)
    empty!(M.lostSF)
    return nothing
end

# ── Splitting segments ───────────────────────────────────────────────────

# Return the midpoint of segment s.
function _segment_mid3(M::NamedTuple, s::Int)
    _ws3!(M, 1)
    M.wSeg[1] = s
    segment_midpoint_kernel(M.segV[], M.vx, M.vy, M.vz, M.wSeg, 1, M.wTx, M.wTy, M.wTz)
    return M.wTx[1], M.wTy[1], M.wTz[1]
end

# Return the first cell near the segment s for a point walk.
function _near_segment3(M::NamedTuple, s::Int)
    a = M.segV[][s, 1]
    c = _find_edge3(M, a, M.segV[][s, 2])
    return c != 0 ? c : M.vCell[a]
end

# Insert the point (px, py, pz) on segment s. The first half keeps the
# number s. The second half gets a new number. Return that number. The
# caller must have tested the insertion with _dry3! first.
function _split_segment_apply3!(M::NamedTuple, s::Int, px::Float64, py::Float64, pz::Float64)
    a = M.segV[][s, 1]
    b = M.segV[][s, 2]
    f1 = M.segFac[][s, 1]
    f2 = M.segFac[][s, 2]
    label = typemax(Int)
    f1 != 0 && (label = min(label, M.facLabel[f1]))
    f2 != 0 && (label = min(label, M.facLabel[f2]))
    start = _near_segment3(M, s)
    _dry3!(M, px, py, pz, start, 2, s, f1, f2) == 0 ||
        error("internal error: a segment split failed after a successful test")
    v = _add_vertex3!(M, px, py, pz, label, 1)
    _commit3!(M, v)
    sB = _add_segment3!(M, v, b, f1, f2)
    delete!(M.segOf, a < b ? (a, b) : (b, a))
    M.segV[][s, 2] = v
    M.segOf[a < v ? (a, v) : (v, a)] = s
    for f in (f1, f2)
        f == 0 && continue
        pu = _proj_u3(M, f, px, py, pz)
        pw = _proj_w3(M, f, px, py, pz)
        code, id = _facet_locate3(M, f, pu, pw, M.facSF[f], a, b)
        code == 1 || error("internal error: a segment split point is not in its facet (locate code $code, id $id, facet $f, label $(M.facLabel[f]), point $px $py $pz, segment ends $(M.vx[a]) $(M.vy[a]) $(M.vz[a]) and $(M.vx[b]) $(M.vy[b]) $(M.vz[b]))")
        _facet_insert3!(M, f, v, id, a, b)
        _link_subfacets3!(M)
    end
    _queue_lost3!(M)
    _scan3!(M, M.newCells, length(M.newCells))
    return sB
end

# Process one entry of queue A. The entry is 2*s + force. A forced entry
# always splits. An entry that is not forced splits only when a vertex
# still encroaches on the segment, or when the segment is not an edge.
# The members of the periodic group of the segment split together. A
# split is never rejected. This gives queue A the priority that makes the
# whole refinement end. Each split queues the items that it deletes.
function _process_segment3!(M::NamedTuple, item::Int)
    s = div(item, 2)
    force = mod(item, 2)
    M.segAlive[s] == 1 || return nothing
    present = _find_edge3(M, M.segV[][s, 1], M.segV[][s, 2]) != 0
    if present && force == 0 && !_seg_encroached3(M, s)
        return nothing
    end
    members = Int[s]
    g = M.segGroup[s]
    if g != 0
        for t in M.groups[g]
            (t != s && M.segAlive[t] == 1) && push!(members, t)
        end
    end
    px, py, pz = _segment_mid3(M, s)
    px, py, pz = _quantize_point3(M, px, py, pz)
    ax = M.segAxis[s]
    pts = NTuple{3,Float64}[(px, py, pz)]
    for t in members[2:end]
        a = M.segV[][t, 1]
        qx = ax == 1 ? px : M.vx[a]
        qy = ax == 2 ? py : M.vy[a]
        qz = ax == 3 ? pz : M.vz[a]
        push!(pts, _quantize_point3(M, qx, qy, qz))
    end
    seconds = Int[]
    for (idx, t) in enumerate(members)
        q = pts[idx]
        push!(seconds, _split_segment_apply3!(M, t, q[1], q[2], q[3]))
    end
    if g != 0
        push!(M.groups, seconds)
        ng = length(M.groups)
        for sb in seconds
            M.segGroup[sb] = ng
        end
    end
    return nothing
end

# ── Splitting subfacets ──────────────────────────────────────────────────

# Insert the point (px, py, pz) into facet f. The subfacet startSF holds
# the point or lies next to it. The caller must have tested the
# insertion with _dry3! first.
function _facet_vertex_apply3!(M::NamedTuple, f::Int, px::Float64, py::Float64, pz::Float64, startSF::Int)
    start = M.vCell[M.sfV[][startSF, 1]]
    _dry3!(M, px, py, pz, start, 3, 0, f, 0) == 0 ||
        error("internal error: a facet insertion failed after a successful test")
    # A facet of a body gets few vertices. A large count means that the refinement of the facet runs without end.
    if M.facLabel[f] >= 100
        cnt = get(M.facCount, f, 0) + 1
        M.facCount[f] = cnt
        cnt > 3000 && error("internal error: the refinement of facet $f does not end")
    end
    v = _add_vertex3!(M, px, py, pz, M.facLabel[f], 0)
    _commit3!(M, v)
    _facet_insert3!(M, f, v, startSF, 0, 0)
    _link_subfacets3!(M)
    _queue_lost3!(M)
    _scan3!(M, M.newCells, length(M.newCells))
    return v
end

# Process one entry of queue B. The entry is 2*k + force. A forced entry
# always splits. An entry that is not forced splits only when a vertex
# still encroaches on the subfacet, or when the subfacet is not a face.
function _process_subfacet3!(M::NamedTuple, item::Int)
    k = div(item, 2)
    force = mod(item, 2)
    M.sfAlive[k] == 1 || return nothing
    a = M.sfV[][k, 1]; b = M.sfV[][k, 2]; d = M.sfV[][k, 3]
    c, i = _find_face3(M, a, b, d)
    if c != 0
        M.cellF[][c, i] = k
        n = M.cellN[][c, i]
        n != 0 && (M.cellF[][n, _slot_of3(M, n, c)] = k)
        if force == 0 && !_sf_encroached3(M, k, c, i)
            return nothing
        end
    end
    f = M.sfFac[k]
    _ws3!(M, 1)
    M.wSeg[1] = k
    subfacet_circumcenter_kernel(M.sfV[], M.vx, M.vy, M.vz, M.wSeg, 1, M.ccx, M.ccy, M.ccz, M.ccR)
    px = M.ccx[1]; py = M.ccy[1]; pz = M.ccz[1]
    isfinite(px + py + pz) || return nothing
    px, py, pz = _quantize_point3(M, px, py, pz)
    # Locate the point in the facet. A boundary edge on the way is a
    # segment that the point encroaches on.
    code, id = _facet_locate3(M, f, _proj_u3(M, f, px, py, pz), _proj_w3(M, f, px, py, pz), k, 0, 0)
    if code == 2
        id != 0 && _qpush!(M.qA, 2 * id + 1)
        _qpush!(M.qB, item)
        return nothing
    elseif code == 3
        return nothing
    end
    startSF = id
    f2 = M.facMate[f]
    qx = px; qy = py; qz = pz
    startSF2 = 0
    if f2 != 0
        ax = M.facMateAxis[f]
        qx = ax == 1 ? M.facMateCoord[f] : px
        qy = ax == 2 ? M.facMateCoord[f] : py
        qz = ax == 3 ? M.facMateCoord[f] : pz
        qx, qy, qz = _quantize_point3(M, qx, qy, qz)
        code2, id2 = _facet_locate3(M, f2, _proj_u3(M, f2, qx, qy, qz), _proj_w3(M, f2, qx, qy, qz), M.facSF[f2], 0, 0)
        if code2 == 2
            id2 != 0 && _qpush!(M.qA, 2 * id2 + 1)
            _qpush!(M.qB, item)
            return nothing
        elseif code2 == 3
            return nothing
        end
        startSF2 = id2
    end
    blockSeg = Int[]
    blockSF = Int[]
    reject = false
    if _dry3!(M, px, py, pz, M.vCell[M.sfV[][startSF, 1]], 3, 0, f, 0) != 0
        reject = true
        append!(blockSeg, M.violSeg); append!(blockSF, M.violSF)
    end
    if f2 != 0 && _dry3!(M, qx, qy, qz, M.vCell[M.sfV[][startSF2, 1]], 3, 0, f2, 0) != 0
        reject = true
        append!(blockSeg, M.violSeg); append!(blockSF, M.violSF)
    end
    if reject
        for t in unique(blockSeg)
            _qpush!(M.qA, 2 * t + 1)
        end
        for q in unique(blockSF)
            q != k && _qpush!(M.qB, 2 * q + 1)
        end
        _qpush!(M.qB, item)
        return nothing
    end
    _facet_vertex_apply3!(M, f, px, py, pz, startSF)
    f2 != 0 && _facet_vertex_apply3!(M, f2, qx, qy, qz, startSF2)
    return nothing
end

# ── Splitting cells ──────────────────────────────────────────────────────

# Process one cell of queue C. Insert its circumcenter when the cell is
# still bad. When the insertion is not allowed, queue the segments and
# subfacets that block it and put the cell back at the end of queue C.
function _process_cell3!(M::NamedTuple, c::Int)
    (M.cellAlive[c] == 1 && M.cellIn[c] == 1) || return nothing
    _ws3!(M, 1)
    M.wCell[1] = c
    _bad_cells3!(M, 1, false) == 0 && return nothing
    px = M.ccx[1]; py = M.ccy[1]; pz = M.ccz[1]
    isfinite(px + py + pz) || return nothing
    px, py, pz = _quantize_point3(M, px, py, pz)
    if _dry3!(M, px, py, pz, c, 1, 0, 0, 0) == 0
        v = _add_vertex3!(M, px, py, pz, 0, 0)
        _commit3!(M, v)
        _scan3!(M, M.newCells, length(M.newCells))
    else
        for t in unique(M.violSeg)
            _qpush!(M.qA, 2 * t + 1)
        end
        for q in unique(M.violSF)
            _qpush!(M.qB, 2 * q + 1)
        end
        _qpush!(M.qC, c)
    end
    return nothing
end

# ── Queues and checks ────────────────────────────────────────────────────

# Process queue A and queue B until both are empty. Queue A has priority.
function _run_boundary_queues3!(M::NamedTuple)
    iter = 0
    while true
        if !_qempty(M.qA)
            _process_segment3!(M, _qpop!(M.qA))
        elseif !_qempty(M.qB)
            _process_subfacet3!(M, _qpop!(M.qB))
        else
            break
        end
        iter += 1
        iter > M.iterLimit && error("recovery of the boundary does not end. Check the obstacles and mesh_size.")
    end
    return nothing
end

# Process all three queues until all are empty. A has priority over B,
# and B has priority over C.
function _run_refinement3!(M::NamedTuple)
    iter = 0
    while true
        if !_qempty(M.qA)
            _process_segment3!(M, _qpop!(M.qA))
        elseif !_qempty(M.qB)
            _process_subfacet3!(M, _qpop!(M.qB))
        elseif !_qempty(M.qC)
            _process_cell3!(M, _qpop!(M.qC))
        else
            break
        end
        iter += 1
        iter > M.iterLimit && error("refinement does not end. Check the obstacles, mesh_size, and radius_edge_bound.")
    end
    return nothing
end

# Check that each live segment is an edge and each live subfacet is a
# face. Set the subfacet numbers on the faces. Queue each item that is
# missing as a forced entry. Return the number of missing items.
function _mark_present3!(M::NamedTuple)
    nMissing = 0
    for k in 1:M.nSF[]
        M.sfAlive[k] == 1 || continue
        c, i = _find_face3(M, M.sfV[][k, 1], M.sfV[][k, 2], M.sfV[][k, 3])
        if c == 0
            _qpush!(M.qB, 2 * k + 1)
            nMissing += 1
        else
            M.cellF[][c, i] = k
            n = M.cellN[][c, i]
            n != 0 && (M.cellF[][n, _slot_of3(M, n, c)] = k)
        end
    end
    for s in 1:M.nS[]
        M.segAlive[s] == 1 || continue
        if _find_edge3(M, M.segV[][s, 1], M.segV[][s, 2]) == 0
            _qpush!(M.qA, 2 * s + 1)
            nMissing += 1
        end
    end
    return nMissing
end

# Make every segment an edge and every subfacet a face. Remove all
# encroachment. The domain flags are not used yet.
function _recover3!(M::NamedTuple)
    M.doBad[] = false
    rounds = 0
    while true
        rounds += 1
        rounds > 1000 && error("recovery of the boundary does not end")
        nMissing = _mark_present3!(M)
        ids = Int[c for c in 1:M.nC[] if M.cellAlive[c] == 1]
        _scan3!(M, ids, length(ids))
        queued = !_qempty(M.qA) || !_qempty(M.qB)
        _run_boundary_queues3!(M)
        (nMissing == 0 && !queued) && break
    end
    return nothing
end

# ── Domain flags ─────────────────────────────────────────────────────────

# Spread the flag 0 from the cells on the stack to their neighbors. The
# spread does not cross a face that carries a subfacet.
function _flood3!(M::NamedTuple, stack::Vector{Int})
    while !isempty(stack)
        c = pop!(stack)
        for i in 1:4
            n = M.cellN[][c, i]
            (n == 0 || _live_sf3(M, c, i) != 0) && continue
            if M.cellIn[n] == 1
                M.cellIn[n] = 0
                push!(stack, n)
            end
        end
    end
    return nothing
end

# Set cellIn to 1 for each cell in the domain and to 0 for each cell
# outside it. A cell is outside when the flood from the bounding
# tetrahedron or from an obstacle center reaches it.
function _classify3!(M::NamedTuple)
    for c in 1:M.nC[]
        M.cellIn[c] = M.cellAlive[c]
    end
    stack = Int[]
    for c in 1:M.nC[]
        M.cellAlive[c] == 1 || continue
        if M.cellV[][c, 1] <= 4 || M.cellV[][c, 2] <= 4 || M.cellV[][c, 3] <= 4 || M.cellV[][c, 4] <= 4
            M.cellIn[c] = 0
            push!(stack, c)
        end
    end
    _flood3!(M, stack)
    for k in 1:M.nObs[]
        code, id = _locate3(M, M.obsCx[][k], M.obsCy[][k], M.obsCz[][k], M.vCell[5], false)
        c = code == 3 ? M.vCell[id] : id
        if M.cellIn[c] == 1
            M.cellIn[c] = 0
            push!(stack, c)
            _flood3!(M, stack)
        end
    end
    return nothing
end

# ── Options and obstacles ────────────────────────────────────────────────

# Check the mesh_options record. Set the defaults. Return a NamedTuple.
function _resolve_mesh_options3(raw)
    raw isa AbstractDict || error("'mesh_options' must be a mapping")
    known = ("mesh_size", "mesh_size_obstacle", "grading", "radius_edge_bound", "smoothing_sweeps", "max_vertices", "min_dihedral", "max_dihedral")
    for k in keys(raw)
        k in known || error("mesh_options: unknown key '$k'. Valid keys: $(join(known, ", "))")
    end
    haskey(raw, "mesh_size") || error("mesh_options: 'mesh_size' is required")
    num(key, default) = begin
        v = get(raw, key, default)
        v isa Real || error("mesh_options['$key'] must be a number, got $(repr(v))")
        Float64(v)
    end
    meshSize = num("mesh_size", nothing)
    meshSize > 0 || error("mesh_options['mesh_size'] must be greater than 0")
    meshSizeObs = num("mesh_size_obstacle", meshSize)
    meshSizeObs > 0 || error("mesh_options['mesh_size_obstacle'] must be greater than 0")
    grading = num("grading", 0.3)
    grading >= 0 || error("mesh_options['grading'] must be 0 or more")
    bound = num("radius_edge_bound", 2.0)
    bound >= 2.0 || error("mesh_options['radius_edge_bound'] must be 2.0 or more")
    sweeps = num("smoothing_sweeps", 3)
    (sweeps >= 0 && sweeps == floor(sweeps)) || error("mesh_options['smoothing_sweeps'] must be a whole number, 0 or more")
    maxVertices = num("max_vertices", 1000000)
    (maxVertices >= 100 && maxVertices == floor(maxVertices)) || error("mesh_options['max_vertices'] must be a whole number, 100 or more")
    minDihedral = num("min_dihedral", 10.0)
    (minDihedral >= 0 && minDihedral <= 60) || error("mesh_options['min_dihedral'] must be in [0, 60]")
    maxDihedral = num("max_dihedral", 0.0)
    (maxDihedral == 0 || (maxDihedral >= 90 && maxDihedral < 180)) || error("mesh_options['max_dihedral'] must be 0 (off) or in [90, 180)")
    return (meshSize = meshSize, meshSizeObstacle = meshSizeObs, grading = grading,
            radiusEdgeBound = bound, smoothingSweeps = Int(sweeps), maxVertices = Int(maxVertices),
            minDihedral = minDihedral, maxDihedral = maxDihedral)
end

# A face that can carry a body in 3-D has one of the numbers 1 to 8. The numbers 1 to 6 are the sides of
# the box. The number 7 is the step floor and the number 8 is the step face. The three functions give the
# axis of the normal of a face, its coordinate, and whether a body on it extends toward the high end.
_face_axis(f::Int) = f == 7 ? 2 : (f == 8 ? 1 : div(f + 1, 2))
_face_low(f::Int) = f >= 7 || isodd(f)
function _face_coord(f::Int, L, step = nothing)
    f == 7 && return Float64(step.height)
    f == 8 && return Float64(step.length)
    return isodd(f) ? 0.0 : Float64(L[_face_axis(f)])
end

# Check each obstacle record. Raise an error for a bad field, for an
# obstacle that crosses or touches the box, and for two obstacles whose
# bounding boxes overlap. Warn when a gap is smaller than hObs.
# Return the faces that a 3-D body touches, or an empty list. The sides of the box are the faces 1 to 6.
# They go by axis, x then y then z, each low then high. A step adds 7 for the step floor and 8 for the step
# face. A box, a cylinder, a sphere or an ellipsoid can touch a face. A box or the end of a cylinder lies
# on the face. A sphere or an ellipsoid has its center on the face.
function _wall_contacts3(obs, box::Tuple, step = nothing)
    shape = get(obs, "shape", nothing)
    shape == "box" || shape == "cylinder" || shape == "sphere" || shape == "ellipsoid" || return Int[]
    c = get(obs, "center", nothing)
    (c === nothing || length(c) != 3) && return Int[]
    tol = 1.0e-9 * maximum(box)
    faces = Int[]
    if shape == "sphere" || shape == "ellipsoid"
        # The center lies on a face. The body is a half sphere or a half ellipsoid.
        # A reduced sphere or ellipsoid on a face with layers has its center outside the box by wall_offset. It is a cap.
        off = Float64(get(obs, "wall_offset", 0.0))
        for d in 1:3
            abs(c[d] + off) <= tol && push!(faces, 2 * d - 1)
            abs(c[d] - box[d] - off) <= tol && push!(faces, 2 * d)
        end
        if step !== nothing
            # The floor and the face of the step. The center lies over the floor or beside the face.
            abs(c[2] + off - step.height) <= tol && c[1] < step.length && push!(faces, 7)
            abs(c[1] + off - step.length) <= tol && c[2] < step.height && push!(faces, 8)
        end
        return faces
    end
    if shape == "cylinder"
        # Only an end of the cylinder can lie on a face. A cylinder that lies along a face is not a contact.
        r = get(obs, "radius", nothing); len = get(obs, "length", nothing)
        (r isa Real && len isa Real && len > 0) || return Int[]
        ax = get(obs, "axis", "z")
        d = ax == "x" ? 1 : (ax == "y" ? 2 : 3)
        abs(c[d] - 0.5 * len) <= tol && push!(faces, 2 * d - 1)
        abs(c[d] + 0.5 * len - box[d]) <= tol && push!(faces, 2 * d)
        if step !== nothing
            d == 2 && abs(c[2] - 0.5 * len - step.height) <= tol && c[1] < step.length && push!(faces, 7)
            d == 1 && abs(c[1] - 0.5 * len - step.length) <= tol && c[2] < step.height && push!(faces, 8)
        end
        return faces
    end
    he = get(obs, "half_extents", nothing)
    (he === nothing || length(he) != 3) && return Int[]
    for d in 1:3
        abs(c[d] - he[d]) <= tol && push!(faces, 2 * d - 1)
        abs(c[d] + he[d] - box[d]) <= tol && push!(faces, 2 * d)
    end
    if step !== nothing
        abs(c[2] - he[2] - step.height) <= tol && c[1] < step.length && push!(faces, 7)
        abs(c[1] - he[1] - step.length) <= tol && c[2] < step.height && push!(faces, 8)
    end
    return faces
end

# Check the bodies of a 3-D mesh. Return a Vector with the box face that each body touches (0 for none).
# per tells which box directions are periodic.
function _validate_obstacles3(logBuf::IOBuffer, obstacles, box::Tuple, hObs::Float64, step = nothing, per = (false, false, false))
    touch = zeros(Int, length(obstacles))
    isempty(obstacles) && return touch
    lo = Vector{Vector{Float64}}()
    hi = Vector{Vector{Float64}}()
    for (i, obs) in enumerate(obstacles)
        idx = i - 1
        shape = get(obs, "shape", nothing)
        if !(shape in _obstacle_shapes_3d())
            error("obstacle $idx: shape must be one of $(_obstacle_shapes_3d()) for a 3-D mesh, got '$shape'")
        end
        c = get(obs, "center", nothing)
        (c === nothing || length(c) != 3) && error("obstacle $idx: 'center' must have 3 entries")
        c = Float64.(c)
        if shape == "sphere"
            r = get(obs, "radius", nothing)
            (r === nothing || r <= 0) && error("obstacle $idx: 'radius' must be a positive number")
            half = fill(Float64(r), 3)
        elseif shape == "cylinder"
            half = _cylinder_data3(obs, idx).half
        elseif shape == "ellipsoid"
            ra = get(obs, "radii", nothing)
            (ra isa AbstractVector && length(ra) == 3 && all(x -> x isa Real && x > 0, ra)) ||
                error("obstacle $idx: 'radii' must have 3 positive entries")
            half = Float64.(ra)
            maximum(half) / minimum(half) <= 3.0 ||
                error("obstacle $idx: the largest radius is more than 3 times the smallest radius. The writer does not mesh such a thin ellipsoid.")
        else
            he = get(obs, "half_extents", nothing)
            (he === nothing || length(he) != 3 || any(<=(0), he)) && error("obstacle $idx: 'half_extents' must have 3 positive entries")
            half = Float64.(he)
        end
        faces = _wall_contacts3(obs, box, step)
        length(faces) > 1 && error("obstacle $idx: touches more than one face of the box (faces $(join(faces, ", "))). A body may touch one face only")
        dContact = 0
        if length(faces) == 1 && shape in ("cylinder", "sphere", "ellipsoid")
            # The footprint is round. The lattice uses a square that is larger by one cell.
            axC = _face_axis(faces[1])
            for d in 1:3
                d == axC || (half[d] += hObs)
            end
        end
        if length(faces) == 1
            dContact = _face_axis(faces[1])
            per[dContact] && error("obstacle $idx: touches the box face $(faces[1]), which is periodic")
            touch[i] = faces[1]
        end
        for d in 1:3
            d == dContact && continue
            if c[d] - half[d] <= 0 || c[d] + half[d] >= box[d]
                error("obstacle $idx: crosses or touches the box boundary along axis $(_dirs()[d])")
            end
            gap = min(c[d] - half[d], box[d] - c[d] - half[d])
            gap < hObs && _log(logBuf, "  [warn] obstacle $idx: the gap to the box along axis $(_dirs()[d]) is smaller than mesh_size_obstacle")
        end
        if dContact != 0 && shape in ("sphere", "ellipsoid")
            # A half body: the other end must stay inside the box.
            (_face_low(faces[1]) ? c[dContact] + half[dContact] > box[dContact] : c[dContact] - half[dContact] < 0.0) &&
                error("obstacle $idx: crosses the box boundary along axis $(_dirs()[dContact])")
        elseif dContact != 0
            # The body ends on the face. Its other end must stay inside the box.
            (c[dContact] - half[dContact] < -1.0e-9 * maximum(box) || c[dContact] + half[dContact] > box[dContact] + 1.0e-9 * maximum(box)) &&
                error("obstacle $idx: crosses the box boundary along axis $(_dirs()[dContact])")
        end
        push!(lo, c .- half)
        push!(hi, c .+ half)
    end
    n = length(lo)
    for i in 1:n, j in (i + 1):n
        separation = maximum(max(lo[j][d] - hi[i][d], lo[i][d] - hi[j][d]) for d in 1:3)
        if separation <= 0
            error("obstacles $(i-1) and $(j-1): the bounding boxes overlap")
        elseif separation < hObs
            _log(logBuf, "  [warn] obstacles $(i-1) and $(j-1): the gap is smaller than mesh_size_obstacle")
        end
    end
    # The step block [0, length] x [0, height] x all z is one more bounding
    # box. It spans the full width, so only x and y can separate it.
    if step !== nothing
        for i in 1:n
            if touch[i] == 7 || touch[i] == 8
                # A body on the floor or on the face of the step. It stays off the other one.
                gap = touch[i] == 7 ? step.length - hi[i][1] : step.height - hi[i][2]
                gap > 0 || error("obstacle $(i-1): the body is too close to the edge of the step, or reaches past it. It must stay on one face")
                gap < hObs && _log(logBuf, "  [warn] obstacle $(i-1): the gap to the edge of the step is smaller than mesh_size_obstacle")
                continue
            end
            separation = max(lo[i][1] - step.length, lo[i][2] - step.height)
            if separation <= 0
                error("obstacle $(i-1): the bounding box overlaps or touches the step")
            elseif separation < hObs
                _log(logBuf, "  [warn] obstacle $(i-1): the gap to the step is smaller than mesh_size_obstacle")
            end
        end
    end
    return touch
end

# Return the 3 half sizes of the bounding box of a 3-D body.
function _obstacle_half3(obs, idx::Int)
    obs["shape"] == "sphere" && return fill(Float64(obs["radius"]), 3)
    obs["shape"] == "cylinder" && return _cylinder_data3(obs, idx).half
    obs["shape"] == "ellipsoid" && return Float64.(obs["radii"])
    return Float64.(obs["half_extents"])
end

# Check the keys of a cylinder and return its data. The key axis is
# x, y or z. The default is z. The key length is the full length.
function _cylinder_data3(obs, idx::Int)
    r = get(obs, "radius", nothing)
    (r isa Real && r > 0) || error("obstacle $idx: 'radius' must be a positive number")
    len = get(obs, "length", nothing)
    (len isa Real && len > 0) || error("obstacle $idx: 'length' of a cylinder must be a positive number")
    ax = get(obs, "axis", "z")
    ax in ("x", "y", "z") || error("obstacle $idx: 'axis' must be one of x, y, z, got $(repr(ax))")
    axis = ax == "x" ? 1 : (ax == "y" ? 2 : 3)
    half = fill(Float64(r), 3)
    half[axis] = 0.5 * Float64(len)
    return (radius = Float64(r), halfLength = 0.5 * Float64(len), axis = axis, half = half)
end

# Build the record of one obstacle for the HDF5 file.
function _obstacle_record3(obs, marker::Int, wall::Int = 0)
    center = Tuple(Float64.(obs["center"]))
    # A body on a wall has the extra field wall, the number of the box face. Other bodies have no such field.
    extra = wall == 0 ? NamedTuple() : (wall=wall,)
    if obs["shape"] == "sphere"
        return merge((shape=obs["shape"], center=center, radius=Float64(obs["radius"]), marker=marker), extra)
    elseif obs["shape"] == "cylinder"
        cd = _cylinder_data3(obs, marker - 100)
        return merge((shape=obs["shape"], center=center, half_extents=Tuple(cd.half), radius=cd.radius,
                      half_length=cd.halfLength, axis=cd.axis, marker=marker), extra)
    elseif obs["shape"] == "ellipsoid"
        return merge((shape=obs["shape"], center=center, half_extents=Tuple(Float64.(obs["radii"])), marker=marker), extra)
    else
        return merge((shape=obs["shape"], center=center, half_extents=Tuple(Float64.(obs["half_extents"])), marker=marker), extra)
    end
end

# ── The 3-D mesh builder ─────────────────────────────────────────────────

# Collect the cells in the domain. Renumber the vertices that these cells
# use. Return the vertex array, the cell array, and the vertex labels.
function _compact3(M::NamedTuple)
    used = zeros(Int, M.nV[])
    nCells = 0
    for c in 1:M.nC[]
        (M.cellAlive[c] == 1 && M.cellIn[c] == 1) || continue
        nCells += 1
        for k in 1:4
            used[M.cellV[][c, k]] = 1
        end
    end
    (used[1] + used[2] + used[3] + used[4]) == 0 ||
        error("internal error: a cell in the domain uses a corner of the bounding tetrahedron")
    newIdx = zeros(Int, M.nV[])
    nPts = 0
    for v in 1:M.nV[]
        if used[v] == 1
            nPts += 1
            newIdx[v] = nPts
        end
    end
    pts = zeros(Float64, nPts, 3)
    labels = zeros(Int32, nPts)
    for v in 1:M.nV[]
        if used[v] == 1
            pts[newIdx[v], 1] = M.vx[v]
            pts[newIdx[v], 2] = M.vy[v]
            pts[newIdx[v], 3] = M.vz[v]
            labels[newIdx[v]] = M.vLabel[v]
        end
    end
    cells = zeros(Int, nCells, 4)
    k = 0
    for c in 1:M.nC[]
        (M.cellAlive[c] == 1 && M.cellIn[c] == 1) || continue
        k += 1
        for j in 1:4
            cells[k, j] = newIdx[M.cellV[][c, j]]
        end
    end
    return pts, cells, labels
end

# Return the largest radius-edge ratio of all cells.
function _max_ratio3(pts::Matrix{Float64}, cells::Matrix{Int})
    m = size(cells, 1)
    vx = pts[:, 1]; vy = pts[:, 2]; vz = pts[:, 3]
    ids = collect(1:m)
    ccx = zeros(Float64, m); ccy = zeros(Float64, m); ccz = zeros(Float64, m); ccR = zeros(Float64, m)
    hAt = ones(Float64, m); ratio = zeros(Float64, m); sizeRatio = zeros(Float64, m)
    cell_circumcenter_3d_kernel(cells, vx, vy, vz, ids, m, ccx, ccy, ccz, ccR)
    cell_quality_3d_kernel(cells, vx, vy, vz, ids, m, ccR, hAt, ratio, sizeRatio)
    return maximum(ratio)
end

# Return the smallest and the largest dihedral angle of all cells, in
# degrees. Also return the number of cells with a dihedral angle below
# goalRad. The goal is in radians.
function _dihedral_stats3(pts::Matrix{Float64}, cells::Matrix{Int}, goalRad::Float64, goalMaxRad::Float64 = Inf)
    m = size(cells, 1)
    minD = zeros(Float64, m)
    maxD = zeros(Float64, m)
    tet_dihedral_kernel(cells, pts, m, minD, maxD)
    nLow = count(<(goalRad), minD)
    nHigh = count(>(goalMaxRad), maxD)
    return rad2deg(minimum(minD)), rad2deg(maximum(maxD)), nLow, nHigh
end

# Compute four numbers for each tetrahedron: the smallest and the largest
# dihedral angle in radians, the signed volume, and the radius-edge ratio.
# The function calls the kernels that the writer uses everywhere.
function _cell_numbers3(pts::Matrix{Float64}, cells::Matrix{Int})
    n = size(cells, 1)
    minD = zeros(Float64, n)
    maxD = zeros(Float64, n)
    vol = zeros(Float64, n)
    tet_dihedral_kernel(cells, pts, n, minD, maxD)
    signed_measure_3d_kernel(cells, pts, n, vol)
    ids = collect(1:n)
    vx = pts[:, 1]; vy = pts[:, 2]; vz = pts[:, 3]
    ccx = zeros(Float64, n); ccy = zeros(Float64, n); ccz = zeros(Float64, n); ccR = zeros(Float64, n)
    cell_circumcenter_3d_kernel(cells, vx, vy, vz, ids, n, ccx, ccy, ccz, ccR)
    ratio = zeros(Float64, n)
    sizeRatio = zeros(Float64, n)
    cell_quality_3d_kernel(cells, vx, vy, vz, ids, n, ccR, ones(Float64, n), ratio, sizeRatio)
    return minD, maxD, vol, ratio
end

# Pack the three vertex numbers of a face into one integer. The integer
# does not depend on the order of the numbers. Each number must be below 2^21.
function _face_key3(a::Int, b::Int, c::Int)
    lo = min(a, min(b, c))
    hi = max(a, max(b, c))
    mid = a + b + c - lo - hi
    return (lo << 42) | (mid << 21) | hi
end

# Return the neighbor array of a cell list. Entry [c, f] is the cell on the
# other side of local face f of cell c. It is 0 for a boundary face.
function _cell_neighbors3(cells::Matrix{Int})
    n = size(cells, 1)
    keys = Vector{Int}(undef, 4 * n)
    for c in 1:n, f in 1:4
        fv = _face3(f)
        keys[4 * (c - 1) + f] = _face_key3(cells[c, fv[1]], cells[c, fv[2]], cells[c, fv[3]])
    end
    perm = sortperm(keys)
    nbr = zeros(Int, n, 4)
    j = 1
    while j < 4 * n
        if keys[perm[j]] == keys[perm[j + 1]]
            p = perm[j]; q = perm[j + 1]
            cp = div(p - 1, 4) + 1; fp = mod(p - 1, 4) + 1
            cq = div(q - 1, 4) + 1; fq = mod(q - 1, 4) + 1
            nbr[cp, fp] = cq
            nbr[cq, fq] = cp
            j += 2
        else
            j += 1
        end
    end
    return nbr
end

# Walk around the edge between local vertices i and j of cell c. Return
# the cells around the edge when they form a closed ring of exactly 3
# cells. Otherwise return an empty list. A boundary face or a longer ring
# gives an empty list.
function _edge_ring3(cells::Matrix{Int}, nbr::Matrix{Int}, c::Int, i::Int, j::Int)
    u = cells[c, i]; w = cells[c, j]
    keep = 0; leave = 0
    for t in 1:4
        (t == i || t == j) && continue
        keep == 0 ? (keep = cells[c, t]) : (leave = cells[c, t])
    end
    ring = Int[c]
    cur = c
    for step in 1:3
        # leave the cell through the face opposite the vertex `leave`
        fl = 0
        for t in 1:4
            cells[cur, t] == leave && (fl = t)
        end
        nxt = nbr[cur, fl]
        nxt == 0 && return Int[]
        if nxt == c
            return step == 3 ? ring : Int[]
        end
        step == 3 && return Int[]
        push!(ring, nxt)
        # the new cell holds the vertex `keep` and one new vertex z
        z = 0
        for t in 1:4
            v = cells[nxt, t]
            (v != u && v != w && v != keep) && (z = v)
        end
        leave = keep
        keep = z
        cur = nxt
    end
    return Int[]
end

# Return the score of each cell for the flip pass. Without a goal for the
# largest angle (goalMaxRad is Inf), the score is the smallest dihedral
# angle. With a goal, a cell that is below the goal for the smallest
# angle has the score (smallest angle - goal - 4). The offset 4 puts every
# such cell below every other cell, so the goal for the smallest angle
# has priority. A flip then cannot make a small angle smaller to gain on
# a large angle. Any other cell has the smaller of two margins. The first
# margin is the smallest angle minus its goal. The second margin is the
# goal of the largest angle minus the largest angle. A score below 0
# means that a goal is not met. When goalRad is 0, only the second margin
# counts.
function _angle_score3(minD::Vector{Float64}, maxD::Vector{Float64}, goalRad::Float64, goalMaxRad::Float64)
    isfinite(goalMaxRad) || return minD
    n = length(minD)
    score = zeros(Float64, n)
    for c in 1:n
        hi = goalMaxRad - maxD[c]
        if goalRad > 0 && minD[c] < goalRad
            score[c] = minD[c] - goalRad - 4.0
        else
            score[c] = goalRad > 0 ? min(minD[c] - goalRad, hi) : hi
        end
    end
    return score
end

# Make one pass of flips on a cell list. A flip changes the cells around
# one face (2 cells become 3) or around one edge (3 cells become 2). It
# does not move a vertex. The pass tries each flip that touches a cell
# with a dihedral angle below the goal.
# The pass keeps a flip only when all of these are true:
#   1. The new cells have a positive volume and fill the same space.
#   2. The smallest dihedral angle is at least gainMin higher.
#   3. The radius-edge ratio stays within the larger of the old ratio
#      and ratioBound.
# Flips that share a cell do not run in the same pass. Return the new
# cell list, the number of candidates and the number of flips done.
# The vector why counts the failed candidates by test. Entry 1 is for
# test 1. Entry 2 is for test 3. Entry 3 is for test 2.
function _flip_pass3(pts::Matrix{Float64}, cells::Matrix{Int}, goalRad::Float64, ratioBound::Float64, gainMin::Float64,
                     why::Vector{Int} = zeros(Int, 4), goalMaxRad::Float64 = Inf)
    nC = size(cells, 1)
    size(pts, 1) < 2^21 || return cells, 0, 0
    minD, maxD, vol, ratio = _cell_numbers3(pts, cells)
    bad = Int[c for c in 1:nC if minD[c] < goalRad || maxD[c] > goalMaxRad]
    isempty(bad) && return cells, 0, 0
    nbr = _cell_neighbors3(cells)

    # ---- List the candidates. Kind 1 is a 2-3 flip. Kind 3 is a 3-2 flip.
    newRows = Vector{NTuple{4,Int}}()
    newStart = Int[]; newCount = Int[]
    oldIdx = Int[]; oldStart = Int[]; oldCount = Int[]
    kind = Int[]
    addCand(k, tets, olds) = begin
        push!(kind, k)
        push!(newStart, length(newRows) + 1); push!(newCount, length(tets))
        append!(newRows, tets)
        push!(oldStart, length(oldIdx) + 1); push!(oldCount, length(olds))
        append!(oldIdx, olds)
    end
    for c in bad
        for f in 1:4
            d = nbr[c, f]
            d == 0 && continue
            fv = _face3(f)
            a = cells[c, f]
            p = cells[c, fv[1]]; q = cells[c, fv[2]]; r = cells[c, fv[3]]
            b = 0
            for t in 1:4
                v = cells[d, t]
                (v != p && v != q && v != r) && (b = v)
            end
            addCand(1, [(p, q, a, b), (q, r, a, b), (r, p, a, b)], [c, d])
        end
        for (i, j) in _tet_local_edges()
            ring = _edge_ring3(cells, nbr, c, i, j)
            isempty(ring) && continue
            u = cells[c, i]; w = cells[c, j]
            rv = Int[]
            for cc in ring, t in 1:4
                v = cells[cc, t]
                (v != u && v != w && !(v in rv)) && push!(rv, v)
            end
            length(rv) == 3 || continue
            addCand(3, [(rv[1], rv[2], rv[3], u), (rv[1], rv[2], rv[3], w)], ring)
        end
    end
    nG = length(kind)
    nG == 0 && return cells, 0, 0
    nNew = length(newRows)
    cand = Matrix{Int}(undef, nNew, 4)
    for k in 1:nNew
        cand[k, 1], cand[k, 2], cand[k, 3], cand[k, 4] = newRows[k]
    end

    # ---- Give each new cell a positive orientation. A candidate can fill
    # a different space than the old cells. Then the sum of the positive
    # volumes differs from the old sum, and the volume test below fails it.
    cvol = zeros(Float64, nNew)
    signed_measure_3d_kernel(cand, pts, nNew, cvol)
    for k in 1:nNew
        if cvol[k] < 0
            cand[k, 3], cand[k, 4] = cand[k, 4], cand[k, 3]
        end
    end
    cD, cDmax, cvol, cratio = _cell_numbers3(pts, cand)
    # The score of a cell is its smallest dihedral angle. With a goal for
    # the largest angle, see _angle_score3.
    scoreOld = _angle_score3(minD, maxD, goalRad, goalMaxRad)
    scoreNew = _angle_score3(cD, cDmax, goalRad, goalMaxRad)

    # ---- Reduce the numbers of the new and of the old cells.
    idNew = collect(1:nNew)
    lo = zeros(Float64, nG); hi = zeros(Float64, nG); sm = zeros(Float64, nG)
    newVolMin = zeros(Float64, nG); newVolSum = zeros(Float64, nG)
    group_extrema_kernel(cvol, idNew, newStart, newCount, nG, newVolMin, hi, newVolSum)
    newDMin = zeros(Float64, nG)
    group_extrema_kernel(scoreNew, idNew, newStart, newCount, nG, newDMin, hi, sm)
    newRatioMax = zeros(Float64, nG)
    group_extrema_kernel(cratio, idNew, newStart, newCount, nG, lo, newRatioMax, sm)
    oldVolSum = zeros(Float64, nG)
    group_extrema_kernel(vol, oldIdx, oldStart, oldCount, nG, lo, hi, oldVolSum)
    oldDMin = zeros(Float64, nG)
    group_extrema_kernel(scoreOld, oldIdx, oldStart, oldCount, nG, oldDMin, hi, sm)
    oldRatioMax = zeros(Float64, nG)
    group_extrema_kernel(ratio, oldIdx, oldStart, oldCount, nG, lo, oldRatioMax, sm)

    # ---- Accept the good candidates. Sort them by gain.
    gain = fill(-Inf, nG)
    for g in 1:nG
        if !(newVolMin[g] > 1e-10 * oldVolSum[g] && abs(newVolSum[g] - oldVolSum[g]) <= 1e-9 * oldVolSum[g])
            why[1] += 1
            continue
        end
        if newRatioMax[g] > max(oldRatioMax[g], ratioBound)
            why[2] += 1
            continue
        end
        gn = newDMin[g] - oldDMin[g]
        if gn >= gainMin
            gain[g] = gn
        else
            why[3] += 1
        end
    end
    order = sortperm(gain; rev = true)

    # ---- Do the flips that do not share a cell.
    locked = falses(nC)
    dead = falses(nC)
    out = copy(cells)
    extra = Vector{NTuple{4,Int}}()
    nDone = 0
    for g in order
        gain[g] == -Inf && break
        olds = oldIdx[oldStart[g]:oldStart[g] + oldCount[g] - 1]
        any(locked[o] for o in olds) && continue
        for o in olds
            locked[o] = true
        end
        rows = newStart[g]:newStart[g] + newCount[g] - 1
        for (n, o) in enumerate(olds)
            if n <= length(rows)
                out[o, :] = cand[rows[n], :]
            else
                dead[o] = true
            end
        end
        if kind[g] == 1
            k = rows[3]
            push!(extra, (cand[k, 1], cand[k, 2], cand[k, 3], cand[k, 4]))
        end
        nDone += 1
    end
    keepRows = Int[c for c in 1:nC if !dead[c]]
    out = out[keepRows, :]
    if !isempty(extra)
        add = Matrix{Int}(undef, length(extra), 4)
        for (k, t) in enumerate(extra)
            add[k, 1], add[k, 2], add[k, 3], add[k, 4] = t
        end
        out = vcat(out, add)
    end
    return out, nG, nDone
end

# The number that changes the jitter of the half spheres on a wall. A run that fails gets the next number.
const _WALL_SEED = Ref(0)

# Build the tetrahedral mesh of a box with obstacles. Return the vertex
# array, the cell array, the edge array, the vertex markers, and a
# NamedTuple of statistics. The function needs no package.
#
# L: box lengths. per: periodic flags.
# obsKind, obsCx, ..., obsHz: flat obstacle arrays. Kind 1 is a sphere.
#   Kind 2 is a box. Kind 3 is a cylinder, with the radius in obsHx, the
#   half length in obsHy and the axis number in obsHz. Kind 4 is an
#   ellipsoid with the semi-axes in obsHx, obsHy and obsHz.
# hMax, hObs, grading, ratioBound, sweeps, maxVertices: the mesh options
# obsOff: for a sphere on a face, the distance of its center outside the face. 0 is a half sphere.
#   A positive value is a cap, for the reduced domain of a face with layers.
# minDihedral: goal for the smallest dihedral angle, in degrees. The flip
#   pass runs when it is above 0.
# maxDihedral: goal for the largest dihedral angle, in degrees. 0 is off.
#   The flip pass runs when it is above 0.
# A mesh with a body on a wall can stop with an internal error for some radius and size
# combinations. Then the function tries again with other jitter of the half spheres, up to six times.
function _triangulate_domain3(logBuf::IOBuffer, L::NTuple{3,Float64}, per::NTuple{3,Bool},
                              obsKind::Vector{Int}, obsCx::Vector{Float64}, obsCy::Vector{Float64}, obsCz::Vector{Float64},
                              obsHx::Vector{Float64}, obsHy::Vector{Float64}, obsHz::Vector{Float64},
                              hMax::Float64, hObs::Float64, grading::Float64, ratioBound::Float64,
                              sweeps::Int, maxVertices::Int, minDihedral::Float64 = 0.0, maxDihedral::Float64 = 0.0,
                              stepL::Float64 = 0.0, stepH::Float64 = 0.0,
                              touch::Vector{Int} = zeros(Int, length(obsKind)),
                              obsOff::Vector{Float64} = zeros(Float64, length(obsKind)),
                              sizeBoxes = nothing)
    nTry = any(!=(0), touch) ? 6 : 1
    try
        for t in 0:nTry - 1
            _WALL_SEED[] = t
            try
                return _triangulate_domain3_once(logBuf, L, per, obsKind, obsCx, obsCy, obsCz, obsHx, obsHy, obsHz,
                                                 hMax, hObs, grading, ratioBound, sweeps, maxVertices, minDihedral, maxDihedral,
                                                 stepL, stepH, touch, obsOff, sizeBoxes)
            catch err
                msg = err isa ErrorException ? err.msg : ""
                retry = startswith(msg, "internal error") || startswith(msg, "two vertices coincide")
                (retry && t < nTry - 1) || rethrow()
                _log(logBuf, "  [warn] tetra: the mesh failed ($msg). New try with other jitter.")
            end
        end
    finally
        _WALL_SEED[] = 0
    end
    error("internal error: no result of the triangulation")
end

# One try of _triangulate_domain3. The arguments are the same.
function _triangulate_domain3_once(logBuf::IOBuffer, L::NTuple{3,Float64}, per::NTuple{3,Bool},
                              obsKind::Vector{Int}, obsCx::Vector{Float64}, obsCy::Vector{Float64}, obsCz::Vector{Float64},
                              obsHx::Vector{Float64}, obsHy::Vector{Float64}, obsHz::Vector{Float64},
                              hMax::Float64, hObs::Float64, grading::Float64, ratioBound::Float64,
                              sweeps::Int, maxVertices::Int, minDihedral::Float64 = 0.0, maxDihedral::Float64 = 0.0,
                              stepL::Float64 = 0.0, stepH::Float64 = 0.0,
                              touch::Vector{Int} = zeros(Int, length(obsKind)),
                              obsOff::Vector{Float64} = zeros(Float64, length(obsKind)),
                              sizeBoxes = nothing)
    nObs = length(obsKind)
    hasStep = stepL > 0.0
    hasStep && (per[1] || per[2]) && error("internal error: a step needs a domain that is not periodic along x and y")
    hasWall = any(!=(0), touch)
    hObsUsed = (nObs == 0 && !hasStep) ? hMax : hObs
    M = _new_mesher3(4096, 16384, 1024, 1024, maxVertices)
    M.obsKind[] = obsKind; M.obsCx[] = obsCx; M.obsCy[] = obsCy; M.obsCz[] = obsCz
    M.obsHx[] = obsHx; M.obsHy[] = obsHy; M.obsHz[] = obsHz
    M.nObs[] = nObs
    M.hMax[] = hMax; M.hObs[] = hObsUsed; M.grading[] = grading; M.ratioBound[] = ratioBound
    M.stepL[] = stepL; M.stepH[] = stepH
    if sizeBoxes !== nothing
        M.boxLo[] = sizeBoxes.lo; M.boxHi[] = sizeBoxes.hi; M.boxSize[] = sizeBoxes.size
    end
    # The lattice quantum and the fine quantum are powers of two.
    e = ceil(Int, log2(max(L[1], L[2], L[3])))
    qLat = 2.0^(e - 38)
    M.qFine[] = 2.0^(e - 46)
    # ---- Build the input geometry. The lattice of each box has an exact
    # cell width. The width is a multiple of qLat. The box size changes by
    # less than 1e-11 of its length.
    nBox = (max(1, ceil(Int, L[1] / hMax)), max(1, ceil(Int, L[2] / hMax)), max(1, ceil(Int, L[3] / hMax)))
    dBox = (round(L[1] / nBox[1] / qLat) * qLat, round(L[2] / nBox[2] / qLat) * qLat, round(L[3] / nBox[3] / qLat) * qLat)
    Lq = (nBox[1] * dBox[1], nBox[2] * dBox[2], nBox[3] * dBox[3])
    stepOut = nothing
    if hasStep && !hasWall
        X, Y, Z, ix0, jy0 = _step_lattice3(qLat, L, stepL, stepH, hMax)
        Lq = (X[end], Y[end], Z[end])
        stepOut = (length = X[ix0 + 1], height = Y[jy0 + 1])
        c1 = _start_bounding_tetra3!(M, 0.0, 0.0, 0.0, Lq[1], Lq[2], Lq[3])
        _build_step_plc3!(M, X, Y, Z, ix0, jy0)
    elseif hasWall
        # Bodies on a wall: the lattice has lines on the faces of the bodies.
        # A round body on a wall has a square footprint around its own for the lattice. The square is
        # larger than the round footprint by one cell of the body. The ring between them is triangulated.
        latCx = copy(obsCx); latCy = copy(obsCy); latCz = copy(obsCz)
        latHx = copy(obsHx); latHy = copy(obsHy); latHz = copy(obsHz)
        rounds = Dict{Int,NamedTuple}()
        for i in 1:nObs
            (touch[i] != 0 && obsKind[i] != 2) || continue
            dC = _face_axis(touch[i])
            if obsKind[i] == 3
                axis = Int(obsHz[i])
                sq = obsHx[i] + hObsUsed
                half = [sq, sq, sq]
                half[axis] = obsHy[i]
                rounds[i] = (kind = 3, cx = obsCx[i], cy = obsCy[i], cz = obsCz[i], R = obsHx[i], HL = obsHy[i], h = hObsUsed,
                             ra = (0.0, 0.0, 0.0), off = 0.0)
            else
                # A half sphere or a half ellipsoid with its center on the face. The lattice sees the box of the half body.
                # A cap has its center outside the face. Its height is R - off and its footprint has the radius sqrt(R^2 - off^2).
                ra = obsKind[i] == 1 ? (obsHx[i], obsHx[i], obsHx[i]) : (obsHx[i], obsHy[i], obsHz[i])
                off = obsOff[i]
                hCap = ra[dC] - off
                half = [ra[1] + hObsUsed, ra[2] + hObsUsed, ra[3] + hObsUsed]
                if off > 0.0
                    # The footprint of a cap is the section of the ellipsoid by the face.
                    shrink = sqrt(1.0 - (off / ra[dC])^2)
                    half = [ra[1] * shrink + hObsUsed, ra[2] * shrink + hObsUsed, ra[3] * shrink + hObsUsed]
                end
                half[dC] = 0.5 * hCap
                ctr = [obsCx[i], obsCy[i], obsCz[i]]
                face = _face_coord(touch[i], L, (length = stepL, height = stepH))
                ctr[dC] = _face_low(touch[i]) ? face + 0.5 * hCap : face - 0.5 * hCap
                latCx[i] = ctr[1]; latCy[i] = ctr[2]; latCz[i] = ctr[3]
                rounds[i] = (kind = obsKind[i], cx = obsCx[i], cy = obsCy[i], cz = obsCz[i], R = 0.0, HL = 0.0, h = hObsUsed, ra = ra, off = off)
            end
            latHx[i] = half[1]; latHy[i] = half[2]; latHz[i] = half[3]
        end
        # With a step, the lattice also has lines at the two faces of the step.
        lines = hasStep ? (stepL, stepH) : (0.0, 0.0)
        X, Y, Z, boxes = _wall_lattice3(qLat, L, hMax, hObsUsed, latCx, latCy, latCz, latHx, latHy, latHz, touch, lines)
        Lq = (X[end], Y[end], Z[end])
        ix0 = hasStep ? argmin(abs.(X .- stepL)) - 1 : 0
        jy0 = hasStep ? argmin(abs.(Y .- stepH)) - 1 : 0
        hasStep && (stepOut = (length = X[ix0 + 1], height = Y[jy0 + 1]))
        c1 = _start_bounding_tetra3!(M, 0.0, 0.0, 0.0, Lq[1], Lq[2], Lq[3])
        _build_wall_plc3!(M, X, Y, Z, boxes, rounds, ix0, jy0)
    else
        c1 = _start_bounding_tetra3!(M, 0.0, 0.0, 0.0, Lq[1], Lq[2], Lq[3])
        _build_box_plc3!(M, (0.0, 0.0, 0.0), dBox, nBox, (1, 2, 3, 4, 5, 6))
    end
    for i in 1:nObs
        label = 100 + (i - 1)
        # A body on a wall is part of the lattice of the box.
        touch[i] != 0 && continue
        if obsKind[i] == 1
            level = _sphere_level3(obsHx[i], hObsUsed)
            _build_sphere_plc3!(M, obsCx[i], obsCy[i], obsCz[i], obsHx[i], level, label)
        elseif obsKind[i] == 3
            _build_cylinder_plc3!(M, obsCx[i], obsCy[i], obsCz[i], Int(obsHz[i]), obsHx[i], obsHy[i], hObsUsed, label)
        elseif obsKind[i] == 4
            level = _sphere_level3(max(obsHx[i], obsHy[i], obsHz[i]), hObsUsed)
            _build_ellipsoid_plc3!(M, obsCx[i], obsCy[i], obsCz[i], obsHx[i], obsHy[i], obsHz[i], level, label)
        else
            nn = (max(1, ceil(Int, 2.0 * obsHx[i] / hObsUsed)), max(1, ceil(Int, 2.0 * obsHy[i] / hObsUsed)),
                  max(1, ceil(Int, 2.0 * obsHz[i] / hObsUsed)))
            lo = (round((obsCx[i] - obsHx[i]) / qLat) * qLat, round((obsCy[i] - obsHy[i]) / qLat) * qLat,
                  round((obsCz[i] - obsHz[i]) / qLat) * qLat)
            dd = (round(2.0 * obsHx[i] / nn[1] / qLat) * qLat, round(2.0 * obsHy[i] / nn[2] / qLat) * qLat,
                  round(2.0 * obsHz[i] / nn[3] / qLat) * qLat)
            _build_box_plc3!(M, lo, dd, nn, (label, label, label, label, label, label))
        end
    end
    _setup_periodic3!(M, (0.0, 0.0, 0.0), Lq, per, hasStep)

    # ---- Insert the input vertices.
    start = c1
    for v in 5:M.nV[]
        _insert3!(M, v, start, 0, 0, 0, 0) == 0 || error("internal error: plain insertion failed")
        start = M.vCell[v]
    end

    # ---- Make every segment an edge and every subfacet a face.
    _recover3!(M)

    # ---- Set the domain flags. Then refine the cells in the domain.
    _classify3!(M)
    M.doBad[] = true
    ids = Int[c for c in 1:M.nC[] if M.cellAlive[c] == 1 && M.cellIn[c] == 1]
    isempty(ids) && error("the domain has no cell. Check the box and the obstacles.")
    _scan3!(M, ids, length(ids))
    _run_refinement3!(M)
    # A subfacet that an insertion deletes returns later. Between the two
    # events, the flags of the cells next to it can be wrong. Repeat the
    # steps below until a pass inserts no vertex. First, make every
    # segment an edge and every subfacet a face. Then set the flags again
    # from the finished surface. Then refine the cells that the new flags
    # put in the domain.
    rounds = 0
    while true
        rounds += 1
        rounds > 50 && error("internal error: the domain flags do not become stable")
        inner = 0
        while _mark_present3!(M) > 0
            inner += 1
            inner > 100 && error("internal error: a segment or subfacet is missing after refinement")
            _run_refinement3!(M)
        end
        _classify3!(M)
        nBefore = M.nV[]
        ids = Int[c for c in 1:M.nC[] if M.cellAlive[c] == 1 && M.cellIn[c] == 1]
        _scan3!(M, ids, length(ids))
        _run_refinement3!(M)
        M.nV[] == nBefore && break
    end
    exactShare = M.insCount[1] == 0 ? 0.0 : M.insCount[2] / M.insCount[1]

    # ---- Remove the cells outside the domain.
    pts, cells, labels = _compact3(M)
    nPts = size(pts, 1)
    nCells = size(cells, 1)
    meas = zeros(Float64, nCells)
    signed_measure_3d_kernel(cells, pts, nCells, meas)
    nNeg = zeros(Int, 1)
    count_negative_kernel(meas, nCells, nNeg)
    if nNeg[1] > 0
        _log(logBuf, "  [warn] tetra: $(nNeg[1]) cells had a negative volume. The writer reordered them.")
        fix_orientation_kernel(meas, nCells, 4, cells)
    end

    # ---- Flip the cells around slivers. Each pass flips faces and edges
    # of the cells below the goal. The vertices stay where they are.
    reportRad = deg2rad(minDihedral > 0 ? minDihedral : 10.0)
    goalMaxRad = maxDihedral > 0 ? deg2rad(maxDihedral) : Inf
    nBelowStart = _dihedral_stats3(pts, cells, reportRad)[3]
    nAboveStart = _dihedral_stats3(pts, cells, reportRad, goalMaxRad)[4]
    flipsDone = 0
    if minDihedral > 0 || maxDihedral > 0
        for pass in 1:10
            why = zeros(Int, 4)
            cells, nTried, nDone = _flip_pass3(pts, cells, deg2rad(minDihedral), ratioBound, deg2rad(1.0), why, goalMaxRad)
            _log(logBuf, "  flip pass $pass: $nTried candidates, $nDone flips. Rejected: $(why[1]) by volume, $(why[2]) by radius-edge ratio, $(why[3]) by angle gain")
            flipsDone += nDone
            nDone == 0 && break
        end
        nCells = size(cells, 1)
        meas = zeros(Float64, nCells)
    end
    edges, c2e = _build_edge_registry(cells, 3)
    nEdges = size(edges, 1)

    # ---- Smooth the interior vertices. A sweep stays only when no cell
    # flips and the smallest dihedral angle does not shrink.
    deg = zeros(Int, nPts)
    for e in 1:nEdges
        deg[edges[e, 1]] += 1
        deg[edges[e, 2]] += 1
    end
    nbrOff = ones(Int, nPts + 1)
    for v in 1:nPts
        nbrOff[v + 1] = nbrOff[v] + deg[v]
    end
    nbrIdx = zeros(Int, nbrOff[nPts + 1] - 1)
    cursor = copy(nbrOff[1:nPts])
    for e in 1:nEdges
        u = edges[e, 1]; w = edges[e, 2]
        nbrIdx[cursor[u]] = w; cursor[u] += 1
        nbrIdx[cursor[w]] = u; cursor[w] += 1
    end
    avgPts = zeros(Float64, nPts, 3)
    newPts = zeros(Float64, nPts, 3)
    v2cOff, v2cIdx = _vertex_to_cell(nPts, cells)
    minDeg, maxDeg, nLow, nHigh = _dihedral_stats3(pts, cells, reportRad, goalMaxRad)
    sweepsDone = 0
    for _ in 1:sweeps
        smooth_jacobi_3d_kernel(pts, nbrOff, nbrIdx, nPts, avgPts)
        # Try a full half step. Halve the step when the sweep makes the
        # smallest dihedral angle worse or flips a cell.
        accepted = false
        omega = 0.5
        for _try in 1:3
            smooth_accept_3d_kernel(pts, avgPts, labels, v2cOff, v2cIdx, cells, nPts, omega, newPts)
            signed_measure_3d_kernel(cells, newPts, nCells, meas)
            nNeg[1] = 0
            count_negative_kernel(meas, nCells, nNeg)
            if nNeg[1] == 0
                minNew, maxNew, nLowNew, nHighNew = _dihedral_stats3(newPts, cells, reportRad, goalMaxRad)
                # With a goal for the largest angle, neither the largest angle
                # nor the number of cells above the goal may grow.
                if minNew >= minDeg && (maxDihedral == 0 || (maxNew <= maxDeg && nHighNew <= nHigh))
                    pts, newPts = newPts, pts
                    minDeg, maxDeg, nLow, nHigh = minNew, maxNew, nLowNew, nHighNew
                    accepted = true
                    break
                end
            end
            omega *= 0.5
        end
        accepted || break
        sweepsDone += 1
    end
    maxRatio = _max_ratio3(pts, cells)

    info = (nVertices = nPts, nCells = nCells, nEdges = nEdges, minDihedralDeg = minDeg,
            maxDihedralDeg = maxDeg, nBelowGoal = nLow, nBelowStart = nBelowStart,
            nAboveGoal = nHigh, nAboveStart = nAboveStart,
            goalDeg = rad2deg(reportRad), flipsDone = flipsDone, maxRatio = maxRatio,
            sweepsDone = sweepsDone, exactShare = exactShare, boxSize = Lq, step = stepOut)
    return pts, cells, edges, c2e, labels, info
end

# =====================================================================
# builders, config check, periodicity -- driver code, no package needed
# =====================================================================

# ── Helpers of the structured builders ───────────────────────────────────

# Turn a diagonal name into the integer mode code the kernels take.
function _diagonal_mode_2d(name::AbstractString)
    name == "backslash" && return 0
    name == "slash" && return 1
    name == "alternate" && return 2
    error("diagonal must be one of (\"backslash\", \"slash\", \"alternate\") for a 2-D mesh, got '$name'")
end

function _diagonal_mode_3d(name::AbstractString)
    (name == "main" || name == "fixed") && return 0
    name == "flip_x" && return 1
    name == "flip_y" && return 2
    name == "flip_z" && return 3
    name == "alternate_layers" && return 4
    error("diagonal must be one of (\"main\", \"flip_x\", \"flip_y\", \"flip_z\", " *
          "\"alternate_layers\") for a 3-D mesh, got '$name'")
end

# 2-D only: gridsplit and equilateral both need edge markers.
# Structured grid indices, recovered from a point's flat 0-based
# index, tell directly whether an edge lies on one box side.
function _edge_markers_grid_2d(edges::Matrix{Int}, nx::Int, ny::Int)
    nCols = nx + 1
    edgeMk = zeros(Int32, size(edges, 1))
    for r in 1:size(edges, 1)
        # edges holds 1-based Julia row indices; divrem needs the
        # underlying 0-based flat grid index
        u, v = edges[r, 1] - 1, edges[r, 2] - 1
        ju, iu = divrem(u, nCols)
        jv, iv = divrem(v, nCols)
        marker = 0
        if ju == 0 && jv == 0
            marker = 1
        elseif iu == nx && iv == nx
            marker = 2
        elseif ju == ny && jv == ny
            marker = 3
        elseif iu == 0 && iv == 0
            marker = 4
        end
        edgeMk[r] = marker
    end
    return edgeMk
end

# Return the sum of the first m powers of r = exp(s). The sum is 1 + r +
# ... + r^(m-1). The form expm1(m s) / expm1(s) keeps full precision for
# small s. At s = 0 the sum is m.
function _geometric_sum(m::Int, s::Float64)
    s == 0.0 && return Float64(m)
    return expm1(m * s) / expm1(s)
end

# Find the ratio of consecutive cell widths that gives a first cell of
# width h on an axis. The axis has n cells and the length L. With
# symmetric true, each half has n / 2 cells and the length L / 2. A
# positive h puts the small cells at the low end, a negative h at the
# high end. The cell widths grow by the ratio from the first cell, so a
# first cell larger than the uniform width has no solution. The function
# uses bisection on the logarithm of the ratio. It stops with an error
# for no solution and for a ratio that makes the grid overflow.
function _first_height_ratio(n::Int, L::Float64, h::Float64, symmetric::Bool, axisName::AbstractString)
    h != 0.0 || error("stretching_first_height on axis $axisName must not be 0 here")
    m = symmetric ? div(n, 2) : n
    Lh = symmetric ? 0.5 * L : L
    target = Lh / abs(h)
    # The uniform grid has a sum of m. A smaller target has no ratio above 1.
    if target < m * (1.0 - 1.0e-12)
        error("stretching_first_height on axis $axisName: the first cell $(abs(h)) is larger than the " *
              "uniform width $(Lh / m). Use a smaller value, more cells, or a ratio.")
    end
    if abs(target - m) <= 1.0e-12 * m
        return 1.0
    end
    # The largest log-ratio keeps ratio^m below exp(700), as the kernel needs.
    sHigh = 700.0 / m
    if target > _geometric_sum(m, sHigh)
        error("stretching_first_height on axis $axisName: the first cell $(abs(h)) needs a ratio " *
              "above exp($(round(sHigh, digits = 3))) for $m cells. Use a larger value or more cells.")
    end
    sLow = 0.0
    for _ in 1:200
        sMid = 0.5 * (sLow + sHigh)
        if _geometric_sum(m, sMid) < target
            sLow = sMid
        else
            sHigh = sMid
        end
    end
    s = 0.5 * (sLow + sHigh)
    return h > 0.0 ? exp(s) : exp(-s)
end

# Check stretching_first_height and turn it into a ratio for each axis.
# The key has dim numbers. An axis with 0 keeps its stretching_ratio.
# The function stores the ratios in cfg["stretching_ratio"] and the first
# heights in cfg["stretching_first_height"] as Float64 values.
function _resolve_first_height!(cfg::Dict, dim::Int)
    fh = cfg["stretching_first_height"]
    (fh isa AbstractVector && length(fh) == dim) ||
        error("'stretching_first_height' needs $dim numbers, one for each axis")
    all(v -> v isa Real && !(v isa Bool) && isfinite(v), fh) ||
        error("'stretching_first_height' needs finite numbers, 0 turns the key off on an axis")
    heights = Float64.(fh)
    ratios = Float64.(cfg["stretching_ratio"])
    for d in 1:dim
        heights[d] == 0.0 && continue
        axisName = _dirs()[d]
        ratios[d] == 1.0 ||
            error("axis $axisName has stretching_first_height and stretching_ratio. Give only one of them.")
        sym = Bool(cfg["stretching_symmetric"][d])
        n = Int(cfg["n_divisions"][d])
        if sym
            heights[d] > 0.0 || error("stretching_first_height on axis $axisName must be positive with stretching_symmetric")
            (n >= 2 && iseven(n)) ||
                error("stretching_first_height with stretching_symmetric needs an even n_divisions on axis $axisName, got $n")
        end
        ratios[d] = _first_height_ratio(n, Float64(cfg["box_length"][d]), heights[d], sym, axisName)
    end
    cfg["stretching_ratio"] = ratios
    cfg["stretching_first_height"] = heights
    return cfg
end

# Fill nx+1 breakpoints, scaled to [0, L], from cfg's stretching keys
# for axis d (1-based). Falls back to uniform spacing when cfg carries
# no stretching keys at all (the equilateral case).
function _axis_positions(logBuf::IOBuffer, cfg::Dict, d::Int, n::Int, L::Float64)
    pos = zeros(Float64, n + 1)
    ratio = haskey(cfg, "stretching_ratio") ? cfg["stretching_ratio"][d] : 1.0
    symmetricBool = haskey(cfg, "stretching_symmetric") ? cfg["stretching_symmetric"][d] : false
    symmetric = symmetricBool ? 1 : 0
    if symmetricBool && mod(n, 2) != 0
        _log(logBuf, "  [warn] stretching_symmetric on axis $(_dirs()[d]): n_divisions=$n is odd -- " *
             "the two mirrored halves will have slightly different cell counts, giving a " *
             "small kink at the center; use an even value for a perfectly symmetric grid")
    end
    stretch_positions_kernel(n, div(n, 2), n - div(n, 2), ratio, symmetric, pos)
    scale_positions_kernel(pos, n + 1, 1, [L])
    if haskey(cfg, "stretching_first_height") && cfg["stretching_first_height"][d] != 0.0
        w = diff(pos)
        _log(logBuf, "  first-height grading on axis $(_dirs()[d]): first cell $(cfg["stretching_first_height"][d]), " *
             "ratio $(round(ratio, sigdigits = 8)), widths from $(round(minimum(w), sigdigits = 6)) to $(round(maximum(w), sigdigits = 6))")
    end
    return pos
end

function _check_cell_orientation(logBuf::IOBuffer, signedMeasure::Vector{Float64}, meshType::AbstractString)
    nPos = count(>(0), signedMeasure)
    nNeg = count(<(0), signedMeasure)
    if nPos > 0 && nNeg > 0
        _log(logBuf, "  [warn] $meshType: cells are not consistently oriented ($nPos positive, $nNeg negative signed measure)")
    end
end

# ── Step domain helpers ──────────────────────────────────────────────────

# Return the number of grid cells that lie before the grid line at value.
# The grid lines are the entries of pos. Stop with an error when no grid
# line lies within tol of value. The error names the two nearest lines.
function _step_index(pos::Vector{Float64}, value::Float64, tol::Float64, what::AbstractString, axisName::AbstractString)
    n = length(pos)
    for k in 1:n
        abs(pos[k] - value) < tol && return k - 1
    end
    below = pos[1]
    above = pos[n]
    for k in 1:n
        pos[k] < value && (below = pos[k])
    end
    for k in n:-1:1
        pos[k] > value && (above = pos[k])
    end
    error("step $what $value is not on a grid line along $axisName. The nearest grid lines are $below and $above.")
end

# Keep the cells that have keep[c] == 1. Renumber the vertices that these
# cells use and keep their order. Return the new vertex array and the new
# cell array.
function _compact_by_cells(pts::Matrix{Float64}, cells::Matrix{Int}, keep::Vector{Int})
    nCells = size(cells, 1)
    nc = size(cells, 2)
    used = zeros(Int, size(pts, 1))
    nKeep = 0
    for c in 1:nCells
        keep[c] == 1 || continue
        nKeep += 1
        for k in 1:nc
            used[cells[c, k]] = 1
        end
    end
    newIdx = zeros(Int, size(pts, 1))
    nPts = 0
    for v in 1:size(pts, 1)
        if used[v] == 1
            nPts += 1
            newIdx[v] = nPts
        end
    end
    newPts = zeros(Float64, nPts, size(pts, 2))
    for v in 1:size(pts, 1)
        used[v] == 1 || continue
        for d in 1:size(pts, 2)
            newPts[newIdx[v], d] = pts[v, d]
        end
    end
    newCells = zeros(Int, nKeep, nc)
    r = 0
    for c in 1:nCells
        keep[c] == 1 || continue
        r += 1
        for k in 1:nc
            newCells[r, k] = newIdx[cells[c, k]]
        end
    end
    return newPts, newCells
end

# Return the isBnd array of an edge registry. An edge that only one cell
# uses is a boundary edge. The array holds 1 for such an edge, else 0.
function _boundary_edge_flags(c2e::Matrix{Int}, nEdges::Int)
    edgeCount = zeros(Int, nEdges)
    for c in 1:size(c2e, 1), k in 1:size(c2e, 2)
        edgeCount[c2e[c, k] + 1] += 1
    end
    isBnd = zeros(Int, nEdges)
    for e in 1:nEdges
        edgeCount[e] == 1 && (isBnd[e] = 1)
    end
    return isBnd
end

# Stop because faces or edges belong to more than two cells. A face of a valid mesh has one cell on
# each side at most. More cells mean that cells overlap or that the mesh is badly connected there.
#
# pts: the vertices of the mesh. verts: the vertex numbers of the first face or edge of this kind.
# num: how many there are. what: "edge" or "face".
function _stop_shared_facets(pts::Matrix{Float64}, verts::Vector{Int}, num::Int, what::String)
    mid = [round(sum(pts[v, d] for v in verts) / length(verts), sigdigits = 6) for d in 1:length(verts)]
    error("The number of $(what)s that belong to more than two cells is $num. Cells overlap or the mesh is badly connected " *
          "there. The first $what of this kind has its center at ($(join(mid, ", "))). This is a fault of the writer, so " *
          "report it with the config file. A different mesh size can avoid it.")
end

# Stop when an edge of a 2-D mesh belongs to more than two cells. _boundary_faces3 does the same
# for the faces of a 3-D mesh.
#
# pts: the vertices of the mesh. edges: the edge table. c2e: the edges of each cell, 0-based.
function _check_edge_share(pts::Matrix{Float64}, edges::Matrix{Int}, c2e::Matrix{Int})
    num = zeros(Int, size(edges, 1))
    for c in 1:size(c2e, 1), k in 1:size(c2e, 2)
        num[c2e[c, k] + 1] += 1
    end
    bad = findall(>(2), num)
    isempty(bad) && return nothing
    _stop_shared_facets(pts, edges[bad[1], :], length(bad), "edge")
end

# Return the side of the face (a, b, c) on which the point s lies: 1 or -1. Return 2 when s lies in
# the plane of the face, so that a sum of two sides is 0 only for 1 and -1.
function _face_side(pts::Matrix{Float64}, a::Int, b::Int, c::Int, s::Int)
    ux = pts[b, 1] - pts[a, 1]; uy = pts[b, 2] - pts[a, 2]; uz = pts[b, 3] - pts[a, 3]
    vx = pts[c, 1] - pts[a, 1]; vy = pts[c, 2] - pts[a, 2]; vz = pts[c, 3] - pts[a, 3]
    d = (uy * vz - uz * vy) * (pts[s, 1] - pts[a, 1]) +
        (uz * vx - ux * vz) * (pts[s, 2] - pts[a, 2]) +
        (ux * vy - uy * vx) * (pts[s, 3] - pts[a, 3])
    return d > 0 ? Int8(1) : d < 0 ? Int8(-1) : Int8(2)
end

# Stop because the two cells of faces or edges lie on the same side. The two cells then overlap, or
# one of them has no volume.
#
# The arguments are those of _stop_shared_facets.
function _stop_folded_facets(pts::Matrix{Float64}, verts::Vector{Int}, num::Int, what::String)
    mid = [round(sum(pts[v, d] for v in verts) / length(verts), sigdigits = 6) for d in 1:length(verts)]
    error("The number of $(what)s with both cells on the same side is $num. The two cells overlap there, or one of them is " *
          "flat. The first $what of this kind has its center at ($(join(mid, ", "))). This is a fault of the writer, so " *
          "report it with the config file. A different mesh size can avoid it.")
end

# Stop when the two cells of an edge of a 2-D mesh lie on the same side of it. The function
# _boundary_faces3 does the same for the faces of a 3-D mesh.
#
# pts: the vertices of the mesh. cells: the triangles. edges: the edge table. c2e: the edges of each
# cell, 0-based.
function _check_edge_sides(pts::Matrix{Float64}, cells::Matrix{Int}, edges::Matrix{Int}, c2e::Matrix{Int})
    num = zeros(Int, size(edges, 1))
    sides = zeros(Int, size(edges, 1))
    for c in 1:size(c2e, 1), k in 1:size(c2e, 2)
        e = c2e[c, k] + 1
        a = edges[e, 1]; b = edges[e, 2]
        s = cells[c, 1] + cells[c, 2] + cells[c, 3] - a - b      # The vertex that is not on the edge.
        d = (pts[b, 1] - pts[a, 1]) * (pts[s, 2] - pts[a, 2]) - (pts[b, 2] - pts[a, 2]) * (pts[s, 1] - pts[a, 1])
        num[e] += 1
        sides[e] += d > 0 ? 1 : d < 0 ? -1 : 2
    end
    bad = findall(e -> num[e] == 2 && sides[e] != 0, 1:size(edges, 1))
    isempty(bad) && return nothing
    _stop_folded_facets(pts, edges[bad[1], :], length(bad), "edge")
end

# ── Builders ─────────────────────────────────────────────────────────────
#
# A builder takes the checked config. It returns one NamedTuple, made by
# _builder_result. The fields are:
#   pts             vertex array with dim columns
#   cells           cell array, 1-based, positive orientation
#   ptMk            Int32 vertex markers
#   edgeMk          Int32 edge markers (2-D), or nothing
#   edges, c2e      edge array and cell-to-edge array, or nothing. A
#                   builder that has them already (the Delaunay types
#                   need them for smoothing) passes them on. When they
#                   are nothing, main builds them once.
#   obstacles       vector of obstacle records, can be empty
#   boxSize         exact box lengths that the vertices use, for the
#                   periodic search
#   info            NamedTuple of statistics, or nothing
#   edgeMarkerRule  :given (edgeMk is ready), :grid (main computes the
#                   edge markers of a 2-D grid mesh once the edge array
#                   exists), or :none (3-D, no edge markers)
#   edgeMarkerArgs  extra arguments of the rule, a Tuple
#   step            NamedTuple (length, height) for a domain with a
#                   backward-facing step, or nothing
function _builder_result(pts, cells, ptMk, edgeMk, edges, c2e, obstacles, boxSize, info,
                         edgeMarkerRule::Symbol, edgeMarkerArgs::Tuple, step = nothing, layers = nothing)
    return (pts = pts, cells = cells, ptMk = ptMk, edgeMk = edgeMk, edges = edges, c2e = c2e,
            obstacles = obstacles, boxSize = boxSize, info = info,
            edgeMarkerRule = edgeMarkerRule, edgeMarkerArgs = edgeMarkerArgs, step = step, layers = layers)
end

function _build_gridsplit(logBuf::IOBuffer, cfg::Dict)
    Lx, Ly = cfg["box_length"]
    nx, ny = cfg["n_divisions"]
    mode = _diagonal_mode_2d(cfg["diagonal"])
    px = _axis_positions(logBuf, cfg, 1, nx, Lx)
    py = _axis_positions(logBuf, cfg, 2, ny, Ly)

    nPts = (nx + 1) * (ny + 1)
    pts = zeros(Float64, nPts, 2)
    grid_points_2d_kernel(nx, ny, px, py, pts)

    nCells = 2 * nx * ny
    cells0 = zeros(Int, nCells, 3)
    grid_triangles_2d_kernel(nx, ny, mode, cells0)

    meas = zeros(Float64, nCells)
    signed_measure_2d_kernel(cells0, pts, nCells, meas)
    fix_orientation_kernel(meas, nCells, 3, cells0)
    # Measure again, so the check sees the cells after the fix.
    signed_measure_2d_kernel(cells0, pts, nCells, meas)
    _check_cell_orientation(logBuf, meas, "gridsplit")

    if cfg["step"] !== nothing
        return _gridsplit_step(pts, cells0, px, py, cfg)
    end

    ptMk = zeros(Int32, nPts)
    point_markers_grid_2d_kernel(nx, ny, ptMk)

    return _builder_result(pts, cells0, ptMk, nothing, nothing, nothing, NamedTuple[],
                           cfg["box_length"], nothing, :grid, (nx, ny))
end

# Cut the step block out of a full gridsplit mesh. The step corner must lie
# on a grid line. The markers come from the coordinates.
function _gridsplit_step(pts::Matrix{Float64}, cells0::Matrix{Int}, px::Vector{Float64}, py::Vector{Float64}, cfg::Dict)
    Lx, Ly = cfg["box_length"]
    nx = length(px) - 1
    tol = 1.0e-9 * max(Lx, Ly)
    ix = _step_index(px, cfg["step"].length, tol, "length", "x")
    jy = _step_index(py, cfg["step"].height, tol, "height", "y")
    # Rectangle r (0-based) has the two rows 2r+1 and 2r+2.
    nCells0 = size(cells0, 1)
    keep = ones(Int, nCells0)
    for c in 1:nCells0
        r = div(c - 1, 2)
        (mod(r, nx) < ix && div(r, nx) < jy) && (keep[c] = 0)
    end
    pts2, cells = _compact_by_cells(pts, cells0, keep)
    nPts = size(pts2, 1)
    nCells = size(cells, 1)

    edges, c2e = _build_edge_registry(cells, 2)
    nEdges = size(edges, 1)
    isBnd = _boundary_edge_flags(c2e, nEdges)
    stepL = px[ix + 1]
    stepH = py[jy + 1]
    noKind = zeros(Int, 0)
    noVal = zeros(Float64, 0)
    ptMk = zeros(Int32, nPts)
    point_markers_2d_domain_kernel(pts2, nPts, Lx, Ly, tol, noKind, noVal, noVal, noVal, noVal, Int[1], noVal, noVal, 0, stepL, stepH, ptMk)
    edgeMk = zeros(Int32, nEdges)
    edge_markers_2d_domain_kernel(pts2, edges, isBnd, nEdges, Lx, Ly, tol, noKind, noVal, noVal, noVal, noVal, Int[1], noVal, noVal, 0, stepL, stepH, edgeMk)

    return _builder_result(pts2, cells, ptMk, edgeMk, edges, c2e, NamedTuple[],
                           cfg["box_length"], nothing, :given, (), (length = stepL, height = stepH))
end

function _build_equilateral(logBuf::IOBuffer, cfg::Dict)
    Lx, Ly = cfg["box_length"]
    nx, ny = cfg["n_divisions"]
    dx = Lx / nx
    dy = Ly / ny
    dyEq = dx * sqrt(3.0) / 2.0
    if abs(dy - dyEq) / dyEq > 0.02
        _log(logBuf, "  [info] equilateral: the interior triangles are equilateral at dy = " *
             "$(round(dyEq, digits = 5)) (Ly/ny = $(round(dy, digits = 5)))")
    end
    if mod(ny, 2) != 0 && cfg["periodic"][2]
        _log(logBuf, "  [warn] equilateral: periodic_y requested with an odd n_divisions[2]; " *
             "the top and bottom rows will not line up exactly")
    end

    nPts = (div(ny, 2) + 1) * (nx + 1) + div(ny + 1, 2) * (nx + 2)
    pts = zeros(Float64, nPts, 2)
    equilateral_points_kernel(nx, ny, Lx, Ly, pts)

    nCells = ny * (2 * nx + 1)
    cells0 = zeros(Int, nCells, 3)
    equilateral_triangles_kernel(nx, ny, cells0)

    meas = zeros(Float64, nCells)
    signed_measure_2d_kernel(cells0, pts, nCells, meas)
    fix_orientation_kernel(meas, nCells, 3, cells0)
    # Measure again, so the check sees the cells after the fix.
    signed_measure_2d_kernel(cells0, pts, nCells, meas)
    _check_cell_orientation(logBuf, meas, "equilateral")

    # The rows have different lengths, so the markers come from the
    # coordinates, as for the Delaunay mesh.
    edges, c2e = _build_edge_registry(cells0, 2)
    nEdges = size(edges, 1)
    edgeCount = zeros(Int, nEdges)
    for ci in 1:nCells, li in 1:3
        edgeCount[c2e[ci, li] + 1] += 1
    end
    isBnd = zeros(Int, nEdges)
    for e in 1:nEdges
        edgeCount[e] == 1 && (isBnd[e] = 1)
    end
    tol = 1.0e-9 * max(Lx, Ly)
    noKind = zeros(Int, 0)
    noVal = zeros(Float64, 0)
    ptMk = zeros(Int32, nPts)
    point_markers_2d_domain_kernel(pts, nPts, Lx, Ly, tol, noKind, noVal, noVal, noVal, noVal, Int[1], noVal, noVal, 0, 0.0, 0.0, ptMk)
    edgeMk = zeros(Int32, nEdges)
    edge_markers_2d_domain_kernel(pts, edges, isBnd, nEdges, Lx, Ly, tol, noKind, noVal, noVal, noVal, noVal, Int[1], noVal, noVal, 0, 0.0, 0.0, edgeMk)

    return _builder_result(pts, cells0, ptMk, edgeMk, edges, c2e, NamedTuple[],
                           cfg["box_length"], nothing, :given, ())
end

function _build_kuhn(logBuf::IOBuffer, cfg::Dict)
    Lx, Ly, Lz = cfg["box_length"]
    nx, ny, nz = cfg["n_divisions"]
    mode = _diagonal_mode_3d(cfg["diagonal"])
    px = _axis_positions(logBuf, cfg, 1, nx, Lx)
    py = _axis_positions(logBuf, cfg, 2, ny, Ly)
    pz = _axis_positions(logBuf, cfg, 3, nz, Lz)

    nPts = (nx + 1) * (ny + 1) * (nz + 1)
    pts = zeros(Float64, nPts, 3)
    grid_points_3d_kernel(nx, ny, nz, px, py, pz, pts)

    nCells = 6 * nx * ny * nz
    cells0 = zeros(Int, nCells, 4)
    kuhn_tets_kernel(nx, ny, nz, mode, _kuhn_perm_axis(), _kuhn_perm_parity(), cells0)

    meas = zeros(Float64, nCells)
    signed_measure_3d_kernel(cells0, pts, nCells, meas)
    fix_orientation_kernel(meas, nCells, 4, cells0)
    # Measure again, so the check sees the cells after the fix.
    signed_measure_3d_kernel(cells0, pts, nCells, meas)
    _check_cell_orientation(logBuf, meas, "kuhn")

    if cfg["step"] !== nothing
        return _kuhn_step(pts, cells0, px, py, cfg)
    end

    ptMk = zeros(Int32, nPts)
    point_markers_grid_3d_kernel(nx, ny, nz, ptMk)

    return _builder_result(pts, cells0, ptMk, nothing, nothing, nothing, NamedTuple[],
                           cfg["box_length"], nothing, :none, ())
end

# Cut the step block out of a full kuhn mesh. The step corner must lie on
# a grid line. The block spans all layers along z. The markers come from
# the coordinates.
function _kuhn_step(pts::Matrix{Float64}, cells0::Matrix{Int}, px::Vector{Float64}, py::Vector{Float64}, cfg::Dict)
    Lx, Ly, Lz = cfg["box_length"]
    nx = length(px) - 1
    ny = length(py) - 1
    tol = 1.0e-9 * max(Lx, Ly, Lz)
    ix = _step_index(px, cfg["step"].length, tol, "length", "x")
    jy = _step_index(py, cfg["step"].height, tol, "height", "y")
    # Cube q (0-based) has the 6 rows 6q+1 to 6q+6. Its column is
    # mod(q, nx) and its row is mod(div(q, nx), ny).
    nCells0 = size(cells0, 1)
    keep = ones(Int, nCells0)
    for c in 1:nCells0
        q = div(c - 1, 6)
        (mod(q, nx) < ix && mod(div(q, nx), ny) < jy) && (keep[c] = 0)
    end
    pts2, cells = _compact_by_cells(pts, cells0, keep)
    nPts = size(pts2, 1)
    stepL = px[ix + 1]
    stepH = py[jy + 1]
    ptMk = zeros(Int32, nPts)
    point_markers_3d_step_kernel(pts2, nPts, Lx, Ly, Lz, tol, stepL, stepH, ptMk)

    return _builder_result(pts2, cells, ptMk, nothing, nothing, nothing, NamedTuple[],
                           cfg["box_length"], nothing, :none, (), (length = stepL, height = stepH))
end

# ── Boundary layers: config, walls and columns ─────────────────────────
#
# The key boundary_layers puts thin cells next to walls. The writer meshes
# a reduced domain with the Delaunay mesher. The reduced domain is the
# box with its wall sides moved inward and the bodies grown outward by the
# thickness of the layers. Then the writer finds, for each vertex of the
# layer top, the closest point of the wall. The segment between them is a
# column. The writer puts points on each column and fills the layers
# with quadrilaterals (2-D) or prisms (3-D). It cuts them into triangles or
# tetrahedra with a rule that depends on the vertex numbers only, so that
# neighbors always match.

# Find the number of layers, the growth and the thickness of one record.
# With nLayers above 0 the thickness follows from the first height h1
# and the growth g. With nLayers = 0 the thickness is given. The number
# of layers is then the nearest whole number for the growth g, but not
# more than the thickness allows. The growth is then solved again so that
# the layers fill the thickness exactly. Return the number of layers, the
# growth and the thickness.
function _layer_stack(h1::Float64, g::Float64, nLayers::Int, thickness::Float64)
    if nLayers > 0
        return nLayers, g, h1 * _geometric_sum(nLayers, log(g))
    end
    S = thickness / h1
    S >= 1.0 - 1.0e-9 || error("the thickness $thickness is smaller than the first height $h1")
    N = g == 1.0 ? floor(Int, S + 1.0e-9) : round(Int, log(1.0 + S * (g - 1.0)) / log(g))
    N = max(1, min(N, floor(Int, S + 1.0e-9)))
    if N == 1
        abs(S - 1.0) < 1.0e-9 ||
            error("the thickness $thickness is not a multiple of the first height $h1 for one layer. Give 'layers' or change the thickness.")
        return 1, g, h1
    end
    sHigh = 700.0 / N
    _geometric_sum(N, sHigh) >= S || error("the thickness $thickness needs a growth that overflows for $N layers")
    sLow = 0.0
    for _ in 1:200
        sMid = 0.5 * (sLow + sHigh)
        if _geometric_sum(N, sMid) < S
            sLow = sMid
        else
            sHigh = sMid
        end
    end
    gUsed = exp(0.5 * (sLow + sHigh))
    return N, gUsed, h1 * _geometric_sum(N, log(gUsed))
end

# Return the fractions of the thickness at the column points 0 to N. The
# point k has the distance h1 (g^k - 1) / (g - 1) from the wall. The first
# fraction is 0 and the last is exactly 1.
function _layer_fractions(h1::Float64, g::Float64, N::Int)
    frac = zeros(Float64, N + 1)
    lg = log(g)
    total = _geometric_sum(N, lg)
    for k in 1:N - 1
        frac[k + 1] = _geometric_sum(k, lg) / total
    end
    frac[N + 1] = 1.0
    return frac
end

# Check the key boundary_layers and return one record for each entry.
# A record has the marker numbers of its walls, the first height, the
# growth, the number of layers, the thickness and the top size. The
# top size is nothing when the key is absent. The argument scale
# multiplies the first height. A hierarchy that holds the first height at
# the finest level gives the scale 2^(levels - 1) for level 0. The field
# firstHeightGiven keeps the value of the config.
function _resolve_boundary_layers(raw, scale::Float64 = 1.0)
    raw === nothing && return NamedTuple[]
    raw isa AbstractVector || error("'boundary_layers' must be a list of records")
    known = ("walls", "first_height", "growth", "layers", "thickness", "top_size")
    recs = NamedTuple[]
    used = Set{Int}()
    for (i, r) in enumerate(raw)
        r isa AbstractDict || error("boundary_layers[$i] must be a mapping")
        for k in keys(r)
            k in known || error("boundary_layers[$i]: unknown key '$k'. Valid keys: $(join(known, ", "))")
        end
        for k in ("walls", "first_height", "growth")
            haskey(r, k) || error("boundary_layers[$i]: '$k' is required")
        end
        w = r["walls"]
        (w isa AbstractVector && !isempty(w) && all(m -> m isa Integer && !(m isa Bool) && m > 0, w)) ||
            error("boundary_layers[$i]: 'walls' must be a list of marker numbers")
        walls = Int.(w)
        length(unique(walls)) == length(walls) || error("boundary_layers[$i]: 'walls' has a repeated marker")
        for m in walls
            m in used && error("boundary_layers[$i]: the wall $m is in two records")
            push!(used, m)
        end
        function num(key)
            v = r[key]
            (v isa Real && !(v isa Bool) && isfinite(v)) || error("boundary_layers[$i]: '$key' must be a number, got $(repr(v))")
            return Float64(v)
        end
        h1Given = num("first_height")
        h1Given > 0 || error("boundary_layers[$i]: 'first_height' must be greater than 0")
        h1 = h1Given * scale
        g = num("growth")
        g >= 1.0 || error("boundary_layers[$i]: 'growth' must be 1 or more, got $g")
        haskey(r, "layers") != haskey(r, "thickness") ||
            error("boundary_layers[$i]: give exactly one of 'layers' and 'thickness'")
        nLayers = 0
        thickness = 0.0
        if haskey(r, "layers")
            v = r["layers"]
            (v isa Integer && !(v isa Bool) && v >= 1) || error("boundary_layers[$i]: 'layers' must be a whole number of 1 or more")
            nLayers = Int(v)
        else
            thickness = num("thickness")
            thickness > 0 || error("boundary_layers[$i]: 'thickness' must be greater than 0")
        end
        topSize = haskey(r, "top_size") ? num("top_size") : nothing
        topSize === nothing || topSize > 0 || error("boundary_layers[$i]: 'top_size' must be greater than 0")
        N, gUsed, T = try
            _layer_stack(h1, g, nLayers, thickness)
        catch e
            e isa ErrorException || rethrow()
            error("boundary_layers[$i]: " * e.msg)
        end
        push!(recs, (walls = walls, firstHeight = h1, firstHeightGiven = h1Given, growth = gUsed, growthGiven = g, nLayers = N,
                     thickness = T, topSize = topSize))
    end
    return recs
end

# Return the polygon at distance T outside a closed polygon. At a convex corner the offset has an arc
# around the corner with chords of at most hStep and at most 15 degrees. A concave corner has the
# point where the two offset edges meet. A convex corner with a turn of less than 15 degrees has it too.
# The points of the result are not closed.
# The function stops with an error when the offset comes closer than T to the polygon.
function _offset_outline2(px::Vector{Float64}, py::Vector{Float64}, T::Float64, hStep::Float64, idx::Int)
    n = length(px)
    area = 0.0
    for i in 1:n
        j = i == n ? 1 : i + 1
        area += px[i] * py[j] - px[j] * py[i]
    end
    sgn = area > 0 ? 1.0 : -1.0
    # The outward unit normal of each edge i, from point i to point i + 1.
    nx = zeros(Float64, n); ny = zeros(Float64, n)
    for i in 1:n
        j = i == n ? 1 : i + 1
        dx = px[j] - px[i]; dy = py[j] - py[i]
        len = hypot(dx, dy)
        len > 0 || error("obstacle $idx: the outline has two equal points")
        nx[i] = sgn * dy / len; ny[i] = -sgn * dx / len
    end
    ox = Float64[]; oy = Float64[]
    maxStep = pi / 12.0
    for i in 1:n
        e0 = i == 1 ? n : i - 1
        e1 = i
        c = nx[e0] * nx[e1] + ny[e0] * ny[e1]
        cr = nx[e0] * ny[e1] - ny[e0] * nx[e1]
        # A turn to the outside is a convex corner. The sign of the cross product of the normals tells it.
        phi = atan(abs(cr), c)
        if sgn * cr > 1.0e-12 && phi > maxStep
            m = max(1, ceil(Int, phi / maxStep - 1.0e-9), ceil(Int, T * phi / hStep - 1.0e-9))
            a0 = atan(ny[e0], nx[e0])
            dir = cr >= 0 ? 1.0 : -1.0
            for k in 0:m
                a = a0 + dir * phi * k / m
                push!(ox, px[i] + T * cos(a)); push!(oy, py[i] + T * sin(a))
            end
        else
            # A concave corner or a turn of less than 15 degrees: the two offset edges meet at the mitre point.
            f = T / (1.0 + c)
            push!(ox, px[i] + f * (nx[e0] + nx[e1])); push!(oy, py[i] + f * (ny[e0] + ny[e1]))
        end
    end
    # Remove points that repeat the previous point.
    kx = Float64[]; ky = Float64[]
    for k in eachindex(ox)
        if isempty(kx) || hypot(ox[k] - kx[end], oy[k] - ky[end]) > 1.0e-9 * T
            push!(kx, ox[k]); push!(ky, oy[k])
        end
    end
    while length(kx) > 1 && hypot(kx[1] - kx[end], ky[1] - ky[end]) <= 1.0e-9 * T
        pop!(kx); pop!(ky)
    end
    # Every point of the offset must be at least T from the polygon.
    qx = vcat(px, px[1]); qy = vcat(py, py[1])
    q = zeros(Float64, length(kx), 3)
    q[:, 1] = kx; q[:, 2] = ky
    feet = zeros(Float64, length(kx), 3); dist = zeros(Float64, length(kx))
    closest_point_polygon_kernel(length(kx), q, n, qx, qy, feet, dist)
    minimum(dist) >= T * (1.0 - 1.0e-6) ||
        error("obstacle $idx: the layer thickness $T is too large for the shape of the body. The offset line crosses itself.")
    return kx, ky
end

# Cut the offset outline of a body on a wall at the wall. The sides are 1 bottom, 2 right, 3 top, 4
# left, 5 step floor and 6 step face. The part of the closed outline on the domain side of the wall stays. It starts and ends on the wall
# at the exact wall coordinate. The result is an open chain. The function stops with an error when the
# outline does not cross the wall in 2 points.
function _clip_outline_wall2(px::Vector{Float64}, py::Vector{Float64}, ox::Vector{Float64}, oy::Vector{Float64}, T::Float64,
                             side::Int, Lx::Float64, Ly::Float64, idx::Int, tW::Float64 = 0.0, sL::Float64 = 0.0, sH::Float64 = 0.0,
                             curved::Bool = false)
    n = length(px)
    tol = 1.0e-9 * max(Lx, Ly)
    # The height above the wall, in the domain.
    aW = _wall_axis2(side)
    wc = _wall_coord2(side, Lx, Ly, sL, sH)
    sgn = _wall_low2(side) ? 1.0 : -1.0
    hOf(x, y) = sgn * ((aW == 1 ? x : y) - wc)
    # The cut is at the reduced side, which lies tW inside the box side when the side has layers.
    cutOf(x, y) = hOf(x, y) - tW
    qx = Float64[]; qy = Float64[]; qh = Float64[]
    for i in 1:n
        j = i == n ? 1 : i + 1
        hi = cutOf(px[i], py[i]); hj = cutOf(px[j], py[j])
        hi = abs(hi) <= tol ? 0.0 : hi
        hj = abs(hj) <= tol ? 0.0 : hj
        push!(qx, px[i]); push!(qy, py[i]); push!(qh, hi)
        if (hi < 0.0 && hj > 0.0) || (hi > 0.0 && hj < 0.0)
            t = hi / (hi - hj)
            push!(qx, px[i] + t * (px[j] - px[i])); push!(qy, py[i] + t * (py[j] - py[i])); push!(qh, 0.0)
        end
    end
    m = length(qx)
    keep = [qh[k] >= 0.0 for k in 1:m]
    # The run of kept points: it starts after a dropped point and ends before one.
    starts = [k for k in 1:m if keep[k] && !keep[k == 1 ? m : k - 1]]
    (length(starts) == 1 && count(keep) < m) ||
        error("obstacle $idx: the offset outline of the body does not cross the box side $side in one chain. The body needs one flat edge on the side.")
    k0 = starts[1]
    cx = Float64[]; cy = Float64[]; ch = Float64[]
    k = k0
    while keep[k]
        push!(cx, qx[k]); push!(cy, qy[k]); push!(ch, qh[k])
        k = k == m ? 1 : k + 1
    end
    (ch[1] == 0.0 && ch[end] == 0.0 && length(cx) >= 3) ||
        error("obstacle $idx: the offset outline of the body does not reach the box side $side at both ends.")
    for q in (1, length(cx))
        if tW > 0.0
            # The reduced side has layers. The end is where a straight offset edge meets the reduced side.
            cx[q], cy[q] = aW == 1 ? (wc + sgn * tW, cy[q]) : (cx[q], wc + sgn * tW)
            # The end must lie on a straight offset edge, at the distance T from the body. Else the layers of the side
            # and of the body overlap near a corner of the body, and the reduced domain would leave a gap.
            function distBody(x, y)
                d = Inf
                for k in eachindex(ox)
                    k2 = k == length(ox) ? 1 : k + 1
                    ex = ox[k2] - ox[k]; ey = oy[k2] - oy[k]
                    tt = max(0.0, min(1.0, ((x - ox[k]) * ex + (y - oy[k]) * ey) / (ex * ex + ey * ey)))
                    d = min(d, hypot(x - ox[k] - tt * ex, y - oy[k] - tt * ey))
                end
                return d
            end
            dEnd = distBody(cx[q], cy[q])
            overlapText = "obstacle $idx: the layers of the box side $side and of the body overlap near a corner of the body. The thickness $(round(T, sigdigits = 4)) is too large for the height of the body. Use thinner layers or a bigger body."
            if curved
                # The offset of a curved outline has short chords and mitre points, so the end can be up to
                # 1 percent off the distance T. A half ellipse must be taller than T. The end then moves along
                # the reduced side to the exact distance, or the column of the end would miss the body.
                (abs(dEnd - T) <= 0.01 * T && maximum(hOf(ox[k], oy[k]) for k in eachindex(ox)) > T) || error(overlapText)
                # The direction along the side that leads away from the middle of the footprint.
                uOf = aW == 1 ? oy : ox
                foot = [uOf[k] for k in eachindex(ox) if abs(hOf(ox[k], oy[k])) <= tol]
                uAway = sign((aW == 1 ? cy[q] : cx[q]) - 0.5 * (minimum(foot) + maximum(foot)))
                at(s) = aW == 1 ? (cx[q], cy[q] + uAway * s) : (cx[q] + uAway * s, cy[q])
                lo = -0.5 * T; hi = 0.5 * T
                (distBody(at(lo)...) <= T <= distBody(at(hi)...)) || error(overlapText)
                for _ in 1:80
                    mid = 0.5 * (lo + hi)
                    distBody(at(mid)...) < T ? (lo = mid) : (hi = mid)
                end
                cx[q], cy[q] = at(0.5 * (lo + hi))
            else
                abs(dEnd - T) <= 1.0e-6 * T || error(overlapText)
            end
            continue
        end
        cx[q], cy[q] = _wall_snap2(side, cx[q], cy[q], Lx, Ly, sL, sH)
        # The end lies on the arc around a corner of the body on the wall. A chord of the arc cut it, so the end is
        # moved along the wall to the exact distance T from the corner. The column of the end then has the length T.
        kBest = 0
        dBest = Inf
        for k in eachindex(ox)
            abs(hOf(ox[k], oy[k])) <= tol || continue
            d = hypot(cx[q] - ox[k], cy[q] - oy[k])
            d < dBest && (dBest = d; kBest = k)
        end
        (kBest > 0 && abs(dBest - T) <= 0.1 * T) ||
            error("obstacle $idx: the body meets the box side $side at an acute angle or too far from a corner. Layers need an angle of 90 degrees or more.")
        ex, ey = _wall_snap2(side, ox[kBest] + (cx[q] - ox[kBest]) * T / dBest, oy[kBest] + (cy[q] - oy[kBest]) * T / dBest, Lx, Ly, sL, sH)
        cx[q] = ex; cy[q] = ey
    end
    return cx, cy
end

# Return the wall table of a config. Each wall is a NamedTuple with the
# marker, the record number and the kind (:plane, :sphere, :box or :polygon). It
# also holds the thickness T of its layers and the data of its shape. A plane piece has
# the axis and the coordinate of the plane and the limits lo and hi of the
# piece. A sphere has the center and the radius. A box has the center and
# the half extents. The marker numbers are the box sides 1 to 2 dim, the
# step floor and face, and the obstacles.
function _layer_walls(cfg::Dict, recs, dim::Int)
    L = collect(Float64.(cfg["box_length"]))
    per = cfg["periodic"]
    step = cfg["step"]
    obstacles = cfg["obstacles"]
    floorMk, faceMk = _step_markers(dim)
    obsBase = dim == 2 ? 10 : 100
    walls = NamedTuple[]
    for (ri, rec) in enumerate(recs), m in rec.walls
        T = rec.thickness
        zero = zeros(Float64, dim)
        if 1 <= m <= 2 * dim
            axis, high = _side_axis_high(dim, m)
            per[axis] && error("boundary_layers[$ri]: the wall $m lies on a periodic side")
            lo = zeros(Float64, dim)
            hi = copy(L)
            # With a step, the bottom side starts behind the step and the inlet side starts above it.
            if step !== nothing
                axis == 2 && !high && (lo[1] = step.length)
                axis == 1 && !high && error("boundary_layers[$ri]: layers on the inlet side are not possible with a step")
            end
            lo[axis] = -1.0e300
            hi[axis] = 1.0e300
            push!(walls, (marker = m, rec = ri, kind = :plane, T = T, axis = axis, coord = high ? L[axis] : 0.0,
                          sign = high ? -1.0 : 1.0, lo = lo, hi = hi, center = zero, radius = 0.0, half = zero, px = Float64[], py = Float64[]))
        elseif step !== nothing && (m == floorMk || m == faceMk)
            lo = zeros(Float64, dim)
            hi = copy(L)
            if m == floorMk
                axis = 2
                coord = step.height
                hi[1] = step.length
            else
                axis = 1
                coord = step.length
                hi[2] = step.height
            end
            lo[axis] = -1.0e300
            hi[axis] = 1.0e300
            push!(walls, (marker = m, rec = ri, kind = :plane, T = T, axis = axis, coord = coord, sign = 1.0,
                          lo = lo, hi = hi, center = zero, radius = 0.0, half = zero, px = Float64[], py = Float64[]))
        elseif m >= obsBase && m - obsBase + 1 <= length(obstacles)
            obs = obstacles[m - obsBase + 1]
            if obs["shape"] in _polygon_shapes_2d()
                # A polygon body is a wall made of its edges. The outline is the one of the final mesh.
                px, py = _obstacle_outline2(obs, m - obsBase, cfg["mesh_options"].meshSizeObstacle)
                push!(walls, (marker = m, rec = ri, kind = :polygon, T = T, axis = 0, coord = 0.0, sign = 1.0,
                              lo = zero, hi = zero, center = zero, radius = 0.0, half = zero, px = vcat(px, px[1]), py = vcat(py, py[1])))
                continue
            end
            c = Float64.(obs["center"])
            if obs["shape"] == "cylinder"
                cd = _cylinder_data3(obs, m - obsBase)
                # The two ends of the cylinder have the layer thickness T. An end on a face of the box has none.
                tEnds = [T, T, 0.0]
                for f in _wall_contacts3(obs, Tuple(L), step)
                    _face_low(f) ? (tEnds[1] = 0.0) : (tEnds[2] = 0.0)
                end
                push!(walls, (marker = m, rec = ri, kind = :cylinder, T = T, axis = cd.axis, coord = cd.halfLength, sign = 1.0,
                              lo = tEnds, hi = zero, center = c, radius = cd.radius, half = cd.half, px = Float64[], py = Float64[]))
            elseif obs["shape"] == "ellipsoid"
                push!(walls, (marker = m, rec = ri, kind = :ellipsoid, T = T, axis = 0, coord = 0.0, sign = 1.0,
                              lo = zero, hi = zero, center = c, radius = 0.0, half = Float64.(obs["radii"]), px = Float64[], py = Float64[]))
            elseif obs["shape"] == "circle" || obs["shape"] == "sphere"
                push!(walls, (marker = m, rec = ri, kind = :sphere, T = T, axis = 0, coord = 0.0, sign = 1.0,
                              lo = zero, hi = zero, center = c, radius = Float64(obs["radius"]), half = zero, px = Float64[], py = Float64[]))
            else
                push!(walls, (marker = m, rec = ri, kind = :box, T = T, axis = 0, coord = 0.0, sign = 1.0,
                              lo = zero, hi = zero, center = c, radius = 0.0, half = Float64.(obs["half_extents"]), px = Float64[], py = Float64[]))
            end
        else
            valid = vcat(collect(1:2 * dim), step === nothing ? Int[] : [floorMk, faceMk],
                         [obsBase + i - 1 for i in 1:length(obstacles)])
            error("boundary_layers[$ri]: the wall $m does not exist. The walls of this config are $(join(valid, ", ")).")
        end
    end
    return walls
end

# Return the axis and the side of the box side m. The side is true for the
# high end of the axis. A 2-D box has 1 bottom, 2 right, 3 top and 4 left.
# A 3-D box has the pairs 1 and 2 for x, 3 and 4 for y, 5 and 6 for z.
function _side_axis_high(dim::Int, m::Int)
    if dim == 3
        return (m + 1) >> 1, iseven(m)
    end
    m == 1 && return 2, false
    m == 2 && return 1, true
    m == 3 && return 2, true
    return 1, false
end

# Check a 3-D body that stands on a face with layers. The body needs layers of the same thickness as the face.
# Both walls must be in one record. A face without layers (tFace = 0) needs no check.
function _check_body_on_layered_face3(idx::Int, face::Int, tFace::Float64, tBody::Float64, shape::String)
    tFace > 0 || return nothing
    tBody > 0 ||
        error("obstacle $idx: the face $face has layers, so the $shape on it needs layers of the same thickness. Put both in one record.")
    abs(tBody - tFace) > 1.0e-9 * tFace &&
        error("obstacle $idx: the layers of the body and of the face $face need the same thickness. Put both in one record.")
    return nothing
end

# Make the reduced domain of the layers. Return the box lengths, the
# shift of the origin, the obstacle records, the step and the target
# size on the bodies. The sides with layers move inward. The bodies and
# the step grow by the thickness of their layers.
function _layer_reduced_domain(cfg::Dict, recs, walls, dim::Int)
    L = collect(Float64.(cfg["box_length"]))
    step = cfg["step"]
    obstacles = cfg["obstacles"]
    opts = cfg["mesh_options"]
    lowT = zeros(Float64, dim)
    highT = zeros(Float64, dim)
    floorMk, faceMk = _step_markers(dim)
    tFloor = 0.0
    tFace = 0.0
    tObs = zeros(Float64, length(obstacles))
    obsBase = dim == 2 ? 10 : 100
    for w in walls
        if 1 <= w.marker <= 2 * dim
            axis, high = _side_axis_high(dim, w.marker)
            high ? (highT[axis] = w.T) : (lowT[axis] = w.T)
        elseif w.marker == floorMk
            tFloor = w.T
        elseif w.marker == faceMk
            tFace = w.T
        else
            tObs[w.marker - obsBase + 1] = w.T
        end
    end
    # The layers cannot end at the edge of the step. Layers on one of its two faces, or on both with two
    # records, would leave boundary faces without a marker inside the flow.
    if step !== nothing
        recFloor = 0
        recFace = 0
        for w in walls
            w.marker == floorMk && (recFloor = w.rec)
            w.marker == faceMk && (recFace = w.rec)
        end
        recFloor == recFace ||
            error("boundary_layers: with a step, the walls $floorMk and $faceMk (the step floor and the step face) must be in the same record, or neither has layers. They meet at the edge of the step.")
    end
    boxR = L .- lowT .- highT
    all(boxR .> 1.0e-9 * maximum(L)) ||
        error("boundary_layers: the layers of two opposite sides fill the box. The thickness is $(lowT .+ highT) for a box of $L.")
    stepR = nothing
    if step !== nothing
        sL = step.length + tFace
        sH = step.height + tFloor - lowT[2]
        sH > 0 || error("boundary_layers: the layers of the bottom side are thicker than the step")
        stepR = try
            _resolve_step(Dict("length" => sL, "height" => sH), Tuple(boxR))
        catch e
            e isa ErrorException || rethrow()
            error("boundary_layers: the offset step does not fit the reduced box. " * e.msg)
        end
    end
    # The thickness of the layers of a face that can carry a 3-D body.
    function faceT(f::Int)
        f == 7 && return tFloor
        f == 8 && return tFace
        axis, high = _side_axis_high(3, f)
        return high ? highT[axis] : lowT[axis]
    end
    # The step, and the thickness of the layers of a wall that can carry a 2-D body.
    sL2 = step === nothing ? 0.0 : Float64(step.length)
    sH2 = step === nothing ? 0.0 : Float64(step.height)
    function sideT2(s::Int)
        s == 5 && return tFloor
        s == 6 && return tFace
        axis, high = _side_axis_high(2, s)
        return high ? highT[axis] : lowT[axis]
    end
    obsR = Dict{String,Any}[]
    for (i, obs) in enumerate(obstacles)
        # A body on the floor or on the face of the step must not reach past the edge of the step.
        if dim == 3 && step !== nothing
            for f in _wall_contacts3(obs, Tuple(L), step)
                f >= 7 || continue
                half = _obstacle_half3(obs, i - 1)
                reach = f == 7 ? obs["center"][1] + half[1] - step.length : obs["center"][2] + half[2] - step.height
                reach < 0 || error("obstacle $(i - 1): the body is too close to the edge of the step, or reaches past it. It must stay on one face")
            end
        end
        if dim == 2
            # A body on a wall keeps its place on the wall. The wall may have layers when the body is a rectangle.
            sides = _wall_contacts2(obs, i - 1, opts.meshSizeObstacle, Tuple(L), step)
            if !isempty(sides)
                tW = sideT2(sides[1])
                wname = _wall_name2(sides[1])
                # A body on the floor or on the face of the step must not reach past the edge of the step.
                if sides[1] >= 5
                    d = sides[1] == 5 ? 1 : 2
                    top = obs["shape"] in _polygon_shapes_2d() ? maximum(_obstacle_outline2(obs, i - 1, opts.meshSizeObstacle)[d]) :
                          obs["center"][d] + (obs["shape"] == "circle" ? Float64(obs["radius"]) : Float64(obs["half_extents"][d]))
                    top < (d == 1 ? sL2 : sH2) || error("obstacle $(i - 1): the body is too close to the edge of the step, or reaches past it. It must stay on one face")
                end
                tW > 0 && !(obs["shape"] in ("rectangle", "circle", "polygon", "ellipse")) &&
                    error("obstacle $(i - 1): $wname has layers and a $(obs["shape"]) body stands on it. Only a rectangle, a circle, a polygon or an ellipse can do this yet.")
                tW > 0 && obs["shape"] in ("circle", "polygon", "ellipse") && tObs[i] == 0 &&
                    error("obstacle $(i - 1): $wname has layers, so the $(obs["shape"] == "circle" ? "half disk" : obs["shape"] == "ellipse" ? "half ellipse" : "polygon") on it needs layers of the same thickness. Put both in one record.")
                tW > 0 && tObs[i] > 0 && abs(tObs[i] - tW) > 1.0e-9 * tW &&
                    error("obstacle $(i - 1): the layers of the body and of $wname need the same thickness. Put both in one record.")
                tObs[i] > 0 && !(obs["shape"] in ("circle", "rectangle")) && !(obs["shape"] in _polygon_shapes_2d()) &&
                    error("obstacle $(i - 1): layers on a $(obs["shape"]) body on a wall are not possible yet. Use a circle, a rectangle, a polygon or an ellipse.")
            end
        end
        if obs["shape"] in _polygon_shapes_2d()
            # A polygon body: the reduced body is the offset outline, or the outline when it has no layers.
            px, py = _obstacle_outline2(obs, i - 1, opts.meshSizeObstacle)
            if tObs[i] > 0
                trueX, trueY = px, py
                px, py = _offset_outline2(px, py, tObs[i], opts.meshSizeObstacle, i - 1)
                sidesP = dim == 2 ? _wall_contacts2(obs, i - 1, opts.meshSizeObstacle, Tuple(L), step) : Int[]
                if !isempty(sidesP)
                    (px, py) = _clip_outline_wall2(px, py, trueX, trueY, tObs[i], sidesP[1], L[1], L[2], i - 1, sideT2(sidesP[1]), sL2, sH2, haskey(obs, "_wall_cut"))
                end
            end
            push!(obsR, Dict{String,Any}("shape" => "polygon", "points" => [[px[k] - lowT[1], py[k] - lowT[2]] for k in eachindex(px)]))
            continue
        end
        c = Float64.(obs["center"]) .- lowT
        if obs["shape"] == "cylinder"
            # The reduced cylinder has the radius r + T. It is T longer at each free end.
            cd = _cylinder_data3(obs, i - 1)
            lenR = 2.0 * cd.halfLength + 2.0 * tObs[i]
            faces3 = _wall_contacts3(obs, Tuple(L), step)
            if !isempty(faces3)
                # A cylinder on a face keeps its end on the face. It is T longer at the other end only.
                # When the face has layers, the end stands on the reduced face.
                # The layers of the cylinder need the same thickness as the layers of the face.
                dW = _face_axis(faces3[1])
                low = _face_low(faces3[1])
                tW3 = faceT(faces3[1])
                _check_body_on_layered_face3(i - 1, faces3[1], tW3, tObs[i], "cylinder")
                cT = Float64(obs["center"][dW])
                faceC = _face_coord(faces3[1], L, step)
                loR = low ? faceC + tW3 : cT - cd.halfLength - tObs[i]
                hiR = low ? cT + cd.halfLength + tObs[i] : faceC - tW3
                lenR = hiR - loR
                c[dW] = 0.5 * (loR + hiR) - lowT[dW]
            end
            push!(obsR, Dict{String,Any}("shape" => "cylinder", "center" => c, "radius" => cd.radius + tObs[i],
                                         "length" => lenR, "axis" => get(obs, "axis", "z")))
        elseif obs["shape"] == "ellipsoid"
            # The reduced ellipsoid has the semi-axes r + T. Its distance to the true ellipsoid is T on the axes
            # and a little less between them. The column of a vertex ends at the nearest point of the true ellipsoid.
            rec = Dict{String,Any}("shape" => "ellipsoid", "center" => c, "radii" => Float64.(obs["radii"]) .+ tObs[i])
            # A half ellipsoid on a face with layers: the reduced ellipsoid is a cap, as for a half sphere.
            for f3 in _wall_contacts3(obs, Tuple(L), step)
                tE = faceT(f3)
                _check_body_on_layered_face3(i - 1, f3, tE, tObs[i], "half ellipsoid")
                tE > 0 && (rec["wall_offset"] = tE)
            end
            push!(obsR, rec)
        elseif obs["shape"] == "circle" || obs["shape"] == "sphere"
            rec = Dict{String,Any}("shape" => obs["shape"], "center" => c, "radius" => Float64(obs["radius"]) + tObs[i])
            sidesC = dim == 2 ? _wall_contacts2(obs, i - 1, opts.meshSizeObstacle, Tuple(L), step) : Int[]
            if dim == 3 && obs["shape"] == "sphere"
                # A half sphere on a face with layers: the reduced sphere is a cap. Its center is outside the reduced face.
                for f3 in _wall_contacts3(obs, Tuple(L), step)
                    tS = faceT(f3)
                    _check_body_on_layered_face3(i - 1, f3, tS, tObs[i], "half sphere")
                    tS > 0 && (rec["wall_offset"] = tS)
                end
            end
            if !isempty(sidesC)
                # A half disk on a side with layers: the reduced circle has its center outside the reduced side.
                tC = sideT2(sidesC[1])
                tC > 0 && (rec["wall_offset"] = tC)
            end
            push!(obsR, rec)
        else
            he = Float64.(obs["half_extents"]) .+ tObs[i]
            sides = dim == 2 ? _wall_contacts2(obs, i - 1, opts.meshSizeObstacle, Tuple(L), step) : Int[]
            if !isempty(sides)
                # A body on a wall grows along the wall and away from it. The end on the wall stays on the reduced wall.
                dW = _wall_axis2(sides[1])
                cT = Float64.(obs["center"])
                lo = cT[dW] - Float64(obs["half_extents"][dW])
                hi = cT[dW] + Float64(obs["half_extents"][dW])
                wc = _wall_coord2(sides[1], L[1], L[2], sL2, sH2)
                tW2 = sideT2(sides[1])
                _wall_low2(sides[1]) ? (lo = wc + tW2; hi += tObs[i]) : (hi = wc - tW2; lo -= tObs[i])
                c[dW] = 0.5 * (lo + hi) - lowT[dW]
                he[dW] = 0.5 * (hi - lo)
            end
            if dim == 3
                faces3 = _wall_contacts3(obs, Tuple(L), step)
                if !isempty(faces3)
                    # A box on a face keeps its place on the face. It grows along the face and away from it.
                    # When the face has layers, the box stands on the reduced face.
                    dW = _face_axis(faces3[1])
                    low = _face_low(faces3[1])
                    tW3 = faceT(faces3[1])
                    _check_body_on_layered_face3(i - 1, faces3[1], tW3, tObs[i], "box")
                    cT = Float64.(obs["center"])
                    lo = cT[dW] - Float64(obs["half_extents"][dW])
                    hi = cT[dW] + Float64(obs["half_extents"][dW])
                    faceC = _face_coord(faces3[1], L, step)
                    low ? (lo = faceC + tW3; hi += tObs[i]) : (hi = faceC - tW3; lo -= tObs[i])
                    c[dW] = 0.5 * (lo + hi) - lowT[dW]
                    he[dW] = 0.5 * (hi - lo)
                end
            end
            push!(obsR, Dict{String,Any}("shape" => obs["shape"], "center" => c, "half_extents" => he))
        end
    end
    # One size on all bodies: the smallest top size of the records that have bodies or the step.
    hBody = opts.meshSizeObstacle
    for w in walls
        if w.marker > 2 * dim && recs[w.rec].topSize !== nothing
            hBody = min(hBody, recs[w.rec].topSize)
        end
    end
    return (box = Tuple(boxR), shift = lowT, obstacles = obsR, step = stepR, hBody = hBody)
end

# Find how far a vertex of the rim of a round body on a face can lie inside the circle of the layer tops.
# The body is a sphere with the center on the true face. The rim vertices that lie exactly on the circle
# have one coordinate in common. That is the axis normal to the face. The sag is found from the largest
# angle between two of them about this axis. Return at least 10 percent of the thickness.
function _round_rim_band(pts::Matrix{Float64}, ptMk, dist::Vector{Float64}, center, outerR::Float64, T::Float64)
    band = 0.1 * T
    ids = Int[i for i in 1:size(pts, 1) if 1 <= ptMk[i] <= 8 && abs(dist[i] - T) < 1.0e-6 * T]
    length(ids) >= 3 || return band
    axis = 0
    for a in 1:3
        vals = pts[ids, a]
        maximum(vals) - minimum(vals) < 1.0e-9 * max(1.0, outerR) && (axis = a)
    end
    axis == 0 && return band
    a1 = axis == 1 ? 2 : 1
    a2 = axis == 3 ? 2 : 3
    angs = sort(Float64[atan(pts[i, a2] - center[a2], pts[i, a1] - center[a1]) for i in ids])
    gap = angs[1] + 2.0 * pi - angs[end]
    for k in 2:length(angs)
        gap = max(gap, angs[k] - angs[k - 1])
    end
    rho = sqrt(max(outerR^2 - (pts[ids[1], axis] - center[axis])^2, 0.0))
    return max(band, 1.05 * rho * (1.0 - cos(0.5 * gap)))
end

# Find how far a vertex of the rim of a half ellipsoid on a face can lie inside the rim of the layer tops.
# The method is that of _round_rim_band, in the frame where the reduced ellipsoid is a unit sphere. The
# result is a length along the smallest semi-axis. Return at least 10 percent of the thickness.
function _ellipsoid_rim_band(pts::Matrix{Float64}, ptMk, w)
    band = 0.1 * w.T
    r = w.half .+ w.T
    norm2(i) = sum(((pts[i, a] - w.center[a]) / r[a])^2 for a in 1:3)
    ids = Int[i for i in 1:size(pts, 1) if 1 <= ptMk[i] <= 8 && abs(sqrt(norm2(i)) - 1.0) < 1.0e-9]
    length(ids) >= 3 || return band
    axis = 0
    for a in 1:3
        vals = pts[ids, a]
        maximum(vals) - minimum(vals) < 1.0e-9 * max(1.0, maximum(r)) && (axis = a)
    end
    axis == 0 && return band
    a1 = axis == 1 ? 2 : 1
    a2 = axis == 3 ? 2 : 3
    angs = sort(Float64[atan((pts[i, a2] - w.center[a2]) / r[a2], (pts[i, a1] - w.center[a1]) / r[a1]) for i in ids])
    gap = angs[1] + 2.0 * pi - angs[end]
    for k in 2:length(angs)
        gap = max(gap, angs[k] - angs[k - 1])
    end
    rho = sqrt(max(1.0 - ((pts[ids[1], axis] - w.center[axis]) / r[axis])^2, 0.0))
    return max(band, 1.05 * rho * (1.0 - cos(0.5 * gap)) * minimum(r))
end

# Find how far a vertex of the rim of a cylinder on a face can lie inside the circle of the layer tops.
# The mesher splits a long segment of the rim and puts the new vertex on the chord. The distance is the sag of
# the longest segment. The segments are found from the vertices on the face that lie exactly on the circle.
# Return at least 10 percent of the thickness.
function _cylinder_rim_band(pts::Matrix{Float64}, ptMk, dist::Vector{Float64}, w)
    band = 0.1 * w.T
    a1 = w.axis == 1 ? 2 : 1
    a2 = w.axis == 3 ? 2 : 3
    angs = Float64[]
    for i in 1:size(pts, 1)
        (1 <= ptMk[i] <= 8 && abs(dist[i] - w.T) < 1.0e-6 * w.T) || continue
        push!(angs, atan(pts[i, a2] - w.center[a2], pts[i, a1] - w.center[a1]))
    end
    length(angs) >= 3 || return band
    sort!(angs)
    gap = angs[1] + 2.0 * pi - angs[end]
    for k in 2:length(angs)
        gap = max(gap, angs[k] - angs[k - 1])
    end
    return max(band, 1.05 * (w.radius + w.T) * (1.0 - cos(0.5 * gap)))
end

# Test the vertices of the reduced boundary against the walls. Return the
# mask of the walls that have a layer top through each vertex. Return also
# the foot of the column of each vertex. A Bool for each vertex tells if
# it is a top vertex. A vertex is on the top of a wall when its distance
# to the wall is the thickness T. A vertex is on the top of a plane piece
# when it is T above the plane. It may lie beyond the end of the piece by
# at most T. This gives the mitre corners and the fans. The distance of a box
# is the largest coordinate difference to the foot. The distance of a
# sphere is the Euclidean distance. A
# vertex on the tops of two or three plane pieces is a mitre vertex.
# Its foot is the point where the planes meet. The argument ptMk is the
# marker array of the vertices, or nothing. With it, a sphere has the
# top vertices that carry its marker. The 3-D mesher needs this rule.
function _layer_feet(pts::Matrix{Float64}, walls, dim::Int, tol::Float64, ptMk = nothing)
    n = size(pts, 1)
    nW = length(walls)
    mask = falses(n, nW)
    feetW = [zeros(Float64, n, 3) for _ in 1:nW]
    dist = zeros(Float64, n)
    for (j, w) in enumerate(walls)
        if w.kind == :plane
            closest_point_plane_kernel(n, dim, pts, w.axis, w.coord, w.lo, w.hi, feetW[j], dist)
        elseif w.kind == :sphere
            closest_point_sphere_kernel(n, dim, pts, w.center, w.radius, feetW[j], dist)
        elseif w.kind == :polygon
            closest_point_polygon_kernel(n, pts, length(w.px) - 1, w.px, w.py, feetW[j], dist)
        elseif w.kind == :cylinder
            closest_point_cylinder_kernel(n, pts, w.center, w.axis, w.radius, w.coord, w.lo[1], w.lo[2], w.T, tol, feetW[j], dist)
        elseif w.kind == :ellipsoid
            closest_point_ellipsoid_kernel(n, pts, w.center, w.half, feetW[j], dist)
        else
            closest_point_box_kernel(n, dim, pts, w.center, w.half, feetW[j], dist)
        end
        rimBand = -1.0
        for i in 1:n
            if w.kind == :polygon
                # The reduced body is the offset outline. Its vertices have the marker of the body.
                ptMk === nothing && error("internal error: a polygon wall needs the markers of the vertices")
                # A body on a wall also has the end of its offset outline on the box side. That vertex has the marker of the side.
                mask[i, j] = ptMk[i] == w.marker || (dim == 2 && 1 <= ptMk[i] <= 6 && abs(dist[i] - w.T) < tol)
            elseif w.kind == :sphere && ptMk !== nothing
                # The 3-D mesher puts some vertices on the flat facets of the sphere. They lie inside it.
                # A half sphere on a face also has its rim on the box face. A rim vertex has the marker of the face.
                # A vertex that splits a segment of the rim lies inside the circle by the sag of the segment.
                if rimBand < 0.0
                    rimBand = dim == 3 ? _round_rim_band(pts, ptMk, dist, w.center, w.radius + w.T, w.T) : 0.1 * w.T
                end
                mask[i, j] = ptMk[i] == w.marker || (1 <= ptMk[i] <= 8 && dist[i] > w.T - rimBand && dist[i] < 1.1 * w.T)
            elseif w.kind == :ellipsoid
                # The top vertices lie on the reduced ellipsoid. A half ellipsoid on a face also has its rim on the face.
                # A rim vertex has the marker of the face. A vertex that splits a segment of the rim lies inside
                # the reduced ellipsoid by the sag of the segment. The band is at least 10 percent of T.
                ptMk === nothing && error("internal error: an ellipsoid wall needs the markers of the vertices")
                if rimBand < 0.0
                    rimBand = _ellipsoid_rim_band(pts, ptMk, w)
                end
                sq = 0.0
                for a in 1:3
                    sq += ((pts[i, a] - w.center[a]) / (w.half[a] + w.T))^2
                end
                offR = (sqrt(sq) - 1.0) * (minimum(w.half) + w.T)
                mask[i, j] = ptMk[i] == w.marker || (1 <= ptMk[i] <= 8 && offR < 0.1 * w.T && offR > -rimBand)
            elseif w.kind == :cylinder
                # The 3-D mesher puts some vertices on the flat facets of the cylinder. A cylinder on a face
                # has its rim on the box face. A rim vertex has the marker of the face.
                ptMk === nothing && error("internal error: a cylinder wall needs the markers of the vertices")
                # A vertex that splits a segment of the rim lies inside the circle by the sag of the segment.
                # The sag comes from the largest angle between two vertices that lie exactly on the circle.
                if rimBand < 0.0
                    rimBand = _cylinder_rim_band(pts, ptMk, dist, w)
                end
                mask[i, j] = ptMk[i] == w.marker || (1 <= ptMk[i] <= 8 && dist[i] > w.T - rimBand && dist[i] < 1.1 * w.T)
            elseif w.kind == :sphere
                mask[i, j] = abs(dist[i] - w.T) < tol
            elseif w.kind == :plane
                # The vertex is on the top when it is T above the plane. It may lie beyond the
                # end of the piece by at most T. That part is the fan of a corner.
                over = 0.0
                for a in 1:dim
                    a == w.axis || (over = max(over, abs(pts[i, a] - feetW[j][i, a])))
                end
                mask[i, j] = abs(abs(pts[i, w.axis] - w.coord) - w.T) < tol && over < w.T + tol
            else
                dMax = 0.0
                for a in 1:dim
                    dMax = max(dMax, abs(pts[i, a] - feetW[j][i, a]))
                end
                mask[i, j] = abs(dMax - w.T) < tol
            end
        end
    end
    feet = zeros(Float64, n, 3)
    isTop = falses(n)
    for i in 1:n
        js = findall(@view mask[i, :])
        isempty(js) && continue
        isTop[i] = true
        if length(js) == 1
            feet[i, :] = feetW[js[1]][i, :]
        else
            # A plane and a box meet at the foot of a rectangle on a plane. The foot is the corner.
            # In 3-D a box or a cylinder on a plane has the same rule. The foot is the nearest point of the body with the coordinate of the plane.
            jBox = 0
            jCirc = 0
            jPoly = 0
            jSph = 0
            for j in js
                walls[j].kind == :plane || (walls[j].kind == :box && jBox == 0 && (jBox = j) > 0) ||
                    (dim == 3 && walls[j].kind == :cylinder && jBox == 0 && (jBox = j) > 0) ||
                    (dim == 2 && walls[j].kind == :sphere && jCirc == 0 && (jCirc = j) > 0) ||
                    (dim == 3 && (walls[j].kind == :sphere || walls[j].kind == :ellipsoid) && jSph == 0 && (jSph = j) > 0) ||
                    (dim == 2 && walls[j].kind == :polygon && jPoly == 0 && (jPoly = j) > 0) ||
                    error("boundary_layers: the layer tops of the walls $(walls[js[1]].marker) and $(walls[j].marker) meet at a vertex, and one of them is not a plane. Change the thickness or move the body.")
                walls[j].rec == walls[js[1]].rec ||
                    error("boundary_layers: the walls $(walls[js[1]].marker) and $(walls[j].marker) meet and need one record, with the same thickness")
            end
            feet[i, 1:3] = jBox == 0 ? pts[i, 1:3] : feetW[jBox][i, 1:3]
            for j in js
                j == jBox || j == jCirc || j == jPoly || j == jSph || (feet[i, walls[j].axis] = walls[j].coord)
            end
            if jSph > 0 && walls[jSph].kind == :ellipsoid
                # A half ellipsoid on a plane in 3-D: the foot is the point of the ellipse where the ellipsoid meets
                # the plane. It is the point nearest to the vertex, as for the other columns of the ellipsoid.
                we = walls[jSph]
                jPl = first(j for j in js if j != jSph)
                walls[jPl].kind == :plane || error("boundary_layers: the layer tops of an ellipsoid and of a wall that is not a plane meet at a vertex. Change the thickness or move the body.")
                aN = walls[jPl].axis
                abs(walls[jPl].coord - we.center[aN]) < 1.0e-9 * maximum(we.half) || error("boundary_layers: the layer tops of an ellipsoid and of a plane meet at a vertex, and the center of the ellipsoid is not on the plane.")
                q = reshape(Float64[pts[i, 1], pts[i, 2], pts[i, 3]], 1, 3)
                q[1, aN] = we.center[aN]
                f = zeros(Float64, 1, 3); d = zeros(Float64, 1)
                closest_point_ellipsoid_kernel(1, q, we.center, we.half, f, d)
                if d[1] == 0.0
                    # The vertex is inside the true ellipse in the plane. The foot is on the ray from the axis.
                    sq = sqrt(sum(((q[1, a] - we.center[a]) / we.half[a])^2 for a in 1:3))
                    sq > 0 || error("boundary_layers: a vertex on the axis of an ellipsoid has the layer tops of the ellipsoid and of a plane.")
                    for a in 1:3
                        f[1, a] = we.center[a] + (q[1, a] - we.center[a]) / sq
                    end
                end
                for a in 1:3
                    feet[i, a] = a == aN ? walls[jPl].coord : f[1, a]
                end
            elseif jSph > 0
                # A half sphere on a plane in 3-D: the foot is the point of the circle where the sphere meets the plane.
                # It lies in the plane, on the line from the axis of the sphere through the vertex.
                ws = walls[jSph]
                jPl = first(j for j in js if j != jSph)
                walls[jPl].kind == :plane || error("boundary_layers: the layer tops of a sphere and of a wall that is not a plane meet at a vertex. Change the thickness or move the body.")
                aN = walls[jPl].axis
                hGap = walls[jPl].coord - ws.center[aN]
                abs(hGap) < ws.radius || error("boundary_layers: the layer tops of a sphere and of a plane meet at a vertex, and the sphere does not reach the plane.")
                lat = 0.0
                for a in 1:3
                    a == aN || (lat += (pts[i, a] - ws.center[a])^2)
                end
                lat = sqrt(lat)
                lat > 0 || error("boundary_layers: a vertex on the axis of a sphere has the layer tops of the sphere and of a plane.")
                sc = sqrt(ws.radius^2 - hGap^2) / lat
                for a in 1:3
                    feet[i, a] = a == aN ? walls[jPl].coord : ws.center[a] + (pts[i, a] - ws.center[a]) * sc
                end
            end
            if jPoly > 0
                # A polygon on a plane: the foot is the corner of the polygon on the plane that is nearest to the vertex.
                wp = walls[jPoly]
                jPl = first(j for j in js if j != jPoly)
                walls[jPl].kind == :plane || error("boundary_layers: the layer tops of a polygon and of a wall that is not a plane meet at a vertex. Change the thickness or move the body.")
                aN = walls[jPl].axis
                best = 0
                dBest = Inf
                for k in 1:length(wp.px) - 1
                    pn = aN == 1 ? wp.px[k] : wp.py[k]
                    abs(pn - walls[jPl].coord) <= tol || continue
                    d = hypot(wp.px[k] - pts[i, 1], wp.py[k] - pts[i, 2])
                    d < dBest && (dBest = d; best = k)
                end
                best > 0 || error("boundary_layers: the layer tops of a polygon and of a plane meet at a vertex, and the polygon has no corner on the plane.")
                feet[i, 1] = wp.px[best]; feet[i, 2] = wp.py[best]; feet[i, 3] = 0.0
            end
            if jCirc > 0
                # A half disk on a plane: the foot is the point where the circle meets the plane.
                wc = walls[jCirc]
                jPl = first(j for j in js if j != jCirc)
                walls[jPl].kind == :plane || error("boundary_layers: the layer tops of a circle and of a wall that is not a plane meet at a vertex. Change the thickness or move the body.")
                aN = walls[jPl].axis
                aT = 3 - aN
                hGap = walls[jPl].coord - wc.center[aN]
                abs(hGap) < wc.radius || error("boundary_layers: the layer tops of a circle and of a plane meet at a vertex, and the circle does not reach the plane.")
                feet[i, aN] = walls[jPl].coord
                feet[i, aT] = wc.center[aT] + (pts[i, aT] >= wc.center[aT] ? 1.0 : -1.0) * sqrt(wc.radius^2 - hGap^2)
                feet[i, 3] = 0.0
            end
        end
    end
    return mask, feet, isTop
end

# Number the vertices of the columns. The top vertices keep their numbers
# in the reduced mesh. The feet get new numbers, one for each point. The
# inner points of the columns get new numbers after that. Return the
# array of the new points. Return also the matrix colIds, with one row for
# each column. Entry k + 1 of a row is the vertex number of the point k.
# Return last the number of reduced vertices.
function _layer_number_columns(ptsR::Matrix{Float64}, topV::Vector{Int}, feet::Matrix{Float64},
                               recOf::Vector{Int}, recs, dim::Int, scale::Float64)
    nR = size(ptsR, 1)
    nCols = length(topV)
    nMax = maximum(r.nLayers for r in recs)
    colIds = zeros(Int, nCols, nMax + 1)
    # The feet. Columns that end in the same point share one vertex.
    footIndex = Dict{NTuple{3,Int},Int}()
    footPts = Vector{NTuple{3,Float64}}()
    q = 1.0e-9 * scale
    for j in 1:nCols
        key = (round(Int, feet[j, 1] / q), round(Int, feet[j, 2] / q), round(Int, feet[j, 3] / q))
        id = get!(footIndex, key) do
            push!(footPts, (feet[j, 1], feet[j, 2], feet[j, 3]))
            nR + length(footPts)
        end
        colIds[j, 1] = id
    end
    nFoot = length(footPts)
    # The inner points, one block for each record.
    idBase = nR + nFoot
    blocks = Tuple{Int,Vector{Int},Int}[]
    nInnerTotal = 0
    for (ri, rec) in enumerate(recs)
        cols = findall(==(ri), recOf)
        isempty(cols) && continue
        push!(blocks, (ri, cols, idBase + nInnerTotal))
        nInnerTotal += length(cols) * (rec.nLayers - 1)
    end
    ptsAll = zeros(Float64, nR + nFoot + nInnerTotal, 3)
    ptsAll[1:nR, :] = ptsR
    for (k, p) in enumerate(footPts)
        ptsAll[nR + k, 1] = p[1]; ptsAll[nR + k, 2] = p[2]; ptsAll[nR + k, 3] = p[3]
    end
    for (ri, cols, base) in blocks
        rec = recs[ri]
        N = rec.nLayers
        tops = zeros(Float64, length(cols), 3)
        fts = zeros(Float64, length(cols), 3)
        for (c, j) in enumerate(cols)
            tops[c, :] = ptsR[topV[j], 1:3]
            fts[c, :] = feet[j, :]
        end
        frac = _layer_fractions(rec.firstHeight, rec.growth, N)
        layer_column_points_kernel(length(cols), N, dim, tops, fts, frac, base, ptsAll)
        for (c, j) in enumerate(cols)
            for k in 1:N - 1
                colIds[j, k + 1] = base + (c - 1) * (N - 1) + k
            end
            colIds[j, N + 1] = topV[j]
        end
    end
    return ptsAll, colIds
end

# A polygon body on a side with layers. A column next to the side must not jump past a corner of
# the body, or the layer cells would cut the corner off. This happens when the first edges above the
# side are shorter than the layers are thick. Walk from each end of the body along its columns.
# Move a foot back to the first corner that it jumped past. topFeet changes in place.
#
# topFeet: the foot of each column. topMask: the walls of each column. walls: the wall table.
# nbr: for each column, the columns that share an edge of the reduced boundary with it.
function _snap_feet_to_corners2!(topFeet::Matrix{Float64}, topMask, walls, nbr::Vector{Vector{Int}})
    for (j, w) in enumerate(walls)
        w.kind == :polygon || continue
        n = length(w.px) - 1
        # The position of a point along the closed outline, from 0 to n. Vertex i has the position i - 1.
        function position(x, y)
            best = 0.0; dBest = Inf
            for i in 1:n
                ex = w.px[i + 1] - w.px[i]; ey = w.py[i + 1] - w.py[i]
                t = max(0.0, min(1.0, ((x - w.px[i]) * ex + (y - w.py[i]) * ey) / (ex * ex + ey * ey)))
                d = hypot(x - w.px[i] - t * ex, y - w.py[i] - t * ey)
                d < dBest && (dBest = d; best = i - 1 + t)
            end
            return best
        end
        for e0 in axes(topFeet, 1)
            topMask[e0, j] || continue
            plane = findfirst(k -> walls[k].kind == :plane && topMask[e0, k], eachindex(walls))
            plane === nothing && continue
            aN = walls[plane].axis
            onSide(i) = abs((aN == 1 ? w.px[i] : w.py[i]) - walls[plane].coord) <= 1.0e-9 * maximum(abs, w.px)
            s0 = position(topFeet[e0, 1], topFeet[e0, 2])
            i0 = mod(round(Int, s0), n) + 1
            abs(s0 - round(s0)) < 1.0e-6 && onSide(i0) || continue
            # The direction along the outline that leaves the side.
            dir = onSide(mod1(i0 + 1, n)) ? -1 : 1
            reached = 0.0
            prev = 0
            c = e0
            while true
                next = [k for k in nbr[c] if k != prev && topMask[k, j]]
                isempty(next) && break
                prev = c
                c = next[1]
                any(k -> walls[k].kind == :plane && topMask[c, k], eachindex(walls)) && break
                r = mod(dir * (position(topFeet[c, 1], topFeet[c, 2]) - (i0 - 1)), Float64(n))
                r > n - 1.0e-6 && (r = 0.0)
                corner = floor(Int, reached + 1.0e-6) + 1
                if r > corner + 1.0e-6
                    i = mod1(i0 + dir * corner, n)
                    topFeet[c, 1] = w.px[i]; topFeet[c, 2] = w.py[i]
                    reached = Float64(corner)
                elseif r > 1.0e-6
                    break
                end
            end
        end
    end
    return nothing
end

# Build one triangle mesh of a box with boundary layers. The mesher makes
# the reduced domain. The layers fill the space between its boundary and
# the walls. See the comment at the top of the section on boundary layers.
function _build_triangle_layers(logBuf::IOBuffer, cfg::Dict)
    Lx, Ly = cfg["box_length"]
    per = cfg["periodic"]
    obstacles = cfg["obstacles"]
    opts = cfg["mesh_options"]
    step = cfg["step"]
    recs = cfg["boundary_layers"]
    walls = _layer_walls(cfg, recs, 2)
    red = _layer_reduced_domain(cfg, recs, walls, 2)
    hObs = (isempty(obstacles) && step === nothing) ? opts.meshSize : red.hBody
    touch = try
        _validate_obstacles2(logBuf, red.obstacles, red.box, hObs, red.step, per)
    catch e
        e isa ErrorException || rethrow()
        error("boundary_layers: the reduced domain is not valid. " * e.msg)
    end
    nObs = length(obstacles)
    obsKind = zeros(Int, nObs)
    obsCx = zeros(Float64, nObs); obsCy = zeros(Float64, nObs)
    obsHx = zeros(Float64, nObs); obsHy = zeros(Float64, nObs)
    polyStart = ones(Int, nObs + 1)
    polyX = Float64[]; polyY = Float64[]
    for (i, obs) in enumerate(red.obstacles)
        if obs["shape"] == "polygon"
            px, py = _obstacle_outline2(obs, i - 1, hObs)
            sx, sy = _presplit_polygon2(px, py, hObs)
            obsKind[i] = 3
            obsCx[i], obsCy[i] = _polygon_interior_point2(px, py)
            append!(polyX, sx); append!(polyY, sy)
            polyStart[i + 1] = length(polyX) + 1
            continue
        end
        obsCx[i], obsCy[i] = obs["center"]
        polyStart[i + 1] = length(polyX) + 1
        if obs["shape"] == "circle"
            obsKind[i] = 1
            obsHx[i] = obs["radius"]; obsHy[i] = obs["radius"]
        else
            obsKind[i] = 2
            obsHx[i], obsHy[i] = obs["half_extents"]
        end
    end
    _log(logBuf, "  boundary layers: reduced box $(round.(collect(red.box), sigdigits = 8)), shift $(round.(red.shift, sigdigits = 8))")
    ptsR2, cellsR, edgesR, c2eR, ptMkR, edgeMkR, infoR = _triangulate_domain2(logBuf,
        red.box[1], red.box[2], per[1], per[2], obsKind, obsCx, obsCy, obsHx, obsHy,
        opts.meshSize, hObs, opts.grading, opts.minAngle,
        opts.smoothingSweeps, opts.maxVertices,
        red.step === nothing ? 0.0 : red.step.length, red.step === nothing ? 0.0 : red.step.height,
        polyStart, polyX, polyY, touch, _size_boxes(cfg, red.shift))
    nR = size(ptsR2, 1)
    ptsR = zeros(Float64, nR, 3)
    ptsR[:, 1] = ptsR2[:, 1] .+ red.shift[1]
    ptsR[:, 2] = ptsR2[:, 2] .+ red.shift[2]
    _log(logBuf, "  triangle: reduced mesh has $(nR) vertices, $(size(cellsR, 1)) cells")

    # The boundary of the reduced mesh.
    isBndR = _boundary_edge_flags(c2eR, size(edgesR, 1))
    bndEdges = findall(==(1), isBndR)
    bV = sort(unique(vec(edgesR[bndEdges, :])))
    scale = max(Lx, Ly)
    tol = 1.0e-9 * scale
    # A polygon wall finds its tops by the marker of the vertices.
    mask, feet, isTop = _layer_feet(ptsR[bV, :], walls, 2, tol, any(w -> w.kind == :polygon, walls) ? ptMkR[bV] : nothing)
    topV = bV[isTop]
    topMask = mask[isTop, :]
    topFeet = feet[isTop, :]
    for (j, w) in enumerate(walls)
        any(@view topMask[:, j]) ||
            error("boundary_layers: the wall $(w.marker) has no layer top in the reduced mesh. Check the thickness against the size of the box and of the bodies.")
    end
    recOf = [walls[findfirst(@view topMask[j, :])].rec for j in 1:length(topV)]
    topIndex = zeros(Int, nR)
    for (j, v) in enumerate(topV)
        topIndex[v] = j
    end
    if any(w -> w.kind == :polygon, walls)
        nbr = [Int[] for _ in eachindex(topV)]
        for e in bndEdges
            ju, jw = topIndex[edgesR[e, 1]], topIndex[edgesR[e, 2]]
            (ju > 0 && jw > 0) || continue
            push!(nbr[ju], jw); push!(nbr[jw], ju)
        end
        _snap_feet_to_corners2!(topFeet, topMask, walls, nbr)
    end
    ptsAll, colIds = _layer_number_columns(ptsR, topV, topFeet, recOf, recs, 2, scale)

    # The columns: longest column against the thickness, and the corner columns.
    colLen = zeros(Float64, length(topV))
    for j in 1:length(topV)
        colLen[j] = hypot(ptsR[topV[j], 1] - topFeet[j, 1], ptsR[topV[j], 2] - topFeet[j, 2])
    end
    maxColRatio = maximum(colLen[j] / recs[recOf[j]].thickness for j in 1:length(topV))

    # The quadrilaterals of the layers, grouped by record.
    topEdgeRec = Int[]
    topEdgeCols = Matrix{Int}(undef, 0, 2)
    rows = Vector{NTuple{2,Int}}()
    for e in bndEdges
        u, w = edgesR[e, 1], edgesR[e, 2]
        (topIndex[u] > 0 && topIndex[w] > 0) || continue
        ju, jw = topIndex[u], topIndex[w]
        shared = findfirst(@view(topMask[ju, :]) .& @view(topMask[jw, :]))
        shared === nothing && continue
        push!(rows, (ju, jw))
        push!(topEdgeRec, walls[shared].rec)
    end
    topEdgeCols = zeros(Int, length(rows), 2)
    for (r, p) in enumerate(rows)
        topEdgeCols[r, 1] = p[1]; topEdgeCols[r, 2] = p[2]
    end
    trisAll = Matrix{Int}(undef, 0, 3)
    layerAll = Int[]
    for (ri, rec) in enumerate(recs)
        sel = findall(==(ri), topEdgeRec)
        isempty(sel) && continue
        N = rec.nLayers
        ec = topEdgeCols[sel, :]
        tris = zeros(Int, 2 * length(sel) * N, 3)
        triLayer = zeros(Int, 2 * length(sel) * N)
        layer_split_quads_2d_kernel(length(sel), N, ec, colIds, topV, tris, triLayer)
        # A triangle with a repeated vertex has no area. It comes from a quadrilateral with 2 equal feet.
        keep = [tris[t, 1] != tris[t, 2] && tris[t, 2] != tris[t, 3] && tris[t, 1] != tris[t, 3] for t in 1:size(tris, 1)]
        trisAll = vcat(trisAll, tris[keep, :])
        append!(layerAll, triLayer[keep])
    end
    nLayerCells = size(trisAll, 1)
    meas = zeros(Float64, nLayerCells)
    signed_measure_2d_kernel(trisAll, ptsAll, nLayerCells, meas)
    _check_layer_cells(meas, trisAll, ptsAll, 2)
    fix_orientation_kernel(meas, nLayerCells, 3, trisAll)
    cells = vcat(cellsR, trisAll)
    cellLayer = vcat(zeros(Int32, size(cellsR, 1)), Int32.(layerAll))
    nCells = size(cells, 1)
    nPts = size(ptsAll, 1)
    pts2 = ptsAll[:, 1:2]
    _log(logBuf, "  boundary layers: $(length(topV)) columns, $(nLayerCells) layer cells, longest column $(round(maxColRatio, sigdigits = 5)) times the thickness")
    for (ri, rec) in enumerate(recs)
        _log(logBuf, "  boundary layers record $ri: walls $(rec.walls), first height $(rec.firstHeight), growth $(round(rec.growth, sigdigits = 8)), " *
             "$(rec.nLayers) layers, thickness $(round(rec.thickness, sigdigits = 8))")
        if rec.growth != rec.growthGiven
            _log(logBuf, "    the growth changed from $(rec.growthGiven) to fill the thickness with $(rec.nLayers) layers")
        end
    end

    # Edges, areas and markers of the final mesh. The markers use the true box, bodies and step.
    edges, c2e = _build_edge_registry(cells, 2)
    nEdges = size(edges, 1)
    isBnd = _boundary_edge_flags(c2e, nEdges)
    nObsT = length(obstacles)
    kindT = zeros(Int, nObsT); cxT = zeros(nObsT); cyT = zeros(nObsT); hxT = zeros(nObsT); hyT = zeros(nObsT)
    obstacleMeta = NamedTuple[]
    polyStartT = ones(Int, nObsT + 1)
    polyXT = Float64[]; polyYT = Float64[]
    for (i, obs) in enumerate(obstacles)
        if obs["shape"] in _polygon_shapes_2d()
            # The markers use the true outline of the polygon body.
            px, py = _obstacle_outline2(obs, i - 1, opts.meshSizeObstacle)
            kindT[i] = 3
            cxT[i], cyT[i] = _polygon_interior_point2(px, py)
            append!(polyXT, px); append!(polyXT, px[1]); append!(polyYT, py); append!(polyYT, py[1])
        else
            c = Float64.(obs["center"])
            cxT[i], cyT[i] = c
            if obs["shape"] == "circle"
                kindT[i] = 1; hxT[i] = Float64(obs["radius"]); hyT[i] = hxT[i]
            else
                kindT[i] = 2; hxT[i], hyT[i] = Float64.(obs["half_extents"])
            end
        end
        polyStartT[i + 1] = length(polyXT) + 1
        push!(obstacleMeta, _obstacle_record2(obs, 10 + (i - 1), opts.meshSizeObstacle, i - 1, touch[i]))
    end
    stepL = step === nothing ? 0.0 : step.length
    stepH = step === nothing ? 0.0 : step.height
    ptMk = zeros(Int32, nPts)
    point_markers_2d_domain_kernel(pts2, nPts, Lx, Ly, tol, kindT, cxT, cyT, hxT, hyT, polyStartT, polyXT, polyYT, nObsT, stepL, stepH, ptMk)
    edgeMk = zeros(Int32, nEdges)
    edge_markers_2d_domain_kernel(pts2, edges, isBnd, nEdges, Lx, Ly, tol, kindT, cxT, cyT, hxT, hyT, polyStartT, polyXT, polyYT, nObsT, stepL, stepH, edgeMk)
    _check_body_corners2(pts2, edges, c2e, obstacleMeta, scale)
    worst = _max_ratio2(pts2, cells)
    info = (nVertices = nPts, nCells = nCells, nEdges = nEdges, maxRatio = worst,
            minAngleDeg = asind(1.0 / (2.0 * worst)), sweepsDone = infoR.sweepsDone)
    layers = (kind = "boundary_layers", records = recs, walls = walls, cellLayer = cellLayer,
              maxColumnRatio = maxColRatio, nOuterCells = size(cellsR, 1))
    return _builder_result(pts2, cells, ptMk, edgeMk, edges, c2e, obstacleMeta, cfg["box_length"], info, :given, (), step, layers)
end

# Compute the distance of points to one wall. The points are rows of pts.
# The arrays feet and dist are work arrays of the same length.
function _wall_distance_to!(w, pts::Matrix{Float64}, dim::Int, feet::Matrix{Float64}, dist::Vector{Float64})
    n = size(pts, 1)
    if w.kind == :plane
        closest_point_plane_kernel(n, dim, pts, w.axis, w.coord, w.lo, w.hi, feet, dist)
    elseif w.kind == :sphere
        closest_point_sphere_kernel(n, dim, pts, w.center, w.radius, feet, dist)
    elseif w.kind == :polygon
        closest_point_polygon_kernel(n, pts, length(w.px) - 1, w.px, w.py, feet, dist)
    elseif w.kind == :cylinder
        closest_point_cylinder_kernel(n, pts, w.center, w.axis, w.radius, w.coord, w.lo[1], w.lo[2], w.T, 1.0e-12 * maximum(abs, pts), feet, dist)
    elseif w.kind == :ellipsoid
        closest_point_ellipsoid_kernel(n, pts, w.center, w.half, feet, dist)
    else
        closest_point_box_kernel(n, dim, pts, w.center, w.half, feet, dist)
    end
    return dist
end

# Make the layers record of a mesh with boundary layers. The wall distance
# is the distance to the nearest wall that has layers. The vertex field
# uses the vertices. The cell field uses the centroids.
function _route_l_layers_record(L, pts3d::Matrix{Float64}, cells::Matrix{Int}, dim::Int)
    n = size(pts3d, 1)
    nC = size(cells, 1)
    cen = zeros(Float64, nC, 3)
    for c in 1:nC, k in 1:dim + 1, a in 1:3
        cen[c, a] += pts3d[cells[c, k], a]
    end
    cen ./= (dim + 1)
    # The walls of an extruded mesh are the walls of the 2-D mesh. The distance is the distance in x and y.
    wallDim = dim
    ptsW = pts3d
    if hasproperty(L, :extruded)
        wallDim = 2
        ptsW = hcat(pts3d[:, 1:2], zeros(Float64, n))
        cen[:, 3] .= 0.0
    end
    wdV = fill(Inf, n)
    wdC = fill(Inf, nC)
    feetV = zeros(Float64, n, 3); distV = zeros(Float64, n)
    feetC = zeros(Float64, nC, 3); distC = zeros(Float64, nC)
    for w in L.walls
        _wall_distance_to!(w, ptsW, wallDim, feetV, distV)
        _wall_distance_to!(w, cen, wallDim, feetC, distC)
        wdV .= min.(wdV, distV)
        wdC .= min.(wdC, distC)
    end
    return (kind = L.kind, records = L.records, maxColumnRatio = L.maxColumnRatio, cellLayer = L.cellLayer,
            wallDistance = wdV, wallDistanceCell = wdC)
end

# Return the smallest ratio of the measures of two layer cells that share
# a face (an edge in 2-D). The ratio is the smaller measure over the larger.
function _layer_min_volume_ratio(cells::Matrix{Int}, vol::Vector{Float64}, inner::Vector{Int}, dim::Int)
    nf = dim + 1
    isempty(inner) || maximum(inner) < 2^31 || error("the layer quality needs fewer than 2^31 cells")
    keys = UInt128[]
    owner = Int32[]
    sizehint!(keys, nf * length(inner))
    sizehint!(owner, nf * length(inner))
    for c in inner, f in 1:nf
        vs = Int[]
        for k in 1:nf
            k == f || push!(vs, cells[c, k])
        end
        sort!(vs)
        key = UInt128(0)
        for v in vs
            key = (key << 42) | UInt128(v)
        end
        push!(keys, key)
        push!(owner, Int32(c))
    end
    perm = sortperm(keys)
    worst = 1.0
    for i in 1:length(perm) - 1
        if keys[perm[i]] == keys[perm[i + 1]]
            a = vol[owner[perm[i]]]
            b = vol[owner[perm[i + 1]]]
            worst = min(worst, min(a, b) / max(a, b))
        end
    end
    return worst
end

# Quality figures of a mesh with boundary layers. The existing figures
# cover all cells. The figures with the prefix outer_ cover the cells of
# the outer mesh. The figures with the prefix layer_ cover the layer cells.
function _layer_quality(pts3d::Matrix{Float64}, cells::Matrix{Int}, cellVol::Vector{Float64}, L, dim::Int)
    q = Dict{String,Float64}()
    cl = L.cellLayer
    outer = findall(==(0), cl)
    inner = findall(>(0), cl)
    if !isempty(outer)
        for (k, v) in _cell_quality(cells[outer, :], pts3d, dim)
            q["outer_" * k] = v
        end
    end
    aspect = 1.0
    nf = dim + 1
    for c in inner
        lmin = Inf
        lmax = 0.0
        for i in 1:nf - 1, j in i + 1:nf
            d = 0.0
            for a in 1:3
                d += (pts3d[cells[c, i], a] - pts3d[cells[c, j], a])^2
            end
            d = sqrt(d)
            lmin = min(lmin, d)
            lmax = max(lmax, d)
        end
        aspect = max(aspect, lmax / lmin)
    end
    q["layer_max_aspect_ratio"] = aspect
    q["layer_max_growth"] = maximum(r.growth for r in L.records)
    q["layer_min_volume_ratio"] = _layer_min_volume_ratio(cells, cellVol, inner, dim)
    q["layer_max_column_ratio"] = L.maxColumnRatio
    return q
end

# Stop when a boundary edge (2-D) or face (3-D) has no marker. It lies on no side of the box, no step
# wall and no body, so the mesh has a gap or a fault there. A solver then has no boundary condition
# for it.
#
# pts: the vertices of the mesh. facets: the vertices of each edge or face, one row each.
# list: the numbers of the boundary rows that have no marker. what: "edge" or "face".
function _check_boundary_marked(pts::Matrix{Float64}, facets::Matrix{Int}, list::Vector{Int}, what::String)
    isempty(list) && return nothing
    f = list[1]
    n = size(facets, 2)
    mid = [round(sum(pts[facets[f, k], d] for k in 1:n) / n, sigdigits = 6) for d in 1:size(facets, 2)]
    error("$(length(list)) boundary $(what)s have no marker. They lie on no side of the box, no step wall and no body, so the mesh " *
          "has a gap or a fault. The first one has its center at ($(join(mid, ", "))). This is a fault of the writer, so report " *
          "it with the config file. A different mesh size can avoid it.")
end

# Stop when a face of a box or of a cylinder does not lie on the surface of its body. The mesh then
# cuts off a corner, an edge or a rim. No other check finds this fault, because the mesh stays
# closed. A sphere and an ellipsoid have no corner and no rim.
#
# The side of a cylinder is a band of flat facets. A vertex on it can lie inside the radius by the
# sag of a facet. The sag follows the number of segments of the mesher, with 10 percent to spare.
#
# pts: the vertices of the mesh. faceVerts, faceMk: the boundary faces and their markers.
# obstacles: the records of the bodies. box: the size of the box. hObs: the target size on the bodies.
function _check_body_faces3(pts::Matrix{Float64}, faceVerts::Matrix{Int}, faceMk::Vector{Int32}, obstacles, box, hObs::Float64)
    isempty(obstacles) && return nothing
    tol = 1.0e-7 * max(box[1], box[2], box[3])
    for (i, obs) in enumerate(obstacles)
        obs.shape == "box" || obs.shape == "cylinder" || continue
        cen = collect(Float64, obs.center)
        half = collect(Float64, obs.half_extents)
        # The faces of the body. A face with no marker inside the bounding box belongs to it too.
        list = filter(1:length(faceMk)) do f
            faceMk[f] == obs.marker && return true
            faceMk[f] == 0 || return false
            all(abs(pts[faceVerts[f, k], d] - cen[d]) <= half[d] + tol for k in 1:3, d in 1:3)
        end
        dev = zeros(length(list))
        if obs.shape == "box"
            box_face_deviation_3d_kernel(length(list), list, faceVerts, pts, cen[1], cen[2], cen[3], half[1], half[2], half[3], dev)
        else
            a3 = obs.axis
            a1 = a3 == 1 ? 2 : 1
            a2 = a3 == 3 ? 2 : 3
            nSeg = max(8, ceil(Int, 2.0 * pi * obs.radius / hObs))
            inner = obs.radius * (1.0 - 1.1 * (1.0 - cos(pi / nSeg)))
            cylinder_face_deviation_3d_kernel(length(list), list, faceVerts, pts, cen[a1], cen[a2], cen[a3], a1, a2, a3,
                                              obs.radius, obs.half_length, inner, dev)
        end
        nOff = count(>(tol), dev)
        nOff == 0 && continue
        f = list[argmax(dev)]
        mid = [round(sum(pts[faceVerts[f, k], d] for k in 1:3) / 3, sigdigits = 6) for d in 1:3]
        part = obs.shape == "box" ? "a corner or an edge of the box" : "a rim of the cylinder"
        error("obstacle $(i - 1): the mesh cuts off $part. $nOff boundary faces of the body are not on its surface. " *
              "One of them has its center at ($(mid[1]), $(mid[2]), $(mid[3])). This is a fault of the writer, so report it with the " *
              "config file. A different 'mesh_size_obstacle' or layer thickness can avoid it.")
    end
    return nothing
end

# Stop when the mesh does not have a corner of a body on its boundary. The cells then cover a part
# of the body, or they leave a part of the fluid out. No other check finds this fault, because the
# mesh stays closed and each boundary edge keeps a marker. The bodies with corners are the
# rectangle and the polygon shapes. A circle has no corner.
#
# pts: the vertices of the mesh. edges, c2e: the edge table.
# obstacleMeta: the records of the bodies. scale: the size of the box, for the tolerance.
function _check_body_corners2(pts::Matrix{Float64}, edges::Matrix{Int}, c2e, obstacleMeta, scale::Float64)
    isempty(obstacleMeta) && return nothing
    bnd = findall(==(1), _boundary_edge_flags(c2e, size(edges, 1)))
    tol = 1.0e-7 * scale
    for (i, obs) in enumerate(obstacleMeta)
        if haskey(obs, :outline)
            x = collect(Float64, obs.outline.x); y = collect(Float64, obs.outline.y)
        elseif obs.shape == "rectangle"
            cx, cy = obs.center; hx, hy = obs.half_extents
            x = [cx - hx, cx + hx, cx + hx, cx - hx]
            y = [cy - hy, cy - hy, cy + hy, cy + hy]
        else
            continue
        end
        # Only the boundary edges near the body can hold a corner of it.
        xlo, xhi = extrema(x); ylo, yhi = extrema(y)
        list = filter(bnd) do e
            a, b = edges[e, 1], edges[e, 2]
            max(pts[a, 1], pts[b, 1]) >= xlo - tol && min(pts[a, 1], pts[b, 1]) <= xhi + tol &&
                max(pts[a, 2], pts[b, 2]) >= ylo - tol && min(pts[a, 2], pts[b, 2]) <= yhi + tol
        end
        n = length(x)
        dist = fill(Inf, n)
        isempty(list) || point_edge_distance_2d_kernel(n, x, y, length(list), list, edges, pts, dist)
        k = argmax(dist)
        dist[k] <= tol && continue
        error("obstacle $(i - 1): the mesh does not have the corner ($(round(x[k], sigdigits = 8)), $(round(y[k], sigdigits = 8))) of the body " *
              "on its boundary. $(count(>(tol), dist)) of its $n corners are not on the boundary. This is a fault of the writer, so report it " *
              "with the config file. A different 'mesh_size_obstacle' or layer thickness can avoid it.")
    end
    return nothing
end

# Build one triangle mesh of a box with obstacles from a config.
function _build_triangle(logBuf::IOBuffer, cfg::Dict)
    _mark_half_ellipses2!(cfg["obstacles"], cfg["box_length"], cfg["step"])
    isempty(get(cfg, "boundary_layers", NamedTuple[])) || return _build_triangle_layers(logBuf, cfg)
    Lx, Ly = cfg["box_length"]
    per = cfg["periodic"]
    obstacles = cfg["obstacles"]
    opts = cfg["mesh_options"]
    step = cfg["step"]
    hObs = (isempty(obstacles) && step === nothing) ? opts.meshSize : opts.meshSizeObstacle
    touch = _validate_obstacles2(logBuf, obstacles, cfg["box_length"], hObs, step, per)

    nObs = length(obstacles)
    obsKind = zeros(Int, nObs)
    obsCx = zeros(Float64, nObs)
    obsCy = zeros(Float64, nObs)
    obsHx = zeros(Float64, nObs)
    obsHy = zeros(Float64, nObs)
    obstacleMeta = NamedTuple[]
    polyStart = ones(Int, nObs + 1)
    polyX = Float64[]
    polyY = Float64[]
    for (i, obs) in enumerate(obstacles)
        if obs["shape"] in _polygon_shapes_2d()
            # A polygon body: the mesher gets the outline with each edge split into pieces of at most hObs.
            px, py = _obstacle_outline2(obs, i - 1, hObs)
            sx, sy = _presplit_polygon2(px, py, hObs)
            seed = _polygon_interior_point2(px, py)
            obsKind[i] = 3
            obsCx[i], obsCy[i] = seed
            append!(polyX, sx); append!(polyY, sy)
        else
            c = Float64.(obs["center"])
            obsCx[i] = c[1]
            obsCy[i] = c[2]
            if obs["shape"] == "circle"
                obsKind[i] = 1
                obsHx[i] = Float64(obs["radius"])
                obsHy[i] = Float64(obs["radius"])
            else
                obsKind[i] = 2
                he = Float64.(obs["half_extents"])
                obsHx[i] = he[1]
                obsHy[i] = he[2]
            end
        end
        polyStart[i + 1] = length(polyX) + 1
        push!(obstacleMeta, _obstacle_record2(obs, 10 + (i - 1), hObs, i - 1, touch[i]))
    end

    pts, cells, edges, c2e, ptMk, edgeMk, info = _triangulate_domain2(logBuf,
        Lx, Ly, per[1], per[2], obsKind, obsCx, obsCy, obsHx, obsHy,
        opts.meshSize, hObs, opts.grading, opts.minAngle,
        opts.smoothingSweeps, opts.maxVertices,
        step === nothing ? 0.0 : step.length, step === nothing ? 0.0 : step.height,
        polyStart, polyX, polyY, touch, _size_boxes(cfg, (0.0, 0.0)))
    _log(logBuf, "  triangle: $(info.nVertices) vertices, $(info.nCells) cells")
    _log(logBuf, "  smallest cell angle: $(round(info.minAngleDeg, digits = 2)) degrees")
    _log(logBuf, "  smoothing sweeps kept: $(info.sweepsDone) of $(opts.smoothingSweeps)")
    _check_body_corners2(pts, edges, c2e, obstacleMeta, max(Lx, Ly))
    return _builder_result(pts, cells, ptMk, edgeMk, edges, c2e, obstacleMeta,
                           cfg["box_length"], info, :given, (), step)
end

# Return the number of the periodic class of each top vertex. Two
# vertices that lie on opposite periodic sides at the same place have the
# same class. The class number is the lowest column number of the class.
# The diagonals of the layers use this number. Then the cut of a side face
# on one periodic side matches the cut on the other side.
function _layer_periodic_classes(ptsTop::Matrix{Float64}, per, low::Vector{Float64}, high::Vector{Float64}, scale::Float64)
    n = size(ptsTop, 1)
    q = 1.0e-9 * scale
    seen = Dict{NTuple{3,Int},Int}()
    cls = zeros(Int, n)
    for j in 1:n
        key = (0, 0, 0)
        c = zeros(Int, 3)
        for a in 1:3
            x = ptsTop[j, a]
            # A vertex on the high periodic side has the class of the low side.
            a <= length(per) && per[a] && abs(x - high[a]) < q && (x = low[a])
            c[a] = round(Int, x / q)
        end
        key = (c[1], c[2], c[3])
        cls[j] = get!(seen, key, j)
    end
    return cls
end

# Find the wall-side points that lie inside an edge between two other wall-side points. Such
# a point is a hanging vertex of the mesh, even when no top face has 3 feet on one line. The
# neighbor prisms of the fan at a convex edge can have the points on both sides of it.
# Add each point to mids under the key of the long edge. A grid of the feet finds the
# candidates for each edge of the cells.
function _feet_inside_edges!(mids::Dict{Tuple{Int,Int},Vector{Int}}, tets::Matrix{Int}, pts::Matrix{Float64}, feet::Vector{Int})
    isFoot = Dict(v => true for v in feet)
    edgeSet = Set{Tuple{Int,Int}}()
    for t in 1:size(tets, 1), (i, j) in ((1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4))
        a, b = tets[t, i], tets[t, j]
        (haskey(isFoot, a) && haskey(isFoot, b)) || continue
        push!(edgeSet, (min(a, b), max(a, b)))
    end
    isempty(edgeSet) && return nothing
    lens = sort([sqrt(sum(abs2, pts[a, :] - pts[b, :])) for (a, b) in edgeSet])
    h = 2.0 * lens[div(length(lens) + 1, 2)]
    h > 0 || return nothing
    cellOf(x) = floor.(Int, x ./ h)
    grid = Dict{NTuple{3,Int},Vector{Int}}()
    for v in feet
        c = cellOf(pts[v, :])
        push!(get!(grid, (c[1], c[2], c[3]), Int[]), v)
    end
    for (a, b) in edgeSet
        pa, pb = pts[a, :], pts[b, :]
        ab = pb - pa
        ab2 = sum(abs2, ab)
        ab2 > 0 || continue
        lo = cellOf(min.(pa, pb))
        hi = cellOf(max.(pa, pb))
        for i in lo[1]:hi[1], j in lo[2]:hi[2], k in lo[3]:hi[3]
            for m in get(grid, (i, j, k), Int[])
                (m == a || m == b) && continue
                am = pts[m, :] - pa
                am2 = sum(abs2, am)
                am2 > 0 || continue
                cr = cross(ab, am)
                sum(abs2, cr) <= 1.0e-18 * ab2 * am2 || continue
                d = sum(ab .* am)
                (d > 1.0e-9 * ab2 && d < (1.0 - 1.0e-9) * ab2) || continue
                inside = get!(mids, (a, b), Int[])
                m in inside || push!(inside, m)
            end
        end
    end
    return nothing
end

# Split the layer cells at a vertex that lies inside an edge. At a convex
# edge of a wall, the feet of the 3 columns of one top face can lie on one
# line. The cut of that prism then has a cell with no volume. The middle foot
# is a vertex of the mesh, and it lies inside the edge that joins the two
# other feet. Several vertices can lie inside one long edge. Every cell
# around that edge must have all of them, or the mesh has a hanging vertex.
# The function removes the cells with no volume that have 3 collinear
# vertices. It cuts each cell that holds a long edge into one cell for each
# part of the edge. A cell with no volume that has no collinear triple stays
# in the mesh. The check after this function reports it.
function _split_collinear_layer_cells(tets::Matrix{Int}, layer::Vector{Int}, pts::Matrix{Float64}, feet::Vector{Int} = Int[])
    nT = size(tets, 1)
    flat = falses(nT)
    mids = Dict{Tuple{Int,Int},Vector{Int}}()
    for t in 1:nT
        for (i, j, k) in ((1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4))
            a, b, c = tets[t, i], tets[t, j], tets[t, k]
            ab = pts[b, :] - pts[a, :]
            ac = pts[c, :] - pts[a, :]
            ab2 = sum(abs2, ab)
            ac2 = sum(abs2, ac)
            ab2 > 0 && ac2 > 0 || continue
            cr = [ab[2] * ac[3] - ab[3] * ac[2], ab[3] * ac[1] - ab[1] * ac[3], ab[1] * ac[2] - ab[2] * ac[1]]
            sum(abs2, cr) <= 1.0e-18 * ab2 * ac2 || continue
            # The middle vertex is the one with a negative dot product between its two edges.
            if sum((pts[c, :] - pts[a, :]) .* (pts[c, :] - pts[b, :])) < 0
                e1, e2, m = a, b, c
            elseif sum((pts[a, :] - pts[b, :]) .* (pts[a, :] - pts[c, :])) < 0
                e1, e2, m = b, c, a
            elseif sum((pts[b, :] - pts[a, :]) .* (pts[b, :] - pts[c, :])) < 0
                e1, e2, m = a, c, b
            else
                continue
            end
            inside = get!(mids, (min(e1, e2), max(e1, e2)), Int[])
            m in inside || push!(inside, m)
            flat[t] = true
            break
        end
    end
    isempty(feet) || _feet_inside_edges!(mids, tets, pts, feet)
    isempty(mids) && return tets, layer
    # A part of a long edge can also be an edge of the mesh. It needs the vertices inside it.
    for key in collect(keys(mids))
        inside = mids[key]
        chain = vcat(key[1], inside[sortperm([sum(abs2, pts[m, :] - pts[key[1], :]) for m in inside])], key[2])
        for a in 1:length(chain) - 2, b in a + 2:length(chain)
            part = get!(mids, (min(chain[a], chain[b]), max(chain[a], chain[b])), Int[])
            for m in chain[a + 1:b - 1]
                m in part || push!(part, m)
            end
        end
    end
    outTets = Vector{NTuple{4,Int}}()
    outLayer = Int[]
    pairs = ((1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4))
    for t in 1:nT
        flat[t] && continue
        stack = [(tets[t, 1], tets[t, 2], tets[t, 3], tets[t, 4])]
        while !isempty(stack)
            c = pop!(stack)
            cut = false
            for (i, j) in pairs
                inside = get(mids, (min(c[i], c[j]), max(c[i], c[j])), nothing)
                inside === nothing && continue
                # The vertices go along the edge from c[i] to c[j]. Each part of the edge gives one cell.
                dist = [sum(abs2, pts[m, :] - pts[c[i], :]) for m in inside]
                chain = vcat(c[i], inside[sortperm(dist)], c[j])
                for r in 1:length(chain) - 1
                    push!(stack, ntuple(q -> q == i ? chain[r] : (q == j ? chain[r + 1] : c[q]), 4))
                end
                cut = true
                break
            end
            if !cut
                push!(outTets, c)
                push!(outLayer, layer[t])
            end
        end
    end
    newTets = Matrix{Int}(undef, length(outTets), 4)
    for (r, c) in enumerate(outTets)
        for q in 1:4
            newTets[r, q] = c[q]
        end
    end
    return newTets, outLayer
end

# Stop when a layer cell has no volume. The cell is flat: its vertices lie in one plane (3-D) or on one line (2-D).
# A solver divides by the volume of a cell. Such a cell also hides a cut of the layers that does not match
# across a face. The test is the measure against the longest edge of the cell to the power dim.
function _check_layer_cells(meas::Vector{Float64}, cells::Matrix{Int}, pts::Matrix{Float64}, dim::Int)
    nFlat = 0
    first = 0
    for t in 1:size(cells, 1)
        hMax = 0.0
        for a in 1:dim + 1, b in a + 1:dim + 1
            d = 0.0
            for k in 1:dim
                d += (pts[cells[t, a], k] - pts[cells[t, b], k])^2
            end
            hMax = max(hMax, sqrt(d))
        end
        if abs(meas[t]) <= 1.0e-12 * hMax^dim
            nFlat += 1
            first == 0 && (first = t)
        end
    end
    nFlat == 0 && return nothing
    p = pts[cells[first, :], :]
    error("boundary_layers: $(nFlat) layer cells have no volume. The first one has its vertices at " *
          join([string(round.(p[i, 1:dim], sigdigits = 6)) for i in 1:dim + 1], ", ") *
          ". Change the first height, the growth or the number of layers, or the mesh size near the wall.")
end

# Return the column numbers that set the diagonals of the layers. Columns that end in the
# same foot (the fan at a convex corner) get consecutive numbers. The number of a group is
# the lowest class number in the group. Without this, a column of another group can lie between
# two columns of one group. The cut of that prism then has a flat tetrahedron. A column that
# has its own foot keeps the order of its class. The class numbers of periodic images are
# equal, so their groups get equal numbers too.
function _layer_cut_numbers(cls::Vector{Int}, footIds::Vector{Int})
    keys = _layer_unit_keys(cls, footIds)
    rank = Dict{Tuple{Int,Int},Int}()
    for (i, k) in enumerate(sort(unique(keys)))
        rank[k] = i
    end
    return [rank[k] for k in keys]
end

# Return the key (unit, class) of each column. The unit is the lowest class number in the
# group of the columns with one foot. The periodic images of a unit have the same number.
function _layer_unit_keys(cls::Vector{Int}, footIds::Vector{Int})
    low = Dict{Int,Int}()
    for j in eachindex(cls)
        low[footIds[j]] = min(get(low, footIds[j], cls[j]), cls[j])
    end
    return [(low[footIds[j]], cls[j]) for j in eachindex(cls)]
end

# Find the prisms that a column order can cut in an invalid way. Return one entry for each
# top face: 3 flags. A flag is true when the cut with this column as the lowest one is
# valid. A cut is valid when the 2 tetrahedra with volume have opposite signs in every layer.
# This holds for both orders of the other 2 columns. At a convex edge the 3 feet can lie on one
# line. The first tetrahedron has no volume then, and the 2 others must have one. A face with
# a repeated foot, or with parallel columns, has 3 true flags. A face with no valid cut also
# has 3 true flags, because no order can help. The check of the prisms then reports it.
# The argument faceCols holds the 3 columns of each top face. The argument faceLayers
# holds the number of layers of each face.
function _layer_cut_flags(faceCols::Matrix{Int}, colIds::Matrix{Int}, pts::Matrix{Float64}, faceLayers::Vector{Int})
    nF = size(faceCols, 1)
    flags = fill((true, true, true), nF)
    nMax = isempty(faceLayers) ? 1 : maximum(faceLayers)
    tets = zeros(Int, 3 * nMax, 4)
    meas = zeros(Float64, 3 * nMax)
    bad = zeros(Int, nMax)
    orders = ((1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1))
    for f in 1:nF
        c = (faceCols[f, 1], faceCols[f, 2], faceCols[f, 3])
        foot = (colIds[c[1], 1], colIds[c[2], 1], colIds[c[3], 1])
        (foot[1] != foot[2] && foot[1] != foot[3] && foot[2] != foot[3]) || continue
        # Parallel columns make an extruded prism. Every order cuts it well.
        dirs = ntuple(q -> pts[colIds[c[q], 2], :] - pts[foot[q], :], 3)
        unitDirs = ntuple(q -> dirs[q] ./ max(sqrt(sum(abs2, dirs[q])), 1.0e-300), 3)
        spread = max(sum(abs2, unitDirs[2] - unitDirs[1]), sum(abs2, unitDirs[3] - unitDirs[1]))
        spread > 1.0e-12 || continue
        nLayers = faceLayers[f]
        e1 = pts[foot[2], :] - pts[foot[1], :]
        e2 = pts[foot[3], :] - pts[foot[1], :]
        length2 = max(sum(abs2, e1), sum(abs2, e2))
        collinear = sqrt(sum(abs2, cross(e1, e2))) <= 1.0e-8 * length2
        ok = (true, true, true)
        for first in 1:3
            valid = true
            for o in orders
                o[1] == first || continue
                ca, cb, cc = c[o[1]], c[o[2]], c[o[3]]
                for k in 1:nLayers
                    a0, a1 = colIds[ca, k], colIds[ca, k + 1]
                    b0, b1 = colIds[cb, k], colIds[cb, k + 1]
                    c0, c1 = colIds[cc, k], colIds[cc, k + 1]
                    tets[3 * k - 2, :] .= (a0, b0, c0, c1)
                    tets[3 * k - 1, :] .= (a0, b0, b1, c1)
                    tets[3 * k, :] .= (a0, a1, b1, c1)
                end
                signed_measure_3d_kernel(tets, pts, 3 * nLayers, meas)
                layer_prism_check_kernel(nLayers, meas, bad)
                valid &= all(==(0), @view bad[1:nLayers])
                for k in 1:nLayers
                    big = max(abs(meas[3 * k - 2]), abs(meas[3 * k - 1]), abs(meas[3 * k]))
                    # A tetrahedron with no volume is wrong, except the first one of a wedge.
                    (abs(meas[3 * k - 1]) > 1.0e-9 * big && abs(meas[3 * k]) > 1.0e-9 * big) || (valid = false)
                    collinear || abs(meas[3 * k - 2]) > 1.0e-9 * big || (valid = false)
                end
            end
            ok = Base.setindex(ok, valid, first)
        end
        any(ok) && (flags[f] = ok)
    end
    return flags
end

# A small binary min-heap of integers. The array h holds the heap. A sorted
# array is a heap.
function _heap_push!(h::Vector{Int}, x::Int)
    push!(h, x)
    i = length(h)
    while i > 1 && h[div(i, 2)] > h[i]
        h[div(i, 2)], h[i] = h[i], h[div(i, 2)]
        i = div(i, 2)
    end
    return h
end

# Remove and return the smallest entry of the heap h.
function _heap_pop!(h::Vector{Int})
    top = h[1]
    last = pop!(h)
    if !isempty(h)
        h[1] = last
        i = 1
        n = length(h)
        while true
            l = 2 * i
            r = l + 1
            m = i
            l <= n && h[l] < h[m] && (m = l)
            r <= n && h[r] < h[m] && (m = r)
            m == i && break
            h[m], h[i] = h[i], h[m]
            i = m
        end
    end
    return top
end

# Return the place of each unit in a total order that cuts the faces well, as a Dict from the
# unit to its place. The argument triUnits holds the 3 units of each face with 3 units. The
# argument flags holds, for the same faces, which unit may be the first one. The order is
# the order of the unit numbers, except that a unit is delayed while it would be the first
# of a face where it must not be. When no unit can go next, the lowest unit that is left goes.
function _order_layer_units(units::Vector{Int}, triUnits::Vector{NTuple{3,Int}}, triFlags::Vector{NTuple{3,Bool}}, forced::Ref{Int} = Ref(0))
    nU = length(units)
    index = Dict(u => i for (i, u) in enumerate(units))
    wedgesOf = [Int[] for _ in 1:nU]
    blocked = zeros(Int, nU)
    for (w, u) in enumerate(triUnits), q in 1:3
        push!(wedgesOf[index[u[q]]], w)
        triFlags[w][q] || (blocked[index[u[q]]] += 1)
    end
    decided = falses(length(triUnits))
    placed = falses(nU)
    heap = Int[i for i in 1:nU if blocked[i] == 0]
    place = Dict{Int,Int}()
    nextLow = 1
    for pos in 1:nU
        u = 0
        if !isempty(heap)
            u = _heap_pop!(heap)
        else
            forced[] += 1
            while placed[nextLow]
                nextLow += 1
            end
            u = nextLow
        end
        placed[u] = true
        place[units[u]] = pos
        for w in wedgesOf[u]
            decided[w] && continue
            decided[w] = true
            for q in 1:3
                v = index[triUnits[w][q]]
                if !triFlags[w][q]
                    blocked[v] -= 1
                    blocked[v] == 0 && !placed[v] && _heap_push!(heap, v)
                end
            end
        end
    end
    return place
end

# Return the number of each column for the cuts of the layers. A prism is cut well when its
# lowest column has a true flag (see _layer_cut_flags). The units go in the order of their
# lowest class number, except that the greedy pass of _order_layer_units delays a unit that
# would be the first of a prism where it must not be. The columns of one unit stay together.
# The count of the units that the pass had to place against a flag goes into forced[].
function _layer_cut_numbers_for(faceCols::Matrix{Int}, cls::Vector{Int}, footIds::Vector{Int}, flags, forced::Ref{Int})
    forced[] = 0
    keys = _layer_unit_keys(cls, footIds)
    all(fl -> all(fl), flags) && return _layer_cut_numbers(cls, footIds)
    unit = [k[1] for k in keys]
    triUnits = NTuple{3,Int}[]
    triFlags = NTuple{3,Bool}[]
    for f in 1:size(faceCols, 1)
        all(flags[f]) && continue
        u = (unit[faceCols[f, 1]], unit[faceCols[f, 2]], unit[faceCols[f, 3]])
        (u[1] != u[2] && u[1] != u[3] && u[2] != u[3]) || continue
        push!(triUnits, u)
        push!(triFlags, flags[f])
    end
    place = _order_layer_units(sort(unique(unit)), triUnits, triFlags, forced)
    placed = [(place[k[1]], k[2]) for k in keys]
    rank = Dict{Tuple{Int,Int},Int}()
    for (i, k) in enumerate(sort(unique(placed)))
        rank[k] = i
    end
    return [rank[k] for k in placed]
end

# The 6 orders of the 3 columns of a top face. The first column of an order is the lowest one.
const _LAYER_ORDERS = ((1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1))

# Add s times the oriented triangle (a, b, c) to the chain ch. The chain has one entry for each
# triangle of the 6 vertices of a prism. The entry of a triangle with the sorted vertices
# i < j < k has the index 36 (i - 1) + 6 (j - 1) + k.
function _chain_raw!(ch::Vector{Int}, a::Int, b::Int, c::Int, s::Int)
    sg = s
    if a > b
        a, b = b, a
        sg = -sg
    end
    if b > c
        b, c = c, b
        sg = -sg
    end
    if a > b
        a, b = b, a
        sg = -sg
    end
    ch[36 * (a - 1) + 6 * (b - 1) + c] += sg
    return ch
end

# Add s times the oriented triangle (a, b, c) to the chain ch, after the merge of equal points.
# The array rep gives the first vertex that equals each vertex. A triangle with a repeated
# vertex has no area and is skipped. The array line holds, in order along the line, the 3
# wall-side points of a prism when they are different and lie on one line. A triangle with 2
# points on the line is then the sum of the triangles over the short segments between the
# points, because the areas add up. A triangle with 3 points on the line has no area.
function _chain_add!(ch::Vector{Int}, a::Int, b::Int, c::Int, s::Int, rep::Vector{Int}, line::Vector{Int})
    a = rep[a]
    b = rep[b]
    c = rep[c]
    (a == b || b == c || a == c) && return ch
    if length(line) == 3
        ia = findfirst(==(a), line)
        ib = findfirst(==(b), line)
        ic = findfirst(==(c), line)
        nOn = (ia !== nothing) + (ib !== nothing) + (ic !== nothing)
        nOn == 3 && return ch
        if nOn == 2
            # turn the triangle so that the point off the line comes last
            if ia === nothing
                a, b, c = b, c, a
                ia, ib = ib, ic
            elseif ib === nothing
                a, b, c = c, a, b
                ia, ib = ic, ia
            end
            if ia < ib
                for m in ia:ib - 1
                    _chain_raw!(ch, line[m], line[m + 1], c, s)
                end
            else
                for m in ib:ia - 1
                    _chain_raw!(ch, line[m], line[m + 1], c, -s)
                end
            end
            return ch
        end
    end
    return _chain_raw!(ch, a, b, c, s)
end

# Six times the signed volume of the tetrahedron with the rows i, j, k, l of X.
function _tet_det(X::Matrix{Float64}, i::Int, j::Int, k::Int, l::Int)
    u1 = X[j, 1] - X[i, 1]; u2 = X[j, 2] - X[i, 2]; u3 = X[j, 3] - X[i, 3]
    v1 = X[k, 1] - X[i, 1]; v2 = X[k, 2] - X[i, 2]; v3 = X[k, 3] - X[i, 3]
    w1 = X[l, 1] - X[i, 1]; w2 = X[l, 2] - X[i, 2]; w3 = X[l, 3] - X[i, 3]
    return u1 * (v2 * w3 - v3 * w2) - u2 * (v1 * w3 - v3 * w1) + u3 * (v1 * w2 - v2 * w1)
end

# Tell if the cut of a prism in the order (a, b, c) fills the prism. The rows 1 to 3 of X are the
# wall-side points of the 3 columns, and the rows 4 to 6 are the top-side points. The cut is the
# one of layer_split_prisms_ordered_3d_kernel. It is valid when the boundary of the tetrahedra
# equals the boundary of the prism, with the diagonals that the order sets on the 3 sides, and
# when the tetrahedra do not overlap. A tetrahedron with no volume must have no area on the
# boundary either, as it has when a vertex repeats or when 3 wall-side points lie on a line.
function _layer_cut_valid(X::Matrix{Float64}, order::NTuple{3,Int})
    a, b, c = order
    h = 0.0
    for i in 1:6, j in i + 1:6
        h = max(h, sqrt((X[i, 1] - X[j, 1])^2 + (X[i, 2] - X[j, 2])^2 + (X[i, 3] - X[j, 3])^2))
    end
    h > 0.0 || return false
    rep = collect(1:6)
    for i in 2:6, j in 1:i - 1
        if rep[i] == i && sqrt((X[i, 1] - X[j, 1])^2 + (X[i, 2] - X[j, 2])^2 + (X[i, 3] - X[j, 3])^2) <= 1.0e-9 * h
            rep[i] = rep[j]
        end
    end
    bottom = unique(rep[1:3])
    line = Int[]
    if length(bottom) == 3
        d1 = X[bottom[2], :] - X[bottom[1], :]
        d2 = X[bottom[3], :] - X[bottom[1], :]
        if sqrt(sum(abs2, cross(d1, d2))) <= 1.0e-9 * h^2
            line = bottom[sortperm([0.0, dot(d1, d2), dot(d2, d2)])]
        end
    end
    # the side of the prism, and so the sign of its tetrahedra
    cen = [(X[1, q] + X[2, q] + X[3, q]) / 3 for q in 1:3]
    Xc = vcat(X, cen')
    sig = -sign(_tet_det(Xc, 4, 5, 6, 7))
    sig == 0.0 && return false
    tets = ((a, b, c, c + 3), (a, b, b + 3, c + 3), (a, a + 3, b + 3, c + 3))
    vol = [_tet_det(X, t[1], t[2], t[3], t[4]) / 6 for t in tets]
    scale = maximum(abs, vol)
    scale > 0.0 || return false
    total = zeros(Int, 216)
    sumVol = 0.0
    for (q, t) in enumerate(tets)
        one = zeros(Int, 216)
        _chain_add!(one, t[2], t[3], t[4], 1, rep, line)
        _chain_add!(one, t[1], t[3], t[4], -1, rep, line)
        _chain_add!(one, t[1], t[2], t[4], 1, rep, line)
        _chain_add!(one, t[1], t[2], t[3], -1, rep, line)
        if abs(vol[q]) > 1.0e-9 * scale
            total .+= Int(sign(vol[q])) .* one
            sumVol += abs(vol[q])
        elseif any(!=(0), one)
            return false
        end
    end
    # the boundary of the prism, with the diagonals of the order
    pos = zeros(Int, 3)
    pos[a] = 1
    pos[b] = 2
    pos[c] = 3
    goal = zeros(Int, 216)
    _chain_add!(goal, 4, 5, 6, 1, rep, line)
    _chain_add!(goal, 1, 3, 2, 1, rep, line)
    for (u, v) in ((1, 2), (2, 3), (3, 1))
        if pos[u] < pos[v]
            _chain_add!(goal, u, v, v + 3, 1, rep, line)
            _chain_add!(goal, u, v + 3, u + 3, 1, rep, line)
        else
            _chain_add!(goal, u, v, u + 3, 1, rep, line)
            _chain_add!(goal, v, v + 3, u + 3, 1, rep, line)
        end
    end
    total == Int(sig) .* goal || return false
    # the volume of the prism, from its boundary
    polyVol = 0.0
    for i in 1:6, j in i + 1:6, k in j + 1:6
        coef = goal[36 * (i - 1) + 6 * (j - 1) + k]
        coef == 0 && continue
        polyVol += coef * _tet_det(Xc, 7, i, j, k) / 6
    end
    return abs(sumVol - abs(polyVol)) <= 1.0e-6 * abs(polyVol) + 1.0e-12 * scale
end

# Tell for each of the 6 orders of the columns of a face if its cut is valid in the layers
# first(layers) to last(layers), as far as the face has them.
function _layer_face_valid(cols::NTuple{3,Int}, colIds::Matrix{Int}, pts::Matrix{Float64}, layers::UnitRange{Int})
    ok = fill(true, 6)
    X = Matrix{Float64}(undef, 6, 3)
    for k in layers
        for q in 1:3, a in 1:3
            X[q, a] = pts[colIds[cols[q], k], a]
            X[q + 3, a] = pts[colIds[cols[q], k + 1], a]
        end
        for (oi, o) in enumerate(_LAYER_ORDERS)
            ok[oi] && (ok[oi] = _layer_cut_valid(X, o))
        end
    end
    return ntuple(q -> ok[q], 6)
end

# Return the 3 columns of each top face in the order of their numbers, from the lowest one up.
function _sorted_columns(faceCols::Matrix{Int}, nums::Vector{Int})
    out = copy(faceCols)
    for f in 1:size(out, 1)
        if nums[out[f, 1]] > nums[out[f, 2]]
            out[f, 1], out[f, 2] = out[f, 2], out[f, 1]
        end
        if nums[out[f, 2]] > nums[out[f, 3]]
            out[f, 2], out[f, 3] = out[f, 3], out[f, 2]
        end
        if nums[out[f, 1]] > nums[out[f, 2]]
            out[f, 1], out[f, 2] = out[f, 2], out[f, 1]
        end
    end
    return out
end

# Solve a set of clauses by unit propagation and branching. A literal l > 0 says that variable l is
# true, and l < 0 says that variable -l is false. A branch tries true first. Return the values 1 and -1
# of the variables, with 0 for a variable that no open clause needs. Return nothing when the clauses
# have no solution, or when the search needs more than maxNodes branches.
function _layer_dpll(clauses::Vector{Vector{Int}}, nVar::Int, maxNodes::Int)
    asg = zeros(Int8, nVar)
    nodes = 0
    value(l::Int) = l > 0 ? asg[l] : -asg[-l]
    function propagate!(trail::Vector{Int})
        changed = true
        while changed
            changed = false
            for c in clauses
                nFree = 0
                unit = 0
                done = false
                for l in c
                    v = value(l)
                    if v == 1
                        done = true
                        break
                    end
                    if v == 0
                        nFree += 1
                        unit = l
                    end
                end
                done && continue
                nFree == 0 && return false
                if nFree == 1
                    asg[abs(unit)] = unit > 0 ? Int8(1) : Int8(-1)
                    push!(trail, abs(unit))
                    changed = true
                end
            end
        end
        return true
    end
    # 0: no solution below this node, 1: solved, 2: out of nodes
    function search()
        nodes += 1
        nodes > maxNodes && return 2
        trail = Int[]
        if !propagate!(trail)
            for t in trail
                asg[t] = 0
            end
            return 0
        end
        branch = 0
        shortest = typemax(Int)
        for c in clauses
            nFree = 0
            firstFree = 0
            done = false
            for l in c
                v = value(l)
                if v == 1
                    done = true
                    break
                end
                if v == 0
                    nFree += 1
                    firstFree == 0 && (firstFree = abs(l))
                end
            end
            done && continue
            if nFree < shortest
                shortest = nFree
                branch = firstFree
            end
        end
        branch == 0 && return 1
        for v in (Int8(1), Int8(-1))
            asg[branch] = v
            r = search()
            r != 0 && return r
            asg[branch] = 0
        end
        for t in trail
            asg[t] = 0
        end
        return 0
    end
    return search() == 1 ? asg : nothing
end

# Look for an order of the columns of each face that cuts every prism of the layers in the range
# well. The result is the 3 columns of each face in the order of the cut, the count of the faces
# that changed, and a flag that is true when all prisms are valid. The numbers of the columns
# set a start order, as in the cut of the kernel. Each pair of columns has one direction. The
# diagonal of a side depends on it. Two prisms that share a side must agree. A prism needs a
# direction for each of its 3 pairs that makes a valid order, and not a cycle. Each such rule
# forbids a few combinations of directions, so the rules are clauses. The search solves them with
# the pairs of the prisms that have some invalid order free, and the other pairs fixed to the
# start. When it finds no solution, it frees the pairs of the neighbours and tries again.
function _layer_repair_orders(faceCols::Matrix{Int}, nums::Vector{Int}, colIds::Matrix{Int}, pts::Matrix{Float64},
                              faceLayers::Vector{Int}, layers::UnitRange{Int}, maxNodes::Int)
    out = _sorted_columns(faceCols, nums)
    members = Int[]
    pairOf = Int[]
    pairIndex = Dict{Tuple{Int,Int},Int}()
    for f in 1:size(faceCols, 1)
        faceLayers[f] >= first(layers) || continue
        u = (nums[faceCols[f, 1]], nums[faceCols[f, 2]], nums[faceCols[f, 3]])
        (u[1] != u[2] && u[1] != u[3] && u[2] != u[3]) || continue
        push!(members, f)
        for (i, j) in ((1, 2), (2, 3), (3, 1))
            key = (min(u[i], u[j]), max(u[i], u[j]))
            push!(pairOf, get!(pairIndex, key, length(pairIndex) + 1))
        end
    end
    nM = length(members)
    valid = Vector{NTuple{6,Bool}}(undef, nM)
    for m in 1:nM
        f = members[m]
        valid[m] = _layer_face_valid((faceCols[f, 1], faceCols[f, 2], faceCols[f, 3]), colIds, pts, first(layers):min(last(layers), faceLayers[f]))
    end
    nP = length(pairIndex)
    facesOfPair = [Int[] for _ in 1:nP]
    for m in 1:nM, q in 1:3
        push!(facesOfPair[pairOf[3 * (m - 1) + q]], m)
    end
    # For a face and one of the 8 combinations of the directions of its pairs: the index of the order
    # that they make, or 0 for a cycle. Bit q of code - 1 says that the first column of pair q is the lower one.
    function orderOfCode(code::Int)
        wins = (0, 0, 0)
        for (q, (i, j)) in enumerate(((1, 2), (2, 3), (3, 1)))
            w = ((code - 1) >> (q - 1)) & 1 == 1 ? i : j
            wins = Base.setindex(wins, wins[w] + 1, w)
        end
        lowest = findfirst(==(2), wins)
        high = findfirst(==(0), wins)
        (lowest === nothing || high === nothing) && return 0
        return findfirst(==((lowest, 6 - lowest - high, high)), _LAYER_ORDERS)
    end
    codeOrder = [orderOfCode(code) for code in 1:8]
    # needSmallerLower(m, q, code): the value of smallerLower for the pair q of face m in this combination
    function pairNeed(m::Int, q::Int, code::Int)
        f = members[m]
        i, j = ((1, 2), (2, 3), (3, 1))[q]
        smallIsFirst = nums[faceCols[f, i]] < nums[faceCols[f, j]]
        firstLower = ((code - 1) >> (q - 1)) & 1 == 1
        return firstLower == smallIsFirst
    end
    # smallerLower[p] is true when the column with the smaller number is the lower one of pair p
    smallerLower = fill(true, nP)
    function currentCode(m::Int)
        code = 1
        for q in 1:3
            f = members[m]
            i, j = ((1, 2), (2, 3), (3, 1))[q]
            smallIsFirst = nums[faceCols[f, i]] < nums[faceCols[f, j]]
            firstLower = smallerLower[pairOf[3 * (m - 1) + q]] == smallIsFirst
            code += firstLower ? 1 << (q - 1) : 0
        end
        return code
    end
    isWrong(m::Int) = (oi = codeOrder[currentCode(m)]; oi == 0 || !valid[m][oi])
    isempty(findall(isWrong, 1:nM)) && return out, 0, true
    # the pairs of the faces that have an invalid order, and the pairs of the wrong faces
    free = falses(nP)
    for m in 1:nM
        (all(valid[m]) && !isWrong(m)) && continue
        for q in 1:3
            free[pairOf[3 * (m - 1) + q]] = true
        end
    end
    solved = false
    for ring in 1:8
        idx = zeros(Int, nP)
        nFree = 0
        for p in 1:nP
            free[p] && (nFree += 1; idx[p] = nFree)
        end
        touched = Int[m for m in 1:nM if any(q -> free[pairOf[3 * (m - 1) + q]], 1:3)]
        clauses = Vector{Vector{Int}}()
        for m in touched, code in 1:8
            oi = codeOrder[code]
            (oi != 0 && valid[m][oi]) && continue
            clause = Int[]
            satisfied = false
            for q in 1:3
                p = pairOf[3 * (m - 1) + q]
                need = pairNeed(m, q, code)
                if idx[p] > 0
                    # this literal is true when the pair does not take the value of the forbidden combination
                    push!(clause, need ? -idx[p] : idx[p])
                elseif smallerLower[p] != need
                    satisfied = true
                end
            end
            satisfied || push!(clauses, clause)
        end
        values = _layer_dpll(clauses, nFree, maxNodes)
        if values !== nothing
            for p in 1:nP
                idx[p] > 0 && (smallerLower[p] = values[idx[p]] != -1)
            end
            solved = true
            break
        end
        # free the pairs of the neighbours of the free pairs
        grown = copy(free)
        for m in touched, q in 1:3
            grown[pairOf[3 * (m - 1) + q]] = true
        end
        grown == free && break
        free = grown
    end
    solved || return out, 0, false
    any(isWrong, 1:nM) && return out, 0, false
    nChanged = 0
    for m in 1:nM
        o = _LAYER_ORDERS[codeOrder[currentCode(m)]]
        f = members[m]
        cols = (faceCols[f, o[1]], faceCols[f, o[2]], faceCols[f, o[3]])
        if (out[f, 1], out[f, 2], out[f, 3]) != cols
            nChanged += 1
            out[f, 1], out[f, 2], out[f, 3] = cols
        end
    end
    return out, nChanged, true
end

# Give the marker to the vertices on the surface of a cylinder. A vertex that has a marker already keeps it.
# A body on a face of the box has its rim on the face, and the rim keeps the marker of the face.
function _mark_cylinder_points3!(ptMk::Vector{Int32}, pts::Matrix{Float64}, obs, marker::Int, tol::Float64)
    cd = _cylinder_data3(obs, marker - 100)
    c = Float64.(obs["center"])
    for v in 1:size(pts, 1)
        ptMk[v] == 0 || continue
        rho2 = 0.0
        for a in 1:3
            a == cd.axis || (rho2 += (pts[v, a] - c[a])^2)
        end
        rho = sqrt(rho2)
        aa = abs(pts[v, cd.axis] - c[cd.axis])
        (rho <= cd.radius + tol && aa <= cd.halfLength + tol) || continue
        (rho >= cd.radius - tol || aa >= cd.halfLength - tol) && (ptMk[v] = Int32(marker))
    end
    return nothing
end

# Give the marker to the vertices on the surface of an ellipsoid. A vertex that has a marker already keeps it.
# The test uses the distance along the smallest semi-axis, so the tolerance is the one of the other bodies.
function _mark_ellipsoid_points3!(ptMk::Vector{Int32}, pts::Matrix{Float64}, obs, marker::Int, tol::Float64)
    c = Float64.(obs["center"])
    r = Float64.(obs["radii"])
    for v in 1:size(pts, 1)
        ptMk[v] == 0 || continue
        sq = 0.0
        for a in 1:3
            sq += ((pts[v, a] - c[a]) / r[a])^2
        end
        abs(sqrt(sq) - 1.0) * minimum(r) < tol && (ptMk[v] = Int32(marker))
    end
    return nothing
end

# Build one tetrahedral mesh of a box with boundary layers. The mesher
# makes the reduced domain. The layers fill the space between its
# boundary and the walls. See the comment at the top of the section on
# boundary layers.
function _build_tetra_layers(logBuf::IOBuffer, cfg::Dict)
    for (i, obs) in enumerate(cfg["obstacles"])
        isempty(_wall_contacts3(obs, cfg["box_length"], cfg["step"])) || obs["shape"] in ("box", "sphere", "cylinder", "ellipsoid") ||
            error("obstacle $(i - 1): boundary_layers do not work with a body on a wall yet")
    end
    per = cfg["periodic"]
    obstacles = cfg["obstacles"]
    opts = cfg["mesh_options"]
    step = cfg["step"]
    recs = cfg["boundary_layers"]
    walls0 = _layer_walls(cfg, recs, 3)
    red = _layer_reduced_domain(cfg, recs, walls0, 3)
    hObs = (isempty(obstacles) && step === nothing) ? opts.meshSize : red.hBody
    touchR = zeros(Int, length(obstacles))
    try
        touchR = _validate_obstacles3(logBuf, red.obstacles, red.box, hObs, red.step, per)
    catch e
        e isa ErrorException || rethrow()
        error("boundary_layers: the reduced domain is not valid. " * e.msg)
    end
    nObs = length(obstacles)
    obsKind = zeros(Int, nObs)
    obsOffR = zeros(Float64, nObs)
    obsCx = zeros(Float64, nObs); obsCy = zeros(Float64, nObs); obsCz = zeros(Float64, nObs)
    obsHx = zeros(Float64, nObs); obsHy = zeros(Float64, nObs); obsHz = zeros(Float64, nObs)
    for (i, obs) in enumerate(red.obstacles)
        obsCx[i], obsCy[i], obsCz[i] = obs["center"]
        if obs["shape"] == "sphere"
            obsKind[i] = 1
            obsHx[i] = obs["radius"]; obsHy[i] = obs["radius"]; obsHz[i] = obs["radius"]
            obsOffR[i] = Float64(get(obs, "wall_offset", 0.0))
        elseif obs["shape"] == "cylinder"
            cdR = _cylinder_data3(obs, i - 1)
            obsKind[i] = 3
            obsHx[i] = cdR.radius; obsHy[i] = cdR.halfLength; obsHz[i] = Float64(cdR.axis)
        elseif obs["shape"] == "ellipsoid"
            obsKind[i] = 4
            obsHx[i], obsHy[i], obsHz[i] = Float64.(obs["radii"])
            obsOffR[i] = Float64(get(obs, "wall_offset", 0.0))
        else
            obsKind[i] = 2
            obsHx[i], obsHy[i], obsHz[i] = obs["half_extents"]
        end
    end
    _log(logBuf, "  boundary layers: reduced box $(round.(collect(red.box), sigdigits = 8)), shift $(round.(red.shift, sigdigits = 8))")
    ptsR0, cellsR, edgesR, c2eR, ptMkR, infoR = _triangulate_domain3(logBuf,
        red.box, per, obsKind, obsCx, obsCy, obsCz, obsHx, obsHy, obsHz,
        opts.meshSize, hObs, opts.grading, opts.radiusEdgeBound,
        opts.smoothingSweeps, opts.maxVertices, opts.minDihedral, opts.maxDihedral,
        red.step === nothing ? 0.0 : red.step.length, red.step === nothing ? 0.0 : red.step.height, touchR, obsOffR,
        _size_boxes(cfg, red.shift))
    nR = size(ptsR0, 1)
    ptsR = zeros(Float64, nR, 3)
    for a in 1:3
        ptsR[:, a] = ptsR0[:, a] .+ red.shift[a]
    end
    _log(logBuf, "  tetra: reduced mesh has $(nR) vertices, $(size(cellsR, 1)) cells")

    # The mesher moves the box and the step by a tiny amount to its lattice.
    # The true geometry follows the mesh, so the walls are exact for it.
    lowT = red.shift
    highT = zeros(Float64, 3)
    for w in walls0
        if 1 <= w.marker <= 6
            axis, high = _side_axis_high(3, w.marker)
            high && (highT[axis] = w.T)
        end
    end
    floorMk, faceMk = _step_markers(3)
    tFloor = 0.0
    tFace = 0.0
    for w in walls0
        w.marker == floorMk && (tFloor = w.T)
        w.marker == faceMk && (tFace = w.T)
    end
    boxQ = Tuple(collect(infoR.boxSize) .+ lowT .+ highT)
    stepQ = nothing
    if step !== nothing
        stepQ = (length = infoR.step.length + lowT[1] - tFace, height = infoR.step.height + lowT[2] - tFloor)
    end
    cfgQ = copy(cfg)
    cfgQ["box_length"] = boxQ
    cfgQ["step"] = stepQ
    walls = _layer_walls(cfgQ, recs, 3)

    # The boundary of the reduced mesh.
    faceVR, faceCR = _boundary_faces3(cellsR, ptsR)
    bV = sort(unique(vec(faceVR)))
    scale = maximum(boxQ)
    tol = 1.0e-9 * scale
    mask, feet, isTop = _layer_feet(ptsR[bV, :], walls, 3, tol, ptMkR[bV])
    topV = bV[isTop]
    topMask = mask[isTop, :]
    topFeet = feet[isTop, :]
    for (j, w) in enumerate(walls)
        any(@view topMask[:, j]) ||
            error("boundary_layers: the wall $(w.marker) has no layer top in the reduced mesh. Check the thickness against the size of the box and of the bodies.")
    end
    nTop = length(topV)
    recOf = [walls[findfirst(@view topMask[j, :])].rec for j in 1:nTop]
    topIndex = zeros(Int, nR)
    for (j, v) in enumerate(topV)
        topIndex[v] = j
    end
    ptsAll, colIds = _layer_number_columns(ptsR, topV, topFeet, recOf, recs, 3, scale)

    # The columns: the longest column against the thickness.
    colLen = zeros(Float64, nTop)
    for j in 1:nTop
        d = 0.0
        for a in 1:3
            d += (ptsR[topV[j], a] - topFeet[j, a])^2
        end
        colLen[j] = sqrt(d)
    end
    maxColRatio = maximum(colLen[j] / recs[recOf[j]].thickness for j in 1:nTop)

    # The column numbers for the diagonals. They do not change across a periodic side.
    cls = _layer_periodic_classes(ptsR[topV, :], per, lowT, collect(infoR.boxSize) .+ lowT, scale)

    # The top faces of the reduced mesh that lie on a wall, grouped by record.
    rows = Vector{NTuple{3,Int}}()
    topFaceRec = Int[]
    for f in 1:size(faceVR, 1)
        u, v, w = faceVR[f, 1], faceVR[f, 2], faceVR[f, 3]
        (topIndex[u] > 0 && topIndex[v] > 0 && topIndex[w] > 0) || continue
        ju, jv, jw = topIndex[u], topIndex[v], topIndex[w]
        shared = findfirst(@view(topMask[ju, :]) .& @view(topMask[jv, :]) .& @view(topMask[jw, :]))
        shared === nothing && continue
        push!(rows, (ju, jv, jw))
        push!(topFaceRec, walls[shared].rec)
    end
    topFaceCols = zeros(Int, length(rows), 3)
    for (r, p) in enumerate(rows)
        topFaceCols[r, 1] = p[1]; topFaceCols[r, 2] = p[2]; topFaceCols[r, 3] = p[3]
    end
    # Some prisms, mostly at a convex edge, need another order of their columns to be cut well.
    cutFlags = _layer_cut_flags(topFaceCols, colIds, ptsAll, Int[recs[r].nLayers for r in topFaceRec])
    nNeed = count(fl -> !all(fl), cutFlags)
    nForced = Ref(0)
    cls = _layer_cut_numbers_for(topFaceCols, cls, colIds[:, 1], cutFlags, nForced)
    nNeed == 0 || _log(logBuf, "  boundary layers: $nNeed prisms need a special order of the columns for a valid cut, $(nForced[]) units were placed against a flag")
    # The cut of all prisms. The columns of a face come in the order of the cut. The first array
    # holds the order of the first layer, and the second one the order of the other layers.
    function cutPrisms(colsFirst::Matrix{Int}, colsRest::Matrix{Int})
        tetsAll = Matrix{Int}(undef, 0, 4)
        layerAll = Int[]
        for (ri, rec) in enumerate(recs)
            sel = findall(==(ri), topFaceRec)
            isempty(sel) && continue
            N = rec.nLayers
            fc = vcat(colsFirst[sel, :], colsRest[sel, :])
            tets = zeros(Int, 3 * length(sel) * N, 4)
            tetLayer = zeros(Int, 3 * length(sel) * N)
            layer_split_prisms_ordered_3d_kernel(length(sel), N, fc, colIds, tets, tetLayer)
            # A prism at a convex edge can have its 3 wall-side points on one line. Its tetrahedra can then overlap.
            nPr = div(size(tets, 1), 3)
            prMeas = zeros(Float64, size(tets, 1))
            signed_measure_3d_kernel(tets, ptsAll, size(tets, 1), prMeas)
            prBad = zeros(Int, nPr)
            layer_prism_check_kernel(nPr, prMeas, prBad)
            nBadPr = count(==(1), prBad)
            if nBadPr > 0
                g = findfirst(==(1), prBad)
                feet = [ptsAll[tets[3 * g - 2, q], :] for q in 1:3]
                error("boundary_layers: $(nBadPr) layer prisms overlap. They lie at a convex edge, where a top face has all its columns in the fan strip of the edge. The first one has its wall-side points at $(feet[1]), $(feet[2]), $(feet[3]). Reduce the first height, the growth or the number of layers, or the mesh size near the wall.")
            end
            # A tetrahedron with a repeated vertex has no volume. It comes from a prism with equal wall-side points.
            keep = [length(unique(@view tets[t, :])) == 4 for t in 1:size(tets, 1)]
            tetsAll = vcat(tetsAll, tets[keep, :])
            append!(layerAll, tetLayer[keep])
        end
        tetsAll, layerAll = _split_collinear_layer_cells(tetsAll, layerAll, ptsAll, unique(colIds[:, 1]))
        meas = zeros(Float64, size(tetsAll, 1))
        signed_measure_3d_kernel(tetsAll, ptsAll, size(tetsAll, 1), meas)
        _check_layer_cells(meas, tetsAll, ptsAll, 3)
        return tetsAll, layerAll, meas
    end
    colsStart = _sorted_columns(topFaceCols, cls)
    local tetsAll, layerAll, meas
    try
        tetsAll, layerAll, meas = cutPrisms(colsStart, colsStart)
    catch err
        # A prism that the order of the numbers cuts badly can have another order that works.
        (err isa ErrorException && (occursin("layer prisms overlap", err.msg) || occursin("layer cells have no volume", err.msg))) || rethrow()
        nLay = Int[recs[r].nLayers for r in topFaceRec]
        colsFirst, nFirst, okFirst = _layer_repair_orders(topFaceCols, cls, colIds, ptsAll, nLay, 1:1, 200000)
        colsRest, nRest, okRest = _layer_repair_orders(topFaceCols, cls, colIds, ptsAll, nLay, 2:maximum(nLay), 200000)
        (okFirst && okRest) || rethrow()
        _log(logBuf, "  boundary layers: the numbers of the columns cut some prisms badly. $nFirst faces in the first layer and $nRest faces in the other layers got another order of their columns")
        tetsAll, layerAll, meas = cutPrisms(colsFirst, colsRest)
    end
    nLayerCells = size(tetsAll, 1)
    fix_orientation_kernel(meas, nLayerCells, 4, tetsAll)
    cells = vcat(cellsR, tetsAll)
    cellLayer = vcat(zeros(Int32, size(cellsR, 1)), Int32.(layerAll))
    nCells = size(cells, 1)
    nPts = size(ptsAll, 1)
    _log(logBuf, "  boundary layers: $(nTop) columns, $(nLayerCells) layer cells, longest column $(round(maxColRatio, sigdigits = 5)) times the thickness")
    for (ri, rec) in enumerate(recs)
        _log(logBuf, "  boundary layers record $ri: walls $(rec.walls), first height $(rec.firstHeight), growth $(round(rec.growth, sigdigits = 8)), " *
             "$(rec.nLayers) layers, thickness $(round(rec.thickness, sigdigits = 8))")
        if rec.growth != rec.growthGiven
            _log(logBuf, "    the growth changed from $(rec.growthGiven) to fill the thickness with $(rec.nLayers) layers")
        end
    end

    # Edges and markers of the final mesh. The markers use the true box, bodies and step.
    edges, c2e = _build_edge_registry(cells, 3)
    kindT = zeros(Int, nObs); cxT = zeros(nObs); cyT = zeros(nObs); czT = zeros(nObs)
    hxT = zeros(nObs); hyT = zeros(nObs); hzT = zeros(nObs)
    obstacleMeta = NamedTuple[]
    for (i, obs) in enumerate(obstacles)
        c = Float64.(obs["center"])
        cxT[i], cyT[i], czT[i] = c
        if obs["shape"] == "sphere"
            kindT[i] = 1; hxT[i] = Float64(obs["radius"]); hyT[i] = hxT[i]; hzT[i] = hxT[i]
        elseif obs["shape"] == "cylinder"
            cdT = _cylinder_data3(obs, i - 1)
            kindT[i] = 3; hxT[i] = cdT.radius; hyT[i] = cdT.halfLength; hzT[i] = Float64(cdT.axis)
        elseif obs["shape"] == "ellipsoid"
            # The marker kernel has no ellipsoid. A negative size gives it no match. The vertices get their marker below.
            kindT[i] = 4; hxT[i] = -1.0e30; hyT[i] = 0.0; hzT[i] = 0.0
        else
            kindT[i] = 2; hxT[i], hyT[i], hzT[i] = Float64.(obs["half_extents"])
        end
        push!(obstacleMeta, _obstacle_record3(obs, 100 + (i - 1), touchR[i]))
    end
    stepL = stepQ === nothing ? 0.0 : stepQ.length
    stepH = stepQ === nothing ? 0.0 : stepQ.height
    ptMk = zeros(Int32, nPts)
    point_markers_3d_domain_kernel(ptsAll, nPts, boxQ[1], boxQ[2], boxQ[3], tol, kindT, cxT, cyT, czT, hxT, hyT, hzT, nObs, stepL, stepH, ptMk)
    # The kernel knows spheres and boxes only. A vertex on the surface of a cylinder gets its marker here.
    for (i, obs) in enumerate(obstacles)
        obs["shape"] == "cylinder" && _mark_cylinder_points3!(ptMk, ptsAll, obs, 100 + (i - 1), tol)
        obs["shape"] == "ellipsoid" && _mark_ellipsoid_points3!(ptMk, ptsAll, obs, 100 + (i - 1), tol)
    end
    info = (nVertices = nPts, nCells = nCells, nEdges = size(edges, 1), boxSize = boxQ, step = stepQ,
            sweepsDone = infoR.sweepsDone)
    layers = (kind = "boundary_layers", records = recs, walls = walls, cellLayer = cellLayer,
              maxColumnRatio = maxColRatio, nOuterCells = size(cellsR, 1))
    return _builder_result(ptsAll, cells, ptMk, nothing, edges, c2e, obstacleMeta, boxQ, info, :none, (), stepQ, layers)
end

# Build one tetrahedral mesh of a box with obstacles from a config.
function _build_tetra(logBuf::IOBuffer, cfg::Dict)
    isempty(get(cfg, "boundary_layers", NamedTuple[])) || return _build_tetra_layers(logBuf, cfg)
    L = cfg["box_length"]
    per = cfg["periodic"]
    obstacles = cfg["obstacles"]
    opts = cfg["mesh_options"]
    step = cfg["step"]
    hObs = (isempty(obstacles) && step === nothing) ? opts.meshSize : opts.meshSizeObstacle
    touch = _validate_obstacles3(logBuf, obstacles, L, hObs, step, per)

    nObs = length(obstacles)
    obsKind = zeros(Int, nObs)
    obsCx = zeros(Float64, nObs); obsCy = zeros(Float64, nObs); obsCz = zeros(Float64, nObs)
    obsHx = zeros(Float64, nObs); obsHy = zeros(Float64, nObs); obsHz = zeros(Float64, nObs)
    obstacleMeta = NamedTuple[]
    for (i, obs) in enumerate(obstacles)
        c = Float64.(obs["center"])
        obsCx[i] = c[1]; obsCy[i] = c[2]; obsCz[i] = c[3]
        if obs["shape"] == "sphere"
            obsKind[i] = 1
            obsHx[i] = Float64(obs["radius"]); obsHy[i] = obsHx[i]; obsHz[i] = obsHx[i]
        elseif obs["shape"] == "cylinder"
            cd = _cylinder_data3(obs, i - 1)
            obsKind[i] = 3
            obsHx[i] = cd.radius; obsHy[i] = cd.halfLength; obsHz[i] = Float64(cd.axis)
        elseif obs["shape"] == "ellipsoid"
            obsKind[i] = 4
            ra = Float64.(obs["radii"])
            obsHx[i] = ra[1]; obsHy[i] = ra[2]; obsHz[i] = ra[3]
        else
            obsKind[i] = 2
            he = Float64.(obs["half_extents"])
            obsHx[i] = he[1]; obsHy[i] = he[2]; obsHz[i] = he[3]
        end
        push!(obstacleMeta, _obstacle_record3(obs, 100 + (i - 1), touch[i]))
    end

    pts, cells, edges, c2e, ptMk, info = _triangulate_domain3(logBuf,
        L, per, obsKind, obsCx, obsCy, obsCz, obsHx, obsHy, obsHz,
        opts.meshSize, hObs, opts.grading, opts.radiusEdgeBound,
        opts.smoothingSweeps, opts.maxVertices, opts.minDihedral, opts.maxDihedral,
        step === nothing ? 0.0 : step.length, step === nothing ? 0.0 : step.height, touch,
        zeros(Float64, length(obsKind)), _size_boxes(cfg, (0.0, 0.0, 0.0)))
    _log(logBuf, "  tetra: $(info.nVertices) vertices, $(info.nCells) cells")
    _log(logBuf, "  dihedral angles: smallest $(round(info.minDihedralDeg, digits = 2)), largest $(round(info.maxDihedralDeg, digits = 2)) degrees")
    _log(logBuf, "  cells with a dihedral angle below $(info.goalDeg) degrees: $(info.nBelowStart) before the flips, $(info.nBelowGoal) at the end ($(info.flipsDone) flips)")
    if opts.minDihedral > 0 && info.nBelowGoal > 0
        _log(logBuf, "  [warn] tetra: $(info.nBelowGoal) cells have a dihedral angle below the goal of $(opts.minDihedral) degrees. The flips could not remove them.")
    end
    if opts.maxDihedral > 0
        _log(logBuf, "  cells with a dihedral angle above $(opts.maxDihedral) degrees: $(info.nAboveStart) before the flips, $(info.nAboveGoal) at the end")
        if info.nAboveGoal > 0
            _log(logBuf, "  [warn] tetra: $(info.nAboveGoal) cells have a dihedral angle above the goal of $(opts.maxDihedral) degrees. The flips could not remove them.")
        end
    end
    _log(logBuf, "  largest radius-edge ratio after smoothing: $(round(info.maxRatio, digits = 3))")
    _log(logBuf, "  smoothing sweeps kept: $(info.sweepsDone) of $(opts.smoothingSweeps)")
    _log(logBuf, "  exact insphere calls: $(round(100 * info.exactShare, digits = 1)) percent")
    return _builder_result(pts, cells, ptMk, nothing, edges, c2e, obstacleMeta,
                           info.boxSize, info, :none, (), info.step)
end

# Call the builder of the mesh type in a checked config. The call goes
# through invokelatest on purpose. Without it, Julia infers all five
# builders, and so both Delaunay meshers, the first time that main runs,
# for every mesh type. With it, Julia compiles only the builder that
# runs. The result has the type Any here. main asserts the types.
function _build_mesh(logBuf::IOBuffer, cfg::Dict)
    mt = cfg["mesh_type"]
    mt == "gridsplit" && return Base.invokelatest(_build_gridsplit, logBuf, cfg)
    mt == "equilateral" && return Base.invokelatest(_build_equilateral, logBuf, cfg)
    mt == "kuhn" && return Base.invokelatest(_build_kuhn, logBuf, cfg)
    mt == "triangle" && return Base.invokelatest(_build_triangle, logBuf, cfg)
    mt == "tetra" && return Base.invokelatest(_build_tetra, logBuf, cfg)
    error("mesh_type must be one of $(join(_mesh_types(), ", ")), got '$mt'")
end

# Return the box side markers that bound a wall on each axis. A 2-D box
# has 1 bottom, 2 right, 3 top and 4 left. A 3-D box has 1 and 2 for x,
# 3 and 4 for y, 5 and 6 for z. Each side lists low then high.
function _box_side_marker(dim::Int, axis::Int, high::Bool)
    if dim == 3
        return 2 * axis - 1 + (high ? 1 : 0)
    end
    axis == 1 && return high ? 2 : 4
    return high ? 3 : 1
end

# Make the layers record of a structured grid that has a first height.
# Return nothing for a config without stretching_first_height or with
# only zeros. The record holds the wall flags, the wall markers and the
# fields of the wall distance. The graded ends are the walls. A positive
# first height gives the low end. A negative one gives the high end.
# With stretching_symmetric both ends are walls.
function _grid_layers_record(cfg::Dict, pts3d::Matrix{Float64}, cells::Matrix{Int}, dim::Int)
    haskey(cfg, "stretching_first_height") || return nothing
    fh = cfg["stretching_first_height"]
    any(!=(0.0), fh) || return nothing
    cfg["step"] === nothing ||
        error("stretching_first_height does not work with 'step' yet. The step walls need boundary layers on a Delaunay mesh.")
    wallLow = zeros(Int, dim)
    wallHigh = zeros(Int, dim)
    markers = Int[]
    for d in 1:dim
        fh[d] == 0.0 && continue
        sym = Bool(cfg["stretching_symmetric"][d])
        if sym || fh[d] > 0.0
            wallLow[d] = 1
            push!(markers, _box_side_marker(dim, d, false))
        end
        if sym || fh[d] < 0.0
            wallHigh[d] = 1
            push!(markers, _box_side_marker(dim, d, true))
        end
    end
    boxLength = collect(Float64.(cfg["box_length"]))
    wdVertex = zeros(Float64, size(pts3d, 1))
    wdCell = zeros(Float64, size(cells, 1))
    wall_distance_box_kernel(size(pts3d, 1), dim, pts3d, boxLength, wallLow, wallHigh, wdVertex)
    wall_distance_box_cell_kernel(size(cells, 1), dim, cells, pts3d, boxLength, wallLow, wallHigh, wdCell)
    return (kind = "grid_first_height", firstHeight = collect(Float64.(fh)),
            ratio = collect(Float64.(cfg["stretching_ratio"])),
            symmetric = Int.(Bool.(cfg["stretching_symmetric"])), wallMarkers = sort(markers),
            wallDistance = wdVertex, wallDistanceCell = wdCell)
end

# Compute the edge markers of a 2-D grid mesh from the edge array.
function _grid_edge_markers(res, edges::Matrix{Int})
    res.edgeMk !== nothing && return res.edgeMk
    if res.edgeMarkerRule == :grid
        nx, ny = res.edgeMarkerArgs
        return _edge_markers_grid_2d(edges, nx, ny)
    end
    return nothing
end

# ── Extrusion of a 2-D mesh ───────────────────────────────────────
#
# The key extrude makes a 3-D mesh of tetrahedra from a finished 2-D mesh
# of triangles. The geometry has the same cross-section over the whole
# span. The z direction is periodic. The 2-D mesh does not change.

# Check the config value of the key extrude. Return a NamedTuple with the
# fields length and cells.
function _resolve_extrude(raw)
    raw isa AbstractDict || error("'extrude' must be a mapping with the keys length and cells")
    known = ("length", "cells")
    for k in keys(raw)
        k in known || error("extrude: unknown key '$k'. Valid keys: $(join(known, ", "))")
    end
    for k in known
        haskey(raw, k) || error("extrude: '$k' is required")
    end
    len = raw["length"]
    (len isa Real && !(len isa Bool) && isfinite(len) && len > 0) ||
        error("extrude['length'] must be a number greater than 0, got $(repr(len))")
    n = raw["cells"]
    (n isa Integer && !(n isa Bool) && 2 <= n <= 10^6) ||
        error("extrude['cells'] must be a whole number from 2 to 1000000, got $(repr(n))")
    return (length = Float64(len), cells = Int(n))
end

# Return the 3-D marker for a marker of a 2-D mesh. The box sides 4
# (left), 2 (right), 1 (bottom) and 3 (top) become the box faces 1, 2, 3
# and 4. The step markers 5 and 6 become 7 and 8. The obstacle marker
# 10 + i becomes 100 + i.
function _extrude_marker(m::Int)
    m >= 10 && return m + 90
    m == 0 && return 0
    return (3, 2, 4, 1, 7, 8)[m]
end

# Return the record of a 2-D obstacle after the extrusion by lz. It keeps
# the shape name. The center and the half extents get a third entry.
function _extrude_obstacle(obs, lz::Float64)
    half = hasproperty(obs, :half_extents) ? (obs.half_extents[1], obs.half_extents[2], 0.5 * lz) :
           (obs.radius, obs.radius, 0.5 * lz)
    new = merge(obs, (center = (obs.center[1], obs.center[2], 0.5 * lz), half_extents = half,
                      marker = _extrude_marker(obs.marker), extruded_length = lz))
    hasproperty(obs, :wall) && (new = merge(new, (wall = _extrude_marker(obs.wall),)))
    return new
end

# Return the place of each column in the order that splits the prisms. A
# prism whose triangle has a short edge gets flat tetrahedra when the third
# column comes between the two columns of that edge. The function therefore
# joins the vertices in the order of the edge lengths, shortest first, and
# puts the two groups of an edge next to each other. Each wall-normal column
# of a layer mesh then stays together. The order works on the periodic
# master of each vertex, so the two sides of a periodic axis get the same
# diagonals.
#
# pts2: the 2-D points. edges: the vertices of each edge. master: the master
# of each vertex. The result holds the place of the master of each vertex.
function _extrude_order(pts2::Matrix{Float64}, edges::Matrix{Int}, master::Vector{Int})
    nV = size(pts2, 1)
    nE = size(edges, 1)
    len2 = zeros(Float64, nE)
    for e in 1:nE
        a = edges[e, 1]; b = edges[e, 2]
        len2[e] = (pts2[a, 1] - pts2[b, 1])^2 + (pts2[a, 2] - pts2[b, 2])^2
    end
    # A group is a chain of vertices. Its root holds the first and the last one.
    parent = collect(1:nV)
    last = collect(1:nV)
    follow = zeros(Int, nV)
    function root(v::Int)
        while parent[v] != v
            parent[v] = parent[parent[v]]
            v = parent[v]
        end
        return v
    end
    for e in sortperm(len2)
        a = root(master[edges[e, 1]]); b = root(master[edges[e, 2]])
        a == b && continue
        follow[last[a]] = b
        last[a] = last[b]
        parent[b] = a
    end
    place = zeros(Int, nV)
    n = 0
    for v in 1:nV
        (master[v] == v && parent[v] == v) || continue
        w = v
        while w != 0
            n += 1
            place[w] = n
            w = follow[w]
        end
    end
    return Int[place[master[v]] for v in 1:nV]
end

# Extrude the result record of a 2-D builder. Return the record of the
# 3-D mesh and the config of that mesh. The config is a copy with three
# entries for each axis key.
#
# _extrude_order gives the order of the columns that splits the prisms.
function _extrude_mesh(logBuf::IOBuffer, cfg::Dict, res)
    lz = cfg["extrude"].length
    nz = cfg["extrude"].cells
    pts2 = res.pts[:, 1:2]
    tri = res.cells::Matrix{Int}
    nV = size(pts2, 1)
    nC = size(tri, 1)
    nV3 = nV * (nz + 1)
    nC3 = 3 * nC * nz
    _log(logBuf, "Extruding $nC triangles by $lz along z in $nz steps: $nV3 vertices, $nC3 tetrahedra …")
    nC3 < 2^31 || error("extrude: the mesh would have $nC3 cells. The limit is below 2^31.")
    need = _memory_estimate(3, Float64(nC3))
    have = Float64(Sys.total_memory())
    need > have && error("extrude: the estimate of the peak memory is $(round(need / 2.0^30, digits = 1)) GiB for $nC3 cells. " *
                         "The machine has $(round(have / 2.0^30, digits = 1)) GiB. Use fewer steps or a coarser mesh.")

    # The periodic partners of the 2-D mesh, and the key of each column.
    perPairs = _periodic_pairs(IOBuffer(), hcat(pts2, zeros(Float64, nV)), res.boxSize, cfg["periodic"])
    master = collect(1:nV)
    for members in values(_periodic_groups(perPairs))
        first = minimum(members) + 1
        for v in members
            master[v + 1] = first
        end
    end
    for c in 1:nC
        a = master[tri[c, 1]]; b = master[tri[c, 2]]; d = master[tri[c, 3]]
        (a == b || b == d || a == d) &&
            error("extrude: a periodic axis of the 2-D mesh is only one cell wide. Use at least 2 cells across it.")
    end
    if res.edges === nothing
        edges, _ = _build_edge_registry(tri, 2)
    else
        edges = res.edges::Matrix{Int}
    end
    place = _extrude_order(pts2, edges, master)
    key = Int[(place[a] - 1) * nV + a for a in 1:nV]

    # The marker of each column is the lowest marker of the boundary edges of its vertex.
    edgeMk = _grid_edge_markers(res, edges)
    colMk = zeros(Int, nV)
    for e in 1:size(edges, 1)
        edgeMk[e] == 0 && continue
        mk = _extrude_marker(Int(edgeMk[e]))
        for a in (edges[e, 1], edges[e, 2])
            colMk[a] = colMk[a] == 0 ? mk : min(colMk[a], mk)
        end
    end

    pts = zeros(Float64, nV3, 3)
    extrude_points_kernel(pts2, nV, nz, lz, pts)
    cells = zeros(Int, nC3, 4)
    extrude_cells_kernel(tri, key, nV, nC, nz, cells)
    meas = zeros(Float64, nC3)
    signed_measure_3d_kernel(cells, pts, nC3, meas)
    fix_orientation_kernel(meas, nC3, 4, cells)
    ptMk = zeros(Int32, nV3)
    extrude_markers_kernel(colMk, nV, nz, ptMk)

    obstacles = NamedTuple[_extrude_obstacle(o, lz) for o in res.obstacles]
    # A cell of a prism has the layer number of its triangle. The wall
    # distance does not depend on z. _route_l_layers_record computes it.
    layers = res.layers
    if layers !== nothing
        cellLayer = Int32[layers.cellLayer[mod(div(i - 1, 3), nC) + 1] for i in 1:nC3]
        records = [merge(r, (walls = Int[_extrude_marker(m) for m in r.walls],)) for r in layers.records]
        layers = merge(layers, (records = records, cellLayer = cellLayer, nOuterCells = count(==(0), cellLayer),
                                extruded = true))
    end

    cfg3 = copy(cfg)
    box = (cfg["box_length"]..., lz)
    cfg3["dim"] = 3
    cfg3["box_length"] = box
    cfg3["periodic"] = (cfg["periodic"]..., true)
    # A graded grid has no graded z axis.
    if haskey(cfg, "stretching_first_height")
        cfg3["stretching_first_height"] = Float64[cfg["stretching_first_height"]; 0.0]
        cfg3["stretching_ratio"] = Float64[cfg["stretching_ratio"]; 1.0]
        cfg3["stretching_symmetric"] = Bool[cfg["stretching_symmetric"]; false]
    end
    res3 = _builder_result(pts, cells, ptMk, nothing, nothing, nothing, obstacles, box, nothing, :none, (),
                           res.step, layers)
    # The field extruded tells the refinement that the markers 5 and 6 give way to other markers.
    return merge(res3, (extruded = true,)), cfg3
end

# ── Hierarchy: nested refinement ────────────────────────────────────────
#
# Level 0 is the coarsest mesh. Level k comes from k red refinements.
# Every cell splits into 4 (2-D) or 8 (3-D) children. Every edge gets one
# new vertex at its midpoint. The fine vertices 1 to nV are the coarse
# vertices. The midpoint of coarse edge e is fine vertex nV + e. Let c be
# 4 in 2-D and 8 in 3-D. The children of coarse cell k are the fine rows
# c (k - 1) + 1 to c k. No flip and no smoothing run on a fine level,
# because either one would break the nesting.

# Return the parents of the fine vertices of one refinement. A coarse
# vertex has its own number twice. A midpoint has the two end vertices
# of its coarse edge. All numbers are 1-based.
function _vertex_parents(edges::Matrix{Int}, nV::Int)
    nE = size(edges, 1)
    vp = zeros(Int, nV + nE, 2)
    for v in 1:nV
        vp[v, 1] = v
        vp[v, 2] = v
    end
    for e in 1:nE
        vp[nV + e, 1] = edges[e, 1]
        vp[nV + e, 2] = edges[e, 2]
    end
    return vp
end

# Return the parent cell of each child. The cell numbers are 1-based.
function _cell_parents(nCells::Int, children::Int)
    cp = zeros(Int, children * nCells)
    for k in 1:nCells, j in 1:children
        cp[children * (k - 1) + j] = k
    end
    return cp
end

# Return the table of the curved obstacles of a result record, one row
# per circle or sphere: the center, the radius, the thickness of its
# boundary layers and the width of the transition. The weight of the
# projection is 1 up to the thickness and falls to 0 over the width. The
# width is the radius. Return a matrix with no rows when there is none.
function _curved_obstacle_table(res, dim::Int)
    rows = Vector{Vector{Float64}}()
    hasLayers = hasproperty(res, :layers) && res.layers !== nothing
    for obs in res.obstacles
        (obs.shape == "circle" || obs.shape == "sphere") || continue
        thick = 0.0
        if hasLayers
            for w in res.layers.walls
                w.marker == obs.marker && (thick = w.T)
            end
        end
        push!(rows, vcat(collect(Float64, obs.center[1:dim]), obs.radius, thick, obs.radius))
    end
    table = zeros(Float64, length(rows), dim + 3)
    for (i, r) in enumerate(rows)
        table[i, :] = r
    end
    return table
end

# Move the midpoints in ptsF onto the curved obstacles. The rows nV + 1
# and after hold the midpoints. Return the number of moved midpoints.
function _project_midpoints!(ptsF::Matrix{Float64}, res, edges::Matrix{Int}, nV::Int, nE::Int, dim::Int)
    if dim == 3 && any(o -> o.shape in ("cylinder", "ellipsoid"), res.obstacles)
        return _project_midpoints_bodies3!(ptsF, res, edges, nV, nE) + _project_rim_midpoints3!(ptsF, res, edges, nV, nE)
    end
    table = _curved_obstacle_table(res, dim)
    size(table, 1) == 0 && return 0
    before = copy(ptsF)
    project_midpoints_kernel(ptsF, res.ptMk, edges, table, nV, nE, dim, size(table, 1), dim == 2 ? 10 : 100)
    moved = 0
    for i in nV + 1:nV + nE, d in 1:dim
        if ptsF[i, d] != before[i, d]
            moved += 1
            break
        end
    end
    dim == 3 && (moved += _project_rim_midpoints3!(ptsF, res, edges, nV, nE))
    return moved
end

# The weight of the projection of a midpoint at the distance s from a body. It is 1 up to the thickness s0
# of the layers and falls smoothly to 0 over the width.
function _projection_weight(s::Float64, s0::Float64, width::Float64)
    t = min(1.0, max(0.0, (s - s0) / width))
    return 1.0 - t * t * (3.0 - 2.0 * t)
end

# Move the midpoints in ptsF onto the bodies of a 3-D mesh with a cylinder or an ellipsoid. The rows nV + 1
# and after hold the midpoints. Each midpoint follows the body that is nearest to it. An edge with both ends
# on a box side stays. Return the number of moved midpoints. The rules for each shape are these.
#   Sphere: the radius from the center becomes the mean radius of the two ends.
#   Ellipsoid inside: the midpoint goes along the ray from the center. It gets the mean ellipsoidal radius of the ends.
#   Ellipsoid outside: the midpoint goes along the normal of its nearest point on the ellipsoid.
#     It gets the mean distance of the two ends. So the layers keep their columns.
#   Cylinder: a midpoint beside the side goes along the radius from the axis.
#     It gets the mean distance of the ends to the axis. An edge of the rim goes to the circle.
#     The edge of a rim belongs to a cap and to the side. A cap is flat and stays.
#     The layers of a cylinder move with it.
# The weight is 1 up to the thickness of the layers and falls to 0 over the width of the body.
function _project_midpoints_bodies3!(ptsF::Matrix{Float64}, res, edges::Matrix{Int}, nV::Int, nE::Int)
    obs = [o for o in res.obstacles if o.shape in ("sphere", "cylinder", "ellipsoid")]
    isempty(obs) && return 0
    hasLayers = hasproperty(res, :layers) && res.layers !== nothing
    thick = [0.0 for _ in obs]
    for (i, o) in enumerate(obs)
        if hasLayers
            for w in res.layers.walls
                w.marker == o.marker && (thick[i] = w.T)
            end
        end
    end
    ptMk = res.ptMk
    a = edges[:, 1]
    b = edges[:, 2]
    flat = [ptMk[a[e]] >= 1 && ptMk[b[e]] >= 1 && max(ptMk[a[e]], ptMk[b[e]]) < 100 for e in 1:nE]
    mid = ptsF[nV + 1:nV + nE, :]
    pa = ptsF[a, :]
    pb = ptsF[b, :]
    scale = maximum(abs, ptsF[1:nV, :])
    tol = 1.0e-9 * scale
    # The distance of each midpoint to each body. The nearest body owns the midpoint.
    nO = length(obs)
    sAll = zeros(Float64, nE, nO)
    feetAll = [zeros(Float64, nE, 3) for _ in 1:nO]
    for (i, o) in enumerate(obs)
        c = Float64.(collect(o.center))
        if o.shape == "sphere"
            for e in 1:nE
                sAll[e, i] = sqrt(sum((mid[e, k] - c[k])^2 for k in 1:3)) - o.radius
            end
        elseif o.shape == "ellipsoid"
            r = Float64.(collect(o.half_extents))
            closest_point_ellipsoid_kernel(nE, mid, c, r, feetAll[i], view(sAll, :, i))
            for e in 1:nE
                # A midpoint inside has the distance 0. Its signed distance is negative.
                rho = sqrt(sum(((mid[e, k] - c[k]) / r[k])^2 for k in 1:3))
                rho < 1.0 && (sAll[e, i] = (rho - 1.0) * minimum(r))
            end
        else
            ax = o.axis
            for e in 1:nE
                rho = sqrt(sum((mid[e, k] - c[k])^2 for k in 1:3 if k != ax))
                aa = abs(mid[e, ax] - c[ax])
                sAll[e, i] = max(rho - o.radius, aa - o.half_length)
            end
        end
    end
    owner = [argmin(@view sAll[e, :]) for e in 1:nE]
    # The edges of the rim of a cylinder: both ends on one cap, and the edge lies in a face of the side.
    rimEdge = falses(nE)
    if any(o -> o.shape == "cylinder", obs)
        edgeIndex = Dict{Tuple{Int,Int},Int}()
        for e in 1:nE
            edgeIndex[(min(a[e], b[e]), max(a[e], b[e]))] = e
        end
        faceV, _ = _boundary_faces3(res.cells::Matrix{Int}, res.pts::Matrix{Float64})
        pts0 = res.pts::Matrix{Float64}
        for (i, o) in enumerate(obs)
            o.shape == "cylinder" || continue
            c = Float64.(collect(o.center))
            ax = o.axis
            onCap(v) = abs(abs(pts0[v, ax] - c[ax]) - o.half_length) < tol
            for f in 1:size(faceV, 1)
                v1, v2, v3 = faceV[f, 1], faceV[f, 2], faceV[f, 3]
                (ptMk[v1] == o.marker && ptMk[v2] == o.marker && ptMk[v3] == o.marker) || continue
                # A face of the cap has its 3 vertices on the plane of one cap. The other faces belong to the side.
                (onCap(v1) && onCap(v2) && onCap(v3) && abs(pts0[v1, ax] - pts0[v2, ax]) < tol && abs(pts0[v1, ax] - pts0[v3, ax]) < tol) && continue
                for (p, q) in ((v1, v2), (v1, v3), (v2, v3))
                    onCap(p) && onCap(q) && abs(pts0[p, ax] - pts0[q, ax]) < tol || continue
                    e = get(edgeIndex, (min(p, q), max(p, q)), 0)
                    e > 0 && (rimEdge[e] = true)
                end
            end
        end
    end
    moved = 0
    newMid = copy(mid)
    for (i, o) in enumerate(obs)
        sel = [e for e in 1:nE if owner[e] == i && !flat[e]]
        isempty(sel) && continue
        c = Float64.(collect(o.center))
        if o.shape == "sphere"
            for e in sel
                rm = sqrt(sum((mid[e, k] - c[k])^2 for k in 1:3))
                rm > 0 || continue
                target = 0.5 * (sqrt(sum((pa[e, k] - c[k])^2 for k in 1:3)) + sqrt(sum((pb[e, k] - c[k])^2 for k in 1:3)))
                w = _projection_weight(sAll[e, i], thick[i], o.radius)
                sc = 1.0 + w * (target / rm - 1.0)
                newMid[e, :] = c .+ (mid[e, :] .- c) .* sc
            end
        elseif o.shape == "ellipsoid"
            r = Float64.(collect(o.half_extents))
            wid = minimum(r)
            gauge(p) = sqrt(sum(((p[k] - c[k]) / r[k])^2 for k in 1:3))
            dA = zeros(Float64, nE); dB = zeros(Float64, nE)
            closest_point_ellipsoid_kernel(nE, pa, c, r, zeros(Float64, nE, 3), dA)
            closest_point_ellipsoid_kernel(nE, pb, c, r, zeros(Float64, nE, 3), dB)
            for e in sel
                w = _projection_weight(sAll[e, i], thick[i], wid)
                rho = gauge(mid[e, :])
                if rho <= 1.0
                    # Inside: along the ray from the center to the mean gauge of the ends.
                    rho > 0 || continue
                    target = 0.5 * (gauge(pa[e, :]) + gauge(pb[e, :]))
                    sc = 1.0 + w * (target / rho - 1.0)
                    newMid[e, :] = c .+ (mid[e, :] .- c) .* sc
                else
                    # Outside: along the normal from the nearest point of the ellipsoid.
                    d = sAll[e, i]
                    d > 0 || continue
                    nrm = (mid[e, :] .- feetAll[i][e, :]) ./ d
                    dt = 0.5 * (dA[e] + dB[e])
                    newMid[e, :] = mid[e, :] .+ w .* ((feetAll[i][e, :] .+ dt .* nrm) .- mid[e, :])
                end
            end
        else
            ax = o.axis
            for e in sel
                rm = sqrt(sum((mid[e, k] - c[k])^2 for k in 1:3 if k != ax))
                rm > 0 || continue
                # A midpoint beside the side (below the plane of the caps) and the rim edges move. A midpoint on a cap
                # stays. Above a cap only the midpoints outside the radius move.
                dz = abs(mid[e, ax] - c[ax]) - o.half_length
                (rimEdge[e] || dz < -tol || rm > o.radius) || continue
                # A vertex on the wall counts as exactly on the cylinder. The mesher puts the vertices of a flat facet
                # inside the true cylinder, and the projection must not keep that gap.
                dA = ptMk[a[e]] == o.marker ? 0.0 : sqrt(sum((pa[e, k] - c[k])^2 for k in 1:3 if k != ax)) - o.radius
                dB = ptMk[b[e]] == o.marker ? 0.0 : sqrt(sum((pb[e, k] - c[k])^2 for k in 1:3 if k != ax)) - o.radius
                target = o.radius + 0.5 * (dA + dB)
                # The distance to the cylinder, and a ramp that switches the move off near the axis.
                sOut = sqrt(max(rm - o.radius, 0.0)^2 + max(dz, 0.0)^2)
                ramp = min(1.0, max(0.0, (rm - 0.2 * o.radius) / (0.3 * o.radius)))
                w = rimEdge[e] ? 1.0 : _projection_weight(sOut, thick[i], o.radius) * ramp * ramp * (3.0 - 2.0 * ramp)
                sc = 1.0 + w * (target / rm - 1.0)
                for k in 1:3
                    k == ax || (newMid[e, k] = c[k] + (mid[e, k] - c[k]) * sc)
                end
            end
        end
    end
    for e in 1:nE
        if newMid[e, :] != mid[e, :]
            moved += 1
            ptsF[nV + e, :] = newMid[e, :]
        end
    end
    return moved
end

# Move the midpoint of each edge of the rim of a round body that stands on a face, in 3-D. The face is a
# side of the box, the step floor or the step face. The rim is the circle or the ellipse where the body meets it. Both ends of such an edge have the marker of the
# side, so the other rules of the projection keep the edge straight. The side has a hole inside the rim.
# So an edge on the side with both ends on the rim, or a little inside it, is an edge of the rim. The
# midpoint moves onto the rim along the ray from the center of the rim. A vertex of level 0 that lies
# inside the rim stays there. The rows nV + 1 and after of ptsF hold the midpoints. Return the number of
# moved midpoints.
function _project_rim_midpoints3!(ptsF::Matrix{Float64}, res, edges::Matrix{Int}, nV::Int, nE::Int)
    tol = 1.0e-9 * maximum(abs, view(ptsF, 1:nV, :))
    moved = 0
    for o in res.obstacles
        (o.shape in ("sphere", "cylinder", "ellipsoid") && hasproperty(o, :wall)) || continue
        c = Float64.(collect(o.center))
        r = o.shape == "ellipsoid" ? Float64.(collect(o.half_extents)) : fill(Float64(o.radius), 3)
        d = _face_axis(o.wall)
        coord = _face_coord(o.wall, res.boxSize, res.step)
        k1 = d == 1 ? 2 : 1
        k2 = d == 3 ? 2 : 3
        # The radius of a point relative to the rim. It is 1 on the rim.
        gauge(i) = sqrt(((ptsF[i, k1] - c[k1]) / r[k1])^2 + ((ptsF[i, k2] - c[k2]) / r[k2])^2)
        for e in 1:nE
            a = edges[e, 1]
            b = edges[e, 2]
            (abs(ptsF[a, d] - coord) < tol && abs(ptsF[b, d] - coord) < tol) || continue
            ga = gauge(a)
            gb = gauge(b)
            (0.7 <= ga <= 1.0 + 1.0e-8 && 0.7 <= gb <= 1.0 + 1.0e-8) || continue
            gm = gauge(nV + e)
            gm > 0 || continue
            ptsF[nV + e, k1] = c[k1] + (ptsF[nV + e, k1] - c[k1]) / gm
            ptsF[nV + e, k2] = c[k2] + (ptsF[nV + e, k2] - c[k2]) / gm
            moved += 1
        end
    end
    return moved
end

# Pull the projected midpoints of the flipped fine cells back toward their straight places. A sliver cell on
# a curved wall can flip when its midpoints move by more than its thickness. Each round halves the move of
# every midpoint of a flipped cell. The vertices of the coarse mesh never move. The rounds stop when no cell is
# flipped or after 8 rounds. The arrays ptsF and meas are updated. Return the number of rounds that were needed.
function _damp_flipped_children3!(ptsF::Matrix{Float64}, ptsStraight::Matrix{Float64}, cellsF::Matrix{Int}, nV::Int,
                                  meas::Vector{Float64}, measStraight::Vector{Float64})
    nChild = length(meas)
    for round in 1:8
        flipped = Int[c for c in 1:nChild if meas[c] * measStraight[c] <= 0.0]
        isempty(flipped) && return round - 1
        for c in flipped, k in 1:4
            v = cellsF[c, k]
            v > nV || continue
            for d in 1:3
                ptsF[v, d] = 0.5 * (ptsF[v, d] + ptsStraight[v, d])
            end
        end
        signed_measure_3d_kernel(cellsF, ptsF, nChild, meas)
    end
    return 8
end

# Stop when a projected child has changed its orientation. The caller
# passes the signed measures of the children for the projected points
# and for the straight points. A child that changes the sign is bent
# through itself. The cause is a mesh size that is too coarse on the
# curved boundary.
function _check_projected_children(measProj::Vector{Float64}, measStraight::Vector{Float64}, dim::Int)
    bad = 0
    firstBad = 0
    for c in eachindex(measProj)
        if measProj[c] * measStraight[c] <= 0.0
            bad += 1
            firstBad == 0 && (firstBad = c)
        end
    end
    bad == 0 || error("hierarchy: boundary 'projected' bends $bad fine cells through themselves " *
                      "(the first one is fine cell $firstBad). The mesh is too coarse on the curved boundary. " *
                      "Use a smaller mesh_size_obstacle, or use boundary 'frozen'.")
    return nothing
end

# Refine a 2-D result record one time. The record must hold edges, c2e
# and edgeMk. Return the fine record, with its own edges, c2e and edgeMk,
# and a NamedTuple with the two parent arrays. A midpoint takes the
# marker of its coarse edge. A fine edge that is half of a coarse edge
# takes the marker of that edge. Every other fine edge has marker 0.
function _refine_mesh2(res, project::Bool = false)
    pts = res.pts::Matrix{Float64}
    cells = res.cells::Matrix{Int}
    ptMk = res.ptMk::Vector{Int32}
    edges = res.edges::Matrix{Int}
    c2e = res.c2e::Matrix{Int}
    edgeMk = res.edgeMk::Vector{Int32}
    nV = size(pts, 1)
    nC = size(cells, 1)
    nE = size(edges, 1)
    nF = nV + nE

    ptsF = zeros(Float64, nF, 2)
    ptsF[1:nV, :] = pts
    edge_midpoint_kernel(pts, edges, nV, nE, 2, ptsF)
    ptsStraight = project ? copy(ptsF) : ptsF
    project && _project_midpoints!(ptsF, res, edges, nV, nE, 2)

    cellsF = zeros(Int, 4 * nC, 3)
    refine_triangles_2d_kernel(cells, c2e, nV, nC, cellsF)
    # The children of a positive cell are positive. Keep the check, so
    # that a cell with a wrong orientation cannot pass.
    meas = zeros(Float64, 4 * nC)
    signed_measure_2d_kernel(cellsF, hcat(ptsF, zeros(Float64, nF)), 4 * nC, meas)
    if project
        measStraight = zeros(Float64, 4 * nC)
        signed_measure_2d_kernel(cellsF, hcat(ptsStraight, zeros(Float64, nF)), 4 * nC, measStraight)
        _check_projected_children(meas, measStraight, 2)
    end
    fix_orientation_kernel(meas, 4 * nC, 3, cellsF)

    ptMkF = zeros(Int32, nF)
    ptMkF[1:nV] = ptMk
    for e in 1:nE
        ptMkF[nV + e] = edgeMk[e]
    end

    edgesF, c2eF = _build_edge_registry(cellsF, 2)
    edgeMkF = zeros(Int32, size(edgesF, 1))
    for f in 1:size(edgesF, 1)
        u = edgesF[f, 1]
        w = edgesF[f, 2]
        # A half edge joins one midpoint to one end of its coarse edge.
        if u > nV && w <= nV
            mid, other = u, w
        elseif w > nV && u <= nV
            mid, other = w, u
        else
            continue
        end
        ec = mid - nV
        if other == edges[ec, 1] || other == edges[ec, 2]
            edgeMkF[f] = edgeMk[ec]
        end
    end

    resF = merge(res, (pts = ptsF, cells = cellsF, ptMk = ptMkF, edgeMk = edgeMkF,
                       edges = edgesF, c2e = c2eF, info = nothing))
    parents = (vertexParents = _vertex_parents(edges, nV), cellParent = _cell_parents(nC, 4))
    return resF, parents
end

# Return the table of the 8 children of a tetrahedron for each of the 3
# diagonals of the octahedron. The entry (dg, j, i) is the code of vertex
# i of child j. The codes 1 to 4 are the vertices of the parent. The codes
# 5 to 10 are the midpoints of the local edges (1,2), (1,3), (1,4),
# (2,3), (2,4) and (3,4). The children 1 to 4 are the corner children.
# The children 5 to 8 cut the octahedron along its diagonal. The three
# diagonals join the midpoints 5-10, 6-9 and 7-8.
function _bey_table()
    corners = [1 5 6 7; 2 5 8 9; 3 6 8 10; 4 7 9 10]
    inner = [5 10 6 7; 5 10 7 9; 5 10 9 8; 5 10 8 6;
             6 9 5 7; 6 9 7 10; 6 9 10 8; 6 9 8 5;
             7 8 5 6; 7 8 6 10; 7 8 10 9; 7 8 9 5]
    bey = zeros(Int, 3, 8, 4)
    for dg in 1:3, j in 1:4, i in 1:4
        bey[dg, j, i] = corners[j, i]
        bey[dg, 4 + j, i] = inner[4 * (dg - 1) + j, i]
    end
    return bey
end

# Return the marker of a boundary face with the vertices a, b and c. A
# face with three vertices of one obstacle (marker 100 or more) has the
# marker of the obstacle. A face on a box side has the number of the
# side, and the lowest number wins. The function returns 0 when no rule
# applies.
function _boundary_face_marker3(pts::Matrix{Float64}, ptMk::Vector{Int32}, box, a::Int, b::Int, c::Int, step = nothing, wallBodies = ())
    tol = 1e-9 * max(box[1], box[2], box[3])
    for d in 1:3
        if abs(pts[a, d]) < tol && abs(pts[b, d]) < tol && abs(pts[c, d]) < tol
            return 2 * d - 1
        end
        if abs(pts[a, d] - box[d]) < tol && abs(pts[b, d] - box[d]) < tol && abs(pts[c, d] - box[d]) < tol
            return 2 * d
        end
    end
    # A face with three vertices of one body. The box sides above have priority. On a z side of an extruded
    # mesh, a cell of the 2-D mesh can have all of its vertices on a body.
    ma = Int(ptMk[a])
    if ma >= 100 && ma == ptMk[b] && ma == ptMk[c]
        return ma
    end
    # A face on the step floor or on the step face. The box sides above
    # have priority.
    if step !== nothing
        floorMk, faceMk = _step_markers(3)
        onFloor = true
        onFace = true
        for v in (a, b, c)
            onFloor = onFloor && abs(pts[v, 2] - step.height) < tol && pts[v, 1] <= step.length + tol
            onFace = onFace && abs(pts[v, 1] - step.length) < tol && pts[v, 2] <= step.height + tol
        end
        onFloor && return floorMk
        onFace && return faceMk
    end
    # A face of a body on a wall. Its vertices on the wall have the marker of the box side, so the
    # test uses the faces of the body. The box sides above have priority.
    for wb in wallBodies
        if wb.round
            # A boundary face that is not on a box side and lies in the box of a round body is on the body.
            inBox = true
            for v in (a, b, c), e in 1:3
                inBox = inBox && pts[v, e] >= wb.lo[e] - tol && pts[v, e] <= wb.hi[e] + tol
            end
            inBox && return wb.marker
            continue
        end
        for d in 1:3, plane in (wb.lo[d], wb.hi[d])
            onPlane = true
            for v in (a, b, c)
                onPlane = onPlane && abs(pts[v, d] - plane) < tol
                for e in 1:3
                    onPlane = onPlane && pts[v, e] >= wb.lo[e] - tol && pts[v, e] <= wb.hi[e] + tol
                end
            end
            onPlane && return wb.marker
        end
    end
    return 0
end

# Return the boxes of the bodies on a wall, with their markers. The list also holds every extruded body,
# because such a body reaches from the box face 5 to the box face 6. It is empty for a mesh with no such body.
function _wall_bodies3(obstacles)
    out = NamedTuple[]
    for obs in obstacles
        extruded = hasproperty(obs, :extruded_length)
        hasproperty(obs, :wall) || extruded || continue
        # A face of a round body has vertices on the rim, so the test uses the box that holds the body.
        half = hasproperty(obs, :half_extents) ? collect(obs.half_extents) : fill(Float64(obs.radius), 3)
        push!(out, (lo = collect(obs.center) .- half, hi = collect(obs.center) .+ half, marker = obs.marker,
                    round = extruded || obs.shape != "box"))
    end
    return out
end

# Find the boundary faces of a mesh of tetrahedra. A boundary face belongs
# to one cell. Return faceVerts, an (nFaces, 3) array of vertex numbers, and
# faceCell, the cell of each face. The three vertices of a face go around
# the face so that the right-hand normal points out of the cell. The faces
# are in the order of their cells, and then of the local face (_face3).
#
# Method: the key of a face is the pair of its two higher vertices, packed
# in one integer. A face goes into the bucket of its lowest vertex. The
# function sorts each bucket. A face is a boundary face when its key occurs
# once in its bucket. The vertex numbers must be less than 2^31.
#
# The function stops when a face belongs to more than two cells. The sorted
# buckets show this: the key of such a face is there three times or more.
# It also stops when the two cells of a face lie on the same side of it. Each
# of the two cells adds its side to the place of the face, and the sum must be 0.
function _boundary_faces3(cells::Matrix{Int}, pts::Matrix{Float64})
    nC = size(cells, 1)
    nV = nC == 0 ? 0 : maximum(cells)
    # The face keys pack two vertex numbers in one integer, each below 2^31.
    nV < 2^31 || error("the mesh has $nV vertices. The face keys allow fewer than 2^31 vertices")
    start = zeros(Int, nV + 1)
    for f in 1:4
        fv = _face3(f)
        for c in 1:nC
            a = cells[c, fv[1]]; b = cells[c, fv[2]]; d = cells[c, fv[3]]
            start[min(a, min(b, d)) + 1] += 1
        end
    end
    start[1] = 1
    for v in 1:nV
        start[v + 1] += start[v]
    end
    slot = start[1:nV]
    skeys = Vector{Int}(undef, 4 * nC)
    for f in 1:4
        fv = _face3(f)
        for c in 1:nC
            a = cells[c, fv[1]]; b = cells[c, fv[2]]; d = cells[c, fv[3]]
            lo = min(a, min(b, d)); hi = max(a, max(b, d)); mid = a + b + d - lo - hi
            skeys[slot[lo]] = (mid << 32) | hi
            slot[lo] += 1
        end
    end
    nShared = 0
    shared = Int[]      # The vertices of the first face with more than two cells.
    for v in 1:nV
        first = start[v]; last = start[v + 1] - 1
        first < last && sort!(view(skeys, first:last))
        for i in first:last - 2
            # Count each face once, at the first of its keys.
            if skeys[i] == skeys[i + 2] && (i == first || skeys[i - 1] != skeys[i])
                nShared += 1
                nShared == 1 && (shared = [v, skeys[i] >> 32, skeys[i] & 0xffffffff])
            end
        end
    end
    nShared == 0 || _stop_shared_facets(pts, shared, nShared, "face")
    boundCell = Int[]
    boundLocal = Int[]
    sides = zeros(Int8, 4 * nC)     # The sum of the sides of the two cells of a face.
    for c in 1:nC, f in 1:4
        fv = _face3(f)
        a = cells[c, fv[1]]; b = cells[c, fv[2]]; d = cells[c, fv[3]]
        lo = min(a, min(b, d)); hi = max(a, max(b, d)); mid = a + b + d - lo - hi
        # Binary search for the first key that is not below the face key, then
        # count the keys that are equal to it. The face is on the boundary
        # when the key is there once.
        key = (mid << 32) | hi
        i0 = start[lo]; i1 = start[lo + 1]
        while i0 < i1
            im = (i0 + i1) >> 1
            if skeys[im] < key
                i0 = im + 1
            else
                i1 = im
            end
        end
        if i0 + 1 == start[lo + 1] || skeys[i0 + 1] != key
            push!(boundCell, c)
            push!(boundLocal, f)
        else
            # Both cells take the vertices in the order lo, mid, hi, so they use the same plane.
            sides[i0] += _face_side(pts, lo, mid, hi, cells[c, f])
        end
    end
    nFold = count(!=(0), sides)
    if nFold > 0
        i = findfirst(!=(0), sides)
        v = searchsortedlast(start, i)      # The bucket that holds the place i.
        _stop_folded_facets(pts, [v, skeys[i] >> 32, skeys[i] & 0xffffffff], nFold, "face")
    end
    nB = length(boundCell)
    faceVerts = Matrix{Int}(undef, nB, 3)
    for i in 1:nB
        c = boundCell[i]; f = boundLocal[i]
        fv = _face3(f)
        p = cells[c, fv[1]]; q = cells[c, fv[2]]; r = cells[c, fv[3]]
        s = cells[c, f]
        # The normal of (p, q, r) must point away from the opposite vertex s.
        ux = pts[q, 1] - pts[p, 1]; uy = pts[q, 2] - pts[p, 2]; uz = pts[q, 3] - pts[p, 3]
        vx = pts[r, 1] - pts[p, 1]; vy = pts[r, 2] - pts[p, 2]; vz = pts[r, 3] - pts[p, 3]
        away = (uy * vz - uz * vy) * (pts[p, 1] - pts[s, 1]) +
               (uz * vx - ux * vz) * (pts[p, 2] - pts[s, 2]) +
               (ux * vy - uy * vx) * (pts[p, 3] - pts[s, 3])
        if away < 0.0
            q, r = r, q
        end
        faceVerts[i, 1] = p; faceVerts[i, 2] = q; faceVerts[i, 3] = r
    end
    return faceVerts, boundCell
end

# Return the marker of each boundary face, and the number of faces that
# have no marker. The rule is the rule of _boundary_face_marker3.
function _boundary_face_markers3(pts::Matrix{Float64}, ptMk::Vector{Int32}, box, faceVerts::Matrix{Int}, step = nothing, wallBodies = ())
    nB = size(faceVerts, 1)
    faceMk = zeros(Int32, nB)
    nNone = 0
    for i in 1:nB
        mk = _boundary_face_marker3(pts, ptMk, box, faceVerts[i, 1], faceVerts[i, 2], faceVerts[i, 3], step, wallBodies)
        faceMk[i] = Int32(mk)
        mk == 0 && (nNone += 1)
    end
    return faceMk, nNone
end

# Refine a 3-D result record one time. The record must hold edges and c2e.
# Return the fine record and a NamedTuple with the two parent arrays. The
# argument fixedDiagonal is 0 for the max-min rule. The values 1, 2 and 3
# force one diagonal for every cell. The marker of a midpoint is the lowest
# marker of the boundary faces that contain its edge. A boundary face has
# one cell.
function _refine_mesh3(res, fixedDiagonal::Int = 0, project::Bool = false)
    pts = res.pts::Matrix{Float64}
    cells = res.cells::Matrix{Int}
    ptMk = res.ptMk::Vector{Int32}
    edges = res.edges::Matrix{Int}
    c2e = res.c2e::Matrix{Int}
    nV = size(pts, 1)
    nC = size(cells, 1)
    nE = size(edges, 1)
    nF = nV + nE
    0 <= fixedDiagonal <= 3 || error("fixedDiagonal must be 0, 1, 2 or 3")

    ptsF = zeros(Float64, nF, 3)
    ptsF[1:nV, :] = pts
    edge_midpoint_kernel(pts, edges, nV, nE, 3, ptsF)
    ptsStraight = project ? copy(ptsF) : ptsF
    project && _project_midpoints!(ptsF, res, edges, nV, nE, 3)

    # Choose the diagonal of each cell. The midpoints are known, so the
    # shape of every candidate child can be measured.
    bey = _bey_table()
    dgSel = fill(max(fixedDiagonal, 1), nC)
    if fixedDiagonal == 0
        cand = zeros(Int, 8 * nC, 4)
        dgTry = zeros(Int, nC)
        eta = [zeros(Float64, 8 * nC) for _ in 1:3]
        for dg in 1:3
            fill!(dgTry, dg)
            refine_tets_3d_kernel(cells, c2e, bey, dgTry, nV, nC, cand)
            tet_shape_kernel(cand, ptsF, 8 * nC, eta[dg])
        end
        diagonal_choice_kernel(eta[1], eta[2], eta[3], nC, dgSel)
    end

    cellsF = zeros(Int, 8 * nC, 4)
    refine_tets_3d_kernel(cells, c2e, bey, dgSel, nV, nC, cellsF)
    meas = zeros(Float64, 8 * nC)
    signed_measure_3d_kernel(cellsF, ptsF, 8 * nC, meas)
    if project
        measStraight = zeros(Float64, 8 * nC)
        signed_measure_3d_kernel(cellsF, ptsStraight, 8 * nC, measStraight)
        _damp_flipped_children3!(ptsF, ptsStraight, cellsF, nV, meas, measStraight)
        _check_projected_children(meas, measStraight, 3)
    end
    fix_orientation_kernel(meas, 8 * nC, 4, cellsF)

    # Markers of the midpoints.
    nbr = _cell_neighbors3(cells)
    localEdge = zeros(Int, 4, 4)
    for (li, (p, q)) in enumerate(_tet_local_edges())
        localEdge[p, q] = li
        localEdge[q, p] = li
    end
    ptMkF = zeros(Int32, nF)
    ptMkF[1:nV] = ptMk
    nNoMarker = 0
    firstBad = zeros(Float64, 3, 3)
    wallBodies = _wall_bodies3(res.obstacles)
    # In an extruded mesh, the markers of the z faces give way to all other markers.
    extruded = hasproperty(res, :extruded)
    weak(x) = extruded && (x == 5 || x == 6)
    for c in 1:nC, f in 1:4
        nbr[c, f] == 0 || continue
        fv = _face3(f)
        mk = _boundary_face_marker3(pts, ptMk, res.boxSize, cells[c, fv[1]], cells[c, fv[2]], cells[c, fv[3]], res.step, wallBodies)
        if mk == 0
            nNoMarker += 1
            nNoMarker == 1 && (firstBad = [pts[cells[c, fv[r]], d] for r in 1:3, d in 1:3])
            continue
        end
        for (p, q) in ((fv[1], fv[2]), (fv[1], fv[3]), (fv[2], fv[3]))
            m = nV + c2e[c, localEdge[p, q]] + 1
            cur = Int(ptMkF[m])
            if cur == 0 || (weak(cur) && !weak(mk))
                ptMkF[m] = Int32(mk)
            elseif !weak(mk) || weak(cur)
                ptMkF[m] = Int32(min(cur, mk))
            end
        end
    end
    nNoMarker == 0 || error("hierarchy: $nNoMarker boundary faces have no marker. The marker rule found neither an obstacle nor a box side. The first one has its vertices at $(firstBad[1, :]), $(firstBad[2, :]), $(firstBad[3, :]).")

    edgesF, c2eF = _build_edge_registry(cellsF, 3)
    resF = merge(res, (pts = ptsF, cells = cellsF, ptMk = ptMkF, edges = edgesF, c2e = c2eF, info = nothing))
    parents = (vertexParents = _vertex_parents(edges, nV), cellParent = _cell_parents(nC, 8))
    return resF, parents
end

# Return the exact volume of the obstacles and the share that the mesh
# captures. The share is the volume that the mesh removes from the box,
# divided by the exact obstacle volume. A rectangle or a box gives 1. A
# circle or a sphere gives less than 1, because the mesh holds a polygon
# or a polyhedron inside the shape. The record fields follow
# _obstacle_record2 and _obstacle_record3.
function _obstacle_capture(obstacles, box::Tuple, dim::Int, totalVolume::Float64, step = nothing)
    exact = 0.0
    for obs in obstacles
        # An extruded 2-D shape has the volume of its area times its length.
        span = hasproperty(obs, :extruded_length) ? obs.extruded_length : 1.0
        if obs.shape == "circle"
            # A circle on a wall is a half disk.
            exact += (hasproperty(obs, :wall) ? 0.5 : 1.0) * pi * obs.radius^2 * span
        elseif obs.shape in _polygon_shapes_2d()
            exact += 0.5 * abs(_polygon_area2x(collect(Float64, obs.outline.x), collect(Float64, obs.outline.y))) * span
        elseif obs.shape == "sphere"
            exact += 4.0 / 3.0 * pi * obs.radius^3
        elseif obs.shape == "cylinder"
            exact += pi * obs.radius^2 * 2.0 * obs.half_length
        elseif obs.shape == "ellipsoid"
            exact += 4.0 / 3.0 * pi * prod(obs.half_extents)
        else
            exact += 2.0^dim * prod(obs.half_extents)
        end
    end
    boxVolume = prod(box[1:dim])
    # The step removes a block from the box. The block spans the full width.
    step === nothing || (boxVolume -= step.length * step.height * (dim == 3 ? box[3] : 1.0))
    return exact, (boxVolume - totalVolume) / exact
end

# Return the markers of the step floor and of the step face for a mesh of
# dimension dim. They continue the numbering of the box sides: 5 and 6 in
# 2-D, 7 and 8 in 3-D.
function _step_markers(dim::Int)
    return (2 * dim + 1, 2 * dim + 2)
end

# Return the mesh types that accept the key step.
function _step_types()
    return ("gridsplit", "kuhn", "triangle", "tetra")
end

# Check the config value of the key step. Return nothing when the key is
# absent. Otherwise return a NamedTuple with the fields length and height.
# The step is the block [0, length] x [0, height] of the box. In 3-D the
# block spans the full width.
function _resolve_step(raw, box::Tuple)
    raw === nothing && return nothing
    raw isa AbstractDict || error("'step' must be a mapping with the keys length and height")
    known = ("length", "height")
    for k in keys(raw)
        k in known || error("step: unknown key '$k'. Valid keys: $(join(known, ", "))")
    end
    for k in known
        haskey(raw, k) || error("step: '$k' is required")
        v = raw[k]
        (v isa Real && !(v isa Bool)) || error("step['$k'] must be a number, got $(repr(v))")
    end
    xs = Float64(raw["length"])
    h = Float64(raw["height"])
    (xs > 0 && xs < box[1]) || error("step['length'] must be greater than 0 and less than box_length[1] ($(box[1])), got $xs")
    (h > 0 && h < box[2]) || error("step['height'] must be greater than 0 and less than box_length[2] ($(box[2])), got $h")
    return (length = xs, height = h)
end

# Check the config value of the key hierarchy. Return nothing when the
# key is absent. Otherwise return a NamedTuple with the fields levels,
# boundary, maxCells and firstHeightAt.
function _resolve_hierarchy_options(raw)
    raw === nothing && return nothing
    raw isa AbstractDict || error("'hierarchy' must be a mapping")
    known = ("levels", "boundary", "max_cells", "first_height_at")
    for k in keys(raw)
        k in known || error("hierarchy: unknown key '$k'. Valid keys: $(join(known, ", "))")
    end
    haskey(raw, "levels") || error("hierarchy: 'levels' is required")
    whole(v) = v isa Integer && !(v isa Bool)
    levels = raw["levels"]
    (whole(levels) && levels >= 1) || error("hierarchy['levels'] must be a whole number, 1 or more, got $(repr(levels))")
    boundary = get(raw, "boundary", "frozen")
    boundary in ("frozen", "projected") || error("hierarchy['boundary'] must be 'frozen' or 'projected', got $(repr(boundary))")
    maxCells = get(raw, "max_cells", 100000000)
    (whole(maxCells) && maxCells >= 1) || error("hierarchy['max_cells'] must be a whole number, 1 or more, got $(repr(maxCells))")
    maxCells <= 2^31 - 1 || error("hierarchy['max_cells'] must be below 2^31, got $maxCells. The indices of the cells have 32 bits in some arrays.")
    firstAt = get(raw, "first_height_at", "finest")
    firstAt in ("finest", "coarsest") || error("hierarchy['first_height_at'] must be 'finest' or 'coarsest', got $(repr(firstAt))")
    return (levels = Int(levels), boundary = String(boundary), maxCells = Int(maxCells), firstHeightAt = String(firstAt),
            firstHeightAtGiven = haskey(raw, "first_height_at"))
end

# ── Config check ─────────────────────────────────────────────────────────
#
# This function needs no package. It takes the Dict that the YAML reader
# gives. It sets the defaults, checks every key against the mesh type,
# and changes the values to Tuples. It returns the same Dict.

# Return a short text with the valid values of mesh_type.
function _mesh_type_list()
    return join(_mesh_types(), ", ")
end

function _check_config(cfg)
    cfg isa AbstractDict || error("the config must be a YAML mapping")
    cfg isa Dict || (cfg = Dict{Any,Any}(cfg))
    rawLayers = nothing

    # ---- Mesh type.
    mt = get(cfg, "mesh_type", nothing)
    if mt === nothing
        if haskey(cfg, "mesh_options")
            error("'mesh_options' is present but 'mesh_type' is not set. " *
                  "Set mesh_type to one of $(_mesh_type_list()).")
        end
        mt = "gridsplit"
    end
    if !(mt isa AbstractString) || !(mt in _mesh_types())
        error("mesh_type must be one of $(_mesh_type_list()), got '$mt'")
    end
    dim = (mt == "kuhn" || mt == "tetra") ? 3 : 2
    structured = mt in _structured_types()

    # ---- The mode of the derivative file. The default is the adjoint.
    dm = get(cfg, "diff_mode", "adjoint")
    if !(dm isa AbstractString) || !(dm in _diff_modes())
        error("diff_mode must be one of $(join(_diff_modes(), ", ")), got '$dm'")
    end
    cfg["diff_mode"] = dm

    # ---- The GPU backend. No value means that no GPU code is made.
    gb = get(cfg, "gpu_backend", nothing)
    if gb !== nothing && (!(gb isa AbstractString) || !(gb in _gpu_backends()))
        error("gpu_backend must be one of $(join(_gpu_backends(), ", ")), got '$gb'")
    end
    cfg["gpu_backend"] = gb === nothing ? nothing : String(gb)

    # ---- The compression level of the HDF5 file. 0 means no compression.
    # A level above 0 turns on the shuffle filter too (see tools/hdf5_compression.md).
    hd = get(cfg, "hdf5_deflate", 2)
    if !(hd isa Integer) || hd isa Bool || hd < 0 || hd > 9
        error("hdf5_deflate must be an integer from 0 to 9, got '$hd'")
    end
    cfg["hdf5_deflate"] = Int(hd)

    # ---- Keys that no type accepts, and keys that one family rejects.
    haskey(cfg, "gmsh_options") &&
        error("'gmsh_options' is not valid for mesh_type='$mt'. This file does not use Gmsh.")
    if structured
        haskey(cfg, "mesh_options") &&
            error("'mesh_options' is not valid for mesh_type='$mt'")
        obs = get(cfg, "obstacles", nothing)
        if obs !== nothing && !isempty(obs)
            error("'obstacles' is not valid for mesh_type='$mt'. A structured grid has no obstacles.")
        end
        if mt == "equilateral"
            for key in ("diagonal", "stretching_ratio", "stretching_symmetric", "stretching_first_height")
                haskey(cfg, key) && error("'$key' is not valid for mesh_type='$mt'")
            end
        end
        if haskey(cfg, "boundary_layers")
            error("'boundary_layers' is not valid for mesh_type='$mt'. Use 'stretching_first_height' for a grid.")
        end
    else
        for key in ("n_divisions", "diagonal", "stretching_ratio", "stretching_symmetric", "stretching_first_height")
            haskey(cfg, key) && error("'$key' is not valid for mesh_type='$mt'")
        end
        haskey(cfg, "mesh_options") ||
            error("'mesh_options' is required for mesh_type='$mt'. It needs at least 'mesh_size'.")
        rawLayers = get(cfg, "boundary_layers", nothing)
        cfg["boundary_layers"] = _resolve_boundary_layers(rawLayers)
    end

    # ---- Required keys and defaults.
    haskey(cfg, "box_length") || error("'box_length' is required")
    haskey(cfg, "periodic") || (cfg["periodic"] = fill(false, dim))
    (!haskey(cfg, "obstacles") || cfg["obstacles"] === nothing) && (cfg["obstacles"] = [])
    if structured
        haskey(cfg, "n_divisions") || error("'n_divisions' is required for mesh_type='$mt'")
    end
    keysToMeasure = structured ? ("box_length", "periodic", "n_divisions") : ("box_length", "periodic")
    for key in keysToMeasure
        if length(cfg[key]) != dim
            error("'$key' needs $dim entries for mesh_type='$mt'")
        end
    end
    if mt == "gridsplit" || mt == "kuhn"
        haskey(cfg, "diagonal") || (cfg["diagonal"] = mt == "gridsplit" ? "backslash" : "main")
        haskey(cfg, "stretching_ratio") || (cfg["stretching_ratio"] = fill(1.0, dim))
        haskey(cfg, "stretching_symmetric") || (cfg["stretching_symmetric"] = fill(false, dim))
        if length(cfg["stretching_ratio"]) != dim || length(cfg["stretching_symmetric"]) != dim
            error("'stretching_ratio' and 'stretching_symmetric' need $dim entries")
        end
        all(r -> r isa Real && r > 0, cfg["stretching_ratio"]) ||
            error("'stretching_ratio' needs positive numbers, the ratio between consecutive cell widths")
        haskey(cfg, "stretching_first_height") && _resolve_first_height!(cfg, dim)
    end

    # ---- Convert the values.
    cfg["box_length"] = Tuple(Float64.(cfg["box_length"]))
    cfg["periodic"] = Tuple(Bool.(cfg["periodic"]))
    if structured
        cfg["n_divisions"] = Tuple(Int.(cfg["n_divisions"]))
    elseif mt == "triangle"
        cfg["mesh_options"] = _resolve_mesh_options2(cfg["mesh_options"])
    else
        cfg["mesh_options"] = _resolve_mesh_options3(cfg["mesh_options"])
    end
    step = _resolve_step(get(cfg, "step", nothing), cfg["box_length"])
    if step !== nothing
        mt == "equilateral" && error("'step' is not valid for mesh_type='equilateral'. The rows of this mesh are offset, so a step edge cannot follow them.")
        (cfg["periodic"][1] || cfg["periodic"][2]) && error("'step' needs periodic false along x and y. The inlet and the outlet have different heights.")
        mt in _step_types() || error("'step' is not available for mesh_type='$mt' yet.")
    end
    cfg["step"] = step
    cfg["hierarchy"] = _resolve_hierarchy_options(get(cfg, "hierarchy", nothing))
    if cfg["hierarchy"] !== nothing
        H = cfg["hierarchy"]
        if isempty(get(cfg, "boundary_layers", NamedTuple[]))
            H.firstHeightAtGiven && error("hierarchy: 'first_height_at' needs the key 'boundary_layers'")
        elseif H.firstHeightAt == "finest" && H.levels > 1
            # Red refinement halves the layer heights. Level 0 holds 2^(levels - 1) times the first height.
            cfg["boundary_layers"] = _resolve_boundary_layers(rawLayers, 2.0^(H.levels - 1))
        end
    end
    # ---- Extrusion. A config without the key stays without it.
    if get(cfg, "extrude", nothing) !== nothing
        dim == 2 || error("'extrude' is not valid for mesh_type='$mt'. It makes a 3-D mesh from a 2-D mesh.")
        cfg["extrude"] = _resolve_extrude(cfg["extrude"])
        cfg["hierarchy"] !== nothing && cfg["hierarchy"].boundary == "projected" &&
            error("hierarchy: 'boundary: projected' does not work with 'extrude' yet. Use frozen.")
    else
        delete!(cfg, "extrude")
    end
    # ---- Size boxes. A config without the key stays without it.
    boxes = nothing
    if get(cfg, "size_boxes", nothing) !== nothing
        structured && error("'size_boxes' is not valid for mesh_type='$mt'. A structured grid has no mesher.")
        boxes = _resolve_size_boxes(cfg["size_boxes"], cfg["box_length"])
    end
    if boxes === nothing
        delete!(cfg, "size_boxes")
    else
        cfg["size_boxes"] = boxes
    end
    cfg["mesh_type"] = mt
    cfg["dim"] = dim
    return cfg
end

# ── Periodicity ───────────────────────────────────────────────────────────
#
# These functions use coordinates, not indices. They find the pairs of
# boundary vertices that lie on opposite box sides or faces. The vertex
# array has 3 columns for every mesh type. A 2-D mesh has a zero z column.

# Find the pairs of vertices on opposite sides of the box. Return a Dict
# from the axis name to an array of 0-based vertex pairs. The function
# puts the vertices of the high side into a hash table. The key is the
# pair of the other two coordinates, rounded to the match tolerance.
# Then the function looks up each vertex of the low side in the 9 nearest
# keys. The time is proportional to the number of vertices. The result
# equals the result of a search over all vertices. Two points that are
# closer than matchTol have keys that differ by 1 at most.
function _periodic_pairs(logBuf::IOBuffer, pts::Matrix{Float64}, box::Tuple, periodic::Tuple; bndTol = 1e-9, matchTol = 1e-7)
    pairs = Dict{String,Matrix{Int}}()
    for d in 1:length(periodic)
        periodic[d] || continue
        L, dname = box[d], _dirs()[d]
        other = [k for k in 1:size(pts, 2) if k != d]
        lo = [i for i in 1:size(pts, 1) if abs(pts[i, d]) < bndTol]
        hi = [i for i in 1:size(pts, 1) if abs(pts[i, d] - L) < bndTol]
        if isempty(lo) || isempty(hi)
            _log(logBuf, "  [warn] periodic_$dname: no boundary vertices found")
            pairs[dname] = zeros(Int, 0, 2)
            continue
        end
        length(lo) != length(hi) && _log(logBuf, "  [warn] periodic_$dname: $(length(lo)) lo vs $(length(hi)) hi vertices")
        table = Dict{Tuple{Int,Int},Vector{Int}}()
        for vj in hi
            key = (round(Int, pts[vj, other[1]] / matchTol), round(Int, pts[vj, other[2]] / matchTol))
            push!(get!(table, key, Int[]), vj)
        end
        matched = Tuple{Int,Int}[]
        nMiss = 0
        for vi in lo
            k1 = round(Int, pts[vi, other[1]] / matchTol)
            k2 = round(Int, pts[vi, other[2]] / matchTol)
            bestJ, bestD = 0, Inf
            for d1 in -1:1, d2 in -1:1
                for vj in get(table, (k1 + d1, k2 + d2), Int[])
                    dist = hypot(pts[vi, other[1]] - pts[vj, other[1]], pts[vi, other[2]] - pts[vj, other[2]])
                    dist < bestD && (bestD = dist; bestJ = vj)
                end
            end
            bestD < matchTol ? push!(matched, (vi - 1, bestJ - 1)) : (nMiss += 1)
        end
        pairs[dname] = isempty(matched) ? zeros(Int, 0, 2) :
            reduce(vcat, [reshape([a, b], 1, 2) for (a, b) in matched])
        status = "$(length(matched)) pairs" * (nMiss > 0 ? ", $nMiss unmatched" : "")
        _log(logBuf, "  periodic_$dname: $status")
    end
    return pairs
end
function _periodic_groups(perPairs::Dict{String,Matrix{Int}})
    parent = Dict{Int,Int}()
    function find(x::Int)
        haskey(parent, x) || (parent[x] = x)
        root = x
        while parent[root] != root
            root = parent[root]
        end
        while parent[x] != root
            parent[x], x = root, parent[x]
        end
        return root
    end
    for arr in values(perPairs), r in 1:size(arr, 1)
        ra, rb = find(arr[r, 1]), find(arr[r, 2])
        ra != rb && (parent[rb] = ra)
    end
    groups = Dict{Int,Vector{Int}}()
    for v in keys(parent)
        push!(get!(groups, find(v), Int[]), v)
    end
    return groups
end

function _all_periodic_pairs(perPairs::Dict{String,Matrix{Int}})
    groups = _periodic_groups(perPairs)
    allPairs = Tuple{Int,Int}[]
    for members in values(groups)
        length(members) < 2 && continue
        s = sort(members)
        for i in 1:length(s)-1, j in (i+1):length(s)
            push!(allPairs, (s[i], s[j]))
        end
    end
    isempty(allPairs) && return zeros(Int, 0, 2)
    out = reduce(vcat, [reshape([a, b], 1, 2) for (a, b) in allPairs])
    return out[sortperm(1:size(out, 1), by = i -> (out[i, 1], out[i, 2])), :]
end

# Find the edges and the faces that map onto each other on the two sides
# of a periodic axis. Every number is 0-based. The argument perPairs is the
# result of _periodic_pairs. The argument edges is the edge array of the
# file, (nEdges, 2). The argument faceVerts holds the boundary faces of a
# 3-D mesh, (nFaces, 3), and has no rows in 2-D. The function returns two
# Dicts. Each one maps the axis name to an (nPairs, 2) array. A row is a
# pair (low side, high side). edgePairs holds row numbers of edges.
# facePairs holds row numbers of faceVerts. It is empty in 2-D. An edge or a face lies on a side
# when all of its vertices lie on it. Its image has the partner of each
# vertex. An edge or a face with no image gives a warning.
function _periodic_edge_face_pairs(logBuf::IOBuffer, nPts::Int, edges::Matrix{Int}, faceVerts::Matrix{Int}, perPairs::Dict{String,Matrix{Int}})
    edgePairs = Dict{String,Matrix{Int}}()
    facePairs = Dict{String,Matrix{Int}}()
    nE = size(edges, 1)
    nF = size(faceVerts, 1)
    for (dname, vp) in perPairs
        partner = fill(-1, nPts)
        isHigh = falses(nPts)
        for r in 1:size(vp, 1)
            partner[vp[r, 1] + 1] = vp[r, 2]
            isHigh[vp[r, 2] + 1] = true
        end
        # Edges. The key of an edge is its two vertices, the lower one first.
        highEdge = Dict{Int,Int}()
        for e in 1:nE
            a = edges[e, 1]; b = edges[e, 2]
            if isHigh[a + 1] && isHigh[b + 1]
                highEdge[(min(a, b) << 32) | max(a, b)] = e - 1
            end
        end
        eLow = Int[]; eHigh = Int[]; nMissE = 0
        for e in 1:nE
            pa = partner[edges[e, 1] + 1]; pb = partner[edges[e, 2] + 1]
            (pa >= 0 && pb >= 0) || continue
            img = get(highEdge, (min(pa, pb) << 32) | max(pa, pb), -1)
            if img >= 0
                push!(eLow, e - 1); push!(eHigh, img)
            else
                nMissE += 1
            end
        end
        edgePairs[dname] = isempty(eLow) ? zeros(Int, 0, 2) : hcat(eLow, eHigh)
        nMissE > 0 && _log(logBuf, "  [warn] periodic_$dname: $nMissE edges on the low side have no image")
        # Faces. The key of a face is its three vertices in increasing order.
        highFace = Dict{NTuple{3,Int},Int}()
        for i in 1:nF
            a = faceVerts[i, 1]; b = faceVerts[i, 2]; c = faceVerts[i, 3]
            if isHigh[a + 1] && isHigh[b + 1] && isHigh[c + 1]
                highFace[Tuple(sort([a, b, c]))] = i - 1
            end
        end
        fLow = Int[]; fHigh = Int[]; nMissF = 0
        for i in 1:nF
            pa = partner[faceVerts[i, 1] + 1]; pb = partner[faceVerts[i, 2] + 1]; pc = partner[faceVerts[i, 3] + 1]
            (pa >= 0 && pb >= 0 && pc >= 0) || continue
            img = get(highFace, Tuple(sort([pa, pb, pc])), -1)
            if img >= 0
                push!(fLow, i - 1); push!(fHigh, img)
            else
                nMissF += 1
            end
        end
        facePairs[dname] = isempty(fLow) ? zeros(Int, 0, 2) : hcat(fLow, fHigh)
        nMissF > 0 && _log(logBuf, "  [warn] periodic_$dname: $nMissF faces on the low side have no image")
        _log(logBuf, "  periodic_$dname: $(length(eLow)) edge pairs" * (nF > 0 ? ", $(length(fLow)) face pairs" : ""))
    end
    return edgePairs, facePairs
end

# Find the pairs of cells that touch each other across a periodic side. A
# row of the result for an axis belongs to the same row of the face pairs
# (3-D) or of the edge pairs (2-D). It holds the cell of the low side face
# or edge, then the cell of the high side one. Every number is 0-based. The
# argument faceCell holds the cell of each boundary face of a 3-D mesh.
# The argument c2e is the 0-based cell-to-edge array. A 2-D mesh takes the
# cell of a boundary edge from it, because a boundary edge is in one cell.
function _periodic_cell_pairs(dim::Int, nEdges::Int, c2e::Matrix{Int}, faceCell::Vector{Int},
                              edgePairs::Dict{String,Matrix{Int}}, facePairs::Dict{String,Matrix{Int}})
    cellPairs = Dict{String,Matrix{Int}}()
    if dim == 3
        for (dname, fp) in facePairs
            cellPairs[dname] = isempty(fp) ? zeros(Int, 0, 2) : hcat(faceCell[fp[:, 1] .+ 1], faceCell[fp[:, 2] .+ 1])
        end
    else
        edgeCell = fill(-1, nEdges)
        if any(!isempty, values(edgePairs))
            for c in 1:size(c2e, 1), k in 1:size(c2e, 2)
                edgeCell[c2e[c, k] + 1] = c - 1
            end
        end
        for (dname, ep) in edgePairs
            cellPairs[dname] = isempty(ep) ? zeros(Int, 0, 2) : hcat(edgeCell[ep[:, 1] .+ 1], edgeCell[ep[:, 2] .+ 1])
        end
    end
    return cellPairs
end

function _enforce_periodicity_vertex_field(vertexField::Vector{Float64}, perPairs::Dict{String,Matrix{Int}})
    groups = _periodic_groups(perPairs)
    isempty(groups) && return vertexField
    merged = copy(vertexField)
    for members in values(groups)
        total = sum(vertexField[v + 1] for v in members)
        for v in members
            merged[v + 1] = total
        end
    end
    return merged
end

# =====================================================================
# package-free part: ends
# =====================================================================

# ── Configuration ────────────────────────────────────────────────────────

# Read one YAML config. Set the defaults. Check the keys.
function load_config(path::AbstractString)
    return _check_config(YAML.load_file(path))
end

# ── HDF5 and XDMF output ──────────────────────────────────────────────────

# The compression level for the datasets. _write_level sets it from the key
# hdf5_deflate of the config. 0 gives no compression.
const _H5_DEFLATE = Ref(2)

# The largest chunk of a dataset in bytes. The tests set it to a small value.
const _H5_CHUNK_BYTES = Ref(2^28)

# Return the chunk dimensions of a dataset. HDF5 allows less than 4 GiB in
# a chunk. A chunk of 256 MiB or less is also fast to compress. A small
# dataset is one chunk. A large one is cut along its last Julia axis,
# which is the first axis of the HDF5 dataset. The argument dims is the
# size of the Julia array and elBytes is the size of one number. The
# argument maxBytes is the largest chunk.
function _chunk_dims(dims::Tuple, elBytes::Int, maxBytes::Int = _H5_CHUNK_BYTES[])
    rowBytes = elBytes
    for k in 1:length(dims) - 1
        rowBytes *= dims[k]
    end
    rows = max(1, min(dims[end], div(maxBytes, rowBytes)))
    return (dims[1:end - 1]..., rows)
end

# Write one dataset. Skip an empty array.
function _write_ds(loc, name::AbstractString, data)
    length(data) == 0 && return
    # Julia arrays are column-major and HDF5 datasets are row-major, so
    # HDF5.jl reverses the axes of what it writes. Reverse them here once
    # more. The dataset then has the shape (N, k) that XDMF, h5py and
    # ParaView expect, and _read_ds undoes it for the Julia kernels.
    out = ndims(data) >= 2 ? permutedims(data, ndims(data):-1:1) : data
    level = _H5_DEFLATE[]
    if level == 0
        d = create_dataset(loc, name, datatype(out), dataspace(out))
    else
        # The shuffle filter, then deflate. Shuffle puts the bytes of equal
        # weight together, so deflate packs the data better and not slower.
        d = create_dataset(loc, name, datatype(out), dataspace(out); chunk = _chunk_dims(size(out), sizeof(eltype(out))),
                           shuffle = (), deflate = level)
    end
    write(d, out)
end

# Read one dataset back as the Julia array that _write_ds got. A matrix
# has the shape (N, k) again. The axes are permuted once, at load time.
function _read_ds(loc, name::AbstractString)
    data = read(loc[name])
    return ndims(data) >= 2 ? permutedims(data, ndims(data):-1:1) : data
end

# Read one mesh file that either writer made. Return a NamedTuple with the
# arrays that the kernels use. A matrix has the shape (N, k). Every number
# of a vertex, cell or edge is 1-based, as in the kernels. The file keeps
# them 0-based. The fields are:
# dim, meshType, boxLength, schemaVersion: the scalar attributes.
# quality: a Dict of the quality attributes.
# pts: the points, (N, 3).
# cells: the vertices of each cell, (nCells, dim+1).
# edges: the vertices of each edge, (nEdges, 2).
# c2e: the edges of each cell, (nCells, 3 or 6).
# cellVol, vertexVol: the volumes. cvn: the vertex normals, (nCells, dim+1, 3).
# v2cOff, v2cIdx: the cells of vertex v are v2cIdx[v2cOff[v]:v2cOff[v+1]-1].
# ptMk: the vertex markers. edgeMk: the edge markers of a 2-D mesh, else nothing.
# faceVerts, faceCell, faceMk: the boundary faces of a 3-D mesh. They hold the
# vertices of each face, (nFaces, 3), with the normal pointing out. They also
# hold the cell and the marker of each face. They are nothing for a 2-D mesh
# and for a file of an older writer.
# periodic: one Bool per axis. perPairs: a Dict from x, y, z to a pair matrix.
# allPairs: all pairs, (nPairs, 2).
# perEdgePairs and allEdgePairs: the same for the edges (rows of edges).
# perFacePairs: a Dict from x, y, z to pairs of rows of faceVerts (3-D only).
# perCellPairs: a Dict from x, y, z to pairs of cells. Row r is the pair of
# cells of row r of perFacePairs (3-D) or of perEdgePairs (2-D).
# obstacles: a list of NamedTuples.
# hierarchy: nothing, or the fields level, nLevels, refinement, boundary,
# childrenPerCell, vertexParents and cellParent. The last two are nothing
# at level 0. Level 0 is the coarsest.
# The function stops with an error when schema_version is not 1.
function load_mesh(path::AbstractString)
    h5open(path, "r") do f
        a = attrs(f)
        haskey(a, "schema_version") || error("$path has no schema_version attribute. It is not a mesh file of this writer.")
        version = Int(a["schema_version"])
        version == 1 || error("$path has schema_version $version. load_mesh reads version 1 only.")
        dim = Int(a["dimension"])
        quality = Dict{String,Float64}()
        for key in ("min_angle_deg", "max_angle_deg", "min_dihedral_deg", "max_dihedral_deg", "max_radius_edge_ratio")
            haskey(a, key) && (quality[key] = Float64(a[key]))
        end
        for key in keys(a)
            (startswith(key, "outer_") || startswith(key, "layer_")) && (quality[key] = Float64(a[key]))
        end
        rd(g, name) = _read_ds(g, name)
        pts = rd(f, "points")
        cells = Int.(rd(f, "cell_to_vertex")) .+ 1
        edges = Int.(rd(f, "vertex_to_vertex")) .+ 1
        c2e = Int.(rd(f, "cell_to_edge")) .+ 1
        v2cOff = Int.(rd(f["vertex_to_cell"], "offsets")) .+ 1
        v2cIdx = Int.(rd(f["vertex_to_cell"], "indices")) .+ 1
        edgeMk = haskey(f, "boundary/edge_markers") ? rd(f["boundary"], "edge_markers") : nothing

        p = f["periodicity"]
        pa = attrs(p)
        periodic = Tuple(haskey(pa, "periodic_$d") && pa["periodic_$d"] != 0 for d in _dirs()[1:dim])
        perPairs = Dict{String,Matrix{Int}}()
        for d in _dirs()[1:dim]
            haskey(p, "$(d)_pairs") && (perPairs[d] = Int.(rd(p, "$(d)_pairs")) .+ 1)
        end
        allPairs = haskey(p, "all_pairs") ? Int.(rd(p, "all_pairs")) .+ 1 : zeros(Int, 0, 2)
        perEdgePairs = Dict{String,Matrix{Int}}()
        perFacePairs = Dict{String,Matrix{Int}}()
        perCellPairs = Dict{String,Matrix{Int}}()
        for d in _dirs()[1:dim]
            haskey(p, "$(d)_edge_pairs") && (perEdgePairs[d] = Int.(rd(p, "$(d)_edge_pairs")) .+ 1)
            haskey(p, "$(d)_face_pairs") && (perFacePairs[d] = Int.(rd(p, "$(d)_face_pairs")) .+ 1)
            haskey(p, "$(d)_cell_pairs") && (perCellPairs[d] = Int.(rd(p, "$(d)_cell_pairs")) .+ 1)
        end
        allEdgePairs = haskey(p, "all_edge_pairs") ? Int.(rd(p, "all_edge_pairs")) .+ 1 : zeros(Int, 0, 2)
        faceVerts = haskey(f, "boundary/face_vertices") ? Int.(rd(f["boundary"], "face_vertices")) .+ 1 : nothing
        faceCell = haskey(f, "boundary/face_cell") ? Int.(rd(f["boundary"], "face_cell")) .+ 1 : nothing
        faceMk = haskey(f, "boundary/face_markers") ? rd(f["boundary"], "face_markers") : nothing

        obstacles = NamedTuple[]
        if haskey(f, "obstacles")
            o = f["obstacles"]
            for i in 0:Int(attrs(o)["count"]) - 1
                og = o["obstacle_$i"]
                oa = attrs(og)
                shape = String(oa["shape"])
                extent = haskey(oa, "radius") ? Float64(oa["radius"]) : Float64.(oa["half_extents"])
                record = (shape = shape, marker = Int(oa["marker"]), center = Float64.(oa["center"]), extent = extent)
                haskey(oa, "extruded_length") &&
                    (record = merge(record, (extrudedLength = Float64(oa["extruded_length"]),)))
                push!(obstacles, record)
            end
        end
        step = nothing
        if haskey(f, "domain")
            da = attrs(f["domain"])
            step = (length = Float64(da["step_length"]), height = Float64(da["step_height"]))
        end
        hierarchy = nothing
        if haskey(f, "hierarchy")
            h = f["hierarchy"]
            ha = attrs(h)
            level = Int(ha["level"])
            hierarchy = (level = level, nLevels = Int(ha["n_levels"]), refinement = String(ha["refinement"]),
                         boundary = String(ha["boundary"]), childrenPerCell = Int(ha["children_per_cell"]),
                         vertexParents = level > 0 ? Int.(rd(h, "fine_vertex_parents")) .+ 1 : nothing,
                         cellParent = level > 0 ? Int.(rd(h, "cell_parent")) .+ 1 : nothing)
        end
        layers = nothing
        if haskey(f, "layers")
            lg = f["layers"]
            la = attrs(lg)
            kindL = String(la["kind"])
            grid = kindL == "grid_first_height"
            records = nothing
            if !grid
                records = NamedTuple[]
                for i in 1:Int(la["n_records"])
                    ra = attrs(lg["record_$(i - 1)"])
                    push!(records, (walls = Int.(ra["walls"]), firstHeight = Float64(ra["first_height"]),
                                    firstHeightGiven = haskey(ra, "first_height_given") ? Float64(ra["first_height_given"]) : Float64(ra["first_height"]),
                                    growth = Float64(ra["growth"]), growthGiven = Float64(ra["growth_given"]),
                                    nLayers = Int(ra["n_layers"]), thickness = Float64(ra["thickness"]),
                                    topSize = haskey(ra, "top_size") ? Float64(ra["top_size"]) : nothing))
                end
            end
            layers = (kind = kindL,
                      firstHeight = grid ? Float64.(la["first_height"]) : nothing,
                      ratio = grid ? Float64.(la["stretching_ratio"]) : nothing,
                      symmetric = grid ? Int.(la["stretching_symmetric"]) : nothing,
                      wallMarkers = grid ? Int.(la["wall_markers"]) : nothing,
                      records = records, maxColumnRatio = grid ? nothing : Float64(la["max_column_ratio"]),
                      cellLayer = grid ? nothing : rd(lg, "cell_layer"),
                      wallDistance = rd(lg, "wall_distance"), wallDistanceCell = rd(lg, "wall_distance_cell"))
        end
        return (dim = dim, meshType = String(a["mesh_type"]), boxLength = Float64.(a["box_length"]),
                schemaVersion = version, quality = quality,
                pts = pts, cells = cells, edges = edges, c2e = c2e,
                cellVol = rd(f, "cell_vol"), cvn = rd(f, "cell_vertex_normal"), vertexVol = rd(f, "vertex_vol"),
                v2cOff = v2cOff, v2cIdx = v2cIdx, ptMk = rd(f["boundary"], "point_markers"), edgeMk = edgeMk,
                faceVerts = faceVerts, faceCell = faceCell, faceMk = faceMk,
                periodic = periodic, perPairs = perPairs, allPairs = allPairs,
                perEdgePairs = perEdgePairs, allEdgePairs = allEdgePairs, perFacePairs = perFacePairs,
                perCellPairs = perCellPairs,
                obstacles = obstacles, layers = layers,
                hierarchy = hierarchy, step = step)
    end
end

# Read all levels of a hierarchy that main wrote. The argument is the path
# of the YAML config, as for main. The function returns a vector of the
# load_mesh results, with level 0 (the coarsest) first. It stops with an
# error when a level file is missing or does not belong to the hierarchy.
function load_hierarchy(yamlPath::AbstractString)
    stem = replace(yamlPath, r"\.ya?ml$" => "")
    file0 = "$(stem)_L0.h5"
    isfile(file0) || error("$file0 not found. Run writer.jl on a config with the key hierarchy first.")
    m0 = load_mesh(file0)
    m0.hierarchy === nothing && error("$file0 has no hierarchy group.")
    nLevels = m0.hierarchy.nLevels
    levels = NamedTuple[m0]
    for k in 1:nLevels - 1
        file = "$(stem)_L$k.h5"
        isfile(file) || error("$file not found. The hierarchy has $nLevels levels.")
        m = load_mesh(file)
        if m.hierarchy === nothing || m.hierarchy.level != k || m.hierarchy.nLevels != nLevels
            error("$file does not belong to the hierarchy of $file0.")
        end
        push!(levels, m)
    end
    return levels
end

# Return the value of the HDF5 attribute mesh_type. It names the cell
# type: triangle for every 2-D mesh and tetra for
# every 3-D mesh. The config key mesh_type records how the mesh was made.
# An extruded mesh has a 2-D mesh_type and the dimension 3.
function _h5_mesh_type(dim::Int)
    return dim == 3 ? "tetra" : "triangle"
end

# Return the name of the top XDMF grid. It is the same for every mesh
# type.
function _xdmf_grid_name(meshType::AbstractString)
    return "MeshCollection"
end

# Format a number with 6 significant digits, for log lines.
function _g6(x::Float64)
    return string(round(x; sigdigits = 6))
end

# Compute the quality figures of the mesh. Return a dictionary of
# attribute names and values. A 2-D mesh gets the smallest and the largest
# triangle angle. A 3-D mesh gets the smallest and the largest dihedral
# angle and the largest radius-edge ratio. The angles are in degrees.
function _cell_quality(cells::Matrix{Int}, pts3d::Matrix{Float64}, dim::Int)
    nCells = size(cells, 1)
    q = Dict{String,Float64}()
    if dim == 2
        minAng = zeros(Float64, nCells)
        maxAng = zeros(Float64, nCells)
        triangle_angle_kernel(cells, pts3d, nCells, minAng, maxAng)
        q["min_angle_deg"] = minimum(minAng)
        q["max_angle_deg"] = maximum(maxAng)
    else
        # The dihedral kernel works in radians. The radius-edge ratio comes
        # from the circumcenter kernel and the quality kernel.
        minD = zeros(Float64, nCells)
        maxD = zeros(Float64, nCells)
        tet_dihedral_kernel(cells, pts3d, nCells, minD, maxD)
        ids = collect(1:nCells)
        vx = pts3d[:, 1]; vy = pts3d[:, 2]; vz = pts3d[:, 3]
        ccx = zeros(Float64, nCells); ccy = zeros(Float64, nCells); ccz = zeros(Float64, nCells)
        ccR = zeros(Float64, nCells)
        cell_circumcenter_3d_kernel(cells, vx, vy, vz, ids, nCells, ccx, ccy, ccz, ccR)
        hAt = ones(Float64, nCells)
        ratio = zeros(Float64, nCells)
        sizeRatio = zeros(Float64, nCells)
        cell_quality_3d_kernel(cells, vx, vy, vz, ids, nCells, ccR, hAt, ratio, sizeRatio)
        q["min_dihedral_deg"] = rad2deg(minimum(minD))
        q["max_dihedral_deg"] = rad2deg(maximum(maxD))
        q["max_radius_edge_ratio"] = maximum(ratio)
    end
    return q
end

# Write one mesh with all its arrays to one HDF5 file.
function write_hdf5(logBuf::IOBuffer, h5Path, meshType, pts, cells, edges, c2e, cellVol, cvn, vertexVol,
                    v2cOff, v2cIdx, ptMk, edgeMk, quality::Dict{String,Float64},
                    periodic::Tuple, perPairs::Dict, allPairs, box::Tuple, dim::Int,
                    obstacles::Vector, hier, step = nothing, topo = nothing, layers = nothing)
    h5open(h5Path, "w") do f
        attrs(f)["schema_version"] = 1
        attrs(f)["mesh_type"] = _h5_mesh_type(dim)
        attrs(f)["dimension"] = dim
        attrs(f)["box_length"] = collect(box)
        attrs(f)["n_vertices"] = size(pts, 1)
        attrs(f)["n_cells"] = size(cells, 1)
        attrs(f)["n_edges"] = size(edges, 1)
        dim == 3 && topo !== nothing && (attrs(f)["n_boundary_faces"] = size(topo.faceVerts, 1))
        for key in sort(collect(keys(quality)))
            attrs(f)[key] = quality[key]
        end

        _write_ds(f, "points", pts)
        _write_ds(f, "cell_to_vertex", cells)
        _write_ds(f, "cell_to_edge", c2e)
        _write_ds(f, "cell_vol", cellVol)
        _write_ds(f, "cell_vertex_normal", cvn)
        _write_ds(f, "vertex_to_vertex", edges)

        g = create_group(f, "vertex_to_cell")
        _write_ds(g, "offsets", v2cOff)
        _write_ds(g, "indices", v2cIdx)
        _write_ds(f, "vertex_vol", vertexVol)

        b = create_group(f, "boundary")
        _write_ds(b, "point_markers", ptMk)
        edgeMk !== nothing && _write_ds(b, "edge_markers", edgeMk)
        if topo !== nothing
            # The boundary faces of a 3-D mesh. The vertices go around each face
            # so that its normal points out of the domain.
            _write_ds(b, "face_vertices", topo.faceVerts)
            _write_ds(b, "face_cell", topo.faceCell)
            _write_ds(b, "face_markers", topo.faceMk)
        end

        p = create_group(f, "periodicity")
        for (d, dname) in enumerate(_dirs()[1:dim])
            attrs(p)["periodic_$dname"] = periodic[d]
        end
        for (dname, arr) in perPairs
            attrs(p)["periodic_$dname"] = true
            _write_ds(p, "$(dname)_pairs", arr)
        end
        _write_ds(p, "all_pairs", allPairs)
        if topo !== nothing
            for (dname, arr) in topo.edgePairs
                _write_ds(p, "$(dname)_edge_pairs", arr)
            end
            _write_ds(p, "all_edge_pairs", topo.allEdgePairs)
            for (dname, arr) in topo.facePairs
                _write_ds(p, "$(dname)_face_pairs", arr)
            end
            for (dname, arr) in topo.cellPairs
                _write_ds(p, "$(dname)_cell_pairs", arr)
            end
        end

        if layers !== nothing
            lg = create_group(f, "layers")
            attrs(lg)["kind"] = layers.kind
            if layers.kind == "grid_first_height"
                attrs(lg)["first_height"] = layers.firstHeight
                attrs(lg)["stretching_ratio"] = layers.ratio
                attrs(lg)["stretching_symmetric"] = layers.symmetric
                attrs(lg)["wall_markers"] = layers.wallMarkers
            else
                attrs(lg)["n_records"] = length(layers.records)
                attrs(lg)["max_column_ratio"] = layers.maxColumnRatio
                for (i, rec) in enumerate(layers.records)
                    rg = create_group(lg, "record_$(i - 1)")
                    attrs(rg)["walls"] = rec.walls
                    attrs(rg)["first_height"] = rec.firstHeight
                    attrs(rg)["first_height_given"] = rec.firstHeightGiven
                    attrs(rg)["growth"] = rec.growth
                    attrs(rg)["growth_given"] = rec.growthGiven
                    attrs(rg)["n_layers"] = rec.nLayers
                    attrs(rg)["thickness"] = rec.thickness
                    rec.topSize === nothing || (attrs(rg)["top_size"] = rec.topSize)
                end
                _write_ds(lg, "cell_layer", layers.cellLayer)
            end
            _write_ds(lg, "wall_distance", layers.wallDistance)
            _write_ds(lg, "wall_distance_cell", layers.wallDistanceCell)
        end

        if step !== nothing
            dg = create_group(f, "domain")
            attrs(dg)["kind"] = "backward_facing_step"
            attrs(dg)["step_length"] = step.length
            attrs(dg)["step_height"] = step.height
        end

        if hier !== nothing
            h = create_group(f, "hierarchy")
            attrs(h)["level"] = hier.level
            attrs(h)["n_levels"] = hier.nLevels
            attrs(h)["refinement"] = "red"
            attrs(h)["boundary"] = hier.boundary
            attrs(h)["children_per_cell"] = hier.children
            if hier.level > 0
                _write_ds(h, "fine_vertex_parents", hier.vertexParents .- 1)
                _write_ds(h, "cell_parent", hier.cellParent .- 1)
            end
        end

        if !isempty(obstacles)
            o = create_group(f, "obstacles")
            attrs(o)["count"] = length(obstacles)
            for (i, obs) in enumerate(obstacles)
                og = create_group(o, "obstacle_$(i-1)")
                attrs(og)["shape"] = obs.shape
                attrs(og)["marker"] = obs.marker
                attrs(og)["center"] = collect(obs.center)
                if obs.shape == "circle" || obs.shape == "sphere"
                    attrs(og)["radius"] = obs.radius
                else
                    attrs(og)["half_extents"] = collect(obs.half_extents)
                end
                if obs.shape == "cylinder"
                    attrs(og)["axis"] = obs.axis
                    attrs(og)["cylinder_radius"] = obs.radius
                    attrs(og)["half_length"] = obs.half_length
                end
                # Only a body of an extruded mesh has this attribute. It is its length along z.
                haskey(obs, :extruded_length) && (attrs(og)["extruded_length"] = obs.extruded_length)
                # The box side that a 2-D body touches. Only a body on a wall has this attribute.
                haskey(obs, :wall) && (attrs(og)["wall"] = obs.wall)
                if haskey(obs, :outline)
                    attrs(og)["points_x"] = collect(Float64, obs.outline.x)
                    attrs(og)["points_y"] = collect(Float64, obs.outline.y)
                    attrs(og)["curve_error"] = obs.curve_error
                end
            end
        end
    end
    _log(logBuf, "")
    _log(logBuf, "  HDF5 written -> $h5Path")
    _log(logBuf, "    vertices          : $(size(pts,1))")
    _log(logBuf, "    cells             : $(size(cells,1))")
    _log(logBuf, "    edges             : $(size(edges,1))")
    if haskey(quality, "min_angle_deg")
        _log(logBuf, "    quality           : angle min=$(_g6(quality["min_angle_deg"])) max=$(_g6(quality["max_angle_deg"])) deg")
    else
        _log(logBuf, "    quality           : dihedral min=$(_g6(quality["min_dihedral_deg"])) max=$(_g6(quality["max_dihedral_deg"])) deg, " *
                     "radius-edge max=$(_g6(quality["max_radius_edge_ratio"]))")
    end
end

# Write one XDMF file that points at the mesh data in one HDF5 file.
function write_xdmf(logBuf::IOBuffer, xdmfPath, h5Path, nPts::Int, nCells::Int, nEdges::Int, dim::Int, meshType::AbstractString)
    h5name = basename(h5Path)
    tt = dim == 2 ? "Triangle" : "Tetrahedron"
    nn = dim == 2 ? 3 : 4
    geo = "$nPts 3"
    gridName = _xdmf_grid_name(meshType)
    function di(dims, dset; dtype = "Int", prec = nothing)
        pr = prec === nothing ? "" : " Precision=\"$prec\""
        return "<DataItem Format=\"HDF\" DataType=\"$dtype\"$pr Dimensions=\"$dims\">$h5name:$dset</DataItem>"
    end
    cellGrid = """
        <Grid Name="cells" GridType="Uniform">
          <Topology TopologyType="$tt" NumberOfElements="$nCells">
            $(di("$nCells $nn", "/cell_to_vertex"))
          </Topology>
          <Geometry GeometryType="XYZ">
            $(di(geo, "/points"; dtype = "Float", prec = 8))
          </Geometry>
          <Attribute Name="BoundaryMarker" AttributeType="Scalar" Center="Node">
            $(di("$nPts", "/boundary/point_markers"))
          </Attribute>
          <Attribute Name="VertexVolume" AttributeType="Scalar" Center="Node">
            $(di("$nPts", "/vertex_vol"; dtype = "Float", prec = 8))
          </Attribute>
          <Attribute Name="CellVolume" AttributeType="Scalar" Center="Cell">
            $(di("$nCells", "/cell_vol"; dtype = "Float", prec = 8))
          </Attribute>
        </Grid>"""
    edgeGrid = """
        <Grid Name="edges" GridType="Uniform">
          <Topology TopologyType="Polyline" NumberOfElements="$nEdges"
                    NodesPerElement="2">
            $(di("$nEdges 2", "/vertex_to_vertex"))
          </Topology>
          <Geometry GeometryType="XYZ">
            $(di(geo, "/points"; dtype = "Float", prec = 8))
          </Geometry>
        </Grid>"""
    xdmf = """<?xml version="1.0" ?>
<!DOCTYPE Xdmf SYSTEM "Xdmf.dtd" []>
<Xdmf Version="3.0">
  <Domain>
    <Grid Name="$gridName" GridType="Collection"
          CollectionType="Spatial">
$cellGrid
<!-- $edgeGrid -->
    </Grid>
  </Domain>
</Xdmf>
"""
    write(xdmfPath, xdmf)
    _log(logBuf, "  XDMF written -> $xdmfPath")
end

# ── Provenance ────────────────────────────────────────────────────────────

# Make one string safe to place inside an XML comment.
function _xml_comment_safe(text::AbstractString)
    safe = text
    while occursin("--", safe)
        safe = replace(safe, "--" => "- -")
    end
    endswith(safe, "-") && (safe *= " ")
    return safe
end

# Append three record blocks to the end of one XDMF file.
function _append_provenance(logBuf::IOBuffer, xdmfPath, yamlPath, yamlText, terminalText, scriptText)
    block(label, content) = "\n\n<!-- ===== $label =====\n$(_xml_comment_safe(content))\n===== end $label ===== -->\n"
    open(xdmfPath, "a") do f
        write(f, "\n")
        write(f, block("YAML CONFIG: $(basename(yamlPath))", yamlText))
        write(f, block("TERMINAL OUTPUT", terminalText))
        write(f, block("PROGRAM SOURCE", scriptText))
    end
    _log(logBuf, "  Provenance appended -> $xdmfPath")
end

# ── Entry point ───────────────────────────────────────────────────────────

# Return the layers record of the level after one red refinement. The
# refinement halves the height of each layer. The first height is half
# as large and the number of layers is twice as large. The growth, the
# thickness and the walls do not change. A fine cell has the layer number
# of its parent.
function _layers_after_refinement(L, cellParent::Vector{Int})
    recs = [merge(r, (firstHeight = 0.5 * r.firstHeight, nLayers = 2 * r.nLayers)) for r in L.records]
    cl = Int32[L.cellLayer[c] for c in cellParent]
    return merge(L, (records = recs, cellLayer = cl, nOuterCells = count(==(0), cl)))
end

# Return the estimate of the peak memory in bytes for a hierarchy with
# nFinest cells at the finest level. The figures come from
# tools/measure_large.jl. The peak memory was about 700 bytes for each
# triangle and about 1000 bytes for each tetrahedron. It was above the
# 0.5 GiB at the start of Julia. The estimate adds 10 to 15 percent.
function _memory_estimate(dim::Int, nFinest::Float64)
    perCell = dim == 2 ? 800.0 : 1150.0
    return 0.5 * 2.0^30 + nFinest * perCell
end

# Log the estimate of the peak memory of a hierarchy. Stop with an error
# when the estimate is above the memory of the machine. Warn when it is
# above half of it. The argument have is the memory of the machine in bytes.
function _check_hierarchy_memory(logBuf::IOBuffer, dim::Int, nFinest::Float64, have::Float64)
    need = _memory_estimate(dim, nFinest)
    gib(x) = round(x / 2.0^30, digits = 1)
    _log(logBuf, "hierarchy: the finest level has about $(round(Int, nFinest)) cells. The estimate of the peak memory is $(gib(need)) GiB. The machine has $(gib(have)) GiB.")
    need > have && error("hierarchy: the estimate of the peak memory is $(gib(need)) GiB. The machine has $(gib(have)) GiB. Use fewer levels or a coarser mesh.")
    need > 0.5 * have && _log(logBuf, "  [warn] hierarchy: the estimate is more than half of the machine memory.")
    return nothing
end

# Write the levels of a hierarchy. Level 0 is the mesh of the builder.
# Each next level is the red refinement of the one before. The files are
# stem_L0, stem_L1, and so on. The function stops with an error before
# the refinement when the finest level would have more cells than
# max_cells. The argument yamlPath names the config. The argument yamlText
# holds the text of the config.
function _write_hierarchy(logBuf::IOBuffer, yamlPath::AbstractString, yamlText::AbstractString, stem::AbstractString, cfg::Dict, res)
    H = cfg["hierarchy"]
    dim = cfg["dim"]
    children = dim == 2 ? 4 : 8
    nCoarse = size(res.cells, 1)
    estimate = Float64(nCoarse) * Float64(children)^(H.levels - 1)
    if estimate > H.maxCells
        error("hierarchy: the finest level of $(H.levels) levels would have about $(round(Int, estimate)) cells. " *
              "The limit max_cells is $(H.maxCells). The coarsest mesh has $nCoarse cells. " *
              "Use fewer levels, a coarser mesh, or a larger max_cells.")
    end
    _check_hierarchy_memory(logBuf, dim, estimate, Float64(Sys.total_memory()))

    # Level 0 needs the edge array and the edge markers before it refines.
    if res.edges === nothing
        edges, c2e = _build_edge_registry(res.cells::Matrix{Int}, dim)
        res = merge(res, (edges = edges, c2e = c2e))
    end
    res = merge(res, (edgeMk = _grid_edge_markers(res, res.edges::Matrix{Int}),))

    parents = nothing
    hasLayers = hasproperty(res, :layers) && res.layers !== nothing
    for k in 0:H.levels - 1
        buf = k == 0 ? logBuf : IOBuffer()
        if k > 0
            _log(buf, "Refining level $(k - 1) to make level $k …")
            resPrev = res
            res, parents = dim == 2 ? _refine_mesh2(res, H.boundary == "projected") :
                                      _refine_mesh3(res, 0, H.boundary == "projected")
            hasLayers && (res = merge(res, (layers = _layers_after_refinement(resPrev.layers, parents.cellParent),)))
        end
        if hasLayers
            for (ri, rec) in enumerate(res.layers.records)
                _log(buf, "  boundary layers record $ri at level $k: first height $(rec.firstHeight), $(rec.nLayers) layers, growth $(round(rec.growth, sigdigits = 8))")
            end
        end
        _log(buf, "Level $k of $(H.levels - 1): $(size(res.pts, 1)) vertices, $(size(res.cells, 1)) cells")
        hier = (level = k, nLevels = H.levels, boundary = H.boundary, children = children,
                vertexParents = parents === nothing ? nothing : parents.vertexParents,
                cellParent = parents === nothing ? nothing : parents.cellParent)
        _write_level(buf, yamlPath, yamlText, "$(stem)_L$k", cfg, res, hier)
    end
    return nothing
end

# Run the steps after the builder on one result record. The function
# computes the edges, the volumes, the normals, the quality, the
# vertex-to-cell lists and the periodic pairs. Then it writes the HDF5
# file and the XDMF file. The path stem has no extension. At the end it
# appends the provenance record. The argument yamlPath names the config
# for it. The argument yamlText holds the text of the config.
# hier is nothing for a mesh without hierarchy. Otherwise it is the
# NamedTuple of one level. A level after level 0 carries a pointer to
# level 0 instead of the program source.
function _write_level(logBuf::IOBuffer, yamlPath::AbstractString, yamlText::AbstractString, stem::AbstractString, cfg::Dict, res, hier)
    mt, dim, per, box = cfg["mesh_type"], cfg["dim"], cfg["periodic"], cfg["box_length"]
    _H5_DEFLATE[] = get(cfg, "hdf5_deflate", 2)
    cells = res.cells::Matrix{Int}
    resPts = res.pts::Matrix{Float64}
    ptMk = res.ptMk::Vector{Int32}
    nPts = size(resPts, 1)
    nCells = size(cells, 1)

    # Points and periodicity work in 3 columns throughout. A 2-D mesh
    # carries a zero z column, so the same writers serve both.
    pts3d = dim == 2 ? hcat(resPts, zeros(Float64, nPts)) : resPts

    # The edge registry is built once. The Delaunay builders have it
    # already, because their smoothing needs it.
    _log(logBuf, "Computing cell-to-edge connectivity …")
    if res.edges === nothing
        edges, c2e = _build_edge_registry(cells, dim)
    else
        edges, c2e = res.edges::Matrix{Int}, res.c2e::Matrix{Int}
    end
    edgeMk = _grid_edge_markers(res, edges)

    _log(logBuf, "Computing cell volumes …")
    cellVol = zeros(Float64, nCells)
    if dim == 2
        signed_measure_2d_kernel(cells, pts3d, nCells, cellVol)
    else
        signed_measure_3d_kernel(cells, pts3d, nCells, cellVol)
    end
    for c in 1:nCells
        cellVol[c] = abs(cellVol[c])
    end
    if !isempty(res.obstacles)
        exactObs, share = _obstacle_capture(res.obstacles, box, dim, sum(cellVol), res.step)
        _log(logBuf, "  obstacle volume captured by the mesh: $(round(100 * share, digits = 2)) percent of $(round(exactObs, sigdigits = 6))")
        if hier !== nothing && hier.level == 0 && share < 0.95
            _log(logBuf, "  [warn] hierarchy: the coarsest mesh captures $(round(100 * share, digits = 1)) percent of the obstacle volume. " *
                         "Every level keeps this boundary. Use a smaller mesh size on the obstacles.")
        end
    end

    _log(logBuf, "Computing per-cell vertex normals …")
    cvn = zeros(Float64, nCells, dim + 1, 3)
    if dim == 2
        cell_vertex_normal_2d_kernel(cells, pts3d, nCells, cvn)
    else
        cell_vertex_normal_3d_kernel(cells, pts3d, nCells, cvn)
    end

    _log(logBuf, "Computing cell quality …")
    quality = _cell_quality(cells, pts3d, dim)
    hasLayers = hasproperty(res, :layers) && res.layers !== nothing
    hasLayers && merge!(quality, _layer_quality(pts3d, cells, cellVol, res.layers, dim))

    _log(logBuf, "Computing vertex volumes …")
    vertexVol = zeros(Float64, nPts)
    vertex_volume_kernel(cells, cellVol, nCells, dim + 1, vertexVol)

    _log(logBuf, "Computing vertex-to-cell connectivity …")
    v2cOff, v2cIdx = _vertex_to_cell(nPts, cells)

    _log(logBuf, "Detecting periodic vertex pairs …")
    perPairs = _periodic_pairs(logBuf, pts3d, res.boxSize, per)
    allPairs = _all_periodic_pairs(perPairs)

    _log(logBuf, "Enforcing periodicity on vertex volumes …")
    vertexVol = _enforce_periodicity_vertex_field(vertexVol, perPairs)

    # Every array above holds 1-based row numbers. Only the stored
    # connectivity becomes 0-based, here, to match the XDMF file.
    cellsOut = cells .- 1
    edgesOut = edges .- 1

    # The boundary faces of a 3-D mesh, with a marker and the cell of each. A
    # 2-D mesh has its boundary edges in the edge markers.
    faceVertsOut = zeros(Int, 0, 3)
    faceCellOut = Int[]
    faceMk = Int32[]
    if dim == 3
        _log(logBuf, "Finding the boundary faces …")
        faceVerts, faceCell = _boundary_faces3(cells, pts3d)
        faceMk, _ = _boundary_face_markers3(pts3d, ptMk, res.boxSize, faceVerts, res.step, _wall_bodies3(res.obstacles))
        # Level 0 holds every corner and rim. A finer level keeps its vertices.
        if mt == "tetra" && (hier === nothing || hier.level == 0)
            _check_body_faces3(pts3d, faceVerts, faceMk, res.obstacles, res.boxSize, Float64(cfg["mesh_options"].meshSizeObstacle))
        end
        # After the check of the bodies, which says more about a cut body.
        _check_boundary_marked(pts3d, faceVerts, findall(==(0), faceMk), "face")
        _log(logBuf, "  $(length(faceCell)) boundary faces")
        faceVertsOut = faceVerts .- 1
        faceCellOut = faceCell .- 1
    else
        _check_edge_share(pts3d, edges, c2e)
        _check_edge_sides(pts3d, cells, edges, c2e)
    end
    if dim == 2 && edgeMk !== nothing
        isBnd = _boundary_edge_flags(c2e, size(edges, 1))
        _check_boundary_marked(pts3d, edges, filter(e -> isBnd[e] == 1 && edgeMk[e] == 0, 1:size(edges, 1)), "edge")
    end
    _log(logBuf, "Pairing the edges and the faces of the periodic sides …")
    edgePairs, facePairs = _periodic_edge_face_pairs(logBuf, nPts, edgesOut, faceVertsOut, perPairs)
    allEdgePairs = _all_periodic_pairs(edgePairs)
    cellPairs = _periodic_cell_pairs(dim, size(edges, 1), c2e, faceCellOut, edgePairs, facePairs)

    hdf5Path = stem * ".h5"
    xdmfPath = stem * ".xdmf"
    write_hdf5(logBuf, hdf5Path, mt, pts3d, cellsOut, edgesOut, c2e, cellVol, cvn, vertexVol,
               v2cOff, v2cIdx, ptMk, edgeMk, quality, per, perPairs, allPairs, box, dim,
               res.obstacles, hier, res.step,
               (faceVerts = faceVertsOut, faceCell = faceCellOut, faceMk = faceMk,
                edgePairs = edgePairs, allEdgePairs = allEdgePairs, facePairs = facePairs,
                cellPairs = cellPairs),
               hasLayers ? _route_l_layers_record(res.layers, pts3d, cells, dim) : _grid_layers_record(cfg, pts3d, cells, dim))
    write_xdmf(logBuf, xdmfPath, hdf5Path, nPts, nCells, size(edges, 1), dim, mt)

    terminalText = String(take!(logBuf))
    if hier !== nothing && hier.level > 0
        scriptText = "The program source is in $(replace(basename(stem), r"_L[0-9]+$" => "_L0")).xdmf."
    else
        scriptText = read(@__FILE__, String)
    end
    _append_provenance(logBuf, xdmfPath, yamlPath, yamlText, terminalText, scriptText)
end

# ── The generator ────────────────────────────────────────────────────────
#
# writer_file reads one YAML config and writes the mesh program. The
# program is one Julia file. It builds the mesh and writes the HDF5 file
# and the XDMF file. It needs the packages HDF5, LinearAlgebra and Random.
# It does not need this package. The generator copies the code of the
# program from the source text of this file. It follows the function
# names, starting from the builder of the mesh type and from the output
# functions. It does not change the code that it copies.

# Return the text of the body of the module Writer. The body starts after
# the line "module Writer" and ends before the line that closes the module.
function writer_body_text()
    text = read(@__FILE__, String)
    first_line = "\nmodule " * "Writer\n"
    last_line = "\nend # module " * "Writer"
    a = findfirst(first_line, text)
    b = findlast(last_line, text)
    return text[last(a) + 1:first(b)]
end

# Cut a text in its top-level items. Return the parsed items and, for
# each item, its text. The text of an item starts after the item before.
# It therefore holds the comment above the item.
function writer_split_items(body::AbstractString)
    exprs = Any[]
    texts = String[]
    pos = 1
    while pos <= lastindex(body)
        ex, nxt = Meta.parse(body, pos; greedy = true, raise = false)
        ex === nothing && break
        if ex isa Expr && (ex.head === :error || ex.head === :incomplete)
            error("writer_file: the source text has a parse error near character $pos")
        end
        push!(exprs, ex)
        push!(texts, String(body[pos:prevind(body, nxt)]))
        pos = nxt
    end
    return exprs, texts
end

# Return the name that a top-level item defines, or nothing. The item
# can be a function with the long form or with the short form. A macro
# such as @inline can come before it.
function writer_defined_name(ex)
    ex isa Expr || return nothing
    if ex.head === :macrocall
        for a in ex.args
            r = writer_defined_name(a)
            r === nothing || return r
        end
        return nothing
    end
    # A constant, for example: const _NAME = Ref(0)
    if ex.head === :const && ex.args[1] isa Expr && ex.args[1].head === :(=) && ex.args[1].args[1] isa Symbol
        return ex.args[1].args[1]
    end
    if ex.head === :function || (ex.head === :(=) && ex.args[1] isa Expr)
        sig = ex.args[1]
        while sig isa Expr && (sig.head === :where || sig.head === :(::))
            sig = sig.args[1]
        end
        if sig isa Expr && sig.head === :call && sig.args[1] isa Symbol
            return sig.args[1]
        end
    end
    return nothing
end

# Add every symbol of one expression to the set.
function writer_collect_symbols!(syms::Set{Symbol}, ex)
    if ex isa Symbol
        push!(syms, ex)
    elseif ex isa Expr
        for a in ex.args
            writer_collect_symbols!(syms, a)
        end
    end
    return syms
end

# Return a vector with one Bool for each item. An item is true when it
# defines a function that the entry names need. The search follows the
# names that each needed item uses, until no new function appears. A
# name with more than one definition brings all of them.
function writer_needed_items(exprs::Vector{Any}, entries)
    defs = Dict{Symbol,Vector{Int}}()
    for k in eachindex(exprs)
        nm = writer_defined_name(exprs[k])
        nm === nothing || push!(get!(defs, nm, Int[]), k)
    end
    keep = fill(false, length(exprs))
    seen = Set{Symbol}()
    todo = Symbol[e for e in entries]
    while !isempty(todo)
        nm = pop!(todo)
        (nm in seen || !haskey(defs, nm)) && continue
        push!(seen, nm)
        for k in defs[nm]
            keep[k] = true
            syms = writer_collect_symbols!(Set{Symbol}(), exprs[k])
            for t in syms
                haskey(defs, t) && !(t in seen) && push!(todo, t)
            end
        end
    end
    return keep
end

# Remove the banner blocks and the divider lines of the source from the
# text of one item. They describe the place in the source file, and not
# the item.
function writer_clean_text(text::AbstractString)
    t = replace(text, r"(?m)^# =+\n# [^\n]*\n# =+\n" => "")
    t = replace(t, r"(?m)^# ──[^\n]*\n" => "")
    return strip(t, '\n')
end

# Return the names of the functions that the mesh program needs first.
# These are the builder of the mesh type and the function that writes one
# level. For a hierarchy, they also hold the function that writes all
# levels.
function writer_engine_entries(cfg::Dict)
    entries = [Symbol("_build_" * cfg["mesh_type"]), :_write_level]
    haskey(cfg, "extrude") && push!(entries, :_extrude_mesh)
    cfg["hierarchy"] === nothing || push!(entries, :_write_hierarchy)
    return entries
end

# Return true when the name is the name of a computing kernel.
writer_is_kernel_name(name) = name !== nothing && endswith(string(name), "_kernel")

# Return the text of stage 1 of the GPU kernels. The text holds the
# kernels that the mesh program uses. The first line is a stamp. It
# changes when the STADE version or the backend changes.
function writer_kernel_text(cfg::Dict)
    exprs, texts = writer_split_items(writer_body_text())
    keep = writer_needed_items(exprs, writer_engine_entries(cfg))
    parts = String[]
    for k in eachindex(exprs)
        keep[k] && writer_is_kernel_name(writer_defined_name(exprs[k])) &&
            push!(parts, writer_clean_text(texts[k]))
    end
    stamp = "# Stage 1 of the GPU kernels. Backend: $(cfg["gpu_backend"]). STADE $(pkgversion(STADE))."
    return stamp * "\n\n" * join(parts, "\n\n") * "\n"
end

# Return the names of the kernels that the mesh program uses.
function writer_kernel_names(cfg::Dict)
    exprs, _ = writer_split_items(writer_body_text())
    keep = writer_needed_items(exprs, writer_engine_entries(cfg))
    names = Symbol[]
    for k in eachindex(exprs)
        nm = writer_defined_name(exprs[k])
        keep[k] && writer_is_kernel_name(nm) && push!(names, nm)
    end
    return names
end

# Count the calls of the kernels in one item. Stop with an error when the
# item uses a kernel name in another way, for example as a value.
function writer_count_kernel_calls(ex, kernels::Set{Symbol}, where_::AbstractString)
    n = 0
    function walk(x, isCallee)
        if x isa Symbol
            if x in kernels && !isCallee
                error("writer_file: the function $where_ uses the kernel $x as a value. " *
                      "The GPU block can only replace a call of a kernel.")
            end
        elseif x isa Expr
            if x.head === :call && !isempty(x.args) && x.args[1] isa Symbol && x.args[1] in kernels
                n += 1
                for a in x.args[2:end]
                    walk(a, false)
                end
            else
                for a in x.args
                    walk(a, false)
                end
            end
        end
        return nothing
    end
    walk(ex, false)
    return n
end

# Return the text of one item with each call of a kernel changed. The call
# name(args) becomes _dev_call(name_backend, args). The function stops with
# an error when the number of changes differs from the number of calls.
function writer_rewrite_calls(text::AbstractString, ex, kernels::Set{Symbol},
                              backend::AbstractString, where_::AbstractString)
    expected = writer_count_kernel_calls(ex, kernels, where_)
    expected == 0 && return String(text)
    pattern = Regex("(?<![\\w.!\"])(" * join(sort([string(k) for k in kernels]), "|") * ")\\(")
    changed = 0
    lines = String[]
    for line in split(text, "\n")
        # Keep the comment of the line as it is.
        cut = findfirst('#', line)
        code = cut === nothing ? line : line[1:prevind(line, cut)]
        rest = cut === nothing ? "" : line[cut:end]
        newCode = replace(code, pattern => m -> begin
            changed += 1
            "_dev_call(" * m[1:end-1] * "_" * backend * ", "
        end)
        push!(lines, newCode * rest)
    end
    changed == expected ||
        error("writer_file: the function $where_ has $expected kernel calls, and the GPU block changed $changed")
    return join(lines, "\n")
end

# Return the code that the mesh program copies from this file. The
# argument backend is nothing, or the GPU backend. With a backend, each
# call of a kernel in the other functions goes through _dev_call.
function writer_engine_text(cfg::Dict, backend = nothing)
    exprs, texts = writer_split_items(writer_body_text())
    keep = writer_needed_items(exprs, writer_engine_entries(cfg))
    kernels = backend === nothing ? Set{Symbol}() : Set(writer_kernel_names(cfg))
    parts = String[]
    for k in eachindex(texts)
        keep[k] || continue
        text = writer_clean_text(texts[k])
        nm = writer_defined_name(exprs[k])
        if backend !== nothing && !writer_is_kernel_name(nm)
            text = writer_rewrite_calls(text, exprs[k], kernels, backend, nm === nothing ? "(top level)" : string(nm))
        end
        push!(parts, text)
    end
    return join(parts, "\n\n")
end

# Return the text of the function _dev_call for a backend. The function
# copies each array to the device, calls the port of the kernel, and
# copies each array back. The device array has the element type Int64 or
# Float64, as the STADE ports expect. An array that appears twice in the
# arguments has one device copy.
function writer_dev_call_text(backend::AbstractString)
    ctor = backend == "cuda" ? "CuArray" : backend == "amdgpu" ? "ROCArray" :
           backend == "metal" ? "MtlArray" : backend == "jacc" ? "JACC.array" :
           error("writer_file: unknown GPU backend $backend")
    return join([
        "# Return the device copy of an array.",
        "function _dev_array(a)",
        "    T = eltype(a) <: Integer ? Int64 : Float64",
        "    return $ctor(convert(Array{T}, a))",
        "end",
        "",
        "# Call the port of a kernel on the device. The function copies each array",
        "# to the device before the call and back after it.",
        "function _dev_call(f, args...)",
        "    host = IdDict{Any,Any}()",
        "    dev = map(a -> a isa Array ? get!(() -> _dev_array(a), host, a) : a, args)",
        "    f(dev...)",
        "    for (a, d) in host",
        "        copyto!(a, Array(d))",
        "    end",
        "    return nothing",
        "end"], "\n")
end

# Return the GPU block of the mesh program, or an empty text. The block
# holds the STADE text of the kernels with no change. The two marker lines
# show where it starts and ends. The block also holds _dev_call.
function writer_gpu_block(backend, stage2)
    backend === nothing && return ""
    return join([
        "# ---- GPU block: start. The next lines are the text of the file with the STADE ports.",
        "# The header of the text can add the package of the backend to the active project.",
        chomp(stage2),
        "# ---- GPU block: end.",
        "",
        writer_dev_call_text(backend),
        "",
        ""], "\n")
end

# Return the text of the mesh program. The argument cfg is the checked
# config. The argument base is the basename of the YAML file. The
# argument yamlText is the text of the YAML file.
function writer_program_text(cfg::Dict, base::AbstractString, yamlText::AbstractString,
                             gpuStage2::Union{Nothing,AbstractString} = nothing)
    backend = cfg["gpu_backend"]
    backend === nothing || gpuStage2 !== nothing ||
        error("writer_file: the config has gpu_backend, and the program needs the STADE text of the kernels")
    version = pkgversion(Writer)
    versionText = version === nothing ? "unknown" : string(version)
    yamlName = base * ".yaml"
    # The program calls the function for the levels only when the config has a hierarchy.
    writeLine = cfg["hierarchy"] === nothing ?
        "    _write_level(logBuf, $(repr(yamlName)), _program_yaml(), stem, cfg, res, nothing)" :
        "    _write_hierarchy(logBuf, $(repr(yamlName)), _program_yaml(), stem, cfg, res)"
    # The extrusion changes the mesh and the config, so it comes between the two.
    extrudeLines = haskey(cfg, "extrude") ? ["    res, cfg = _extrude_mesh(logBuf, cfg, res)"] : String[]
    return join([
        "# Mesh program for the config $yamlName.",
        "# Generated by Writer $versionText. Do not edit this file. Generate it again.",
        "# Mesh type: $(cfg["mesh_type"]). GPU backend: $(backend === nothing ? "none" : backend).",
        "# Run: julia $base.jl [stem]. The stem is the path of the output files",
        "# without extension. The default puts them next to the YAML file.",
        "",
        "using HDF5",
        "using LinearAlgebra",
        "using Random",
        "",
        writer_engine_text(cfg, backend),
        "",
        writer_gpu_block(backend, gpuStage2),
        "# The config of the YAML file, after the config check.",
        "function _program_config()",
        "    return $(repr(cfg))",
        "end",
        "",
        "# The text of the YAML file.",
        "function _program_yaml()",
        "    return $(repr(String(yamlText)))",
        "end",
        "",
        "# The default stem of the output files. The files go next to the YAML file.",
        "# The program lies in the folder $base-writer-gen, next to the YAML file.",
        "function _program_default_stem()",
        "    return normpath(joinpath(@__DIR__, \"..\", $(repr(String(base)))))",
        "end",
        "",
        "# Build the mesh and write the output files.",
        "function main(stem::AbstractString)",
        "    logBuf = IOBuffer()",
        "    cfg = _program_config()",
        "    _log(logBuf, \"Building '\$(cfg[\"mesh_type\"])' mesh …\")",
        "    res = _build_$(cfg["mesh_type"])(logBuf, cfg)",
        extrudeLines...,
        writeLine,
        "    return nothing",
        "end",
        "",
        "if abspath(PROGRAM_FILE) == @__FILE__",
        "    main(isempty(ARGS) ? _program_default_stem() : ARGS[1])",
        "end",
        ""], "\n")
end

# Write a text to a file, through a temporary file. Do nothing when the
# file already holds the text. Return true when the file changed.
function writer_write_text(path::AbstractString, text::AbstractString)
    isfile(path) && read(path, String) == text && return false
    tmp = path * ".tmp" * string(getpid())
    write(tmp, text)
    mv(tmp, path; force = true)
    return true
end

# Return the name of the root kernel of a mesh type. The derivative file
# of a config differentiates this kernel.
function writer_root_name(meshType::AbstractString)
    meshType == "gridsplit" && return "root_gridsplit_areas"
    meshType == "equilateral" && return "root_equilateral_areas"
    meshType == "kuhn" && return "root_kuhn_volumes"
    meshType == "triangle" && return "root_triangle_areas"
    meshType == "tetra" && return "root_tetra_volumes"
    error("writer_file: no root kernel for the mesh type $meshType")
end

# Return the text of stage 1 of the derivative file. The text holds the
# root kernel and the kernels that it calls. STADE needs the root kernel
# at the end of the file. The first line is a stamp. It changes when the
# STADE version, the mode or the root kernel changes.
function writer_root_text(rootName::AbstractString, mode::AbstractString)
    exprs, texts = writer_split_items(writer_body_text())
    rootSym = Symbol(rootName)
    keep = writer_needed_items(exprs, [rootSym])
    rootIdx = findfirst(k -> writer_defined_name(exprs[k]) === rootSym, eachindex(exprs))
    rootIdx === nothing && error("writer_file: the root kernel $rootName is not in the source")
    parts = [writer_clean_text(texts[k]) for k in eachindex(texts) if keep[k] && k != rootIdx]
    push!(parts, writer_clean_text(texts[rootIdx]))
    stamp = "# Stage 1 of the $mode of $rootName. STADE $(pkgversion(STADE)). keep_push_pop = false."
    return stamp * "\n\n" * join(parts, "\n\n") * "\n"
end

# Return the STADE function that makes the GPU port for a backend.
function writer_port_function(backend::AbstractString)
    backend == "cuda" && return STADE.stade_cuda_file
    backend == "amdgpu" && return STADE.stade_amdgpu_file
    backend == "metal" && return STADE.stade_metal_file
    backend == "jacc" && return STADE.stade_jacc_file
    error("writer_file: unknown GPU backend $backend")
end

# Run STADE on the file stage1 and write the result to the file stage2.
# The function writes through a temporary name.
function writer_run_stade(runner, stage1::AbstractString, stage2::AbstractString)
    tmp = replace(stage2, r"\.jl$" => "") * ".tmp" * string(getpid()) * ".jl"
    runner(stage1, tmp)
    mv(tmp, stage2; force = true)
    return nothing
end

# Make the derivative file of one config with STADE. For a config
# dir/name.yaml, the file is name_adjoint.jl or name_tangent.jl in the
# folder dir/name-writer-gen. The folder also holds stage 1, a file with
# the name of the root kernel. STADE needs this name. If stage 1 has not
# changed and the derivative file exists, STADE does not run. Return true
# when STADE ran.
function writer_make_derivative(cfg::Dict, outDir::AbstractString, base::AbstractString)
    # An extruded mesh has tetrahedra, so it takes the root kernel of the type tetra.
    rootName = writer_root_name(haskey(cfg, "extrude") ? "tetra" : cfg["mesh_type"])
    mode = cfg["diff_mode"]
    stage1 = joinpath(outDir, rootName * ".jl")
    stage2 = joinpath(outDir, base * "_" * mode * ".jl")
    text = writer_root_text(rootName, mode)
    isfile(stage1) && isfile(stage2) && read(stage1, String) == text && return false
    writer_write_text(stage1, text)
    # keep_push_pop = false: STADE sizes the stacks before the kernel runs. The
    # derivative then has no push! and pop! calls, which a GPU port needs.
    runner = mode == "adjoint" ?
        (i, o) -> STADE.stade_adjoint_file(i, o; keep_push_pop = false) :
        (i, o) -> STADE.stade_tangent_file(i, o; keep_push_pop = false)
    writer_run_stade(runner, stage1, stage2)
    return true
end

# Make the STADE text of the GPU kernels of one config. The stage-1 file
# is base_kernels.jl. The stage-2 file is base_kernels_backend.jl. If
# stage 1 has not changed and stage 2 exists, STADE does not run. Return
# the text of stage 2 and true when STADE ran.
function writer_make_gpu_kernels(cfg::Dict, outDir::AbstractString, base::AbstractString)
    backend = cfg["gpu_backend"]
    stage1 = joinpath(outDir, base * "_kernels.jl")
    stage2 = joinpath(outDir, base * "_kernels_" * backend * ".jl")
    text = writer_kernel_text(cfg)
    ran = !(isfile(stage1) && isfile(stage2) && read(stage1, String) == text)
    if ran
        writer_write_text(stage1, text)
        writer_run_stade(writer_port_function(backend), stage1, stage2)
    end
    return read(stage2, String), ran
end

# Make the GPU port of the derivative file. The input is the derivative
# file. STADE runs when the derivative file was made again in this call,
# or when the port file does not exist. Return true when STADE ran.
function writer_make_derivative_port(cfg::Dict, outDir::AbstractString, base::AbstractString,
                                     derivativeRan::Bool)
    backend = cfg["gpu_backend"]
    mode = cfg["diff_mode"]
    input = joinpath(outDir, base * "_" * mode * ".jl")
    output = joinpath(outDir, base * "_" * mode * "_" * backend * ".jl")
    !derivativeRan && isfile(output) && return false
    writer_run_stade(writer_port_function(backend), input, output)
    return true
end

# Make the mesh program of one YAML file. Return the path of the program,
# the checked config, the output folder and the basename. A config with
# gpu_backend needs the STADE text of the kernels, so this function runs
# STADE for them.
function writer_make_program(pathStr::AbstractString)
    isfile(pathStr) || error("writer_file: path not found: $pathStr")
    cfg = load_config(pathStr)
    base = replace(basename(pathStr), r"\.ya?ml$" => "")
    outDir = joinpath(dirname(abspath(pathStr)), base * "-writer-gen")
    mkpath(outDir)
    program = joinpath(outDir, base * ".jl")
    gpuStage2 = nothing
    if cfg["gpu_backend"] !== nothing
        gpuStage2, ran = writer_make_gpu_kernels(cfg, outDir, base)
        println("  GPU kernels $(ran ? "written" : "unchanged"): $(joinpath(outDir, base * "_kernels_" * cfg["gpu_backend"] * ".jl"))")
    end
    changed = writer_write_text(program, writer_program_text(cfg, base, read(pathStr, String), gpuStage2))
    println("  program $(changed ? "written" : "unchanged"): $program")
    return program, cfg, outDir, base
end

# Generate the files of one YAML file, or of every YAML file of a folder.
# For the file dir/name.yaml, the function writes the folder
# dir/name-writer-gen. The folder holds the mesh program name.jl and the
# derivative file name_adjoint.jl. The key diff_mode of the config can
# select name_tangent.jl. STADE makes the derivative file. A folder
# argument gives one such folder for each YAML file that lies directly in
# it. A config with an error does not stop the others. The function
# stops with an error at the end and lists the failed configs.
# The function returns the path of the program, or the list of paths.
function writer_file(pathStr::AbstractString)
    if isdir(pathStr)
        yamlFiles = sort(filter(f -> endswith(f, ".yaml"), readdir(pathStr, join = true)))
        isempty(yamlFiles) && error("writer_file: no .yaml file in the folder $pathStr")
        paths = String[]
        failures = String[]
        for (i, yf) in enumerate(yamlFiles)
            println("[$i/$(length(yamlFiles))] $(basename(yf))")
            try
                push!(paths, writer_file(yf))
            catch e
                println("  [error] $(basename(yf)): $(sprint(showerror, e))")
                push!(failures, basename(yf))
            end
        end
        isempty(failures) || error("writer_file: $(length(failures)) config(s) failed: $(join(failures, ", "))")
        return paths
    end
    program, cfg, outDir, base = writer_make_program(pathStr)
    ran = writer_make_derivative(cfg, outDir, base)
    println("  derivative file $(ran ? "written" : "unchanged"): $(joinpath(outDir, base * "_" * cfg["diff_mode"] * ".jl"))")
    if cfg["gpu_backend"] !== nothing
        portRan = writer_make_derivative_port(cfg, outDir, base, ran)
        println("  derivative port $(portRan ? "written" : "unchanged"): " *
                joinpath(outDir, base * "_" * cfg["diff_mode"] * "_" * cfg["gpu_backend"] * ".jl"))
    end
    return program
end

end # module Writer
