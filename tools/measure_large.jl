#!/usr/bin/env julia
# Measure the time and the peak memory of the package Writer on a mesh
# hierarchy. The script builds level 0 with the mesher, refines it, and
# runs the phases that _write_level runs, one after the other, on every
# level. It prints one line for each phase and one table at the end. Use
# it on the machine that will make the large meshes. The sizes of the
# notes in tools/large_meshes.md come from this script.
#
# Usage: julia --project=. tools/measure_large.jl DIM MESH_SIZE LEVELS [OUTDIR] [LAYERS]
#   DIM        2 for a triangle mesh, 3 for a tetra mesh.
#   MESH_SIZE  mesh_size of level 0. The box is 4 x 2 (2-D) or 2 x 1 x 1 (3-D) with
#              one circle (sphere) in it, and a refinement of 4 times as fine around it.
#   LEVELS     number of levels, level 0 included.
#   OUTDIR     folder for the level files. Default: a temporary folder. The files stay.
#   LAYERS     the word layers adds boundary layers on the box sides and the body.
# The peak memory is the peak resident memory of the whole process (Sys.maxrss)
# after each phase. The script prints it in GiB. The last column is the peak memory
# above the start of the script, divided by the number of cells of the level.
# Set HDF5 compression with the environment variable DEFLATE (0 to 9, default 2).
using Writer
using Printf
import Writer: _check_config, _build_mesh, _refine_mesh2, _refine_mesh3, _build_edge_registry,
    _cell_quality, _vertex_to_cell, _periodic_pairs, _boundary_faces3, _periodic_edge_face_pairs,
    _write_level

# Return the config of the test case as a Dict.
function make_config(dim::Int, h::Float64, levels::Int, layers::Bool)
    cfg = Dict{Any,Any}("mesh_type" => dim == 2 ? "triangle" : "tetra",
                        "box_length" => dim == 2 ? [4.0, 2.0] : [2.0, 1.0, 1.0],
                        "periodic" => dim == 2 ? [true, false] : [true, false, true],
                        "mesh_options" => Dict{Any,Any}("mesh_size" => h, "mesh_size_obstacle" => h / 4,
                                                        "max_vertices" => 50_000_000),
                        "hdf5_deflate" => parse(Int, get(ENV, "DEFLATE", "2")),
                        "hierarchy" => Dict{Any,Any}("levels" => levels, "max_cells" => typemax(Int32)))
    if dim == 2
        cfg["obstacles"] = [Dict{Any,Any}("shape" => "circle", "center" => [2.0, 1.0], "radius" => 0.3)]
    else
        cfg["obstacles"] = [Dict{Any,Any}("shape" => "sphere", "center" => [1.0, 0.5, 0.5], "radius" => 0.2)]
    end
    if layers
        walls = dim == 2 ? [3, 1, 10] : [3, 4, 100]
        cfg["boundary_layers"] = [Dict{Any,Any}("walls" => walls, "first_height" => h / 100, "growth" => 1.2, "layers" => 4)]
    end
    return cfg
end

# Return the peak resident memory of the process in GiB.
peak_gib() = Sys.maxrss() / 2^30

# Run f, print the phase, the time and the peak memory. Return what f returns.
function phase(name::AbstractString, f)
    t0 = time()
    r = redirect_stdout(devnull) do
        f()
    end
    t = time() - t0
    @printf("    %-34s %9.2f s   peak %7.2f GiB\n", name, t, peak_gib())
    flush(stdout)
    return r, t
end

function main(args)
    length(args) >= 3 || error("usage: measure_large.jl DIM MESH_SIZE LEVELS [OUTDIR] [layers]")
    dim = parse(Int, args[1])
    h = parse(Float64, args[2])
    levels = parse(Int, args[3])
    outDir = length(args) >= 4 ? args[4] : mktempdir()
    layers = length(args) >= 5 && args[5] == "layers"
    mkpath(outDir)
    cfg = _check_config(make_config(dim, h, levels, layers))
    @printf("dim %d, mesh_size %g, %d levels, layers %s, deflate %d, %d threads\n", dim, h, levels, layers, cfg["hdf5_deflate"], Threads.nthreads())
    base = peak_gib()
    @printf("start: peak %.2f GiB\n", base)
    logBuf = IOBuffer()
    res, tMesh = phase("level 0: mesher", () -> _build_mesh(logBuf, cfg))
    rows = Vector{NamedTuple}()
    parents = nothing
    for k in 0:levels - 1
        println("level $k")
        tRefine = 0.0
        if k > 0
            (res, parents), tRefine = phase("refine level $(k - 1) to $k", () -> dim == 2 ? _refine_mesh2(res) : _refine_mesh3(res))
        else
            if res.edges === nothing
                (e, c), _ = phase("edge registry", () -> _build_edge_registry(res.cells::Matrix{Int}, dim))
                res = merge(res, (edges = e, c2e = c))
            end
        end
        nC = size(res.cells, 1)
        nV = size(res.pts, 1)
        @printf("    cells %d, vertices %d\n", nC, nV)
        pts3 = dim == 2 ? hcat(res.pts, zeros(nV)) : res.pts
        times = Dict{String,Float64}()
        _, times["edge registry"] = phase("edge registry (again)", () -> _build_edge_registry(res.cells, dim))
        vol = zeros(nC)
        _, times["volumes"] = phase("cell volumes", () -> dim == 2 ? Writer.signed_measure_2d_kernel(res.cells, pts3, nC, vol) : Writer.signed_measure_3d_kernel(res.cells, pts3, nC, vol))
        cvn = zeros(nC, dim + 1, 3)
        _, times["normals"] = phase("vertex normals", () -> dim == 2 ? Writer.cell_vertex_normal_2d_kernel(res.cells, pts3, nC, cvn) : Writer.cell_vertex_normal_3d_kernel(res.cells, pts3, nC, cvn))
        cvn = nothing
        _, times["quality"] = phase("cell quality", () -> _cell_quality(res.cells, pts3, dim))
        _, times["vertex to cell"] = phase("vertex to cell", () -> _vertex_to_cell(nV, res.cells))
        pp, times["periodic pairs"] = phase("periodic vertex pairs", () -> _periodic_pairs(IOBuffer(), pts3, res.boxSize, cfg["periodic"]))
        if dim == 3
            (fv, fc), times["boundary faces"] = phase("boundary faces", () -> _boundary_faces3(res.cells, pts3))
        end
        stem = joinpath(outDir, "large_L$k")
        hier = (level = k, nLevels = levels, boundary = "frozen", children = dim == 2 ? 4 : 8,
                vertexParents = parents === nothing ? nothing : parents.vertexParents,
                cellParent = parents === nothing ? nothing : parents.cellParent)
        _, tWrite = phase("whole level (all phases + files)", () -> _write_level(IOBuffer(), "large.yaml", "# measured\n", stem, cfg, res, hier))
        sizeH5 = filesize(stem * ".h5")
        @printf("    file %.3f GiB\n", sizeH5 / 2^30)
        push!(rows, (level = k, cells = nC, vertices = nV, refine = tRefine, write = tWrite, peak = peak_gib(), h5 = sizeH5 / 2^30))
        GC.gc()
    end
    println()
    println("level      cells   vertices   refine s   write s   peak GiB   file GiB   bytes/cell above the start")
    for r in rows
        @printf("%5d %10d %10d %10.2f %9.2f %10.2f %10.3f %10.0f\n", r.level, r.cells, r.vertices, r.refine, r.write, r.peak, r.h5, (r.peak - base) * 2^30 / r.cells)
    end
    @printf("mesher of level 0: %.2f s\n", tMesh)
    return nothing
end

main(ARGS)
