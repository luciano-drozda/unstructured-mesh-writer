# Helpers shared by the tests and the cluster jobs: mesh making and loading, and small functions.
# Two modes. With the package Writer loaded (the sandbox), the helpers make the mesh program of a
# config with Writer. Without it (the cluster), they run the mesh program in
# $SOLVER_DIR/programs/NAME.jl, which make_cluster_inputs.jl wrote, and read the files with the loader.
using Printf, Random, LinearAlgebra

const SOLVERS = @__DIR__
const HAVE_WRITER = isdefined(Main, :Writer)
const SCRATCH = mktempdir()
const MESH_CACHE = Dict{String,Any}()

# Read one mesh file and read all levels of a hierarchy.
read_mesh(path) = HAVE_WRITER ? Main.Writer.load_mesh(path) : Main.load_mesh(path)
read_levels(yamlPath) = HAVE_WRITER ? Main.Writer.load_hierarchy(yamlPath) : Main.load_hierarchy(yamlPath)

# Run a mesh program in a new module. The output files go to the stem.
function run_program(program::AbstractString, stem::AbstractString)
    mod = Module(:Program)
    Base.include(mod, program)
    redirect_stdout(devnull) do
        Base.invokelatest(mod.main, stem)
    end
    return nothing
end

# Make the mesh files of a config text and return the list of loaded meshes, coarsest first.
# A config without a hierarchy gives a list with one mesh.
function meshes_from_text(name::AbstractString, text::AbstractString)
    get!(MESH_CACHE, name) do
        yf = joinpath(SCRATCH, name * ".yaml")
        write(yf, text)
        stem = replace(yf, r"\.ya?ml$" => "")
        if HAVE_WRITER
            program = Main.Writer.writer_make_program(yf)[1]
        else
            program = joinpath(ENV["SOLVER_DIR"], "programs", name * ".jl")
            isfile(program) || error("meshes_from_text: no program for $name")
        end
        run_program(program, stem)
        hier = occursin(r"^hierarchy:"m, text)
        hier ? read_levels(yf) : [read_mesh(stem * ".h5")]
    end
end

# The text of the config NAME: a file of solvers/cases or of the gallery.
function config_text(name::AbstractString)
    repo = dirname(SOLVERS)
    for dir in (joinpath(SOLVERS, "cases"), joinpath(repo, "gallery"), joinpath(get(ENV, "SOLVER_DIR", "."), "configs"))
        f = joinpath(dir, name * ".yaml")
        isfile(f) && return read(f, String)
    end
    error("config_text: no config $name")
end

getmeshes(name::AbstractString) = meshes_from_text(name, config_text(name))

# Return the markers of the non-periodic boundary facets of a mesh.
boundary_markers(m) = sort(unique(boundary_facets(m).mark))

# Linear exact solution u = c + a . x and its gradient.
linear(c, a) = (x -> c + a[1] * x[1] + a[2] * x[2] + a[3] * x[3])
linear_grad(a) = (x -> [a[1], a[2], a[3]])

# Make the multigrid of a mesh list with the Dirichlet markers.
mgof(meshes, markers; be = cpu_backend()) = Multigrid(be, meshes, markers)

# Return three functions for the dimension dim. They are the manufactured solution u = 1 + sin(pi x) sin(pi y) [sin(pi z)],
# the source -Laplace(u) and the gradient of u.
function mms_functions(dim::Int)
    pz = x -> dim == 3 ? sin(pi * x[3]) : 1.0
    uex = x -> 1.0 + sin(pi * x[1]) * sin(pi * x[2]) * pz(x)
    f = x -> dim * pi^2 * (uex(x) - 1.0)
    gr = x -> [pi * cos(pi * x[1]) * sin(pi * x[2]) * pz(x),
               pi * sin(pi * x[1]) * cos(pi * x[2]) * pz(x),
               dim == 3 ? pi * sin(pi * x[1]) * sin(pi * x[2]) * cos(pi * x[3]) : 0.0]
    return uex, f, gr
end

# Return the relative difference between P' A_fine P u and A_coarse u for a random vector u, on level k.
function galerkin_error(mg::Multigrid, k::Int)
    Lf, Lc = mg.levels[k], mg.levels[k - 1]
    be = Lf.be
    uc = be.dev(randn(MersenneTwister(k), Lc.nd))
    uf = newvec(Lf)
    kcall(be, prolong_kernel, uc, mg.p1[k], mg.p2[k], Lf.nd, uf)
    af = newvec(Lf)
    apply!(Lf, uf, af; masked = false)
    rc = newvec(Lc)
    kcall(be, restrict_kernel, af, mg.p1[k], mg.p2[k], Lf.d_ones, Lf.nd, rc)
    ac = newvec(Lc)
    apply!(Lc, uc, ac; masked = false)
    a = be.host(ac)
    return maximum(abs.(be.host(rc) .- a)) / maximum(abs.(a))
end


# Return a small summary of a mesh that identifies it: the sizes, the total volume and two checksums.
# The sandbox and the cluster node make the same summary for the same mesh program (test T19).
function mesh_digest(m)
    cellSum = 0
    for (i, v) in enumerate(m.cells)
        cellSum += i * Int(v)
    end
    return Dict{String,Any}("nv" => size(m.pts, 1), "nc" => size(m.cells, 1), "cell_volume" => sum(m.cellVol),
                            "point_sum" => sum(m.pts), "cell_checksum" => cellSum, "n_edges" => size(m.edges, 1))
end
