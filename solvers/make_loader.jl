# Write solvers/gen/loader.jl: the functions load_mesh and load_hierarchy of Writer, with the
# functions that they call, and no other package than HDF5. The cluster uses this file,
# because it has no YAML and no STADE package. Usage: julia --project=. solvers/make_loader.jl
using Writer
const SOLVERS = @__DIR__
exprs, texts = Writer.writer_split_items(Writer.writer_body_text())
keep = Writer.writer_needed_items(exprs, [:load_mesh, :load_hierarchy])
gen = joinpath(SOLVERS, "gen")
mkpath(gen)
parts = [Writer.writer_clean_text(texts[k]) for k in eachindex(texts) if keep[k]]
out = joinpath(gen, "loader.jl")
write(out, "# Loader of the mesh files, extracted from Writer by make_loader.jl.\nusing HDF5\nusing LinearAlgebra\n\n" * join(parts, "\n\n") * "\n")
println("wrote $out ($(filesize(out)) bytes, $(count(keep)) items)")
