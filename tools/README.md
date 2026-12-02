# Tools

- `gen_configs.py OUTDIR`: writes the reference config set (groups `structured`, `triangle`, `tetra`, `hierarchy`, `step`).
  The group `hierarchy` has 8 configs that cover every mesh type, with 3 or 4 levels. Each one gives one `.h5` file for each level.
  The group `step` has 6 configs with a backward-facing step: `gridsplit`, `kuhn`, `kuhn` with periodic z, `triangle` with a circle, `tetra` and `tetra` with periodic z. Two of them have a hierarchy.
- `run_writer_on_configs.sh OUTDIR`: generates the configs and runs the package `Writer` on them.
  The folder is a valid `WRITER_REF_DIR` for `test_writer.jl`.
- `compare_h5.jl REF NEW [--ref-column-major] [--strict]`: bit-by-bit comparison of the `.h5` files of two folders.
  Use the first flag only for a reference written before schema version 1 (column-major matrices).
  A dataset that only the new file has (for example the boundary faces) is not a difference, unless you pass `--strict`.
- `kernel_audit.py [--profile CSV] [--out REPORT.md]`: static audit of the functions that are not kernels
  (step 0b of the GPU plan). The report is `kernel_audit.md`. The file `kernel_audit_profile.csv` is its
  profile input. `step0_times.md` holds the measured times of step 0.
- `kernel_profile.jl OUTDIR`: runs the five mesh types under the Julia profiler. It prints the phase times and
  writes the `profile_*.csv` files that `kernel_audit.py` reads.
- `check_style.py`, `dup_scan.py`, `check_ste.py`: checks of `src/Writer.jl` (house style of the kernels,
  duplicate names, long sentences in comments). Usage: `python3 tools/check_style.py src/Writer.jl`.
- `quality_stats.py FOLDER`: dihedral statistics of every tetrahedral `.h5` file in a folder.
- `measure_large.jl`: measures the time of each phase and the peak memory of the writer on a mesh hierarchy of a circle (2-D) or a sphere (3-D) in a box, with or without boundary layers. Usage: `julia --project=. tools/measure_large.jl DIM MESH_SIZE LEVELS [OUTDIR] [layers]`. The environment variable `DEFLATE` sets the compression. See `large_meshes.md` for the results and for the run on a large machine.
- `hierarchy_multigrid_check.jl`: reads the level files like a solver and checks the hierarchy with a small multigrid code. It builds the prolongation matrix from `fine_vertex_parents`. It checks that the matrix copies linear functions exactly and that the Galerkin product equals the stiffness matrix of the coarse mesh. Then it runs V(2,2)-cycles for a Poisson problem and prints the convergence factor. Usage: `julia --project=. tools/hierarchy_multigrid_check.jl [NAME ...]`. Without a name, the script runs all 18 (211 s on this machine). A periodic direction is allowed: the vertices that are periodic images of each other are one unknown. The names are `triangle_circle`, `gridsplit_stretched`, `kuhn_box`, `tetra_sphere`, `triangle_periodic`, `gridsplit_periodic_x`, `kuhn_periodic`, `kuhn_fully_periodic` `tetra_periodic`, `gridsplit_step`, `kuhn_step`, `triangle_step`, `tetra_step` and `tetra_step_periodic`. Four more configs have boundary layers: `triangle_layers`, `triangle_step_layers`, `tetra_layers` and `tetra_step_layers`. The Gauss-Seidel smoother is a point smoother, so the factor rises with the aspect ratio of the layer cells. A first height of 0.02 on level 0 in `triangle_step_layers` gave the factor 0.727 with 3 levels and a failure. The config now uses 0.06 (factor 0.55). The 4 exactness checks pass for all layer hierarchies to 1e-15.
- `hierarchy_quality.jl`: compares the diagonal rules of the 3-D hierarchy refinement (max-min and the 3 fixed diagonals) on some meshes. For each level it prints the dihedral angles, the radius-edge ratio and the mean-ratio shape. Usage: `julia --project=. tools/hierarchy_quality.jl`.
