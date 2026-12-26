# Periodic hill at Re = 5600

This folder runs the flow over periodic hills with the channel solver of `../channel/`. It tests an extruded mesh
with a curved wall, separation and reattachment. The reference is the DNS of Xiao et al. (2020).

## Geometry

The hill of Mellen et al. (2000) has the height 1. The period is 9, the channel height 3.036 and the span 4.5.
The configs move the crest to x = 4.5, so the hill is one polygon that stands on the floor. The writer needs no
new feature for it. The coordinate of the literature, with the crest at 0, is (x - 4.5) mod 9.

The config `hill5600_box` adds one size box behind the hill top, from x/h = 0 to 2 and y = 0.55 to 1.25. The target
size in the box is 0.035, half of the size in the rest of the core. The other settings equal those of `hill5600`.

## Method

- Kernels, time step and multigrid: `../channel/`.
- The viscosity is 1/5600. A uniform body force keeps the bulk velocity above the crest at 1.
- Walls: the face markers 3 (floor), 4 (top) and 100 (hill).
- Statistics: 10 profiles of 48 points and a line 0.01 above the lower wall, each averaged along z.

## Files

| File | Content |
|---|---|
| `make_config.py` | Writes `hill5600.yaml`, `hill5600_box.yaml` and `hill5600_small.yaml` in `../cases/` |
| `hill.jl` | Geometry, initial velocity, sample lines, profiles |
| `run_job.jl` | Main script of the cluster jobs |
| `test_hill.jl` | CPU tests |
| `compare.py` | Comparison with the DNS, with the pass limits |

## Tests

```bash
julia --project=. solvers/hill/test_hill.jl
```

## Cluster run

1. Make the inputs: `julia --project=. solvers/make_loader.jl`, `julia --project=. solvers/make_cluster_inputs.jl
   hill5600_box hill5600_small` and `julia --project=. solvers/channel/make_port.jl`.
2. Write `job_params.jl` with the constant `PARAMS`. See `run_job.jl` for the keys.
3. Build the payload with `../make_job.py` and submit it.

The mode `check` tries several time steps. The mode `run` makes the production run. The job keeps the mesh and the
state in `$WORK/hill_ckpt`. A later job with the same `case` and `tag` continues the run.

## Reference data

The DNS files are not in the repository. Clone <https://github.com/xiaoh/para-database-for-PIML> and pass the
folder `pehill-29-cases-DNS/alph10-9-3036`:

```bash
python3 solvers/hill/compare.py DNS_DIR result.json --plot hill.png
```

The columns that these files call rms hold variances.

## Pass limits

They were fixed before the first cluster run. The results are in `../results.md`.

| Quantity | Limit |
|---|---|
| Mean velocity U | Root mean square difference on each profile at most 0.05 bulk velocities |
| Peak of u'u', v'v', w'w' and -u'v' over all profiles | Within 15 % of the DNS |
| Reattachment length | Within 10 % of the measured 4.83 (4.35 to 5.31) |
