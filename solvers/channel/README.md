# Channel flow at Re_tau = 182

This folder holds a solver for turbulent channel flow on tetrahedra. It tests whether the mesh routes of the
writer give correct turbulence statistics. The reference is the DNS of Lee and Moser (2015).

- Route G: `../cases/channel180_kuhn.yaml`, a graded grid of Kuhn tetrahedra.
- Route L: `../cases/channel180_layers.yaml`, boundary layers on both walls and unstructured tetrahedra between them.
- Route E: `../cases/channel180_extruded.yaml` and `../cases/channel180_extruded_z96.yaml`, a 2-D mesh with layers,
  extruded along z with the key `extrude`.

## Method

- Velocity and pressure are linear on the same vertices. Periodic images share one unknown.
- Time: second-order backward difference. The viscous term is implicit.
- Convection is skew-symmetric with exact integration. It is extrapolated from three levels with the weights
  (8, -7, 2)/3.
- Pressure: incremental pressure correction. The multigrid is smoothed aggregation (`amg.jl`). It needs no mesh
  hierarchy.
- The mass matrix is lumped, in the momentum equation and in the velocity correction.
- A uniform body force keeps the bulk velocity at 15.691. Its time mean gives the friction velocity.

Two earlier choices failed and are not in the code:

- A consistent mass in the momentum equation with a lumped mass in the correction. The pressure grew without bound
  after a few hundred steps, at every time step, also without convection.
- The extrapolation weights (2, -1). They keep the scheme stable for convection only up to omega dt = 0.15.

## Files

| File | Content |
|---|---|
| `kernels.jl` | The computing kernels |
| `make_port.jl` | STADE CUDA port of the kernels, written to `../gen/channel_kernels_cuda.jl` |
| `amg.jl` | Pressure multigrid |
| `channel.jl` | Assembly, time step, initial velocity, statistics, state files |
| `run_job.jl` | Main script of the cluster jobs |
| `test_channel.jl` | CPU tests |
| `compare.py` | Comparison with the DNS |

## Tests

```bash
julia --project=. solvers/channel/test_channel.jl
```

The tests use small meshes. They check that convection does no work, the multigrid, laminar channel flow against
the exact solution, a turbulent start over 800 steps and the state file.

## Cluster run

1. Make the inputs: `julia --project=. solvers/make_loader.jl`, `julia --project=. solvers/make_cluster_inputs.jl
   channel180_kuhn channel180_layers channel180_kuhn_small channel180_layers_small` and
   `julia --project=. solvers/channel/make_port.jl`.
2. Write `job_params.jl` with the constant `PARAMS`. See `run_job.jl` for the keys.
3. Build the payload with `../make_job.py` and submit it.

`PARAMS["mode"]` is `run` (production), `check` (GPU parity and timing) or `probe` (short runs at several time
steps). Time steps that ran: 1.0e-3 for `channel180_kuhn`, 8.0e-4 for `channel180_kuhn_x128` and 6.0e-4 for
`channel180_layers`, which became unbounded at 1.0e-3. The extruded cases ran at 6.0e-4. The results are in
`../results.md` (T21).

The job keeps the mesh and the state of the run in `$WORK/channel_ckpt`. A later job with the same `case` and `tag`
continues the run.

The DNS files are not in the repository. Get `LM_Channel_0180_mean_prof.dat` and
`LM_Channel_0180_vel_fluc_prof.dat` from <https://turbulence.oden.utexas.edu>. Then run
`python3 solvers/channel/compare.py DNS_DIR result.json --plot channel.png`.

## Limits of the comparison

The limits were set before the first cluster run: friction Reynolds number and mean velocity within 5 %, and the
peak of each Reynolds stress within 10 %.
