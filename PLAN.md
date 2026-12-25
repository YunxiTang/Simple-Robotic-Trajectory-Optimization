# Plan: fixing the limitations of HM-DDP

Status: 25 December 2026. The current limitations are listed in
[hm_ddp/README.md](hm_ddp/README.md#limitations).

## Done

- [x] Restarts when a solve gets stuck at an infeasible point
- [x] Constraint Jacobians are optional, models may have actuator states, and any phase count works
- [x] Less foot creep in the trot (`--impratio 30 100`)
- [x] ANYmal walks without a foot schedule (`examples/quadruped_walk.py`, experimental)
- [x] Merging phases no longer accepts a motion in which the robot fell

## 1. Reliable walking without a foot schedule

The version on `main` gives a valid walk for 2 of 5 seeds. There are two causes: the search drags a
foot until its footholds are out of reach, or the refinement does not meet the constraints.

- [ ] Allow more iterations, and skip walks with footholds out of reach (written, being tested)
- [ ] Make the search step a foot before it lags out of reach
- [ ] Add an option to try seeds until one works

Goal: at least 7 of 10 new seeds give a valid walk, with at most 50 cm of sliding over all four feet
(about 60 cm on `main`).

## 2. Magic cube in the Sharpa hand

- [ ] Move the shared parts of both random searches into `hm_ddp/search.py`
- [ ] Average the best samples, as the walking search does

Goal: 16 of 20 tries (now 11), and 5 of 9 with 30 % less friction (now 1).

## 3. CUDA check and benchmark

The CUDA path has never run. On a PC with an NVIDIA GPU:

```sh
cd hm_ddp
uv sync --extra warp
uv run --extra warp pytest -q tests/test_warp.py
uv run --extra warp python tools/benchmark_gpu.py  # writes benchmark_gpu.json
```

- [ ] The Warp tests pass on CUDA
- [ ] Benchmark of simulation, copying and the backward pass

## 4. GPU speed

- [ ] Run the random searches on the GPU without copying states to the CPU. For the walk, 4,096 samples
      were barely better than 1,024, so the expected gain is time, not quality.
- [ ] Move the backward pass to the GPU, only if the benchmark shows that it is the bottleneck

## Not planned

- Solutions remain local.
- A single plan still needs `MPC` to handle pushes.
