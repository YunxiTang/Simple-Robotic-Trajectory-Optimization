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

5 of the 8 seeds tried give a valid walk, up from 2 of 5. Of the other three, two have footholds out of
reach, and the refinement of the third diverges.

- [x] Allow more iterations, and skip walks with footholds out of reach
- [x] Make the search step with the foot that lags furthest, and turn long drags into steps
- [ ] Walk the whole metre: the walks now end after 0.7 to 1.0 m
- [ ] Make the refinement faster (4 to 8 minutes per seed) and more reliable with stiff friction
- [ ] Add an option to try seeds until one works

Goal: at least 7 of 10 new seeds give a valid walk, with at most 50 cm of sliding over all four feet
(now about 50 cm for 4 of the 5 valid walks).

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
