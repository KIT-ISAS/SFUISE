---
venue: RAL
year: 2023
repo: KIT-ISAS__SFUISE
url: https://github.com/KIT-ISAS/SFUISE
commit: 75bf5a3
paper: Continuous-Time Ultra-Wideband-Inertial Fusion
languages: C++
ros: ROS 1 Noetic
upstream_docker: none
replication_files: Dockerfile, docker/run_demo.sh, docker/run_eskf.sh, docker/record_traj.py, docker/bag_gt.py, docker/launch/sfuise_headless.launch
base_image: ros:noetic-ros-base-focal
gpu_required: "no"
data: bundled ISAS-Walk1-3 bags (12 MB); downloaded UTIL dataset.7z (1.86 GB, 5 sequences extracted, 546 MB)
demo: headless SFUISE (EstimationInterface + SplineFusion) on ISAS-Walk1/2/3 at bag rate 1.0, estimate recorded and evaluated with evo APE (position RMSE)
run_command: docker build -t osrr/kit-isas__sfuise:demo . && docker run --rm --cpus=3 -e ROS_DOMAIN_ID=382 osrr/kit-isas__sfuise:demo
result: success
result_detail: "ISAS-Walk1/2/3 SE(3)-aligned APE RMSE 0.116/0.091/0.097 m vs paper 0.117/0.094/0.094 m; UTIL 4 of 5 sequences 0.041-0.083 m aligned (paper Fig. 4 about 0.05-0.1 m), const2-trial3-tdoa3 diverges deterministically; real time at --cpus=3 (30-50 ms per 100 ms window)"
fixes: headless launch file without rviz (docker/launch); anchor_path passed as launch arg; evo pinned with numpy 1.23.5, scipy 1.10.1, rosbags 0.9.16 for Python 3.8; UTIL dataset found as a GitHub release asset (learnsyslab/util-uwb-dataset)
image_size: 3.1 GB
build_minutes: 4
work_minutes: 60
date: "2026-12-07"
---

## Summary

SFUISE (continuous-time B-spline UWB-inertial fusion, ROS Noetic) builds cleanly in a `ros:noetic-ros-base-focal` image with catkin `-j3`. The default container runs the two nodes headless on the three bundled ISAS-Walk bags (ToA) in real time, records the estimated trajectory and evaluates it with evo. The SE(3)-aligned position APE RMSE reproduces the paper's ISAS-Walk table to within 3 mm: 0.116/0.091/0.097 m here vs. 0.117/0.094/0.094 m in the paper.

On the public UTIL TDoA data, 4 of 5 sequences named in the paper give 0.041–0.083 m (aligned). That matches the paper's Fig. 4, which gives about 0.05 m for const1 tdoa2 and about 0.08–0.1 m for const3 tdoa3. The fifth, const2-trial3-tdoa3, diverges at initialization with the single upstream UTIL config, and does so on every run. The UTIL-toolbox ESKF baseline was also run: 0.11–0.33 m.

## Repository

- `sfuise/src/EstimationInterface.cpp` is the front end. It down-samples and republishes the data, and samples the spline at ground-truth stamps onto `nav_msgs/Path` topics.
- `sfuise/src/SplineFusion.cpp` is the back end: a sliding-window spline fit with a custom LM solver over SuiteSparse CHOLMOD, plus online calibration of the UWB-to-navigation frame, gravity and biases.
- There is one config and one launch file per data set (UTIL; ISAS-Walk1/2/3). The upstream launch files start rviz.
- Message packages: `cf_msgs` (UTIL/Crazyflie), `isas_msgs`, `sfuise_msgs`.
- `dataset/ISAS-Walk{1,2,3}.bag` is the authors' own ToA data (12 MB).
- There is no Docker setup and there are no tests.

## Steps

1. Read the README, CMake files, launch files, configs and both nodes.
   - The estimate is only published as `nav_msgs/Path` on `/EstimationInterface/bspline_optimization_old` (marginalized part) and `..._window` (current window), sampled at ground-truth stamps.
   - The backend's average runtime per window, in ms, is included in `/SplineFusion/est_window`.
2. Fetched the paper (arXiv 2301.09033).
   - ISAS-Walk table: SFUISE 0.117/0.094/0.094, GUIF 0.143/0.098/0.229, ESKF 0.225/0.245/0.270 m.
   - UTIL results appear only as plots (Fig. 4).
   - Runtime: 42.3 ms (tdoa2) and 37.2 ms (tdoa3) per 10 Hz window on an i7-12800H.
   - The paper does not state an alignment method.
3. UTIL data: the project web page has no direct links. Its source points to the GitHub releases page. The release asset `dataset.7z` (1.86 GB, no sign-up) was downloaded from `https://github.com/learnsyslab/util-uwb-dataset/releases/download/dataset-v1.0/dataset.7z`. From it I extracted the rosbag and csv files for the five sequences named in the paper (const1-trial1-tdoa2, const1-trial6-tdoa2, const2-trial3-tdoa3, const3-trial4-tdoa3, const3-trial5-tdoa3), plus `survey-results/`.
4. Wrote the `Dockerfile` and the `docker/` helpers:
   - a headless launch file (the same two nodes, no rviz/TF, `anchor_path` as a launch arg so the tracked config is untouched);
   - `record_traj.py`, which merges the old path and the last window into TUM on shutdown;
   - `bag_gt.py`, which writes ground truth from the bag to TUM;
   - `run_demo.sh`, which starts a roscore on port 11682 (11300+ROS_DOMAIN_ID), restarts the nodes per sequence and plays the bag at `RATE` (default 1.0).
   The first build took about 3 min and succeeded with one compiler-warning package.
5. First run: evo crashed with `AttributeError: module 'numpy' has no attribute 'typeDict'`, because pip's new numpy clashed with Ubuntu's scipy. Pinning numpy/scipy in pip led to the next error, `ModuleNotFoundError: No module named 'rosbags.serde.serdes'`, so I pinned `rosbags==0.9.16` for evo 1.25.2.
6. ISAS-Walk evaluation:
   - Unaligned RMSE is about 2.6–2.7 m. The estimate is expressed in the UWB-anchor frame, whose anchors are set by hand (0,0,0), (5.5,0,0)…, while ground truth is in the VIVE frame. No transform between them is provided.
   - With SE(3) Umeyama alignment the paper's numbers come out almost exactly, so the paper evidently aligns.
   - I changed the PASS criterion to aligned RMSE < 0.5 m.
7. UTIL runs at rate 1.0 (`run_demo.sh util ...`):
   - 4/5 sequences are fine.
   - const2-trial3-tdoa3 diverges from the very first window (positions around 1e9 m). I reran it with the same outcome (aligned RMSE 3.7e6 m).
   - The csv shows nothing abnormal in that sequence: no NaNs and value ranges similar to const3. The likely cause is the single upstream UTIL config (written for tdoa2, const1) not fitting this sequence's initialization. I stopped there because of the time box.
8. Baseline: the UTIL toolbox ESKF (`scripts/estimation/main.py`, pinned commit fef243a, default parameters; the script down-samples UWB by 8), run on the csv versions of the same five sequences with `docker/run_eskf.sh`.
9. Final clean run of the default container on ISAS-Walk (output below).

## Result

Default demo (`docker run ... osrr/kit-isas__sfuise:demo`), host load about 9–12 (uptime 1-min average), `--cpus=3`:

```
[record] wrote 2955 poses to /out/Walk1.est.tum; spline windows=591; avg backend runtime per window=49.67811515228428 ms
[demo] Walk1: bag duration 62.7s, playback wall time 64.2s at rate 1.0; load: 11.77 10.58 10.02
[demo] Walk1: APE RMSE pos unaligned=2.692860 m, SE3-aligned=0.116187 m, paper=0.117 m
[record] wrote 3800 poses to /out/Walk2.est.tum; spline windows=760; avg backend runtime per window=30.19397798684214 ms
[demo] Walk2: bag duration 78.5s, playback wall time 80.2s at rate 1.0; load: 9.26 10.16 9.93
[demo] Walk2: APE RMSE pos unaligned=2.639265 m, SE3-aligned=0.091031 m, paper=0.094 m
[record] wrote 4080 poses to /out/Walk3.est.tum; spline windows=816; avg backend runtime per window=37.16615265318621 ms
[demo] Walk3: bag duration 84.2s, playback wall time 86.1s at rate 1.0; load: 10.70 10.44 10.05
[demo] Walk3: APE RMSE pos unaligned=2.627821 m, SE3-aligned=0.097048 m, paper=0.094 m
[demo] RESULT: PASS
```

All three aligned values are identical to the first run (backend 34/30/40 ms per window there).

UTIL, SFUISE (rate 1.0, `--cpus=3`, host load 9–12). For the ESKF baseline, the toolbox's own RMSE is in the Vicon frame and unaligned.

| Sequence | SFUISE unaligned | SFUISE SE(3)-aligned | ESKF (UTIL toolbox) | Paper Fig. 4 (read off plot) SFUISE / ESKF |
|---|---|---|---|---|
| const1-trial1-tdoa2 | 0.179 | 0.041 | 0.108 | ~0.05 / ~0.10 |
| const1-trial6-tdoa2 | 0.189 | 0.048 | 0.123 | ~0.05 / ~0.12 |
| const2-trial3-tdoa3 | diverged (1e10) | diverged (3.7e6) | 0.142 | ~0.07 / ~0.10 |
| const3-trial4-tdoa3 | 0.253 | 0.083 | 0.309 | ~0.08 / ~0.15 |
| const3-trial5-tdoa3 | 0.258 | 0.077 | 0.327 | ~0.08 / ~0.13 |

- Real-time behaviour: the backend averaged 35–40 ms per 100 ms window on UTIL (paper: 37–42 ms on an i7-12800H) and 30–50 ms on ISAS-Walk. Bag playback at rate 1.0 finished within 1–2 s of the bag duration, so the system kept up in real time under `--cpus=3` and a host load of about 9–12. `docker stats` showed about 2 cores in use.
- Each ESKF run took 6–13 s of wall time (offline Python).

## How to reproduce

```
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/KIT-ISAS__SFUISE.git
cd KIT-ISAS__SFUISE
docker build --progress=plain -t osrr/kit-isas__sfuise:demo .
# ISAS-Walk1-3 (bundled bags), prints [demo] RESULT: PASS|FAIL
docker run --rm --cpus=3 --name osrr_sfuise -e ROS_DOMAIN_ID=382 -v <out>:/out osrr/kit-isas__sfuise:demo

# UTIL (TDoA): download https://github.com/learnsyslab/util-uwb-dataset/releases/download/dataset-v1.0/dataset.7z
# and extract into <util> (so that <util>/dataset/flight-dataset/{rosbag-data,csv-data,survey-results} exist), e.g.
#   7z x -o<util> dataset.7z "dataset/flight-dataset/survey-results/*" dataset/flight-dataset/rosbag-data/const1/const1-trial1-tdoa2.bag ... -r
docker run --rm --cpus=3 --name osrr_sfuise -e ROS_DOMAIN_ID=382 -v <util>:/util:ro -v <out>:/out osrr/kit-isas__sfuise:demo \
  /opt/demo/run_demo.sh util const1-trial1-tdoa2 const1-trial6-tdoa2 const3-trial4-tdoa3 const3-trial5-tdoa3
# ESKF baseline of the UTIL toolbox (needs the csv files)
docker run --rm --cpus=3 -v <util>:/util:ro osrr/kit-isas__sfuise:demo /opt/demo/run_eskf.sh const1-trial1-tdoa2
```

The `RATE` env var sets the rosbag play rate. Outputs (est/gt TUM files, node logs) go to `/out`.

## Limitations / notes

- **Alignment.** The paper does not say how it aligns. Its ISAS-Walk values are reproduced only with SE(3) Umeyama alignment, because the estimate lives in the hand-defined UWB-anchor frame and ground truth in the VIVE frame. On UTIL (anchors surveyed in the Vicon frame) the unaligned error is 0.18–0.26 m, and only the aligned values match Fig. 4. The demo prints both.
- **const2-trial3-tdoa3** diverges at initialization with the upstream `config_test_util.yaml`, on two runs. I did not investigate per-sequence tuning; the paper says it used no fine-tuning, so its exact UTIL configuration may differ.
- **Coverage.** Only 5 of the 79 UTIL sequences were run (those named in the paper), and paper UTIL values were read off the Fig. 4 plot. GUIF (the authors' graph-based baseline) is not public, so it was not run.
- **Timing.** Results depend on real-time message timing (ROS queues, wall-clock playback), so small run-to-run differences are possible. ISAS-Walk1/2/3 gave identical RMSE in two runs.
- **CPU only.** Everything runs on CPU, headless, with no GPU needed.
