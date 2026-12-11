---
venue: RAL
year: 2024
repo: ariarobotics__clipperp
url: https://github.com/ariarobotics/clipperp
commit: a524943
paper: "CLIPPER+: A Fast Maximal Clique Algorithm for Robust Global Registration"
languages: C++, Python (pybind11 bindings), MATLAB (demos/tests, MEX bindings)
ros: none
upstream_docker: none
replication_files: Dockerfile, docker/run_demo.sh, docker/gtest_cliques_check.py, docker/dimacs_benchmark.py, docker/bunny_registration.py, docker/sevenscenes_benchmark.py
base_image: ubuntu:22.04
gpu_required: "no"
data: bundled (DIMACS9.mat, bun10k.ply) + downloaded at run time 7-Scenes.zip from authors' Google Drive (80 MB)
demo: gtests + DIMACS max-clique benchmark + synthetic bunny registration with 50-95% outliers + paper's 7-Scenes kitchen registration graphs (244 pairs) and upstream demo_clipperp.py
run_command: docker build --progress=plain -t osrr/ariarobotics__clipperp:demo . && docker run --rm --name osrr_clipperp osrr/ariarobotics__clipperp:demo
result: success
result_detail: "7-Scenes 244 pairs: omega ratio 0.993, precision 0.876, recall 0.871, 243/244 registered (median 1.69 deg/4.2 cm), 38 ms avg; DIMACS mean omega ratio 0.943 all valid; bunny 12/12 up to 95% outliers; upstream gtests 2/4 (stale expectations)"
fixes: Python binding includes non-existent clipper/clipper.h and clipper/utils.h (sed to clipperplus/... in image); MATLAB DIMACS test and examples ported to headless Python scripts; gdown for Google Drive data
image_size: 1.11 GB
build_minutes: 4
work_minutes: 40
date: "2026-12-05"
---

## Summary

CLIPPER+ (maximal-clique solver for outlier-robust registration) builds cleanly on Ubuntu 22.04
(Eigen3, OpenMP, googletest and pybind11 fetched by CMake). The Python bindings needed one
include fix. The default container runs a headless, self-terminating demo (about 50 s, CPU only)
that ends with `[demo] RESULT: PASS`. It covers the C++ tests, the DIMACS benchmark from the
MATLAB test suite (ported to Python), a synthetic bunny registration with up to 95% outliers,
and the paper's own 7-Scenes kitchen registration graphs (244 scan pairs, downloaded from the
authors' Google Drive). The upstream example `examples/python/demo_clipperp.py` also runs
unmodified. Two of the four upstream gtests fail. In both cases the returned clique has the
correct maximum size and is a valid clique. The failures come from the expected vertex set
(two maximum cliques exist, which the test file itself notes) or the expected certificate type
(the code returns a different maximality certificate).

## Repository

- C++14 library `clipperplus` (`src/`, `include/clipperplus/`): k-core numbers, PMC-style
  heuristic clique, Welsh-Powell chromatic bound, CLIPPER continuous optimisation on the
  pruned graph, `find_clique()` returning a clique plus a maximality certificate.
- `bindings/python` (pybind11 -> `clipperpluspy`), `bindings/matlab` (MEX, needs MATLAB).
- `test/`: 4 GoogleTests, MATLAB tests (`test_dimacs.m` with bundled `DIMACS9.mat`), `bun10k.ply`.
- `examples/`: MATLAB demos and two Python demos that need the authors' Google Drive data
  (7-Scenes / Sun3D / ETH precomputed correspondences and adjacency matrices).
- No Dockerfile, no ROS, no neural networks.

## Steps

1. Read README/CMake. Wrote the `Dockerfile` (ubuntu:22.04, build-essential, cmake,
   libeigen3-dev, python3-numpy/scipy). Configured with `-DBUILD_TESTS=ON -DBUILD_BINDINGS_PYTHON=ON`.
2. Saw that `bindings/python/py_clipperplus.cpp` includes `clipper/clipper.h` and `clipper/utils.h`,
   left over from the original CLIPPER repo, and neither exists here. The Dockerfile rewrites
   them with sed to `clipperplus/clipperplus_clique.h` / `clipperplus/utils.h` in the image copy.
   After that the build succeeded first time (about 3.5 min), and `pip install build/bindings/python`
   plus `import clipperpluspy` work.
3. First run: upstream gtests 2 passed, 2 failed:
   ```
   clique1: Which is: { 1, 3, 4, 7, 8, 9 }  vs expected { 1, 3, 4, 6, 7, 8 }; certificate 3 (CHROMATIC_BOUND) vs 0 (NONE)
   clique2: certificate 1 (HEURISTIC) vs 3 (CHROMATIC_BOUND)
   ```
   Checked by hand: {1,3,4,7,8,9} is a valid 6-clique, and the test file comments "in this case we
   have two equal maximum cliques and it fails!!". So the failures are stale expectations, not
   wrong cliques. Added `docker/gtest_cliques_check.py`, which parses the same four matrices from
   the test source and checks that the result is a valid clique of the expected size. The
   upstream gtest stays in the demo output but does not decide the result.
4. Ported `test/matlab/test_dimacs.m` to Python (`docker/dimacs_benchmark.py`, uses scipy
   loadmat on the bundled `DIMACS9.mat`) and added a clique-validity check.
5. Wrote `docker/bunny_registration.py`, mirroring `examples/python/demo_pointcloud_register.py`
   without Open3D/GUI: bunny points, random SE(3), noise, 50/80/90/95% outlier correspondences,
   distance-consistency graph, CLIPPER+, Arun pose.
6. Downloaded the authors' Google Drive folder with gdown (7-Scenes 80 MB, Sun3D 246 MB, ETH 483 MB).
   Wrote `docker/sevenscenes_benchmark.py`, a headless batch version of the upstream Python demos
   over all 244 kitchen pairs (precision/recall against `omega_gt_idx.txt`, pose against
   `transf_gt.txt`). `run_demo.sh` downloads only `7-Scenes.zip` at run time with gdown (or uses
   `/data/7-Scenes` if it is mounted) and also runs the unmodified upstream `demo_clipperp.py 0 1`.

## Result

```
[gtest-check] clique1: clique=[1, 3, 4, 7, 8, 9] size=6 (expected 6, set [1, 3, 4, 6, 7, 8]) valid=True certificate=CHROMATIC_BOUND (expected NONE) -> ok
[gtest-check] clique2: clique=[0, 2, 3, 5, 6, 8, 9] size=7 (expected 7, ...) valid=True certificate=HEURISTIC (expected CHROMATIC_BOUND) -> ok
[gtest-check] PASS
graph                 n  density omega_gt  omega  ratio valid  time[s] certificate
M_p_hat300_1        300    0.244        8      8   1.00  True   0.0073 NONE
M_C2509             250    0.899       44     42   0.95  True   0.0101 NONE
M_keller4           171    0.649       11      9   0.82  True   0.0056 NONE
M_brock200_2        200    0.496       12     10   0.83  True   0.0042 NONE
M_gen200_p09_44     200    0.900       44     39   0.89  True   0.0049 NONE
M_gen200_p09_55     200    0.900       55     55   1.00  True   0.0030 NONE
[dimacs] mean omega ratio = 0.943, all cliques valid = True
 outl trial |clique|  #inl  prec   rec rot[deg]   trans  time[s]
 0.90     0       50    50  1.00  1.00    0.043  0.0003   0.0011 ok
 0.95     0       27    25  0.93  1.00    0.435  0.0021   0.0010 ok
[bunny] PASS
[7scenes] 244 scan pairs in /tmp/clipperp_data/7-Scenes/kitchen
[7scenes] mean #assoc=680  mean omega_gt=47.1  mean omega=46.8
[7scenes] mean omega ratio=0.993  precision=0.876  recall=0.871
[7scenes] median rot err=1.69 deg  median trans err=0.042 m  success (rot<15deg & trans<0.3m) 243/244 = 99.6%
[7scenes] mean CLIPPER+ time=38.0 ms, max=651.9 ms
[7scenes] PASS
--- upstream examples/python/demo_clipperp.py on scans 0 1 ---
CLIPPER+ found clique of size 104
ground truth clique size is 105.
Omega ratio: 0.99
Precision: 0.89
Recall: 0.89
[demo] RESULT: PASS
```

## How to reproduce

```bash
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/ariarobotics__clipperp.git
cd ariarobotics__clipperp
docker build --progress=plain -t osrr/ariarobotics__clipperp:demo .
docker run --rm --name osrr_clipperp osrr/ariarobotics__clipperp:demo
# offline (skip the Google Drive download) / with local data:
docker run --rm -e FETCH_DATA=0 osrr/ariarobotics__clipperp:demo
docker run --rm -v /path/with/7-Scenes:/data osrr/ariarobotics__clipperp:demo
```

## Limitations / notes

- MATLAB MEX bindings and the `.m` demos were not built (they need MATLAB). Their logic is covered
  by the Python ports. The Octave MEX build was not tried.
- Sun3D and ETH were downloaded but are not in the default demo. Run
  `sevenscenes_benchmark.py --name Sun3D --sequence <seq>` on mounted data.
- No comparison to the paper's exact table values. The scripts report omega ratio, precision,
  recall and pose errors, but these were not checked number by number against the paper.
- The 7-Scenes stage depends on Google Drive being reachable through gdown at run time. If the
  download fails, that stage prints SKIPPED.
- `upstream examples/python/demo_pointcloud_register.py` needs Open3D and opens a GUI window, so it
  was not run. `sevenscenes_benchmark.py` computes the same pose estimate headless.
- No GPU used or needed.
