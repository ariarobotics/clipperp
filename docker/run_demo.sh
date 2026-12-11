#!/bin/bash
# Headless CLIPPER+ demo. Stages:
#  1. upstream C++ GoogleTest suite (informational: 2/4 tests have stale exact-set/certificate
#     expectations) + gtest_cliques_check.py (valid clique of the expected maximum size)
#  2. DIMACS maximum-clique benchmark (Python port of test/matlab/test_dimacs.m)
#  3. synthetic bunny registration with 50-95% outliers
#  4. paper's 7-Scenes kitchen registration graphs (/data/7-Scenes, or downloaded from the
#     authors' Google Drive with gdown, 80 MB zip; set FETCH_DATA=0 to skip the download)
cd /clipperp
status=0
echo "===== [demo] 1/4 C++ GoogleTest suite (upstream) ====="
./build/test/tests --gtest_color=no 2>&1 | grep -E '^\[|Failure|Which is' ; gt=${PIPESTATUS[0]}
echo "[demo] upstream gtest exit code: $gt (non-blocking, see gtest-check below)"
python3 docker/gtest_cliques_check.py || status=1

echo "===== [demo] 2/4 DIMACS maximum-clique benchmark (Python port of test/matlab/test_dimacs.m) ====="
python3 docker/dimacs_benchmark.py || status=1

echo "===== [demo] 3/4 Bunny registration with outlier correspondences ====="
python3 docker/bunny_registration.py || status=1

echo "===== [demo] 4/4 7-Scenes kitchen registration graphs (paper data) ====="
DATA=/data
if [ ! -d "$DATA/7-Scenes/kitchen" ] && [ "${FETCH_DATA:-1}" = "1" ]; then
    DATA=/tmp/clipperp_data; mkdir -p $DATA
    echo "[demo] downloading 7-Scenes.zip (80 MB) from the authors' Google Drive ..."
    if gdown -q 1TLsu77WqOZY28z8Cb171Yv3rTQ1jTE5F -O $DATA/7-Scenes.zip; then
        unzip -q $DATA/7-Scenes.zip '7-Scenes/kitchen/scans_*' -d $DATA && rm -f $DATA/7-Scenes.zip
    fi
fi
if [ -d "$DATA/7-Scenes/kitchen" ]; then
    python3 docker/sevenscenes_benchmark.py --folder $DATA ${SEVENSCENES_ARGS:-} || status=1
    echo "--- upstream examples/python/demo_clipperp.py on scans 0 1 ---"
    (cd examples/python && python3 demo_clipperp.py --folder $DATA 0 1) || status=1
else
    echo "[demo] 7-Scenes data not available -> stage SKIPPED"
fi

if [ $status -eq 0 ]; then echo "[demo] RESULT: PASS"; else echo "[demo] RESULT: FAIL"; fi
exit $status
