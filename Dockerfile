# CLIPPER+ (RAL 2024) -- C++ library, GoogleTest suite and Python bindings in one image.
#
# Build:   docker build --progress=plain -t osrr/ariarobotics__clipperp:demo .
#
# Run the headless demo (default CMD; CPU only, ~1 min):
#          docker run --rm --name osrr_clipperp osrr/ariarobotics__clipperp:demo
#   1. C++ GoogleTest suite (build/test/tests; informational, 2/4 have stale expectations)
#      + docker/gtest_cliques_check.py (same graphs: valid clique of the expected max size)
#   2. DIMACS benchmark from test/matlab/test_dimacs.m, ported to Python (bundled DIMACS9.mat)
#   3. Outlier-robust registration of the bundled Stanford bunny (test/data/bun10k.ply):
#      synthetic rigid transform + noise + 50-95% outlier correspondences, consistency
#      graph -> CLIPPER+ maximal clique -> Arun/Kabsch pose -> rotation/translation error
#   4. Paper data: 7-Scenes kitchen registration graphs (244 scan pairs), downloaded at run time
#      from the authors' Google Drive (80 MB zip, gdown) unless mounted at /data/7-Scenes;
#      precision/recall vs. ground-truth inlier clique + pose error; plus the upstream
#      examples/python/demo_clipperp.py on scans 0-1.  FETCH_DATA=0 skips the download.
#   Ends with "[demo] RESULT: PASS|FAIL".
#
# Other entry points:
#          docker run --rm osrr/ariarobotics__clipperp:demo /clipperp/build/test/tests
#          docker run --rm osrr/ariarobotics__clipperp:demo python3 /clipperp/docker/dimacs_benchmark.py
#          docker run --rm osrr/ariarobotics__clipperp:demo python3 /clipperp/docker/bunny_registration.py --outlier-ratio 0.9
#          # paper datasets (Google Drive, see examples/README.md) unzipped and mounted at /data:
#          docker run --rm -v /path/to/data:/data osrr/ariarobotics__clipperp:demo   # uses /data/7-Scenes
#          docker run --rm -v /path/to/data:/data -w /clipperp/examples/python osrr/ariarobotics__clipperp:demo \
#              python3 demo_clipperp.py --folder /data 0 1

FROM ubuntu:22.04

ENV DEBIAN_FRONTEND=noninteractive PIP_NO_CACHE_DIR=1

RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential cmake git ca-certificates lsb-release \
        libeigen3-dev python3-dev python3-pip python3-numpy python3-scipy \
        python3-networkx python3-matplotlib unzip \
    && rm -rf /var/lib/apt/lists/* \
    && python3 -m pip install gdown==5.2.0

COPY . /clipperp
WORKDIR /clipperp

# Fix (in the image copy only): the Python binding still includes the headers of the
# original CLIPPER library ("clipper/clipper.h", "clipper/utils.h"), which do not exist here.
RUN sed -i -e 's|#include "clipper/clipper.h"|#include "clipperplus/clipperplus_clique.h"|' \
           -e 's|#include "clipper/utils.h"|#include "clipperplus/utils.h"|' \
           bindings/python/py_clipperplus.cpp

RUN cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON -DBUILD_BINDINGS_PYTHON=ON \
        -DPYTHON_EXECUTABLE=/usr/bin/python3 \
    && cmake --build build -j"$(nproc)" \
    && python3 -m pip install build/bindings/python \
    && python3 -c "import clipperpluspy; print('clipperpluspy', clipperpluspy.__version__)"

CMD ["bash", "/clipperp/docker/run_demo.sh"]
