"""Outlier-robust point cloud registration with CLIPPER+ on the bundled Stanford bunny.

Mirrors examples/python/demo_pointcloud_register.py (consistency graph from pairwise
distance preservation -> CLIPPER+ maximal clique -> rigid transform), but with
synthetic correspondences generated from test/data/bun10k.ply so no download is needed.
"""
import argparse, sys, time
import numpy as np
from scipy.spatial.transform import Rotation
import clipperpluspy


def read_ply_xyz(path):
    with open(path, 'rb') as f:
        n = None
        while True:
            line = f.readline().decode('ascii', 'ignore').strip()
            if line.startswith('format'):
                assert 'binary_little_endian' in line, line
            if line.startswith('element vertex'):
                n = int(line.split()[-1])
            if line == 'end_header':
                break
        return np.frombuffer(f.read(n * 12), dtype='<f4').reshape(n, 3).astype(float)


def arun(A, B):
    """R, t minimising ||R A + t - B|| (A, B: Nx3)."""
    ca, cb = A.mean(0), B.mean(0)
    H = (A - ca).T @ (B - cb)
    U, _, Vt = np.linalg.svd(H)
    D = np.diag([1, 1, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return R, cb - R @ ca


def run(points, n_assoc, outlier_ratio, noise, eps, rng):
    R_gt = Rotation.random(random_state=rng).as_matrix()
    t_gt = rng.uniform(-1, 1, 3)
    idx = rng.choice(len(points), n_assoc, replace=False)
    src = points[idx]
    dst = src @ R_gt.T + t_gt + rng.normal(0, noise, src.shape)
    n_out = int(round(outlier_ratio * n_assoc))
    out_idx = rng.choice(n_assoc, n_out, replace=False)
    # outliers: target replaced by a random (wrong) bunny point, transformed
    dst[out_idx] = points[rng.choice(len(points), n_out)] @ R_gt.T + t_gt
    inliers = np.setdiff1d(np.arange(n_assoc), out_idx)

    d_src = np.linalg.norm(src[:, None] - src[None], axis=2)
    d_dst = np.linalg.norm(dst[:, None] - dst[None], axis=2)
    adj = (np.abs(d_src - d_dst) <= eps).astype(float)
    np.fill_diagonal(adj, 0)

    t0 = time.perf_counter()
    size, clique, cert = clipperpluspy.clipperplus_clique(adj)
    dt = time.perf_counter() - t0
    clique = np.array(sorted(clique))
    R, t = arun(src[clique], dst[clique])
    rot_err = np.degrees(np.linalg.norm(Rotation.from_matrix(R.T @ R_gt).as_rotvec()))
    trans_err = np.linalg.norm(t - t_gt)
    inter = len(set(clique) & set(inliers))
    return dict(size=size, n_in=len(inliers), prec=inter / len(clique), rec=inter / len(inliers),
                rot=rot_err, trans=trans_err, dt=dt, cert=cert)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--ply', default='/clipperp/test/data/bun10k.ply')
    p.add_argument('--n-assoc', type=int, default=500)
    p.add_argument('--outlier-ratio', type=float, nargs='*', default=[0.5, 0.8, 0.9, 0.95])
    p.add_argument('--trials', type=int, default=3)
    p.add_argument('--seed', type=int, default=0)
    args = p.parse_args()

    pts = read_ply_xyz(args.ply)
    pts = (pts - pts.mean(0)) / np.ptp(pts, axis=0).max()   # unit-size bunny
    noise, eps = 0.002, 0.02
    print(f"[bunny] {len(pts)} points, {args.n_assoc} putative correspondences, noise sigma={noise}, eps={eps}")
    print(f"{'outl':>5s} {'trial':>5s} {'|clique|':>8s} {'#inl':>5s} {'prec':>5s} {'rec':>5s} {'rot[deg]':>8s} {'trans':>7s} {'time[s]':>8s}")
    rng = np.random.default_rng(args.seed)
    ok = True
    for r in args.outlier_ratio:
        for k in range(args.trials):
            res = run(pts, args.n_assoc, r, noise, eps, rng)
            good = res['rot'] < 2.0 and res['trans'] < 0.02
            ok &= good
            print(f"{r:5.2f} {k:5d} {res['size']:8d} {res['n_in']:5d} {res['prec']:5.2f} {res['rec']:5.2f} "
                  f"{res['rot']:8.3f} {res['trans']:7.4f} {res['dt']:8.4f} {'ok' if good else 'BAD'}")
    print(f"[bunny] {'PASS' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
