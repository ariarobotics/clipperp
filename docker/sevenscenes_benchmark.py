"""CLIPPER+ on the paper's 7-Scenes (kitchen) registration graphs, headless batch version of
examples/python/demo_clipperp.py + demo_pointcloud_register.py (no Open3D / GUI).

For every scans_<i>_<j> folder: load the precomputed adjacency adj.txt, run CLIPPER+,
compare with the ground-truth inlier clique (omega_gt_idx.txt), estimate the relative pose
from the clique correspondences (Arun/Kabsch, source=feat2 -> target=feat1) and compare
with transf_gt.txt.
"""
import argparse, pathlib, sys, time
import numpy as np
from scipy.spatial.transform import Rotation
import clipperpluspy


def arun(A, B):
    ca, cb = A.mean(0), B.mean(0)
    U, _, Vt = np.linalg.svd((A - ca).T @ (B - cb))
    D = np.diag([1, 1, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return R, cb - R @ ca


p = argparse.ArgumentParser()
p.add_argument('--folder', default='/data')
p.add_argument('--name', default='7-Scenes')
p.add_argument('--sequence', default='kitchen')
p.add_argument('--max-pairs', type=int, default=0, help='0 = all')
p.add_argument('--verbose', action='store_true')
args = p.parse_args()

seq = pathlib.Path(args.folder) / args.name / args.sequence
pairs = sorted(seq.glob('scans_*_*'), key=lambda d: tuple(int(x) for x in d.name.split('_')[1:]))
if args.max_pairs:
    pairs = pairs[:args.max_pairs]
print(f"[7scenes] {len(pairs)} scan pairs in {seq}")

rows = []
for d in pairs:
    adj = np.loadtxt(d / 'adj.txt')
    gt = set((np.loadtxt(d / 'omega_gt_idx.txt', ndmin=1).astype(int) - 1).tolist())  # MATLAB 1-based
    t0 = time.perf_counter()
    size, clique, cert = clipperpluspy.clipperplus_clique(adj)
    dt = time.perf_counter() - t0
    inter = len(set(clique) & gt)
    prec, rec = inter / max(len(clique), 1), inter / max(len(gt), 1)

    feat1, feat2 = np.loadtxt(d / 'feat1.txt'), np.loadtxt(d / 'feat2.txt')
    assoc = np.loadtxt(d / 'assoc_putative.txt').astype(int) - 1
    c = np.array(clique)
    R, t = arun(feat2[assoc[c, 1]], feat1[assoc[c, 0]])
    T = np.loadtxt(d / 'transf_gt.txt')
    rot = np.degrees(np.linalg.norm(Rotation.from_matrix(R.T @ T[:3, :3]).as_rotvec()))
    tr = np.linalg.norm(t - T[:3, 3])
    rows.append((adj.shape[0], len(gt), size, size / max(len(gt), 1), prec, rec, rot, tr, dt))
    if args.verbose:
        print(f"{d.name:12s} n={adj.shape[0]:5d} omega_gt={len(gt):4d} omega={size:4d} prec={prec:.2f} rec={rec:.2f} "
              f"rot={rot:6.2f}deg trans={tr:.3f}m t={dt:.4f}s cert={cert}")

a = np.array(rows)
succ = (a[:, 6] < 15) & (a[:, 7] < 0.3)   # common 3DMatch-style success criterion
print(f"[7scenes] mean #assoc={a[:,0].mean():.0f}  mean omega_gt={a[:,1].mean():.1f}  mean omega={a[:,2].mean():.1f}")
print(f"[7scenes] mean omega ratio={a[:,3].mean():.3f}  precision={a[:,4].mean():.3f}  recall={a[:,5].mean():.3f}")
print(f"[7scenes] median rot err={np.median(a[:,6]):.2f} deg  median trans err={np.median(a[:,7]):.3f} m  "
      f"success (rot<15deg & trans<0.3m) {succ.sum()}/{len(a)} = {succ.mean()*100:.1f}%")
print(f"[7scenes] mean CLIPPER+ time={a[:,8].mean()*1000:.1f} ms, max={a[:,8].max()*1000:.1f} ms")
ok = a[:, 4].mean() > 0.8 and succ.mean() > 0.8
print(f"[7scenes] {'PASS' if ok else 'FAIL'}")
sys.exit(0 if ok else 1)
