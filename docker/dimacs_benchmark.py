"""Python port of test/matlab/test_dimacs.m: CLIPPER+ on the bundled DIMACS9.mat graphs."""
import sys, time
import numpy as np
import scipy.io
import clipperpluspy

path = sys.argv[1] if len(sys.argv) > 1 else '/clipperp/test/matlab/DIMACS9.mat'
Ms = scipy.io.loadmat(path)
# same list / ground truth as test_dimacs.m (p_hat300_2 appears twice there too)
names = ['M_p_hat300_1', 'M_p_hat300_2', 'M_C1259', 'M_C2509', 'M_keller4',
         'M_p_hat300_2', 'M_brock200_4', 'M_brock200_2', 'M_gen200_p09_44', 'M_gen200_p09_55']
omega_gt = [8, 25, 34, 44, 11, 25, 17, 12, 44, 55]
cert_names = {0: 'NONE', 1: 'HEURISTIC', 2: 'CORE_BOUND', 3: 'CHROMATIC_BOUND'}

print(f"{'graph':18s} {'n':>4s} {'density':>8s} {'omega_gt':>8s} {'omega':>6s} {'ratio':>6s} {'valid':>5s} {'time[s]':>8s} certificate")
ratios, all_valid = [], True
for name, gt in zip(names, omega_gt):
    M = np.asarray(Ms[name], dtype=float)
    n = M.shape[0]
    adj = M - np.eye(n)
    density = np.count_nonzero(adj) / (n * (n - 1))
    t0 = time.perf_counter()
    size, clique, cert = clipperpluspy.clipperplus_clique(adj)
    dt = time.perf_counter() - t0
    c = np.array(clique)
    sub = adj[np.ix_(c, c)]
    valid = bool(np.all(sub + np.eye(len(c)) == 1))   # really a clique?
    all_valid &= valid
    ratios.append(size / gt)
    print(f"{name:18s} {n:4d} {density:8.3f} {gt:8d} {size:6d} {size/gt:6.2f} {str(valid):>5s} {dt:8.4f} {cert_names.get(cert, cert)}")

mean_ratio = float(np.mean(ratios))
print(f"[dimacs] mean omega ratio = {mean_ratio:.3f}, all cliques valid = {all_valid}")
ok = all_valid and mean_ratio >= 0.8 and max(ratios) <= 1.0 + 1e-9
print(f"[dimacs] {'PASS' if ok else 'FAIL'}")
sys.exit(0 if ok else 1)
