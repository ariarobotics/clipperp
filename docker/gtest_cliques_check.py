"""Re-check the four upstream gtest graphs (test/clipperplus_test.cpp) via the Python binding.

The upstream gtests also compare the exact vertex set (ambiguous when several maximum cliques
exist, as the test file itself notes) and the certificate *type*. Here we check what matters for
correctness: the returned set is a valid clique, its size equals the expected maximum clique
size, and we report the certificate next to the expected one.
"""
import re, sys
import numpy as np
import clipperpluspy

src = open(sys.argv[1] if len(sys.argv) > 1 else '/clipperp/test/clipperplus_test.cpp').read()
names = {0: 'NONE', 1: 'HEURISTIC', 2: 'CORE_BOUND', 3: 'CHROMATIC_BOUND'}
ok = True
for m in re.finditer(r'TEST\(CLIPPERPLUS, (\w+)\).*?adj\((\d+),\s*(\d+)\);.*?adj <<(.*?);'
                     r'.*?EXPECT_EQ\(clique.size\(\), (\d+)\);.*?clique_expected = \{(.*?)\};'
                     r'.*?CERTIFICATE::(\w+)\)', src, re.S):
    name, n = m.group(1), int(m.group(2))
    adj = np.array([float(x) for x in m.group(4).replace('\n', ' ').split(',')]).reshape(n, n)
    exp_size, exp_set, exp_cert = int(m.group(5)), sorted(int(x) for x in m.group(6).split(',')), m.group(7)
    size, clique, cert = clipperpluspy.clipperplus_clique(adj)
    c = sorted(clique)
    valid = all(adj[i, j] == 1 for i in c for j in c if i != j)
    good = valid and size == exp_size
    ok &= good
    print(f"[gtest-check] {name}: clique={c} size={size} (expected {exp_size}, set {exp_set}) valid={valid} "
          f"certificate={names[cert]} (expected {exp_cert}) -> {'ok' if good else 'BAD'}")
print(f"[gtest-check] {'PASS' if ok else 'FAIL'}")
sys.exit(0 if ok else 1)
