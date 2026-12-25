#!/usr/bin/env python3
# exact direct scan (int64 numpy, all quantities < 2^63) of n in [lo,hi] with A2*A3 < c*n, c integer
import sys, numpy as np
lo, hi = int(sys.argv[1]), int(sys.argv[2]); cs = [int(x) for x in sys.argv[3:]]
assert 12*hi*hi < 2**62
res = {c: [] for c in cs}
def nearest(n, d):
    t = 4*d*n*n
    m = np.rint(n.astype(np.float64)*np.sqrt(d)).astype(np.int64)
    for _ in range(4):
        m = m + ((2*m+1)**2 < t) - ((2*m-1)**2 > t)
    assert np.all(((2*m-1)**2 < t) & (t < (2*m+1)**2))
    return np.abs(d*n*n - m*m)
CH = 10**7
for s in range(lo, hi+1, CH):
    n = np.arange(s, min(s+CH, hi+1), dtype=np.int64)
    P = nearest(n, 2) * nearest(n, 3)
    for c in cs:
        res[c].extend(n[P < c*n].tolist())
for c in cs:
    print("c=%d count %d sum %d" % (c, len(res[c]), sum(res[c])))
    print("LIST", c, res[c])
