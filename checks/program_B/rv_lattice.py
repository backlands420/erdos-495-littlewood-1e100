#!/usr/bin/env python3
"""Independent exhaustive search for n in [NLO, NHI] with A2(n)*A3(n) < (cnum/cden)*n.

Lattice Lambda = {(n, n*sqrt2 - m, n*sqrt3 - k)} (det 1), realised exactly as the
integer lattice {(n*2^P, n*S2 - m*2^P, n*S3 - k*2^P)} with S_d = isqrt(d*4^P) = floor(sqrt(d)*2^P).
usage: rv_lattice.py NLO NHI cnum cden [P]
"""
import sys, time
from math import isqrt
from fractions import Fraction
import gmpy2
from gmpy2 import mpq, mpz

def parse(s):
    if '^' in s:
        a, b = s.split('^'); return int(a) ** int(b)
    return int(s)

def nearest(n, d):
    # nearest integer m to n*sqrt(d): (2m-1)^2 < 4dn^2 < (2m+1)^2
    t = 4 * d * n * n
    m = (isqrt(t) + 1) // 2
    assert (2*m-1)**2 < t < (2*m+1)**2
    return m

def A(n, d):
    m = nearest(n, d)
    return abs(d*n*n - m*m)

# ---------- exact rational LLL on 3 integer rows, tracking companion rows ----------
def lll(M, C, delta=mpq(99, 100)):
    n = 3
    M = [[mpz(x) for x in r] for r in M]
    C = [list(r) for r in C]
    def dot(a, b): return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]
    def gso():
        bs = []; mu = [[mpq(0)]*n for _ in range(n)]; Bn = []
        for i in range(n):
            v = [mpq(x) for x in M[i]]
            for j in range(i):
                mu[i][j] = dot(M[i], bs[j]) / Bn[j]
                v = [v[t] - mu[i][j]*bs[j][t] for t in range(3)]
            bs.append(v); Bn.append(dot(v, v))
        return mu, Bn
    mu, Bn = gso()
    k = 1; it = 0
    while k < n:
        it += 1
        for j in range(k-1, -1, -1):
            nu, de = mu[k][j].numerator, mu[k][j].denominator
            q = int((2*nu + de) // (2*de))
            if q:
                M[k] = [M[k][t] - q*M[j][t] for t in range(3)]
                C[k] = [C[k][t] - q*C[j][t] for t in range(3)]
                for i in range(j):
                    mu[k][i] -= q*mu[j][i]
                mu[k][j] -= q
        if Bn[k] >= (delta - mu[k][k-1]**2) * Bn[k-1]:
            k += 1
        else:
            M[k], M[k-1] = M[k-1], M[k]
            C[k], C[k-1] = C[k-1], C[k]
            mu, Bn = gso()
            k = max(k-1, 1)
    return M, C, it

def det3(C):
    return (C[0][0]*(C[1][1]*C[2][2]-C[1][2]*C[2][1])
          - C[0][1]*(C[1][0]*C[2][2]-C[1][2]*C[2][0])
          + C[0][2]*(C[1][0]*C[2][1]-C[1][1]*C[2][0]))

def adj3(C):
    # adj[j][i] such that C^{-1} = adj / det, (C^{-1})_{j i} = adj[j][i]/det
    a = [[0]*3 for _ in range(3)]
    for r in range(3):
        for s in range(3):
            rr = [x for x in range(3) if x != r]; ss = [x for x in range(3) if x != s]
            minor = C[rr[0]][ss[0]]*C[rr[1]][ss[1]] - C[rr[0]][ss[1]]*C[rr[1]][ss[0]]
            a[s][r] = (-1)**(r+s) * minor
    return a

def ceil_div(a, b):
    return -((-a) // b)

def enum_box(C, W):
    """All integer z with |(zC)_j| <= W_j (C integer, nonsingular). Exhaustive for any C."""
    D = det3(C); aD = abs(D)
    adj = adj3(C)
    # x = zC  =>  z = x C^{-1};  z_i = sum_j x_j adj[j][i] / D  => |z_i| <= sum_j W_j |adj[j][i]| / |D|
    R = [sum(W[j]*abs(adj[j][i]) for j in range(3)) // aD for i in range(3)]
    inner = max(range(3), key=lambda i: R[i])
    outer = [i for i in range(3) if i != inner]
    cnt = (2*R[outer[0]]+1)*(2*R[outer[1]]+1)
    out = []
    for za in range(-R[outer[0]], R[outer[0]]+1):
        for zb in range(-R[outer[1]], R[outer[1]]+1):
            r = [za*C[outer[0]][j] + zb*C[outer[1]][j] for j in range(3)]
            lo, hi = -R[inner], R[inner]
            for j in range(3):
                c = C[inner][j]
                if c > 0:
                    lo = max(lo, ceil_div(-W[j]-r[j], c)); hi = min(hi, (W[j]-r[j]) // c)
                elif c < 0:
                    lo = max(lo, ceil_div(W[j]-r[j], c)); hi = min(hi, (-W[j]-r[j]) // c)
                else:
                    if abs(r[j]) > W[j]: lo, hi = 1, 0
            for zi in range(lo, hi+1):
                x = [r[j] + zi*C[inner][j] for j in range(3)]
                assert all(abs(x[j]) <= W[j] for j in range(3))
                out.append(x)
    return out, cnt, R

def main():
    NLO = parse(sys.argv[1]); NHI = parse(sys.argv[2])
    cnum = int(sys.argv[3]); cden = int(sys.argv[4])
    P = int(sys.argv[5]) if len(sys.argv) > 5 else 800
    c = Fraction(cnum, cden)
    TP = 1 << P
    S2 = isqrt(2 * TP * TP); S3 = isqrt(3 * TP * TP)
    s2lo = Fraction(S2, TP); s3lo = Fraction(S3, TP)   # lower bounds of sqrt2, sqrt3
    assert NHI.bit_length() + 300 < P
    B0 = [[TP, S2, S3], [0, TP, 0], [0, 0, TP]]
    U = [[1,0,0],[0,1,0],[0,0,1]]
    C = [r[:] for r in B0]
    found = set()
    nboxes = 0; nenum = 0; npts = 0; totit = 0
    t0 = time.time()
    N0 = NLO
    while N0 <= NHI:
        N1 = min(2*N0, NHI)
        last = (N1 == NHI)
        # f(n) = c n/((2 sqrt2 n - 1/2)(2 sqrt3 n - 1/2)) decreasing; upper bound at N0 using lower bounds of sqrt d
        Bup = c * N0 / ((2*s2lo*N0 - Fraction(1, 2)) * (2*s3lo*N0 - Fraction(1, 2)))
        assert Bup < Fraction(1, 8)
        # boxes: X_j = 2^-(j+1), j=0..J-1: |u2|<=X_j, |u3|<=2B/X_j ; box J: |u2|<=X_J, |u3|<=1/2 ; X_J <= 4B
        J = 0
        while Fraction(1, 2**(J+1)) > 4*Bup: J += 1
        boxes = []
        for j in range(J):
            X = Fraction(1, 2**(j+1)); boxes.append((X, 2*Bup/X))
        boxes.append((Fraction(1, 2**(J+1)), Fraction(1, 2)))
        for (X, Y) in boxes:
            W = [N1*TP, ceil_div(X.numerator*TP, X.denominator) + N1, ceil_div(Y.numerator*TP, Y.denominator) + N1]
            emax = max(w.bit_length() for w in W)
            e = [emax - w.bit_length() for w in W]
            M = [[C[i][j] << e[j] for j in range(3)] for i in range(3)]
            M, C, it = lll(M, C)
            totit += it
            assert abs(det3(C)) == TP**3   # C generates the same lattice (unimodular change)
            pts, cnt, R = enum_box(C, W)
            nboxes += 1; nenum += cnt; npts += len(pts)
            for x in pts:
                assert x[0] % TP == 0
                n = x[0] // TP
                if n < 0: continue
                if not (N0 <= n and (n < N1 or (last and n <= N1))): continue
                if n < NLO or n > NHI: continue
                a2 = A(n, 2); a3 = A(n, 3)
                if a2 * a3 * cden < cnum * n:
                    found.add(n)
        if last: break
        N0 = N1
    el = time.time() - t0
    res = sorted(found)
    print("RANGE", NLO, NHI, "c=%d/%d" % (cnum, cden), "P=%d" % P)
    print("boxes", nboxes, "outer-enum", nenum, "lattice pts in boxes", npts, "lll iters", totit, "time %.1fs" % el)
    print("COUNT", len(res))
    print("SUM", sum(res))
    if res: print("MIN", res[0]); print("MAX", res[-1])
    for n in res: print("N", n, A(n, 2), A(n, 3))

if __name__ == '__main__':
    main()
