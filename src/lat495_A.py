#!/usr/bin/env python3
"""Exhaustive search for n in [lo,hi] with A_2(n)*A_3(n) < c*n via 3D lattice boxes.

Lattice: points (n, u, v) = (n, n*sqrt2 - m, n*sqrt3 - k), (n,m,k) in Z^3, det 1.
If A2*A3 < c n and n in [X,2X), X=2^i, then with |u| in (2^-j-1, 2^-j]:
   A_d = |u_d| * (2 sqrt(d) n - u_d) >= |u_d| * 2 sqrt(d) n (1 - 1/(4 sqrt(d) n))
=> |u||v| < lam'/n,  lam' = c/(4 sqrt6) / ((1-1/(4 sqrt2 X))(1-1/(4 sqrt3 X)))
=> |v| < 2 lam' 2^(j-i) <= 2^-e  (e = i-j-g, 2^g >= 2 lam'; capped so 2^-e <= 1/2).
|u| >= 1/(2 sqrt2 n + 1/2) > 2^-(i+3), so j in 1..i+2 suffices (we use 1..i+3).
Box: |n| <= 2X, |u| <= 2^-j, |v| <= 2^-e.  Scaled by 2^P/(2X, 2^-j, 2^-e) the box is
[-2^P, 2^P]^3. sqrt d is replaced by s_d = floor(sqrt(d) 2^P) -> abs error in u,v
< n 2^-P <= 2^(77-256); relative to the smallest box side (>= 2^-90) that is < 2^-89,
so we enumerate the box enlarged by factor (1 + 2^-60): complete. Enumeration is exact
(integer basis, exact rational inverse, L_inf coefficient bounds) and every candidate n
is checked exactly with integers: 10000*A2*A3 < C*n.
"""
import sys, time
from fractions import Fraction as F
from math import isqrt
from multiprocessing import Pool

import os
P = int(os.environ.get("LATP","256"))
S2 = isqrt(2 << (2*P))
S3 = isqrt(3 << (2*P))
R = (1 << P) + (1 << (P-60))
SQRT6_LO = F(2449489, 1000000)  # 2.449489^2 = 5.99999635... < 6
SQRT2_LO = F(14142, 10000)
SQRT3_LO = F(17320, 10000)

def A(d, n):
    t = d*n*n; f = isqrt(t)
    m = f if t <= f*f + f else f + 1
    return abs(t - m*m)

def dot(a, b): return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]

def lll(B):
    B = [list(r) for r in B]
    n = 3
    def gso(B):
        Bs = []; mu = [[F(0)]*n for _ in range(n)]
        for i in range(n):
            v = [F(x) for x in B[i]]
            for j in range(i):
                mu[i][j] = F(dot(B[i], Bs[j])) / dot(Bs[j], Bs[j])
                v = [v[t] - mu[i][j]*Bs[j][t] for t in range(3)]
            Bs.append(v)
        return Bs, mu
    k = 1
    Bs, mu = gso(B)
    while k < n:
        for j in range(k-1, -1, -1):
            q = round(mu[k][j])
            if q:
                B[k] = [B[k][t] - q*B[j][t] for t in range(3)]
                Bs, mu = gso(B)
        if dot(Bs[k], Bs[k]) >= (F(3, 4) - mu[k][k-1]**2) * dot(Bs[k-1], Bs[k-1]):
            k += 1
        else:
            B[k], B[k-1] = B[k-1], B[k]
            Bs, mu = gso(B)
            k = max(k-1, 1)
    return B

def det3(M):
    return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1]) - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
            + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))

def adj3(M):
    # adjugate: inverse = adj/det
    a = [[0]*3 for _ in range(3)]
    for r in range(3):
        for c in range(3):
            rows = [x for x in range(3) if x != c]; cols = [x for x in range(3) if x != r]
            m = M[rows[0]][cols[0]]*M[rows[1]][cols[1]] - M[rows[0]][cols[1]]*M[rows[1]][cols[0]]
            a[r][c] = (-1)**(r+c) * m
    return a

def block(args):
    i, lo, hi, cnum, cden = args
    c = F(cnum, cden)
    X = 1 << i
    lam = c / (4*SQRT6_LO) / ((1 - 1/(4*SQRT2_LO*X)) * (1 - 1/(4*SQRT3_LO*X)))
    g = 0
    while F(2)**g < 2*lam: g += 1
    while F(2)**(g-1) >= 2*lam: g -= 1
    found = set(); combos = 0; maxcomb = 0
    for j in range(1, i+4):
        e = i - j - g
        if e < 1: e = 1
        b0 = [1 << (P-i-1), S2 << j, S3 << e]
        b1 = [0, -(1 << (P+j)), 0]
        b2 = [0, 0, -(1 << (P+e))]
        B0 = [b0, b1, b2]
        D0 = det3(B0)
        B = lll(B0)
        D = det3(B)
        assert abs(D) == abs(D0) and D != 0
        ad = adj3(B)  # B^{-1} = ad / D ; x = p B^{-1}, x_t = sum_s p_s ad[s][t] / D
        bounds = [(R * sum(abs(ad[s][t]) for s in range(3))) // abs(D) for t in range(3)]
        nc = 1
        for bd in bounds: nc *= 2*bd + 1
        combos += nc; maxcomb = max(maxcomb, nc)
        for x0 in range(-bounds[0], bounds[0]+1):
            for x1 in range(-bounds[1], bounds[1]+1):
                for x2 in range(-bounds[2], bounds[2]+1):
                    p = [x0*B[0][t] + x1*B[1][t] + x2*B[2][t] for t in range(3)]
                    if max(abs(p[0]), abs(p[1]), abs(p[2])) > R: continue
                    q, r = divmod(p[0], 1 << (P-i-1))
                    assert r == 0
                    n = abs(q)
                    if n < 1 or n < lo or n > hi: continue
                    if 10000*A(2, n)*A(3, n)*cden < 10000*cnum*n:
                        found.add(n)
    return i, sorted(found), combos, maxcomb

def run(lo, hi, cnum, cden, threads=3):
    i0 = lo.bit_length() - 1; i1 = hi.bit_length() - 1
    tasks = [(i, lo, hi, cnum, cden) for i in range(i1, i0-1, -1)]
    allf = set(); tc = 0; mc = 0
    with Pool(threads) as pool:
        for i, f, cb, mcb in pool.imap_unordered(block, tasks):
            allf.update(f); tc += cb; mc = max(mc, mcb)
    return sorted(allf), tc, mc

if __name__ == '__main__':
    pi = lambda a: (int(a.split('^')[0])**int(a.split('^')[1])) if '^' in a else int(a)
    lo = pi(sys.argv[1]); hi = pi(sys.argv[2])
    cnum = int(sys.argv[3]); cden = int(sys.argv[4])
    t = time.time()
    res, tc, mc = run(lo, hi, cnum, cden)
    print("# lo=%d hi=%d c=%d/%d  survivors=%d  combos=%d maxcombos/box=%d  time=%.1fs" % (lo, hi, cnum, cden, len(res), tc, mc, time.time()-t))
    for n in res:
        print(n, A(2, n), A(3, n))
