"""Bit-exact verification of rx_core RTL (Verilator) against fx.core_fx."""
import numpy as np, subprocess, sys, json, os
import fx
from run_fx import gen_codes, run_fixed, ber_bits

def run(osnr=26, dist=0, nsym=2**14, gap=0, seed=3, tag='core'):
    codes, tx, prm = gen_codes(osnr=osnr, dist_km=dist, nsym=nsym, seed=seed)
    out, (xr, xi), hq = run_fixed(codes, dist, prm, return_all=True)
    ymr, ymi, yfr, yfi, ycr, yci, bits, incs, bhat = out
    n = xr.shape[1]
    vec = np.stack([xr[0], xi[0], xr[1], xi[1]], 1)
    fin = f'../data/vec_{tag}.txt'; fout = f'../data/rtl_{tag}.txt'
    np.savetxt(fin, vec, fmt='%d')
    r = subprocess.run(['../build/core/vcore', fin, fout, str(gap)], capture_output=True, text=True)
    M, X, Y = [], [], []
    for line in open(fout):
        p = line.split()
        if p[0] == 'M': M.append([int(v) for v in p[1:]])
        elif p[0] == 'X': X.append([int(v) for v in p[1:]])
        else: Y.append([int(v) for v in p[1:]])
    M, X, Y = np.array(M), np.array(X), np.array(Y)
    K = ymr.shape[1]
    nm = min(K, len(M)); nx = min(K, len(X)); ny = min(K, len(Y))
    ref_M = np.stack([ymr[0], ymi[0], ymr[1], ymi[1]], 1)[:nm]
    mm_M = np.sum(np.any(M[:nm] != ref_M, 1))
    bx = bits[0, :nx] @ np.array([8, 4, 2, 1]); by = bits[1, :ny] @ np.array([8, 4, 2, 1])
    mm_X = np.sum((X[:nx, 0] != bx) | (X[:nx, 1] != ycr[0, :nx]) | (X[:nx, 2] != yci[0, :nx]))
    mm_Y = np.sum((Y[:ny, 0] != by) | (Y[:ny, 1] != ycr[1, :ny]) | (Y[:ny, 2] != yci[1, :ny]))
    first = None
    if mm_M: first = ('M', int(np.argmax(np.any(M[:nm] != ref_M, 1))))
    elif mm_X: first = ('X', int(np.argmax((X[:nx, 0] != bx) | (X[:nx, 1] != ycr[0, :nx]))))
    # BER from RTL bits
    rb = np.zeros((2, min(nx, ny), 4), np.int64)
    for p, A in enumerate((X, Y)):
        v = A[:min(nx, ny), 0]
        rb[p] = np.stack([(v >> 3) & 1, (v >> 2) & 1, (v >> 1) & 1, v & 1], 1)
    ber = ber_bits(rb, tx['bits'], skip_sym=min(12000, rb.shape[1] // 2))[0] if rb.shape[1] > 4000 else None
    res = dict(tag=tag, osnr=osnr, dist=dist, gap=gap, n_mimo=int(nm), n_x=int(nx), n_y=int(ny),
               mismatch_mimo=int(mm_M), mismatch_x=int(mm_X), mismatch_y=int(mm_Y), first=first,
               ber_rtl=ber, cycles=r.stderr.strip())
    print(res)
    return res

if __name__ == '__main__':
    run(osnr=26, dist=0, nsym=2**14, gap=0, tag='t0')
