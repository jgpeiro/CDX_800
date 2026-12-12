"""End-to-end RTL lane (2xCDC + core) vs bit-true model; BER from RTL bits."""
import numpy as np, subprocess, sys, json
import fx
from dsp import cd_filter
from run_fx import gen_codes, run_fixed, ber_bits, snr_fx
def run(osnr=26, dist=120, nsym=2**16, seed=11, tag='top0', launch=None):
    codes, tx, prm = gen_codes(osnr=osnr, dist_km=dist, nsym=nsym, seed=seed, launch=launch)
    hq = fx.quant_H(cd_filter(fx.NFFT, prm.sps_rx * prm.Rs, dist * 1e3, prm))
    with open('../data/h_coef.hex', 'w') as f:
        for k in range(fx.NFFT):
            f.write('%04x%04x\n' % (hq[0][k] & 0xFFFF, hq[1][k] & 0xFFFF))
    out = run_fixed(codes, dist, prm)
    ymr, ymi, yfr, yfi, ycr, yci, bits, incs, bhat = out
    vec = np.stack([codes[0, 0], codes[0, 1], codes[1, 0], codes[1, 1]], 1)
    np.savetxt(f'../data/vec_{tag}.txt', vec, fmt='%d')
    r = subprocess.run(['../build/top/vtop', f'../data/vec_{tag}.txt', f'../data/rtl_{tag}.txt'], capture_output=True, text=True)
    X, Y = [], []
    for line in open(f'../data/rtl_{tag}.txt'):
        p = line.split()
        (X if p[0] == 'X' else Y).append([int(v) for v in p[1:]])
    X, Y = np.array(X), np.array(Y)
    n = min(len(X), len(Y), bits.shape[1])
    bx = bits[0, :n] @ np.array([8, 4, 2, 1]); by = bits[1, :n] @ np.array([8, 4, 2, 1])
    mm = int(np.sum((X[:n, 0] != bx) | (X[:n, 1] != ycr[0, :n]) | (X[:n, 2] != yci[0, :n])) +
             np.sum((Y[:n, 0] != by) | (Y[:n, 1] != ycr[1, :n]) | (Y[:n, 2] != yci[1, :n])))
    rb = np.zeros((2, n, 4), np.int64)
    for p, A in enumerate((X, Y)):
        v = A[:n, 0]
        rb[p] = np.stack([(v >> 3) & 1, (v >> 2) & 1, (v >> 1) & 1, v & 1], 1)
    ber, perm, lags, nb = ber_bits(rb, tx['bits'])
    ycr_r = np.stack([X[:n, 1], Y[:n, 1]]); yci_r = np.stack([X[:n, 2], Y[:n, 2]])
    snr, pts = snr_fx(ycr_r, yci_r, tx['sym'], perm)
    res = dict(tag=tag, osnr=osnr, dist=dist, symbols_compared=int(n), mismatches=mm, ber_rtl=float(ber),
               bits_counted=int(nb), snr_rtl=float(snr), cycles=r.stderr.strip())
    print(res, flush=True)
    np.save(f'../data/rtl_pts_{tag}.npy', np.concatenate(pts)[:20000])
    return res
if __name__ == '__main__':
    import json
    R = [run(osnr=o, dist=120, nsym=2**16, seed=20 + o, tag=f'top_{o}') for o in [24, 26, 28]]
    json.dump(R, open('../data/verify_top.json', 'w'), indent=1)
