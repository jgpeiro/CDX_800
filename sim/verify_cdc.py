"""Bit-exact verification of cdc_fde RTL against fx.cdc_fx (one pol at a time)."""
import numpy as np, subprocess
import fx
from dsp import cd_filter
from run_fx import gen_codes
def run(osnr=26, dist=120, nsym=2**13, gap=0, seed=4, pol=0, tag='c0'):
    codes, tx, prm = gen_codes(osnr=osnr, dist_km=dist, nsym=nsym, seed=seed)
    hq = fx.quant_H(cd_filter(fx.NFFT, prm.sps_rx * prm.Rs, dist * 1e3, prm))
    with open('../data/h_coef.hex', 'w') as f:
        for k in range(fx.NFFT):
            f.write('%04x%04x\n' % (hq[0][k] & 0xFFFF, hq[1][k] & 0xFFFF))
    ci, cq = codes[pol, 0], codes[pol, 1]
    xr, xi, nv = fx.cdc_fx(ci, cq, hq)
    np.savetxt(f'../data/vec_{tag}.txt', np.stack([ci, cq], 1), fmt='%d')
    r = subprocess.run(['../build/cdc/vcdc', f'../data/vec_{tag}.txt', f'../data/rtl_{tag}.txt', str(gap)],
                       capture_output=True, text=True, cwd='.')
    o = np.loadtxt(f'../data/rtl_{tag}.txt', dtype=np.int64)
    n = min(len(o), nv)
    mm = int(np.sum((o[:n, 0] != xr[:n]) | (o[:n, 1] != xi[:n])))
    res = dict(tag=tag, dist=dist, gap=gap, n_cmp=int(n), n_model=int(nv), mismatches=mm, cycles=r.stderr.strip())
    print(res)
    return res
if __name__ == '__main__':
    run()
