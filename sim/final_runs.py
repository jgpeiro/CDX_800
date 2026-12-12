"""Final result set for the document (float model, fixed-point model, signals)."""
import numpy as np, json, sys
from multiprocessing import Pool
from run import simulate
from run_fx import simulate_fx, gen_codes, run_fixed, ber_bits, snr_fx
import fx


def f(a):
    name, x, kind, kw = a
    r = simulate(**kw) if kind == 'float' else simulate_fx(**kw)
    r.pop('sig', None)
    if 'perm' in r: r['perm'] = list(r['perm'])
    return name, x, r


def go(jobs, fn):
    res = {}
    with Pool(2) as p:
        for name, x, r in p.imap(f, jobs):
            res.setdefault(name, []).append(dict(x=x, **r))
            print(name, x, '%.3e %.2f' % (r['ber'], r['snr']), flush=True)
    for k in res:
        res[k].sort(key=lambda d: d['x'] if not isinstance(d['x'], str) else 0)
    json.dump(res, open(fn, 'w'), indent=1)


def sweeps():
    J = [('float_b2b', o, 'float', dict(osnr=o, dist_km=0, nsym=2 ** 17)) for o in range(20, 35)]
    J += [('fixed_b2b', o, 'fixed', dict(osnr=o, dist_km=0, nsym=2 ** 17)) for o in range(20, 33)]
    J += [('float_120', o, 'float', dict(osnr=o, dist_km=120, nch=5, launch=4, nsym=2 ** 16)) for o in range(21, 34)]
    J += [('float_120_1ch', o, 'float', dict(osnr=o, dist_km=120, nch=1, launch=4, nsym=2 ** 16)) for o in range(21, 33)]
    J += [('fixed_120', o, 'fixed', dict(osnr=o, dist_km=120, nsym=2 ** 16, launch=4)) for o in range(21, 33)]
    go(J, '../data/final_osnr.json')


def launch():
    J = [('wdm5', L, 'float', dict(dist_km=120, nch=5, launch=L, nsym=2 ** 15)) for L in range(-6, 13, 2)]
    J += [('1ch', L, 'float', dict(dist_km=120, nch=1, launch=L, nsym=2 ** 15)) for L in range(-6, 13, 2)]
    J += [('wdm5_2x60', L, 'float', dict(dist_km=120, nch=5, launch=L, nsym=2 ** 15, prm_over=dict(span_km=60.0))) for L in range(-6, 11, 2)]
    go(J, '../data/final_launch.json')


def tol():
    J = [('cd', c, 'float', dict(osnr=26, dist_km=0, extra_cd_psnm=c)) for c in [-40, -30, -20, -10, 0, 10, 20, 30, 40]]
    J += [('dgd', d, 'float', dict(osnr=26, dist_km=0, dgd_ps=d)) for d in [0, 2, 4, 6, 8, 10, 12, 14]]
    J += [('fo', fo, 'float', dict(osnr=26, dist_km=0, prm_over=dict(f_offset=fo * 1e9))) for fo in [-25, -15, -5, 0, 5, 15, 25]]
    J += [('lw', l, 'float', dict(osnr=26, dist_km=0, prm_over=dict(linewidth_tx=l * 1e3, linewidth_lo=l * 1e3))) for l in [10, 100, 300, 1000, 3000]]
    J += [('lw_fx', l, 'fixed', dict(osnr=26, dist_km=0, prm_over=dict(linewidth_tx=l * 1e3, linewidth_lo=l * 1e3))) for l in [10, 100, 300, 1000, 3000]]
    J += [('fores_fll', r, 'fixed', dict(osnr=26, dist_km=0, prm_over=dict(lo_residual=r * 1e6))) for r in [0, 50, 100, 200, 400, 800]]
    J += [('fores_nofll', r, 'fixed', dict(osnr=26, dist_km=0, fll_g=0, prm_over=dict(lo_residual=r * 1e6))) for r in [0, 50, 100, 200, 400, 800]]
    go(J, '../data/final_tol.json')


def abl():
    base = dict(osnr=24, dist_km=0, nsym=2 ** 17)
    J = [('abl', 'baseline', 'float', dict(base))]
    for lab, kw in [('no TX pre-emphasis', dict(pre_emph=False)),
                    ('DAC/ADC ENOB 5.0', dict(prm_over=dict(dac_enob=5.0, adc_enob=5.0))),
                    ('DAC/ADC ENOB 7.0', dict(prm_over=dict(dac_enob=7.0, adc_enob=7.0))),
                    ('TX+RX BW 35 GHz', dict(prm_over=dict(tx_bw=35e9, rx_bw=35e9))),
                    ('TX+RX BW 60 GHz', dict(prm_over=dict(tx_bw=60e9, rx_bw=60e9))),
                    ('hybrid error 5 deg', dict(prm_over=dict(hyb_phase_err_deg=5.0))),
                    ('MIMO 5 taps', dict(ntaps=5)), ('MIMO 13 taps', dict(ntaps=13)),
                    ('BPS B=16', dict(B=16)), ('linewidth 1 MHz', dict(prm_over=dict(linewidth_tx=1e6, linewidth_lo=1e6)))]:
        J.append(('abl', lab, 'float', dict(base, **kw)))
    J.append(('abl', 'fixed-point (CDSP-1)', 'fixed', dict(osnr=24, dist_km=0, nsym=2 ** 17)))
    go(J, '../data/final_abl.json')


def signals():
    """Signals for constellation / spectrum / taps figures."""
    from run import simulate
    from cdest import cd_scan
    from dsp import front_end
    r = simulate(osnr=None, dist_km=120, nch=5, launch=4, nsym=2 ** 15, return_signals=True)
    s = r['sig']
    out = {}
    out['res'] = {k: v for k, v in r.items() if k != 'sig'}
    out['x_cdc'] = s['x'][0, 20000:24000]
    out['y_mimo'] = s['y'][0, 5000:9000]
    out['y_cpr'] = s['yc'][0, 5000:9000]
    out['h'] = s['h']
    # spectra (raw ADC & after CDC)
    from numpy.fft import fft, fftshift, fftfreq
    xr = front_end(s['codes'])
    def psd(v):
        n = 1024
        V = np.abs(fft(v[: (len(v) // n) * n].reshape(-1, n), axis=1)) ** 2
        return fftshift(V.mean(0))
    out['f'] = fftshift(fftfreq(1024, 1 / (2 * 118.2e9)))
    out['psd_adc'] = psd(xr[0])
    out['psd_cdc'] = psd(s['x'][0])
    cds = np.arange(0, 4001, 50)
    out['cd_scan_x'] = cds
    out['cd_scan'] = cd_scan(xr, 2 * 118.2e9, cds)
    cds2 = np.arange(1900, 2181, 5)
    out['cd_fine_x'] = cds2
    out['cd_fine'] = cd_scan(xr, 2 * 118.2e9, cds2)
    np.savez('../data/final_signals.npz', **out)
    # fixed-point internal traces (B2B OSNR 26, with 150 MHz residual offset to show FLL)
    codes, tx, prm = gen_codes(osnr=26, dist_km=0, nsym=2 ** 15, seed=5, prm_over=dict(lo_residual=150e6))
    o = run_fixed(codes, 0, prm)
    ymr, ymi, yfr, yfi, ycr, yci, bits, incs, bhat = o
    np.savez('../data/final_fx_traces.npz', incs=incs, bhat=bhat, ycr=ycr[:, 12000:16000], yci=yci[:, 12000:16000],
             ymr=ymr[:, 12000:16000], ymi=ymi[:, 12000:16000])
    print('signals done', out['res'])


if __name__ == '__main__':
    for w in sys.argv[1:]:
        globals()[w]()
