"""System / DSP / RTL result figures."""
import json, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from plotstyle import save, C
import sys
sys.path.insert(0, '../sim')
D = '../data/'
FEC_TH = 2.0e-2


def ber_theory(snr_db):
    from scipy.special import erfc
    s = 10 ** (np.asarray(snr_db) / 10)
    return 3 / 8 * erfc(np.sqrt(s / 10))


def interp_osnr(xs, bers, th=FEC_TH):
    xs = np.array(xs, float); b = np.log10(np.clip(bers, 1e-7, 1))
    ok = np.where(b <= np.log10(th))[0]
    if not len(ok): return np.nan
    i = ok[0]
    if i == 0: return xs[0]
    return float(np.interp(np.log10(th), [b[i], b[i - 1]], [xs[i], xs[i - 1]]))


def fig_ber_osnr(summary):
    d = json.load(open(D + 'final_osnr.json'))
    top = json.load(open(D + 'verify_top.json'))
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
    o = np.linspace(18, 34, 100)
    ax[0].semilogy(o, ber_theory(o + 10 * np.log10(12.5 / 118.2)), color='0.55', ls=':', label='theory, Gray 16QAM')
    sty = dict(float_b2b=(C[0], '-', 'o', 'float, B2B'), fixed_b2b=(C[0], '--', 's', 'fixed-point, B2B'),
               float_120=(C[1], '-', 'o', 'float, 120 km 5xWDM'), float_120_1ch=(C[2], '-', '^', 'float, 120 km 1ch'),
               fixed_120=(C[2], '--', 's', 'fixed-point, 120 km 1ch'))
    req = {}
    for k, (c, ls, mk, lab) in sty.items():
        if k not in d: continue
        x = [r['x'] for r in d[k]]; b = [max(r['ber'], 1e-7) for r in d[k]]
        ax[0].semilogy(x, b, ls=ls, marker=mk, ms=3.5, color=c, label=lab, mfc='none' if ls == '--' else c)
        req[k] = interp_osnr(x, [r['ber'] for r in d[k]])
    ax[0].semilogy([t['osnr'] for t in top], [t['ber_rtl'] for t in top], '*', ms=11, color=C[3], label='RTL (Verilator), 120 km 1ch')
    ax[0].axhline(FEC_TH, color=C[5], lw=0.8, ls='-.'); ax[0].text(33.5, FEC_TH * 1.25, 'FEC threshold 2e-2', fontsize=7, ha='right', color=C[5])
    ax[0].set_ylim(1e-6, 0.3); ax[0].set_xlim(19, 34)
    ax[0].set_xlabel('OSNR (dB / 0.1 nm)'); ax[0].set_ylabel('pre-FEC BER'); ax[0].legend(fontsize=6.5, loc='lower left')
    ax[0].set_title('BER vs OSNR (118.2 GBd DP-16QAM)', fontsize=9)
    for k, (c, ls, mk, lab) in sty.items():
        if k not in d: continue
        ax[1].plot([r['x'] for r in d[k]], [r['snr'] for r in d[k]], ls=ls, marker=mk, ms=3.5, color=c, label=lab, mfc='none' if ls == '--' else c)
    ax[1].plot(o, o + 10 * np.log10(12.5 / 118.2), color='0.55', ls=':', label='SNR = OSNR - 9.76 dB')
    ax[1].set_ylim(5, 26); ax[1].set_xlim(19, 34)
    ax[1].set_xlabel('OSNR (dB / 0.1 nm)'); ax[1].set_ylabel('electrical SNR (dB)'); ax[1].legend(fontsize=6.5)
    ax[1].set_title('SNR after carrier recovery', fontsize=9)
    save(fig, 'sys_ber_osnr')
    summary['req_osnr'] = req


def fig_launch(summary):
    d = json.load(open(D + 'final_launch.json'))
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.2))
    lab = dict(wdm5='5 x 800G WDM, 1 x 120 km', **{'1ch': 'single channel, 1 x 120 km'}, wdm5_2x60='5 x 800G WDM, 2 x 60 km')
    for i, k in enumerate(['wdm5', '1ch', 'wdm5_2x60']):
        if k not in d: continue
        x = [r['x'] for r in d[k]]
        ax[0].plot(x, [r['snr'] for r in d[k]], 'o-', color=C[i], ms=3.5, label=lab[k])
        ax[1].semilogy(x, [max(r['ber'], 1e-6) for r in d[k]], 'o-', color=C[i], ms=3.5, label=lab[k])
        best = max(d[k], key=lambda r: r['snr'])
        summary.setdefault('launch_opt', {})[k] = dict(P=best['x'], snr=best['snr'], ber=best['ber'], osnr=best['osnr'])
    ax[1].axhline(FEC_TH, color=C[5], lw=0.8, ls='-.')
    for a in ax: a.set_xlabel('launch power per channel (dBm)')
    ax[0].set_ylabel('SNR (dB)'); ax[1].set_ylabel('pre-FEC BER'); ax[0].legend(fontsize=7)
    ax[0].set_title('ASE vs Kerr nonlinearity (SSFM, Manakov)', fontsize=9); ax[1].set_title('BER without noise loading', fontsize=9)
    save(fig, 'sys_launch')


def fig_tol(summary):
    d = json.load(open(D + 'final_tol.json'))
    fig, ax = plt.subplots(1, 4, figsize=(12, 2.9))
    spec = [('cd', 'residual CD (ps/nm)', 0), ('dgd', 'first-order DGD (ps)', 1), ('fo', 'LO-TX frequency offset (GHz)', 2)]
    for k, xl, i in spec:
        x = [r['x'] for r in d[k]]
        ax[i].semilogy(x, [max(r['ber'], 1e-6) for r in d[k]], 'o-', color=C[0], ms=3.5)
        ax[i].set_xlabel(xl); ax[i].axhline(FEC_TH, color=C[5], lw=0.8, ls='-.')
    ax[0].set_ylabel('BER @ OSNR 26 dB')
    ax[3].semilogx([r['x'] for r in d['lw']], [r['ber'] for r in d['lw']], 'o-', color=C[0], ms=3.5, label='float')
    if 'lw_fx' in d:
        ax[3].semilogx([r['x'] for r in d['lw_fx']], [r['ber'] for r in d['lw_fx']], 's--', color=C[1], ms=3.5, mfc='none', label='fixed (CDSP-1)')
    ax[3].set_xlabel('linewidth TX = LO (kHz)'); ax[3].legend(fontsize=7)
    ax[3].set_yscale('log')
    titles = ['CD tolerance of MIMO (no re-scan)', 'PMD tolerance (45 deg)', 'FO range (coarse FOE)', 'phase-noise tolerance']
    for a, t in zip(ax, titles): a.set_title(t, fontsize=8.5)
    save(fig, 'sys_tol')
    if 'fores_fll' in d:
        fig, ax = plt.subplots(figsize=(4.4, 2.9))
        ax.semilogy([r['x'] for r in d['fores_fll']], [r['ber'] for r in d['fores_fll']], 'o-', color=C[0], label='FLL on (CDSP-1)')
        ax.semilogy([r['x'] for r in d['fores_nofll']], [max(r['ber'], 1e-6) for r in d['fores_nofll']], 's--', color=C[1], mfc='none', label='FLL off')
        ax.axhline(FEC_TH, color=C[5], lw=0.8, ls='-.')
        ax.set_xlabel('residual LO offset after retune (MHz)'); ax.set_ylabel('BER @ OSNR 26 dB'); ax.legend(fontsize=7)
        ax.set_title('fixed-point FLL tracking', fontsize=9)
        save(fig, 'sys_fll')


def fig_abl(summary):
    d = json.load(open(D + 'final_abl.json'))['abl']
    base = [r for r in d if r['x'] == 'baseline'][0]
    rows = sorted(d, key=lambda r: r['snr'])
    fig, ax = plt.subplots(figsize=(7.5, 3.4))
    y = np.arange(len(rows))
    dv = [r['snr'] - base['snr'] for r in rows]
    ax.barh(y, dv, color=[C[1] if v < 0 else C[2] for v in dv])
    ax.set_yticks(y); ax.set_yticklabels([r['x'] for r in rows], fontsize=7.5)
    ax.axvline(0, color='0.3', lw=0.6)
    ax.set_xlabel('SNR change vs baseline (dB), B2B OSNR 24 dB')
    for yy, r, v in zip(y, rows, dv):
        ax.text(v + (0.02 if v >= 0 else -0.02), yy, 'BER %.2e' % r['ber'], va='center', ha='left' if v >= 0 else 'right', fontsize=6.5)
    ax.set_title('Implementation-penalty breakdown (baseline SNR %.2f dB)' % base['snr'], fontsize=9)
    save(fig, 'sys_abl')
    summary['abl'] = {r['x']: dict(snr=r['snr'], ber=r['ber']) for r in d}


def fig_signals(summary):
    s = np.load(D + 'final_signals.npz', allow_pickle=True)
    fig, ax = plt.subplots(1, 4, figsize=(12, 3.0))
    for a, (k, t) in zip(ax[:3], [('x_cdc', 'after static FDE (2 sps)'), ('y_mimo', 'after 2x2 MIMO'), ('y_cpr', 'after BPS carrier recovery')]):
        v = s[k]
        v = v / np.sqrt(np.mean(np.abs(v) ** 2))
        a.hist2d(v.real, v.imag, bins=120, range=[[-1.8, 1.8], [-1.8, 1.8]], cmap='magma')
        a.set_aspect('equal'); a.set_title(t, fontsize=9); a.grid(False)
    rtl = np.load(D + 'rtl_pts_top_28.npy')
    ax[3].hist2d(rtl.real, rtl.imag, bins=120, range=[[-1.5, 1.5], [-1.5, 1.5]], cmap='magma')
    ax[3].set_aspect('equal'); ax[3].grid(False); ax[3].set_title('RTL output, 120 km, OSNR 28 dB', fontsize=9)
    save(fig, 'sys_const')
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.0))
    f = s['f'] / 1e9
    ax[0].plot(f, 10 * np.log10(s['psd_adc'] / s['psd_adc'].max()), color=C[4], lw=0.8, label='ADC (after 120 km)')
    ax[0].plot(f, 10 * np.log10(s['psd_cdc'] / s['psd_cdc'].max()), color=C[0], lw=0.8, label='after FDE (RRC MF)')
    ax[0].set_xlabel('frequency (GHz)'); ax[0].set_ylabel('PSD (dB)'); ax[0].legend(fontsize=7); ax[0].set_ylim(-45, 3)
    ax[0].set_title('received spectra (5-ch WDM, demuxed)', fontsize=9)
    h = s['h']
    names = ['h_xx', 'h_xy', 'h_yx', 'h_yy']
    for i in range(4):
        ax[1].plot(np.abs(h[i // 2, i % 2]), 'o-', ms=3, color=C[i], label=names[i])
    ax[1].set_xlabel('tap index (T/2)'); ax[1].set_ylabel('|h|'); ax[1].legend(fontsize=7); ax[1].set_title('converged MIMO taps (120 km)', fontsize=9)
    ax[2].plot(s['cd_scan_x'], s['cd_scan'], color=C[0], label='coarse 50 ps/nm')
    ax[2].plot(s['cd_fine_x'], s['cd_fine'], '.', color=C[1], ms=3, label='fine 5 ps/nm')
    est = s['cd_fine_x'][np.argmin(s['cd_fine'])]
    ax[2].axvline(2040, color='0.5', ls=':', lw=0.8)
    ax[2].set_xlabel('trial CD (ps/nm)'); ax[2].set_ylabel('normalised 4th moment'); ax[2].legend(fontsize=7)
    ax[2].set_title('blind CD estimate: %d ps/nm (true 2040)' % est, fontsize=9)
    save(fig, 'sys_spec_taps')
    summary['cd_est'] = int(est)
    t = np.load(D + 'final_fx_traces.npz')
    fig, ax = plt.subplots(1, 2, figsize=(10, 2.8))
    inc = t['incs'] / 65536 * 118.2e9 / 1e6
    ax[0].plot(inc, color=C[0], lw=0.8); ax[0].axhline(-150, color=C[1], ls=':', lw=0.8)
    ax[0].set_xlabel('symbol'); ax[0].set_ylabel('NCO frequency (MHz)'); ax[0].set_title('FLL acquisition of a 150 MHz residual offset (fixed-point)', fontsize=9)
    bh = t['bhat'][0]
    ax[1].plot(bh, '.', ms=1.5, color=C[0]); ax[1].set_xlabel('BPS block (32 symbols)'); ax[1].set_ylabel('selected test phase b')
    ax[1].set_title('BPS decisions, pol X', fontsize=9)
    save(fig, 'sys_fll_trace')


if __name__ == '__main__':
    summary = {}
    for f in (fig_ber_osnr, fig_launch, fig_tol, fig_abl, fig_signals):
        try:
            f(summary)
        except Exception as e:
            print('FAILED', f.__name__, e)
    json.dump(summary, open(D + 'summary_sys.json', 'w'), indent=1, default=float)
    print(json.dumps(summary, indent=1, default=float)[:3000])
