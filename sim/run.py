"""Batch simulation driver for the float reference model."""
import numpy as np, copy, json, sys, time
from link import *
from dsp import *


def simulate(osnr=None, dist_km=120, nsym=2 ** 16, seed=1, ntaps=9, mu_cma=2**-10,
             mu_rde=2**-13, B=32, W=24, nch=1, spacing=150e9, launch=None, nl=True, prm_over=None,
             return_signals=False, skip=12000, pre_emph=True, dgd_ps=0.0, extra_cd_psnm=0.0):
    prm = copy.deepcopy(P) if False else type('Pc', (P,), {})
    if prm_over:
        for k, v in prm_over.items():
            setattr(prm, k, v)
    if launch is not None:
        prm.p_launch_dbm = launch
    rng = np.random.default_rng(seed)
    if nch > 1:
        prm.sps = 8
    tx = transmitter(rng, nsym, prm, pre_emph=pre_emph)
    e = tx['field']
    fs = prm.sps * prm.Rs
    if nch > 1:   # WDM: add independent neighbours at +-k*spacing
        t = np.arange(e.shape[1]) / fs
        for k in range(1, nch):
            off = (k + 1) // 2 * spacing * (1 if k % 2 else -1)
            en = transmitter(np.random.default_rng(seed + 100 * k), nsym, prm)['field']
            e = e + en * np.exp(2j * np.pi * off * t)
        prm.p_launch_dbm = prm.p_launch_dbm + 10 * np.log10(nch)
        prm.p_tx_dbm = prm.p_tx_dbm + 10 * np.log10(nch)
    if dist_km > 0:
        prm.n_spans = max(1, int(round(dist_km / prm.span_km)))
        prm.span_km = dist_km / prm.n_spans
        e, psd, osnr_link = link(e, prm, rng, nl=nl)
        p_sig = 1e-3 * 10 ** (prm.p_launch_dbm / 10) / nch
        osnr_link = osnr_link - 10 * np.log10(nch)
    else:
        psd, osnr_link, p_sig = 0.0, np.inf, 1e-3 * 10 ** (prm.p_tx_dbm / 10)
    osnr_tot = osnr_link
    if osnr is not None:
        tgt = osnr_noise_psd(p_sig, osnr)
        if tgt > psd:
            e = add_ase(e, tgt - psd, fs, rng)
        osnr_tot = 10 * np.log10(p_sig / (2 * max(tgt, psd) * 12.5e9))
    if dgd_ps or extra_cd_psnm:
        f = np.fft.fftfreq(e.shape[1], 1 / fs)
        w = 2 * np.pi * f
        E = np.fft.fft(e, axis=1)
        if extra_cd_psnm:   # uncompensated (residual) dispersion
            b2L = -extra_cd_psnm * 1e-12 / 1e-9 * prm.lam ** 2 / (2 * np.pi * C0)
            E = E * np.exp(1j * b2L / 2 * w ** 2)
        if dgd_ps:          # first-order PMD at 45 deg (worst case)
            U = np.array([[1, 1], [-1, 1]]) / np.sqrt(2)
            E = U @ E
            E[0] *= np.exp(1j * w * dgd_ps * 1e-12 / 2)
            E[1] *= np.exp(-1j * w * dgd_ps * 1e-12 / 2)
            E = U.T @ E
        e = np.fft.ifft(E, axis=1)
    if nch > 1:   # DWDM demux: 4th-order super-Gaussian, 125 GHz wide
        f = np.fft.fftfreq(e.shape[1], 1 / fs)
        e = np.fft.ifft(np.fft.fft(e, axis=1) * np.exp(-np.log(2) / 2 * (2 * f / 125e9) ** 8), axis=1)
    codes = receiver_fe(e, prm, rng)
    x = front_end(codes)
    L = dist_km * 1e3
    from cdest import coarse_foe_4th
    f_lo = coarse_foe_4th(x, prm.sps_rx * prm.Rs, L, prm)   # LO retune (firmware loop)
    x = x * np.exp(-2j * np.pi * f_lo * np.arange(x.shape[1]) / (prm.sps_rx * prm.Rs))
    x = cdc_overlap_save(x, L, prm=prm)
    y, h = mimo_cma_rde(x, ntaps, mu_cma, mu_rde, 8000, R_CMA, R_RDE)
    y = y[:, skip:-256]   # drop finite-block edge (circular sim)
    y = y / np.sqrt(np.mean(np.abs(y) ** 2))
    y2, df = foe_4th(y)
    yc = np.zeros_like(y2)
    for p in range(2):
        yc[p], _ = bps(y2[p], B, W)
    idx = hard_idx(yc)
    ber, perm, dly, nb = align_ber(idx, tx['bits'])
    snr, ys = snr_genie(yc, tx['sym'], perm)
    yy = np.concatenate([a for a, b in ys])
    ss = np.concatenate([b for a, b in ys])
    gmi, ng = ngmi(yy, ss)
    out = dict(osnr=float(osnr_tot), ber=float(ber), snr=float(snr), gmi=float(gmi),
               ngmi=float(ng), nbits=int(nb), osnr_link=float(osnr_link), f_lo=float(f_lo))
    if return_signals:
        out['sig'] = dict(codes=codes, x=x, y=y, y2=y2, yc=yc, h=h, tx=tx, ys=ys, df=df)
    return out


if __name__ == '__main__':
    print(simulate(osnr=24, dist_km=0))
