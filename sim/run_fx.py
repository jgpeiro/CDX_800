"""End-to-end link simulation with the bit-true fixed-point DSP (CDSP-1)."""
import numpy as np
from numpy.fft import fft, ifft
from link import *
from dsp import cd_filter, front_end
from cdest import coarse_foe_4th
import fx


def gen_codes(osnr=None, dist_km=0, nsym=2 ** 16, seed=1, prm_over=None, launch=None):
    prm = type('Pc', (P,), {})
    if prm_over:
        for k, v in prm_over.items():
            setattr(prm, k, v)
    if launch is not None:
        prm.p_launch_dbm = launch
    rng = np.random.default_rng(seed)
    tx = transmitter(rng, nsym, prm)
    e = tx['field']
    fs = prm.sps * prm.Rs
    if dist_km > 0:
        prm.n_spans = max(1, int(round(dist_km / prm.span_km)))
        prm.span_km = dist_km / prm.n_spans
        e, psd, _ = link(e, prm, rng)
        p_sig = 1e-3 * 10 ** (prm.p_launch_dbm / 10)
    else:
        psd, p_sig = 0.0, 1e-3 * 10 ** (prm.p_tx_dbm / 10)
    if osnr is not None:
        tgt = osnr_noise_psd(p_sig, osnr)
        if tgt > psd:
            e = add_ase(e, tgt - psd, fs, rng)
    # pass 1: coarse FO estimate (firmware), pass 2: LO retuned
    st = rng.bit_generator.state
    codes = receiver_fe(e, prm, rng)
    f_lo = coarse_foe_4th(front_end(codes), prm.sps_rx * prm.Rs, dist_km * 1e3, prm)
    prm.f_offset = prm.f_offset + f_lo + getattr(prm, 'lo_residual', 0.0)
    rng.bit_generator.state = st
    codes = receiver_fe(e, prm, rng)
    return codes, tx, prm


def ber_bits(bits, txbits, skip_sym=12000, tail=256):
    """bits: (2, nsym, 4) from core; txbits (2, 4N). Search delay & pol perm."""
    res = []
    for perm in ((0, 1), (1, 0)):
        e = 0
        nb = 0
        lags = []
        for p in range(2):
            rb = bits[perm[p], skip_sym:bits.shape[1] - tail].reshape(-1)
            tb = txbits[p]
            n = min(len(rb), 4 * 4096)
            a = np.zeros(len(tb))
            a[:n] = 2.0 * rb[:n] - 1
            c = np.abs(ifft(fft(2.0 * tb - 1) * np.conj(fft(a))))
            lag = int(np.argmax(c))
            m = min(len(rb), len(tb))
            e += np.sum(rb[:m] != np.roll(tb, -lag)[:m])
            nb += m
            lags.append(lag)
        res.append((e / nb, perm, lags, nb))
    return min(res, key=lambda r: r[0])


def run_fixed(codes, dist_km, prm=P, nsym=None, return_all=False, fll_g=None):
    H = cd_filter(fx.NFFT, prm.sps_rx * prm.Rs, dist_km * 1e3, prm)
    hq = fx.quant_H(H)
    xr = np.zeros((2, codes.shape[-1]), np.int64)
    xi = np.zeros_like(xr)
    for p in range(2):
        xr[p], xi[p], nvalid = fx.cdc_fx(codes[p, 0], codes[p, 1], hq)
    xr, xi = xr[:, :nvalid], xi[:, :nvalid]
    out = fx.run_core(xr, xi, nsym, fll_g=fll_g)
    if return_all:
        return out, (xr, xi), hq
    return out


def snr_fx(ycr, yci, txsym, perm, skip=12000, tail=256):
    """EVM SNR from the CPR output (genie quadrant per 1024 block)."""
    vals = []
    pts = []
    for p in range(2):
        y = (ycr[perm[p], skip:-tail] + 1j * yci[perm[p], skip:-tail]) / (fx.S_LVL * np.sqrt(10))
        s = txsym[p]
        c = ifft(fft(s) * np.conj(fft(np.r_[y, np.zeros(len(s) - len(y))])))
        lag = int(np.argmax(np.abs(c)))
        ss = np.roll(s, -lag)[:len(y)]
        out = np.zeros_like(y)
        for b in range(0, len(y), 1024):
            r = np.sum(y[b:b + 1024] * np.conj(ss[b:b + 1024]))
            out[b:b + 1024] = y[b:b + 1024] * np.exp(-1j * np.round(np.angle(r) / (np.pi / 2)) * np.pi / 2)
        g = np.sum(out * np.conj(ss)) / np.sum(np.abs(ss) ** 2)
        vals.append(np.mean(np.abs(ss) ** 2) / np.mean(np.abs(out / g - ss) ** 2))
        pts.append(out)
    return 10 * np.log10(np.mean(vals)), pts


def simulate_fx(osnr=None, dist_km=0, nsym=2 ** 16, seed=1, prm_over=None, launch=None, fll_g=None):
    codes, tx, prm = gen_codes(osnr, dist_km, nsym, seed, prm_over, launch)
    out = run_fixed(codes, dist_km, prm, fll_g=fll_g)
    ymr, ymi, yfr, yfi, ycr, yci, bits, incs, bhat = out
    ber, perm, lags, nb = ber_bits(bits, tx['bits'])
    snr, _ = snr_fx(ycr, yci, tx['sym'], perm)
    return dict(ber=float(ber), snr=float(snr), nbits=int(nb), perm=perm)


if __name__ == '__main__':
    import time
    t = time.time()
    print(simulate_fx(osnr=24), time.time() - t)
