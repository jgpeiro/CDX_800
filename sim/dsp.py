"""Coherent receiver DSP: floating-point reference algorithms."""
import numpy as np
from numpy.fft import fft, ifft, fftfreq
from numba import njit
from link import P, CONST_N, decode, C0

R_CMA = 1.32                         # E|s|^4/E|s|^2 for unit-power 16QAM
R_RDE = np.array([0.2, 1.0, 1.8])    # squared radii of unit-power 16QAM


def front_end(codes):
    """ADC codes (2,2,N) -> complex (2,N); DC removal, GSOP, normalisation."""
    x = codes.astype(float) + 0.5
    x = x - x.mean(-1, keepdims=True)
    out = np.zeros((2, x.shape[-1]), complex)
    for p in range(2):
        i, q = x[p]
        i = i / np.sqrt(np.mean(i ** 2))
        q = q - np.mean(i * q) * i
        q = q / np.sqrt(np.mean(q ** 2))
        out[p] = i + 1j * q
    return out


def cd_filter(nfft, fs, L, prm=P, matched=True):
    """Static frequency-domain equaliser: CD inverse x RRC matched filter."""
    from link import rrc_spectrum
    beta2 = -prm.D * prm.lam ** 2 / (2 * np.pi * C0)
    f = fftfreq(nfft, 1 / fs)
    w = 2 * np.pi * f
    H = np.exp(-1j * beta2 / 2 * w ** 2 * L)
    if matched:
        H = H * rrc_spectrum(f, prm.Rs, prm.beta)
    return H


def cdc_overlap_save(x, L, nfft=1024, nov=512, prm=P):
    fs = prm.sps_rx * prm.Rs
    H = cd_filter(nfft, fs, L, prm)
    nb = nfft - nov
    n = x.shape[-1]
    nblk = int(np.ceil(n / nb))
    xp = np.concatenate([x[:, -nov // 2:], x, x[:, :nblk * nb - n + nov // 2]], 1)  # circular
    y = np.zeros((2, nblk * nb), complex)
    for b in range(nblk):
        seg = xp[:, b * nb: b * nb + nfft]
        if seg.shape[1] < nfft:
            seg = np.concatenate([seg, x[:, :nfft - seg.shape[1]]], 1)
        Y = ifft(fft(seg, axis=1) * H, axis=1)
        y[:, b * nb:(b + 1) * nb] = Y[:, nov // 2: nov // 2 + nb]
    return y[:, :n]


@njit(cache=True)
def mimo_cma_rde(x, ntaps, mu_cma, mu_rde, n_cma, r_cma, r_rde):
    """2x2 butterfly, T/2-spaced, 1 output per 2 inputs.
    y = sum h*x ; h <- h + mu * e * conj(x)"""
    nsym = x.shape[1] // 2 - ntaps
    h = np.zeros((2, 2, ntaps), np.complex128)
    h[0, 0, ntaps // 2] = 1.0
    h[1, 1, ntaps // 2] = 1.0
    y = np.zeros((2, nsym), np.complex128)
    for k in range(nsym):
        xv = x[:, 2 * k: 2 * k + ntaps][:, ::-1]
        for o in range(2):
            acc = 0j
            for i in range(2):
                for t in range(ntaps):
                    acc += h[o, i, t] * xv[i, t]
            y[o, k] = acc
        for o in range(2):
            a2 = y[o, k].real ** 2 + y[o, k].imag ** 2
            if k < n_cma:
                e = y[o, k] * (r_cma - a2)
                mu = mu_cma
            else:
                # nearest radius
                best = r_rde[0]
                for r in r_rde:
                    if abs(a2 - r) < abs(a2 - best):
                        best = r
                e = y[o, k] * (best - a2)
                mu = mu_rde
            for i in range(2):
                for t in range(ntaps):
                    h[o, i, t] += mu * e * np.conj(xv[i, t])
    return y, h


def foe_4th(y, block=None):
    """Differential 4th-power frequency estimator. Returns derotated y, df*Ts."""
    z = (y[:, 1:] * np.conj(y[:, :-1])) ** 4
    dphi = np.angle(np.sum(z)) / 4
    k = np.arange(y.shape[1])
    return y * np.exp(-1j * dphi * k), dphi / (2 * np.pi)


@njit(cache=True)
def _slice16(v):
    re = v.real * np.sqrt(10.0)
    im = v.imag * np.sqrt(10.0)
    re = 2.0 * np.floor(re / 2.0) + 1.0
    im = 2.0 * np.floor(im / 2.0) + 1.0
    re = min(max(re, -3.0), 3.0)
    im = min(max(im, -3.0), 3.0)
    return (re + 1j * im) / np.sqrt(10.0)


@njit(cache=True)
def bps(y, B, W):
    """Blind phase search with sliding window (2W+1) and quadrant unwrap."""
    n = y.shape[0]
    phis = (np.arange(B) / B - 0.5) * np.pi / 2
    d = np.zeros((B, n))
    for b in range(B):
        r = np.exp(1j * phis[b])
        for k in range(n):
            v = y[k] * r
            s = _slice16(v)
            d[b, k] = abs(v - s) ** 2
    cs = np.zeros((B, n + 1))
    for b in range(B):
        for k in range(n):
            cs[b, k + 1] = cs[b, k] + d[b, k]
    est = np.zeros(n)
    prev = 0.0
    q = 0
    for k in range(n):
        lo = max(0, k - W)
        hi = min(n, k + W + 1)
        best = 0
        bv = 1e30
        for b in range(B):
            v = cs[b, hi] - cs[b, lo]
            if v < bv:
                bv = v
                best = b
        ph = phis[best]
        dd = ph - prev
        if dd > np.pi / 4:
            q -= 1
        elif dd < -np.pi / 4:
            q += 1
        prev = ph
        est[k] = ph + q * np.pi / 2
    return y * np.exp(1j * est), est


def hard_idx(y):
    d = np.abs(y[..., None] - CONST_N)
    return np.argmin(d, axis=-1)


def align_ber(rx_idx, tx_bits, skip=0):
    """BER after differential decoding, searching delay and pol swap."""
    tx_d = tx_bits  # (2, 4N) original data bits
    best = None
    rb_all = [decode(rx_idx[p]) for p in range(2)]
    res = []
    for perm in ((0, 1), (1, 0)):
        errs = 0
        nb = 0
        dly = []
        for p in range(2):
            rb = rb_all[perm[p]]
            tb = tx_d[p]
            # symbol-level delay by correlating bit streams (+-1), via FFT
            n = 4 * 4096
            a = 2.0 * rb[skip * 4: skip * 4 + n] - 1
            c = np.abs(ifft(fft(2.0 * tb - 1) * np.conj(fft(np.r_[a, np.zeros(len(tb) - len(a))]))))
            lag = int(np.argmax(c))
            lag -= lag % 4
            m = min(len(rb) - skip * 4, len(tb) - lag)
            # rx bit j (from rx symbol skip+j/4 +1) corresponds to tx bit lag + j
            e = np.sum(rb[skip * 4: skip * 4 + m] != np.roll(tb, -lag)[:m])
            errs += e
            nb += m
            dly.append(lag // 4)
        res.append((errs / nb, perm, dly, nb))
    return min(res, key=lambda r: r[0])


def snr_genie(y, tx_sym, perm, blk=1024):
    """EVM-SNR with genie quadrant (per block) and delay alignment."""
    snrs = []
    ys = []
    for p in range(2):
        yy = y[perm[p]]
        s = tx_sym[p]
        c = ifft(fft(s) * np.conj(fft(np.r_[yy, np.zeros(len(s) - len(yy))])))
        lag = int(np.argmax(np.abs(c)))
        ss = np.roll(s, -lag)[:len(yy)]
        out = np.zeros_like(yy)
        for b in range(0, len(yy), blk):
            seg = yy[b:b + blk]
            r = np.sum(seg * np.conj(ss[b:b + blk]))
            q = np.round(np.angle(r) / (np.pi / 2))
            out[b:b + blk] = seg * np.exp(-1j * q * np.pi / 2)
        g = np.sum(out * np.conj(ss)) / np.sum(np.abs(ss) ** 2)
        e = out / g - ss
        snrs.append(np.mean(np.abs(ss) ** 2) / np.mean(np.abs(e) ** 2))
        ys.append((out / g, ss))
    return 10 * np.log10(np.mean(snrs)), ys


def ngmi(yrx, stx):
    """Bit-wise GMI / NGMI with Gaussian max-log LLRs on the (non-diff) labels."""
    e = yrx - stx
    s2 = np.mean(np.abs(e) ** 2)
    labels = np.arange(16)
    bits = np.stack([(labels >> (3 - i)) & 1 for i in range(4)], 1)  # 16x4 (index bits)
    d = -np.abs(yrx[:, None] - CONST_N[None, :]) ** 2 / s2
    tx_idx = np.argmin(np.abs(stx[:, None] - CONST_N[None, :]), 1)
    tot = 0.0
    for i in range(4):
        l0 = np.max(np.where(bits[:, i] == 0, d, -np.inf), 1)
        l1 = np.max(np.where(bits[:, i] == 1, d, -np.inf), 1)
        llr = l0 - l1
        b = bits[tx_idx, i]
        sgn = 1 - 2 * b
        tot += np.mean(np.log2(1 + np.exp(-np.clip(sgn * llr, -50, 50))))
    gmi = 4 - tot
    return gmi, gmi / 4


def ber_theory_16qam(snr_db):
    from scipy.special import erfc
    s = 10 ** (np.asarray(snr_db) / 10)
    return 3 / 8 * erfc(np.sqrt(s / 10))


@njit(cache=True)
def bps_block(y, B, Nb):
    """Block BPS: one phase per block of Nb symbols, block-level unwrap."""
    n = y.shape[0]
    phis = (np.arange(B) / B - 0.5) * np.pi / 2
    out = np.zeros_like(y)
    est = np.zeros(n)
    prevb = B // 2
    q = 0
    for s0 in range(0, n - Nb + 1, Nb):
        best = 0
        bv = 1e30
        for b in range(B):
            r = np.exp(1j * phis[b])
            acc = 0.0
            for k in range(s0, s0 + Nb):
                v = y[k] * r
                acc += abs(v - _slice16(v)) ** 2
            if acc < bv:
                bv = acc
                best = b
        if best - prevb > B // 2:
            q -= 1
        elif best - prevb < -(B // 2):
            q += 1
        prevb = best
        ph = phis[best] + q * np.pi / 2
        for k in range(s0, s0 + Nb):
            out[k] = y[k] * np.exp(1j * ph)
            est[k] = ph
    return out, est
