"""
Bit-true fixed-point model of the CDSP-1 receive DSP.
Every arithmetic operation here is mirrored 1:1 in the RTL (rtl/*.v);
Verilator outputs are compared against this model bit-for-bit.

Conventions: rnd(v,s) = (v + 2^(s-1)) >>> s  (round-half-up, arithmetic shift)
             sat(v,b) = clamp to signed b-bit range
"""
import numpy as np
from numba import njit

NFFT = 1024
NOV = 512
NB = NFFT - NOV
LOG2N = 10
FWD_SH = [0, 1, 0, 1, 0, 1, 0, 1, 0, 1]     # forward FFT per-stage >>1
INV_SH = [0, 1, 0, 1, 0, 1, 0, 1, 0, 1]     # inverse FFT per-stage >>1
OUT_SH = 4                                  # CDC output scaling shift
XW = 10                                     # CDC output word width (MIMO input)
NTAPS = 9
ES = 6             # error scaling shift
US_CMA = 3         # tap update shift during CMA (mu_eff ~ 2^-10)
US_RDE = 6         # tap update shift during RDE (mu_eff ~ 2^-13)
N_CMA = 8000
R_CMA_FX = 54067   # 1.32 * 10 * S^2, S = 64
R_RDE_FX = (8192, 40960, 73728)
TH_RDE_FX = (24576, 57344)
FOE_BLK = 256
BPS_B = 16
BPS_NB = 32
S_LVL = 64
FLL_G = 8          # FLL integral gain: inc -= (sum dphi * FLL_G) >> 2


def rnd(v, s):
    return (v + (1 << (s - 1))) >> s if s > 0 else v


def sat(v, b):
    lo, hi = -(1 << (b - 1)), (1 << (b - 1)) - 1
    return np.clip(v, lo, hi)


def bitrev(k, n=LOG2N):
    r = 0
    for i in range(n):
        r = (r << 1) | ((k >> i) & 1)
    return r


TW_C = np.array([int(round(16384 * np.cos(2 * np.pi * m / NFFT))) for m in range(NFFT // 2)], np.int64)
TW_S = np.array([int(round(-16384 * np.sin(2 * np.pi * m / NFFT))) for m in range(NFFT // 2)], np.int64)
BR = np.array([bitrev(k) for k in range(NFFT)])


def quant_H(H):
    """Q14 static equaliser coefficients, stored in bit-reversed order."""
    hr = sat(np.round(H.real * 16384).astype(np.int64), 16)
    hi = sat(np.round(H.imag * 16384).astype(np.int64), 16)
    return hr[BR], hi[BR]


# ------------------------------------------------------------------ CDC
def _cmul_rnd(ar, ai, br, bi, s):
    return rnd(ar * br - ai * bi, s), rnd(ar * bi + ai * br, s)


def fft_dif(vr, vi):
    """vr, vi: (nblk, N) int64.  Natural in -> bit-reversed out."""
    nb = vr.shape[0]
    for s in range(LOG2N):
        L = NFFT >> (s + 1)
        ar = vr.reshape(nb, -1, 2, L)
        ai = vi.reshape(nb, -1, 2, L)
        a_r, a_i, b_r, b_i = ar[:, :, 0], ai[:, :, 0], ar[:, :, 1], ai[:, :, 1]
        tr, ti, dr, di = a_r + b_r, a_i + b_i, a_r - b_r, a_i - b_i
        if FWD_SH[s]:
            tr, ti, dr, di = rnd(tr, 1), rnd(ti, 1), rnd(dr, 1), rnd(di, 1)
        tr, ti, dr, di = sat(tr, 16), sat(ti, 16), sat(dr, 16), sat(di, 16)
        m = np.arange(L) * (NFFT // (2 * L))
        c, sn = TW_C[m], TW_S[m]
        br_, bi_ = _cmul_rnd(dr, di, c, sn, 14)
        out_r = np.stack([tr, sat(br_, 16)], 2).reshape(nb, NFFT)
        out_i = np.stack([ti, sat(bi_, 16)], 2).reshape(nb, NFFT)
        vr, vi = out_r, out_i
    return vr, vi


def ifft_dit(vr, vi):
    """Bit-reversed in -> natural out, inverse (conjugate twiddles)."""
    nb = vr.shape[0]
    for s in range(LOG2N):
        L = 1 << s
        ar = vr.reshape(nb, -1, 2, L)
        ai = vi.reshape(nb, -1, 2, L)
        a_r, a_i, b_r, b_i = ar[:, :, 0], ai[:, :, 0], ar[:, :, 1], ai[:, :, 1]
        m = np.arange(L) * (NFFT // (2 * L))
        c, sn = TW_C[m], -TW_S[m]
        pr, pi = _cmul_rnd(b_r, b_i, c, sn, 14)
        pr, pi = sat(pr, 16), sat(pi, 16)
        tr, ti, dr, di = a_r + pr, a_i + pi, a_r - pr, a_i - pi
        if INV_SH[s]:
            tr, ti, dr, di = rnd(tr, 1), rnd(ti, 1), rnd(dr, 1), rnd(di, 1)
        tr, ti, dr, di = sat(tr, 16), sat(ti, 16), sat(dr, 16), sat(di, 16)
        vr = np.stack([tr, dr], 2).reshape(nb, NFFT)
        vi = np.stack([ti, di], 2).reshape(nb, NFFT)
    return vr, vi


def cdc_fx(ci, cq, hq):
    """One polarisation. ci, cq: int8 ADC codes (length n). hq=(hr,hi) bit-rev.
    Returns int10 I/Q, same length n (samples beyond last full block = 0)."""
    n = len(ci)
    nblk = (n - (NFFT - NOV // 2)) // NB + 1
    x = np.zeros(n + NOV // 2, np.int64)
    xr = np.r_[np.zeros(NOV // 2, np.int64), ci.astype(np.int64)] << 6
    xi = np.r_[np.zeros(NOV // 2, np.int64), cq.astype(np.int64)] << 6
    idx = np.arange(nblk)[:, None] * NB + np.arange(NFFT)[None, :]
    vr, vi = fft_dif(xr[idx], xi[idx])
    yr, yi = _cmul_rnd(vr, vi, hq[0][None, :], hq[1][None, :], 14)
    yr, yi = sat(yr, 16), sat(yi, 16)
    zr, zi = ifft_dit(yr, yi)
    sl = slice(NOV // 2, NOV // 2 + NB)
    outr = np.zeros(n, np.int64)
    outi = np.zeros(n, np.int64)
    outr[:nblk * NB] = sat(rnd(zr[:, sl], OUT_SH), XW).ravel()
    outi[:nblk * NB] = sat(rnd(zi[:, sl], OUT_SH), XW).ravel()
    return outr, outi, nblk * NB


# ------------------------------------------------------------------ core
def _qtab():
    return np.array([int(round(2047 * np.sin(2 * np.pi * (i + 0.5) / 1024))) for i in range(256)], np.int64)


QTAB = _qtab()
ATAN = np.array([int(round(np.arctan(2.0 ** -i) / (2 * np.pi) * 65536)) for i in range(14)], np.int64)
BPS_C = np.array([int(round(2047 * np.cos((b / BPS_B - 0.5) * np.pi / 2))) for b in range(BPS_B)], np.int64)
BPS_S = np.array([int(round(2047 * np.sin((b / BPS_B - 0.5) * np.pi / 2))) for b in range(BPS_B)], np.int64)
INV_GRAY = np.array([0, 1, 3, 2], np.int64)   # quadrant step -> bits b0b1 (as integer 2*b0+b1)


@njit(cache=True)
def _rnd(v, s):
    return (v + (1 << (s - 1))) >> s


@njit(cache=True)
def _sat(v, b):
    hi = (1 << (b - 1)) - 1
    lo = -(1 << (b - 1))
    return hi if v > hi else (lo if v < lo else v)


@njit(cache=True)
def _sincos(ph, qtab):
    a = (ph >> 6) & 1023
    q = a >> 8
    i = a & 255
    s0 = qtab[i]
    c0 = qtab[255 - i]
    if q == 0:
        return c0, s0
    elif q == 1:
        return -s0, c0
    elif q == 2:
        return -c0, -s0
    else:
        return s0, -c0


@njit(cache=True)
def _cordic(X, Y, atan):
    z = 0
    if X < 0:
        X = -X
        Y = -Y
        z = 32768
    for i in range(14):
        if Y > 0:
            X, Y = X + (Y >> i), Y - (X >> i)
            z += atan[i]
        else:
            X, Y = X - (Y >> i), Y + (X >> i)
            z -= atan[i]
    z = z & 0xFFFF
    if z >= 32768:
        z -= 65536
    return z


@njit(cache=True)
def _slice(v):
    q = v >> 7          # floor(v/128)
    if q < -2:
        q = -2
    if q > 1:
        q = 1
    return 128 * q + 64


@njit(cache=True)
def core_fx(xr, xi, nsym, qtab, atan, bc, bs, inv_gray, params):
    NT, ES_, USC, USR, NCMA = params[0], params[1], params[2], params[3], params[4]
    # ---------------- MIMO state
    hr = np.zeros((2, 2, NT), np.int64)
    hi = np.zeros((2, 2, NT), np.int64)
    hr[0, 0, NT // 2] = 1 << 24
    hr[1, 1, NT // 2] = 1 << 24
    ymr = np.zeros((2, nsym), np.int64)
    ymi = np.zeros((2, nsym), np.int64)
    # ---------------- NCO / FLL state
    inc = 0
    ph = 0
    yfr = np.zeros((2, nsym), np.int64)
    yfi = np.zeros((2, nsym), np.int64)
    incs = np.zeros(nsym, np.int64)
    # ---------------- CPR outputs
    ycr = np.zeros((2, nsym), np.int64)
    yci = np.zeros((2, nsym), np.int64)
    bits = np.zeros((2, nsym, 4), np.int64)
    bhat = np.zeros((2, nsym // 32 + 1), np.int64)
    prevb = np.array([8, 8])
    qq = np.array([0, 0])
    qprev = np.array([0, 0])
    prevphi = np.array([8, 8])
    fll_acc = 0
    gacc = np.array([1 << 20, 1 << 20], np.int64)   # gain Q20 (g = gacc >> 8, Q12)
    dg_acc = np.zeros(2, np.int64)
    fifo_d = np.zeros(2, np.int64)                   # FLL pending (block m-1, m)
    fifo_g = np.zeros((2, 2), np.int64)              # gain pending
    accb = np.zeros((2, 16), np.int64)
    for k in range(nsym):
        # ======== MIMO (y uses taps before this symbol's update)
        for o in range(2):
            ar = 0
            ai = 0
            for i in range(2):
                for t in range(NT):
                    sx = xr[i, 2 * k + NT - 1 - t]
                    sy = xi[i, 2 * k + NT - 1 - t]
                    h_r = _sat(hr[o, i, t] >> 11, 16)
                    h_i = _sat(hi[o, i, t] >> 11, 16)
                    ar += h_r * sx - h_i * sy
                    ai += h_r * sy + h_i * sx
            ymr[o, k] = _sat(_rnd(ar, 13), 12)
            ymi[o, k] = _sat(_rnd(ai, 13), 12)
        for o in range(2):
            yr_ = ymr[o, k]
            yi_ = ymi[o, k]
            a2 = yr_ * yr_ + yi_ * yi_
            if k < NCMA:
                R = 54067
                us = USC
            else:
                us = USR
                if a2 < 24576:
                    R = 8192
                elif a2 < 57344:
                    R = 40960
                else:
                    R = 73728
            er = _sat(_rnd(R - a2, 8), 16)
            e_r = _sat(_rnd(yr_ * er, ES_), 16)
            e_i = _sat(_rnd(yi_ * er, ES_), 16)
            for i in range(2):
                for t in range(NT):
                    sx = xr[i, 2 * k + NT - 1 - t]
                    sy = xi[i, 2 * k + NT - 1 - t]
                    hr[o, i, t] = _sat(hr[o, i, t] + _rnd(e_r * sx + e_i * sy, us), 32)
                    hi[o, i, t] = _sat(hi[o, i, t] + _rnd(e_i * sx - e_r * sy, us), 32)
        # ======== NCO derotation (frequency set by the BPS-driven FLL below)
        if k % 32 == 0 and k > 0:
            # loop updates computed at the end of block m are applied at block m+2
            inc = _sat(inc - ((fifo_d[0] * params[5]) >> 2), 16)
            fifo_d[0] = fifo_d[1]
            for p in range(2):
                gacc[p] = _sat(gacc[p] + fifo_g[0, p], 32)
                fifo_g[0, p] = fifo_g[1, p]
        incs[k] = inc
        c, s = _sincos(ph, qtab)
        for p in range(2):
            yr_ = ymr[p, k]
            yi_ = ymi[p, k]
            t_r = _sat(_rnd(yr_ * c + yi_ * s, 11), 12)
            t_i = _sat(_rnd(yi_ * c - yr_ * s, 11), 12)
            g = _sat(gacc[p] >> 8, 16)
            yfr[p, k] = _sat(_rnd(t_r * g, 12), 12)
            yfi[p, k] = _sat(_rnd(t_i * g, 12), 12)
        ph = (ph + inc) & 0xFFFF
        # ======== CPR block BPS (decide at end of each 32-symbol block)
        for p in range(2):
            for b in range(16):
                rr = _sat(_rnd(yfr[p, k] * bc[b] - yfi[p, k] * bs[b], 11), 12)
                ri = _sat(_rnd(yfr[p, k] * bs[b] + yfi[p, k] * bc[b], 11), 12)
                dr_ = rr - _slice(rr)
                di_ = ri - _slice(ri)
                d = _rnd(dr_ * dr_ + di_ * di_, 6)
                if d > 65535:
                    d = 65535
                accb[p, b] += d
        if k % 32 == 31:
            for p in range(2):
                best = 0
                bv = accb[p, 0]
                for b in range(1, 16):
                    if accb[p, b] < bv:
                        bv = accb[p, b]
                        best = b
                if best - prevb[p] > 8:
                    qq[p] = (qq[p] - 1) & 3
                elif best - prevb[p] < -8:
                    qq[p] = (qq[p] + 1) & 3
                prevb[p] = best
                phi = (best + 16 * qq[p]) & 63
                dlt = ((phi - prevphi[p] + 32) & 63) - 32
                prevphi[p] = phi
                fll_acc += dlt
                bhat[p, k // 32] = best
                for j in range(k - 31, k + 1):
                    rr = _sat(_rnd(yfr[p, j] * bc[best] - yfi[p, j] * bs[best], 11), 12)
                    ri = _sat(_rnd(yfr[p, j] * bs[best] + yfi[p, j] * bc[best], 11), 12)
                    if qq[p] == 1:
                        rr, ri = -ri, rr
                    elif qq[p] == 2:
                        rr, ri = -rr, -ri
                    elif qq[p] == 3:
                        rr, ri = ri, -rr
                    ycr[p, j] = rr
                    yci[p, j] = ri
                    # decision -> quadrant / intra index -> differential decode
                    dre = _slice(rr)
                    dim = _slice(ri)
                    if dre > 0 and dim > 0:
                        qd = 0
                        u, v = dre, dim
                    elif dre < 0 and dim > 0:
                        qd = 1
                        u, v = dim, -dre
                    elif dre < 0 and dim < 0:
                        qd = 2
                        u, v = -dre, -dim
                    else:
                        qd = 3
                        u, v = -dim, dre
                    intra = (1 if u > 100 else 0) + (2 if v > 100 else 0)
                    dg_acc[p] += (rr * dre + ri * dim) - (dre * dre + dim * dim)
                    step = (qd - qprev[p]) & 3
                    g = inv_gray[step]
                    bits[p, j, 0] = g >> 1
                    bits[p, j, 1] = g & 1
                    bits[p, j, 2] = intra >> 1
                    bits[p, j, 3] = intra & 1
                    qprev[p] = qd
                accb[p, :] = 0
                fifo_g[1, p] = -_rnd(dg_acc[p], 4)
                dg_acc[p] = 0
            fifo_d[1] = fll_acc
            fll_acc = 0
    return ymr, ymi, yfr, yfi, ycr, yci, bits, incs, bhat


def run_core(xr, xi, nsym=None, ntaps=NTAPS, es=ES, usc=US_CMA, usr=US_RDE, ncma=N_CMA, fll_g=None):
    fll_g = FLL_G if fll_g is None else fll_g
    n = xr.shape[1]
    if nsym is None:
        nsym = ((n - ntaps) // 2 // 32) * 32
    prm = np.array([ntaps, es, usc, usr, ncma, fll_g], np.int64)
    return core_fx(xr.astype(np.int64), xi.astype(np.int64), nsym, QTAB, ATAN, BPS_C, BPS_S,
                   INV_GRAY, prm)
