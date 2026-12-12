"""
Eigenmode-expansion (EME) design of the MMI devices in the 2-D effective-index
picture (same index model as the FDTD).  1-D finite-difference mode solver
for the MMI cross-section and access waveguides; field expansion at the input
facet, propagation, overlap with output waveguide modes at the output facet.
"""
import numpy as np, json, sys
from scipy.linalg import eigh_tridiagonal
N_CORE, N_CLAD = 2.85, 1.444


def modes(n_prof, y, lam, nmax=60):
    dy = y[1] - y[0]
    k0 = 2 * np.pi / lam
    d = -2 / dy ** 2 + (k0 * n_prof) ** 2
    e = np.ones(len(y) - 1) / dy ** 2
    w, v = eigh_tridiagonal(d, e, select='i', select_range=(len(y) - nmax, len(y) - 1))
    beta2 = w[::-1]; v = v[:, ::-1]
    keep = beta2 > (k0 * N_CLAD) ** 2
    beta = np.sqrt(beta2[keep]); v = v[:, keep]
    v = v / np.sqrt(np.sum(np.abs(v) ** 2, 0) * dy)
    return beta, v


def wg_profile(y, centers, w):
    n = np.full_like(y, N_CLAD)
    for c in centers:
        n[np.abs(y - c) <= w / 2] = N_CORE
    return n


def mmi_S(W, L, pin, pout, wwg, lam):
    y = np.arange(-W / 2 - 3, W / 2 + 3, 0.01)
    dy = y[1] - y[0]
    bm, vm = modes(wg_profile(y, [0.0], W), y, lam)
    S = np.zeros((len(pout), len(pin)), complex)
    ins = []
    for c in pin:
        b, v = modes(wg_profile(y, [c], wwg), y, lam, nmax=4)
        ins.append(v[:, 0])
    outs = []
    for c in pout:
        b, v = modes(wg_profile(y, [c], wwg), y, lam, nmax=4)
        outs.append(v[:, 0])
    for j, fin in enumerate(ins):
        a = vm.T @ fin * dy                       # expansion coefficients
        fL = vm @ (a * np.exp(-1j * bm * L))
        for k, fo in enumerate(outs):
            S[k, j] = np.sum(fo * fL) * dy
    return S


def hybrid_metrics(S):
    """inputs: col0 = signal, col1 = LO. returns total T, imbalance, phase relations"""
    T = np.abs(S[:, 0]) ** 2
    ph = np.angle(S[:, 0] * np.conj(S[:, 1]))
    return T, ph


if __name__ == '__main__':
    W = 8.0
    ys = [-3 * W / 8, -W / 8, W / 8, 3 * W / 8]
    best = None
    rows = []
    for wwg in [1.2, 1.4, 1.6]:
        for L in np.arange(100, 135, 0.25):
            S = mmi_S(W, L, ys[:2], ys, wwg, 1.55)
            T, ph = hybrid_metrics(S)
            tot = T.sum()
            imb = 10 * np.log10(T.max() / T.min())
            rows.append((wwg, L, tot, imb))
            score = tot - 0.05 * imb
            if best is None or score > best[0]:
                best = (score, wwg, L, tot, imb)
    print('best', best)
    wwg, L = best[1], best[2]
    lams = np.linspace(1.50, 1.60, 41)
    Sl = np.array([mmi_S(W, L, ys[:2], ys, wwg, l) for l in lams])
    np.savez('../data/eme_hybrid.npz', lam=lams, S=Sl, W=W, L=L, wwg=wwg, sweep=np.array(rows))
    # field map at 1550 (input port 0) for figure
    y = np.arange(-W / 2 - 3, W / 2 + 3, 0.02)
    bm, vm = modes(wg_profile(y, [0.0], W), y, 1.55)
    b, v = modes(wg_profile(y, [ys[0]], wwg), y, 1.55, nmax=4)
    a = vm.T @ v[:, 0] * 0.02
    zs = np.linspace(0, L, 600)
    F = np.abs(vm @ (a[:, None] * np.exp(-1j * bm[:, None] * zs[None, :])))
    np.savez('../data/eme_hybrid_field.npz', y=y, z=zs, F=F)
    # 1x2 splitter: symmetric interference L = 3 Lpi / 8 (input at centre)
    best2 = None
    for W2 in [2.8, 3.0, 3.2]:
        for L2 in np.arange(5, 40, 0.1):
            S = mmi_S(W2, L2, [0.0], [-W2 / 4, W2 / 4], 1.0, 1.55)
            tot = np.sum(np.abs(S) ** 2)
            if best2 is None or tot > best2[0]:
                best2 = (tot, W2, L2)
    print('splitter', best2)
    W2, L2 = best2[1], best2[2]
    Ss = np.array([mmi_S(W2, L2, [0.0], [-W2 / 4, W2 / 4], 1.0, l) for l in lams])
    np.savez('../data/eme_split.npz', lam=lams, S=Ss, W=W2, L=L2)
