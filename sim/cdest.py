import numpy as np
from numpy.fft import fft, ifft, fftfreq
from link import P, C0, rrc_spectrum

def coarse_foe(x, fs, Rs=P.Rs, iters=6):
    """Spectral-centroid frequency estimate, iterated as the LO-retuning loop
    (each iteration = one LO fine-tune step)."""
    X = np.sum(np.abs(fft(x, axis=1)) ** 2, 0)
    f = fftfreq(x.shape[1], 1 / fs)
    est = 0.0
    for _ in range(iters):
        m = np.abs(f - est) < 0.5 * Rs
        est = np.sum(f[m] * X[m]) / np.sum(X[m])
    return est

def cd_scan(x, fs, cds_psnm, nfft=4096, prm=P):
    """Blind CD estimate: minimise the normalised 4th moment (kurtosis) of the
    CD-compensated, matched-filtered signal."""
    n = (x.shape[1] // nfft) * nfft
    X = fft(x[:, :n].reshape(2, -1, nfft), axis=2)
    f = fftfreq(nfft, 1 / fs)
    w = 2 * np.pi * f
    Hm = rrc_spectrum(f, prm.Rs, prm.beta)
    met = []
    for cd in cds_psnm:
        b2L = -cd * 1e-12 / 1e-9 * prm.lam ** 2 / (2 * np.pi * C0)
        y = ifft(X * Hm * np.exp(-1j * b2L / 2 * w ** 2), axis=2)
        p = np.abs(y) ** 2
        met.append(np.mean(p ** 2) / np.mean(p) ** 2)
    return np.array(met)


def coarse_foe_4th(x, fs, L, prm=P):
    """Coarse FO estimate before the matched filter: CD-only compensation,
    4th-power spectral line (both polarisations), range +-fs/8."""
    n = x.shape[1]
    f = fftfreq(n, 1 / fs)
    b2 = -prm.D * prm.lam ** 2 / (2 * np.pi * C0)
    y = ifft(fft(x, axis=1) * np.exp(-1j * b2 / 2 * (2 * np.pi * f) ** 2 * L), axis=1)
    S = np.sum(np.abs(fft(y ** 4, axis=1)) ** 2, 0)
    S[0] = 0
    return f[np.argmax(S)] / 4
