"""
800G DP-16QAM coherent link model (float reference model).

Signal chain:  bits -> diff-quadrant 16QAM -> RRC (beta) -> TX pre-emphasis
-> MZM arcsin predistortion -> DAC (8 b, ENOB) -> TX analog response
-> IQ-MZM (sin transfer) -> laser phase noise -> fiber (Manakov SSFM, PMD)
-> EDFAs (ASE) -> RX: LO laser (offset + phase noise) -> 90deg hybrid
-> balanced PDs (shot + thermal noise) -> TIA response -> ADC (8 b, ENOB)

All units SI.  Fields are complex envelopes with |E|^2 = optical power [W].
"""
import numpy as np
from numpy.fft import fft, ifft, fftfreq

C0 = 299792458.0
H_PLANCK = 6.62607015e-34
Q_E = 1.602176634e-19


class P:
    """Design parameters (single source of truth, imported everywhere)."""
    Rs = 118.2e9            # symbol rate [Bd]
    sps = 4                 # simulation oversampling (optical domain)
    sps_rx = 2              # ADC samples per symbol
    beta = 0.05             # RRC roll-off
    lam = 1550.12e-9        # channel wavelength (193.4 THz)
    # transmitter
    dac_bits = 8
    dac_enob = 5.8
    tx_bw = 45e9            # combined DAC+driver+MZM 3-dB bandwidth (Gaussian equiv.; MZM from TFLN model)
    tx_preemph_max_db = 6.0 # max pre-emphasis gain
    mzm_swing = 0.75        # peak drive / Vpi (after predistortion)
    linewidth_tx = 100e3
    p_tx_dbm = -10.0        # module output power (per channel)
    # fiber (SSMF)
    D = 17e-6               # 17 ps/nm/km -> s/m^2
    alpha_db_km = 0.20
    gamma = 1.3e-3          # 1/(W m)
    pmd = 0.1e-12 / np.sqrt(1e3)  # 0.1 ps/sqrt(km)
    span_km = 120.0      # worst case: single 120 km amplified span
    n_spans = 1
    nf_db = 5.5
    p_launch_dbm = 1.0      # per channel launch into each span
    # receiver
    linewidth_lo = 100e3
    f_offset = 1.2e9        # LO - TX frequency offset
    p_lo_dbm = 13.0
    p_rx_dbm = -8.0         # signal into PIC after pre-amp/demux
    resp = 0.9              # A/W
    tia_in_noise = 18e-12   # A/sqrt(Hz)
    rx_bw = 45e9            # PD+TIA+ADC 3-dB bandwidth
    hyb_phase_err_deg = 3.7 # worst case in C-band, 4x4 MMI hybrid (2-D FDTD, MEEP)
    hyb_imbalance_db = 0.6  # I/Q imbalance, same FDTD
    adc_bits = 8
    adc_enob = 5.8
    rx_skew_ps = 0.0


# ---------------------------------------------------------------- mapping
# Rotationally-invariant Gray-like 16QAM: 2 MSBs differential quadrant,
# 2 LSBs position inside the quadrant (rotated with the quadrant).
Q1_PTS = np.array([1 + 1j, 3 + 1j, 1 + 3j, 3 + 3j])     # labels 00,01,10,11
GRAY_Q = np.array([0, 1, 3, 2])                          # bits b0b1 -> quadrant step
INV_GRAY_Q = np.argsort(GRAY_Q)
CONST = np.zeros(16, complex)       # index = 4*q + intra
for q in range(4):
    for i in range(4):
        CONST[4 * q + i] = Q1_PTS[i] * (1j ** q)
CONST_N = CONST / np.sqrt(10.0)


def encode(bits):
    """bits (2, 4*N) -> symbol indices (2, N) with differential quadrant."""
    npol, nb = bits.shape
    n = nb // 4
    b = bits.reshape(npol, n, 4)
    step = GRAY_Q[2 * b[..., 0] + b[..., 1]]
    q = np.cumsum(step, axis=1) % 4
    intra = 2 * b[..., 2] + b[..., 3]
    return 4 * q + intra


def slicer_idx(y):
    """Nearest 16QAM point (normalised constellation) -> index."""
    d = np.abs(y[..., None] - CONST_N[None, ...] if y.ndim == 1 else y[..., None] - CONST_N)
    return np.argmin(d, axis=-1)


def decode(idx):
    """symbol indices (..., N) -> bits (..., 4*(N-1)) using diff. quadrant."""
    q = idx // 4
    intra = idx % 4
    step = (q[..., 1:] - q[..., :-1]) % 4
    g = INV_GRAY_Q[step]
    out = np.stack([g >> 1, g & 1, intra[..., 1:] >> 1, intra[..., 1:] & 1], -1)
    return out.reshape(*idx.shape[:-1], -1)


# ---------------------------------------------------------------- helpers
def rrc_spectrum(f, Rs, beta):
    T = 1 / Rs
    af = np.abs(f)
    H = np.zeros_like(f)
    f1 = (1 - beta) / (2 * T)
    f2 = (1 + beta) / (2 * T)
    H[af <= f1] = 1.0
    m = (af > f1) & (af <= f2)
    H[m] = np.sqrt(0.5 * (1 + np.cos(np.pi * T / beta * (af[m] - f1))))
    return H


def gauss_resp(f, bw):
    """Gaussian amplitude response with 3-dB bandwidth bw."""
    return np.exp(-np.log(2) / 2 * (f / bw) ** 2)


def quantize(x, bits, enob, full_scale, rng):
    """Mid-rise quantizer with extra noise so the effective resolution = enob.
    Returns integer codes and the de-quantised value."""
    lsb = 2 * full_scale / 2 ** bits
    xr = np.clip(x, -full_scale, full_scale - lsb)
    # extra noise to reach ENOB: sigma_tot^2 = lsb_enob^2/12
    lsb_e = 2 * full_scale / 2 ** enob
    s_extra = np.sqrt(max(lsb_e ** 2 / 12 - lsb ** 2 / 12, 0))
    xr = xr + s_extra * rng.standard_normal(x.shape)
    code = np.clip(np.floor(xr / lsb), -2 ** (bits - 1), 2 ** (bits - 1) - 1)
    return code.astype(np.int32), (code + 0.5) * lsb


def phase_noise(n, linewidth, dt, rng):
    return np.cumsum(np.sqrt(2 * np.pi * linewidth * dt) * rng.standard_normal(n))


def osnr_noise_psd(p_sig, osnr_db, bref=12.5e9):
    """ASE PSD per polarisation [W/Hz] for a given OSNR (0.1 nm, both pols)."""
    return p_sig / (10 ** (osnr_db / 10) * bref) / 2


# ---------------------------------------------------------------- transmitter
def transmitter(rng, nsym, prm=P, pre_emph=True):
    bits = rng.integers(0, 2, (2, 4 * nsym))
    idx = encode(bits)
    sym = CONST_N[idx]
    n2 = nsym * 2  # DAC runs at 2 sps
    f2 = fftfreq(n2, 1 / (2 * prm.Rs))
    # RRC shaping in frequency domain at 2 sps
    S = np.zeros((2, n2), complex)
    up = np.zeros((2, n2), complex)
    up[:, ::2] = sym
    S = fft(up, axis=1) * rrc_spectrum(f2, prm.Rs, prm.beta) * 2
    # pre-emphasis: inverse of TX analog response, gain-limited
    if pre_emph:
        Htx = gauss_resp(f2, prm.tx_bw)
        g = np.minimum(1 / Htx, 10 ** (prm.tx_preemph_max_db / 20))
        S = S * g
    s = ifft(S, axis=1)
    # normalise and MZM arcsin pre-distortion (per I and Q rail)
    pk = np.percentile(np.abs(np.r_[s.real.ravel(), s.imag.ravel()]), 99.9)
    s = s / pk                                  # ~[-1,1]
    m = np.sin(np.pi / 2 * prm.mzm_swing)       # optical field at peak drive
    pd = lambda u: (2 / np.pi) * np.arcsin(np.clip(u * m, -0.999, 0.999))
    v = pd(s.real) + 1j * pd(s.imag)            # drive voltage / Vpi
    # DAC quantisation (full scale = mzm_swing Vpi-normalised)
    fs_ = prm.mzm_swing
    _, vi = quantize(v.real * prm.mzm_swing, prm.dac_bits, prm.dac_enob, fs_, rng)
    _, vq = quantize(v.imag * prm.mzm_swing, prm.dac_bits, prm.dac_enob, fs_, rng)
    v = vi + 1j * vq
    # up-sample to simulation rate (ideal interpolation) and analog response
    n4 = nsym * prm.sps
    V = fft(v, axis=1)
    V4 = np.zeros((2, n4), complex)
    h = n2 // 2
    V4[:, :h] = V[:, :h]
    V4[:, -h:] = V[:, -h:]
    f4 = fftfreq(n4, 1 / (prm.sps * prm.Rs))
    V4 *= gauss_resp(f4, prm.tx_bw) * (n4 / n2)
    v4 = ifft(V4, axis=1)
    # IQ MZM: E = sin(pi/2 * V/Vpi) per rail (biased at null)
    e = np.sin(np.pi / 2 * v4.real) + 1j * np.sin(np.pi / 2 * v4.imag)
    # laser phase noise, power scaling (dual pol, total power p_tx)
    dt = 1 / (prm.sps * prm.Rs)
    e = e * np.exp(1j * phase_noise(n4, prm.linewidth_tx, dt, rng))
    p_tx = 1e-3 * 10 ** (prm.p_tx_dbm / 10)
    e = e * np.sqrt(p_tx / np.mean(np.sum(np.abs(e) ** 2, 0)))
    return dict(bits=bits, idx=idx, sym=sym, field=e)


# ---------------------------------------------------------------- channel
def set_power(e, p_dbm):
    p = 1e-3 * 10 ** (p_dbm / 10)
    return e * np.sqrt(p / np.mean(np.sum(np.abs(e) ** 2, 0)))


def add_ase(e, psd_per_pol, fs, rng):
    s = np.sqrt(psd_per_pol * fs / 2)
    return e + s * (rng.standard_normal(e.shape) + 1j * rng.standard_normal(e.shape))


def random_unitary(rng):
    a = rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2))
    q, r = np.linalg.qr(a)
    return q * (np.diag(r) / np.abs(np.diag(r)))


def fiber(e, L, prm, rng, dz=1e3, nl=True, n_pmd=12):
    """Manakov SSFM with linear loss/CD and PMD (waveplate model)."""
    n = e.shape[1]
    fs = prm.sps * prm.Rs
    w = 2 * np.pi * fftfreq(n, 1 / fs)
    beta2 = -prm.D * prm.lam ** 2 / (2 * np.pi * C0)
    alpha = prm.alpha_db_km / 1e3 * np.log(10) / 10
    nsteps = int(np.ceil(L / dz))
    dz = L / nsteps
    lin = np.exp((-alpha / 2 + 1j * beta2 / 2 * w ** 2) * dz / 2)  # half step
    tau_sec = prm.pmd * np.sqrt(L) / np.sqrt(n_pmd) * np.sqrt(3 * np.pi / 8)
    pmd_at = set(np.linspace(0, nsteps - 1, n_pmd).astype(int))
    E = fft(e, axis=1)
    for k in range(nsteps):
        E = E * lin
        if nl:
            t = ifft(E, axis=1)
            pw = np.sum(np.abs(t) ** 2, 0)
            t = t * np.exp(1j * (8 / 9) * prm.gamma * pw * dz)
            E = fft(t, axis=1)
        E = E * lin
        if k in pmd_at:
            U = random_unitary(rng)
            E = U @ E
            E[0] *= np.exp(1j * w * tau_sec / 2)
            E[1] *= np.exp(-1j * w * tau_sec / 2)
            E = U.conj().T @ E
    return ifft(E, axis=1), beta2


def link(e, prm, rng, nl=True):
    """Booster + n_spans x (fiber + EDFA). Returns field and accumulated ASE
    PSD per pol at the output (referred to the output power level)."""
    fs = prm.sps * prm.Rs
    nu = C0 / prm.lam
    nsp = 10 ** (prm.nf_db / 10) / 2
    p_l = 1e-3 * 10 ** (prm.p_launch_dbm / 10)
    # booster: from p_tx to launch power
    G = p_l / (1e-3 * 10 ** (prm.p_tx_dbm / 10))
    psd = nsp * H_PLANCK * nu * (G - 1)
    e = set_power(e, prm.p_launch_dbm)
    e = add_ase(e, psd, fs, rng)
    psd_acc = psd
    for s in range(prm.n_spans):
        e, b2 = fiber(e, prm.span_km * 1e3, prm, rng, nl=nl)
        G = 10 ** (prm.alpha_db_km * prm.span_km / 10)
        e = e * np.sqrt(G)
        psd_s = nsp * H_PLANCK * nu * (G - 1)
        e = add_ase(e, psd_s, fs, rng)
        psd_acc = psd_acc + psd_s
    osnr = p_l / (2 * psd_acc * 12.5e9)
    return e, psd_acc, 10 * np.log10(osnr)


# ---------------------------------------------------------------- receiver FE
def hybrid_matrix(prm):
    """4 outputs per pol: (S + j^k LO * a_k e^{j eps_k}) / 2"""
    eps = np.deg2rad(prm.hyb_phase_err_deg) * np.array([0, 1, 0, 1])
    imb = 10 ** (prm.hyb_imbalance_db / 20 * np.array([0, 1, 0, -1]) / 2)
    return np.array([1, 1j, -1, -1j]) * np.exp(1j * eps), imb


def receiver_fe(e, prm, rng, p_rx_dbm=None, sample_phase=0.3):
    """Coherent receiver front-end -> ADC codes (2 pol, I/Q) at 2 sps."""
    p_rx_dbm = prm.p_rx_dbm if p_rx_dbm is None else p_rx_dbm
    n = e.shape[1]
    fs = prm.sps * prm.Rs
    dt = 1 / fs
    e = set_power(e, p_rx_dbm)
    t = np.arange(n) * dt
    plo = 1e-3 * 10 ** (prm.p_lo_dbm / 10)
    lo = np.sqrt(plo / 2) * np.exp(1j * (2 * np.pi * prm.f_offset * t +
                                       phase_noise(n, prm.linewidth_lo, dt, rng)))
    ph, imb = hybrid_matrix(prm)
    B = fs / 2
    out = np.zeros((2, 2, n))
    for p in range(2):
        ports = [(e[p] + ph[k] * lo * imb[k]) / 2 for k in range(4)]
        pw = [prm.resp * np.abs(x) ** 2 for x in ports]
        # shot noise each PD, thermal noise each balanced pair (TIA input)
        pw = [i + np.sqrt(2 * Q_E * np.mean(i) * B) * rng.standard_normal(n) for i in pw]
        iI = pw[0] - pw[2] + prm.tia_in_noise * np.sqrt(B) * rng.standard_normal(n)
        iQ = pw[1] - pw[3] + prm.tia_in_noise * np.sqrt(B) * rng.standard_normal(n)
        out[p, 0], out[p, 1] = iI, iQ
    # AC-coupled TIA (DC block removes LO-imbalance offset)
    out = out - out.mean(-1, keepdims=True)
    # TIA/ADC analog bandwidth
    f = fftfreq(n, dt)
    out = np.real(ifft(fft(out, axis=-1) * gauss_resp(f, prm.rx_bw), axis=-1))
    # sample at 2 sps with fractional timing phase (ADC clock phase)
    dec = prm.sps // prm.sps_rx
    shift = sample_phase * dec
    out = np.real(ifft(fft(out, axis=-1) * np.exp(2j * np.pi * f * shift * dt), axis=-1))
    out = out[..., ::dec]
    # AGC to ADC full scale (clip at ~3.2 sigma) + quantisation
    codes = np.zeros(out.shape, np.int32)
    sig = np.std(out)
    fsc = 3.2 * sig
    for p in range(2):
        for q in range(2):
            codes[p, q], _ = quantize(out[p, q], prm.adc_bits, prm.adc_enob, fsc, rng)
    return codes


def snr_theory_osnr(osnr_db, prm=P):
    return osnr_db + 10 * np.log10(12.5e9 / prm.Rs)
