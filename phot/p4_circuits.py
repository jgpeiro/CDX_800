"""
Photonic circuit simulations with SAX (S-parameter circuit solver, JAX):
  A. IQ modulator (nested MZMs, TFLN phase shifters, MMIs) : drive -> field
  B. coherent receiver front end: MEEP-derived 4x4 MMI hybrid + balanced PDs
  C. Vernier dual-ring tunable laser filter (C-band tuning)
"""
import json, numpy as np, sax, jax.numpy as jnp

TFLN = json.load(open('../data/tfln.json'))
VPI = TFLN['nominal']['Vpi']                 # push-pull Vpi of the 10 mm TW-MZM


# ------------------------------------------------------------------ models
def mmi1x2(il_db=0.15, imb_db=0.0):
    t = 10 ** (-il_db / 20) / np.sqrt(2)
    a = 10 ** (imb_db / 40)
    return sax.reciprocal({("o1", "o2"): t * a, ("o1", "o3"): t / a})


def phase(phi=0.0, loss_db=0.0):
    return sax.reciprocal({("o1", "o2"): 10 ** (-loss_db / 20) * jnp.exp(1j * phi)})


def mzm_netlist():
    return {
        "instances": {"s": "mmi", "a": "ps", "b": "ps", "c": "mmi"},
        "connections": {"s,o2": "a,o1", "s,o3": "b,o1", "a,o2": "c,o2", "b,o2": "c,o3"},
        "ports": {"in": "s,o1", "out": "c,o1"},
    }


def iq_netlist():
    return {
        "instances": {"s": "mmi", "mi": "mzm", "mq": "mzm", "hq": "ps", "c": "mmi"},
        "connections": {"s,o2": "mi,in", "s,o3": "mq,in", "mi,out": "c,o2", "mq,out": "hq,o1", "hq,o2": "c,o3"},
        "ports": {"in": "s,o1", "out": "c,o1"},
    }


def iq_field(VI, VQ, theta_q=np.pi / 2, il_ps_db=0.5):
    """VI, VQ: drive voltages (push-pull, differential). Bias at null."""
    mzm, _ = sax.circuit(netlist=mzm_netlist(), models={"mmi": mmi1x2, "ps": phase})
    iq, _ = sax.circuit(netlist=iq_netlist(), models={"mmi": mmi1x2, "ps": phase, "mzm": mzm})
    phI = np.pi / 2 * VI / VPI
    phQ = np.pi / 2 * VQ / VPI
    S = iq(s={}, mi={"a": {"phi": phI + np.pi / 2, "loss_db": il_ps_db}, "b": {"phi": -phI - np.pi / 2, "loss_db": il_ps_db}},
           mq={"a": {"phi": phQ + np.pi / 2, "loss_db": il_ps_db}, "b": {"phi": -phQ - np.pi / 2, "loss_db": il_ps_db}},
           hq={"phi": theta_q})
    return np.asarray(S["in", "out"])


def part_A():
    v = np.linspace(-1.0, 1.0, 81) * VPI
    VI, VQ = np.meshgrid(v, v)
    E = iq_field(VI, VQ)
    # 16QAM drive levels with arcsin pre-distortion at 0.75 Vpi peak swing
    m = np.sin(np.pi / 2 * 0.75)
    lv = np.array([-3, -1, 1, 3]) / 3
    vlev = (2 / np.pi) * np.arcsin(lv * m) * VPI
    vlin = lv * 0.75 * VPI
    LI, LQ = np.meshgrid(vlev, vlev)
    Ep = iq_field(LI, LQ)
    LIl, LQl = np.meshgrid(vlin, vlin)
    El = iq_field(LIl, LQl)
    # transfer of one rail + insertion loss at peak
    rail = iq_field(v, np.zeros_like(v))
    # quadrature error sensitivity: theta_q error 5 deg
    Eq = iq_field(LI, LQ, theta_q=np.pi / 2 + np.deg2rad(5))
    il_peak = -20 * np.log10(np.max(np.abs(E)))
    out = dict(VPI=VPI, v=v.tolist(), rail_re=np.real(rail).tolist(), rail_im=np.imag(rail).tolist(),
               pd_pts=[np.real(Ep).ravel().tolist(), np.imag(Ep).ravel().tolist()],
               lin_pts=[np.real(El).ravel().tolist(), np.imag(El).ravel().tolist()],
               qerr_pts=[np.real(Eq).ravel().tolist(), np.imag(Eq).ravel().tolist()],
               il_peak_db=float(il_peak), vlev=vlev.tolist(), vlin=vlin.tolist(),
               mod_loss_db=float(-20 * np.log10(np.max(np.abs(Ep)))))
    json.dump(out, open('../data/iq_mod.json', 'w'))
    print('A: Vpi', VPI, 'IL at full field', il_peak, 'loss at 16QAM corner', out['mod_loss_db'])


# ------------------------------------------------------------------ B. coherent receiver
def part_B(L):
    d0 = np.load(f'../data/meep_hyb_p0_L{L:.1f}.npz')
    d1 = np.load(f'../data/meep_hyb_p1_L{L:.1f}.npz')
    lam = d0['lam']
    S0, S1 = d0['S'], d1['S']        # (4 outputs, nfreq) for input at port 0 (signal) / port 1 (LO)
    # SAX model of the hybrid from FDTD data at each wavelength + balanced detection
    res = []
    for i, l in enumerate(lam):
        def hyb():
            d = {}
            for k in range(4):
                d[("s", f"o{k}")] = S0[k, i]
                d[("lo", f"o{k}")] = S1[k, i]
            return sax.reciprocal(d)
        th = np.linspace(0, 2 * np.pi, 361)
        es = np.exp(1j * th)
        P = np.array([np.abs(S0[k, i] * es + S1[k, i]) ** 2 for k in range(4)])
        res.append(P)
    res = np.array(res)                       # (nfreq, 4, 361)
    # find balanced pairs: outputs whose interference terms are in anti-phase
    mid = len(lam) // 2
    ph = np.array([np.angle(S0[k, mid] * np.conj(S1[k, mid])) for k in range(4)])
    order = np.argsort(ph)
    # pair k with the output closest to +180 deg away
    pairs = []
    used = set()
    for k in range(4):
        if k in used: continue
        j = min([j for j in range(4) if j != k and j not in used],
                key=lambda j: abs(np.angle(np.exp(1j * (ph[j] - ph[k] - np.pi)))))
        pairs.append((k, j)); used |= {k, j}
    perr, cmrr, imb = [], [], []
    for i in range(len(lam)):
        a = [S0[k, i] * np.conj(S1[k, i]) for k in range(4)]
        I = a[pairs[0][0]] - a[pairs[0][1]]
        Qv = a[pairs[1][0]] - a[pairs[1][1]]
        perr.append(np.degrees(np.angle(Qv / I)))
        # CMRR of each pair (signal-only power imbalance)
        c = [20 * np.log10(abs(abs(S0[p][i]) ** 2 - abs(S0[q][i]) ** 2) / (abs(S0[p][i]) ** 2 + abs(S0[q][i]) ** 2) + 1e-12)
             for p, q in pairs]
        cmrr.append(c)
        imb.append(20 * np.log10(abs(Qv) / abs(I)))
    perr = np.array(perr)
    phase_err = np.abs(np.abs(perr) - 90)
    out = dict(lam=lam.tolist(), pairs=pairs, phase_IQ_deg=perr.tolist(), phase_err_deg=phase_err.tolist(),
               cmrr_db=np.array(cmrr).tolist(), iq_imb_db=np.array(imb).tolist(),
               T_sig=(np.abs(S0) ** 2).tolist(), T_lo=(np.abs(S1) ** 2).tolist(),
               lissajous=[(res[mid, pairs[0][0]] - res[mid, pairs[0][1]]).tolist(),
                          (res[mid, pairs[1][0]] - res[mid, pairs[1][1]]).tolist()],
               worst_phase_err_C=float(np.max(phase_err[(lam > 1.528) & (lam < 1.567)])),
               worst_imb_C=float(np.max(np.abs(np.array(imb)[(lam > 1.528) & (lam < 1.567)]))),
               worst_cmrr_C=float(np.max(np.array(cmrr)[(lam > 1.528) & (lam < 1.567)])),
               excess_loss_db_1550=float(-10 * np.log10(np.sum(np.abs(S0[:, mid]) ** 2))))
    json.dump(out, open('../data/rx_hybrid.json', 'w'))
    print('B: pairs', pairs, 'worst phase err', out['worst_phase_err_C'], 'imb', out['worst_imb_C'],
          'CMRR', out['worst_cmrr_C'], 'EL', out['excess_loss_db_1550'])


# ------------------------------------------------------------------ C. Vernier laser filter
def ring_drop(lam, R, ng=4.2, neff=2.44, kappa2=0.05, loss_db_cm=1.0, dn=0.0):
    L = 2 * np.pi * R
    a = 10 ** (-loss_db_cm * L * 1e-4 / 20)
    t = np.sqrt(1 - kappa2)
    # first-order dispersion: neff(lam) = neff0 - (ng-neff0)(lam-1.55)/1.55
    ne = neff - (ng - neff) * (lam - 1.55) / 1.55 + dn
    ph = 2 * np.pi * ne * L * 1e-6 / (lam * 1e-6)
    return kappa2 * np.sqrt(a) / (1 - t * t * a * np.exp(1j * ph)) * np.exp(1j * ph / 2)


def part_C():
    lam = np.linspace(1.525, 1.570, 45001)
    R1, R2 = 25.0, 26.5
    # cascade with SAX: two add-drop rings in series (drop -> drop)
    def ring_model(R, dn):
        def m(wl=1.55):
            return sax.reciprocal({("in", "drop"): ring_drop(wl, R, dn=dn)})
        return m
    tunes = np.linspace(0, 1.0e-2, 6)     # differential index change on ring 2 (heater)
    curves = []
    peaks = []
    for dn in tunes:
        net = {"instances": {"r1": "r1", "r2": "r2"}, "connections": {"r1,drop": "r2,in"},
               "ports": {"in": "r1,in", "out": "r2,drop"}}
        circ, _ = sax.circuit(netlist=net, models={"r1": ring_model(R1, 0.0), "r2": ring_model(R2, dn)})
        T = np.abs(np.asarray(circ(wl=lam)["in", "out"])) ** 2
        curves.append(T[::15].tolist())
        pk = lam[np.argmax(T)]
        # side-mode: next-highest Vernier peak outside +-1 nm
        m = np.abs(lam - pk) > 1.0e-3
        peaks.append(dict(dn=float(dn), lam_peak=float(pk), smsr_filter_db=float(10 * np.log10(T.max() / T[m].max()))))
    # continuous tuning map: peak wavelength vs dn (fine)
    dns = np.linspace(0, 1.2e-2, 61)
    pk = []
    for dn in dns:
        T = np.abs(ring_drop(lam, R1) * ring_drop(lam, R2, dn=dn)) ** 2
        pk.append(float(lam[np.argmax(T)]))
    fsr1 = 3e8 / (4.2 * 2 * np.pi * R1 * 1e-6) / 1e9
    fsr2 = 3e8 / (4.2 * 2 * np.pi * R2 * 1e-6) / 1e9
    out = dict(lam=lam[::15].tolist(), curves=curves, peaks=peaks, tune_dn=dns.tolist(), tune_peak=pk,
               R1=R1, R2=R2, FSR1_GHz=fsr1, FSR2_GHz=fsr2, FSR_vernier_THz=fsr1 * fsr2 / abs(fsr1 - fsr2) / 1e3)
    json.dump(out, open('../data/vernier.json', 'w'))
    print('C: FSR1', fsr1, 'FSR2', fsr2, 'Vernier THz', out['FSR_vernier_THz'], peaks)


if __name__ == '__main__':
    import sys
    if 'A' in sys.argv[1]: part_A()
    if 'B' in sys.argv[1]: part_B(float(sys.argv[2]))
    if 'C' in sys.argv[1]: part_C()
