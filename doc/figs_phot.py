"""Photonics figures (matplotlib -> SVG -> PDF)."""
import json, subprocess, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from plotstyle import save, C

D = '../data/'


def fig_waveguide():
    wg = json.load(open(D + 'phot_wg.json'))
    m = np.load(D + 'strip_mode.npz')
    fig, ax = plt.subplots(1, 2, figsize=(8.6, 3.0))
    I = m['I'] / m['I'].max()
    ax[0].imshow(I, extent=[m['x'][0], m['x'][-1], m['y'][0], m['y'][-1]], origin='lower', cmap='magma', aspect='equal')
    ax[0].add_patch(plt.Rectangle((-0.25, 0), 0.5, 0.22, fill=False, ec='w', lw=0.8))
    ax[0].set_xlabel('x (um)'); ax[0].set_ylabel('y (um)')
    ax[0].set_title('TE0 intensity, 500 x 220 nm Si strip', fontsize=9)
    ax[1].plot(wg['lam'], wg['neff'], color=C[0], label='n_eff')
    ax2 = ax[1].twinx()
    ax2.plot(wg['lam'], wg['ng'], color=C[1], label='n_g')
    ax[1].set_xlabel('wavelength (um)'); ax[1].set_ylabel('effective index', color=C[0]); ax2.set_ylabel('group index', color=C[1])
    ax[1].set_title('dispersion (FEM, femwell)', fontsize=9)
    save(fig, 'ph_strip')


def fig_si_ps():
    ps = json.load(open(D + 'phot_ps.json'))
    mz = json.load(open(D + 'mzm_s21.json'))
    fig, ax = plt.subplots(1, 3, figsize=(10, 2.9))
    ax[0].plot(ps['V'], np.array(ps['dneff']) * 1e4, 'o-', color=C[0])
    ax[0].set_xlabel('reverse bias (V)'); ax[0].set_ylabel('dn_eff (x1e-4)')
    a2 = ax[0].twinx(); a2.plot(ps['V'], ps['loss_db_cm'], 's--', color=C[1], ms=3); a2.set_ylabel('loss (dB/cm)', color=C[1])
    ax[0].set_title('Si PN depletion phase shifter', fontsize=9)
    ax[1].plot(ps['V'], ps['VpiL_Vcm'], 'o-', color=C[0]); ax[1].set_xlabel('reverse bias (V)'); ax[1].set_ylabel('VpiL (V cm)')
    a3 = ax[1].twinx(); a3.plot(ps['V'], ps['Cj_pF_mm'], 's--', color=C[2], ms=3); a3.set_ylabel('C_j (pF/mm)', color=C[2])
    ax[1].set_title('efficiency and capacitance', fontsize=9)
    L = [r['L_mm'] for r in mz['sweep']]
    ax[2].plot(L, [r['f3db'] for r in mz['sweep']], 'o-', color=C[0], label='EO f3dB')
    a4 = ax[2].twinx(); a4.plot(L, [r['Vpi'] for r in mz['sweep']], 's--', color=C[1], label='Vpi'); a4.set_ylabel('Vpi (V)', color=C[1])
    ax[2].set_xlabel('electrode length (mm)'); ax[2].set_ylabel('EO 3-dB bandwidth (GHz)')
    ax[2].set_title('Si TW-MZM trade-off (rejected)', fontsize=9)
    save(fig, 'ph_si_ps')


def fig_tfln():
    t = json.load(open(D + 'tfln.json'))
    f = np.load(D + 'tfln_fields.npz')
    fig, ax = plt.subplots(1, 3, figsize=(10.4, 3.0), gridspec_kw=dict(width_ratios=[1.25, 1.25, 1]))
    I = f['I'] / f['I'].max()
    ax[0].imshow(I, extent=[f['xs'][0], f['xs'][-1], f['ys'][0], f['ys'][-1]], origin='lower', cmap='magma', aspect='auto')
    ax[0].set_title('TFLN rib TE0 (n_eff %.3f, n_g %.2f)' % (t['mode']['neff'], t['mode']['ng']), fontsize=9)
    ax[0].set_xlabel('x (um)'); ax[0].set_ylabel('y (um)')
    X, Y, phi = f['X'], f['Y'], f['phi']
    sel = (np.abs(X) < 9)
    ys = (Y > -3) & (Y < 3)
    cs = ax[1].contourf(X[sel], Y[ys], phi[np.ix_(ys, sel)], 30, cmap='RdBu_r')
    ax[1].set_title('electrode potential (1 V push-pull arm)', fontsize=9)
    ax[1].set_xlabel('x (um)'); ax[1].set_ylabel('y (um)')
    fig.colorbar(cs, ax=ax[1], fraction=0.04)
    ff = np.array(t['nominal']['f']) / 1e9
    ax[2].plot(ff, t['nominal']['s21'], color=C[0], label='n_RF=2.28 (matched)')
    ax[2].plot(np.array(t['mismatch_case']['f']) / 1e9, t['mismatch_case']['s21'], '--', color=C[1], label='n_RF=2.21')
    ax[2].axhline(-3, color='0.5', lw=0.6, ls=':')
    ax[2].set_ylim(-8, 1); ax[2].set_xlabel('frequency (GHz)'); ax[2].set_ylabel('EO S21 (dB)')
    ax[2].set_title('10 mm TW-MZM, Vpi = %.2f V' % t['nominal']['Vpi'], fontsize=9)
    ax[2].legend(fontsize=7)
    save(fig, 'ph_tfln')


def fig_mmi():
    e = np.load(D + 'eme_hybrid_field.npz')
    m = np.load(D + 'meep_hyb_p0_L120.2.npz')
    fig, ax = plt.subplots(2, 1, figsize=(9.5, 4.0))
    ax[0].imshow(e['F'] ** 2, extent=[e['z'][0], e['z'][-1], e['y'][0], e['y'][-1]], origin='lower', aspect='auto', cmap='inferno')
    ax[0].set_title('EME: |E|^2 inside the 8 x 120.25 um 4x4 MMI, input port 1, 1550 nm', fontsize=9)
    ax[0].set_ylabel('y (um)')
    Ez = m['Ez']
    eps = m['eps']
    ax[1].imshow((Ez.T / Ez.max()) ** 2, origin='lower', aspect='auto', cmap='inferno',
                 extent=[-Ez.shape[0] / 48, Ez.shape[0] / 48, -Ez.shape[1] / 48, Ez.shape[1] / 48])
    ax[1].contour(np.linspace(-Ez.shape[0] / 48, Ez.shape[0] / 48, eps.shape[0]),
                  np.linspace(-Ez.shape[1] / 48, Ez.shape[1] / 48, eps.shape[1]), eps.T, [4.5], colors='w', linewidths=0.3)
    ax[1].set_title('2-D FDTD (MEEP, 24 px/um): |Ez|^2 incl. fan-out access guides', fontsize=9)
    ax[1].set_xlabel('x (um)'); ax[1].set_ylabel('y (um)')
    save(fig, 'ph_mmi_field')
    # spectra
    r = json.load(open(D + 'rx_hybrid.json'))
    em = np.load(D + 'eme_hybrid.npz')
    lam = np.array(r['lam'])
    fig, ax = plt.subplots(1, 3, figsize=(10.4, 2.9))
    T = np.array(r['T_sig'])
    for k in range(4):
        ax[0].plot(lam * 1e3, 10 * np.log10(T[k]), color=C[k], label='out %d' % (k + 1))
        ax[0].plot(em['lam'] * 1e3, 10 * np.log10(np.abs(em['S'][:, k, 0]) ** 2), ':', color=C[k], lw=0.8)
    ax[0].set_xlabel('wavelength (nm)'); ax[0].set_ylabel('transmission (dB)'); ax[0].legend(fontsize=6.5, ncol=2)
    ax[0].set_title('signal-port transmission (FDTD solid, EME dotted)', fontsize=8.5)
    ax[1].plot(lam * 1e3, r['phase_err_deg'], color=C[0]); ax[1].axvspan(1528, 1567, color='0.9', zorder=0)
    ax[1].set_xlabel('wavelength (nm)'); ax[1].set_ylabel('|90 deg - phase(Q/I)| (deg)'); ax[1].set_title('hybrid phase error', fontsize=9)
    cm = np.array(r['cmrr_db'])
    ax[2].plot(lam * 1e3, cm[:, 0], color=C[0], label='pair I'); ax[2].plot(lam * 1e3, cm[:, 1], color=C[1], label='pair Q')
    ax[2].axvspan(1528, 1567, color='0.9', zorder=0)
    ax[2].set_xlabel('wavelength (nm)'); ax[2].set_ylabel('CMRR (dB)'); ax[2].legend(fontsize=7); ax[2].set_title('common-mode rejection', fontsize=9)
    save(fig, 'ph_mmi_spec')


def fig_circuits():
    iq = json.load(open(D + 'iq_mod.json'))
    r = json.load(open(D + 'rx_hybrid.json'))
    v = json.load(open(D + 'vernier.json'))
    fig, ax = plt.subplots(1, 4, figsize=(11.5, 2.9))
    vv = np.array(iq['v']) / iq['VPI']
    ax[0].plot(vv, iq['rail_re'], color=C[0]); ax[0].set_xlabel('V_I / Vpi'); ax[0].set_ylabel('E_out (I rail)')
    for x in np.array(iq['vlev']) / iq['VPI']:
        ax[0].axvline(x, color=C[1], lw=0.6, ls='--')
    ax[0].set_title('IQ-MZM field transfer', fontsize=9)
    ax[1].plot(iq['lin_pts'][0], iq['lin_pts'][1], 'o', mfc='none', color=C[2], ms=5, label='linear drive')
    ax[1].plot(iq['pd_pts'][0], iq['pd_pts'][1], '.', color=C[0], ms=7, label='arcsin pre-dist.')
    ax[1].plot(iq['qerr_pts'][0], iq['qerr_pts'][1], 'x', color=C[1], ms=4, label='5 deg quad. error')
    ax[1].set_aspect('equal'); ax[1].legend(fontsize=6); ax[1].set_title('16QAM points (SAX)', fontsize=9)
    li = np.array(r['lissajous'])
    ax[2].plot(li[0] / np.abs(li).max(), li[1] / np.abs(li).max(), color=C[0])
    ax[2].set_aspect('equal'); ax[2].set_xlabel('I (balanced)'); ax[2].set_ylabel('Q (balanced)')
    ax[2].set_title('coherent RX Lissajous, 1550 nm', fontsize=9)
    lam = np.array(v['lam']) * 1e3
    for i, (cv, pk) in enumerate(zip(v['curves'][::2], v['peaks'][::2])):
        ax[3].plot(lam, 10 * np.log10(np.array(cv) + 1e-9), color=C[i], lw=0.8, label='dn=%.0e' % pk['dn'])
    ax[3].set_ylim(-40, 1); ax[3].set_xlabel('wavelength (nm)'); ax[3].set_ylabel('Vernier filter (dB)')
    ax[3].set_title('dual-ring Vernier (R=25 / 26.5 um)', fontsize=9); ax[3].legend(fontsize=6)
    save(fig, 'ph_circuits')


if __name__ == '__main__':
    fig_waveguide(); fig_si_ps(); fig_tfln(); fig_mmi(); fig_circuits()
    print('ok')
