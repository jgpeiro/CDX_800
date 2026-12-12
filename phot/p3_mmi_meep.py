"""
2-D FDTD (MEEP, effective-index method) of the MMI devices:
  - 4x4 MMI 90-degree optical hybrid (general interference, L = 3 L_pi / 4)
  - 1x2 MMI splitter (restricted/symmetric interference, L = 3 L_pi / 16 ... sweep)
Broadband Gaussian pulse 1.50-1.60 um; eigenmode-coefficient monitors on every port.
Writes complex transmission S_kj(lambda) to ../data/*.npz.
Usage: python p3_mmi_meep.py hybrid <input_port> <L_um>   |  python p3_mmi_meep.py split <L_um>
"""
import sys, numpy as np, meep as mp

N_CORE = 2.85      # effective index of 220 nm Si slab, TE, 1550 nm (slab EIM)
N_CLAD = 1.444
W_WG = 1.6         # access waveguide width at the MMI (tapered)
RES = 24         # pixels / um
DPML = 1.0
FCEN = 1 / 1.55
DF = 1 / 1.50 - 1 / 1.60
NFREQ = 41


def _access(x_facet, y_facet, direction, fan=2.0, Lf=15.0, Lout=40.0):
    """Access waveguide leaving the MMI facet and fanning out (pitch x fan)."""
    w = W_WG
    y1 = y_facet * fan
    x0 = x_facet
    x1 = x_facet + direction * Lf
    x2 = x_facet + direction * (Lf + Lout)
    pts = [(x0, y_facet - w / 2), (x1, y1 - w / 2), (x2, y1 - w / 2), (x2, y1 + w / 2), (x1, y1 + w / 2), (x0, y_facet + w / 2)]
    if direction < 0:
        pts = pts[::-1]          # keep counter-clockwise vertex order
    return mp.Prism([mp.Vector3(*p) for p in pts], height=mp.inf, material=mp.Medium(index=N_CORE)), y1


def geometry_mmi(nin, nout, W, L, pin, pout, lio=24.0, fan=2.0):
    """MMI body + fanned-out access guides. Returns geometry, cell, and the
    monitor y-positions (after fan-out) for inputs and outputs."""
    sx = L + 2 * lio + 2 * DPML
    ymax = max(abs(np.array(list(pin) + list(pout)))) * fan + 3.0
    sy = 2 * ymax + 2 * DPML
    geo = [mp.Block(mp.Vector3(L, W, mp.inf), center=mp.Vector3(0, 0), material=mp.Medium(index=N_CORE))]
    yi, yo = [], []
    for y in pin:
        g, y1 = _access(-L / 2, y, -1, fan); geo.append(g); yi.append(y1)
    for y in pout:
        g, y1 = _access(L / 2, y, +1, fan); geo.append(g); yo.append(y1)
    return geo, mp.Vector3(sx, sy), lio, yi, yo


def run(nin, nout, W, L, pin, pout, src_port, tag, save_field=False):
    geo, cell, lio, yi, yo = geometry_mmi(nin, nout, W, L, pin, pout)
    xin = -L / 2 - lio + 3.0
    xout = L / 2 + lio - 3.0
    pin, pout = yi, yo
    mw = 2.6 * W_WG if len(pin) == 1 and len(pout) <= 2 else 2.2 * W_WG
    src = [mp.EigenModeSource(mp.GaussianSource(FCEN, fwidth=DF * 1.4),
                              center=mp.Vector3(xin - 0.5, pin[src_port]),
                              size=mp.Vector3(0, mw), eig_band=1, eig_parity=mp.ODD_Z,
                              eig_kpoint=mp.Vector3(1, 0))]
    sim = mp.Simulation(cell_size=cell, geometry=geo, sources=src, resolution=RES,
                        boundary_layers=[mp.PML(DPML)], default_material=mp.Medium(index=N_CLAD))
    mons_in = [sim.add_mode_monitor(FCEN, DF, NFREQ, mp.ModeRegion(center=mp.Vector3(xin, y),
               size=mp.Vector3(0, mw))) for y in pin]
    mons_out = [sim.add_mode_monitor(FCEN, DF, NFREQ, mp.ModeRegion(center=mp.Vector3(xout, y),
                size=mp.Vector3(0, mw))) for y in pout]
    dft = None
    if save_field:
        dft = sim.add_dft_fields([mp.Ez], FCEN, 0, 1, center=mp.Vector3(), size=mp.Vector3(cell.x - 2 * DPML, cell.y - 2 * DPML))
    sim.run(until=3.2 * (cell.x))        # let the pulse reach the output ports first
    sim.run(until_after_sources=mp.stop_when_fields_decayed(50, mp.Ez, mp.Vector3(xout, pout[0]), 1e-5))
    a_in = sim.get_eigenmode_coefficients(mons_in[src_port], [1], eig_parity=mp.ODD_Z).alpha[0, :, 0]
    S = []
    for m in mons_out:
        c = sim.get_eigenmode_coefficients(m, [1], eig_parity=mp.ODD_Z).alpha[0, :, 0]
        S.append(c / a_in)
    S = np.array(S)
    print('DBG |a_in|', np.abs(a_in[NFREQ//2]), '|S|', np.abs(S[:, NFREQ//2]), flush=True)
    freqs = np.array(mp.get_flux_freqs(mons_out[0]))
    out = dict(lam=1 / freqs, S=S, W=W, L=L, pin=pin, pout=pout)
    if save_field:
        out['Ez'] = np.abs(sim.get_dft_array(dft, mp.Ez, 0))
        out['eps'] = sim.get_array(center=mp.Vector3(), size=mp.Vector3(cell.x - 2 * DPML, cell.y - 2 * DPML), component=mp.Dielectric)
    np.savez(f'../data/meep_{tag}.npz', **out)
    T = np.abs(S) ** 2
    mid = NFREQ // 2
    print(tag, 'L', L, 'T@1550', np.round(T[:, mid], 4), 'sum', T[:, mid].sum(), flush=True)
    return out


if __name__ == '__main__':
    kind = sys.argv[1]
    if kind == 'hybrid':
        W = 8.0
        port = int(sys.argv[2]); L = float(sys.argv[3])
        ys = [-3 * W / 8, -W / 8, W / 8, 3 * W / 8]
        run(4, 4, W, L, ys, ys, port, f'hyb_p{port}_L{L:.1f}', save_field=(len(sys.argv) > 4))
    elif kind == 'split':
        W = 3.0
        L = float(sys.argv[2])
        run(1, 2, W, L, [0.0], [-W / 4, W / 4], 0, f'split_L{L:.1f}', save_field=(len(sys.argv) > 3))
