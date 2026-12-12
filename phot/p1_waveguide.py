"""
Silicon-photonics device models (220 nm SOI, C-band) with femwell (FEM).
 1. strip waveguide 500x220 nm : neff, ng vs wavelength, TE0 field
 2. rib PN-depletion phase shifter (500 nm rib, 90 nm slab): neff(V), loss(V),
    VpiL, junction capacitance, series resistance
 3. travelling-wave electrode model -> electro-optic S21 of the MZM
Outputs: ../data/phot_wg.json, ../data/phot_ps.json, ../data/mzm_s21.json, npz fields
"""
from collections import OrderedDict
import json, numpy as np
from shapely.geometry import box, Polygon
from femwell.mesh import mesh_from_OrderedDict
from femwell.maxwell.waveguide import compute_modes
from skfem import Basis, ElementTriP0
from skfem.io.meshio import from_meshio

EPS0, Q = 8.854e-12, 1.602e-19


def n_si(lam):   # Li (1980) Sellmeier, lam in um
    l1 = 1.1071
    return np.sqrt(11.6858 + 0.939816 / lam ** 2 + 0.00810461 * l1 ** 2 / (lam ** 2 - l1 ** 2))


def n_sio2(lam):  # Malitson
    return np.sqrt(1 + 0.6961663 * lam ** 2 / (lam ** 2 - 0.0684043 ** 2) + 0.4079426 * lam ** 2 /
                   (lam ** 2 - 0.1162414 ** 2) + 0.8974794 * lam ** 2 / (lam ** 2 - 9.896161 ** 2))


def strip_mesh(w=0.5, h=0.22):
    poly = OrderedDict(core=box(-w / 2, 0, w / 2, h), box=box(-2.5, -2, 2.5, 0), clad=box(-2.5, 0, 2.5, 2))
    return from_meshio(mesh_from_OrderedDict(poly, dict(core={"resolution": 0.015, "distance": 0.6}),
                                             default_resolution_max=0.25))


def strip_modes(lam, mesh):
    b0 = Basis(mesh, ElementTriP0())
    eps = b0.zeros()
    for s, n in {"core": n_si(lam), "box": n_sio2(lam), "clad": n_sio2(lam)}.items():
        eps[b0.get_dofs(elements=s)] = n ** 2
    return compute_modes(b0, eps, wavelength=lam, num_modes=2, order=1), b0


def run_strip():
    mesh = strip_mesh()
    lams = np.linspace(1.50, 1.60, 11)
    ne = []
    for l in lams:
        m, _ = strip_modes(l, mesh)
        ne.append(float(np.real(m[0].n_eff)))
    ne = np.array(ne)
    ng = ne - lams * np.gradient(ne, lams)
    m, b0 = strip_modes(1.55, mesh)
    # field on a grid for plotting
    xs = np.linspace(-1.0, 1.0, 161)
    ys = np.linspace(-0.6, 0.8, 113)
    from skfem import ElementVector, ElementTriN1, ElementTriP1
    E = m[0]
    (et, et_b), (ez, ez_b) = E.basis.split(E.E)
    pts = np.array(np.meshgrid(xs, ys)).reshape(2, -1)
    from skfem.helpers import dot
    probe = et_b.probes(pts)
    ex_ey = probe @ et
    # et basis is vector (Nedelec); probes return interleaved? fall back to intensity via interpolation
    data = dict(lam=lams.tolist(), neff=ne.tolist(), ng=ng.tolist(),
                neff1550=float(np.real(m[0].n_eff)), te_frac=float(m[0].te_fraction),
                neff_TM=float(np.real(m[1].n_eff)))
    try:
        I = E.calculate_intensity()
        # intensity is a P0/P1 field over the mesh; sample at points
        basis_i, inten = I
        pr = basis_i.probes(pts) @ inten
        np.savez('../data/strip_mode.npz', x=xs, y=ys, I=pr.reshape(len(ys), len(xs)))
    except Exception as ex:
        print('intensity sample failed', ex)
    json.dump(data, open('../data/phot_wg.json', 'w'), indent=1)
    print('strip', data['neff1550'], 'ng', ng[5])
    return data


# ------------------------------------------------------------------ PN phase shifter
W_RIB, H_RIB, H_SLAB = 0.50, 0.22, 0.09
NA, ND = 3.0e17, 3.0e17          # cm^-3
VBI = 0.85
X_OFF = 0.0                       # junction offset from rib centre [um]


def depletion(V):  # V >= 0 reverse bias, returns (Wp, Wn) in um
    eps = 11.7 * EPS0
    W = np.sqrt(2 * eps * (VBI + V) / Q * (NA + ND) / (NA * ND) / 1e6)  # m (N in m^-3)
    return W * ND / (NA + ND) * 1e6, W * NA / (NA + ND) * 1e6


def soref(dNe, dNh, lam=1.55):
    dn = -(8.8e-22 * dNe + 8.5e-18 * dNh ** 0.8)
    da = 8.5e-18 * dNe + 6.0e-18 * dNh        # 1/cm
    return dn, da


def rib_mesh():
    rib = box(-W_RIB / 2, 0, W_RIB / 2, H_RIB)
    slab = box(-2.0, 0, 2.0, H_SLAB)
    poly = OrderedDict(rib=rib, slab=slab, box=box(-2.5, -2, 2.5, 0), clad=box(-2.5, 0, 2.5, 2))
    return from_meshio(mesh_from_OrderedDict(poly, dict(rib={"resolution": 0.012, "distance": 0.5},
                                                        slab={"resolution": 0.02, "distance": 0.5}),
                                             default_resolution_max=0.25))


def rib_neff(V, mesh, lam=1.55):
    b0 = Basis(mesh, ElementTriP0())
    eps = b0.zeros(dtype=complex)
    Wp, Wn = depletion(V)
    xc = mesh.p[0, mesh.t].mean(0)
    nsi = n_si(lam)
    for s in ("rib", "slab"):
        d = b0.get_dofs(elements=s)
        x = xc[d]
        Ne = np.where(x > X_OFF + Wn, ND, 0.0)
        Nh = np.where(x < X_OFF - Wp, NA, 0.0)
        dn, da = soref(Ne, Nh, lam)
        kappa = da * 1e-4 * lam / (4 * np.pi)
        eps[d] = (nsi + dn + 1j * kappa) ** 2
    for s in ("box", "clad"):
        eps[b0.get_dofs(elements=s)] = n_sio2(lam) ** 2
    m = compute_modes(b0, eps, wavelength=lam, num_modes=1, order=1)
    return m[0].n_eff


def run_ps():
    mesh = rib_mesh()
    Vs = np.array([0, 0.5, 1, 1.5, 2, 3, 4])
    ne = np.array([rib_neff(v, mesh) for v in Vs])
    lam = 1.55e-6
    dneff = np.real(ne) - np.real(ne[0])
    loss_db_cm = 4.343 * 4 * np.pi * np.imag(ne) / lam / 100
    # VpiL at 2 V bias (small-signal slope), single arm
    slope = np.gradient(np.real(ne), Vs)
    vpil = lam / (2 * np.abs(slope)) * 100   # V*cm
    Wp, Wn = depletion(Vs)
    Cj = 11.7 * EPS0 * H_RIB * 1e-6 / ((Wp + Wn) * 1e-6)   # F/m
    # series resistance (per unit length) of one diode arm: rib half + 0.6 um slab
    mu_h, mu_e = 250, 800
    rs_p = 1 / (Q * mu_h * NA) * 1e-2 / (H_SLAB * 1e-6) * 0.6e-6 + 1 / (Q * mu_h * NA) * 1e-2 / (H_RIB * 1e-6) * 0.25e-6
    rs_n = 1 / (Q * mu_e * ND) * 1e-2 / (H_SLAB * 1e-6) * 0.6e-6 + 1 / (Q * mu_e * ND) * 1e-2 / (H_RIB * 1e-6) * 0.25e-6
    Rs = rs_p + rs_n + 1.0e-3           # + contact/P++ ~1 Ohm.mm   [Ohm.m]
    d = dict(V=Vs.tolist(), dneff=dneff.tolist(), loss_db_cm=loss_db_cm.tolist(), VpiL_Vcm=vpil.tolist(),
             Cj_pF_mm=(Cj * 1e12 / 1e3).tolist(), Rs_ohm_mm=float(Rs * 1e3), W_dep_nm=((Wp + Wn) * 1e3).tolist(),
             neff0=float(np.real(ne[0])), NA=NA, ND=ND)
    json.dump(d, open('../data/phot_ps.json', 'w'), indent=1)
    print('PS', d)
    return d


# ------------------------------------------------------------------ TW electrode / EO S21
def eo_s21(ps, L=2.5e-3, Vb=2.0, ng_opt=3.9, Z0u=60.0, nu=2.6, ac=0.055, Zs=50.0, Zt=None, f=None):
    """Series push-pull TW-MZM. Unloaded line (Z0u, nu, conductor loss ac dB/mm/sqrt(GHz)),
    loaded by two series junctions per unit length."""
    c = 3e8
    f = np.linspace(0.1e9, 120e9, 400) if f is None else f
    w = 2 * np.pi * f
    Vs = np.array(ps['V'])
    Cj = np.interp(Vb, Vs, np.array(ps['Cj_pF_mm'])) * 1e-12 / 1e-3      # F/m
    Rs = ps['Rs_ohm_mm'] * 1e-3                                           # Ohm.m
    Cl, Rl = Cj / 2, 2 * Rs                                               # series push-pull
    Lp = Z0u * nu / c
    C0 = nu / (Z0u * c)
    a_np = ac / 8.686 * 1e3 * np.sqrt(f / 1e9)                            # Np/m
    Rp = 2 * a_np * Z0u
    Z = Rp + 1j * w * Lp
    Y = 1j * w * C0 + 1j * w * Cl / (1 + 1j * w * Rl * Cl)
    g = np.sqrt(Z * Y)
    ZL = np.sqrt(Z / Y)
    Zt = np.abs(ZL[0]) if Zt is None else Zt
    # voltage on line: V(z) = V+ (e^{-gz} + G e^{gz} e^{-2gL}) ; source match
    G = (Zt - ZL) / (Zt + ZL)
    Gs = (Zs - ZL) / (Zs + ZL)
    vp = ZL / (ZL + Zs) / (1 - Gs * G * np.exp(-2 * g * L))
    z = np.linspace(0, L, 400)
    bo = w[:, None] * ng_opt / c
    Vz = vp[:, None] * (np.exp(-g[:, None] * z) + G[:, None] * np.exp(g[:, None] * (z - 2 * L)))
    # voltage across the junction capacitance (RC division)
    Vj = Vz / (1 + 1j * w[:, None] * Rl * Cl)
    m = np.trapezoid(Vj * np.exp(1j * bo * z), z, axis=1) / L
    s21 = 20 * np.log10(np.abs(m) / np.abs(m[0]))
    f3 = float(np.interp(-3, s21[::-1], f[::-1]))
    return dict(f=f.tolist(), s21_db=s21.tolist(), f3db_GHz=f3 / 1e9, ZL_ohm=float(np.abs(ZL[0])),
                n_rf=float(np.real(g[0]) * 0 + np.imag(g[50]) * c / w[50]), L_mm=L * 1e3,
                loss_rf_db_mm_50G=float(np.real(np.interp(50e9, f, np.real(g))) * 8.686 / 1e3))


if __name__ == '__main__':
    import sys
    run_strip()
    ps = run_ps()
    best = None
    rows = []
    for L in [1.5e-3, 2.0e-3, 2.5e-3, 3.0e-3, 3.5e-3]:
        r = eo_s21(ps, L=L)
        vpi_pp = np.interp(2.0, ps['V'], ps['VpiL_Vcm']) / (L * 100)     # single-arm Vpi
        rows.append(dict(L_mm=L * 1e3, f3db=r['f3db_GHz'], Vpi=vpi_pp))
        print(L, r['f3db_GHz'], r['ZL_ohm'], r['n_rf'], vpi_pp)
    json.dump(dict(sweep=rows, nominal=eo_s21(ps, L=2.5e-3)), open('../data/mzm_s21.json', 'w'))
