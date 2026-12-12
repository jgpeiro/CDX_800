"""
Thin-film lithium-niobate (TFLN-on-insulator, x-cut) travelling-wave phase
shifter for the transmitter IQ modulators.
  - optical TE0 mode (femwell, n_e for the TE-polarised field along crystal z)
  - electrostatic field of the GSG electrodes (2-D finite-difference Laplace)
  - electro-optic overlap Gamma, VpiL
  - travelling-wave EO response (velocity mismatch + conductor loss)
"""
from collections import OrderedDict
import json, numpy as np
import scipy.sparse as sp, scipy.sparse.linalg as spl
from shapely.geometry import box, Polygon
from femwell.mesh import mesh_from_OrderedDict
from femwell.maxwell.waveguide import compute_modes
from skfem import Basis, ElementTriP0
from skfem.io.meshio import from_meshio
from p1_waveguide import n_sio2

LAM = 1.55
NE, NO = 2.138, 2.211        # LiNbO3 @1550 (extraordinary / ordinary)
R33 = 30.9e-12               # m/V
T_LN, ETCH, W_TOP, ANG = 0.60, 0.30, 1.2, 60.0   # film, etch depth, top width, sidewall angle
GAP = 5.5                    # electrode gap (um)
H_EL = 0.8                   # gold thickness


def ln_geometry():
    dx = ETCH / np.tan(np.deg2rad(ANG))
    slab_t = T_LN - ETCH
    rib = Polygon([(-W_TOP / 2 - dx, slab_t), (W_TOP / 2 + dx, slab_t), (W_TOP / 2, T_LN), (-W_TOP / 2, T_LN)])
    slab = box(-4, 0, 4, slab_t)
    return rib, slab, slab_t


def optical_mode():
    rib, slab, st = ln_geometry()
    poly = OrderedDict(rib=rib, slab=slab, box=box(-4, -2.0, 4, 0), clad=box(-4, 0, 4, 2.0))
    mesh = from_meshio(mesh_from_OrderedDict(poly, dict(rib={"resolution": 0.06, "distance": 0.6},
                                                        slab={"resolution": 0.12, "distance": 0.4}),
                                             default_resolution_max=0.6))
    b0 = Basis(mesh, ElementTriP0())
    eps = b0.zeros()
    for s, n in {"rib": NE, "slab": NE, "box": n_sio2(LAM), "clad": 1.0}.items():
        eps[b0.get_dofs(elements=s)] = n ** 2
    modes = compute_modes(b0, eps, wavelength=LAM, num_modes=1, order=1)
    m = modes[0]
    # group index from neff at two wavelengths (material dispersion of LN neglected -> add bulk term)
    eps2 = eps.copy()
    m2 = compute_modes(b0, eps, wavelength=LAM + 0.01, num_modes=1, order=1)[0]
    ng_geo = np.real(m.n_eff) - LAM * (np.real(m2.n_eff) - np.real(m.n_eff)) / 0.01
    ng = ng_geo + 0.08          # LN material dispersion contribution (bulk ng_e ~ 2.18 vs ne 2.14)
    xs = np.linspace(-4, 4, 321)
    ys = np.linspace(-1.0, 1.6, 105)
    pts = np.array(np.meshgrid(xs, ys)).reshape(2, -1)
    bi, inten = m.calculate_intensity()
    I = (bi.probes(pts) @ inten).reshape(len(ys), len(xs))
    I = np.clip(I, 0, None)
    return dict(neff=float(np.real(m.n_eff)), ng=float(ng), te=float(m.te_fraction)), xs, ys, I


def electrostatics(xs, ys):
    """Laplace on a uniform grid; GSG: signal +V/2 at x>gap/2, ground -V/2 at x<-gap/2
    (push-pull, one arm shown). eps_r: LN (x-cut, field along z ~ eps33=28), SiO2 3.9, air 1."""
    h = 0.05
    X = np.arange(-15, 15 + h, h)
    Y = np.arange(-4.7, 4 + h, h)
    nx, ny = len(X), len(Y)
    XX, YY = np.meshgrid(X, Y)
    rib, slab, st = ln_geometry()
    from shapely import contains_xy
    epsr = np.ones_like(XX)
    epsr[YY < 0] = 3.9
    inLN = contains_xy(rib, XX, YY) | ((YY >= 0) & (YY <= st))
    epsr[inLN] = 28.0
    fixed = np.zeros_like(XX, bool)
    val = np.zeros_like(XX)
    el_y = (YY >= st) & (YY <= st + H_EL)
    left = el_y & (XX <= -GAP / 2) & (XX >= -GAP / 2 - 10)
    right = el_y & (XX >= GAP / 2) & (XX <= GAP / 2 + 10)
    fixed[left], val[left] = True, -0.5
    fixed[right], val[right] = True, 0.5
    # boundaries: Neumann-like by large domain; fix outer edges to 0 potential (far field)
    edge = np.zeros_like(fixed)
    edge[0, :] = edge[-1, :] = edge[:, 0] = edge[:, -1] = True
    fixed |= edge
    N = nx * ny
    idx = np.arange(N).reshape(ny, nx)
    rows, cols, vals = [], [], []
    b = np.zeros(N)
    for (dy, dx) in ((0, 1), (0, -1), (1, 0), (-1, 0)):
        e_avg = 0.5 * (epsr + np.roll(np.roll(epsr, -dy, 0), -dx, 1))
        nb = np.roll(np.roll(idx, -dy, 0), -dx, 1)
        rows.append(idx.ravel()); cols.append(nb.ravel()); vals.append(e_avg.ravel())
        rows.append(idx.ravel()); cols.append(idx.ravel()); vals.append(-e_avg.ravel())
    A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
    fr = fixed.ravel()
    A = A.tolil()
    for i in np.where(fr)[0]:
        A.rows[i] = [i]; A.data[i] = [1.0]
    A = A.tocsr()
    b[fr] = val.ravel()[fr]
    phi = spl.spsolve(A, b).reshape(ny, nx)
    Ex = -np.gradient(phi, h, axis=1)
    from scipy.interpolate import RegularGridInterpolator
    f = RegularGridInterpolator((Y, X), Ex)
    P = np.array(np.meshgrid(ys, xs, indexing='ij')).reshape(2, -1).T
    return f(P).reshape(len(ys), len(xs)), (X, Y, phi)


def tw_response(L_mm, n_opt, n_rf=2.28, a_db_cm_sqrtghz=0.38, Z=42.0, Zs=50.0, Zt=42.0):
    c = 3e8
    f = np.linspace(0.1e9, 300e9, 1200)
    w = 2 * np.pi * f
    L = L_mm * 1e-3
    a = a_db_cm_sqrtghz / 8.686 * 100 * np.sqrt(f / 1e9)
    g = a + 1j * w * n_rf / c
    G = np.full(f.shape, (Zt - Z) / (Zt + Z), complex)
    Gs = (Zs - Z) / (Zs + Z)
    vp = Z / (Z + Zs) / (1 - Gs * G * np.exp(-2 * g * L))
    z = np.linspace(0, L, 500)
    Vz = vp[:, None] * (np.exp(-g[:, None] * z) + G[:, None] * np.exp(g[:, None] * (z - 2 * L)))
    m = np.trapezoid(Vz * np.exp(1j * w[:, None] * n_opt / c * z), z, axis=1) / L
    s = 20 * np.log10(np.abs(m) / np.abs(m[0]))
    return f, s, float(np.interp(-3, s[::-1], f[::-1]) / 1e9)


if __name__ == '__main__':
    om, xs, ys, I = optical_mode()
    Ex, (X, Y, phi) = electrostatics(xs, ys)          # V/um for 1 V applied
    rib, slab, st = ln_geometry()
    from shapely import contains_xy
    XX, YY = np.meshgrid(xs, ys)
    inLN = contains_xy(rib, XX, YY) | ((YY >= 0) & (YY <= st))
    gamma = abs(GAP * np.sum(Ex * I * inLN) / np.sum(I))       # EO overlap (field normalised to V/gap)
    vpil = LAM * 1e-6 * GAP * 1e-6 / (NE ** 3 * R33 * gamma) * 100   # V*cm, single arm, push-pull halves
    vpil_pp = vpil / 2
    rows = []
    for L in [4, 6, 8, 10, 12]:
        f, s, f3 = tw_response(L, om['ng'])
        rows.append(dict(L_mm=L, f3db=f3, Vpi=vpil_pp / (L / 10)))
    f, s, f3 = tw_response(10, om['ng'])
    out = dict(mode=om, gamma=float(gamma), VpiL_single=float(vpil), VpiL_pushpull=float(vpil_pp),
               sweep=rows, nominal=dict(L_mm=10, f=f.tolist(), s21=s.tolist(), f3db=f3,
                                        Vpi=float(vpil_pp / 1.0)), gap=GAP)
    json.dump(out, open('../data/tfln.json', 'w'), indent=1)
    np.savez('../data/tfln_fields.npz', xs=xs, ys=ys, I=I, Ex=Ex, X=X, Y=Y, phi=phi)
    print(json.dumps({k: v for k, v in out.items() if k != 'nominal'}, indent=1), 'f3', f3)
