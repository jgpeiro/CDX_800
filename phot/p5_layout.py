"""
PIC layout (gdsfactory, generic PDK layers): transmitter, receiver and
Vernier laser cavity of the 800G DCO.  Writes ../data/pic.gds and renders.
Dimensions follow the simulated designs (TW-MZM 10 mm, 4x4 MMI 8 x 120.25 um,
1x2 MMI 2.8 x 8.0 um, rings R = 25 / 26.5 um).
"""
import json
import gdsfactory as gf
from gdsfactory.generic_tech import LAYER

gf.gpdk.PDK.activate() if hasattr(gf, 'gpdk') else None

EME = dict(np.load('../data/eme_hybrid.npz')) if False else None
L_MZM = 10000.0
ARM_SEP = 30.0


def rect(c, w, h, layer, x, y):
    r = c << gf.components.rectangle(size=(w, h), layer=layer)
    r.dmove((x, y))
    return r


@gf.cell
def mmi1x2_d():
    return gf.components.mmi1x2(width_mmi=2.8, length_mmi=8.0, width_taper=1.0, length_taper=10.0, gap_mmi=0.4)


@gf.cell
def hybrid4x4():
    return gf.components.mmi(inputs=4, outputs=4, width_mmi=8.0, length_mmi=120.25, width_taper=1.6,
                             length_taper=15.0, gap_input_tapers=0.4, gap_output_tapers=0.4)


@gf.cell
def tw_mzm(length=L_MZM):
    """TFLN TW-MZM: MMI splitter, two arms, series push-pull GSG electrode
    (arms run in the two 5.5 um gaps), RF launch/termination pads and
    thermo-optic bias heaters."""
    c = gf.Component()
    mzi = c << gf.components.mzi(delta_length=0, length_x=length, length_y=ARM_SEP / 2, splitter=mmi1x2_d)
    y_top = mzi.dymax - 0.25
    y_bot = mzi.dymin + 0.25
    g = 5.5
    xs = mzi.dxmin + 200
    xl = length - 300
    for x0, w in ((xs - 100, 100), (xs, xl), (xs + xl, 100)):     # pad / electrode / pad
        gw = 100 if w == 100 else 40
        rect(c, w, (y_top - y_bot) - g, LAYER.M3, x0, y_bot + g / 2)        # signal
        rect(c, w, gw, LAYER.M3, x0, y_top + g / 2)                         # top ground
        rect(c, w, gw, LAYER.M3, x0, y_bot - g / 2 - gw)                    # bottom ground
    for y in (y_top, y_bot):
        rect(c, 300, 3, LAYER.HEATER, xs + xl + 140, y - 1.5)
    c.add_port('o1', port=mzi.ports['o1'])
    c.add_port('o2', port=mzi.ports['o2'])
    return c


@gf.cell
def iq_modulator():
    c = gf.Component()
    s = c << mmi1x2_d()
    mi = c << tw_mzm()
    mq = c << tw_mzm()
    mi.dmove((150, 160))
    mq.dmove((150, -160))
    s.dmove((0, 0))
    gf.routing.route_single(c, s.ports['o2'], mi.ports['o1'], cross_section='strip')
    gf.routing.route_single(c, s.ports['o3'], mq.ports['o1'], cross_section='strip')
    comb = c << mmi1x2_d()
    comb.dmirror_x()
    comb.dmove((mi.ports['o2'].dx + 450, 0))
    hq = c << gf.components.straight_heater_metal(length=200)
    hq.dmove((mq.ports['o2'].dx + 60, mq.ports['o2'].dy))
    gf.routing.route_single(c, mq.ports['o2'], hq.ports['o1'], cross_section='strip')
    gf.routing.route_single(c, mi.ports['o2'], comb.ports['o2'], cross_section='strip')
    gf.routing.route_single(c, hq.ports['o2'], comb.ports['o3'], cross_section='strip')
    c.add_port('o1', port=s.ports['o1'])
    c.add_port('o2', port=comb.ports['o1'])
    return c


@gf.cell
def transmitter():
    c = gf.Component()
    ec = c << gf.components.edge_coupler_silicon()
    ec.dmirror_x()
    sp = c << mmi1x2_d()
    sp.dmove((ec.ports['o1'].dx + 60, ec.ports['o1'].dy))
    gf.routing.route_single(c, ec.ports['o1'], sp.ports['o1'], cross_section='strip')
    s2 = c << mmi1x2_d()
    s2.dmove((sp.dxmax + 80, 300))
    gf.routing.route_single(c, sp.ports['o3'], s2.ports['o1'], cross_section='strip')
    iqx = c << iq_modulator()
    iqy = c << iq_modulator()
    iqx.dmove((s2.dxmax + 150, s2.dy + 450))
    iqy.dmove((s2.dxmax + 150, s2.dy - 450))
    gf.routing.route_single(c, s2.ports['o3'], iqx.ports['o1'], cross_section='strip')
    gf.routing.route_single(c, s2.ports['o2'], iqy.ports['o1'], cross_section='strip')
    pbc = c << gf.components.polarization_splitter_rotator()
    pbc.dmirror_x()
    pbc.dmove((iqx.dxmax + 300, s2.dy))
    psr_ports = [p for p in pbc.ports if p.port_type == 'optical']
    names = [p.name for p in pbc.ports]
    gf.routing.route_single(c, iqx.ports['o2'], pbc.ports['o2'], cross_section='strip')
    gf.routing.route_single(c, iqy.ports['o2'], pbc.ports['o3'], cross_section='strip')
    eo = c << gf.components.edge_coupler_silicon()
    eo.dmove((pbc.dxmax + 150, pbc.ports['o1'].dy))
    gf.routing.route_single(c, pbc.ports['o1'], eo.ports['o1'], cross_section='strip')
    c.add_port('lo', port=sp.ports['o2'])
    return c


@gf.cell
def receiver():
    """Signal EC -> PSR -> two 4x4 MMI hybrids (signal on o1, LO on o2, as
    simulated); hybrid Y mirrored so that no waveguide crossing is needed.
    LO_X / LO_Y enter from the die edge (split on the TX side)."""
    c = gf.Component()
    ec = c << gf.components.edge_coupler_silicon()
    ec.dmirror_x()
    psr = c << gf.components.polarization_splitter_rotator()
    psr.dmove((ec.ports['o1'].dx + 150 - psr.ports['o1'].dx, ec.ports['o1'].dy - psr.ports['o1'].dy))
    gf.routing.route_single(c, ec.ports['o1'], psr.ports['o1'], cross_section='strip')
    hx = c << hybrid4x4()
    hy = c << hybrid4x4()
    hy.dmirror_y()
    hx.dmove((psr.dxmax + 400, 300))
    hy.dmove((psr.dxmax + 400, -300))
    gf.routing.route_single(c, psr.ports['o2'], hx.ports['o1'], cross_section='strip')
    gf.routing.route_single(c, psr.ports['o3'], hy.ports['o1'], cross_section='strip')
    lx = c << gf.components.edge_coupler_silicon()
    ly = c << gf.components.edge_coupler_silicon()
    lx.dmirror_x()
    ly.dmirror_x()
    lx.dmove((0, 450))
    ly.dmove((0, -450))
    gf.routing.route_single(c, lx.ports['o1'], hx.ports['o2'], cross_section='strip')
    gf.routing.route_single(c, ly.ports['o1'], hy.ports['o2'], cross_section='strip')
    k = 0
    for h in (hx, hy):
        outs = sorted([p for p in h.ports if p.dx > h.dx], key=lambda p: p.dy)
        for i, p in enumerate(outs):
            pd = c << gf.components.ge_detector_straight_si_contacts()
            pd.dmove((h.dxmax + 250 - pd.ports['o1'].dx, h.dy + (i - 1.5) * 70 - pd.ports['o1'].dy))
            gf.routing.route_single(c, p, pd.ports['o1'], cross_section='strip')
            k += 1
    return c


@gf.cell
def vernier_laser():
    c = gf.Component()
    ec = c << gf.components.edge_coupler_silicon()      # to InP RSOA (gain chip)
    ec.dmirror_x()
    r1 = c << gf.components.ring_single_heater(radius=25.0, gap=0.2)
    r2 = c << gf.components.ring_single_heater(radius=26.5, gap=0.2)
    r1.dmove((ec.ports['o1'].dx + 150, ec.ports['o1'].dy))
    gf.routing.route_single(c, ec.ports['o1'], r1.ports['o1'], cross_section='strip')
    r2.dmove((r1.dxmax + 150, r1.ports['o1'].dy))
    gf.routing.route_single(c, r1.ports['o2'], r2.ports['o1'], cross_section='strip')
    lm = c << mmi1x2_d()      # loop mirror
    lm.dmove((r2.dxmax + 120, r2.ports['o1'].dy))
    gf.routing.route_single(c, r2.ports['o2'], lm.ports['o1'], cross_section='strip')
    gf.routing.route_single(c, lm.ports['o2'], lm.ports['o3'], cross_section='strip')
    c.add_port('out', port=ec.ports['o2'])
    return c


@gf.cell
def pic_top():
    c = gf.Component()
    tx = c << transmitter()
    rx = c << receiver()
    la = c << vernier_laser()
    rx.dmove((0, tx.dymin - 900 - rx.dymax))
    la.dmove((-1200, tx.dy))
    return c


if __name__ == '__main__':
    import numpy as np
    for name, fn in [('hybrid4x4', hybrid4x4), ('tw_mzm', tw_mzm), ('iq_modulator', iq_modulator),
                     ('transmitter', transmitter), ('receiver', receiver), ('vernier_laser', vernier_laser),
                     ('pic_top', pic_top)]:
        comp = fn()
        comp.write_gds(f'../data/gds_{name}.gds')
        bb = comp.dbbox()
        print(name, 'bbox um', round(bb.width(), 1), 'x', round(bb.height(), 1))
