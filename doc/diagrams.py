"""All block diagrams of the design document (SVG -> PDF via rsvg-convert)."""
import subprocess
from diag import D

OUT = 'figs/'


def module_arch():
    d = D(980, 470)
    d.region(20, 15, 940, 440, 'QSFP-DD 800G DCO module  (CMIS 5 management, 3.3 V)', 'gray')
    d.box(40, 70, 110, 330, 'Host I/F', ['8 x 100G', 'PAM4 SerDes', '(800GAUI-8)'], 'gray')
    d.region(180, 50, 300, 370, 'Coherent DSP ASIC', 'dsp')
    d.box(200, 80, 260, 46, 'Framer + oFEC-class FEC', None, 'dsp')
    d.box(200, 150, 150, 56, 'TX DSP', ['map, RRC, pre-emph'], 'dsp')
    d.box(365, 150, 95, 56, '4 x DAC', ['8 b, 2 sps'], 'ana')
    d.box(200, 250, 150, 56, 'RX DSP', ['CDSP-1 core'], 'dsp')
    d.box(365, 250, 95, 56, '4 x ADC', ['8 b, 2 sps'], 'ana')
    d.box(200, 325, 260, 40, 'FEC decode + deframer', None, 'dsp')
    d.box(200, 375, 260, 30, 'Control: LO tune, CD est., AGC', None, 'gray', fs=11)
    d.box(510, 150, 110, 56, '4 x driver', ['~4 Vppd'], 'ana')
    d.box(510, 250, 110, 56, '8 x TIA', ['AC-coupled'], 'ana')
    d.region(650, 50, 290, 370, 'Photonic IC (TFLN-on-SOI TX + SiP RX)', 'opt')
    d.box(670, 80, 250, 76, 'DP IQ modulator', ['2 x nested TW-MZM (TFLN)', 'PR + PBC'], 'opt')
    d.box(670, 185, 250, 56, 'Tunable laser (Vernier ECL)', ['C-band, 100 kHz linewidth'], 'opt')
    d.box(670, 270, 250, 76, 'Coherent receiver', ['PSR + 2 x 4x4 MMI hybrid', '8 x Ge PD (balanced)'], 'opt')
    d.box(670, 375, 250, 30, 'LC duplex:  TX fiber / RX fiber', None, 'gray', fs=11)
    d.arrow([(150, 178), (198, 178)])
    d.arrow([(198, 345), (152, 345)])
    d.arrow([(275, 126), (275, 148)])
    d.arrow([(350, 178), (363, 178)])
    d.arrow([(460, 178), (508, 178)])
    d.arrow([(620, 178), (645, 178), (645, 118), (668, 118)])
    d.arrow([(668, 308), (645, 308), (645, 278), (622, 278)])
    d.arrow([(508, 278), (462, 278)])
    d.arrow([(363, 278), (352, 278)])
    d.arrow([(275, 306), (275, 323)])
    d.arrow([(795, 185), (795, 158)], label='TX', lpos=(812, 172))
    d.arrow([(795, 241), (795, 268)], label='LO', lpos=(812, 255))
    d.save(OUT + 'arch_module.svg')


def link_ref():
    d = D(980, 170)
    d.box(20, 55, 120, 56, 'DCO TX', ['-10 dBm/ch'], 'opt')
    d.box(170, 55, 110, 56, 'DWDM mux', ['150 GHz grid'], 'gray')
    d.box(310, 55, 100, 56, 'Booster', ['EDFA, NF 5.5'], 'ana')
    d.box(440, 55, 200, 56, '120 km SSMF', ['17 ps/nm/km, 0.2 dB/km'], 'blue')
    d.box(670, 55, 100, 56, 'Pre-amp', ['EDFA, NF 5.5'], 'ana')
    d.box(790, 55, 80, 56, 'Demux', None, 'gray')
    d.box(890, 55, 75, 56, 'DCO RX', None, 'opt')
    for a, b in [(140, 170), (280, 310), (410, 440), (640, 670), (770, 790), (870, 890)]:
        d.arrow([(a, 83), (b - 2, 83)])
    d.text(540, 135, 'launch +4 dBm/ch (5 x 800G, optimum), span loss 24 dB, PMD 0.1 ps/sqrt(km)', 11, '#444441')
    d.text(490, 25, 'Reference link: amplified point-to-point, worst case single 120 km span', 12, '#2C2C2A', bold=True)
    d.save(OUT + 'link_ref.svg')


def rx_dsp_chain():
    d = D(980, 250)
    items = [('ADC', ['4 x 8 b', '2 sps'], 'ana'), ('Coarse FOE', ['4th-power line', '-> LO retune'], 'gray'),
             ('Static FDE', ['CD^-1 x RRC MF', 'N=1024 OLS'], 'dsp'), ('2x2 MIMO', ['T/2, 9 taps', 'CMA -> RDE'], 'dsp'),
             ('NCO + AGC', ['FLL-driven', 'DD gain'], 'dsp'), ('Block BPS', ['B=16, 32 sym', 'unwrap'], 'dsp'),
             ('Decode', ['diff. quadrant', '-> FEC'], 'dsp')]
    x = 20
    w = 118
    for i, (t, s, k) in enumerate(items):
        d.box(x, 60, w, 64, t, s, k)
        if i < len(items) - 1:
            d.arrow([(x + w, 92), (x + w + 18, 92)])
        x += w + 20
    d.text(490, 25, 'Receive DSP chain (purple blocks = implemented in RTL, verified bit-exact)', 12, '#2C2C2A', bold=True)
    # feedback paths
    d.arrow([(769, 124), (769, 165), (650, 165), (650, 126)], dashed=True, label='FLL', lpos=(709, 152))
    d.arrow([(907, 124), (907, 205), (610, 205), (610, 126)], dashed=True, label='decision-directed gain error', lpos=(760, 220))
    d.arrow([(217, 124), (217, 165), (79, 165), (79, 126)], dashed=True, label='LO fine-tune (firmware)', lpos=(148, 180))
    d.save(OUT + 'rx_dsp_chain.svg')


def tx_dsp_chain():
    d = D(980, 140)
    items = [('Bits', ['FEC coded'], 'gray'), ('Diff. 16QAM', ['RI labelling'], 'dsp'), ('RRC', ['beta = 0.05'], 'dsp'),
             ('Pre-emphasis', ['<= 6 dB'], 'dsp'), ('arcsin pre-dist.', ['MZM linearise'], 'dsp'),
             ('DAC', ['8 b, ENOB 5.8'], 'ana'), ('Driver + MZM', ['45 GHz total'], 'opt')]
    x = 20
    w = 118
    for i, (t, s, k) in enumerate(items):
        d.box(x, 40, w, 60, t, s, k)
        if i < len(items) - 1:
            d.arrow([(x + w, 70), (x + w + 18, 70)])
        x += w + 20
    d.text(490, 18, 'Transmit DSP chain (per polarisation, 2 sps)', 12, '#2C2C2A', bold=True)
    d.save(OUT + 'tx_dsp_chain.svg')


def cdc_arch():
    d = D(980, 315)
    d.text(490, 18, 'cdc_fde: overlap-save frequency-domain equaliser (per polarisation)', 12, '#2C2C2A', bold=True)
    d.box(20, 60, 120, 70, 'Input RAM', ['2048 x 16 b', '(SRAM in Si)'], 'gray')
    d.box(165, 60, 110, 70, 'Block reader', ['1024 / block', 'hop 512, x<<6'], 'dsp')
    d.box(300, 60, 160, 70, 'R2SDF DIF FFT', ['10 stages, delays', '512 ... 1'], 'dsp')
    d.box(485, 60, 120, 70, 'x H[k]', ['coef RAM, Q14', 'bit-rev order'], 'dsp')
    d.box(630, 60, 160, 70, 'R2SDF DIT IFFT', ['10 stages, delays', '1 ... 512'], 'dsp')
    d.box(815, 60, 145, 70, 'Discard + scale', ['keep 256..767', '>>4, sat10'], 'dsp')
    for a, b in [(140, 165), (275, 300), (460, 485), (605, 630), (790, 815)]:
        d.arrow([(a, 95), (b - 2, 95)])
    # SDF stage detail
    d.region(150, 160, 680, 140, 'One R2SDF stage (DIF): delay line L, butterfly, twiddle', 'dsp')
    d.box(180, 205, 90, 50, 'in', None, 'gray')
    d.box(320, 195, 140, 70, 'Butterfly', ['a+b, a-b', '(>>1 on odd stages)'], 'dsp')
    d.box(510, 195, 120, 70, 'Delay line', ['L words'], 'gray')
    d.box(680, 195, 120, 70, 'x W^(j N/2L)', ['first half'], 'dsp')
    d.arrow([(270, 230), (318, 230)])
    d.arrow([(460, 215), (508, 215)], label='a-b / in', lpos=(484, 203))
    d.arrow([(570, 265), (570, 275), (390, 275), (390, 267)], label='stored a', lpos=(480, 288))
    d.arrow([(630, 230), (678, 230)])
    d.save(OUT + 'cdc_arch.svg')


def core_arch():
    d = D(980, 360)
    d.text(490, 18, 'rx_core: event-driven, time-multiplexed adaptive core', 12, '#2C2C2A', bold=True)
    d.box(20, 50, 130, 80, 'Window regs', ['2 pol x 9 taps', 'symbol event every', '2 samples'], 'gray')
    d.box(180, 50, 180, 80, 'MIMO filter', ['18 complex MAC', 'X at ev0, Y at ev1'], 'dsp')
    d.box(180, 160, 180, 80, 'Error + tap update', ['CMA / RDE (rings)', 'X at ev1, Y at ev2'], 'dsp')
    d.box(390, 50, 150, 80, 'NCO + AGC', ['quarter-wave ROM', 'gain Q12'], 'dsp')
    d.box(570, 50, 170, 80, 'BPS accumulate', ['16 test phases', 'slice + |e|^2, sum 32'], 'dsp')
    d.box(570, 160, 170, 80, 'Decision + unwrap', ['argmin, quadrant', 'FLL phase delta'], 'dsp')
    d.box(770, 50, 190, 80, 'Bank buffers', ['2 pol x 2 bank x 32'], 'gray')
    d.box(770, 160, 190, 80, 'Output engines X, Y', ['re-rotate, slice,', 'diff decode, gain err'], 'dsp')
    d.arrow([(150, 90), (178, 90)])
    d.arrow([(270, 130), (270, 158)])
    d.arrow([(240, 158), (240, 132)])
    d.arrow([(360, 90), (388, 90)])
    d.arrow([(540, 90), (568, 90)])
    d.arrow([(655, 130), (655, 158)])
    d.arrow([(740, 90), (768, 90)])
    d.arrow([(740, 200), (768, 200)])
    d.arrow([(865, 130), (865, 158)])
    d.arrow([(570, 220), (465, 220), (465, 132)], dashed=True, label='inc (block m+2)', lpos=(505, 232))
    d.arrow([(865, 240), (865, 270), (440, 270), (440, 132)], dashed=True, label='gain update (block m+2)', lpos=(650, 282))
    d.text(490, 318, 'pipeline: ev0 filt X | ev1 filt Y, upd X, NCO X | ev2 upd Y, NCO Y, BPS X | ev3 BPS Y, dec X | ev4 dec Y', 11, '#444441')
    d.text(490, 340, 'updates computed at the end of block m are applied at the first symbol of block m+2 (deterministic, timing-independent)', 11, '#444441')
    d.save(OUT + 'core_arch.svg')


def pic_arch():
    d = D(980, 400)
    d.region(15, 15, 950, 175, 'Transmitter (TFLN-on-SOI)', 'opt')
    d.box(30, 60, 110, 60, 'Laser in', ['from ECL'], 'gray')
    d.box(165, 60, 90, 60, '1x2 MMI', ['TX / LO'], 'opt')
    d.box(280, 45, 90, 50, '1x2 MMI', None, 'opt')
    d.box(395, 30, 230, 40, 'IQ mod X: 2 x TW-MZM (10 mm)', None, 'opt', fs=11.5)
    d.box(395, 80, 230, 40, 'IQ mod Y: 2 x TW-MZM (10 mm)', None, 'opt', fs=11.5)
    d.box(650, 80, 100, 40, 'PR (TE->TM)', None, 'opt', fs=11.5)
    d.box(775, 45, 80, 60, 'PBC', None, 'opt')
    d.box(875, 45, 75, 60, 'TX out', None, 'gray')
    d.arrow([(140, 90), (163, 90)])
    d.arrow([(255, 80), (278, 70)])
    d.arrow([(370, 60), (393, 50)])
    d.arrow([(370, 80), (393, 100)])
    d.arrow([(625, 50), (773, 62)])
    d.arrow([(625, 100), (648, 100)])
    d.arrow([(750, 100), (773, 90)])
    d.arrow([(855, 75), (873, 75)])
    d.arrow([(210, 120), (210, 150), (330, 150), (330, 262)], label='LO', lpos=(270, 140))
    d.text(560, 165, 'bias: thermo-optic heaters (null, null, quadrature) under ABC loop; drive: series push-pull GSG', 10.5, '#444441')
    d.region(15, 205, 950, 180, 'Receiver (silicon photonics)', 'opt')
    d.box(30, 250, 110, 60, 'RX in', None, 'gray')
    d.box(165, 250, 100, 60, 'PSR', ['TE/TM split', '+ rotate'], 'opt')
    d.box(290, 264, 80, 40, 'LO 1x2', None, 'opt', fs=11.5)
    d.box(400, 225, 200, 55, '4x4 MMI hybrid X', ['W 8 um, L 120 um'], 'opt')
    d.box(400, 300, 200, 55, '4x4 MMI hybrid Y', ['W 8 um, L 120 um'], 'opt')
    d.box(630, 225, 150, 55, '4 x Ge PD', ['2 balanced pairs'], 'opt')
    d.box(630, 300, 150, 55, '4 x Ge PD', ['2 balanced pairs'], 'opt')
    d.box(810, 225, 140, 55, 'TIA XI, XQ', None, 'ana')
    d.box(810, 300, 140, 55, 'TIA YI, YQ', None, 'ana')
    d.arrow([(140, 280), (163, 280)])
    d.arrow([(265, 265), (398, 245)])
    d.arrow([(265, 295), (398, 330)])
    d.arrow([(370, 278), (398, 262)])
    d.arrow([(370, 290), (398, 315)])
    for y in (252, 327):
        d.arrow([(600, y), (628, y)])
        d.arrow([(780, y), (808, y)])
    d.save(OUT + 'pic_arch.svg')


def flow():
    d = D(980, 300)
    d.text(490, 18, 'Design and verification flow (all open-source tools)', 12, '#2C2C2A', bold=True)
    d.box(20, 50, 175, 70, 'Link + DSP model', ['Python / NumPy / Numba', 'float reference'], 'blue')
    d.box(220, 50, 175, 70, 'Bit-true model', ['fx.py (integer)', 'same algorithms'], 'blue')
    d.box(420, 50, 175, 70, 'RTL', ['Verilog-2005', 'cdc_fde, rx_core'], 'dsp')
    d.box(620, 50, 160, 70, 'Verilator', ['bit-exact compare', '+ BER from RTL'], 'dsp')
    d.box(805, 50, 155, 70, 'Yosys', ['synthesis to', 'IHP SG13G2 cells'], 'dsp')
    d.box(805, 150, 155, 70, 'OpenROAD', ['floorplan, PDN, place', 'CTS, route, STA'], 'dsp')
    d.box(620, 150, 160, 70, 'KLayout', ['GDS merge, render'], 'dsp')
    d.box(20, 150, 175, 70, 'femwell (FEM)', ['modes, EO overlap'], 'opt')
    d.box(220, 150, 175, 70, 'EME + MEEP FDTD', ['MMI hybrid, splitter'], 'opt')
    d.box(420, 150, 175, 70, 'SAX circuits', ['IQ mod, RX, Vernier'], 'opt')
    d.box(220, 240, 375, 46, 'gdsfactory: PIC layout (GDS)', None, 'opt')
    for a, b in [(195, 220), (395, 420), (595, 620), (780, 805)]:
        d.arrow([(a, 85), (b - 2, 85)])
    d.arrow([(882, 120), (882, 148)])
    d.arrow([(805, 185), (782, 185)])
    d.arrow([(195, 185), (218, 185)])
    d.arrow([(395, 185), (418, 185)])
    d.arrow([(507, 150), (507, 122)], label='hybrid / MZM params', lpos=(570, 136))
    d.arrow([(307, 220), (307, 238)])
    d.arrow([(107, 150), (107, 122)], label='BW, Vpi, phase err', lpos=(150, 136))
    d.save(OUT + 'flow.svg')


if __name__ == '__main__':
    import os
    os.makedirs(OUT, exist_ok=True)
    for f in (module_arch, link_ref, rx_dsp_chain, tx_dsp_chain, cdc_arch, core_arch, pic_arch, flow):
        f()
    for n in ('arch_module', 'link_ref', 'rx_dsp_chain', 'tx_dsp_chain', 'cdc_arch', 'core_arch', 'pic_arch', 'flow'):
        subprocess.run(['rsvg-convert', '-f', 'pdf', '-o', OUT + n + '.pdf', OUT + n + '.svg'], check=True)
        subprocess.run(['rsvg-convert', '-w', '1400', '-o', OUT + n + '.png', OUT + n + '.svg'], check=True)
    print('ok')
