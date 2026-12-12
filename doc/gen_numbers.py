"""Generate numbers.tex / verif_table.tex / sw_table.tex from the simulation outputs."""
import json, numpy as np, subprocess, os
D = '../data/'
S = json.load(open(D + 'summary_sys.json'))
N = {}
r = S['req_osnr']
N['ReqB'] = '%.1f' % r['float_b2b']; N['ReqBfx'] = '%.1f' % r['fixed_b2b']
N['ReqL'] = '%.1f' % r['float_120']; N['ReqLfx'] = '%.1f' % r['fixed_120']; N['ReqLone'] = '%.1f' % r['float_120_1ch']
N['FxPen'] = '%.2f' % (r['fixed_b2b'] - r['float_b2b'])
lo = S['launch_opt']['wdm5']
N['LaunchOpt'] = '+%d' % lo['P']; N['OSNRopt'] = '%.1f' % lo['osnr']; N['SNRopt'] = '%.1f' % lo['snr']
def sci(x):
    mnt, ex = ('%.1e' % x).split('e')
    return '$%s\\times10^{%d}$' % (mnt, int(ex))
N['BERopt'] = sci(lo['ber']) if lo['ber'] > 0 else '$<10^{-6}$'
N['Margin'] = '%.1f' % (lo['osnr'] - r['float_120'])
N['CDest'] = '%d' % S['cd_est']
ab = S['abl']
N['AblFive'] = '%.2f' % (ab['baseline']['snr'] - ab['MIMO 5 taps']['snr'])
N['AblBps'] = '%.2f' % (ab['baseline']['snr'] - ab['BPS B=16']['snr'])
tol = json.load(open(D + 'final_tol.json'))
dg = [x for x in tol['dgd'] if x['ber'] < 2e-2]
N['DGDtol'] = '%d' % max(x['x'] for x in dg)
# photonics
wg = json.load(open(D + 'phot_wg.json')); N['StripNeff'] = '%.3f' % wg['neff1550']; N['StripNg'] = '%.2f' % wg['ng'][5]
ps = json.load(open(D + 'phot_ps.json'))
i2 = ps['V'].index(2.0)
N['SiVpiL'] = '%.2f' % ps['VpiL_Vcm'][i2]; N['SiCj'] = '%.2f' % ps['Cj_pF_mm'][i2]; N['SiRs'] = '%.1f' % ps['Rs_ohm_mm']
mz = json.load(open(D + 'mzm_s21.json'))
r25 = [x for x in mz['sweep'] if abs(x['L_mm'] - 2.5) < 1e-6][0]
N['SiBW'] = '%.0f' % r25['f3db']; N['SiVpi'] = '%.1f' % r25['Vpi']
t = json.load(open(D + 'tfln.json'))
N['TFLNneff'] = '%.3f' % t['mode']['neff']; N['TFLNng'] = '%.2f' % t['mode']['ng']; N['TFLNgamma'] = '%.2f' % t['gamma']
N['TFLNVpiL'] = '%.2f' % t['VpiL_pushpull']; N['TFLNVpi'] = '%.2f' % t['nominal']['Vpi']
N['TFLNbw'] = '%.0f' % t['nominal']['f3db']; N['TFLNbwmm'] = '%.0f' % t['mismatch_case']['f3db']
h = json.load(open(D + 'rx_hybrid.json'))
N['HybPhase'] = '%.1f' % h['worst_phase_err_C']; N['HybImbW'] = '%.2f' % h['worst_imb_C']
N['HybImb'] = '%.1f' % h['worst_imb_C']
N['HybCMRR'] = '%.0f' % h['worst_cmrr_C']; N['HybEL'] = '%.2f' % h['excess_loss_db_1550']
m = np.load(D + 'meep_split_L8.0.npz'); N['SplitT'] = '%.1f' % (100 * np.sum(np.abs(m['S'][:, 20]) ** 2))
iq = json.load(open(D + 'iq_mod.json')); N['IQloss'] = '%.1f' % iq['mod_loss_db']
v = json.load(open(D + 'vernier.json'))
N['VernFSRa'] = '%.0f' % v['FSR1_GHz']; N['VernFSRb'] = '%.0f' % v['FSR2_GHz']; N['VernTHz'] = '%.1f' % v['FSR_vernier_THz']
# Ge PD (analytic)
d_um, vsat, C, R = 0.4, 6.0e4, 12e-15, 85.0
ftr = 0.45 * vsat / (d_um * 1e-6) / 1e9
frc = 1 / (2 * np.pi * R * C) / 1e9
N['PDd'] = '%.1f' % d_um; N['PDftr'] = '%.0f' % ftr; N['PDfrc'] = '%.0f' % frc
N['PDf'] = '%.0f' % (1 / np.sqrt(1 / ftr ** 2 + 1 / frc ** 2))
# PIC die
import klayout.db as db
ly = db.Layout(); ly.read(D + 'gds_pic_top.gds'); bb = ly.top_cell().dbbox()
N['PICdie'] = '%.1f $\\times$ %.1f\\,mm' % (bb.width() / 1000, bb.height() / 1000)
# verification
V = json.load(open(D + 'verify_all.json'))
tot = sum(x['n_mimo'] for x in V['core']) + sum(x['symbols_compared'] for x in V['top'])
N['RTLsyms'] = '{:,}'.format(tot).replace(',', '\\,')
# tools
def ver(cmd):
    try:
        return subprocess.run(cmd, capture_output=True, text=True, shell=True).stdout.strip().split('\n')[0]
    except Exception:
        return '?'
N['VerVerilator'] = ver("verilator --version | awk '{print $2}'")
N['VerYosys'] = ver("yosys -V | awk '{print $2}'")
N['VerMeep'] = ver("/opt/meep/bin/python -c 'import meep; print(meep.__version__)' 2>/dev/null | grep -E '^[0-9]+\\.[0-9]'")
N['VerGf'] = ver("python3 -c 'import gdsfactory; print(gdsfactory.__version__)' 2>/dev/null | tail -1")
# physical design (filled by pd results if present)
pd = json.load(open(D + 'pd_results.json')) if os.path.exists(D + 'pd_results.json') else {}
N['CoreCells'] = pd.get('core_cells', 'n/a'); N['CoreArea'] = pd.get('core_area_mm2', 'n/a')
with open('numbers.tex', 'w') as f:
    for k, val in N.items():
        f.write('\\newcommand{\\%s}{%s}\n' % (k, val))
# verification table
rows = []
for x in V['cdc']:
    rows.append(('\\texttt{cdc\\_fde}', '%s km' % x['dist'], '%d\\,\\%%' % x['gap'], '%d samples' % x['n_cmp'], x['mismatches'], '--'))
for x in V['core']:
    b = x['ber_rtl']
    rows.append(('\\texttt{rx\\_core}', '%s km, %d dB' % (x['dist'], x['osnr']), '%d\\,\\%%' % x['gap'], '%d sym $\\times$ 2 pol' % x['n_mimo'],
                 x['mismatch_mimo'] + x['mismatch_x'] + x['mismatch_y'], '%.2e' % float(b) if b not in (None, 'None') else '--'))
for x in V['top']:
    rows.append(('\\texttt{rx\\_top}', '%s km, %d dB' % (x['dist'], x['osnr']), '0\\,\\%', '%d sym $\\times$ 2 pol' % x['symbols_compared'],
                 x['mismatches'], '%.2e' % x['ber_rtl']))
with open('verif_table.tex', 'w') as f:
    f.write('\\begin{tabular}{@{}llllrl@{}}\\toprule\nDUT & stimulus & valid gaps & compared & mismatches & RTL BER\\\\\\midrule\n')
    for rr in rows:
        f.write(' & '.join(str(c) for c in rr) + '\\\\\n')
    f.write('\\bottomrule\\end{tabular}\n')
# software table
sw = [('Link + DSP model', 'Python 3.13, NumPy %s, SciPy, Numba' % ver("python3 -c 'import numpy; print(numpy.__version__)'"), '\\texttt{sim/link.py, dsp.py, run.py, cdest.py}'),
      ('Bit-true model', 'NumPy + Numba', '\\texttt{sim/fx.py, run\\_fx.py}'),
      ('RTL', 'Verilog-2005', '\\texttt{rtl/cdc\\_fde.v, rx\\_core.v, rx\\_top.v}'),
      ('RTL simulation', 'Verilator ' + N['VerVerilator'], '\\texttt{tb/*.cpp, sim/verify\\_*.py}'),
      ('Synthesis', 'Yosys ' + N['VerYosys'] + ' + ABC', '\\texttt{pnr/synth\\_core.ys}'),
      ('Place \\& route, STA', 'OpenROAD ' + ver("/opt/ord/bin/openroad -version"), '\\texttt{pnr/flow.tcl}'),
      ('PDK', 'IHP SG13G2 open PDK (130\\,nm BiCMOS), ORFS platform files', '\\texttt{/opt/ihp, /opt/orfs}'),
      ('GDS merge / render', 'KLayout Python API', '\\texttt{pnr/def2gds.py, doc/render\\_gds.py}'),
      ('Waveguide / modulator FEM', 'femwell + scikit-fem + gmsh', '\\texttt{phot/p1\\_waveguide.py, p2\\_tfln.py}'),
      ('MMI design', 'EME (own 1-D FD solver), MEEP ' + N['VerMeep'] + ' 2-D FDTD', '\\texttt{phot/p3\\_eme.py, p3\\_mmi\\_meep.py}'),
      ('Photonic circuits', 'SAX (JAX)', '\\texttt{phot/p4\\_circuits.py}'),
      ('PIC layout', 'gdsfactory ' + N['VerGf'], '\\texttt{phot/p5\\_layout.py}'),
      ('Figures, document', 'Matplotlib (SVG), own SVG diagrams, rsvg, pdf\\LaTeX', '\\texttt{doc/}')]
with open('sw_table.tex', 'w') as f:
    f.write('\\begin{table}[H]\\centering\\small\\caption{Software used (all open source).}\\begin{tabularx}{\\linewidth}{@{}lXl@{}}\\toprule\nTask & Tool & Files\\\\\\midrule\n')
    for a, b, c in sw:
        f.write('%s & %s & %s\\\\\n' % (a, b, c))
    f.write('\\bottomrule\\end{tabularx}\\end{table}\n')
print(N)
