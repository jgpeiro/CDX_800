"""Write pd_section.tex from the physical-design results (pd_results.json)."""
import json, os
D = '../data/'
p = json.load(open(D + 'pd_results.json'))


def g(k, fmt='%s'):
    v = p.get(k)
    return 'n/a' if v is None else (fmt % v)


tex = r"""
\textbf{Process and flow.} IHP SG13G2 is an open 130\,nm SiGe BiCMOS process (1.2\,V core, 7 metal layers incl.\ two thick top metals). The standard-cell flow uses Yosys (generic synthesis, \texttt{dfflibmap}, ABC technology mapping to the \texttt{sg13g2\_stdcell} library, typical corner 1.20\,V/25\,$^\circ$C) and OpenROAD (floorplan, PDN with TopMetal1/2 ring and stripes, global placement, resizing, clock-tree synthesis, setup/hold repair, global and detailed routing, filler insertion, STA, power), with the platform files of OpenROAD-flow-scripts (tracks, PDN, RC, global connections). The routed DEF is merged with the cell GDS in KLayout.

\subsection{Full \texttt{rx\_core} synthesis}
\begin{table}[H]\centering\small\caption{Synthesis of the complete adaptive core (\texttt{rx\_core}, $N_t$=9) to SG13G2 cells.}\label{tab:synth}
\begin{tabular}{@{}ll@{}}\toprule
Generic cells before mapping & """ + g('core_generic') + r""" \\
Mapped standard cells & """ + g('core_cells') + r""" \\
of which flip-flops & """ + g('core_ff') + r""" \\
Cell area (mm$^2$) & """ + g('core_area_mm2') + r""" \\
Die area (mm$^2$) & """ + g('core_die_mm2') + r""" \\
Critical path (ns) & """ + g('core_crit_ns') + r""" $\Rightarrow f_{max}\approx$ """ + g('core_fmax') + r"""\,MHz \\
Throughput of one lane & $f_{clk}/2$ symbols/s per polarisation pair \\
\bottomrule\end{tabular}\end{table}
The adaptive core is dominated by the 36 complex 16$\times$10-bit multipliers of the MIMO filter and update arrays and by the 16 constant rotators and 32 squarers of the BPS. The FDE (\texttt{cdc\_fde}) is dominated by storage: 2\,$\times$\,1023 complex delay-line words per FFT pair, a 2048-word input buffer and the 1024-word coefficient RAM per polarisation; in silicon these are SRAM macros (the IHP PDK provides 1P SRAMs of 512$\times$64 to 4096$\times$16 bits) rather than flip-flops.

\subsection{Routed block: decision/decode engine}
To exercise the complete back-end flow -- including detailed routing, filler insertion and sign-off STA -- on the open toolchain within the available compute, the output engine of the core (\texttt{out\_engine}: BPS re-rotation, j$^q$ quadrant correction, 16QAM slicer, rotation-invariant demapper, differential decoder and decision-directed gain-error accumulator; """ + g('blk_cells') + r""" placed instances) was taken through the full flow.
\begin{table}[H]\centering\small\caption{Place-and-route results of \texttt{out\_engine} (SG13G2, typical corner).}\label{tab:pnr}
\begin{tabular}{@{}ll@{}}\toprule
Clock constraint & """ + g('blk_period') + r"""\,ns \\
Die / core area & """ + g('blk_die') + r""" \\
Utilisation & """ + g('blk_util') + r""" \\
Worst setup slack / hold slack & """ + g('blk_wns') + r""" / """ + g('blk_whs') + r"""\,ns \\
$f_{max}$ & """ + g('blk_fmax') + r"""\,MHz \\
Power ($\alpha$=0.1, at the constraint) & """ + g('blk_power') + r"""\,mW \\
Detailed-route DRC markers & """ + g('blk_drc') + r""" \\
Wire length & """ + g('blk_wl') + r""" \\
\bottomrule\end{tabular}\end{table}
\fig{pd_block}{0.98}{""" + p.get('blk_fig_caption', '') + r"""}
""" + (r"\fig{pd_core_place}{0.7}{" + p['core_fig_caption'] + "}" if p.get('core_fig_caption') else '') + r"""

\subsection{Scale-out to 118.2\,GBd}\label{sec:scale}
The per-lane arithmetic is identical to the full-rate algorithm; a production DSP replicates it. With a sample-serial lane processing one symbol (both polarisations) every two clocks, the number of lanes is
\begin{equation}
P = \frac{2R_s}{f_{clk}} .
\end{equation}
At the 130\,nm $f_{max}$ of the core (34\,MHz) this would require $P\approx7000$ lanes, which is why coherent DSPs are built in 5--3\,nm CMOS: at $f_{clk}\approx$1\,GHz and one symbol per clock per lane (unfolded datapath) $P\approx$120; the FFT-based FDE is shared across lanes as an $N$-point parallel (multi-path delay-commutator) transform, and the MIMO/BPS arrays become $P$-wide with block-LMS tap updates. The open-PDK implementation here validates functionality, word lengths and the bit-exact hardware/model correspondence; timing and power of a production device must be re-established in the target node.
"""
open('pd_section.tex', 'w').write(tex)
print('ok')
