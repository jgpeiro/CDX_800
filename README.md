# CDX-800 — open-source reference design of an 800G QSFP-DD DCO coherent transceiver, by Opus 5.5

**DP-16QAM · 118.2 GBd · tunable C-band · ≤ 120 km amplified SMF**

This project is a complete, simulated design of an 800 Gb/s digital coherent optics (DCO) pluggable module, built only with open-source tools. It covers:

- **System:** link and DSP modelling at the real symbol rate.
- **DSP hardware:** a bit-true fixed-point model, Verilog RTL verified bit-exact with Verilator, and synthesis and place-and-route in the open IHP SG13G2 130 nm PDK.
- **Photonics:** a TFLN-on-SOI transmitter and silicon-photonics receiver, designed with FEM, EME, 2-D FDTD and circuit simulation, with GDS layouts.

The full write-up, with all equations, figures and tables, is **[`CDX-800_design_document.pdf`](CDX-800_design_document.pdf)** (18 pages).

> **Scope note.** A production 800G DSP runs about 120 parallel lanes at about 1 GHz in a 5 nm-class process, and no open PDK exists for that node. The RTL here is a *single-lane, sample-serial* implementation whose arithmetic is identical to the full-rate algorithm. It is implemented in 130 nm to validate function, word lengths and the hardware/model match. See [Limitations](#limitations).

---

## 1. How the module works

![Module architecture](images/arch_module.png)

- **Transmit path:**
  1. The DSP frames and FEC-encodes the 8 × 100G host payload.
  2. It maps the payload to differentially coded DP-16QAM and shapes it with an RRC filter (β = 0.05).
  3. It pre-emphasises and pre-distorts the waveform, then drives 4 DACs.
  4. Linear drivers drive two nested TFLN IQ Mach-Zehnder modulators.
  5. The Y polarisation is rotated and combined with X.
- **Receive path:**
  1. A polarisation splitter-rotator separates the two polarisations.
  2. Two 4×4 MMI 90° hybrids beat each one with the local oscillator (LO).
  3. 8 balanced Ge photodiodes detect the outputs, followed by TIAs and 4 ADCs.
  4. The DSP undoes dispersion, polarisation rotation, PMD and phase noise.
- **Shared laser:** one tunable Vernier laser is both the transmit carrier and the receiver LO.

Line rate: 2 pol × 4 bit × 118.2 GBd = **945.6 Gb/s** (18.2 % overhead over 800G for FEC and framing).

### Receive DSP chain

![Receive DSP chain](images/rx_dsp_chain.png)

| Block | Algorithm |
|---|---|
| Coarse FOE | 4th-power spectral line, retunes the LO (±25 GHz range) |
| CD estimation | blind, minimises the normalised 4th moment (finds 2040 ps/nm exactly) |
| Static FDE | overlap-save FFT, N = 1024, CD⁻¹ × RRC matched filter |
| 2×2 MIMO | T/2-spaced, 9 taps, CMA → RDE |
| NCO + FLL + AGC | FLL driven by the BPS phase slope; decision-directed gain |
| Carrier recovery | block BPS, 16 test phases, 32 symbols, quadrant unwrap |
| Decoding | differential quadrant code (no pilot-based phase-ambiguity correction needed) |

---

## 2. System simulation results

The reference link is a worst-case single 120 km amplified span with 5 × 800G channels on a 150 GHz grid. It uses a Manakov split-step fibre model with PMD and Kerr nonlinearity, EDFA ASE, 100 kHz lasers, 8-bit DAC/ADC (ENOB 5.8) and 45 GHz TX/RX analog bandwidth.

![Link](images/link_ref.png)

### Pre-FEC BER vs OSNR (float, fixed-point and RTL)

![BER vs OSNR](images/sys_ber_osnr.png)

| Configuration | Required OSNR at BER 2×10⁻² |
|---|---|
| Back-to-back, float DSP | **24.0 dB** |
| Back-to-back, bit-true fixed-point DSP | **24.4 dB** (0.37 dB fixed-point penalty) |
| 120 km, 5-channel WDM, float | **24.5 dB** |
| 120 km, single channel, fixed-point | 24.7 dB |

### Launch power and link margin

![Launch power](images/sys_launch.png)

The optimum launch power is **+6 dBm/ch**. It gives OSNR **33.8 dB**, SNR 19.0 dB and BER 7.3×10⁻⁵, which is an **OSNR margin of 9.3 dB** on the worst-case link.

### Constellations along the chain (and at the RTL output)

![Constellations](images/sys_const.png)

### Tolerances (OSNR 26 dB)

![Tolerances](images/sys_tol.png)

- **DGD:** at least 12 ps.
- **Frequency offset:** ±25 GHz, thanks to the coarse FOE.
- **Laser linewidth:** at least 3 MHz.
- **Residual CD:** about ±20 ps/nm at the MIMO alone; the blind CD estimator removes the bulk.

### Implementation-penalty breakdown

![Ablation](images/sys_abl.png)

---

## 3. DSP hardware (CDSP-1 RTL)

| File | Content |
|---|---|
| `rtl/cdc_fde.v` | streaming overlap-save FDE: R2SDF DIF FFT → ×H[k] (RAM, bit-reversed) → R2SDF DIT IFFT; no reorder buffers |
| `rtl/rx_core.v` | event-driven, time-multiplexed core: MIMO (CMA/RDE), NCO + AGC, block BPS + FLL, 2 output/decode engines |
| `rtl/rx_top.v` | one receive lane = 2 × `cdc_fde` + `rx_core` |
| `sim/fx.py` | bit-true fixed-point model (every operation mirrored 1:1 in RTL) |

![CDC architecture](images/cdc_arch.png)
![Core architecture](images/core_arch.png)

### Verification: bit-exact against the model (Verilator)

Random input-valid gaps (0–35 %) were used to check the design is cycle-independent.

| DUT | Stimulus | Gaps | Compared | Mismatches | RTL BER |
|---|---|---|---|---|---|
| `cdc_fde` | 120 km / 0 km | 0–30 % | 3 × 14 848 samples | **0** | – |
| `rx_core` | B2B 26 dB | 0 % | 32 480 sym × 2 pol | **0** | 9.43e-3 |
| `rx_core` | B2B 24 dB | 35 % | 32 480 sym × 2 pol | **0** | 2.70e-2 |
| `rx_core` | 120 km 26 dB | 10 % | 32 480 sym × 2 pol | **0** | 1.04e-2 |
| `rx_top` | 120 km 24 / 26 / 28 dB | 0 % | 3 × 64 736 sym × 2 pol | **0** | 2.97e-2 / 9.50e-3 / 2.00e-3 |

That is **291 648 symbols verified with zero mismatches**. The BER computed from the RTL output bits equals the model BER.

![FLL trace](images/sys_fll_trace.png)

---

## 4. Physical implementation (IHP SG13G2 130 nm, Yosys + OpenROAD)

| Item | Result |
|---|---|
| Full `rx_core` synthesis | 336 106 cells (8 647 flip-flops), 3.61 mm² cell area |
| Full `rx_core` placement | 2.6 × 2.6 mm die, about 34 MHz (placed timing), about 51 mW at 50 MHz (α = 0.1); not detail-routed |
| Routed block `out_engine` | 6 173 instances, 0.494 × 0.494 mm, timing met at 20 ns (+0.74 ns setup / +0.15 ns hold), 0.95 mW, **0 DRC violations** |

**Routed and DRC-clean decision/decode engine** (whole block and a 40 µm detail):

![Routed block](images/pd_blk_full.png)
![Routed block detail](images/pd_blk_zoom.png)

**Full core after placement:**

![Core placement](images/pd_core_place.png)

---

## 5. Photonic integrated circuit

![PIC architecture](images/pic_arch.png)

| Device | Method | Result |
|---|---|---|
| Si strip 500 × 220 nm | FEM (femwell) | n_eff 2.444, n_g 4.18 |
| Si PN depletion MZM (rejected) | FEM + TW electrode model | VπL 2.23 V·cm; at 2.5 mm, Vπ 8.9 V but only 34 GHz |
| **TFLN TW-MZM, 10 mm** | FEM + Laplace + TW model | Γ 0.47, VπL 2.98 V·cm, **Vπ 2.98 V, EO bandwidth 174 GHz** (85 GHz if not velocity-matched) |
| **4×4 MMI 90° hybrid**, 8 × 120.25 µm | EME design + 2-D FDTD (MEEP) | **phase error ≤ 3.7°**, I/Q imbalance ≤ 0.62 dB, CMRR ≤ −22 dB, excess loss 0.71 dB |
| 1×2 MMI, 2.8 × 8 µm | 2-D FDTD | 95.4 % transmission |
| IQ modulator circuit | SAX | 4.8 dB on-chip loss at the 16QAM outer points |
| Vernier laser, R = 25 / 26.5 µm | SAX | FSR 455 / 429 GHz, Vernier period 7.6 THz |
| Ge PD | analytic | about 62 GHz, 0.9 A/W |

![TFLN modulator](images/ph_tfln.png)
![MMI hybrid field](images/ph_mmi_field.png)
![MMI hybrid spectra](images/ph_mmi_spec.png)
![Circuit simulations](images/ph_circuits.png)

### PIC layout (gdsfactory)

![PIC layout](images/lay_pic.png)
![Layout details](images/lay_details.png)

---

## 6. Repository layout

```
CDX-800_design_document.pdf   full design document
README.md                     this file
images/                       figures used in this README (PNG)
sim/        link.py, dsp.py, run.py, cdest.py   float link + DSP model
            fx.py, run_fx.py                    bit-true fixed-point model
            final_runs.py                       all result sweeps
            verify_*.py, gen_rtl.py             RTL verification, ROM generation
rtl/        cdc_fde.v, rx_core.v, rx_top.v, gen/*.vh
tb/         Verilator C++ testbenches
pnr/        synth_core.ys, flow.tcl, core_place.tcl, def2gds.py
            blk2/out_engine.gds, blk2/rx_core.def (routed block)
phot/       p1_waveguide.py (Si), p2_tfln.py, p3_eme.py, p3_mmi_meep.py,
            p4_circuits.py (SAX), p5_layout.py (gdsfactory)
data/       *.json results, gds_*.gds PIC layouts
doc/        LaTeX source, figure scripts, SVG figures
```

## 7. Reproducing

```bash
# system + fixed-point results
cd sim && python3 final_runs.py signals sweeps launch tol abl
# RTL verification (needs Verilator; build with the commands in the PDF, section 7)
python3 verify_all.py
# synthesis and P&R (needs Yosys, OpenROAD, IHP SG13G2 PDK + ORFS platform files)
cd ../pnr && yosys synth_core.ys
NETLIST=... TOP=out_engine PERIOD=20 UTIL=33 OUT=blk2 openroad -exit flow.tcl
# photonics
cd ../phot && python3 p1_waveguide.py && python3 p2_tfln.py && python3 p3_eme.py
python p3_mmi_meep.py hybrid 0 120.25 field   # MEEP
python3 p4_circuits.py ABC 120.25 && python3 p5_layout.py
# figures + document
cd ../doc && python3 diagrams.py figs_sys.py figs_phot.py && pdflatex main.tex
```

Tools: Python (NumPy, SciPy, Numba), Verilator 5.020, Yosys 0.33, OpenROAD, KLayout, femwell, MEEP 1.36, SAX, gdsfactory 9.51, pdfLaTeX.

## Limitations

- **FEC:** the FEC is represented by its pre-FEC BER threshold (2×10⁻²); the encoder and decoder are not implemented.
- **DSP implementation scale:** the DSP is a single sample-serial lane in 130 nm. The full core is placed but not detail-routed (compute limits); only `out_engine` was taken through detailed routing to DRC-clean sign-off. Section 8.3 of the PDF sizes the scale-out to 118.2 GBd.
- **Photonics fidelity:** the MMIs use 2-D effective-index EME/FDTD, and TFLN uses an isotropic n_e approximation. The PSR/PBC and edge couplers come from the generic PDK library.
- **Timing recovery:** it is modelled as a PLL-steered ADC clock, not in RTL.
- **Estimates:** module power (about 23 W) and thermal design are estimates.
