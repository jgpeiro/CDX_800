import numpy as np
from multiprocessing import Pool
from run import simulate
def f(a):
    k,kw=a
    kw.setdefault('mu_rde',1e-4); kw.setdefault('osnr',24); kw.setdefault('dist_km',0)
    r=simulate(**kw); return k, r['ber'], r['snr']
ideal=dict(dac_enob=12,adc_enob=12,dac_bits=14,adc_bits=14,tx_bw=500e9,rx_bw=500e9,hyb_phase_err_deg=0,hyb_imbalance_db=0,tia_in_noise=0,linewidth_tx=0,linewidth_lo=0,f_offset=0)
jobs=[(('base',),{}),
(('no PN/FO',),dict(prm_over=dict(linewidth_tx=0,linewidth_lo=0,f_offset=0))),
(('cma only',),dict(mu_rde=0.0)),
(('ideal HW',),dict(prm_over=ideal)),
(('ideal HW B2B osnr30',),dict(prm_over=ideal,osnr=30)),
(('ideal HW,W48',),dict(prm_over=ideal,W=48)),]
with Pool(2) as p:
    for k,b,s in p.imap(f,jobs): print(k,'%.3e'%b,'%.2f'%s,flush=True)
