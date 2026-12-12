import numpy as np
from run import *
ideal=dict(dac_enob=12,adc_enob=12,dac_bits=14,adc_bits=14,tx_bw=500e9,rx_bw=80e9,hyb_phase_err_deg=0,hyb_imbalance_db=0,tia_in_noise=0,linewidth_tx=0,linewidth_lo=0,f_offset=0)
for mu in [1e-4]:
  for osnr in [24,30]:
    r=simulate(osnr=osnr,dist_km=0,prm_over=ideal,mu_rde=mu,return_signals=True)
    s=r['sig']; y=s['y']; tx=s['tx']
    # genie: SNR directly after MIMO with best constant rotation
    for p in range(2):
        ss=tx['sym'][p]; yy=y[p]
        c=np.fft.ifft(np.fft.fft(ss)*np.conj(np.fft.fft(np.r_[yy,np.zeros(len(ss)-len(yy))])))
        lag=np.argmax(abs(c)); st=np.roll(ss,-lag)[:len(yy)]
        g=np.sum(yy*np.conj(st))/np.sum(abs(st)**2)
        e=yy/g-st
        print(mu,osnr,'pol',p,'SNR after MIMO %.2f'%(10*np.log10(np.mean(abs(st)**2)/np.mean(abs(e)**2))),'final SNR %.2f BER %.2e'%(r['snr'],r['ber']), 'theory %.2f'%(osnr-9.76))
