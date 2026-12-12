import numpy as np
from run import *
for osnr in [20,22]:
  for over in [dict(), dict(linewidth_tx=0,linewidth_lo=0,f_offset=0)]:
    r=simulate(osnr=osnr,dist_km=0,return_signals=True,prm_over=over)
    s=r['sig']; y=s['y']; tx=s['tx']
    out=[]
    for p in range(2):
      for q in range(2):
        ss=tx['sym'][q]; yy=y[p]
        # blockwise genie phase SNR (block 256) 
        c=np.fft.ifft(np.fft.fft(ss)*np.conj(np.fft.fft(np.r_[yy,np.zeros(len(ss)-len(yy))])))
        lag=np.argmax(abs(c)); st=np.roll(ss,-lag)[:len(yy)]
        e=0;n=0
        for b in range(0,len(yy)-256,256):
            g=np.sum(yy[b:b+256]*np.conj(st[b:b+256]))/np.sum(abs(st[b:b+256])**2)
            e+=np.sum(abs(yy[b:b+256]/g-st[b:b+256])**2); n+=np.sum(abs(st[b:b+256])**2)
        out.append('%d<-%d: %.1f'%(p,q,10*np.log10(n/e)))
    print(osnr, over!={}, out, 'final',r['ber'],r['snr'], 'df',s['df'])
