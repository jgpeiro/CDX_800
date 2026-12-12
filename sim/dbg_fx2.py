import numpy as np
from run_fx import *
from dsp import mimo_cma_rde, R_CMA, R_RDE
codes,tx,prm=gen_codes(osnr=30,dist_km=0,nsym=2**15)
out,(xr,xi),hq=run_fixed(codes,0,prm,return_all=True)
ymr,ymi=out[0],out[1]
def gsnr(y,tx):
    r=[]
    for q in range(2):
        s=tx['sym'][q]; c=np.fft.ifft(np.fft.fft(s)*np.conj(np.fft.fft(np.r_[y,np.zeros(len(s)-len(y))])))
        lag=np.argmax(abs(c)); st=np.roll(s,-lag)[:len(y)]
        e=0;n=0
        for b in range(0,len(y)-128,128):
            g=np.sum(y[b:b+128]*np.conj(st[b:b+128]))/np.sum(abs(st[b:b+128])**2)
            e+=np.sum(abs(y[b:b+128]/g-st[b:b+128])**2); n+=np.sum(abs(st[b:b+128])**2)
        r.append(round(10*np.log10(n/e),2))
    return r
for p in range(2): print('fixed mimo out',p,gsnr((ymr[p]+1j*ymi[p])[12000:-256],tx))
x=(xr+1j*xi)/np.sqrt(np.mean(abs(xr+1j*xi)**2))
y,h=mimo_cma_rde(x,9,2**-10,2**-13,8000,R_CMA,R_RDE)
for p in range(2): print('float mimo on fx CDC',p,gsnr(y[p,12000:-256],tx))
from dsp import cdc_overlap_save
xf=cdc_overlap_save(front_end(codes),0)
y,h=mimo_cma_rde(xf,9,2**-10,2**-13,8000,R_CMA,R_RDE)
for p in range(2): print('float CDC+float MIMO',p,gsnr(y[p,12000:-256],tx))
xc=codes[:,0]+0.5+1j*(codes[:,1]+0.5)
xf2=cdc_overlap_save(xc,0); xf2/=np.sqrt(np.mean(abs(xf2)**2))
y,h=mimo_cma_rde(xf2,9,2**-10,2**-13,8000,R_CMA,R_RDE)
for p in range(2): print('float CDC no GSOP',p,gsnr(y[p,12000:-256],tx))
# compare fx CDC with float CDC on raw codes
xfx=(xr+1j*xi); n=xfx.shape[1]
a=xf2[:,:n]; g=np.sum(xfx*np.conj(a))/np.sum(abs(a)**2)
print('fx vs float CDC SNR', 10*np.log10(np.sum(abs(g*a)**2)/np.sum(abs(xfx-g*a)**2)))
