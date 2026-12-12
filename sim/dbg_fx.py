import numpy as np
from run_fx import *
codes,tx,prm=gen_codes(osnr=30,dist_km=0,nsym=2**15)
out,(xr,xi),hq=run_fixed(codes,0,prm,return_all=True)
ymr,ymi,yfr,yfi,ycr,yci,bits,incs,bhat=out
print('x10 rms',np.sqrt(np.mean(xr**2)),'max',np.abs(xr).max())
for nm,(a,b) in dict(mimo=(ymr,ymi),foe=(yfr,yfi),cpr=(ycr,yci)).items():
    y=(a+1j*b)[:,12000:-256]
    print(nm,'rms',np.sqrt(np.mean(abs(y)**2)),'target',64*np.sqrt(10),'max',abs(a).max())
# mimo genie snr per pol (no FO -> after FOE ph rotation, use blockwise)
for p in range(2):
    y=(yfr[p]+1j*yfi[p])[12000:-256]
    for q in range(2):
        s=tx['sym'][q]; c=np.fft.ifft(np.fft.fft(s)*np.conj(np.fft.fft(np.r_[y,np.zeros(len(s)-len(y))])))
        lag=np.argmax(abs(c)); st=np.roll(s,-lag)[:len(y)]
        e=0;n=0
        for b in range(0,len(y)-128,128):
            g=np.sum(y[b:b+128]*np.conj(st[b:b+128]))/np.sum(abs(st[b:b+128])**2)
            e+=np.sum(abs(y[b:b+128]/g-st[b:b+128])**2); n+=np.sum(abs(st[b:b+128])**2)
        print('foe-out',p,'<-',q,'%.2f'%(10*np.log10(n/e)))
print('incs',np.unique(incs)[:10], 'bhat', bhat[0,400:420])
