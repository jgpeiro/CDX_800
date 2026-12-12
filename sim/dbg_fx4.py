import numpy as np
from run_fx import *
from dsp import *
codes,tx,prm=gen_codes(osnr=24,dist_km=0,nsym=2**17)
out,(xr,xi),hq=run_fixed(codes,0,prm,return_all=True)
ymr,ymi,yfr,yfi,ycr,yci,bits,incs,bhat=out
def post(y, B=32, W=24, block=False):
    y=y/np.sqrt(np.mean(abs(y)**2)); y2,df=foe_4th(y)
    yc=np.zeros_like(y2)
    for p in range(2): yc[p]=(bps_block(y2[p],B,W)[0] if block else bps(y2[p],B,W)[0])
    return align_ber(hard_idx(yc),tx['bits'])[0]
x=(xr+1j*xi); x=x/np.sqrt(np.mean(abs(x)**2))
y,h=mimo_cma_rde(x,9,2**-10,2**-13,8000,R_CMA,R_RDE)
print('fxCDC+float rest', post(y[:,12000:-256]))
ym=(ymr+1j*ymi)[:,12000:-256]
print('fxCDC+fxMIMO+float CPR', post(ym))
print('fxCDC+fxMIMO+float block CPR B16', post(ym,16,32,True))
print('full fixed', ber_bits(bits,tx['bits'])[0])
xf=cdc_overlap_save(front_end(codes),0)
y,h=mimo_cma_rde(xf,9,2**-10,2**-13,8000,R_CMA,R_RDE)
print('float all', post(y[:,12000:-256]))
yfp=(yfr+1j*yfi)[:,12000:-256]/(64*np.sqrt(10))
yc=np.zeros_like(yfp)
for p in range(2): yc[p]=bps_block(yfp[p],16,32)[0]
print('float block BPS on fixed NCO out', align_ber(hard_idx(yc),tx['bits'])[0])
print('inc stats', np.mean(incs[12000:]), np.std(incs[12000:]))
