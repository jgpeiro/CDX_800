import numpy as np
from run_fx import *
from dsp import bps_block, hard_idx, align_ber
codes,tx,prm=gen_codes(osnr=30,dist_km=0,nsym=2**16)
out,(xr,xi),hq=run_fixed(codes,0,prm,return_all=True)
ymr,ymi,yfr,yfi,ycr,yci,bits,incs,bhat=out
print('inc range',incs.min(),incs.max(), incs[-5:])
y=(yfr+1j*yfi)[:,12000:-256]/(64*np.sqrt(10))
yc=np.zeros_like(y)
for p in range(2): yc[p],_=bps_block(y[p],16,32)
print('float bps on fixed NCO out', align_ber(hard_idx(yc),tx['bits'])[:3])
y2=(ycr+1j*yci)[:,12000:-256]/(64*np.sqrt(10))
print('float decode on fixed CPR out', align_ber(hard_idx(y2),tx['bits'])[:3])
print('fixed bits', ber_bits(bits,tx['bits'])[:3])
