import numpy as np
from run import *
from link import decode
r=simulate(dist_km=120,launch=6,nsym=2**15,return_signals=True)
s=r['sig']; yc=s['yc']; tx=s['tx']
print(r['ber'],r['snr'])
idx=hard_idx(yc)
ber,perm,dly,nb=align_ber(idx,tx['bits'])
print(perm,dly)
for p in range(2):
    rb=decode(idx[perm[p]]); tb=np.roll(tx['bits'][p],-4*dly[p])[:len(rb)]
    err=(rb!=tb).reshape(-1,4).any(1)
    pos=np.where(err)[0]
    print('pol',p,'nerr sym',len(pos), 'first',pos[:20], 'last', pos[-10:], 'len', len(err))
