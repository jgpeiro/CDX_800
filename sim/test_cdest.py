import numpy as np
from run import *
from cdest import *
rng=np.random.default_rng(5)
prm=type('Pc',(P,),{})
tx=transmitter(rng,2**15,prm)
e,psd,o=link(tx['field'],prm,rng)
prm.f_offset=-11e9
codes=receiver_fe(e,prm,rng)
x=front_end(codes); fs=2*P.Rs
print('coarse FOE GHz', coarse_foe(x,fs)/1e9, 'true', 11)
cds=np.arange(0,4001,100)
m=cd_scan(x,fs,cds); print('coarse best',cds[np.argmin(m)])
c0=cds[np.argmin(m)]; cds2=np.arange(c0-100,c0+101,5); m2=cd_scan(x,fs,cds2); print('fine best',cds2[np.argmin(m2)],'true',17*120)
