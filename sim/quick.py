import numpy as np, time
from link import *
from dsp import *
rng=np.random.default_rng(1)
t0=time.time()
N=2**15
tx=transmitter(rng,N)
e=tx['field']
L=0
if 1:
    e,psd,osnr_link=link(e,P,rng,nl=True); L=P.span_km*P.n_spans*1e3
    print('link OSNR',osnr_link)
# load to target OSNR 26 dB
fs=P.sps*P.Rs
codes=receiver_fe(e,P,rng)
print('tx+ch+fe',time.time()-t0)
x=front_end(codes)
x=cdc_overlap_save(x,L)
y,h=mimo_cma_rde(x,13,1e-3,5e-4,8000,R_CMA,R_RDE)
y=y/np.sqrt(np.mean(np.abs(y[:,10000:])**2))
y2,df=foe_4th(y[:,10000:])
print('df*Ts',df, 'expected', P.f_offset/P.Rs)
yc=np.zeros_like(y2)
for p in range(2): yc[p],_=bps(y2[p],32,24)
idx=hard_idx(yc)
ber,perm,dly,nb=align_ber(idx,tx['bits'])
snr,_=snr_genie(yc,tx['sym'],perm)
print('BER',ber,'SNR',snr,'bits',nb,perm,dly,'time',time.time()-t0)
