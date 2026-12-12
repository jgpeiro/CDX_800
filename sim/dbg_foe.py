import numpy as np
from link import *
from dsp import *
for fo in [0, 1.2e9, -2e9]:
    rng=np.random.default_rng(2)
    P.f_offset=fo
    tx=transmitter(rng,2**14)
    codes=receiver_fe(tx['field'],P,rng)
    x=front_end(codes)
    y,h=mimo_cma_rde(x,13,1e-3,5e-4,6000,R_CMA,R_RDE)
    y=y[:,8000:]
    _,df=foe_4th(y)
    # direct on 1sps ideal: tx symbols * offset
    print(fo/P.Rs, df, 'tap center phase', np.angle(h[0,0,6]))
