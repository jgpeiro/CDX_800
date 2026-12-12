import numpy as np
from run import *
from cdest import *
for fo in [-11e9,-7e9,0,3e9,12e9]:
    rng=np.random.default_rng(5)
    prm=type('Pc',(P,),{}); prm.f_offset=fo
    tx=transmitter(rng,2**15,prm)
    e,psd,o=link(tx['field'],prm,rng)
    x=front_end(receiver_fe(e,prm,rng))
    print(fo/1e9, coarse_foe_4th(x,2*P.Rs,120e3)/1e9)
