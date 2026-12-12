import numpy as np
from multiprocessing import Pool
import run, dsp
def f(a):
    name,nb=a
    if name=='block':
        orig=dsp.bps
        def bb(y,B,W): return dsp.bps_block(y,B,nb)
        run.bps=bb
    r=run.simulate(osnr=24,dist_km=0,B=16,W=nb//2)
    return name,nb,r['ber'],r['snr']
J=[('slide',32),('block',16),('block',32),('block',64)]
with Pool(2) as p:
    for r in p.imap(f,J): print(r)
