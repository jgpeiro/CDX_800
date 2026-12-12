import numpy as np, json
from multiprocessing import Pool
from run import simulate
def f(a):
    k,kw=a
    r=simulate(**kw); return k, r['ber'], r['snr']
jobs=[]
for nt in [7,9,11,13,17,21,25]: jobs.append((('taps',nt),dict(osnr=24,dist_km=0,ntaps=nt)))
for mu in [(2e-3,1e-3),(1e-3,5e-4),(1e-3,2.5e-4),(1e-3,1e-4),(5e-4,1e-4)]: jobs.append((('mu',mu),dict(osnr=24,dist_km=0,mu_cma=mu[0],mu_rde=mu[1])))
for B in [8,16,32,64]: jobs.append((('B',B),dict(osnr=24,dist_km=0,B=B)))
for W in [6,12,24,48,96]: jobs.append((('W',W),dict(osnr=24,dist_km=0,W=W)))
with Pool(2) as p:
    for k,b,s in p.imap(f,jobs): print(k,'%.3e'%b,'%.2f'%s,flush=True)
