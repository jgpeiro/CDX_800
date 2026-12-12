import numpy as np
from multiprocessing import Pool
from run import simulate
def f(a):
    k,kw=a
    kw.setdefault('mu_rde',1e-4); kw.setdefault('osnr',24); kw.setdefault('dist_km',0)
    r=simulate(**kw); return k, r['ber'], r['snr']
jobs=[]
for nt in [9,13,17,25]: jobs.append((('taps',nt),dict(ntaps=nt)))
for mu in [5e-5,2e-5]: jobs.append((('mu',mu),dict(mu_rde=mu)))
for W in [12,48]: jobs.append((('W',W),dict(W=W)))
for o in [20,30,40,60]: jobs.append((('osnr',o),dict(osnr=o)))
jobs.append((('noise-free',0),dict(osnr=None)))
with Pool(2) as p:
    for k,b,s in p.imap(f,jobs): print(k,'%.3e'%b,'%.2f'%s,flush=True)
