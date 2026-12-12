import numpy as np
from multiprocessing import Pool
from run import simulate
def f(a):
    k,kw=a
    kw.setdefault('mu_rde',1e-4); kw.setdefault('osnr',24); kw.setdefault('dist_km',0)
    r=simulate(**kw); return k, r['ber'], r['snr']
jobs=[]
for nt in [5,7,9,11,13,17]: jobs.append((('taps',nt),dict(ntaps=nt)))
for mu in [3e-4,1e-4,3e-5]: jobs.append((('mu',mu),dict(mu_rde=mu)))
for B in [16,32,64]: jobs.append((('B',B),dict(B=B)))
for W in [12,24,48,64]: jobs.append((('W',W),dict(W=W)))
for o in [40,60]: jobs.append((('osnr',o),dict(osnr=o)))
with Pool(2) as p:
    for k,b,s in p.imap(f,jobs): print(k,'%.3e'%b,'%.2f'%s,flush=True)
