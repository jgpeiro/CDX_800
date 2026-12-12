import numpy as np, json, sys
from multiprocessing import Pool
from run import simulate
def f(a):
    name,x,kw=a
    r=simulate(**kw); r.pop('sig',None); return name,x,r
def go(jobs,fn):
    res={}
    with Pool(2) as p:
        for name,x,r in p.imap(f,jobs):
            res.setdefault(name,[]).append(dict(x=x,**r)); print(name,x,'%.3e %.2f'%(r['ber'],r['snr']),flush=True)
    json.dump(res,open(fn,'w'),indent=1)
which=sys.argv[1]
if which=='osnr':
    J=[('b2b',o,dict(osnr=o,dist_km=0,nsym=2**17)) for o in range(16,35)]
    go(J,'../data/sw_osnr_b2b.json')
if which=='launch':
    J=[('wdm5',L,dict(dist_km=120,nch=5,launch=L,nsym=2**15)) for L in range(-6,13,2)]
    J+=[('1ch',L,dict(dist_km=120,nch=1,launch=L,nsym=2**15)) for L in range(-6,13,2)]
    go(J,'../data/sw_launch.json')
if which=='osnr120':
    J=[('wdm5_120km',o,dict(osnr=o,dist_km=120,nch=5,launch=4,nsym=2**16)) for o in range(21,33)]
    go(J,'../data/sw_osnr_120.json')
if which=='tol':
    J=[('cd',c,dict(osnr=26,dist_km=0,extra_cd_psnm=c)) for c in [-200,-100,-50,-20,0,20,50,100,200]]
    J+=[('dgd',d,dict(osnr=26,dist_km=0,dgd_ps=d)) for d in [0,2,4,6,8,10,12]]
    J+=[('fo',f,dict(osnr=26,dist_km=0,prm_over=dict(f_offset=f*1e9))) for f in [-12,-8,-4,0,4,8,12]]
    J+=[('lw',l,dict(osnr=26,dist_km=0,prm_over=dict(linewidth_tx=l*1e3,linewidth_lo=l*1e3))) for l in [10,100,300,1000,3000]]
    go(J,'../data/sw_tol.json')
if which=='abl':
    base=dict(osnr=24,dist_km=0,nsym=2**17)
    J=[('abl','baseline',dict(base))]
    J+=[('abl','no TX pre-emphasis',dict(base,pre_emph=False))]
    J+=[('abl','DAC/ADC ENOB 5.0',dict(base,prm_over=dict(dac_enob=5.0,adc_enob=5.0)))]
    J+=[('abl','DAC/ADC ENOB 7.0',dict(base,prm_over=dict(dac_enob=7.0,adc_enob=7.0)))]
    J+=[('abl','hybrid error 5 deg',dict(base,prm_over=dict(hyb_phase_err_deg=5.0)))]
    J+=[('abl','hybrid error 0 deg',dict(base,prm_over=dict(hyb_phase_err_deg=0.0,hyb_imbalance_db=0)))]
    J+=[('abl','TX BW 40 GHz',dict(base,prm_over=dict(tx_bw=40e9)))]
    J+=[('abl','RX BW 40 GHz',dict(base,prm_over=dict(rx_bw=40e9)))]
    J+=[('abl','MIMO 5 taps',dict(base,ntaps=5))]
    J+=[('abl','MIMO 13 taps',dict(base,ntaps=13))]
    J+=[('abl','BPS B=16',dict(base,B=16))]
    J+=[('abl','BPS B=16, W=16',dict(base,B=16,W=16))]
    go(J,'../data/sw_abl.json')
if which=='fo':
    J=[('fo',f,dict(osnr=26,dist_km=0,prm_over=dict(f_offset=f*1e9))) for f in [-25,-20,-15,-10,-5,0,5,10,15,20,25]]
    go(J,'../data/sw_fo.json')
