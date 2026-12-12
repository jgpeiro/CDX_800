import numpy as np, sys
import fx
from run_fx import *
mode=sys.argv[1]
if mode=='xw12': fx.XW=12; fx.OUT_SH=2
if mode=='xw11': fx.XW=11; fx.OUT_SH=3
r=[simulate_fx(osnr=24,seed=s,nsym=2**17)['ber'] for s in [1]]
print(mode, r)
