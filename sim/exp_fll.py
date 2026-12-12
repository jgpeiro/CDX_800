import sys, fx
from run_fx import *
g=int(sys.argv[1]); fx.FLL_G=g
print(g, simulate_fx(osnr=24,nsym=2**17)['ber'], simulate_fx(osnr=24,nsym=2**17,prm_over=dict(f_offset=1.2e9+30e6))['ber'])
