import json, verify_core, verify_cdc, verify_top
R = {}
R['cdc'] = [verify_cdc.run(osnr=26, dist=120, nsym=2**13, gap=0, seed=4, pol=0, tag='c0'),
            verify_cdc.run(osnr=24, dist=120, nsym=2**13, gap=30, seed=5, pol=1, tag='c1'),
            verify_cdc.run(osnr=26, dist=0, nsym=2**13, gap=10, seed=6, pol=0, tag='c2')]
R['core'] = [verify_core.run(osnr=26, dist=0, nsym=2**15, gap=0, seed=3, tag='k0'),
             verify_core.run(osnr=24, dist=0, nsym=2**15, gap=35, seed=7, tag='k1'),
             verify_core.run(osnr=26, dist=120, nsym=2**15, gap=10, seed=9, tag='k2')]
R['top'] = [verify_top.run(osnr=o, dist=120, nsym=2**16, seed=20 + o, tag=f'top_{o}') for o in [24, 26, 28]]
for k in R:
    for r in R[k]:
        for kk, v in list(r.items()):
            if hasattr(v, 'item'): r[kk] = v.item()
json.dump(R, open('../data/verify_all.json', 'w'), indent=1, default=str)
json.dump(R['top'], open('../data/verify_top.json', 'w'), indent=1, default=str)
print('DONE')
