import sys, klayout.db as db
PL='/opt/orfs/flow/platforms/ihp-sg13g2'
ly=db.Layout(); opt=db.LoadLayoutOptions(); c=opt.lefdef_config
c.lef_files=[f'{PL}/lef/sg13g2_tech.lef', f'{PL}/lef/sg13g2_stdcell.lef']; c.map_file=f'{PL}/sg13g2.map'
c.produce_cell_outlines=True; c.cell_outline_layer='OUTLINE (235/0)'
c.produce_routing=True; c.produce_special_routing=True
ly.read(sys.argv[1], opt); ly.write(sys.argv[2]); print('ok', ly.top_cell().dbbox())
