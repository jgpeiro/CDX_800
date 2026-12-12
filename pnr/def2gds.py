"""Merge routed DEF with IHP SG13G2 standard-cell GDS into a final GDS (KLayout API)."""
import sys
import klayout.db as db

PL = '/opt/orfs/flow/platforms/ihp-sg13g2'


def def2gds(def_file, gds_out, top):
    ly = db.Layout()
    opt = db.LoadLayoutOptions()
    cfg = opt.lefdef_config
    cfg.lef_files = [f'{PL}/lef/sg13g2_tech.lef', f'{PL}/lef/sg13g2_stdcell.lef']
    cfg.map_file = f'{PL}/sg13g2.map'
    cfg.read_lef_with_def = True
    cfg.produce_cell_outlines = False
    ly.read(def_file, opt)
    # replace LEF abstracts by real cell layouts
    cells = db.Layout()
    cells.read(f'{PL}/gds/sg13g2_stdcell.gds')
    for ci in list(ly.each_cell()):
        name = ci.name
        src = cells.cell(name)
        if src is not None and name != top:
            ci.clear()
            ci.copy_tree(src)
    ly.write(gds_out)
    print('written', gds_out, 'cells', ly.cells())


if __name__ == '__main__':
    def2gds(sys.argv[1], sys.argv[2], sys.argv[3])
