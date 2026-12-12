"""Render GDS layouts to PNG with the KLayout Python API (headless LayoutView)."""
import sys
import klayout.lay as lay
import klayout.db as db


def render(gds, png, w=1800, h=900, lyp=None, box=None, bg='#ffffff', hide=(), title=None, max_depth=20):
    lv = lay.LayoutView()
    lv.set_config('background-color', bg)
    lv.set_config('grid-visible', 'false')
    lv.set_config('text-visible', 'false')
    lv.load_layout(gds, True)
    if lyp:
        lv.load_layer_props(lyp)
    lv.max_hier()
    lv.set_config('default-max-hier-levels', str(max_depth))
    if hide:
        it = lv.begin_layers()
        while not it.at_end():
            p = it.current()
            if (p.source_layer, p.source_datatype) in hide:
                p.visible = False
                lv.set_layer_properties(it, p)
            it.next()
    if box:
        lv.zoom_box(db.DBox(*box))
    else:
        lv.zoom_fit()
    lv.save_image(png, w, h)


if __name__ == '__main__':
    render(*sys.argv[1:3])
