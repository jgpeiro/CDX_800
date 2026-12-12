import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.image as mpimg, subprocess
def mk(name, panels, titles, size):
    fig, ax = plt.subplots(1, len(panels), figsize=size)
    ax = ax if len(panels) > 1 else [ax]
    for a, p, t in zip(ax, panels, titles):
        a.imshow(mpimg.imread(p)); a.axis('off'); a.set_title(t, fontsize=9)
    fig.tight_layout(); fig.savefig(f'figs/{name}.svg', dpi=220); plt.close(fig)
    subprocess.run(['rsvg-convert','-f','pdf','-o',f'figs/{name}.pdf',f'figs/{name}.svg'])
mk('pd_block', ['figs/pd_blk_full.png','figs/pd_blk_zoom.png'], ['(a) routed out_engine, 494 x 494 um, 0 DRC','(b) 40 x 40 um detail: cells, Metal2-5 routing'], (11,5.4))
mk('pd_core_place', ['figs/pd_core_place.png'], ['rx_core placed (2.6 x 2.6 mm), cell outlines + PDN'], (6,6))
