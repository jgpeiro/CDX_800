import subprocess
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 8.5, 'font.family': 'DejaVu Sans', 'axes.grid': True, 'grid.color': '0.88',
                     'grid.linewidth': 0.5, 'axes.spines.top': False, 'axes.spines.right': False,
                     'lines.linewidth': 1.4, 'svg.fonttype': 'path', 'figure.dpi': 100})
C = ['#534AB7', '#D85A30', '#1D9E75', '#BA7517', '#378ADD', '#993556', '#5F5E5A']

def save(fig, name):
    fig.tight_layout()
    fig.savefig(f'figs/{name}.svg')
    plt.close(fig)
    subprocess.run(['rsvg-convert', '-f', 'pdf', '-o', f'figs/{name}.pdf', f'figs/{name}.svg'], check=True)
    subprocess.run(['rsvg-convert', '-w', '1300', '-o', f'figs/{name}.png', f'figs/{name}.svg'], check=True)
