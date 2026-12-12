import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.image as mpimg
from plotstyle import save
fig, ax = plt.subplots(figsize=(11, 3.4))
ax.imshow(mpimg.imread('figs/lay_pic_top.png')); ax.axis('off')
save(fig, 'lay_pic')
fig = plt.figure(figsize=(11, 4.6))
a = fig.add_axes([0.0, 0.0, 0.40, 1.0]); a.imshow(mpimg.imread('figs/lay_rx.png')); a.axis('off'); a.set_title('(a) receiver', fontsize=9)
b = fig.add_axes([0.41, 0.0, 0.33, 1.0]); b.imshow(mpimg.imread('figs/lay_iq_start.png')); b.axis('off'); b.set_title('(b) IQ modulator input', fontsize=9)
c = fig.add_axes([0.75, 0.3, 0.25, 0.4]); c.imshow(mpimg.imread('figs/lay_laser.png')); c.axis('off'); c.set_title('(c) Vernier laser cavity', fontsize=9)
fig.savefig('figs/lay_details.svg', dpi=200); 
import subprocess
subprocess.run(['rsvg-convert','-f','pdf','-o','figs/lay_details.pdf','figs/lay_details.svg'])
subprocess.run(['rsvg-convert','-w','1300','-o','figs/lay_details.png','figs/lay_details.svg'])
