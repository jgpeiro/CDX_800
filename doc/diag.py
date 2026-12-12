"""Tiny SVG diagram helper for the design document (hand-authored diagrams)."""
import html

PAL = {
    'dsp':  ('#EEEDFE', '#534AB7', '#26215C'),
    'opt':  ('#E1F5EE', '#0F6E56', '#04342C'),
    'ana':  ('#FAEEDA', '#854F0B', '#412402'),
    'gray': ('#F1EFE8', '#5F5E5A', '#2C2C2A'),
    'red':  ('#FCEBEB', '#A32D2D', '#501313'),
    'blue': ('#E6F1FB', '#185FA5', '#042C53'),
}


class D:
    def __init__(self, w, h):
        self.w, self.h = w, h
        self.el = []

    def box(self, x, y, w, h, title, sub=None, kind='gray', rx=6, fs=13, dashed=False):
        f, s, t = PAL[kind]
        da = ' stroke-dasharray="5 4"' if dashed else ''
        self.el.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{f}" stroke="{s}" stroke-width="1"{da}/>')
        if sub:
            self.text(x + w / 2, y + h / 2 - 8, title, fs, t, bold=True)
            subs = sub if isinstance(sub, list) else [sub]
            for i, sline in enumerate(subs):
                self.text(x + w / 2, y + h / 2 + 9 + 14 * i, sline, fs - 2.5, s)
        else:
            self.text(x + w / 2, y + h / 2, title, fs, t, bold=True)

    def region(self, x, y, w, h, label, kind='gray'):
        f, s, t = PAL[kind]
        self.el.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="10" fill="none" stroke="{s}" stroke-width="1" stroke-dasharray="6 4"/>')
        self.el.append(f'<text x="{x + 10}" y="{y + 18}" font-size="12.5" font-weight="bold" fill="{t}" font-family="Helvetica, Arial, sans-serif">{html.escape(label)}</text>')

    def text(self, x, y, s, fs=12, color='#2C2C2A', bold=False, anchor='middle', italic=False):
        fw = 'bold' if bold else 'normal'
        st = ' font-style="italic"' if italic else ''
        self.el.append(f'<text x="{x}" y="{y}" font-size="{fs}" font-weight="{fw}" fill="{color}" text-anchor="{anchor}" '
                       f'dominant-baseline="central" font-family="Helvetica, Arial, sans-serif"{st}>{html.escape(s)}</text>')

    def arrow(self, pts, color='#5F5E5A', width=1.3, label=None, lpos=None, dashed=False, head=True):
        d = 'M ' + ' L '.join(f'{x} {y}' for x, y in pts)
        da = ' stroke-dasharray="5 4"' if dashed else ''
        mk = ' marker-end="url(#ah)"' if head else ''
        self.el.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}{mk}/>')
        if label:
            lx, ly = lpos if lpos else ((pts[0][0] + pts[-1][0]) / 2, (pts[0][1] + pts[-1][1]) / 2 - 9)
            self.text(lx, ly, label, 10.5, '#444441')

    def svg(self):
        head = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{self.w}" height="{self.h}" viewBox="0 0 {self.w} {self.h}">'
                '<defs><marker id="ah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">'
                '<path d="M1 1 L9 5 L1 9 z" fill="#5F5E5A"/></marker></defs>'
                f'<rect width="{self.w}" height="{self.h}" fill="white"/>')
        return head + ''.join(self.el) + '</svg>'

    def save(self, path):
        open(path, 'w').write(self.svg())
