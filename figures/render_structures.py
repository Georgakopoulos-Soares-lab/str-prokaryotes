# Ray-traced protein pictures of Figs. 7 and 8. Needs PyMOL (pip install pymol-open-source-whl); the figure scripts only
# read the finished pictures in inputs/struct, so this is needed only to change a view or a colour.
# python render_structures.py [name ...]; with 'pore_copies' it writes the pictures from which analysis/36 measures the porin.
# Structures: PDB 6RD3 and 6RCP (OmpK36), 3W9I (MexB), 3LHQ (AcrR dimer of Salmonella, used to place two copies of the
# model); AlphaFold models Q9I527 (PirA), P38107 (MucA), Q5F724 (MtrC) and A0A0H3GKK9 (AcrR of K. pneumoniae); for Figs. 5 and 6, models of five
# proteins with repeats and PDB 4NB5 (Rv0678); for Fig. 3, PDB 2GSC.
import os, sys, numpy as np, pymol2
from PIL import Image
H = os.path.dirname(os.path.abspath(__file__)); S = H + '/inputs/struct'; ONLY = sys.argv[1:]
KEEP, LOST, PALE, REP, SIDE = '#8F86C9', '#EE9CA1', '#D8D5E2', '#1A1A1A', '#3B2F63'
P = pymol2.PyMOL(); P.start(); c = P.cmd
hexc = lambda h: '0x' + h[1:]

def base():
    c.reinitialize(); c.feedback('disable', 'all', 'everything')
    for k, v in dict(ray_opaque_background=0, antialias=1, max_threads=2, hash_max=180, ray_trace_mode=1, ray_trace_gain=.06, ray_trace_disco_factor=1, ambient=.42, direct=.35,
                     reflect=.45, specular=.12, shininess=20, ray_shadows=0, light_count=4, cartoon_fancy_helices=1, cartoon_highlight_color=-1, cartoon_loop_radius=.32,
                     cartoon_oval_length=1.25, cartoon_oval_width=.25, cartoon_rect_length=1.45, cartoon_rect_width=.32, cartoon_smooth_loops=1, cartoon_sampling=10,
                     orthoscopic=1, depth_cue=0, surface_quality=1, fetch_host='none', auto_show_nonbonded=0, valence=0).items():
        try: c.set(k, v)
        except Exception: pass
    c.bg_color('white'); c.set('ray_trace_color', '0x3A3548')

def look(axis, up=None, about=None):
    """turn the scene so that `axis` points at the viewer and `up` points upwards"""
    z = np.asarray(axis, float); z /= np.linalg.norm(z)
    u = np.asarray(up if up is not None else ([0, 1, 0] if abs(z[1]) < .9 else [1, 0, 0]), float); y = u - (u @ z) * z; y /= np.linalg.norm(y); x = np.cross(y, z)
    v = list(c.get_view()); v[:9] = [x[0], y[0], z[0], x[1], y[1], z[1], x[2], y[2], z[2]]; c.set_view(v)

def shoot(name, w=1500, h=1500, sel='all', buf=0, trim=True):
    c.zoom(sel, buf, complete=1); c.ray(w, h); f = f'{S}/{name}.png'; c.png(f, dpi=600); im = Image.open(f).convert('RGBA')
    if trim: im = im.crop(im.getchannel('A').getbbox())
    im.save(f, optimize=True); print(name, im.size)

com = lambda s: np.array(c.centerofmass(s))
xyz = lambda s: np.array([a.coord for a in c.get_model(s).atom])

def parts(o, keep, rep, last):
    """kept part, repeat, and part that is changed or missing after the frameshift"""
    c.color(hexc(LOST), o); c.color(hexc(KEEP), f'{o} and resi 1-{keep}'); c.color(hexc(REP), f'{o} and resi {rep}')
    c.show('spheres', f'{o} and name CA and resi {rep}'); c.set('sphere_scale', .95, o)

def trimer_axis(o, chains):
    a, b, d = (com(f'{o} and chain {k} and polymer') for k in chains); n = np.cross(b - a, d - a); return n / np.linalg.norm(n)

def want(n): return not ONLY or n in ONLY

L3 = {'wt': '110-116', 'gd': '110-118'}; TRI = {'wt': 'ABC', 'gd': 'ABF'}; F = {'wt': '6rd3', 'gd': '6rcp'}
def porin(o):
    c.load(f'{S}/{F[o]}.pdb.gz', o); n = trimer_axis(o, TRI[o])
    # loops of the outside face lie opposite to the short turns; the first residue faces the periplasm
    if (com(f'{o} and chain A and name CA and resi 0-3+340-350') - com(f'{o} and chain A and polymer')) @ n > 0: n = -n
    return n
if want('ompK36_trimer'):
    base(); n = porin('wt'); c.hide('everything'); c.show('cartoon', 'wt and polymer'); c.color(hexc(PALE), 'wt'); c.color(hexc(KEEP), 'wt and chain A'); L = 'wt and resi 106-128'
    c.color(hexc('#E35D6A'), L); look(n + .0, com('wt and chain A and polymer') - com('wt and polymer')); shoot('ompK36_trimer', sel='wt and polymer')
if want('pore'):   # both states in exactly the same view, cut open just above loop 3; the open area is what can be seen through
    base(); c.load(f'{S}/6rd3.pdb.gz', 'wt'); n = porin('wt'); c.load(f'{S}/6rcp.pdb.gz', 'gd'); r = c.super('gd and chain A and name CA', 'wt and chain A and name CA', object='al'); print('6RCP on 6RD3: rmsd', round(r[0], 2), 'over', r[1], 'CA')
    up = com('wt and chain A and polymer') - com('wt and polymer'); c.hide('everything'); c.set('ray_interior_color', '0xB9B2D8')
    for o in ('wt', 'gd'):
        c.create('m_' + o, f'{o} and chain A and polymer'); c.color(hexc(PALE), 'm_' + o); c.color(hexc('#E35D6A'), f'm_{o} and resi {L3[o]}')
    look(n, up); q = com('m_wt and resi 110-116 and name CA'); bar = com('m_wt'); c.zoom('m_wt', 0, complete=1); c.origin('m_wt'); v = list(c.get_view()); dist = -v[11]; v[15] = dist - (q - bar) @ n - 7; v[16] = dist + 60; v[17] = 20.0; N = 1500; px = 2 * dist * np.tan(np.radians(10)) / N
    for o in ('wt', 'gd'):
        c.hide('everything'); c.show('surface', 'm_' + o); c.set_view(v); c.ray(N, N); f = f'{S}/pore_{o}.png'; c.png(f, dpi=600); im = Image.open(f).convert('RGBA'); im.save(f, optimize=True)
    import json; json.dump({'angstrom_per_pixel': px, 'pixels': N}, open(S + '/pore_scale.json', 'w'))
if want('pore_copies'):   # the same measure in every copy of the porin, small pictures only for counting
    import json, tempfile; N = 700; out = []; TD = os.environ.get('PORE_OUT', tempfile.gettempdir())
    for o in ('wt', 'gd'):
        base(); n = porin(o); c.set('ray_trace_mode', 0)
        for ch in TRI[o]:
            c.hide('everything'); c.delete('m'); c.create('m', f'{o} and chain {ch} and polymer'); c.show('surface', 'm'); look(n, com(f'{o} and chain {ch} and polymer') - com(f'{o} and polymer')); c.zoom('m', 0, complete=1); c.origin('m')
            v = list(c.get_view()); dist = -v[11]; v[15] = dist - (com(f'm and resi 110-116 and name CA') - com('m')) @ n - 7; v[16] = dist + 60; v[17] = 20.0; c.set_view(v); c.ray(N, N); f = f'{TD}/pore_{o}_{ch}.png'; c.png(f); out.append((o, ch, f, 2 * dist * np.tan(np.radians(10)) / N))
    json.dump(out, open(TD + '/pore_copies.json', 'w')); print(out)
if want('mexB'):
    base(); c.load(f'{S}/3w9i.pdb.gz', 'o'); n = trimer_axis('o', 'ABC')
    if (com('o and chain A and name CA and resi 40-320') - com('o and chain A and name CA and resi 340-560')) @ n < 0: n = -n
    c.hide('everything'); c.show('cartoon', 'polymer'); c.color(hexc(PALE), 'o'); c.set('cartoon_transparency', .0); parts('(o and chain A)', 200, '199-200', 1046)
    side = com('o and chain A and polymer') - com('o and polymer'); side -= (side @ n) * n; look(side, n); shoot('mexB', 1500, 1700, 'polymer')
if want('pirA'):
    base(); c.load(f'{S}/AF-Q9I527.pdb.gz', 'o'); c.remove('b<60'); c.hide('everything'); c.show('cartoon'); parts('o', 425, '424-425', 742)
    m = [a for a in c.get_model('name CA').atom]; D = [np.subtract(m[i + 2].coord, m[i].coord) for i in range(len(m) - 2) if m[i].ss == m[i + 1].ss == m[i + 2].ss == 'S' and int(m[i + 2].resi) - int(m[i].resi) == 2 and int(m[i].resi) > 180]
    D = np.array([d / np.linalg.norm(d) for d in D]); n = np.linalg.eigh(D.T @ D)[1][:, -1]   # barrel axis: main direction of the strands
    if (com('name CA and resi 30-60') - com('name CA')) @ n > 0: n = -n
    q = com('resi 424-425 and name CA') - com('name CA'); look(q - (q @ n) * n, n); shoot('pirA', 1500, 1700)
def mono(name, f, keep, rep, last, keepres, spin=0):
    base(); c.load(f'{S}/{f}.pdb.gz', 'o'); c.remove(f'not resi {keepres}'); c.hide('everything'); c.show('cartoon'); parts('o', keep, rep, last)
    X = xyz('name CA'); X = X - X.mean(0); v = np.linalg.svd(X, full_matrices=False)[2]; a = np.radians(spin); look(np.cos(a) * v[2] + np.sin(a) * v[1], v[0]); shoot(name, 1200, 1700)
if want('mtrC'): mono('mtrC', 'AF-Q5F724', 114, '114-118', 412, '33-385')
if want('mucA'): mono('mucA', 'AF-P38107', 143, '142-144', 194, '1-194')
if want('acrR'):
    base(); c.load(f'{S}/3lhq.pdb.gz', 't')
    for k in 'AB':
        c.load(f'{S}/AF-A0A0H3GKK9.pdb.gz', 'm' + k); c.alter('m' + k, f'chain="{k}"'); r = c.super(f'm{k} and name CA', f't and chain {k} and name CA'); print('AcrR model on 3LHQ chain', k, 'rmsd', round(r[0], 2), 'over', r[1])
    c.delete('t'); c.remove('b<60'); c.hide('everything'); c.show('cartoon')
    for k in 'AB': parts('m' + k, 46, '45-47', 216)
    A, B = com('mA'), com('mB'); d = com('(mA or mB) and resi 30-50') - (A + B) / 2; x = B - A; n = np.cross(x, d); look(n, -d); shoot('acrR', 1700, 1300)
if want('ring'):   # five-copy ring of the TIGR02436 protein of Xanthomonas campestris (2GSC), Fig. 3
    base(); c.load(H + '/inputs/ncbi/fhb/pdb/2gsc_pent.pdb', 'o'); c.hide('everything'); c.show('cartoon'); ch = c.get_chains('o')
    for k, col in zip(ch, ('#3B2F63', '#8F86C9', '#C9C4E2', '#6A5FB0', '#ADA5D6')): c.color(hexc(col), f'chain {k}')
    X = np.array([com(f'chain {k}') for k in ch]); n = np.linalg.svd(X - X.mean(0))[2][2]; look(n); shoot('ring', 1300, 1300)
if want('rv0678'):   # Rv0678 dimer, residue numbers in 4NB5 are two higher than in the gene
    base(); c.load(f'{S}/4nb5.pdb.gz', 'o'); c.alter('o', 'resi=str(int(resi)-2)'); c.sort(); c.hide('everything'); c.show('cartoon'); parts('o', 64, '65-66', 165)
    A, B = com('o and chain A'), com('o and chain B'); x = B - A; X = xyz('name CA') - xyz('name CA').mean(0); v = np.linalg.svd(X, full_matrices=False)[2]; look(v[2], v[1]); shoot('rv0678', 1700, 1300)
FIVE = {'O26006': '193-197', 'Q5F8W9': '138-187', 'P44836': '25-74', 'Q5F602': '246-249', 'Q9I447': '162-175'}   # Fig. 5e: model and residues encoded by the repeat
for a, r in FIVE.items():
    if want('five') or a in ONLY:
        base(); c.load(f'{S}/AF-{a}.pdb.gz', 'o'); c.hide('everything'); c.show('cartoon'); c.color(hexc('#A9A2D2'), 'o'); c.color(hexc('#D3D1D8'), 'o and b<70'); lo = [int(k) for k in r.split('-')]
        c.create('tract', f'o and resi {lo[0]-1}-{lo[1]+1}'); c.set('cartoon_loop_radius', .95, 'tract'); c.set('cartoon_transparency', 0); c.show('cartoon', 'tract'); c.color(hexc('#E35D6A'), 'tract')
        X = xyz(f'o and name CA and (b>70 or resi {r})'); X = X - X.mean(0); v = np.linalg.svd(X, full_matrices=False)[2]; look(v[2], v[1]); c.remove(f'o and b<50 and not resi {max(1,lo[0]-3)}-{lo[1]+3}') if a == 'P44836' else None; shoot('five_' + a, 1500, 1100)
