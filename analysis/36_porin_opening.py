"""Opening of OmpK36 with one (6RD3) and two (6RCP) copies of the six bases, as the area seen through each pore along the
threefold axis (Fig. 8a). First run: PORE_OUT=<folder> python figures/render_structures.py pore_copies   (needs PyMOL)
then: python analysis/36_porin_opening.py <folder>"""
import sys, json, os, numpy as np
from PIL import Image
from scipy import ndimage as nd
D = sys.argv[1]; name = {'wt': 'one copy (6RD3)', 'gd': 'two copies (6RCP)'}; print('state,chain,open_area_A2,radius_of_largest_circle_A')
for o, ch, f, px in json.load(open(os.path.join(D, 'pore_copies.json'))):
    hole = np.asarray(Image.open(os.path.join(D, os.path.basename(f))))[..., 3] < 128; lab, k = nd.label(hole)
    edge = set(np.r_[lab[0], lab[-1], lab[:, 0], lab[:, -1]]); a, i = max(((lab == j).sum() * px * px, j) for j in range(1, k + 1) if j not in edge)
    print(f'{name[o]},{ch},{a:.1f},{nd.distance_transform_edt(lab == i).max() * px:.2f}')
