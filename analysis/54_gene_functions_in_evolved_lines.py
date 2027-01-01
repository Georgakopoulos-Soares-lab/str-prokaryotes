"""Functional categories of the genes whose repeats changed in evolved E. coli (Supplementary Data 13, sheet Categories), and the source of the categories

A complete program: python 54_gene_functions_in_evolved_lines.py [folder 3_Supplementary_Data] [cog-24.def.tab]
1. Recomputes the sheet Categories from the sheet Genes: repeat changes in the genes of each COG category against the number expected
   from the repeats in these genes, compared with all other genes that have a category.
2. Rebuilds the category of each gene from the COG definitions of NCBI, matched by gene symbol. The file is downloaded unless it is given.
   During the analysis, categories came from a table of an earlier study by the authors, which had taken them from COG.
"""
import io, os, re, sys, urllib.request
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
D = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.environ.get("STR_DATA") or os.path.join(HERE, "..", "..", "STR_prokaryotes_data"), "3_Supplementary_Data")
URL = "https://ftp.ncbi.nlm.nih.gov/pub/COG/COG2024/data/cog-24.def.tab"
x = pd.read_excel(D + "/Supplementary_Data_13_evolution.xlsx", sheet_name=["Genes", "Categories"], keep_default_na=False, na_values=[""]); G, C = x["Genes"], x["Categories"]


def categories(G, column):
    c = G[column].fillna(""); m = c != ""; rows = []
    for k in sorted(set("".join(c))):
        a = c.str.contains(k)
        if a.sum() < 10: continue
        h, e, hr, er = G.tracts_changed[a].sum(), G.expected[a].sum(), G.tracts_changed[m & ~a].sum(), G.expected[m & ~a].sum()
        rows.append((k, int(h), e, h / e / (hr / er), stats.binomtest(int(h), int(h + hr), e / (e + er)).pvalue, int(a.sum())))
    r = pd.DataFrame(rows, columns="cat tracts_changed expected ratio p genes".split()); r["q"] = stats.false_discovery_control(r.p); return r.set_index("cat")


r = categories(G, "COG_category"); w = C.set_index("cat").loc[r.index]
print(r.sort_values("ratio").round(3).to_string())
print("\nlargest difference from the published sheet: changes %d, genes %d, ratio %.3f, p %.3f; smallest q %.2f" % ((r.tracts_changed - w.tracts_changed).abs().max(), (r.genes - w.genes).abs().max(), (r.ratio - w.ratio).abs().max(), (r.p - w.p).abs().max(), r.q.min()))
text = open(sys.argv[2], "rb").read() if len(sys.argv) > 2 else urllib.request.urlopen(URL, timeout=60).read()
d = pd.read_csv(io.StringIO(text.decode("latin1")), sep="\t", header=None, keep_default_na=False); symbol = {}
for c, s in zip(d[1], d[3]):
    for g in re.split(r"[/,; ]+", s):
        if g: symbol.setdefault(g.lower(), c)
G["COG_2024"] = G.gene.astype(str).str.lower().map(symbol); both = G.COG_category.notna() & G.COG_2024.notna()
print(f"\ngenes with a category: {G.COG_category.notna().sum()} in the published sheet, {G.COG_2024.notna().sum()} from COG 2024, {both.sum()} in both; the same category in {100 * (G.COG_category == G.COG_2024)[both].mean():.1f}%")
n = categories(G, "COG_2024"); print(f"with the categories of COG 2024, the smallest q is {n.q.min():.2f}")
