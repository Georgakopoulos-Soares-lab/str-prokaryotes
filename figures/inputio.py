"""Reads and writes the input tables of the figures as NumPy .npz archives, which hold plain arrays and no Python objects.

    from inputio import load, save
    data = load('figures/inputs/gene_screen_details.npz')

An archive holds arrays named a0, a1, ... and one JSON text, `structure`, that says how they form tables, lists and dictionaries.
load() gives pandas tables and ordinary Python objects. Every file is opened with allow_pickle=False, so opening one cannot run code.
To see what a file holds: python figures/inputio.py figures/inputs/gene_screen_details.npz
"""
import collections, io, json, sys, zipfile
import numpy as np, pandas as pd


def _pack(o, arrays):
    def put(a):
        arrays.append(np.asarray(a)); return len(arrays) - 1
    def column(s):
        d = s.dtype
        if isinstance(d, pd.CategoricalDtype): return {"category": column(pd.Series(s.cat.categories)), "codes": put(s.cat.codes), "ordered": bool(d.ordered)}
        if isinstance(d, np.dtype) and d.kind in "biuf": return {"array": put(s.to_numpy())}
        kind = "object" if d == object else "str"; v = list(s)
        if all(isinstance(x, str) or (isinstance(x, float) and x != x) for x in v):      # text: distinct values and their codes
            codes, values = pd.factorize(pd.Series(v, dtype=object)); return {"text": put(np.array(values, dtype=str) if len(values) else np.zeros(0, "U1")), "codes": put(codes.astype(np.int32)), "dtype": kind}
        return {"values": [_pack(x, arrays) for x in v]}
    if isinstance(o, pd.DataFrame):
        ix = None if isinstance(o.index, pd.RangeIndex) else column(pd.Series(o.index))
        r = [o.index.start, o.index.stop, o.index.step] if ix is None else None
        return {"table": [column(o.iloc[:, i]) for i in range(o.shape[1])], "columns": [_pack(c, arrays) for c in o.columns], "index": ix, "range": r, "names": [o.index.name, o.columns.name]}
    if isinstance(o, pd.Series): return {"series": _pack(o.to_frame("x"), arrays), "name": _pack(o.name, arrays)}
    if isinstance(o, np.ndarray):
        if o.dtype == object: return {"objects": [_pack(x, arrays) for x in o.ravel()], "shape": list(o.shape)}
        return {"array": put(o)}
    if isinstance(o, dict): return {"dict": [[_pack(k, arrays), _pack(v, arrays)] for k, v in o.items()], "ordered": isinstance(o, collections.OrderedDict)}
    if isinstance(o, set): return {"set": [_pack(x, arrays) for x in sorted(o)]}
    if isinstance(o, tuple): return {"tuple": [_pack(x, arrays) for x in o]}
    if isinstance(o, list): return [_pack(x, arrays) for x in o]
    if isinstance(o, np.generic): return {"scalar": o.item(), "dtype": o.dtype.str}
    if o is None or isinstance(o, (bool, int, float, str)): return o
    raise TypeError(f"cannot store {type(o)}")


def _unpack(o, A):
    def column(c):
        if "category" in c: return pd.Series(pd.Categorical.from_codes(A(c["codes"]), column(c["category"]), ordered=c["ordered"]))
        if "array" in c: return pd.Series(A(c["array"]))
        if "text" in c:
            v = np.append(A(c["text"]).astype(object), np.nan)[A(c["codes"])]; return pd.Series(v, dtype=object if c["dtype"] == "object" else "str")
        return pd.Series([_unpack(x, A) for x in c["values"]], dtype=object)
    if isinstance(o, list): return [_unpack(x, A) for x in o]
    if not isinstance(o, dict): return o
    if "table" in o:
        n = [_unpack(c, A) for c in o["columns"]]; cols = [column(c) for c in o["table"]]
        ix = pd.RangeIndex(*o["range"]) if o["index"] is None else pd.Index(column(o["index"]))
        t = pd.concat(cols, axis=1) if cols else pd.DataFrame(index=range(len(ix))); t.columns = pd.Index(n); t.index = ix; t.index.name, t.columns.name = o["names"]; return t
    if "series" in o: s = _unpack(o["series"], A)["x"]; s.name = _unpack(o["name"], A); return s
    if "array" in o: return A(o["array"])
    if "objects" in o: a = np.empty(len(o["objects"]), object); a[:] = [_unpack(x, A) for x in o["objects"]]; return a.reshape(o["shape"])
    if "dict" in o: return (collections.OrderedDict if o["ordered"] else dict)((_unpack(k, A), _unpack(v, A)) for k, v in o["dict"])
    if "set" in o: return {_unpack(x, A) for x in o["set"]}
    if "tuple" in o: return tuple(_unpack(x, A) for x in o["tuple"])
    return np.dtype(o["dtype"]).type(o["scalar"])


def save(obj, path):
    """writes obj to path (.npz); the same content always gives the same file"""
    arrays = []; s = json.dumps(_pack(obj, arrays), ensure_ascii=False)
    with zipfile.ZipFile(path, "w") as z:
        for name, a in [("structure", np.array(s))] + [(f"a{i}", a) for i, a in enumerate(arrays)]:
            b = io.BytesIO(); np.lib.format.write_array(b, a, allow_pickle=False)
            i = zipfile.ZipInfo(name + ".npy", (2027, 1, 1, 0, 0, 0)); i.external_attr = 0o644 << 16; z.writestr(i, b.getvalue(), zipfile.ZIP_DEFLATED, 9)


def load(path):
    with np.load(path, allow_pickle=False) as z:
        return _unpack(json.loads(str(z["structure"])), lambda i: z[f"a{i}"])


def describe(o, name="", depth=0):
    pad = "  " * depth
    if isinstance(o, pd.DataFrame): print(f"{pad}{name}: table, {len(o)} rows; columns {', '.join(map(str, o.columns))}")
    elif isinstance(o, np.ndarray): print(f"{pad}{name}: array {o.shape} {o.dtype}")
    elif isinstance(o, dict) and depth < 2:
        print(f"{pad}{name}: dictionary"); [describe(v, str(k), depth + 1) for k, v in o.items()]
    elif isinstance(o, (list, tuple)) and depth < 2 and len(o) < 15 and any(isinstance(x, (pd.DataFrame, np.ndarray, dict)) for x in o):
        print(f"{pad}{name}: {type(o).__name__}"); [describe(v, str(i), depth + 1) for i, v in enumerate(o)]
    else: print(f"{pad}{name}: {type(o).__name__}" + (f" of {len(o)}" if hasattr(o, "__len__") and not isinstance(o, str) else f" {o}"))


if __name__ == "__main__":
    for p in sys.argv[1:]: describe(load(p), p)
