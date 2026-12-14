import json, sys, time
import numpy as np
import spekpy
import spekpy.SpekAniso as aniso_mod

_init = aniso_mod.SpekAniso.__init__


def _classical_init(self, target, shape, diffuse, brsrc, *args, **kw):
    _init(self, target, shape, diffuse, "classical", *args, **kw)


aniso_mod.SpekAniso.__init__ = _classical_init


def build(c):
    g = c.get("geometry") or {}
    s = spekpy.Spek(kvp=c["kvp"], th=c["th"], dk=c["dk"], physics=c["physics"], mu_data_source="pene",
                    targ=c["targ"], trans=c.get("trans", False), thick=c.get("thick"), **g)
    s.multi_filter([tuple(f) for f in c["filters"]])
    return s


def run(c):
    t0 = time.perf_counter()
    s = build(c)
    k, spk = s.get_spectrum()
    out = dict(id=c["id"], k=list(map(float, k)), spk=list(map(float, spk)),
               flu=float(s.get_flu()), kerma=float(s.get_kerma()), emean=float(s.get_emean()))
    if c["hvl"]:
        out["hvl1_al"] = float(s.get_hvl1("Al"))
        out["hvl2_al"] = float(s.get_hvl2("Al"))
        out["hvl1_cu"] = float(s.get_hvl1("Cu"))
    out["seconds"] = time.perf_counter() - t0
    return out


if __name__ == "__main__":
    cases = json.load(open(sys.argv[1]))
    res = []
    for c in cases:
        r = run(c)
        print(c["id"], f"{r['seconds']:.2f}s", file=sys.stderr)
        res.append(r)
    json.dump(dict(numpy=np.__version__, spekpy="2.5.4", results=res), open(sys.argv[2], "w"))
