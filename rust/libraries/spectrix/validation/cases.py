import json, sys

FILTERS = {
    "2.5Al": [["Al", 2.5]],
    "3Al+0.1Cu": [["Al", 3.0], ["Cu", 0.1]],
    "0.8Be+2.5Al+0.2Cu": [["Be", 0.8], ["Al", 2.5], ["Cu", 0.2]],
}
KVPS = [50, 70, 80, 90, 100, 110, 120, 125, 150]
PRESETS = [f"{lab}_IEC_{q}{n}" for lab in ("PTB", "SSM") for q in ("RQR", "RQA") for n in range(2, 11)]


def cases(preset_names):
    out = []
    for kvp in KVPS:
        for fname, flist in FILTERS.items():
            for physics in ("casim", "classical"):
                out.append(dict(id=f"W{kvp}_{fname}_{physics}", targ="W", kvp=kvp, th=12.0, dk=0.5,
                                physics=physics, filters=flist, preset=None, hvl=True))
    for name, st in preset_names:
        mp, sp = st["model_parameters"], st["spectrum_parameters"]
        flist = [f for f in st["filters"] if not f[0].startswith("Air")]
        out.append(dict(id=f"{name}_casim", targ="W", kvp=mp["kvp"], th=mp["th"], dk=mp["dk"],
                        physics="casim", filters=flist, preset=name, hvl=True,
                        geometry=dict(x=sp["x"], y=sp["y"], z=sp["z"], mas=sp["mas"], brem=sp["brem"],
                                      char=sp["char"], obli=sp["obli"]),
                        reference_values=st.get("reference_values"),
                        dropped=[f for f in st["filters"] if f[0].startswith("Air")]))
    for physics in ("kqp", "sim", "uni", "diff"):
        out.append(dict(id=f"W100_2.5Al_{physics}", targ="W", kvp=100, th=12.0, dk=0.5,
                        physics=physics, filters=FILTERS["2.5Al"], preset=None, hvl=True))
    out.append(dict(id="W80_dk0.2_casim", targ="W", kvp=80, th=16.0, dk=0.2, physics="casim",
                    filters=FILTERS["2.5Al"], preset=None, hvl=True))
    out.append(dict(id="Mo30_0.03Mo_casim", targ="Mo", kvp=30, th=12.0, dk=0.5, physics="casim",
                    filters=[["Mo", 0.03]], preset=None, hvl=True))
    out.append(dict(id="W100_trans5um_kqp", targ="W", kvp=100, th=-90.0, dk=0.5, physics="kqp",
                    filters=[["Be", 0.25]], preset=None, hvl=True, trans=True, thick=5.0))
    return out


if __name__ == "__main__":
    import os
    state_dir = sys.argv[1]
    names = [(p, json.load(open(os.path.join(state_dir, p + ".state")))) for p in PRESETS
             if os.path.isfile(os.path.join(state_dir, p + ".state"))]
    json.dump(cases(names), open(sys.argv[2], "w"), indent=1)
