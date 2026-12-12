"""Build docs/plants.js for the web toy from data/edited_data/mega_ds.csv.

Run from the repository root:  python3 docs/tools/build_data.py
Keeps the 563 cuttings that enter the survival model (known survival, ancestry,
watering, population, initial diameter, soil and inoculum). Growth values are
kept only for plants recorded alive, and SFF209's EMF score is dropped, as in
r_code/helpers/utilities_data_prep.R.
"""
import csv, json

SRC = "data/edited_data/mega_ds.csv"
OUT = "docs/plants.js"
NEED = ["alive_01_10_2021", "per_f", "moist", "pop", "og_drc_mm", "soil", "myco"]
EMF_COLS = ["root_alive", "dark_finger", "brown_bunch", "dark_thumb", "white_tip", "brown_tip", "dead_myco"]
CLASS = {"NAR": "Narrowleaf", "BCN": "Backcross narrowleaf", "F1H": "F1 hybrid",
         "BCF": "Backcross Fremont", "FRE": "Fremont"}
MYCO = {"None (Background)": "none", "AM inoc": "AMF", "EM inoc": "EMF", "Both": "AMF + EMF"}

def num(v):
    return None if v in ("", "NA") else float(v)

plants = []
for r in csv.DictReader(open(SRC, encoding="utf-8")):
    if any(r[k] in ("", "NA") for k in NEED):
        continue
    alive = int(float(r["alive_01_10_2021"]))
    p = {
        "id": r["tree_id"],
        "tree": r["old_class"],
        "pop": r["pop"],
        "f": round(float(r["per_f"]) * 100, 1),
        "cls": CLASS.get(r["new_class"]),
        "dry": r["moist"] == "Droughted",
        "tam": r["soil"] == "Tam Legacy",
        "inoc": MYCO[r["myco"]],
        "alive": alive,
        "h0": num(r["og_h_m"]),
    }
    if alive == 1:
        for key, col in [("stem", "dryshoot_new"), ("leaf", "dryleaf_weight"), ("h1", "h")]:
            v = num(r[col])
            if v is not None:
                p[key] = v
        emf = num(r["emf"])
        if emf is not None and r["tree_idold"] != "SFF209":
            counts = [num(r[c]) or 0 for c in EMF_COLS]
            tot = sum(counts)
            if tot > 0:
                p["emf"] = round(emf, 1)
                p["tips"] = [round(c / tot * 100, 2) for c in counts]
        for key in ("amf", "dse"):
            v = num(r[key])
            if v is not None:
                p[key] = round(v, 1)
    plants.append(p)

assert len(plants) == 563, len(plants)
with open(OUT, "w", encoding="utf-8") as fh:
    fh.write("// Built by docs/tools/build_data.py from data/edited_data/mega_ds.csv. Do not edit by hand.\n")
    fh.write("window.PLANTS = ")
    json.dump(plants, fh, separators=(",", ":"))
    fh.write(";\n")
print(len(plants), "plants;", sum(1 for p in plants if "emf" in p), "with EMF scores")
