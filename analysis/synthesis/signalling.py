import csv
import re
import sys
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SUPP = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "cache/signalling/europepmc/supp"
OUT = ROOT / "results/synthesis/signalling"
NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
      "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships"}

DATASETS = [
    ("Dataset EV3", "44319_2026_750_MOESM5_ESM.xlsx", "Dataset EV4", "44319_2026_750_MOESM6_ESM.xlsx", "15 min", "Fig 2D-H"),
    ("Dataset EV5", "44319_2026_750_MOESM7_ESM.xlsx", "Dataset EV6", "44319_2026_750_MOESM8_ESM.xlsx", "90 min", "Appendix Fig S5"),
    ("Dataset EV7", "44319_2026_750_MOESM9_ESM.xlsx", "Dataset EV8", "44319_2026_750_MOESM10_ESM.xlsx", "24 h", "Appendix Fig S6"),
]
LINEAGES = {"classical monocytes": "classical_monocyte", "CD56 lo NK": "NK_CD56lo",
            "CD56lo NK": "NK_CD56lo", "CD56 hi NK": "NK_CD56hi", "CD56hi NK": "NK_CD56hi", "NK": "NK_other_cluster"}
NK_LINEAGES = ["NK_CD56lo", "NK_CD56hi", "NK_other_cluster"]
PROTEINS = {"153Eu_pSTAT1": "pSTAT1", "158Gd_pSTAT3": "pSTAT3", "174Yb_pSTAT4": "pSTAT4",
            "150Nd_pSTAT5": "pSTAT5", "168Er_pSTAT6": "pSTAT6", "166Er_pNFkBp65": "pNFkB_p65",
            "156Gd_pp38": "pp38", "159Tb_pMAPKAPK2": "pMAPKAPK2", "171Yb_pERK12": "pERK1_2",
            "163Dy_STAT1": "STAT1_total", "173Yb_STAT3": "STAT3_total",
            "164Dy_IFNAR1": "IFNAR1", "162Dy_IFNAR2": "IFNAR2"}
UNITS = "CyTOF dual counts, arcsinh-transformed (CATALYST/cytofWorkflow; cofactor not stated in paper, CATALYST default 5)"
STATISTIC = "median per cell population per sample, as supplied by authors"
REPLICATES = "one donor, one experiment, one sample per condition; no technical or biological replicates"
DONOR = "single_unnamed_donor_per_experiment"


def read_sheet(path, name):
    z = zipfile.ZipFile(path)
    ss = []
    if "xl/sharedStrings.xml" in z.namelist():
        for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("m:si", NS):
            ss.append("".join(t.text or "" for t in si.iter("{%s}t" % NS["m"])))
    rels = {r.get("Id"): r.get("Target") for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
    sheet = next(s for s in ET.fromstring(z.read("xl/workbook.xml")).find("m:sheets", NS) if s.get("name") == name)
    target = rels[sheet.get("{%s}id" % NS["r"])].lstrip("/")
    target = target if target.startswith("xl/") else "xl/" + target
    rows = []
    for r in ET.fromstring(z.read(target)).iter("{%s}row" % NS["m"]):
        cells = {}
        for c in r.findall("m:c", NS):
            idx = 0
            for ch in re.match(r"[A-Z]+", c.get("r")).group():
                idx = idx * 26 + ord(ch) - 64
            v = c.find("m:v", NS)
            if c.get("t") == "inlineStr":
                val = "".join(x.text or "" for x in c.iter("{%s}t" % NS["m"]))
            elif v is None:
                val = None
            elif c.get("t") == "s":
                val = ss[int(v.text)]
            else:
                val = v.text
            cells[idx - 1] = val
        rows.append([cells.get(i) for i in range(max(cells) + 1)] if cells else [])
    return rows


def parse_sample(s):
    if s == "unstim":
        return "none", 0, "unstimulated"
    m = re.fullmatch(r"(ifn\w+?)(?:_(\d+)U)?", s)
    return m.group(1), int(m.group(2)) if m.group(2) else 2500, "stimulated"


values = []
for med_name, med_file, n_name, n_file, duration, figure in DATASETS:
    med = read_sheet(SUPP / med_file, med_name)
    cnt = read_sheet(SUPP / n_file, n_name)
    counts = {(r[0], c): int(r[i]) for r in cnt[1:] for i, c in enumerate(cnt[0]) if i and r[i] is not None}
    header = med[0]
    for r in med[1:]:
        sample, cluster = r[1], r[2]
        if cluster not in LINEAGES:
            continue
        cytokine, conc, cond = parse_sample(sample)
        if cytokine not in ("none", "ifnb"):
            continue
        for i, col in enumerate(header):
            if col in PROTEINS:
                values.append({
                    "source_dataset": med_name, "source_file": med_file, "figure": figure,
                    "donor": DONOR, "lineage": LINEAGES[cluster], "author_cluster_label": cluster,
                    "sample_id": sample, "condition": cond,
                    "cytokine": "IFN-beta" if cytokine == "ifnb" else "none",
                    "concentration_U_per_ml": conc, "duration": duration,
                    "channel": col, "protein": PROTEINS[col], "value": float(r[i]),
                    "n_cells": counts.get((sample, cluster), "")})

assert values, "no values extracted"
assert all(v["n_cells"] != "" for v in values), "missing cell counts"
OUT.mkdir(parents=True, exist_ok=True)
with open(OUT / "signalling_values.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(values[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(values)

meta = {}
for v in values:
    k = (v["source_dataset"], v["lineage"], v["protein"])
    m = meta.setdefault(k, {"donor": v["donor"], "lineage": v["lineage"], "author_cluster_label": v["author_cluster_label"],
                            "cytokine": "IFN-beta", "concentrations_U_per_ml": set(), "duration": v["duration"],
                            "baseline_condition": "unstimulated PBMC, same experiment, same duration in culture",
                            "protein": v["protein"], "channel": v["channel"], "units": UNITS,
                            "transformation": "arcsinh (asinh(x/cofactor)); values floored at 0 as supplied",
                            "statistic": STATISTIC, "replicate_structure": REPLICATES,
                            "source_file": "%s (%s; Europe PMC PMC13172048 supplementary; BioStudies S-SCDT-10_1038-S44319-026-00750-3)" % (v["source_file"], v["source_dataset"]),
                            "figure": v["figure"]})
    if v["condition"] == "stimulated":
        m["concentrations_U_per_ml"].add(v["concentration_U_per_ml"])
with open(OUT / "signalling_metadata.tsv", "w", newline="") as f:
    rows = list(meta.values())
    for m in rows:
        m["concentrations_U_per_ml"] = ";".join(str(c) for c in sorted(m["concentrations_U_per_ml"]))
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

idx = {(v["duration"], v["lineage"], v["protein"], v["condition"], v["concentration_U_per_ml"]): v for v in values}
comp = []
for (duration, lineage, protein, cond, conc), v in idx.items():
    if lineage != "classical_monocyte" or cond != "stimulated":
        continue
    mb = idx[(duration, lineage, protein, "unstimulated", 0)]["value"]
    ms = v["value"]
    for nk in NK_LINEAGES:
        if (duration, nk, protein, "stimulated", conc) not in idx:
            continue
        nb = idx[(duration, nk, protein, "unstimulated", 0)]["value"]
        ns = idx[(duration, nk, protein, "stimulated", conc)]["value"]
        comp.append({"duration": duration, "concentration_U_per_ml": conc, "protein": protein, "nk_lineage": nk,
                     "donor": DONOR, "n_donors": 1,
                     "mono_baseline": round(mb, 4), "mono_stim": round(ms, 4), "mono_delta": round(ms - mb, 4),
                     "nk_baseline": round(nb, 4), "nk_stim": round(ns, 4), "nk_delta": round(ns - nb, 4),
                     "mono_minus_nk_stim": round(ms - ns, 4),
                     "mono_minus_nk_delta": round((ms - mb) - (ns - nb), 4),
                     "mono_n_cells_stim": v["n_cells"],
                     "nk_n_cells_stim": idx[(duration, nk, protein, "stimulated", conc)]["n_cells"],
                     "scale": "arcsinh median; deltas are stimulated minus unstimulated; descriptive only, no inference (n=1 donor)",
                     "source_dataset": v["source_dataset"]})
order = {"15 min": 0, "90 min": 1, "24 h": 2}
comp.sort(key=lambda c: (order[c["duration"]], c["concentration_U_per_ml"], c["protein"], c["nk_lineage"]))
with open(OUT / "mono_vs_nk_comparison.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(comp[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(comp)

assert any(c["duration"] == "15 min" and c["protein"] == "pSTAT1" and c["nk_lineage"] == "NK_CD56lo" for c in comp)
print(len(values), "values;", len(rows), "metadata rows;", len(comp), "comparison rows")
