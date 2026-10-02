"""Step 5 — Third dataset + fasting time-course (GSE24504).

GSE24504: mouse liver, fasting time-course 0h/12h/24h/48h/72h
(n=5,4,5,5,5), different lab + custom array platform.
Tests:
  1. Does the 12-gene signature replicate at 24h a third time?
  2. Does the repair response grow with fasting duration (dose-response)?

Run from the repo root:
    python scripts/05_timecourse.py
"""
import GEOparse
import numpy as np
import pandas as pd
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import ttest_ind

PANEL = ["Ddit4", "Sesn2", "Cdkn1a", "Ppara", "Fgf21", "Atg5",
         "Atg7", "Becn1", "Map1lc3b", "Sqstm1", "Ulk1", "Atg12"]

print("Downloading GSE24504...")
gse = GEOparse.get_GEO(geo="GSE24504", destdir="data/raw")
expr = gse.pivot_samples("VALUE")
ph = gse.phenotype_data

tbl = list(gse.gpls.values())[0].table
sym2probe = {}
for _, r in tbl.iterrows():
    s = str(r["SYMBOL"])
    pid = int(r["ID"])
    if s and s != "nan" and pid in expr.index:
        sym2probe.setdefault(s, pid)
missing = [g for g in PANEL if g not in sym2probe]
print("missing genes:", missing)

gsm2title = dict(zip(ph.index, ph["title"]))
liver_gsm = [g for g in expr.columns if str(gsm2title.get(g, "")).startswith("liver_")]
tp = {g: re.match(r"liver_(\d+h)", str(gsm2title[g])).group(1) for g in liver_gsm}
times = ["0h", "12h", "24h", "48h", "72h"]
groups = {h: [g for g in liver_gsm if tp[g] == h] for h in times}
print({h: len(v) for h, v in groups.items()})
liver = liver_gsm  # for the repair-score section below

probes = [sym2probe[g] for g in PANEL]
base = expr.loc[probes, groups["0h"]].values.astype(float)

rows = []
for g, pr in zip(PANEL, probes):
    b = base[PANEL.index(g)]
    for h in times[1:]:
        x = expr.loc[pr, groups[h]].values.astype(float)
        _, p = ttest_ind(x, b)
        rows.append((g, h, float(x.mean() - b.mean()), float(p)))
tc = pd.DataFrame(rows, columns=["gene", "time", "log2FC_vs_0h", "p"])
tc.to_csv("data/timecourse_de.csv", index=False)

# 24h replication vs GSE46495 (log2FC values from the earlier analysis)
gse46495_fc = {"Ddit4": 1.9508, "Sesn2": 0.6687, "Cdkn1a": 3.4257,
               "Ppara": 0.4484, "Fgf21": 1.0793, "Atg5": 0.2968,
               "Atg7": 0.2459, "Becn1": 0.1737, "Map1lc3b": 0.4071,
               "Sqstm1": 0.4770, "Ulk1": 0.3107, "Atg12": 0.2455}
rep24 = tc[tc["time"] == "24h"].set_index("gene")
rep24["log2FC_GSE46495"] = rep24.index.map(gse46495_fc)
rep24["same_direction"] = np.sign(rep24["log2FC_vs_0h"]) == np.sign(rep24["log2FC_GSE46495"])
print("\n24h replication (GSE24504 vs GSE46495):")
print(rep24[["log2FC_vs_0h", "p", "log2FC_GSE46495", "same_direction"]].round(4).to_string())
print(f"\nsame direction: {rep24['same_direction'].sum()}/{len(rep24)}, "
      f"p<0.05: {(rep24['p'] < 0.05).sum()}/{len(rep24)}")

# ---- trajectory plot ----
piv = tc.pivot(index="gene", columns="time", values="log2FC_vs_0h")[times[1:]]
fig, ax = plt.subplots(figsize=(10, 6))
xs = [12, 24, 48, 72]
for g in PANEL:
    ax.plot(xs, piv.loc[g].values, marker="o", linewidth=1.5, label=g)
ax.axhline(0, color="k", linewidth=0.8)
ax.set_xlabel("Fasting duration (hours)")
ax.set_ylabel("log2 fold change vs 0h (mouse liver)")
ax.set_title("Repair-gene trajectories across a 72h fasting time-course (GSE24504)")
ax.legend(ncol=3, fontsize=8)
plt.tight_layout(); plt.savefig("figures/timecourse_trajectories.png", dpi=150)

# ---- repair score vs fasting duration ----
X = expr.loc[probes, liver].values.astype(float)  # genes x samples
Z = (X - X.mean(axis=1, keepdims=True)) / X.std(axis=1, keepdims=True)
score = Z.mean(axis=0)
hours = np.array([int(tp[t][:-1]) for t in liver])

fig, ax = plt.subplots(figsize=(8, 5))
rng = np.random.default_rng(0)
for h in [0, 12, 24, 48, 72]:
    sel = hours == h
    ax.scatter(rng.normal(h, 1.2, sel.sum()), score[sel], s=90,
               color="#e76f51" if h else "#2a9d8f", edgecolors="k", zorder=3)
means = [score[hours == h].mean() for h in [0, 12, 24, 48, 72]]
ax.plot([0, 12, 24, 48, 72], means, "k--", linewidth=1.5)
ax.set_xlabel("Fasting duration (hours)")
ax.set_ylabel("Repair score (mean z-score of 12 genes)")
ax.set_title("Repair score rises with fasting duration (GSE24504, mouse liver)")
plt.tight_layout(); plt.savefig("figures/timecourse_repair_score.png", dpi=150)

pd.DataFrame({"sample": liver,
             "title": [gsm2title[g] for g in liver],
             "hours": hours, "repair_score": score}
             ).to_csv("data/timecourse_repair_scores.csv", index=False)
print("\nMean repair score by timepoint:")
for h, m in zip([0, 12, 24, 48, 72], means):
    print(f"  {h}h: {m:+.3f}")
print("\nSaved figures/timecourse_trajectories.png, figures/timecourse_repair_score.png")
