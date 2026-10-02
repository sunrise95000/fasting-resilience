"""Step 3 — Biology-driven test: the 12-gene repair signature.

- Maps microarray probes to gene symbols via the platform annotation.
- Tests each of the 12 repair/stress genes (Ddit4, Cdkn1a, Sesn2, Ppara,
  Fgf21, Atg5, Atg7, Becn1, Map1lc3b, Sqstm1, Ulk1, Atg12) for
  fed-vs-fasted change in liver (t-test).
- Builds a single "repair score" (mean z-score) and a 12-gene classifier.
- Replicates the signature in the independent dataset GSE92502
  (mouse liver, 24h fasting, different lab + platform).

Run from the repo root:
    python scripts/03_signature_replication.py
"""
import GEOparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import ttest_ind
from sklearn.preprocessing import StandardScaler
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import LeaveOneOut, cross_val_predict
from sklearn.metrics import accuracy_score

PANEL = {"Ddit4": 10369290, "Sesn2": 10516932, "Cdkn1a": 10443463,
         "Ppara": 10425987, "Fgf21": 10563344, "Atg5": 10362922,
         "Atg7": 10540860, "Becn1": 10391410, "Map1lc3b": 10419354,
         "Sqstm1": 10385572, "Ulk1": 10532472, "Atg12": 10458834}

# ---------- GSE46495 ----------
gse = GEOparse.get_GEO(geo="GSE46495", destdir="data/raw")
expr = gse.pivot_samples("VALUE")
ph = gse.phenotype_data
tissue = ph["characteristics_ch1.3.tissue"]

# probe -> symbol from the platform table
tbl = list(gse.gpls.values())[0].table
def _sym(ga):
    if pd.isna(ga):
        return None
    p = str(ga).split(" // ")
    if len(p) >= 2 and p[1].strip() not in ("---",) and not p[1].startswith("ENS"):
        return p[1].strip()
    return None
tbl["symbol"] = tbl["gene_assignment"].apply(_sym)
probe_of = dict(zip(tbl["symbol"], tbl["ID"].astype(int)))

liver = [s for s in expr.columns if tissue[s] == "liver"]
fed = [s for s in liver if str(ph.loc[s, "title"]).lower().startswith("ad libitum")]
fasted = [s for s in liver if str(ph.loc[s, "title"]).lower().startswith("fasted")]

rows = []
for gene, probe in PANEL.items():
    probe = probe_of.get(gene, probe)
    a = expr.loc[probe, fed].values.astype(float)
    b = expr.loc[probe, fasted].values.astype(float)
    _, p = ttest_ind(b, a)
    rows.append((gene, float(b.mean() - a.mean()), float(p)))
de = pd.DataFrame(rows, columns=["gene", "log2FC", "p"]).sort_values("log2FC", ascending=False)
de.to_csv("data/signature_de.csv", index=False)
print(de.to_string(index=False))

# bar plot of the signature
fig, ax = plt.subplots(figsize=(9, 5))
colors = ["#e76f51" if x > 0 else "#2a9d8f" for x in de["log2FC"]]
ax.bar(de["gene"], de["log2FC"], color=colors, edgecolor="k")
ax.axhline(0, color="k", linewidth=0.8)
ax.set_ylabel("log2 fold change (fasted / fed) in liver")
ax.set_title("Self-repair genes: 24h fasting response in mouse liver (GSE46495, n=5 vs 5)")
plt.xticks(rotation=30, ha="right"); plt.tight_layout()
plt.savefig("figures/signature_bar.png", dpi=150)

# repair score + 12-gene classifier (leave-one-out)
probes = [probe_of.get(g, p) for g, p in PANEL.items()]
Xp = expr.loc[probes, liver].T
y = np.array([1 if s in fasted else 0 for s in liver])
Xs = StandardScaler().fit_transform(Xp)
score = Xs.mean(axis=1)
acc12 = accuracy_score(y, cross_val_predict(
    RandomForestClassifier(n_estimators=500, random_state=0), Xs, y, cv=LeaveOneOut()))
acc_s = accuracy_score(y, cross_val_predict(
    LogisticRegression(), score.reshape(-1, 1), y, cv=LeaveOneOut()))
print(f"\n12-gene RF LOO accuracy: {acc12:.2f}")
print(f"Single repair-score LOO accuracy: {acc_s:.2f}")

fig, ax = plt.subplots(figsize=(7, 4.5))
order = np.argsort(score)
cols = ["#e76f51" if v else "#2a9d8f" for v in y[order]]
ax.barh(range(len(y)), score[order], color=cols, edgecolor="k")
ax.set_yticks(range(len(y)))
ax.set_yticklabels([f"{'fasted' if y[i] else 'fed'} ({liver[i]})" for i in order], fontsize=8)
ax.set_xlabel("Repair score (mean z-score of 12 genes)")
ax.axvline(0, color="k", linewidth=0.8)
plt.tight_layout(); plt.savefig("figures/repair_score.png", dpi=150)

# ---------- GSE92502 (independent replication) ----------
print("\nDownloading GSE92502 (independent validation)...")
g2 = GEOparse.get_GEO(geo="GSE92502", destdir="data/raw")
e2 = g2.pivot_samples("VALUE")
p2 = g2.phenotype_data
fed2 = [s for s in p2.index if str(p2.loc[s, "title"]).strip() in
        [f"Liver Fed {i}" for i in range(2, 7)]]
fasted2 = [s for s in p2.index if str(p2.loc[s, "title"]).strip() in
           [f"Liver Fasted {i}" for i in range(2, 7)]]
gpl2 = list(g2.gpls.values())[0].table
id2sym = dict(zip(gpl2["ID"].astype(str), gpl2["GENE_SYMBOL"]))

rep_rows = []
for gene in PANEL:
    cands = [pid for pid, s in id2sym.items() if str(s) == gene and pid in e2.index]
    if not cands:
        continue
    # keep the probe with the largest absolute effect
    best = max(cands, key=lambda pr: abs(
        e2.loc[pr, fasted2].values.astype(float).mean()
        - e2.loc[pr, fed2].values.astype(float).mean()))
    a = e2.loc[best, fed2].values.astype(float)
    b = e2.loc[best, fasted2].values.astype(float)
    _, pv = ttest_ind(b, a)
    rep_rows.append((gene, float(b.mean() - a.mean()), float(pv)))
rep = pd.DataFrame(rep_rows, columns=["gene", "log2FC_GSE92502", "p_GSE92502"])
rep.to_csv("data/signature_replication.csv", index=False)

both = de.merge(rep, on="gene")
both["same_direction"] = np.sign(both["log2FC"]) == np.sign(both["log2FC_GSE92502"])
print("\nReplication (GSE46495 vs GSE92502):")
print(both.to_string(index=False))
print(f"\nSame direction: {both['same_direction'].sum()}/{len(both)}")

fig, ax = plt.subplots(figsize=(10, 5))
x = np.arange(len(both)); w = 0.35
ax.bar(x - w/2, both["log2FC"], w, label="GSE46495", color="#2a9d8f", edgecolor="k")
ax.bar(x + w/2, both["log2FC_GSE92502"], w, label="GSE92502 (independent)",
       color="#e76f51", edgecolor="k")
ax.set_xticks(x); ax.set_xticklabels(both["gene"], rotation=30, ha="right")
ax.axhline(0, color="k", linewidth=0.8)
ax.set_ylabel("log2 fold change (fasted / fed)")
ax.set_title("Replication: repair signature in an independent mouse liver dataset")
ax.legend(); plt.tight_layout(); plt.savefig("figures/replication.png", dpi=150)
