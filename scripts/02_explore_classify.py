"""Step 2 — Exploratory PCA and a first fed-vs-fasted classifier (liver).

- PCA on all 30 samples (shows tissue dominates the global signal).
- PCA on the 10 liver samples (fasting signal separates).
- Random Forest classifier with leave-one-out cross-validation.

Run from the repo root:
    python scripts/02_explore_classify.py
"""
import GEOparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import LeaveOneOut, cross_val_predict
from sklearn.metrics import accuracy_score

gse = GEOparse.get_GEO(geo="GSE46495", destdir="data/raw")
expr = gse.pivot_samples("VALUE")  # probes x samples
ph = gse.phenotype_data
tissue = ph["characteristics_ch1.3.tissue"]
cond = ph["title"].apply(lambda t: "fasted" if str(t).lower().startswith("fasted") else "fed")

# ---- PCA, all samples ----
X = expr.T
X = X.loc[:, X.std() > 0]
coords = PCA(n_components=2, random_state=0).fit_transform(StandardScaler().fit_transform(X))

fig, ax = plt.subplots(figsize=(8, 6))
markers = {"liver": "o", "epididymal white adipose tissue": "s", "skeletal muscle": "^"}
colors = {"fed": "#2a9d8f", "fasted": "#e76f51"}
for ts, mk in markers.items():
    for cd, cl in colors.items():
        sel = (tissue[X.index] == ts) & (cond[X.index] == cd)
        ax.scatter(coords[sel, 0], coords[sel, 1], c=cl, marker=mk, s=90,
                   edgecolors="k", linewidths=0.5, label=f"{ts[:12]}.. {cd}")
ax.set_xlabel("PC1"); ax.set_ylabel("PC2")
ax.set_title("GSE46495: fed vs 24h-fasted mice (3 tissues)")
ax.legend(bbox_to_anchor=(1.05, 1), loc="upper left", fontsize=8)
plt.tight_layout(); plt.savefig("figures/pca_all_tissues.png", dpi=150)

# ---- Liver only: PCA + classifier ----
liver_samples = [s for s in expr.columns if tissue[s] == "liver"]
Xl = expr[liver_samples].T
Xl = Xl.loc[:, Xl.std() > 0]
yl = np.array([1 if cond[s] == "fasted" else 0 for s in liver_samples])
Xls = StandardScaler().fit_transform(Xl)
pc = PCA(n_components=2, random_state=0).fit_transform(Xls)

fig, ax = plt.subplots(figsize=(7, 5))
for cls, lab, cl in [(0, "fed", "#2a9d8f"), (1, "24h fasted", "#e76f51")]:
    ax.scatter(pc[yl == cls, 0], pc[yl == cls, 1], c=cl, s=120, edgecolors="k", label=lab)
ax.set_xlabel("PC1"); ax.set_ylabel("PC2")
ax.set_title("Liver only: fed vs 24h-fasted (n=10 mice)")
ax.legend(); plt.tight_layout(); plt.savefig("figures/pca_liver.png", dpi=150)

pred = cross_val_predict(RandomForestClassifier(n_estimators=200, random_state=0),
                         Xls, yl, cv=LeaveOneOut())
print(f"Liver RF leave-one-out accuracy: {accuracy_score(yl, pred):.2f} "
      f"({(pred == yl).sum()}/{len(yl)} correct)")
