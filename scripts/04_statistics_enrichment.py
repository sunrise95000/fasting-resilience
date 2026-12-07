"""Step 4 — Statistical rigor: genome-wide FDR correction, confidence
intervals, and unbiased KEGG pathway enrichment.

- t-test per probe (liver, fed vs 24h-fasted), Benjamini-Hochberg FDR
  across all ~28.8k probes, 95% CIs on the 12 signature genes
  (forest plot).
- KEGG enrichment (hypergeometric + BH FDR) on all FDR-significant
  genes, split into up/down, using the measured array as background.
  KEGG data are fetched live from rest.kegg.jp.

CORRECTION 2026-12-06 (audit by Disha, same flaw as script 06):
  * BH family fix (the material one): the original enrich() dropped
    pathways with fewer than 3 observed overlaps BEFORE applying BH,
    so the multiple-testing family depended on the observed result
    and the FDRs were too optimistic. Now the family is defined by a
    result-independent rule (pathway size in background >= 5), a
    p-value is computed for EVERY eligible pathway including k = 0,
    1, 2, BH is applied across all of them, ranks are assigned, and
    overlap >= 3 is used only as a display/reporting filter.
  * Background: primary universe changed from all KEGG-mapped array
    genes to the measured genes represented in at least one tested
    pathway (genes in no pathway cannot contribute to any overlap).
  * KEGG API moved from HTTP to HTTPS.
  * Non-finite guard: the run now fails loudly if any Welch
    p-value is non-finite (a zero-variance probe would otherwise
    silently contaminate BH).
  * The saved genome-wide CSV now includes the symbol column (it
    was written before the mapping before), so the table is
    independently auditable.
  * The saved enrichment tables now carry an explicit rank column.
  * Superseded values (kept here for the audit trail, NOT to be
    quoted): original run — PPAR FDR 6e-11, rank 1 of FDR-significant
    up pathways, background = all KEGG-mapped array genes,
    k>=3 pre-filter. Replaced by the corrected run below.

Run from the repo root:
    python scripts/04_statistics_enrichment.py
"""
import GEOparse
import numpy as np
import pandas as pd
import requests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import ttest_ind, t as tdist, hypergeom

# ---------- genome-wide tests ----------
gse = GEOparse.get_GEO(geo="GSE46495", destdir="data/raw")
expr = gse.pivot_samples("VALUE")
ph = gse.phenotype_data
tissue = ph["characteristics_ch1.3.tissue"]
liver = [s for s in expr.columns if tissue[s] == "liver"]
fed = [s for s in liver if str(ph.loc[s, "title"]).lower().startswith("ad libitum")]
fasted = [s for s in liver if str(ph.loc[s, "title"]).lower().startswith("fasted")]

A = expr.loc[:, fed].values.astype(float)
B = expr.loc[:, fasted].values.astype(float)
n1, n2 = len(fed), len(fasted)
ma, mb = A.mean(axis=1), B.mean(axis=1)
sa2, sb2 = A.var(axis=1, ddof=1), B.var(axis=1, ddof=1)
se = np.sqrt(sa2 / n1 + sb2 / n2)
diff = mb - ma
dfree = (sa2 / n1 + sb2 / n2) ** 2 / ((sa2 / n1) ** 2 / (n1 - 1) + (sb2 / n2) ** 2 / (n2 - 1))
tstat = diff / se
p = 2 * tdist.sf(np.abs(tstat), dfree)

# Guard: a non-finite p-value would silently contaminate BH.
n_bad = int((~np.isfinite(p)).sum())
assert n_bad == 0, f"{n_bad} non-finite p-values; investigate before correcting"

# Benjamini-Hochberg
m = len(p)
order = np.argsort(p)
fdr = np.empty(m)
fdr[order] = np.minimum.accumulate((p[order] * m / np.arange(1, m + 1))[::-1])[::-1]
fdr = np.clip(fdr, 0, 1)

gw = pd.DataFrame({
    "probe": expr.index.values, "log2FC": diff, "se": se, "p": p, "fdr": fdr,
    "ci_lo": diff - tdist.ppf(0.975, dfree) * se,
    "ci_hi": diff + tdist.ppf(0.975, dfree) * se,
})
gw["rank"] = gw["fdr"].rank(method="min").astype(int)

# forest plot for the 12 signature genes
tbl = list(gse.gpls.values())[0].table
def _sym(ga):
    if pd.isna(ga):
        return None
    q = str(ga).split(" // ")
    if len(q) >= 2 and q[1].strip() not in ("---",) and not q[1].startswith("ENS"):
        return q[1].strip()
    return None
tbl["symbol"] = tbl["gene_assignment"].apply(_sym)
p2s = dict(zip(tbl["ID"].astype(int), tbl["symbol"]))
s2p = {v: k for k, v in p2s.items() if v}
panel = ["Ddit4", "Sesn2", "Cdkn1a", "Ppara", "Fgf21", "Atg5",
         "Atg7", "Becn1", "Map1lc3b", "Sqstm1", "Ulk1", "Atg12"]
sig = gw[gw["probe"].isin([s2p[g] for g in panel if g in s2p])].copy()
sig["gene"] = sig["probe"].map({v: k for k, v in s2p.items()})
sig = sig.sort_values("log2FC", ascending=False).reset_index(drop=True)
sig[["gene", "log2FC", "ci_lo", "ci_hi", "p", "fdr", "rank"]].to_csv(
    "data/signature_fdr_ci.csv", index=False)

# Save genome-wide table AFTER the symbol mapping so it is
# independently auditable.
gw["symbol"] = gw["probe"].map(p2s)
gw.to_csv("data/genomewide_liver.csv", index=False)
print(f"Probes with FDR < 0.05: {(fdr < 0.05).sum()} / {len(p)}")

fig, ax = plt.subplots(figsize=(9, 6))
y = np.arange(len(sig))
ax.errorbar(sig["log2FC"], y,
            xerr=[sig["log2FC"] - sig["ci_lo"], sig["ci_hi"] - sig["log2FC"]],
            fmt="o", color="#e76f51", ecolor="k", elinewidth=1.5, capsize=4, markersize=7)
ax.axvline(0, color="k", linewidth=0.8)
ax.set_yticks(y); ax.set_yticklabels(sig["gene"])
ax.set_xlabel("log2 fold change (fasted / fed) with 95% confidence interval")
ax.set_title("Effect sizes with uncertainty: 12 repair genes in mouse liver\n(GSE46495, n=5 vs 5)")
for i, f in enumerate(sig["fdr"]):
    ax.text(sig["ci_hi"].iloc[i] + 0.1, i, f"FDR={f:.3f}", va="center", fontsize=8)
plt.tight_layout(); plt.savefig("figures/signature_forest.png", dpi=150)
print("Saved figures/signature_forest.png")

# ---------- KEGG enrichment (corrected family, see header) ----------
def kegg(path):
    r = requests.get(f"https://rest.kegg.jp/{path}", timeout=90)
    r.raise_for_status()
    return r.text.strip().split("\n")

sym2id = {}
for ln in kegg("list/mmu"):
    f = ln.split("\t")
    if len(f) < 4:
        continue
    sym2id[f[3].split(";")[0].split(",")[0].strip()] = f[0].split(":")[1]
pw2genes = {}
for ln in kegg("link/mmu/pathway"):
    f = ln.split("\t")
    pw2genes.setdefault(f[0].split(":")[1], set()).add(f[1].split(":")[1])
pw_names = {ln.split("\t")[0]: ln.split("\t")[1].split(" - Mus")[0]
            for ln in kegg("list/pathway/mmu")}

# Background (primary): measured genes represented in at least one
# tested KEGG pathway. Genes in no pathway cannot contribute to any
# overlap and are not part of the universe.
array_syms = set(s for s in gw[gw["symbol"].notna()]["symbol"] if s)
bg_kegg = set(sym2id[s] for s in array_syms if s in sym2id)
in_any_pw = set().union(*pw2genes.values())
bg_ids = bg_kegg & in_any_pw
print(f"Enrichment universe (background): {len(bg_ids)} genes "
      f"({len(bg_kegg)} KEGG-mapped on the array, "
      f"{len(bg_kegg) - len(bg_ids)} in no pathway and excluded)")

sig_genes = gw[(gw["fdr"] < 0.05) & gw["symbol"].notna()]

def enrich(query_syms, label):
    query = set(sym2id[s] for s in query_syms if s in sym2id) & bg_ids
    N, n = len(bg_ids), len(query)
    rows = []
    for pid, genes in pw2genes.items():
        pw_bg = genes & bg_ids
        # Result-independent eligibility only: pathway size in the
        # background. No filter on the observed overlap here.
        if len(pw_bg) < 5:
            continue
        k = len(query & pw_bg)
        # hypergeom.sf(k-1) = P(X >= k); for k = 0 this is 1.0.
        pval = hypergeom.sf(k - 1, N, len(pw_bg), n)
        rows.append((pid, pw_names.get(pid, pid), k, len(pw_bg), pval))
    res = pd.DataFrame(rows, columns=["pid", "name", "overlap", "pw_size", "p"])
    res = res.sort_values("p").reset_index(drop=True)
    res["rank"] = np.arange(1, len(res) + 1)
    # BH across ALL eligible pathways (the full family), before any
    # overlap-based display filter.
    mm = len(res)
    res["fdr"] = np.minimum.accumulate(
        (res["p"] * mm / np.arange(1, mm + 1))[::-1])[::-1].clip(0, 1)
    res.to_csv(f"data/kegg_enrich_{label}.csv", index=False)
    # Overlap >= 3 is a display/reporting filter only, applied after BH.
    disp = res[(res["fdr"] < 0.05) & (res["overlap"] >= 3)]
    print(f"\n{label}: {mm} eligible pathways, "
          f"{(res['fdr'] < 0.05).sum()} pass FDR<0.05, "
          f"{len(disp)} pass FDR<0.05 with overlap>=3")
    print(disp.head(15).to_string(index=False))
    return res

up_syms = sig_genes[sig_genes["log2FC"] > 0]["symbol"].unique().tolist()
rup = enrich(up_syms, "up")
down_syms = sig_genes[sig_genes["log2FC"] < 0]["symbol"].unique().tolist()
rdown = enrich(down_syms, "down")

# ---------- the answer: where is PPAR? (exact pathway ID) ----------
ppar_up = rup[rup["pid"] == "mmu03320"]  # PPAR signaling pathway
print("\nPPAR signaling among upregulated pathways:")
if len(ppar_up):
    print(ppar_up.to_string(index=False))
    f = float(ppar_up["fdr"].iloc[0])
    n_sig = int((rup["fdr"] < 0.05).sum())
    rank_sig = int((rup[rup["fdr"] < 0.05]["fdr"] < f).sum()) + 1
    print(f"PPAR rank by p-value among all {len(rup)} eligible pathways: "
          f"{int(ppar_up['rank'].iloc[0])}")
    print(f"PPAR rank among the {n_sig} FDR-significant pathways: {rank_sig}")
else:
    print("  PPAR signaling pathway (mmu03320) not among eligible pathways.")

top = rup[(rup["fdr"] < 0.05) & (rup["overlap"] >= 3)].head(15).iloc[::-1]
fig, ax = plt.subplots(figsize=(9, 6))
ax.barh(top["name"], -np.log10(top["fdr"]), color="#e76f51", edgecolor="k")
ax.set_xlabel("-log10(FDR)")
ax.set_title("KEGG pathways enriched among genes UP in 24h-fasted liver\n(GSE46495, hypergeometric + BH FDR)")
plt.tight_layout(); plt.savefig("figures/kegg_enrich_up.png", dpi=150)
print("Saved figures/kegg_enrich_up.png")
print("\nDone. Outputs: data/genomewide_liver.csv, data/signature_fdr_ci.csv, "
      "data/kegg_enrich_up.csv, data/kegg_enrich_down.csv")
