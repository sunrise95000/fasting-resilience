"""Step 6 — Pathway-level replication: does the PPAR signal generalize?

- Repeats the script-04 pipeline (genome-wide Welch tests, BH FDR,
  unbiased KEGG enrichment) on the independent dataset GSE92502
  (mouse liver, 24h fasting, different lab + platform).
- Locked decisions (made before seeing any result):
  * Samples: 6 fed vs 6 fasted (Liver Fed 1-6, Liver Fasted 1-6).
    GSE92502 is n=6/group by design; script 03 selected only 2-6,
    which was an accidental omission (Fed 1 / Fasted 1 are not
    outliers and have no documented QC reason for exclusion).
  * Contrast: log2FC = mean(fasted) - mean(fed), so "upregulated"
    always means higher in fasting.
  * Direction-conflicted genes (significant probes pointing in both
    directions for the same gene) are excluded from BOTH the up- and
    downregulated enrichment lists, and their count is reported.
  * Enrichment universe (primary): the measured genes that are
    represented in at least one tested KEGG pathway. Genes that
    cannot occur in any tested pathway cannot contribute to an
    overlap, so they are not part of the universe. (See correction
    note below for the earlier, broader universe.)
- Interpretation (pre-registered):
  * PPAR #1 and significant: strong pathway-level replication.
  * PPAR significant but not #1: meaningful partial replication.
  * PPAR not significant: report internally as a non-replication;
    do not change the threshold or analysis.

CORRECTION 2026-12-06 (audit by Disha, applied before relying on
the reported PPAR rank/FDR):
  * BH family fix (the material one): the original enrich() dropped
    pathways with fewer than 3 observed overlaps BEFORE applying BH,
    so the multiple-testing family depended on the observed result
    and the FDRs were too optimistic. Now the family is defined by a
    result-independent rule (pathway size in background >= 5), a
    p-value is computed for EVERY eligible pathway including k = 0,
    1, 2, BH is applied across all of them, ranks are assigned, and
    overlap >= 3 is used only as a display/reporting filter.
  * Background: primary universe changed from all 17,887 KEGG-mapped
    array genes to the 7,845 measured genes represented in at least
    one tested pathway (the 10,042 KEGG-mapped genes in no pathway
    cannot contribute to any overlap).
  * KEGG API moved from HTTP to HTTPS.
  * Non-finite guard: the run now fails loudly if any Welch
    p-value is non-finite (a zero-variance probe would otherwise
    silently contaminate BH). This run had none.
  * The saved genome-wide CSV now includes the symbol column (it
    was written before the mapping before), so the table is
    independently auditable.
  * The saved enrichment tables now carry an explicit rank column,
    and the PPAR lookup matches the exact pathway ID mmu03320
    (PPAR signaling pathway) rather than a name substring.
  * Superseded values (kept here for the audit trail, NOT to be
    quoted): original run — PPAR FDR 0.0072, rank 26 of 49
    FDR-significant up pathways, background 17,887, k>=3 pre-filter;
    sensitivity rerun — PPAR FDR 0.0306, rank 26, background 7,845,
    still with the k>=3 pre-filter. Both are replaced by the
    corrected run below.

Run from the repo root:
    python scripts/06_ppar_replication.py
"""
import GEOparse
import numpy as np
import pandas as pd
import requests
from scipy.stats import t as tdist, hypergeom

# ---------- load GSE92502, select 6 vs 6 by exact title ----------
g2 = GEOparse.get_GEO(geo="GSE92502", destdir="data/raw")
e2 = g2.pivot_samples("VALUE")
p2 = g2.phenotype_data
titles = p2["title"].astype(str).str.strip()
fed = [s for s in p2.index if titles[s] in {f"Liver Fed {i}" for i in range(1, 7)}]
fasted = [s for s in p2.index if titles[s] in {f"Liver Fasted {i}" for i in range(1, 7)}]
print(f"Fed samples: {len(fed)}, Fasted samples: {len(fasted)}")
assert len(fed) == 6 and len(fasted) == 6, "expected 6 vs 6"

# ---------- genome-wide Welch tests (same as script 04) ----------
A = e2.loc[:, fed].values.astype(float)
B = e2.loc[:, fasted].values.astype(float)
assert np.isfinite(A).all() and np.isfinite(B).all(), \
    "non-finite values in expression matrix"
n1, n2 = len(fed), len(fasted)
ma, mb = A.mean(axis=1), B.mean(axis=1)
sa2, sb2 = A.var(axis=1, ddof=1), B.var(axis=1, ddof=1)
se = np.sqrt(sa2 / n1 + sb2 / n2)
diff = mb - ma  # log2FC = mean(fasted) - mean(fed)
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

# ---------- probe -> symbol via the GSE92502 platform table ----------
gpl2 = list(g2.gpls.values())[0].table


def _sym2(v):
    if pd.isna(v):
        return None
    s = str(v).strip()
    if s in ("", "---"):
        return None
    # take the first symbol if several are listed
    return s.split(" /// ")[0].strip()


gpl2["symbol"] = gpl2["GENE_SYMBOL"].apply(_sym2)
p2s = dict(zip(gpl2["ID"].astype(str), gpl2["symbol"]))

gw = pd.DataFrame({
    "probe": e2.index.values, "log2FC": diff, "se": se, "p": p, "fdr": fdr,
})
gw["symbol"] = gw["probe"].astype(str).map(p2s)
# Save AFTER the symbol mapping so the table is independently auditable.
gw.to_csv("data/genomewide_gse92502.csv", index=False)
print(f"Probes with FDR < 0.05: {(fdr < 0.05).sum()} / {len(p)}")
sig = gw[(gw["fdr"] < 0.05) & gw["symbol"].notna()].copy()
print(f"Significant probes with a gene symbol: {len(sig)}")

# ---------- direction-conflict rule (prespecified) ----------
# A gene is up only if ALL its significant probes are positive,
# down only if ALL are negative. Genes with significant probes in
# both directions are excluded from both lists and counted.
up_genes, down_genes, conflicted = set(), set(), set()
for gene, grp in sig.groupby("symbol"):
    signs = set(np.sign(grp["log2FC"]))
    if signs == {1.0}:
        up_genes.add(gene)
    elif signs == {-1.0}:
        down_genes.add(gene)
    else:
        conflicted.add(gene)
print(f"Up genes: {len(up_genes)}, Down genes: {len(down_genes)}, "
      f"direction-conflicted (excluded from both): {len(conflicted)}")
if conflicted:
    print("  conflicted:", sorted(conflicted))

# ---------- KEGG enrichment (same as script 04, corrected family) ----------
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
array_syms = set(s for s in gpl2["symbol"].dropna().unique() if s)
bg_kegg = set(sym2id[s] for s in array_syms if s in sym2id)
in_any_pw = set().union(*pw2genes.values())
bg_ids = bg_kegg & in_any_pw
print(f"Enrichment universe (background): {len(bg_ids)} genes "
      f"({len(bg_kegg)} KEGG-mapped on the array, "
      f"{len(bg_kegg) - len(bg_ids)} in no pathway and excluded)")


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
    res.to_csv(f"data/kegg_enrich_gse92502_{label}.csv", index=False)
    # Overlap >= 3 is a display/reporting filter only, applied after BH.
    disp = res[(res["fdr"] < 0.05) & (res["overlap"] >= 3)]
    print(f"\n{label}: {mm} eligible pathways, "
          f"{(res['fdr'] < 0.05).sum()} pass FDR<0.05, "
          f"{len(disp)} pass FDR<0.05 with overlap>=3")
    print(disp.head(15).to_string(index=False))
    return res


rup = enrich(sorted(up_genes), "up")
rdown = enrich(sorted(down_genes), "down")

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
print("\nDone. Outputs: data/genomewide_gse92502.csv, "
      "data/kegg_enrich_gse92502_up.csv, data/kegg_enrich_gse92502_down.csv")
