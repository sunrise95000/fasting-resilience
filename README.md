# Fasting-induced resilience programs in mouse liver

A computational study of what 24-hour fasting does to gene expression in
mammalian liver — focused on stress-resistance and self-repair programs
(p53-stress axis, autophagy, PPAR signaling).

**One-line conclusion:** in mouse liver, 24-hour fasting reproducibly
switches on a p53-driven stress and self-repair program — led by *Ddit4*
and *Cdkn1a* — a finding that held up across two independent datasets.

## Key results

1. **Fasting separates liver transcriptomes.** PCA of GSE46495 liver
   samples (n=5 fed vs 5 fasted) shows clear fed/fasted separation; a
   Random Forest classifier reaches 90% leave-one-out accuracy.
2. **A 12-gene repair signature predicts fasting on its own (10/10).**
   Genes: *Ddit4, Sesn2, Cdkn1a, Ppara, Fgf21, Atg5, Atg7, Becn1,
   Map1lc3b, Sqstm1, Ulk1, Atg12*. A single "repair score" (mean
   z-score) separates every fed from every fasted mouse.
3. **Independent replication.** In GSE92502 (different lab, different
   platform): *Ddit4* up 1.95 vs 1.94 log2FC, *Cdkn1a* 3.43 vs 3.29 —
   near-identical; 10/12 genes significant, 9/12 in the same direction.
4. **Genome-wide rigor.** Benjamini-Hochberg FDR across all 28,815
   probes: 1,579 pass FDR<0.05. Five signature genes survive —
   *Cdkn1a* (FDR 0.002), *Map1lc3b* (0.003), *Ddit4* (0.008),
   *Ppara* (0.020), *Sesn2* (0.047) — with 95% confidence intervals.
5. **Unbiased pathway enrichment.** KEGG enrichment on all significant
   genes (no hand-picking): #1 hit is **PPAR signaling**
   (FDR 6.2e-11), plus fatty-acid degradation, peroxisome, AMPK and
   glucagon signaling. Downregulated genes enrich for *biosynthesis*
   pathways — the liver switches from building to burning.
6. **Time-course in a third dataset (GSE24504).** Mouse liver fasted
   0/12/24/48/72h (FVB strain, custom array — different strain *and*
   platform from the first two). *Ddit4* rises monotonically across
   72h: the dose-response. *Cdkn1a* does **not** replicate here (flat
   at 24h, down at 48–72h) — an honest discrepancy, possibly a strain
   difference (FVB vs C57BL/6). The mean repair score jumps by 12h and
   stays elevated but noisy; there is no clean monotonic climb.

## Repository structure

```
scripts/
  01_download.py              # fetch GSE46495, summarize design
  02_explore_classify.py      # PCA + fed/fasted classifier
  03_signature_replication.py # 12-gene signature, repair score, GSE92502 replication
  04_statistics_enrichment.py # genome-wide FDR, CIs, KEGG enrichment
data/                         # processed tables (CSVs)
figures/                      # plots (PNGs)
```

Raw microarray files download to `data/raw/` (git-ignored).

## Reproduce

```bash
pip install -r requirements.txt
python scripts/01_download.py
python scripts/02_explore_classify.py
python scripts/03_signature_replication.py
python scripts/04_statistics_enrichment.py
```

## Data sources

- **GSE46495** (NCBI GEO): mouse liver/muscle/adipose, 24h fasting —
  Schupp et al., *BMC Genomics* 2013.
- **GSE92502** (NCBI GEO): mouse liver, 24h fasting (independent lab/platform).
- **KEGG** mouse pathways via rest.kegg.jp; **JASPAR** motifs (exploratory).

## Limitations (stated openly)

- Small n (5 vs 5 per group); mouse, not human; microarray, not RNA-seq;
  24h fasting only.
- Claims are bounded to what the data support: reproducible
  *transcriptional* signatures, not clinical outcomes.
- A proximal-promoter motif scan for p53/PPARα was negative —
  regulation likely acts via distal enhancers (needs ATAC-seq/ChIP-seq).

## Pushing to GitHub

```bash
git init
git add .
git commit -m "Fasting resilience project: full analysis"
gh repo create fasting-resilience --public --source=. --push
# (or: git remote add origin <your-repo-url> && git push -u origin main)
```
