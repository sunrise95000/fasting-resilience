"""Step 1 — Download the primary dataset (GSE46495) and summarize its design.

GSE46495: mouse transcriptomics (Affymetrix Mouse Gene 1.1 ST Array) of
liver, skeletal muscle, and epididymal white adipose tissue after 24h
fasting vs ad-libitum feeding (n=5 per group per tissue, 30 samples).

Run from the repo root:
    python scripts/01_download.py
"""
import GEOparse
import pandas as pd

print("Downloading GSE46495 from NCBI GEO...")
gse = GEOparse.get_GEO(geo="GSE46495", destdir="data/raw")

ph = gse.phenotype_data
ph["tissue"] = ph["characteristics_ch1.3.tissue"]
ph["condition"] = ph["title"].apply(
    lambda t: "fasted" if str(t).lower().startswith("fasted") else "fed"
)

print("\nDesign (tissue x condition):")
print(pd.crosstab(ph["tissue"], ph["condition"]))
print(f"\nTotal samples: {len(ph)}")

# Save a tidy sample sheet for downstream scripts
ph[["tissue", "condition"]].to_csv("data/sample_sheet.csv")
print("Saved data/sample_sheet.csv")
