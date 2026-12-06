"""Build the addendum to the fasting-resilience research packet.

Documents the pathway-level replication check on GSE92502 (run Dec 6, 2026)
and the 6-vs-6 sample-selection correction. Output: addendum docx + PDF.
"""
import docx
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
import subprocess
import os

OUT_DIR = "/home/hatch/workspace/fasting-project/repo"
DOCX = os.path.join(OUT_DIR, "research-packet-addendum.docx")

d = docx.Document()

# -- page setup: A4-ish, 1-inch margins (match packet) --
for s in d.sections:
    s.top_margin = Inches(1)
    s.bottom_margin = Inches(1)
    s.left_margin = Inches(1)
    s.right_margin = Inches(1)

style = d.styles["Normal"]
style.font.name = "Aptos"
style.font.size = Pt(10.5)
style.paragraph_format.space_after = Pt(6)
style.paragraph_format.line_spacing = 1.15

def h1(text):
    p = d.add_paragraph()
    p.paragraph_format.space_before = Pt(14)
    p.paragraph_format.space_after = Pt(6)
    r = p.add_run(text)
    r.bold = True
    r.font.size = Pt(13)
    return p

def h2(text):
    p = d.add_paragraph()
    p.paragraph_format.space_before = Pt(10)
    p.paragraph_format.space_after = Pt(4)
    r = p.add_run(text)
    r.bold = True
    r.font.size = Pt(11.5)
    return p

def para(text, bold_prefix=None, italic=False):
    p = d.add_paragraph()
    if bold_prefix:
        r = p.add_run(bold_prefix)
        r.bold = True
    r = p.add_run(text)
    if italic:
        r.italic = True
    return p

def bullet(text, bold_prefix=None):
    p = d.add_paragraph(style="List Bullet")
    if bold_prefix:
        r = p.add_run(bold_prefix)
        r.bold = True
    p.add_run(text)
    return p

# ---------- title block ----------
t = d.add_paragraph()
t.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = t.add_run("Addendum to “Fasting Resilience in Mouse Liver —\nComplete Research Packet”")
r.bold = True
r.font.size = Pt(15)

sub = d.add_paragraph()
sub.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = sub.add_run("Pathway-level replication in GSE92502 and a sample-selection correction  •  December 6, 2026")
r.italic = True
r.font.size = Pt(10)

para("This addendum documents an analysis run on December 6, 2026, after the 17-page packet was finalized. "
     "It does not replace or revise the packet; it extends the record with one additional test and one correction. "
     "Both are reported exactly as run, including the result that is messier than the ideal outcome.")
para("Correction note (December 6, 2026, same day): the numbers in §4 were corrected after an audit of the enrichment code. "
     "The original run applied the Benjamini–Hochberg correction only to pathways with at least 3 observed overlaps, so the "
     "multiple-testing family depended on the observed result and the FDRs were too optimistic. The corrected analysis applies BH "
     "across all 363 eligible pathways (pathway size in background ≥ 5), including pathways with zero overlap, and restricts the "
     "background to the 7,845 measured genes represented in at least one tested pathway. PPAR signaling is now FDR 0.033 "
     "(was 0.0072), ranked 26 of 30 significant pathways (was 26 of 49), and glucagon signaling is no longer significant "
     "(FDR 0.13, was 0.037). The conclusion — meaningful partial pathway-level replication — is unchanged; the numbers are the "
     "corrected ones.", italic=True)

h1("1.  What was tested")
para("The packet reports that unbiased KEGG enrichment of the 1,579 FDR-significant probes in GSE46495 returned "
     "PPAR signaling as the top hit (FDR 6 × 10⁻¹¹), alongside fatty-acid degradation, peroxisome, AMPK, and glucagon "
     "signaling. This addendum asks whether that pathway-level finding generalizes: running the same genome-wide test and "
     "KEGG enrichment pipeline on the independent dataset GSE92502 (mouse liver, 24 h fasting, different laboratory and "
     "platform), is PPAR signaling also enriched, and is it the top hit there?")

h1("2.  Sample-selection correction: GSE92502 is 6 vs. 6, not 5 vs. 5")
para("The packet's gene-level replication in GSE92502 was computed on 5 fed vs. 5 fasted samples. That was an accidental "
     "omission, not a quality-control decision. The NCBI series record states n = 6 animals per group (24 samples total), and "
     "Liver Fed 1 (GSM2430806) and Liver Fasted 1 (GSM2430809) exist with characteristics identical to the other samples "
     "(C57Bl/6J, male, wild-type, liver). Checked against the expression data, neither is an outlier: Fed 1 correlates "
     "r = 0.998 to its group median profile, Fasted 1 correlates r = 0.999 (the highest in its group), and principal-component "
     "analysis places both squarely inside their fed and fasted clusters. No documented reason for excluding them exists in the "
     "project record. This addendum therefore uses 6 vs. 6 throughout, and Table 1 gives the corrected 6-vs-6 values for the "
     "12 panel genes (same probe-selection rule as the packet, largest absolute effect, which remains optimistic — see §5).")

h1("3.  Methods")
para("Identical in structure to the packet's genome-wide and enrichment analysis (scripts 04 and 06 in the repository), "
     "with four decisions locked in before any result was inspected:")
bullet("Contrast direction locked: log2FC = mean(fasted) − mean(fed), so “upregulated” always means higher in fasting. ",
       bold_prefix="Direction. ")
bullet("Genome-wide Welch's t-tests per probe, Benjamini–Hochberg FDR correction across all 35,967 probes. ",
       bold_prefix="Tests. ")
bullet("Probes mapped to gene symbols via the GSE92502 platform annotation (GENE_SYMBOL). A gene is upregulated only if all "
       "its significant probes are positive, downregulated only if all are negative. Genes with significant probes pointing in "
       "both directions (153 genes) were excluded from both the up- and downregulated enrichment lists and are counted here, "
       "never counted in both. ", bold_prefix="Direction-conflicted genes. ")
bullet("Enrichment universe: the 7,845 measured genes represented in at least one tested KEGG pathway — of 17,887 genes on the "
       "GSE92502 array that map into the KEGG mouse gene system, the 10,042 that belong to no pathway cannot contribute to any "
       "overlap and are excluded. Hypergeometric test per pathway; BH FDR across all eligible pathways (pathway size in background "
       "≥ 5), including pathways with zero observed overlap; overlap ≥ 3 is a display filter only, applied after correction. ",
       bold_prefix="Background. ")
para("Interpretation rules were pre-registered before running: PPAR #1 and significant would be strong pathway-level "
     "replication; PPAR significant but not #1 would be meaningful partial replication; PPAR not significant would be reported "
     "internally as a non-replication, with no change to the threshold or analysis.", italic=True)

h1("4.  Results")
h2("4.1  Genome-wide response")
para("13,384 of 35,967 probes passed FDR < 0.05 (37%), a substantially broader differential-expression response than in "
     "GSE46495 (1,579 of 28,815 probes, 5.5%). The broader response — more samples (6 vs. 6), a different platform, and a "
     "different variance structure — is a legitimate reason to be cautious about comparing pathway ranks directly between the "
     "two datasets (§5). Of the significant probes, 11,930 mapped to a gene symbol, yielding 4,051 upregulated and 4,388 "
     "downregulated genes after excluding the 153 direction-conflicted genes.")

h2("4.2  Pathway enrichment")
para("30 upregulated pathways and 35 downregulated pathways passed FDR < 0.05 (of 363 eligible pathways in each direction). The "
     "top upregulated pathways were Proteasome (FDR 4.8 × 10⁻⁹), Peroxisome (1.2 × 10⁻⁷), and Spinocerebellar ataxia "
     "(1.2 × 10⁻⁶). PPAR signaling was significantly enriched (FDR 0.033) but ranked 26 of 30 — not the top hit. The broader "
     "fasting-associated metabolic pattern did recur: Peroxisome ranked #2, fatty-acid degradation #10 and AMPK signaling #11 "
     "(both FDR 7.0 × 10⁻⁴). Glucagon signaling did not reach significance under the corrected analysis (FDR 0.13, rank 48) and "
     "is not counted among the replicating pathways. Among downregulated pathways, steroid hormone biosynthesis ranked #8 "
     "(FDR 8.0 × 10⁻⁵), consistent with the build-versus-burn pattern reported in the packet.")

h2("4.3  Corrected panel-gene values (6 vs. 6)")
para("Table 1 gives the 12 panel genes in GSE92502 on the corrected 6-vs-6 samples. Ten of 12 pass FDR < 0.05; Becn1 and Atg12 "
     "do not. Ddit4 (log2FC +2.08) and Cdkn1a (+3.57) remain the strongest, matching the packet's 5-vs-5 values closely "
     "(Ddit4 +1.94, Cdkn1a +3.29).")

# ---------- Table 1 ----------
tbl = d.add_table(rows=1, cols=4)
tbl.style = "Table Grid"
tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
hdr = tbl.rows[0].cells
for i, txt in enumerate(["Gene", "log2FC (fasted − fed)", "p", "FDR"]):
    hdr[i].text = ""
    r = hdr[i].paragraphs[0].add_run(txt)
    r.bold = True
    r.font.size = Pt(9.5)
rows = [
    ("Ddit4", "+2.08", "3.2 × 10⁻³", "0.013"),
    ("Sesn2", "+0.91", "5.6 × 10⁻⁵", "0.001"),
    ("Cdkn1a", "+3.57", "2.3 × 10⁻⁵", "<0.001"),
    ("Ppara", "+0.72", "6.4 × 10⁻⁴", "0.004"),
    ("Fgf21", "+3.98", "4.2 × 10⁻⁵", "0.001"),
    ("Atg5", "+0.23", "7.5 × 10⁻³", "0.024"),
    ("Atg7", "+0.51", "3.9 × 10⁻⁴", "0.003"),
    ("Becn1", "−0.11", "0.22", "0.342"),
    ("Map1lc3b", "+1.06", "5.7 × 10⁻⁶", "<0.001"),
    ("Sqstm1", "+0.99", "7.7 × 10⁻⁷", "<0.001"),
    ("Ulk1", "+0.71", "4.5 × 10⁻⁵", "0.001"),
    ("Atg12", "+0.14", "0.065", "0.136"),
]
for gene, fc, p, fdr in rows:
    cells = tbl.add_row().cells
    for i, txt in enumerate([gene, fc, p, fdr]):
        cells[i].text = ""
        r = cells[i].paragraphs[0].add_run(txt)
        r.font.size = Pt(9.5)
cap = d.add_paragraph()
cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = cap.add_run("Table 1. The 12 prespecified panel genes in GSE92502, 6 fed vs. 6 fasted. Probe shown is the one with the largest "
                "absolute effect per gene (same optimistic selection rule as the packet); see §5.")
r.italic = True
r.font.size = Pt(9)

h1("5.  Interpretation and limitations")
para("By the pre-registered rules, this is meaningful partial pathway-level replication — not strong replication, and not "
     "non-replication. PPAR signaling is significantly enriched in the independent dataset, but it is not the top pathway there, "
     "so the claim must not be stated as “PPAR signaling replicated as the top pathway.” It did not. What did replicate is the "
     "broader fasting-associated metabolic pattern (peroxisome, AMPK, fatty-acid degradation), and the downregulation "
     "of steroid biosynthesis, consistent with the packet's build-versus-burn reading. One element of that pattern did not survive "
     "the corrected analysis: glucagon signaling, significant in the first run (FDR 0.037), is not significant after the BH-family "
     "correction (FDR 0.13), so it is not counted as replicated.")
para("Two cautions. First, GSE92502's differential-expression response is substantially broader than GSE46495's (37% vs. 5.5% of "
     "probes at FDR < 0.05), which changes the enrichment landscape and makes direct rank comparisons between the datasets "
     "unreliable; a pathway can be genuinely enriched yet rank lower when many more pathways pass significance. Second, the "
     "gene-level values in Table 1 carry the same probe-selection caveat disclosed in the packet: where a gene mapped to multiple "
     "probes, the probe with the largest absolute effect was used, which is optimistic. A strict replication claim requires a "
     "probe-selection rule fixed before viewing effects.")
para("The value of this check is that it was specified before the result was seen, run once, and reported as it came out — "
     "including the part that is messier than the ideal outcome. That is the standard the packet holds itself to, and this "
     "addendum is part of that record.")

h1("6.  Reproducibility")
para("Script 06_ppar_replication.py in the repository (scripts/) runs the full check from the repo root and writes "
     "data/genomewide_gse92502.csv, data/kegg_enrich_gse92502_up.csv, and data/kegg_enrich_gse92502_down.csv. "
     "The packet itself (research-packet.pdf) is unchanged; this addendum accompanies it.")

# ---------- footer with page numbers ----------
sec = d.sections[0]
footer = sec.footer.paragraphs[0]
footer.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = footer.add_run()
fld1 = docx.oxml.OxmlElement("w:fldChar")
fld1.set(docx.oxml.ns.qn("w:fldCharType"), "begin")
r._r.append(fld1)
r2 = footer.add_run()
instr = docx.oxml.OxmlElement("w:instrText")
instr.set(docx.oxml.ns.qn("xml:space"), "preserve")
instr.text = "PAGE"
r2._r.append(instr)
r3 = footer.add_run()
fld2 = docx.oxml.OxmlElement("w:fldChar")
fld2.set(docx.oxml.ns.qn("w:fldCharType"), "end")
r3._r.append(fld2)
r4 = footer.add_run(" of ")
r5 = footer.add_run()
fld3 = docx.oxml.OxmlElement("w:fldChar")
fld3.set(docx.oxml.ns.qn("w:fldCharType"), "begin")
r5._r.append(fld3)
r6 = footer.add_run()
instr2 = docx.oxml.OxmlElement("w:instrText")
instr2.set(docx.oxml.ns.qn("xml:space"), "preserve")
instr2.text = "NUMPAGES"
r6._r.append(instr2)
r7 = footer.add_run()
fld4 = docx.oxml.OxmlElement("w:fldChar")
fld4.set(docx.oxml.ns.qn("w:fldCharType"), "end")
r7._r.append(fld4)
for run in footer.runs:
    run.font.size = Pt(9)
    run.font.color.rgb = RGBColor(0x55, 0x55, 0x55)

d.save(DOCX)
print("saved", DOCX)

# convert to PDF with LibreOffice
pdf = DOCX.replace(".docx", ".pdf")
subprocess.run(["soffice", "--headless", "--convert-to", "pdf",
                "--outdir", OUT_DIR, DOCX], check=True,
               capture_output=True, text=True)
print("saved", pdf)
