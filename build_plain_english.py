"""Build the plain-English research summary as a Word doc.

Source: Disha's plain-English write-up (shared 2026-12-06), reproduced
verbatim except for two trivial typo fixes ("an stress-response" -> "a
stress-response"; missing space after a closing quote). Output: docx + PDF.
"""
import docx
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
import subprocess
import os

OUT_DIR = "/home/hatch/workspace/fasting-project/repo"
DOCX = os.path.join(OUT_DIR, "research-plain-english.docx")

d = docx.Document()
for s in d.sections:
    s.top_margin = Inches(1)
    s.bottom_margin = Inches(1)
    s.left_margin = Inches(1)
    s.right_margin = Inches(1)

style = d.styles["Normal"]
style.font.name = "Aptos"
style.font.size = Pt(11)
style.paragraph_format.space_after = Pt(7)
style.paragraph_format.line_spacing = 1.15


def h1(text):
    p = d.add_paragraph()
    p.paragraph_format.space_before = Pt(14)
    p.paragraph_format.space_after = Pt(5)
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


def para(text):
    return d.add_paragraph(text)


def bullet(text):
    return d.add_paragraph(text, style="List Bullet")


def quote(text):
    p = d.add_paragraph()
    p.paragraph_format.left_indent = Inches(0.3)
    r = p.add_run(text)
    r.italic = True
    return p


# ---------- title ----------
t = d.add_paragraph()
t.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = t.add_run("Your Research, Without the Statistics\nVocabulary Getting in the Way")
r.bold = True
r.font.size = Pt(16)

sub = d.add_paragraph()
sub.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = sub.add_run("Fasting resilience in mouse liver — a plain-English account  •  December 6, 2026")
r.italic = True
r.font.size = Pt(10)

# ---------- the question ----------
h1("The question you started with")
para("You were curious about fasting and healthy aging.")
para("You had noticed that some older people seemed to age remarkably well, and that fasting also appeared in some of the "
     "cultural and religious practices around you. You were not assuming fasting caused healthy aging. You were asking a "
     "narrower scientific question:")
quote("When an animal fasts, does the body switch on cellular programs associated with stress response, repair, and "
      "metabolic adaptation?")
para("And could you detect those changes in gene-expression data?")

h1("What you actually studied")
para("You used previously published data from experiments in which researchers measured gene activity in mouse liver.")
para("Think of a cell as having thousands of biological instructions. Measuring gene expression tells you something about "
     "which instructions the cell is using more or less strongly under a particular condition.")
para("You compared liver samples from:")
bullet("mice that had eaten normally, and")
bullet("mice that had fasted.")
para("So your basic question became:")
quote("Does fasting leave a recognizable fingerprint in the activity of liver genes?")

# ---------- Part 1 ----------
h1("Part 1: Your 12-gene hypothesis")
para("Instead of first looking through thousands of measurements and then choosing whichever genes looked exciting, you did "
     "something important.")
para("You went to the scientific literature first.")
para("From what was already known about cellular stress and repair, you selected 12 genes you thought might respond "
     "meaningfully to fasting, including genes such as Ddit4, Sesn2, Cdkn1a, Ppara, Fgf21, and several involved in autophagy.")
para("In plain English:")
quote("You made your guess before looking at the answer.")
para("That’s scientifically important because it reduces the temptation to find a pattern first and invent a story for it afterward.")

# ---------- Part 2 ----------
h1("Part 2: Could those 12 genes tell fasted mice from fed mice?")
para("You tested the 12-gene panel on a small initial dataset of 10 samples.")
para("The answer was yes.")
para("Using those 12 genes, your model classified 10 out of 10 samples correctly under leave-one-out cross-validation.")
para("When the model instead used all 28,815 microarray probes, it classified 9 out of 10 correctly.")
para("But this is where your interpretation matters.")
para("You are not claiming: “I proved 12 genes are better than 28,815 probes.” Ten samples are far too few for that conclusion.")
para("What you can say is: A small set of genes chosen beforehand for biological reasons contained enough information to "
     "distinguish the fasted and fed samples in this pilot dataset. That was interesting enough to investigate further.")

# ---------- Part 3 ----------
h1("Part 3: Then you stopped looking only at your 12 genes")
para("You asked a broader question:")
quote("Forget my hypothesis for a moment. What is the entire liver doing during fasting?")
para("So you tested gene expression across the entire microarray.")
para("That produces a statistical problem. If you test thousands of things, some will look significant simply by chance.")
para("You therefore applied Benjamini-Hochberg false-discovery-rate correction across all 28,815 probes.")
para("After that correction, 1,579 probes remained statistically significant, and five genes from your original 12-gene panel "
     "survived that genome-wide correction.")
para("In plain English:")
quote("Even after making the statistical standard much harder, there was still a substantial fasting signal.")

# ---------- Part 4 ----------
h1("Part 4: You asked what all those changing genes were actually doing")
para("A list of significant genes is not terribly satisfying.")
para("You wanted to know whether they belonged to common biological systems.")
para("So you performed KEGG pathway enrichment.")
para("Think of this as asking: If thousands of individual genes are changing, are an unusually large number of them members "
     "of the same biological machinery? In your first dataset, PPAR signaling was the strongest pathway result, with an "
     "extremely small FDR.")
para("You also saw pathways involving:")
bullet("fatty-acid degradation,")
bullet("peroxisomes,")
bullet("AMPK signaling,")
bullet("glucagon signaling.")
para("Together, you interpreted this cautiously as a fasting-associated metabolic pattern, broadly consistent with the liver "
     "shifting its priorities during fasting.")
para("This was much more interesting than one gene moving up or down because now you were seeing coordinated biological systems.")

# ---------- Part 5 ----------
h1("Part 5: Then you tried to break your own result")
para("This is where I think your project becomes much more scientifically interesting.")
para("You didn’t stop after getting a nice result.")
para("You found another dataset from a different experiment and asked:")
quote("Does this happen again?")
para("Some of it did.")
para("Ddit4 remained consistent across the datasets you examined.")
para("But Cdkn1a, another one of your strongest initial candidates, did not behave consistently in the third dataset.")
para("That is not something you hid.")
para("You investigated why.")
para("One plausible possibility was biological variation related to mouse strain, but you correctly stopped at plausible "
     "explanation. You have not established that strain caused the discrepancy.")
para("So your conclusion became more interesting than: “Look, my genes worked.” It became: Why does a stress-response signal "
     "remain stable in one biological context and change in another?")

# ---------- Part 6 ----------
h1("Part 6: Now you’ve tested the pathway story in another dataset")
para("Most recently, you applied the broader genome-wide/pathway analysis to GSE92502.")
para("And you did something very important beforehand: you established what the different outcomes would mean.")
para("You didn’t decide what counted as “replication” after seeing the result.")
para("And what came back was beautifully imperfect.")
para("PPAR signaling was significant, with FDR 0.033, but it ranked 26th of 30 significant pathways rather than first.")
para("So you cannot say: “PPAR replicated as the top pathway.” It didn’t. But several elements of the broader metabolic picture "
     "appeared again:")
bullet("Peroxisome: #2")
bullet("Fatty-acid degradation: #10")
bullet("AMPK signaling: #11")
bullet("PPAR signaling: #26")
para("Glucagon signaling, which looked significant in the first run, did not reach significance after the analysis was corrected "
     "(FDR 0.13), so it is not counted among the replicating pathways.")
para("So your current interpretation is:")
quote("The broader fasting-associated metabolic pattern shows meaningful replication, while the exact pathway ranking does not.")
para("That’s more nuanced and scientifically valuable than a simple yes/no.")
para("There is also an important difference between the datasets: GSE92502 showed a much broader expression response, with "
     "13,384 of 35,967 probes passing your FDR threshold, compared with a much smaller fraction in GSE46495.")
para("That difference itself deserves investigation rather than being smoothed away.")

# ---------- Part 2 (added 2026-12-06) ----------
h1("Part 2: So what have you actually discovered?")
para("Not:")
quote("Fasting makes you live longer.")
para("You absolutely have not demonstrated that.")
para("Not:")
quote("These 12 genes cause healthy aging.")
para("You haven’t demonstrated that either.")
para("And not:")
quote("PPAR is the master mechanism of fasting.")
para("Your replication result specifically argues against making something that strong.")
para("Your evidence currently supports a much narrower and more defensible picture: Fasting produces a detectable and coordinated "
     "change in mouse-liver gene expression. A small, biologically selected stress-response/repair panel captured part of that "
     "signal in your pilot dataset. Across independent datasets, some individual signals and several metabolic pathways recur, "
     "while others vary with experimental context. And that last part is becoming the interesting part.")

h1("What you don’t know yet")
para("Your research is now generating better questions than the one you started with.")

h2("Is this mainly a liver response?")
para("You’ve studied liver expression. You don’t yet know whether similar stress/repair programs appear across other tissues.")

h2("Why does Ddit4 appear robust while Cdkn1a varies?")
para("Strain may contribute. Experimental design may contribute. Timing may contribute. Something else may contribute.")
para("You don’t know yet.")

h2("Why is the genome-wide response so much broader in GSE92502?")
para("That’s worth understanding before interpreting pathway-rank differences too strongly.")

h2("How well would the 12-gene signal generalize?")
para("Ten initial samples are nowhere near enough to establish a robust classifier.")

h2("What does prediction actually mean biologically?")
para("A machine-learning model can separate two groups without necessarily discovering the biological mechanism separating them.")
para("That’s the question underneath your excellent Prompt 1 line:")
quote("Did the model find biology, or did it just get very good at the dataset?")

# ---------- Part 3 (added 2026-12-06) ----------
h1("Part 3: And the simplest description of your entire project")
para("If someone at RSI asked you over lunch, “So what did you actually do?”, I’d say: I wanted to know what fasting does to "
     "cellular stress and repair, so I started with twelve genes I chose from the literature before looking at the data. They "
     "could distinguish fasted from fed mouse-liver samples in a tiny pilot dataset, which made me curious enough to look "
     "genome-wide. I found a broader metabolic response involving PPAR, peroxisome, AMPK, fatty-acid metabolism, and glucagon "
     "signaling. Then I tried to replicate everything in independent datasets. Some signals held, some didn’t. Ddit4 was "
     "remarkably consistent; Cdkn1a wasn’t. And when I repeated the pathway analysis, the broader metabolic pattern remained, "
     "but PPAR was significant rather than the top pathway. So the project started as “does fasting activate repair-related "
     "biology?” and has become a much better question: “which parts of that response are actually robust across biological and "
     "experimental contexts?” That evolution is the research.")
para("You started looking for a pattern.")
para("Then you discovered that the much more interesting scientific problem is determining which parts of the pattern deserve "
     "to be believed.")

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

pdf = DOCX.replace(".docx", ".pdf")
subprocess.run(["soffice", "--headless", "--convert-to", "pdf",
                "--outdir", OUT_DIR, DOCX], check=True,
               capture_output=True, text=True)
print("saved", pdf)
