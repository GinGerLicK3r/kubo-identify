"""Build the supplement from saved results and pre-rendered equations/plots."""
from pathlib import Path
import csv
import json
import os
from xml.sax.saxutils import escape
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph, Table, TableStyle
from reportlab.lib.utils import ImageReader

ROOT = Path(__file__).resolve().parents[2]
ART = ROOT / "artifacts/paper_build"
OUTPUT = ROOT / "output/pdf/two_band_kubo_geometry_supplement.pdf"
OUTPUT.parent.mkdir(parents=True, exist_ok=True)
FONTS = Path(os.environ.get("QGEOM_PAPER_FONT_DIR", "C:/Windows/Fonts"))
for name, fn in [("Body", "times.ttf"), ("Bold", "timesbd.ttf"), ("Italic", "timesi.ttf"),
                 ("Sans", "arial.ttf"), ("SansBold", "arialbd.ttf"), ("Mono", "consola.ttf")]:
    pdfmetrics.registerFont(TTFont(name, str(FONTS / fn)))
pdfmetrics.registerFontFamily("Body", normal="Body", bold="Bold", italic="Italic", boldItalic="Bold")
pdfmetrics.registerFontFamily("Sans", normal="Sans", bold="SansBold", italic="Sans", boldItalic="SansBold")
INK = colors.HexColor("#182733")
BLUE = colors.HexColor("#285775")
TEAL = colors.HexColor("#247565")
LIGHT = colors.HexColor("#eff4f7")
GRAY = colors.HexColor("#596672")
W, H, M = 612, 792, 45
CW, GAP = 251, 20
FULL = 522
STYLES = {
    "body": ParagraphStyle("body", fontName="Body", fontSize=10.5, leading=13.6, textColor=INK),
    "small": ParagraphStyle("small", fontName="Body", fontSize=9.2, leading=11.7, textColor=INK),
    "caption": ParagraphStyle("caption", fontName="Body", fontSize=9, leading=11.5, textColor=INK),
    "head": ParagraphStyle("head", fontName="SansBold", fontSize=10.5, leading=13.5, textColor=BLUE),
    "title": ParagraphStyle("title", fontName="Bold", fontSize=20, leading=23, alignment=1, textColor=INK),
    "sub": ParagraphStyle("sub", fontName="Sans", fontSize=9, leading=12, alignment=1, textColor=GRAY),
    "mono": ParagraphStyle("mono", fontName="Mono", fontSize=8.5, leading=11, textColor=INK),
}
c = canvas.Canvas(str(OUTPUT), pagesize=(W, H), pageCompression=1)
c.setTitle("Sparse Identification of Two-Band Kubo Geometry: Supplementary Material")
c.setAuthor("Q1_2B project documentation")
c.setSubject("Frozen sparse-regression evidence; Nguyen-Kozii reduced static interband kernel")
layout = []

def para(text, x, y, width, style="body", gap=7):
    p = Paragraph(text, STYLES[style])
    _, height = p.wrap(width, H)
    if y - height < 49:
        raise ValueError(f"Page {c.getPageNumber()} overflow at {text[:70]}: {y-height}")
    p.drawOn(c, x, y - height)
    layout.append({"page": c.getPageNumber(), "type": style, "bottom": round(y-height, 2)})
    return y - height - gap

def heading(text, x, y, width=FULL):
    return para(text, x, y, width, "head", 9)

def eq(name, x, y, width, number=None, size=11.5):
    reader = ImageReader(str(ART / f"eq_{name}.png"))
    iw, ih = reader.getSize()
    desired = iw * 72 / 400 * size / 18
    dw = min(desired, width - (30 if number else 0))
    dh = dw * ih / iw
    if y-dh < 50:
        raise ValueError(f"Equation overflow {name}")
    c.drawImage(reader, x + (width-dw)/2 - (7 if number else 0), y-dh,
                dw, dh, mask="auto")
    if number:
        c.setFont("Body", 9)
        c.setFillColor(INK)
        c.drawRightString(x+width, y-dh/2-3, f"(S{number})")
    return y - dh - 8

def figure(name, x, y, width):
    reader = ImageReader(str(ART / name))
    iw, ih = reader.getSize()
    height = width*ih/iw
    c.drawImage(reader, x, y-height, width, height, mask="auto")
    return y-height-6

def table(rows, x, y, widths, font=9, align="CENTER"):
    cooked = [[Paragraph(str(v), ParagraphStyle("cell", fontName="SansBold" if i == 0 else "Body",
               fontSize=font, leading=font+2, textColor=INK, alignment=0 if j == 0 else 1))
               for j, v in enumerate(row)] for i, row in enumerate(rows)]
    t = Table(cooked, colWidths=widths, hAlign="LEFT")
    t.setStyle(TableStyle([("BACKGROUND", (0,0),(-1,0), LIGHT),
        ("LINEABOVE", (0,0),(-1,0), .8, BLUE), ("LINEBELOW", (0,0),(-1,0), .5, BLUE),
        ("LINEBELOW", (0,-1),(-1,-1), .6, BLUE),
        ("VALIGN", (0,0),(-1,-1), "MIDDLE"),
        ("TOPPADDING", (0,0),(-1,-1), 5), ("BOTTOMPADDING", (0,0),(-1,-1), 5)]))
    _, height = t.wrap(sum(widths), H)
    assert y-height > 49, ("table overflow", y-height)
    t.drawOn(c,x,y-height)
    return y-height-10

def page(label):
    c.setFillColor(GRAY)
    c.setFont("Sans", 8)
    c.drawString(M, 762, "Q1_2B  |  SUPPLEMENTARY MATERIAL")
    c.drawRightString(W-M, 762, label)
    c.setStrokeColor(colors.HexColor("#c8d4dc"))
    c.line(M, 754, W-M, 754)
    c.line(M, 39, W-M, 39)
    c.setFont("Sans", 7.7)
    c.drawString(M, 26, "Frozen evidence through Q1_2B_T006  |  16 October 2026")
    c.drawRightString(W-M, 26, f"S{c.getPageNumber()}")

def endpage():
    c.showPage()

def jread(p):
    return json.loads((ROOT/p).read_text(encoding="utf-8-sig"))

freeze = jread("workflow/outbox/Q1_2B_T005/SELECTION_FREEZE.json")
prim = {h:jread(f"workflow/outbox/Q1_2B_T006/PRIMARY_{h}.json") for h in ("H7","H8")}

# S1. System first, followed by the experiment's Hamiltonian and observables.
page("PHYSICS SYSTEM")
y = para("Sparse Identification of Quantum-Geometric<br/>Contributions to a Two-Band Kubo Response", M, 735, FULL, "title", 10)
y = para("Supplementary methods and conference-style research overview<br/>Numerical evidence for a fixed sparse model; scientific review of the final test remains pending", M, y, FULL, "sub", 14)
y = para("<b>Abstract.</b> We study the first spatial-gradient contribution to the reduced static interband conductivity of a two-dimensional two-band insulator. Independent matrix Kubo labels and numerical projector geometry define a supervised coefficient-identification problem. LASSO selects three of twelve energy/geometric candidates, followed by an unpenalized least-squares refit. Frozen predictions on two reserved Hamiltonians differ from direct Kubo labels by 0.0801% and 0.1007% in relative L2 norm. The selected structure agrees with the supplied Nguyen-Kozii manuscript. This is sparse linear regression with no trained neural network.", M, y, FULL, "body", 17)
y = heading("S1. PHYSICAL SYSTEM AND HAMILTONIAN", M, y)
y = para("The system is clean, periodic, noninteracting, and insulating at zero temperature. The valence band V is occupied and the conduction band C is empty, with chemical potential μ = 0. We use e = ℏ = a<sub>lattice</sub> = 1 and the Brillouin zone [−π, π)<super>2</super>. The two orbitals form a 2 × 2 Bloch Hamiltonian; σ denotes Pauli matrices.", M, y, FULL)
y = eq("ham", M, y, FULL, 1, 13)
top = y-4
x1,x2 = M,M+CW+GAP
yl = heading("A. Explicit numerical family",x1,top,CW)
for name in ("d0","dx","dy","dz"):
    yl=eq(name,x1,yl,CW,size=10.7)
yl=para("The twelve real parameters are listed in Table SIII. This family supplies eight distinct Hamiltonians for the experiment; it is separate from the manuscript's three-band numerical example.",x1,yl,CW)
yl=eq("energy",x1,yl,CW,2)
yl=eq("slope",x1,yl,CW,3)
yl=para("The gap Δ is positive. The scalar tilt d<sub>0</sub> changes the band-energy slopes S<sub>i</sub> without changing the eigenspace geometry. Both energy and geometry enter the candidate response.",x1,yl,CW)
yr=heading("B. Numerical quantum metric",x2,top,CW)
yr=para("Let P be the occupied-band projector obtained from numerical eigenvectors. On a periodic N × N mesh with N = 256 and h = 2π/N, define centered differences P<sub>i</sub> and the gauge-invariant metric:",x2,yr,CW)
yr=eq("fd",x2,yr,CW,4)
yr=eq("geom",x2,yr,CW,5)
yr=para("The derivatives D<sub>x</sub>g<sub>xy</sub><super>FD</super> and D<sub>y</sub>g<sub>xx</sub><super>FD</super> use the same periodic centered stencil. These finite-difference quantities are the actual learning inputs.",x2,yr,CW)
yr=para("The analytic expression g<sub>ij</sub> = (∂<sub>i</sub>n · ∂<sub>j</sub>n)/4, with n = d/|d|, is evaluated only as a diagnostic. It does not replace numerical geometry in the fit or the primary final test.",x2,yr,CW)
endpage()

# S2. Direct matrix label path and exact scope of conductivity.
page("KUBO TARGET")
y=heading("S2. REDUCED STATIC INTERBAND KUBO FORMULA",M,733)
y=para("The supplied manuscript [1], Eqs. (3), (4), and (12), fixes the current vertices and local momentum routing. Write q = q<sub>x</sub>x̂. The occupied state stays at k, the empty state is at k + q, and each current vertex is at k + q/2. This routing is part of the definition of the pointwise label.",M,y,FULL)
y=eq("current",M,y,FULL,6)
y=eq("F",M,y,FULL,7,12)
y=eq("G",M,y,FULL,8,12)
y=eq("K",M,y,FULL,9,12)
y=eq("sym",M,y,FULL,10,12)
y=eq("sigma",M,y,FULL,11,12)
top=y-5
yl=heading("A. Labels independent of metric features",x1,top,CW)
yl=para("The implementation differentiates Eq. (S9) directly at q = 0. All matrices below are evaluated at k; a prime means ∂/∂q<sub>x</sub> at zero, and J<sub>i,x</sub> = ∂<sub>x</sub>J<sub>i</sub>.",x1,yl,CW)
yl=eq("qder",x1,yl,CW,12)
yl=eq("fder1",x1,yl,CW,size=10.5)
yl=eq("fder2",x1,yl+5,CW,13,size=10.5)
yl=eq("gder",x1,yl,CW,14)
yl=eq("target",x1,yl,CW,15)
yl=para("Here ε<sub>C,x</sub> is the conduction-band expectation of J<sub>x</sub>. No quantum metric or candidate coefficient is supplied to this label path. Earlier calibration also compared it with centered finite-q differences of the ordered amplitudes.",x1,yl,CW)
yr=heading("B. Which conductivity is represented?",x2,top,CW)
yr=para("The symmetric kernel K<sub>S</sub> is imaginary and odd in q<sub>x</sub>: K<sub>S</sub> = i q<sub>x</sub>Y<sub>K</sub> + O(q<sub>x</sub><super>3</super>). The antisymmetric xy/yx channel is even in q<sub>x</sub> and its first-order coefficient vanishes in this target.",x2,yr,CW)
yr=para("Equation (S11) gives the corresponding reduced conductivity contribution. The source's common e<super>2</super>/ℏ prefactor is unity in our convention. The experiment fits the local coefficient Y<sub>K</sub>(k), before Brillouin-zone integration.",x2,yr,CW)
yr=para("The source has already removed a full-derivative term before Eq. (12). The present calculation therefore covers that reduced static interband paramagnetic kernel. It does not compute a completed dc response including every diamagnetic and intraband contribution, finite-frequency optical response, second-order q terms, or a three-band extension.",x2,yr,CW)
yr=para("Re-centering both states about k would change the local target by derivative terms. Keeping the manuscript's routing is essential when identifying a pointwise geometric formula.",x2,yr,CW)
endpage()

# S3. A vector architecture diagram of the actual sparse regression.
page("LEARNING MODEL")
y=heading("S3. MODEL SETUP: LASSO SELECTION AND LEAST-SQUARES REFIT",M,733)
y=para("There are twelve candidate inputs, twelve scalar linear weights, and one scalar output per momentum point. No hidden layer, activation, neural-network optimizer, or trained neural network is used. The supplied energy basis makes coefficient functions learnable through a finite set of constants.",M,y,FULL)
diagram_top=y-2
def box(x,y,w,h,text,color=BLUE):
    c.setFillColor(LIGHT); c.setStrokeColor(color)
    c.roundRect(x,y-h,w,h,5,fill=1,stroke=1)
    p=Paragraph(text,ParagraphStyle("box",fontName="Sans",fontSize=9,leading=12,alignment=1,textColor=INK))
    _,ph=p.wrap(w-12,h)
    p.drawOn(c,x+6,y-h/2-ph/2)
def arrow(xa,ya,xb,yb,color=BLUE):
    c.setStrokeColor(color);c.setFillColor(color);c.setLineWidth(1)
    c.line(xa,ya,xb,yb)
    import math
    a=math.atan2(yb-ya,xb-xa)
    p=c.beginPath();p.moveTo(xb,yb)
    p.lineTo(xb-5*math.cos(a-.5),yb-5*math.sin(a-.5))
    p.lineTo(xb-5*math.cos(a+.5),yb-5*math.sin(a+.5));p.close()
    c.drawPath(p,fill=1,stroke=0)
box(M,diagram_top,120,45,"Hamiltonian H(k)<br/>and its derivatives")
box(M+159,diagram_top,173,45,"Independent Kubo path<br/>supervised labels Y<sub>K</sub>")
arrow(M+120,diagram_top-22.5,M+159,diagram_top-22.5)
box(M,diagram_top-68,120,54,"Energies + numerical P<br/>4 geometric blocks<br/>× 3 energy weights")
arrow(M+60,diagram_top-45,M+60,diagram_top-68)
box(M+159,diagram_top-68,173,54,"12 columns X → training RMS<br/>LASSO: 31 penalties<br/>7 distinct support refits")
arrow(M+120,diagram_top-95,M+159,diagram_top-95)
arrow(M+245,diagram_top-45,M+245,diagram_top-68)
box(M+373,diagram_top-68,149,54,"H5/H6 select support<br/>3 coefficients frozen<br/>H7/H8: prediction only",TEAL)
arrow(M+332,diagram_top-95,M+373,diagram_top-95)
y=diagram_top-134
y=para("<b>FIG. S1.</b> Actual learning architecture and data flow. The Hamiltonian supplies two independent computational paths. Labels supervise coefficient selection; geometric features do not enter the Kubo-label formula. The final predictor is the dot product Xβ, with only three nonzero weights.",M,y,FULL,"caption",12)
y=table([["Block Bα", "Definition", "Weights applied to each block"],
         ["Mx", "(Sx/E0) gxy", "E0/Δ, 1, Δ/E0"], ["My", "(Sy/E0) gxx", "E0/Δ, 1, Δ/E0"],
         ["Dx", "Dx gxy", "E0/Δ, 1, Δ/E0"], ["Dy", "Dy gxx", "E0/Δ, 1, Δ/E0"]],M,y,[75,190,257],9)
y=para("<b>TABLE SI.</b> Twelve fixed candidates X<sub>αr</sub> = B<sub>α</sub>(Δ/E<sub>0</sub>)<super>r</super>, r = −1, 0, 1, with E<sub>0</sub> = 1. All metrics in the library use finite differences. Columns are ordered block by block; indices start at zero.",M,y,FULL,"caption",12)
top=y
yl=heading("A. Objective and coefficient functions",x1,top,CW)
yl=eq("functions",x1,yl,CW,16)
yl=eq("scale",x1,yl,CW,17,10.5)
yl=eq("lasso",x1,yl,CW,18)
yl=para("Training uses y = Re Y<sub>K</sub>. Columns are RMS-scaled without centering; the response is not rescaled. There is no intercept or sign constraint. Physical coefficients are β<sub>j</sub> = b<sub>j</sub>/s<sub>j</sub>.",x1,yl,CW,"small")
yl=para("The fixed path is λ<sub>r</sub> = λ<sub>max</sub>10<super>−5r/30</super>, r = 0,...,30, with λ<sub>max</sub> = max<sub>j</sub>|Z<sub>j</sub><super>T</super>y|/M. Cyclic coordinate descent uses KKT checks and active-set acceleration [2].",x1,yl,CW,"small")
yr=heading("B. Whole-Hamiltonian splits and freeze",x2,top,CW)
yr=para("H1-H4 provide 262,144 training rows; H5/H6 provide 131,072 validation rows. Each model uses 65,536 momentum points. No random momentum split is used.",x2,yr,CW,"small")
yr=para("Each distinct nonempty LASSO support receives an unpenalized OLS refit. Require relative L2 error &lt; 1% on both validation Hamiltonians; then choose the smallest support, lowest equal-Hamiltonian RMS error, and larger first λ for ties within 10<super>−12</super>.",x2,yr,CW,"small")
yr=para("Freeze the vector before inspecting source coefficients or H7/H8 outcomes. Final testing adds 131,072 rows and performs zero fits. Full OLS and eleven Ridge fits are separate baselines, not the selection rule.",x2,yr,CW,"small")
endpage()

# S4. Primary result, plots from full-grid records and small witnesses.
page("FROZEN RESULT")
y=heading("S4. LEARNED FORMULA AND COMPARISON WITH KUBO",M,733)
y=para("The selected indices are [0, 3, 7]: the inverse-gap Mx and My terms and the unweighted Dx term. The other nine coefficients are exactly zero in the saved vector. The frozen result is",M,y,FULL)
y=eq("learned",M,y,FULL,19,12)
y=para("After selection was frozen, comparison with the two-band reduction of the supplied manuscript gave",M,y,FULL)
y=eq("source",M,y,FULL,20,12)
y=figure("full_grid_errors.png",M,y,FULL)
y=para("<b>FIG. S2.</b> Full-grid prediction error against independent Kubo labels at N = 256 (65,536 points per Hamiltonian). Bars show 100R<sub>H</sub>; values are percentages. H5/H6 selected the model. H7/H8 were reserved until the coefficient vector was frozen. These are deterministic numerical discrepancies, not statistical error bars.",M,y,FULL,"caption",12)
y=figure("coefficient_witness.png",M,y,FULL)
y=para("<b>FIG. S3.</b> (a) Relative magnitude deviations of the three fitted coefficients from (1, −1, −1). (b) The four saved witness points from each final-test Hamiltonian, plotted against the identity line. Panel (b) contains only eight audit witnesses; full-grid accuracy is quantified in Fig. S2 and Table SII.",M,y,FULL,"caption",10)
y=para("The selected three-column scaled design has rank 3 and condition number 1.094, compared with rank 12 and condition number 199.4 for the complete scaled library. The validation aggregate is 0.0955532%; the frozen final-test aggregate is 0.0909706%. This establishes coefficient recovery within the prescribed candidate library and Hamiltonian family.",M,y,FULL)
endpage()

# S5. Distinguish analytic/FD representations and list exact Hamiltonians.
page("VALIDATION AND PARAMETERS")
y=heading("S5. NUMERICAL COMPARISON AND LIMITS OF THE CLAIM",M,733)
y=eq("error",M,y,FULL,21,12)
y=table([["Predictor versus direct Kubo", "H7: relative L2", "H8: relative L2"],
 ["Frozen sparse model, FD geometry", "8.006531 × 10<super>−4</super>", "1.007018 × 10<super>−3</super>"],
 ["Source coefficients, FD geometry", "1.101705 × 10<super>−3</super>", "1.546788 × 10<super>−3</super>"],
 ["Source coefficients, analytic geometry", "7.251123 × 10<super>−16</super>", "6.410903 × 10<super>−16</super>"],
 ["Full OLS baseline, FD geometry", "5.805998 × 10<super>−4</super>", "1.127167 × 10<super>−3</super>"],
 ["Selected Ridge baseline, FD geometry", "5.806398 × 10<super>−4</super>", "1.127455 × 10<super>−3</super>"]],M,y,[260,131,131],9)
y=para("<b>TABLE SII.</b> Dimensionless relative errors, not percentages. The analytic comparison is a diagnostic of the formula and label path. The learned predictor uses finite-difference geometry. Its coefficient offsets therefore do not contradict the analytic agreement at floating-point precision.",M,y,FULL,"caption",12)
models=jread("configs/Q1_2B_T005.json")["models"]+jread("configs/Q1_2B_T006.json")["models"]
rows=[["Parameter"]+[m["case_id"] for m in models]]
for key in ["s","tx","ty","u","v","m","zx","zy","zm","a","b","c"]:
    rows.append([key]+[f'{m[key]:.2f}' for m in models])
y=table(rows,M,y,[66]+[57]*8,8.6)
y=para("<b>TABLE SIII.</b> Exact parameters of Eq. (S1). H1-H4 train; H5/H6 validate; H7/H8 are the frozen final test. The minimum direct gaps of H7/H8 are 3.760 and 3.633, respectively, with μ = 0 inside each gap.",M,y,FULL,"caption",10)
top=y
yl=heading("A. Why the target is pointwise",x1,top,CW)
yl=eq("integral",x1,yl,CW,22,10.5)
yl=para("A periodic total derivative integrates to zero. Integrated conductivity alone therefore cannot fix the coefficient of ∂<sub>x</sub>g<sub>xy</sub>. The local Kubo labels retain that information, subject to the fixed momentum routing.",x1,yl,CW,"small")
yr=heading("B. Scope and scientific status",x2,top,CW)
yr=para("The tensor blocks and three energy weights were supplied. Their selection is not unrestricted tensor or function discovery, a universal proof, or a novelty claim. T006 passed its numerical gates and awaits scientific review. H1-H8 are now exposed; any later tuning requires a new evaluation protocol.",x2,yr,CW,"small")
endpage()

# S6. Exact safe usage and evidence provenance.
page("REPRODUCIBILITY")
y=heading("S6. SOFTWARE, EVIDENCE, AND EXACT USAGE",M,733)
y=para("The canonical repository is <b>quantum_geometry_discovery</b>, connected to GitHub <b>GinGerLicK3r/kubo-identify</b>. The current program is the Q1_2B workflow described here. Existing commands below inspect frozen results and verify provenance; they do not train a new model or execute another physics sweep.",M,y,FULL)
y=heading("A. Run in Windows PowerShell on the current machine",M,y)
commands=[
 "Set-Location 'D:\\Machine Learning And Quantum Geometry\\quantum_geometry_discovery'",
 "$py = 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe'",
 '$env:PYTHONPATH = "$PWD\\src"',
 '$env:PYTHONDONTWRITEBYTECODE = "1"',
 '$env:OPENBLAS_NUM_THREADS = "1"',
 '$env:OMP_NUM_THREADS = "1"',
 '& $py -m qgeom summary',
 '& $py -m qgeom verify',
 '& $py -m unittest discover -s tests -p test_evidence.py -v',
]
for cmd in commands:
    y=para(escape(cmd),M+9,y,FULL-18,"mono",3)
y-=7
y=para("The explicit Python path selects the tested Python 3.13.1 environment with NumPy 2.2.2. On another machine, use Python ≥ 3.10 and NumPy ≥ 1.24; from the repository root, install the project with <font name='Mono'>python -m pip install -e .</font>, then run the same module commands. A source checkout containing the frozen workflow packets is required.",M,y,FULL,"small",12)
top=y
yl=heading("B. What the commands establish",x1,top,CW)
yl=para("<b>summary</b> prints the model identity, data splits, selected terms, coefficients, held-out errors, and review state. <b>verify</b> checks packet hashes, frozen coefficient identity, saved full-grid sufficient statistics, witness predictions, source integrity, and the historical ledger.",x1,yl,CW,"small")
yl=para("The cleanup audit passed 1,364 checks and four portable tests. All 16 retained Q1 scientific modules match the frozen executed-source snapshots. No Hamiltonians were solved and no coefficients were refitted while producing this document.",x1,yl,CW,"small")
yl=para("Historical scripts and <font name='Mono'>tests/test_q1*.py</font> encode previously authorized research tickets. They are not ordinary smoke tests. A new scientific run needs a separately authorized ticket, preserved budgets, and a valid exposure protocol.",x1,yl,CW,"small")
yl=heading("C. Scientific execution record",x1,yl,CW)
yl=para("T001 established independent Kubo labels and numerical geometry. T002 fitted the calibration library. T003 tested frozen transfer. T004 refined the grid to N = 256. T005 selected the twelve-candidate model on H1-H6. T006 evaluated frozen predictions on H7/H8 with two base solve blocks, 131,072 samples, zero shifted solves, and zero fits.",x1,yl,CW,"small")
yr=heading("D. Evidence map and reproducible figures",x2,top,CW)
for text in [
 "<font name='Mono'>configs/Q1_2B_T005.json</font> and <font name='Mono'>Q1_2B_T006.json</font>: model family, grids, splits, and numerical settings.",
 "<font name='Mono'>workflow/outbox/Q1_2B_T005/</font>: selection freeze, fit diagnostics, and executed source. <font name='Mono'>Q1_2B_T006/</font>: untouched frozen predictions, source diagnostics, and witnesses.",
 "<font name='Mono'>workflow/state.json</font> and <font name='Mono'>budget_ledger.csv</font>: review state and cumulative historical accounting. Frozen packets preserve prior provenance even where retired branches are mentioned.",
 "<font name='Mono'>docs/paper/make_figures.py</font> reads only saved outputs. <font name='Mono'>build_pdf.py</font> assembles this document. Matplotlib and ReportLab are document-build dependencies; see the adjacent build instructions.",
]: yr=para(text,x2,yr,CW,"small")
yr=heading("References",x2,yr,CW)
yr=para("[1] P. Nguyen and V. Kozii, <i>Quantum Geometry Description of Conductivity in an Inhomogenous Electric Field</i>, user-supplied manuscript, Eqs. (3), (4), and (12). The repository preserves the supplied PDF and source contract; no publication status is assumed.",x2,yr,CW,"small")
yr=para("[2] R. Tibshirani, Regression Shrinkage and Selection Via the Lasso, <i>J. R. Stat. Soc. B</i> <b>58</b>, 267-288 (1996). <link href='https://doi.org/10.1111/j.2517-6161.1996.tb02080.x' color='#285775'>doi:10.1111/j.2517-6161.1996.tb02080.x</link>.",x2,yr,CW,"small")
endpage()
c.save()
(ART/"layout_audit.json").write_text(json.dumps(layout,indent=2),encoding="utf-8")
print(OUTPUT)
