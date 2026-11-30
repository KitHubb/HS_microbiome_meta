"""A1 layout and Korean design notes, composed from vector analysis panels."""
from pathlib import Path
from io import BytesIO
import sys
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph
from reportlab.lib.units import mm
from pypdf import PdfReader, PdfWriter, Transformation

sys.stdout.reconfigure(encoding="utf-8")
root = Path(__file__).resolve().parents[2]
out = root / "result/04_basic_analysis/poster_theme_proposal_20261130"
fonts = Path("C:/Windows/Fonts")
for name, filename in [("Arial", "arial.ttf"), ("Arial-Bold", "arialbd.ttf"), ("Malgun", "malgun.ttf"), ("Malgun-Bold", "malgunbd.ttf")]:
    pdfmetrics.registerFont(TTFont(name, str(fonts / filename)))
pdfmetrics.registerFontFamily("Arial", normal="Arial", bold="Arial-Bold")
pdfmetrics.registerFontFamily("Malgun", normal="Malgun", bold="Malgun-Bold")
ink, teal, gray = "#202A30", "#007EA4", "#52616B"
W, H = 594 * mm, 841 * mm
b = BytesIO()
c = canvas.Canvas(b, pagesize=(W, H))

def text(x, y, value, size=17, color=ink, bold=False, korean=False):
    c.setFillColor(HexColor(color))
    font = ("Malgun" if korean else "Arial") + ("-Bold" if bold else "")
    c.setFont(font, size)
    c.drawString(x * mm, H - y * mm, value)

def para(x, y, width, value, size=17, color=ink, korean=False, leading=None):
    st = ParagraphStyle("p", fontName="Malgun" if korean else "Arial", fontSize=size,
                        leading=leading or size * 1.32, textColor=HexColor(color))
    p = Paragraph(value, st)
    _, ph = p.wrap(width * mm, 800)
    p.drawOn(c, x * mm, H - y * mm - ph)
    return ph / mm

def line(x1, y, x2, color="#D6E3E8", thickness=0.8):
    c.setStrokeColor(HexColor(color)); c.setLineWidth(thickness)
    c.line(x1 * mm, H-y * mm, x2 * mm, H-y * mm)

def heading(x, y, width, letter, title):
    text(x, y, letter, 24, teal, True)
    text(x + (23 if len(letter) > 1 else 12), y, title, 23, ink, True)
    line(x, y + 4, x + width)

# Layout is deliberately not copied from the reference poster.
text(18, 24, "HS MICROBIOME  /  THEME & LAYOUT PROPOSAL", 14, teal, True)
text(18, 47, "Meta-analysis of the Skin Microbiome", 46, ink, True)
text(18, 66, "in Hidradenitis Suppurativa", 46, ink, True)
text(18, 79, "Existing analysis results  |  A1 portrait  |  30 November 2026", 16, gray)
line(18, 86, 576, teal, 2)

text(18, 101, "Research question", 22, teal, True)
para(18, 107, 230, "Which HS-associated changes in skin microbial composition recur across studies? Compare diversity, genus effects and prediction across independent cohorts.", 17)
text(260, 101, "Analysis overview", 22, teal, True)
para(260, 107, 316, "Study-specific 16S processing and genus-level integration. Descriptive analysis: <b>5 studies, 319 samples, 127 participants</b>. Effect models and validation use their prespecified study subsets; sample and participant counts remain distinct.", 17)

heading(18, 154, 230, "A", "Composition by study")
heading(260, 154, 316, "B", "Alpha diversity by study")
para(18, 319, 230, "Subject-weighted means; fixed reference genera + Other. All five studies retain their available clinical groups.", 13, gray)
para(260, 319, 316, "Observed richness and Shannon diversity; approved study-specific rarefaction depths. Hsu remains labelled HS; Naik HSL/HSN labels are inferred.", 13, gray)

heading(18, 355, 230, "C", "Beta diversity")
heading(260, 355, 316, "D", "Genus effects and composition")
para(18, 549, 230, "Top: before adjustment. Bottom: study-adjusted display. Colour identifies study (left) or HC/HS (right); site shapes are omitted for the poster.", 13, gray)
para(18, 573, 230, "Statistics use the HSL/unclassified HS versus HC common-site subset (123 participants). The displayed HS group also includes HSN. Adjusted tests are exploratory; p and BH q are retained in the workbook.", 12, gray)
para(260, 573, 316, "Points: individual study effects; diamonds: pooled effects with 95% CI. Stars: one-stage BH q. † I² ≥ 50%. Heatmap: sample CLR z-scores; 3 studies, 192 samples. One-stage models include 4 studies.", 12, gray)

heading(18, 615, 558, "E–G", "Prediction across studies")
text(18, 628, "E   Validation performance", 16, ink, True)
text(190, 628, "F   Macro-average ROC", 16, ink, True)
text(362, 628, "G   Training × test AUROC", 16, ink, True)
para(18, 773, 558, "Participant-level evaluation: 3 studies, N = 81. CV is blue and LOSO is gold in both panels. Matrix diagonals show CV medians; off-diagonals show directional CSV. † Naik training/CV is exploratory. Inferred labels and small test cohorts limit generalisation.", 12, gray)
line(18, 799, 576, teal, 1.2)
text(18, 811, "Design principle", 17, teal, True)
para(78, 805, 498, "Shared typography and line weights, stable scientific colour keys, and white space around every result. Authors, affiliations, references and the final conclusion can occupy the reserved header/footer space in the production poster.", 13, gray)
text(18, 832, "DESIGN PROPOSAL ONLY · Numerical results preserved · Original analysis reports unchanged", 10, gray)
c.showPage(); c.save(); b.seek(0)
poster = PdfReader(b).pages[0]
panels = [("A_composition",18,167,230,145), ("B_alpha",260,167,316,145),
          ("C_beta",18,369,230,172), ("D_meta_analysis",260,369,316,196),
          ("E_validation",18,635,160,132), ("F_ROC",190,635,160,132), ("G_AUROC_matrix",362,635,214,132)]
for name,x,y,w,h in panels:
    p = PdfReader(out / f"{name}.pdf").pages[0]
    sx, sy = w * mm / float(p.mediabox.width), h * mm / float(p.mediabox.height)
    assert abs(sx - 1) < .002 and abs(sy - 1) < .002, (name, sx, sy)
    poster.merge_transformed_page(p, Transformation().translate(x * mm, H - (y+h) * mm))

# Page 2: the reproducible physical-size specification, not another poster layout.
W, H = 420 * mm, 297 * mm
b2=BytesIO(); c=canvas.Canvas(b2, pagesize=(W,H))
text(16, 23, "같은 포스터로 보이게 만드는 plot 규칙", 29, ink, True, True)
para(16, 30, 388, "참고 PDF의 청록 포인트·흰 배경·절제된 선을 가져오고, 연구 결과의 색상 의미는 유지한 제안입니다. 숫자는 모두 A1 최종 배치에서의 실제 크기입니다.", 13, gray, True)
line(16, 47, 404, teal, 1.5)
text(16, 61, "01  배치", 18, teal, True, True)
para(16, 67, 120, "첫 줄  조성 | Alpha<br/>둘째 줄  Beta | Forest + heatmap<br/>셋째 줄  성능 | ROC | AUROC 행렬<br/><br/>조성과 Alpha는 같은 연구 순서로 읽습니다. 긴 균 이름을 읽어야 하는 메타분석에 폭을 더 줍니다. 배경 사진은 결과 영역 밖으로 이동합니다.", 12, ink, True)
text(150, 61, "02  실제 출력 크기", 18, teal, True, True)
rows=[("폰트", "Arial / 축 제목 14 pt"), ("눈금·범례", "12 pt 중심 (밀집 범례 10.5–11 pt)"), ("축선·눈금선", "0.8 pt = ggplot linewidth 0.28 mm"), ("타원 / ROC", "1.0 pt / 1.4 pt"), ("PCoA 점", "geom_point: size = 2.0, alpha = 0.7"), ("ML 요약점", "geom_point: size = 3.2, stroke = 0.75"), ("통계표", "11.5 pt, 흰 배경 투명도 50%"), ("간격", "바깥 여백 18 mm / 열 간격 12 mm")]
for i,(a,bv) in enumerate(rows):
    yy=71+i*10
    text(150,yy,a,11.5,ink,True,True); text(202,yy,bv,11.5,ink,False,True)
line(150,149,404)
para(150,154,254,"모든 점을 같은 크기로 만들 필요는 없습니다. 285개 좌표가 겹치는 PCoA는 작게, 연구별 요약값은 크게 표시하되 같은 역할에는 같은 값을 씁니다. ggplot의 linewidth 단위(mm)와 PPT의 선 굵기(pt)를 혼동하지 않습니다.",11.5,gray,True)

text(16, 170, "03  색은 ‘역할’에 맞춰 고정", 18, teal, True, True)
swatches=[("Theme", "#007EA4"),("HC", "#4477AA"),("HSL / beta HS", "#CC3311"),("HSN", "#EE7733"),("HS (Hsu alpha)", "#AA3377"),("CV", "#0072B2"),("LOSO", "#D8A700")]
for i,(label,col) in enumerate(swatches):
    x=16+i*55
    c.setFillColor(HexColor(col)); c.rect(x*mm,H-189*mm,44*mm,8*mm,fill=1,stroke=0)
    text(x,196,label,11,ink); text(x,202,col,9,gray)
para(16,209,388,"기존 연구별 색과 genus의 문(phylum) 계열 색은 유지합니다. Alpha의 Hsu HS는 승인된 보라색이며, Beta의 빨간 HS는 HSL·HSN·미분류 HS를 합친 표시군입니다. AUROC에는 밝은 색→짙은 청록의 연속 척도를 사용하고, CLR z-score는 0을 중심으로 두 방향을 구분합니다.",11.5,gray,True)
line(16,234,404)
text(16,247,"04  적용 방식",18,teal,True,True)
para(16,254,388,"PPT에서 완성된 그림을 제각각 확대하는 대신, 먼저 최종 배치 폭·높이를 정하고 그 크기로 다시 출력합니다. 이 시안의 7개 패널은 지정 크기의 벡터 PDF로 배치했습니다. 원래 04·05·06 그림과 통계는 덮어쓰지 않았습니다. 최종 인쇄 크기가 A1과 다르면 실제 글자·선·점 크기를 그 기준으로 다시 정합니다.",12,ink,True)
c.showPage();c.save();b2.seek(0)
writer=PdfWriter();writer.add_page(poster);writer.add_page(PdfReader(b2).pages[0])
writer.add_metadata({"/Title":"HS microbiome poster: layout and plot theme proposal", "/Author":"Design proposal using existing HS meta-analysis results"})
with (out/"poster_theme_proposal.pdf").open("wb") as f: writer.write(f)
print(out/"poster_theme_proposal.pdf")
