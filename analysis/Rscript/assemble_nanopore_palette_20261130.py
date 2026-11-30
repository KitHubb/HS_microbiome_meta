"""Colour proof using existing numerical results. First page is not a final poster."""
from pathlib import Path
from io import BytesIO
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.lib.units import mm
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph
from pypdf import PdfReader, PdfWriter, Transformation

root = Path(__file__).resolve().parents[2]
out = root / "result/04_basic_analysis/poster_nanopore_palette_20261130"
for n, f in [("Arial", "arial.ttf"), ("Arial-Bold", "arialbd.ttf"), ("Malgun", "malgun.ttf"), ("Malgun-Bold", "malgunbd.ttf")]:
    pdfmetrics.registerFont(TTFont(n, "C:/Windows/Fonts/" + f))
W,H = 594*mm,420*mm
b=BytesIO(); c=canvas.Canvas(b,pagesize=(W,H))
def txt(x,y,s,size=16,color="#202A30",font="Arial"):
    c.setFillColor(HexColor(color));c.setFont(font,size);c.drawString(x*mm,H-y*mm,s)
def p(x,y,w,s,size=14):
    q=Paragraph(s,ParagraphStyle("p",fontName="Malgun",fontSize=size,leading=size*1.5,textColor=HexColor("#52616B")))
    _,h=q.wrap(w*mm,500);q.drawOn(c,x*mm,H-y*mm-h)
txt(18,24,"Nanopore-inspired palette",34,font="Arial-Bold")
p(18,32,558,"원본 포스터의 청록·하늘색·자홍색에서 출발해, 실제 HS 분석 그림에 적용한 색상 시안입니다. 배치 확정안이 아니라 색과 범례를 확인하는 페이지입니다.",15)
swatches=[("HC", "#007CAA"),("HS / HSL", "#E6007D"),("HSN", "#F1B3D4"),("Study violet", "#494999"),("Light blue", "#AFDEF6"),("Neutral", "#585756")]
for i,(label,col) in enumerate(swatches):
    x=18+i*94
    c.setFillColor(HexColor(col));c.rect(x*mm,H-64*mm,80*mm,9*mm,fill=1,stroke=0)
    txt(x,73,label,15);txt(x,81,col,12,"#52616B")
txt(18,98,"Beta diversity",23,font="Arial-Bold")
txt(342,98,"Taxonomic composition",23,font="Arial-Bold")
p(342,266,230,"군 색: HC는 청록, 병변 HSL은 자홍, 비병변 HSN은 연분홍. Hsu의 HS 33개를 연구 수준 병변 채취 근거와 사용자 결정에 따라 HSL로 확정했습니다.<br/><br/>균 조성: 문(phylum)별 색상 계열은 유지하면서 민트·청록·하늘색·보라·분홍으로 바꿨습니다. Other는 옅은 회색입니다.<br/><br/>연구 색은 아래 5개 색을 같은 순서로 모든 패널에 적용합니다.",13)
for i,(label,col) in enumerate([("Schneider","#007CAA"),("Naik","#9FD6E5"),("Lam","#00826C"),("McCarthy","#494999"),("Hsu","#F7A400")]):
    x=342+i*47
    c.setFillColor(HexColor(col));c.rect(x*mm,H-341*mm,36*mm,5*mm,fill=1,stroke=0)
    txt(x,348,label,10)
c.setStrokeColor(HexColor("#D7E3E8"));c.line(18*mm,H-360*mm,576*mm,H-360*mm)
p(18,368,558,"PCoA 시안의 크기, 좌측 범례 제목, 보정 전·후 통계표와 50% 투명 흰 배경을 유지합니다. Beta는 HSL·HSN·HC를 구분하며, 통계는 HSL vs HC 부분집합 123명에 해당합니다. Hsu의 HSL 분류를 반영해 study 보정 모형·보정 후 좌표·통계를 재계산했습니다. Hsu의 실제 채취 부위와 정확한 치료 시점은 여전히 미상입니다.",13)
txt(18,410,"Source palette: Oxford Nanopore Technologies, poster-apps-metagenomics.pdf | Derived tints adapted for HS data",10,"#52616B")
c.showPage();c.save();b.seek(0);page=PdfReader(b).pages[0]
for name,x,y,w,h in [("C_beta",18,106,306.6667,229.3333),("A_composition",342,106,230,145)]:
    src=PdfReader(out/f"{name}.pdf").pages[0]
    assert abs(float(src.mediabox.width)-w*mm)<1
    page.merge_transformed_page(src,Transformation().translate(x*mm,H-(y+h)*mm))
writer=PdfWriter();writer.add_page(page)
for name in ["A_composition","B_alpha","C_beta","D_meta_analysis","E_validation","F_ROC","G_AUROC_matrix"]:
    writer.add_page(PdfReader(out/f"{name}.pdf").pages[0])
writer.add_metadata({"/Title":"Nanopore-inspired HS plot palette: colour proof and seven panels"})
with (out/"nanopore_palette_proof.pdf").open("wb") as f:writer.write(f)
