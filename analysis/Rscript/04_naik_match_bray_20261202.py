"""Audit existing Naik assignments; redigitization, never relabeling samples."""
from pathlib import Path
import hashlib, json
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw

root = Path(__file__).resolve().parents[2]
out = root / 'result/04_basic_analysis/naik_match_bray_20261202'
source = root.parent / 'outputs/reference_figures/naik_2020_figure1.jpg'
im = Image.open(source).convert('RGB')
rgb = np.asarray(im).astype(float)
assert im.size == (800,955)
major = ['Corynebacterium','Cutibacterium','Staphylococcus','Anaerococcus','Finegoldia','Peptoniphilus','Prevotella','Porphyromonas']
names = ['Other','Corynebacterium','Cutibacterium','Other','Prevotella','Porphyromonas',
         'Other','Anaerococcus','Finegoldia','Peptoniphilus','Staphylococcus','Other',
         'Other','Other','Other','Other','Other','Other']
points = [(20,548),(30,560),(30,572),(20,585),(30,597),(30,610),
          (158,548),(169,560),(169,572),(169,585),(169,597),(169,610),
          (279,548),(279,560),(289,572),(279,585),(279,597),(279,610)]
palette = np.array([np.median(rgb[y-1:y+2,x-1:x+2],axis=(0,1)) for x,y in points])
pd.DataFrame({'category':names,'x':[p[0] for p in points],'y':[p[1] for p in points],
              'R':palette[:,0],'G':palette[:,1],'B':palette[:,2]}).to_csv(out/'digitization_palette.tsv',sep='\t',index=False)
matches = pd.read_csv(root/'data/metadata/naik_figure_bar_matches_20261130.tsv',sep='\t')
local = pd.read_csv(out/'local_compositions.tsv',sep='\t').set_index('sample_uid')
bins = major+['Other']
all_sensitivity=[]
for half_width in (1,2,3):
    extracted=[]; boxes=[]
    for site,y0 in zip(['Ic','Gc','Ax','Im'],[63,179,296,413]):
        crop=rgb[y0:y0+90,40:317]
        colored=(crop.max(2)-crop.min(2)>25)&(crop.min(2)<220)
        occupied=colored.sum(0)>15
        edges=np.diff(np.r_[False,occupied,False].astype(int))
        bounds=list(zip(np.where(edges==1)[0]+40,np.where(edges==-1)[0]+39))
        assert len(bounds)==17
        for idx,(left,right) in enumerate(bounds,1):
            x=int(round((left+right)/2))
            # Each vertical pixel votes once, using median RGB of the bar centre.
            pixels=np.median(rgb[y0:y0+90,x-half_width:x+half_width+1],axis=1)
            labels=np.argmin(((pixels[:,None,:]-palette[None,:,:])**2).sum(2),axis=1)
            frac={b:sum(names[k]==b for k in labels)/len(labels) for b in bins}
            rec=matches[(matches.site==site)&(matches.figure_bar_index==idx)].iloc[0].to_dict()
            rec.update(frac);rec.update(bar_id=f'{site}_{idx:02}',x=x,y_start=y0,y_end=y0+89)
            extracted.append(rec); boxes.append((x-half_width,y0,x+half_width,y0+89))
    fig=pd.DataFrame(extracted)
    pairs=[]; summaries=[]
    for _,bar in fig.iterrows():
        target=local.loc[bar.local_sample_uid]
        for uid,candidate in local.iterrows():
            x=bar[bins].to_numpy(float);z=candidate[bins].to_numpy(float)
            bc=np.abs(x-z).sum()/(x.sum()+z.sum())
            eligible=(candidate.body_site_harmonized==target.body_site_harmonized and candidate['group']==target['group'])
            pairs.append(dict(bar_id=bar.bar_id,site=bar.site,figure_status=bar.figure_status,
                              assigned_uid=bar.local_sample_uid,candidate_uid=uid,
                              assigned_subject=target.subject_id,candidate_subject=candidate.subject_id,
                              comparison='within' if uid==bar.local_sample_uid else 'between',
                              eligible=eligible,bray_curtis=bc))
    pairs=pd.DataFrame(pairs)
    for bid,g in pairs[pairs.eligible].groupby('bar_id',sort=False):
        w=g[g.comparison=='within'].iloc[0];b=g[g.comparison=='between'];nearest=b.loc[b.bray_curtis.idxmin()]
        summaries.append(dict(bar_id=bid,site=w.site,figure_status=w.figure_status,assigned_uid=w.assigned_uid,
                              within=w.bray_curtis,between_median=b.bray_curtis.median(),between_min=nearest.bray_curtis,
                              nearest_other_uid=nearest.candidate_uid,within_rank=1+int((b.bray_curtis<w.bray_curtis-1e-12).sum()),
                              margin=nearest.bray_curtis-w.bray_curtis,n_between=len(b)))
    summary=pd.DataFrame(summaries)
    all_sensitivity.append(dict(pixel_width=half_width*2+1,within_median=summary.within.median(),
                                between_median=pairs.loc[pairs.eligible&(pairs.comparison=='between'),'bray_curtis'].median(),
                                rank1=int((summary.within_rank==1).sum())))
    if half_width==2:
        assert len(pairs)==68*68 and pairs.eligible.sum()==676
        assert ((pairs.bray_curtis>=0)&(pairs.bray_curtis<=1)).all()
        assert np.max(abs(fig[bins].sum(axis=1)-1))<1e-12
        fig.to_csv(out/'digitized_compositions.tsv',sep='\t',index=False)
        pairs.to_csv(out/'all_pairs_bray_curtis.tsv',sep='\t',index=False)
        summary.to_csv(out/'per_bar_summary.tsv',sep='\t',index=False)
        stats=[]
        for site in ['All','Ic','Gc','Ax','Im']:
            p=pairs[pairs.eligible & ((pairs.site==site) if site!='All' else True)]
            for comparison,g in p.groupby('comparison'):
                stats.append(dict(site=site,comparison=comparison,n=len(g),median=g.bray_curtis.median(),
                                  q25=g.bray_curtis.quantile(.25),q75=g.bray_curtis.quantile(.75)))
        pd.DataFrame(stats).to_csv(out/'distance_summary.tsv',sep='\t',index=False)
        overlay=im.copy();draw=ImageDraw.Draw(overlay)
        for box in boxes:draw.rectangle(box,outline='red',width=1)
        overlay.save(out/'digitization_audit.png')
        main_summary=summary;main_stats=pd.DataFrame(stats)
pd.DataFrame(all_sensitivity).to_csv(out/'digitization_sensitivity.tsv',sep='\t',index=False)
manifest={str(p.relative_to(root.parent)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [source,root/'data/metadata/naik_figure_bar_matches_20261130.tsv',root/'result/03_decontamination/phyloseq/phy_Naik_2020_decontam.rds']}
(out/'input_hashes.json').write_text(json.dumps(manifest,indent=2),encoding='utf8')
print(main_stats.to_string(index=False));print(pd.DataFrame(all_sensitivity).to_string(index=False))
print('Non-rank1 assignments:',main_summary[main_summary.within_rank>1].to_string(index=False))
report = '''<!doctype html><html lang="ko"><meta charset="utf-8"><title>Naik 시료 매칭 거리 점검</title>
<style>body{font-family:Arial,'Malgun Gothic',sans-serif;max-width:1200px;margin:35px auto;color:#263238;line-height:1.65}h1,h2{color:#007CAA}table{border-collapse:collapse;width:100%;font-size:13px}td,th{border:1px solid #d6e1e5;padding:6px;text-align:center}th{background:#e9f5f8}img{width:100%}details{margin:20px 0}.note{background:#eef6f8;padding:15px}</style>
<h1>Naik 시료 매칭 거리 점검</h1>
<p>2026-12-02. 기존 추정 대응을 고정하고 논문 Fig. 1a의 막대와 로컬 시료 사이의 Bray-Curtis 비유사도를 계산함. 0은 조성 일치, 1은 공통 성분이 없는 경우임.</p>
<h2>비교 정의</h2><p>Within: 기존 표에서 동일 시료로 추정한 막대–로컬 시료 68쌍. Between: 동일 부위 및 원래 HS/HC군 안에서 해당 매칭을 제외한 608쌍. 병변 추정 라벨 HSL/HSN으로 후보를 제한하지 않음. 각 막대의 최근접 다른 후보와 다른 후보 거리의 중앙값도 별도 산출함.</p>
<h2>결과</h2><p>Within 중앙값 0.0626, between 전체 608쌍 중앙값 0.5040. 68쌍 중 63쌍에서 지정 시료가 가장 가까움. 5쌍은 다른 후보가 더 가까움. 각 막대의 최근접 다른 후보 거리 중앙값은 0.1825임.</p>
<img src="within_between.png" alt="부위별 within 및 between 거리 비교">
<p>그림: 각 부위 17개 막대. 선은 동일 막대의 within, 최근접 between, between 중앙값을 연결함. 따라서 그림의 between은 608개 쌍을 독립 시료로 표시한 것이 아님.</p>
<h2>부위별 거리</h2>''' + main_stats.to_html(index=False,float_format=lambda x:f'{x:.4f}',border=0) + '''
<h2>다른 후보가 더 가까운 5쌍</h2>''' + main_summary[main_summary.within_rank>1].to_html(index=False,float_format=lambda x:f'{x:.4f}',border=0) + '''
<h2>계산 방법 및 해석</h2>
<p>기존 결과에는 막대별 조성 벡터가 보존되어 있지 않아, 로컬 원논문 JPEG(800×955)의 68개 막대를 다시 수치화함. 범례 18색을 기준으로 각 막대 중심 5픽셀의 행별 RGB 중앙값을 가장 가까운 색에 대응함. Corynebacterium, Cutibacterium, Staphylococcus, Anaerococcus, Finegoldia, Peptoniphilus, Prevotella, Porphyromonas 및 Other의 9개 항목으로 합계 1의 상대조성을 구성함. 중심 폭 3·5·7픽셀에서 결과가 동일했음. 이는 색상 추출의 일부 안정성 점검이며 이미지 수치화 오차 전체를 평가한 것은 아님.</p>
<p>로컬 입력은 Naik decontam prevalence 0.5 객체의 생물학적 시료 68개임. 비교용으로 GG2 속 이름의 접미사를 묶고 나머지 모든 항목을 Other로 합침. 기존 phyloseq, 원래 분류 이름, 추정 라벨은 변경하지 않음. Bray-Curtis = Σ|x−y| / Σ(x+y). 합계 1인 두 벡터에서는 L1 거리의 절반임. 기존 L1 계산과는 재수치화 및 Other 포함 차이가 있어 이전 순위 60/68과 직접 동일한 계산은 아님.</p>
<p class="note">유사성으로 선택한 대응을 같은 조성 정보로 다시 평가한 기술적 점검임. 독립적인 동일 시료 검증이나 임상 병변 라벨 확정 근거가 아님. 쌍별 거리는 독립 관측치가 아니며, 매칭 선택 효과까지 있어 단순 within–between 유의성 검정은 시행하지 않음. 나이·성별·Hurley 연결 근거로 사용할 수 없음.</p>
<details><summary>전체 68개 막대별 거리·순위·대안 후보</summary>''' + main_summary.to_html(index=False,float_format=lambda x:f'{x:.4f}',border=0) + '''</details>
<details><summary>막대 추출 위치 확인</summary><img src="digitization_audit.png"></details>
<p><a href="all_pairs_bray_curtis.tsv">전체 교차 거리 4,624쌍 TSV</a> · <a href="per_bar_summary.tsv">68개 매칭 요약 TSV</a> · <a href="within_between.pdf">벡터 PDF</a></p>
<p>출처: 로컬 Naik Fig. 1a, 기존 naik_figure_bar_matches_20261130.tsv, phy_Naik_2020_decontam.rds. 입력 SHA256은 input_hashes.json에 기록함. R vegan::vegdist와 모든 4,624쌍을 독립 대조함.</p></html>'''
(out/'naik_match_bray.html').write_text(report,encoding='utf8')
