"""Build a self-contained threshold-review report from the dated R outputs.
Run from 04_Analysis. No dependency on a network service or a plotting CDN.
"""
import base64
import csv
import html
import json
from pathlib import Path

ROOT = Path('result/03_decontamination_sweep_20261202')
payload = json.loads((ROOT / 'report_data.json').read_text(encoding='utf-8'))

def table(rows, columns):
    parts = ['<table><thead><tr>']
    parts += ['<th>'+html.escape(label)+'</th>' for key, label in columns]
    parts += ['</tr></thead><tbody>']
    for row in rows:
        parts.append('<tr>')
        for key, label in columns:
            value = row.get(key)
            if value is None:
                text = '—'
            elif isinstance(value, float):
                text = f'{value:.2f}'
            else:
                text = str(value)
            parts.append('<td>'+html.escape(text)+'</td>')
        parts.append('</tr>')
    parts.append('</tbody></table>')
    return ''.join(parts)

cards = []
inventories = []
for study, data in payload['studies'].items():
    if isinstance(data['gifs'], list):
        data['gifs'] = dict(zip(('raw', 'relative'), data['gifs']))
    inv = data['inventory'][0]
    inventories.append(inv)
    for view, paths in data['frames'].items():
        assert len(paths) == 9
        data['frames'][view] = ['data:image/png;base64,' + base64.b64encode((ROOT/p).read_bytes()).decode('ascii') for p in paths]
    cuti = {round(x['threshold'], 1): x for x in data['key_taxa'] if x['Genus_family'] == 'Cutibacterium'}
    staph = {round(x['threshold'], 1): x for x in data['key_taxa'] if x['Genus_family'] == 'Staphylococcus'}
    for row in data['summary']:
        th = round(row['threshold'], 1)
        row['Cuti_pct'] = cuti[th]['biological_retained_pct']
        row['Staph_pct'] = staph[th]['biological_retained_pct']
    cards.append(f'''<section class="study" id="{study}">
<h2>{study.replace('_', ' ')}</h2>
<p>생물학적 시료 {inv['biological_used']}개, NC {inv['NC_used']}개로 평가함.
0-read 제외 {inv['excluded_zero']}개, mock 제외 {inv['excluded_mock']}개임.
상위 15 genus에 Cutibacterium·Staphylococcus를 추가하여 총 {inv['display_genera']}개 genus와 Other를 표시함.</p>
<div class="controls">
<button class="play" type="button" aria-label="{study} 재생">재생</button>
<label>Threshold <input class="threshold" aria-label="{study} threshold" type="range" min="0" max="8" step="1" value="0"></label>
<output class="value">0.1</output>
<label>표시 <select class="view"><option value="raw">Raw read count</option><option value="relative">Relative composition</option></select></label>
<span class="unselected">최종 기준 미선정</span>
</div>
<div class="metrics" aria-live="polite"></div>
<img class="frame" src="{data['frames']['raw'][0]}" alt="{study} threshold별 제거 전후 taxa" width="1440" height="900">
<p class="caption">위: 제거 전, 아래: 해당 threshold 적용 후. 왼쪽: 생물학적 시료, 오른쪽: NC. 두 패널의 폭은 시료 수를 의미하지 않음. 검출 read가 0이 된 시료는 빈 막대로 남음.</p>
<details><summary>Threshold별 수치</summary>{table(data['summary'], [('threshold','Threshold'),('ASV_removed','Removed ASVs'),('biological_retained_pct','Biological %'),('NC_retained_pct','NC %'),('Cuti_pct','Cuti %'),('Staph_pct','Staph %'),('biological_zero_after','Zero biological'),('NC_zero_after','Zero NC')])}</details>
<details><summary>시료 순서 및 원자료</summary><p>각 panel 안에서 원본 group, body site, sample type, subject ID, sample ID 순으로 고정함. 병변 추정 라벨을 새로 적용하지 않음.</p>
<p><a href="tables/{study}_sample_order.tsv">시료 순서</a> · <a href="tables/{study}_ASV_scores.tsv">전체 ASV score</a> · <a href="tables/{study}_Cuti_Staph_ASVs.tsv">Cuti·Staph ASV</a> · <a href="tables/{study}_plot_values.tsv">그림 수치</a></p></details>
<p><a href="{data['gifs']['raw']}">Raw read GIF</a> · <a href="{data['gifs']['relative']}">Relative composition GIF</a></p>
</section>''')

css = '''
:root{color-scheme:light}*{box-sizing:border-box}body{margin:0;color:#263238;background:#f4f6f7;font-family:Arial,'Malgun Gothic',sans-serif;line-height:1.65}
main{max-width:1280px;margin:auto;padding:32px 28px}h1{font-size:30px;margin:0;color:#006880}h2{color:#006880;font-size:24px;margin-top:0}h3{font-size:19px}
p{margin:10px 0}nav{position:sticky;top:0;background:#fffefeee;backdrop-filter:blur(5px);padding:12px 0;z-index:2;border-bottom:1px solid #d9e3e7;display:flex;gap:20px;flex-wrap:wrap}a{color:#006880}
.study,.intro{background:white;border:1px solid #dce5e8;border-radius:9px;padding:25px;margin:22px 0;scroll-margin-top:70px}
.controls{display:flex;align-items:center;gap:16px;flex-wrap:wrap;background:#edf5f7;padding:12px;border-radius:5px}.controls label{display:flex;align-items:center;gap:8px}
button,select{font:inherit;padding:6px 12px;background:white;border:1px solid #9bb6bf;border-radius:4px}button{cursor:pointer;min-width:70px}input[type=range]{width:230px;accent-color:#007caa}
output{font-weight:bold;font-size:22px;color:#006880}.unselected{margin-left:auto;color:#65767c;font-size:14px}.frame{width:100%;height:auto;display:block}.metrics{display:flex;gap:12px;flex-wrap:wrap;margin:14px 0 0}
.metric{background:#f5f6f7;padding:7px 12px;border-radius:4px;font-size:14px}.metric strong{font-size:18px}.cuti{border-bottom:3px solid #E69F00}.staph{border-bottom:3px solid #6A3D9A}
.caption{color:#5c6d74;font-size:13px}table{border-collapse:collapse;width:100%;font-size:14px;margin:15px 0}th,td{text-align:center;padding:8px;border:1px solid #dce5e8}th{background:#edf5f7}tbody tr:nth-child(even){background:#fafbfb}details{margin:12px 0;overflow:auto}summary{cursor:pointer;font-weight:bold;color:#006880}
.swatch{display:inline-block;width:14px;height:14px;margin:0 5px 0 15px;vertical-align:middle}code{font-size:13px;background:#f3f5f6;padding:2px 4px}footer{font-size:13px;color:#64747a}.error{color:#a00000}
@media(max-width:800px){main{padding:15px 10px}.study{padding:12px}input[type=range]{width:160px}.unselected{margin-left:0}table{font-size:12px}}
'''
js = '''
const data=JSON.parse(document.getElementById('payload').textContent);
for(const [study,info] of Object.entries(data.studies)){
 const card=document.getElementById(study),range=card.querySelector('.threshold'),view=card.querySelector('.view'),play=card.querySelector('.play'),img=card.querySelector('.frame');
 let timer=null;
 function pct(x){return x===null?'—':x.toFixed(2)+'%';}
 function update(){const i=Number(range.value),s=info.summary[i];card.querySelector('.value').textContent=s.threshold.toFixed(1);img.src=info.frames[view.value][i];img.alt=study+' '+view.value+' threshold '+s.threshold;
 card.querySelector('.metrics').innerHTML=`<span class="metric">제거 ASV <strong>${s.ASV_removed}</strong></span><span class="metric">생물학적 reads <strong>${pct(s.biological_retained_pct)}</strong></span><span class="metric">NC reads <strong>${pct(s.NC_retained_pct)}</strong></span><span class="metric cuti">Cuti reads <strong>${pct(s.Cuti_pct)}</strong></span><span class="metric staph">Staph reads <strong>${pct(s.Staph_pct)}</strong></span>`;
 }
 function stop(){clearInterval(timer);timer=null;play.textContent='재생';}
 range.addEventListener('input',()=>{stop();update();});view.addEventListener('change',update);
 play.addEventListener('click',()=>{if(timer){stop();return;}play.textContent='정지';timer=setInterval(()=>{range.value=(Number(range.value)+1)%9;update();},1400);});
 document.addEventListener('visibilitychange',()=>{if(document.hidden)stop();});update();
}
'''
intro = '''<h1>연구별 decontam threshold 검토</h1><p>2026-12-02 · Schneider, Naik, McCarthy, Ring</p>
<nav><a href="#Schneider_2020">Schneider</a><a href="#Naik_2020">Naik</a><a href="#McCarthy_2022">McCarthy</a><a href="#Ring_2017">Ring</a><a href="#method">방법 및 입력</a></nav>
<div class="intro"><p><strong>연구별 threshold 0.1–0.9를 비교하여 최종 기준을 다시 선정하기 위한 보고서임.</strong> 슬라이더와 재생 버튼은 미리보기이며, 기존 phyloseq·메타데이터·후속 분석에 적용되지 않음.</p>
<p><span class="swatch" style="background:#E69F00"></span>Cutibacterium: 주황 <code>#E69F00</code><span class="swatch" style="background:#6A3D9A"></span>Staphylococcus: 보라 <code>#6A3D9A</code></p>
<p>각 threshold는 동일한 제거 전 입력에 독립적으로 적용함. 누적 제거 또는 프레임 사이 중간값 보간을 하지 않음. 연구별 시료 순서, genus 목록, 색상 및 y축 범위는 모든 threshold에서 동일함.</p>
<p>Raw read 수는 제거량을, 상대조성은 남은 read 내 구성비를 보여줌. 상대조성 증가가 절대량 증가를 의미하지 않으므로 read 보존율과 함께 판단함.</p></div>'''
method = '''<section class="intro" id="method"><h2>방법 및 입력</h2>
<p>연구별 decontam prevalence 방법을 적용함. 판정은 <code>score &lt; threshold</code>이며 score가 NA인 ASV는 제거하지 않음. Score는 오염 확률이나 BH q값이 아님. DNA 농도를 이용하는 frequency 방법, 연구 간 통합 판정, rarefaction 및 추가 abundance 필터는 적용하지 않음.</p>
<p>Schneider·Naik·McCarthy는 02 taxonomy-filtered 입력, Ring은 07 preprocessed ASV 입력을 사용함. Ring의 read count는 02 입력과 일치함. 연구별 전체 생물학적 시료를 평가하며, 기존 04·05의 최종 분석 시료만으로 제한하지 않음. Schneider의 glue와 swab, Ring의 biopsy 및 비병변 시료도 QC에 포함됨.</p>
<p>Genus는 제거 전 전체 사용 시료의 평균 상대조성 상위 15개와 Cutibacterium·Staphylococcus를 표시하며, 나머지는 Other로 합산함. GG2 genus 접미사는 보존함. Cuti·Staph read 보존율의 경우 해당 접두어 genus를 합산하여 계산함.</p>
<p>Hsu·Lam·Guenin-Macé는 NC가 없어 prevalence sweep 대상에서 제외함. Pardo는 NC read가 0이므로 제외함. McCarthy는 NC 1개에 근거한 판정이므로 NC 검출 여부가 결과에 크게 영향을 줄 수 있음.</p>'''+table(inventories,[('study','Study'),('biological_used','Biological N'),('NC_total','NC total'),('NC_used','NC used'),('excluded_zero','Zero reads'),('excluded_mock','Mock'),('ASVs','ASVs')])+'''
<p>최종 threshold는 모든 연구에서 미선정 상태임. 기존 0.5 객체, Naik 0.4 재매칭 결과 및 분석 스크립트는 보존됨.</p>
<p><a href="tables/threshold_summary_all.tsv">전체 sweep 수치</a> · <a href="tables/key_taxa_retention_all.tsv">주요 genus 보존율</a> · <a href="tables/sample_retention_all.tsv">시료별 보존율</a> · <a href="tables/genus_palette.tsv">색상표</a> · <a href="validation.txt">검증 기록</a></p></section>'''
content = '<!doctype html><html lang="ko"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Decontam sweep 20261202</title><style>'+css+'</style></head><body><main>'+intro+''.join(cards)+method+'<footer>03_decontamination_sweep_20261202 · 계산 캐시와 threshold별 원자료 보존</footer></main><script id="payload" type="application/json">'+json.dumps(payload,ensure_ascii=False).replace('</','<\\/')+'</script><script>'+js+'</script></body></html>'
destination = ROOT / '03_decontamination_sweep_20261202.html'
destination.write_text(content,encoding='utf-8')
assert len(payload['studies']) == 4
assert content.count('class="study"') == 4
assert 'https://' not in content
print(f'Created {destination}; {destination.stat().st_size:,} bytes; 72 embedded threshold frames')
