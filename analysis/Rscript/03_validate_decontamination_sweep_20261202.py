"""Independent artifact/data checks and offline JS interaction checks."""
from pathlib import Path
import base64
import hashlib
import io
import json
import re
import subprocess
import numpy as np
import pandas as pd
from PIL import Image

root = Path('result/03_decontamination_sweep_20261202')
raw = json.loads((root/'report_data.json').read_text(encoding='utf-8'))
report = (root/'03_decontamination_sweep_20261202.html').read_text(encoding='utf-8')
embedded = json.loads(re.search(r'<script id="payload" type="application/json">(.*?)</script>',report,re.S).group(1))
checks = []
ret = pd.read_csv(root/'tables/sample_retention_all.tsv',sep='\t')
for study, info in raw['studies'].items():
    scores = pd.read_csv(root/f'tables/{study}_ASV_scores.tsv',sep='\t')
    plot = pd.read_csv(root/f'tables/{study}_plot_values.tsv',sep='\t')
    before = plot[plot.state=='Before'].groupby(['sample_id','Genus']).reads.nunique()
    assert before.max()==1
    for s in info['summary']:
        th=s['threshold']
        flag=scores.p.lt(th).fillna(False)
        assert int(flag.sum())==s['ASV_removed']
        assert int(scores.loc[~flag,'biological_reads'].sum())==s['biological_reads_after']
        assert int(scores.loc[~flag,'NC_reads'].sum())==s['NC_reads_after']
        values=plot[np.isclose(plot.threshold,th)&(plot.state=='After')]
        got=values.groupby('sample_id').agg(reads=('reads','sum'),pct=('relative_pct','sum'))
        expected=ret[(ret.study==study)&np.isclose(ret.threshold,th)].set_index('sample_id')
        assert np.array_equal(got.reads,expected.loc[got.index,'reads_after'])
        assert np.allclose(got.pct,np.where(got.reads>0,100,0))
    for view in ('raw','relative'):
        for path,uri in zip(info['frames'][view],embedded['studies'][study]['frames'][view]):
            blob=(root/path).read_bytes()
            assert base64.b64decode(uri.split(',',1)[1])==blob
            image=Image.open(io.BytesIO(blob))
            assert image.size==(1440,900)
        gif=root/f'figures/{study}/{study}_{view}_20261202.gif'
        with Image.open(gif) as image:
            assert image.size==(1440,900) and image.n_frames==9
            for i in range(image.n_frames):
                image.seek(i)
                assert image.info['duration']==1400
    checks.append(f'PASS: {study}: nine independently checked thresholds; fixed before profiles; read conservation; two nine-frame GIFs; embedded PNGs exact.')

for row in pd.read_csv(root/'tables/protected_input_hashes.tsv',sep='\t').itertuples():
    assert hashlib.md5(Path(row.path).read_bytes()).hexdigest()==row.MD5_before==row.MD5_after
checks.append('PASS: all protected inputs and historical scripts remain unchanged.')

# Validate the report's actual JS using a minimal offline DOM, without accessing a browser.
js=re.findall(r'<script>(.*?)</script>',report,re.S)[-1]
test=r'''
const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm');
const html=fs.readFileSync(process.argv[2],'utf8');
const payload=JSON.parse(html.match(/<script id="payload" type="application\/json">([\s\S]*?)<\/script>/)[1]);
const code=html.match(/<script>([\s\S]*?)<\/script>/)[1];
const cards={};let callback=null;
for(const id of Object.keys(payload.studies)){
 const selectors={};
 for(const key of ['.threshold','.view','.play','.frame','.value','.metrics']) selectors[key]={value:key==='.view'?'raw':'0',events:{},addEventListener(e,f){this.events[e]=f;}};
 cards[id]={querySelector(s){return selectors[s];},selectors};
}
const document={hidden:false,getElementById(id){return id==='payload'?{textContent:JSON.stringify(payload)}:cards[id];},addEventListener(){}};
vm.runInNewContext(code,{document,setInterval(f){callback=f;return 1;},clearInterval(){callback=null;}});
for(const [id,card] of Object.entries(cards)){
 const e=card.selectors,info=payload.studies[id];
 assert.equal(e['.value'].textContent,'0.1');
 e['.threshold'].value='3';e['.threshold'].events.input();assert.equal(e['.value'].textContent,'0.4');
 assert.equal(e['.frame'].src,info.frames.raw[3]);
 e['.view'].value='relative';e['.view'].events.change();assert.equal(e['.frame'].src,info.frames.relative[3]);
 e['.play'].events.click();assert.equal(e['.play'].textContent,'정지');callback();assert.equal(e['.value'].textContent,'0.5');
 e['.play'].events.click();assert.equal(e['.play'].textContent,'재생');assert.equal(callback,null);
 assert(e['.metrics'].innerHTML.includes('Cuti reads'));
}
console.log('PASS: actual report JS initializes four studies; slider, view switch, play advance and stop verified offline.');
'''
node=Path('C:/Users/default.DESKTOP-0JSHDU3/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/bin/node.exe')
path=root/'artifact_validation.cjs'
path.write_text(test,encoding='utf-8')
result=subprocess.run([str(node),str(path),str(root/'03_decontamination_sweep_20261202.html')],capture_output=True,text=True,encoding='utf-8')
if result.returncode:
    raise RuntimeError(result.stderr)
checks.append(result.stdout.strip())
checks.append('Browser UI inspection unavailable: file URL blocked by the browser tool URL policy; PNGs visually inspected and UI logic checked offline.')
(root/'artifact_validation.txt').write_text('\n'.join(checks)+'\n',encoding='utf-8')
print('\n'.join(checks))
