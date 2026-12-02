from pathlib import Path
import json, zipfile, xml.etree.ElementTree as ET
import pandas as pd

root=Path(__file__).resolve().parents[2]
new=root/'result/04_basic_analysis_with_glue_20261202'
old=root/'result/04_basic_analysis_decom_054'
meta=pd.read_csv(new/'sample_metadata.tsv',sep='\t')
glue=meta[meta.study_id.eq('Schneider_2020_Glue')]
assert len(glue)==63 and meta.sample_id.is_unique
assert glue.source_study_id.eq('Schneider_2020').all()
assert meta.subject_uid.nunique()==181
b=pd.read_csv(new/'beta_Ring_Glue_pooled_coordinates.tsv',sep='\t')
assert b.subject_uid.nunique()==75 and b.point_id.is_unique
assert set(b.source_study_id)=={'Ring_2017','Schneider_2020'}
assert b[['Axis1','Axis2']].notna().all().all()
a=pd.read_csv(new/'alpha_sample_values.tsv',sep='\t')
assert a[a.study_id.eq('Schneider_2020_Glue')].sample_id.nunique()==59
prev=pd.read_csv(old/'alpha_sample_values.tsv',sep='\t')
j=prev.merge(a,on=['sample_id','index'],suffixes=('_old','_new'),validate='1:1')
assert len(j)==len(prev) and (j.value_old-j.value_new).abs().max()<1e-12
unchanged=[]
for name in ['beta_pooled_before.tsv','beta_pooled_after.tsv','beta_coordinates_before.tsv',
             'beta_coordinates_after.tsv','selected_common_taxa.tsv']:
    # Newly added absent genera can add zero rows to the full pooled inventory, never the selection.
    before=pd.read_csv(old/name,sep='\t')
    after=pd.read_csv(new/name,sep='\t')[before.columns]
    if 'point_id' in before.columns:
        before=before.sort_values('point_id').reset_index(drop=True)
        after=after.sort_values('point_id').reset_index(drop=True)
    pd.testing.assert_frame_equal(before,after,check_exact=False,rtol=1e-10,atol=1e-10)
    unchanged.append(name)
ns={'p':'http://schemas.openxmlformats.org/presentationml/2006/main'}
ppt=[]
for f in sorted((new/'figures').glob('*.pptx')):
    with zipfile.ZipFile(f) as z:
        slides=[n for n in z.namelist() if n.startswith('ppt/slides/slide') and n.endswith('.xml')]
        shapes=pics=0
        for sn in slides:
            doc=ET.fromstring(z.read(sn))
            shapes+=len(doc.findall('.//p:sp',ns))
            pics+=len(doc.findall('.//p:pic',ns))
        assert shapes>0 and pics==0,f
        ppt.append({'file':f.name,'editable_shapes':shapes,'raster_pictures':pics})
report={'samples':len(meta),'unique_subjects':meta.subject_uid.nunique(),
        'Ring_Glue_beta_subjects':b.subject_uid.nunique(),'Ring_Glue_beta_points':len(b),
        'glue_samples':len(glue),'glue_alpha_samples':59,'glue_subjects':glue.subject_uid.nunique(),
        'existing_alpha_max_difference':float((j.value_old-j.value_new).abs().max()),
        'unchanged_swab_files':unchanged,'pptx':ppt}
(new/'validation.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in report.items() if k!='pptx'},ensure_ascii=False,indent=2))
print('Editable PPTX:',len(ppt))
