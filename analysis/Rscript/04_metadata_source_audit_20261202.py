from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parents[2]
out=root/'result/04_Naik_taxa_matching_review/metadata_audit'
src=pd.read_csv(root.parent/'02_Meta_papers/metadata_enriched/all_studies_harmonized_sample_metadata.tsv',sep='\t',keep_default_na=False)
cur=pd.read_csv(out/'current_phyloseq_metadata.tsv',sep='\t',keep_default_na=False)
assert src.run_accession.is_unique and cur.run_accession.is_unique
j=src.merge(cur,on='run_accession',suffixes=('_src','_cur'),validate='one_to_one')
fields={'subject_id':'subject_id','disease_group':'disease_group','lesion_status':'lesion_status',
        'body_site':'body_site','sample_material':'sampling_method','sample_role':'sample_role',
        'timepoint':'timepoint','age':'age','sex':'sex','target_region':'target_region',
        'sample_alias':'sample_name','biosample_accession':'biosample','collection_date':'collection_date','pairing':'pairing'}
missing={'','NA','NR','nan','Unknown-HS-status'}
def norm(v,field):
    if v in missing: return '<missing>'
    v=v.lower().replace('-','_').replace(' ','_')
    if field=='disease_group': v={'hc':'healthy_control','control':'negative_control'}.get(v,v)
    if field=='lesion_status': v={'healthy':'not_applicable','negative_control':'not_applicable'}.get(v,v)
    if field=='body_site': v={'inframammary_fold':'inframammary'}.get(v,v)
    if field=='sample_role': v={'collection_control':'negative_control'}.get(v,v)
    if field=='sample_material': v={'skin_swab':'swab'}.get(v,v)
    return v
rows=[]
for x,y in fields.items():
    left=x+'_src' if x in cur.columns else x
    right=y+'_cur' if y in src.columns else y
    for _,r in j.iterrows():
        a,b=r[left],r[right]
        na,nb=norm(a,x),norm(b,x)
        status='identical' if a==b else 'equivalent_notation' if na==nb else 'source_only_value' if nb=='<missing>' else 'current_only_value' if na=='<missing>' else 'different_detail_or_value'
        rows.append(dict(study=r.study_id_src,run_accession=r.run_accession,field=x,source_value=a,current_value=b,status=status))
d=pd.DataFrame(rows)
d.to_csv(out/'field_comparison_all.tsv',sep='\t',index=False)
d[d.status!='identical'].to_csv(out/'field_differences.tsv',sep='\t',index=False)
d.groupby(['study','field','status']).size().rename('N').reset_index().to_csv(out/'comparison_summary.tsv',sep='\t',index=False)
src[~src.run_accession.isin(cur.run_accession)].to_csv(out/'source_only_runs.tsv',sep='\t',index=False)
final=pd.read_csv(root/'result/04_basic_analysis_with_glue_20261202/sample_metadata.tsv',sep='\t',keep_default_na=False)
final[final.sample_id.isin(src.run_accession)][['sample_id','study_id','subject_id','group_original','group','label_source','site']].to_csv(out/'current_04_display_labels.tsv',sep='\t',index=False)
print(d[d.status.isin(['source_only_value','current_only_value','different_detail_or_value'])].groupby(['study','field','status']).size().to_string())
print('Matched runs:',len(j),'source-only:',len(src)-len(j))
