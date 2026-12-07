from pathlib import Path
import sys
import h5py
import numpy as np
import pandas as pd

raw, meta_file, stool_file, diet_directory, out = map(Path,sys.argv[1:])
out.mkdir(parents=True,exist_ok=True)
def read(file,idx):
    return pd.read_csv(file,sep='\t',dtype={idx:str},low_memory=False).set_index(idx)
meta=read(meta_file,'sample_name');stool=read(stool_file,'sample_id')
ffq=read(raw/'vioscreen_micromacro.tsv','#SampleID')
with h5py.File(raw/'4168_ASV_table.biom') as f:
    ids=f['sample/ids'].asstr()[:];ptr=f['sample/matrix/indptr'][:]
    cum=np.r_[0,np.cumsum(f['sample/matrix/data'][:],dtype='int64')]
    depth=pd.Series(np.diff(cum[ptr]),index=ids)
assert depth.index.is_unique and ffq.index.is_unique and meta.index.is_unique
complete=np.isfinite(ffq.drop(columns='survey_id').apply(pd.to_numeric,errors='coerce')).all(axis=1)
mask=meta.sample_type.eq('Stool') & depth.reindex(meta.index).ge(5000) & complete.reindex(meta.index)
ix=meta.index[mask].sort_values();m=meta.loc[ix];b=stool.loc[ix]
np.testing.assert_array_equal(b.total_reads,depth[ix])
assert m.host_subject_id.str.count(r'[0-9a-f]{128}').eq(1).all()
groups=m.host_subject_id.str.extract(r'([0-9a-f]{128})',expand=False)
assert len(ix)==3705 and groups.notna().all() and groups.nunique()==3080
groups.name='subject';groups.to_csv(out/'groups.tsv',sep='\t',index_label='sample_id')
raw_counts=pd.read_csv(raw/'4168_annotated_feature_table.tsv',sep='\t',index_col=0).loc[:,ix]
np.testing.assert_array_equal(raw_counts.sum(axis=0),depth[ix])
lineage=raw_counts.index.to_series()
fields=lineage.str.split(';');genus=fields.str[5].str.extract(r'^g__(.*)$',expand=False).fillna('');species=fields.str[6].str.extract(r'^s__(.*)$',expand=False).fillna('')
valid=lineage.str.startswith('d__Bacteria;') & genus.ne('') & ~genus.str.contains('unclassified|uncultured',case=False,na=False) & raw_counts.sum(axis=1).gt(0)
tax=pd.DataFrame({'genus':genus[valid],'feature':species[valid].where(species[valid].ne(''),genus[valid]+' [unclassified species]')})
assert tax.feature.is_unique
A=raw_counts.loc[tax.index].T;A.columns=tax.feature.to_numpy()
A.astype(np.int32).to_pickle(out/'microbes.pkl')
tax.to_csv(out/'taxonomy.tsv',sep='\t',index_label='lineage')
order=pd.read_csv(Path(__file__).with_name('diet_fields.tsv'),sep='\t')['field'].tolist()
mapping={'food':'foods_consumed_grams_per_day','percent':'component_percents','score':'scores','group':'eatingpatterns'}
raw_diet={k:read(diet_directory/('vioscreen_'+v+'_matched_4168.tsv.gz'),'#SampleID').reindex(ix) for k,v in mapping.items()}
raw_diet.update({'nutrient':ffq.loc[ix],'equivalent':ffq.loc[ix]})
d=pd.DataFrame({c:pd.to_numeric(raw_diet[c.split('::')[0]][c.split('::')[1]],errors='coerce') for c in order},index=ix)
d.to_pickle(out/'diet.pkl')
x=pd.DataFrame(index=ix)
for c,n in [('age','age_years_clean'),('bmi','bmi_clean'),('antibiotic','antibiotic_recent'),('ibd','ibd_binary'),('ibs','ibs_binary')]:x[c]=pd.to_numeric(b[n],errors='coerce')
x['year']=pd.to_datetime(m.collection_timestamp,format='mixed',errors='coerce').dt.year
x['energy']=np.log(ffq.loc[ix,'Energy_in_kcal'].astype(float))
x['probiotic']=m.probiotic_frequency.map({'Never':0,'Rarely (a few times/month)':1,'Rarely (less than once/week)':1,'Occasionally (1-2 times/week)':2,'Regularly (3-5 times/week)':3,'Daily':4})
x['bmi_missing']=x.bmi.isna().astype(int)
x['sex_male']=b.sex_clean.map({'male':1.,'female':0.})
x['country_US']=m.country_residence.eq('United States').astype(int)
x['country_UK']=m.country_residence.eq('United Kingdom').astype(int)
x['country_Unknown']=(m.country_residence.isna()|m.country_residence.isin(['not provided','not applicable','missing: not provided','missing: not applicable'])).astype(int)
# Keep other/unknown sex distinguishable from both recorded categories.
x['sex_unknown']=x.sex_male.isna().astype(int)
x.to_pickle(out/'base.pkl')
