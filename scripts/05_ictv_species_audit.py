#!/usr/bin/env python3
"""Audit GenBank organism labels against ICTV MSL41 / VMR MSL41.

Assignment is taxonomic-label based, not sequence based:
1. organism label exactly equals an MSL41 Betaflexiviridae species;
2. NCBI taxonomy terminal exactly equals an MSL41 species;
3. organism label exactly equals the VMR virus name for one species.
Everything else remains unassigned. No legacy map is used.
Inputs MSL41.xlsx and VMR41.xlsx are downloaded from ICTV by the operator;
the Betaflexiviridae extracts and all outputs are written beside the data.
"""
import json, re
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DATA, FIGS, TABLES = ROOT/'data', ROOT/'figures', ROOT/'tables'
MSL = Path('/tmp/beta_audit/MSL41.xlsx')
VMR = Path('/tmp/beta_audit/VMR41.xlsx')
PALETTE = ['#0072B2','#E69F00','#009E73','#CC79A7','#56B4E9','#D55E00']
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False})

def norm(s): return re.sub(r'\s+',' ',str(s).strip().lower())
def mode(s):
    s=s.dropna(); s=s[s.astype(str)!='']
    return s.mode().iloc[0] if len(s) else ''
def panel(ax,label,title):
    ax.set_title(title,loc='left',pad=10,fontweight='bold')
    ax.text(-0.02,1.04,label,transform=ax.transAxes,fontsize=13,fontweight='bold',va='bottom',ha='right')
def hbar(ax,labels,values,color,xlabel='Records'):
    y=np.arange(len(labels))[::-1]
    ax.barh(y,values,color=color,height=0.68)
    ax.set_yticks(y,labels); ax.set_xlabel(xlabel)
    for yi,v in zip(y,values): ax.text(v,yi,f' {v:,}',va='center',fontsize=8)
    ax.set_xlim(0,max(values)*1.18)
def save(fig,name):
    fig.tight_layout(); fig.savefig(FIGS/f'{name}.png',dpi=300,bbox_inches='tight')
    fig.savefig(FIGS/f'{name}.pdf',bbox_inches='tight'); plt.close(fig)

msl=pd.read_excel(MSL,sheet_name='MSL')
vmr=pd.read_excel(VMR,sheet_name='VMR MSL41')
mb=msl[msl.Family=='Betaflexiviridae'].copy()
vb=vmr[vmr.Family=='Betaflexiviridae'].copy()
mb.to_csv(DATA/'ictv_msl41_betaflexiviridae_species.tsv',sep='\t',index=False)
vb.to_csv(DATA/'ictv_vmr_msl41_betaflexiviridae.tsv',sep='\t',index=False)
species=set(mb.Species); species_norm={norm(s):s for s in species}
genus_of_species=dict(zip(mb.Species,mb.Genus))
name2sp={}
for _,r in vb.iterrows():
    for nm in str(r['Virus name(s)']).split(';'):
        name2sp.setdefault(norm(nm),set()).add(r.Species)

df=pd.read_csv(DATA/'betaflexiviridae_included_stratified_20261225.tsv.gz',sep='\t',dtype=str,keep_default_na=False)
df['seq_length']=pd.to_numeric(df.seq_length)
def assign(r):
    if norm(r.organism) in species_norm:
        return species_norm[norm(r.organism)],'organism label = MSL41 species'
    if r.taxonomy_terminal in species:
        return r.taxonomy_terminal,'NCBI taxonomy terminal = MSL41 species'
    hits=name2sp.get(norm(r.organism),set())
    if len(hits)==1:
        return next(iter(hits)),'organism label = VMR virus name'
    return '','unassigned'
res=[assign(r) for r in df.itertuples()]
df['ictv_species_msl41']=[x[0] for x in res]
df['ictv_assignment_basis']=[x[1] for x in res]
df['ictv_genus_msl41']=df.ictv_species_msl41.map(genus_of_species).fillna('')
df.to_csv(DATA/'betaflexiviridae_included_ictv_msl41_20261228.tsv.gz',sep='\t',index=False,compression='gzip')

assigned=df[df.ictv_species_msl41!='']
unassigned=df[df.ictv_species_msl41=='']
# label mapping, one row per organism label (split labels would show >1 species)
label_rows=[]
for org,sub in df.groupby('organism'):
    sps=sorted(set(sub.ictv_species_msl41)-{''})
    label_rows.append({'organism_label':org,'records':len(sub),'genus_as_deposited':mode(sub.genus),
      'taxonomy_terminals':'; '.join(sorted(set(sub.taxonomy_terminal))),
      'ictv_species_msl41':'; '.join(sps),'n_ictv_species':len(sps),
      'assigned_records':int((sub.ictv_species_msl41!='').sum()),
      'unassigned_records':int((sub.ictv_species_msl41=='').sum()),
      'assignment_bases':'; '.join(sorted(set(sub.ictv_assignment_basis)))})
labels=pd.DataFrame(label_rows).sort_values('records',ascending=False)
labels.to_csv(DATA/'organism_label_to_ictv_msl41_20261228.tsv',sep='\t',index=False)

species_rows=[]
for sp,sub in assigned.groupby('ictv_species_msl41'):
    lab=sub.organism.value_counts()
    species_rows.append({'ictv_species_msl41':sp,'genus':genus_of_species[sp],'records':len(sub),
      'pct_included':round(100*len(sub)/len(df),2),'organism_labels':sub.organism.nunique(),
      'organism_label_detail':'; '.join(f'{a} ({b})' for a,b in lab.items()),
      'complete_like_n':int((sub.is_complete_like=='True').sum()),
      'complete_like_pct':round(100*(sub.is_complete_like=='True').mean(),1),
      'median_length_nt':float(sub.seq_length.median()),'top_host':mode(sub.host_unified),
      'top_sample_country':mode(sub.sample_country)})
species_df=pd.DataFrame(species_rows).sort_values('records',ascending=False)
species_df.to_csv(DATA/'ictv_species_counts_msl41_20261228.tsv',sep='\t',index=False)
dup=species_df[species_df.organism_labels>1].copy()
dup.to_csv(DATA/'ictv_species_multiple_organism_labels_20261228.tsv',sep='\t',index=False)
un_labels=labels[labels.unassigned_records>0].sort_values('unassigned_records',ascending=False)
un_labels.to_csv(DATA/'ictv_unassigned_organism_labels_20261228.tsv',sep='\t',index=False)

summary={
 'msl_release':'MSL41 v1 (2025 release, 2026-03-20)','msl_doi':'10.5281/zenodo.19154110',
 'msl_betaflexiviridae_species':int(len(mb)),'included_records':int(len(df)),
 'organism_labels':int(df.organism.nunique()),
 'assigned_records':int(len(assigned)),'assigned_pct':round(100*len(assigned)/len(df),2),
 'assigned_species':int(assigned.ictv_species_msl41.nunique()),
 'unassigned_records':int(len(unassigned)),'unassigned_pct':round(100*len(unassigned)/len(df),2),
 'unassigned_labels':int(unassigned.organism.nunique()),
 'assignment_basis_counts':df.ictv_assignment_basis.value_counts().to_dict(),
 'species_with_multiple_organism_labels':int(len(dup)),
 'records_in_multi_label_species':int(dup.records.sum()),
 'organism_labels_split_across_species':int((labels.n_ictv_species>1).sum()),
 'genus_mismatch_assigned':int(((assigned.ictv_genus_msl41!='')&(assigned.ictv_genus_msl41!=assigned.genus)).sum()),
 'top_species':species_df.head(15).to_dict('records'),
 'korea_records':int((df.sample_country=='South Korea').sum()),
 'korea_assigned':int(((df.sample_country=='South Korea')&(df.ictv_species_msl41!='')).sum()),
 'korea_species':int(df[(df.sample_country=='South Korea')&(df.ictv_species_msl41!='')].ictv_species_msl41.nunique()),
}
(DATA/'ictv_species_audit_summary_20261228.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False))
print(json.dumps(summary,indent=2,ensure_ascii=False))

# Figure 2 v12: genus panels unchanged in data, panel C species
genus_rows=[]
for g,sub in df.groupby('genus'):
    genus_rows.append((g,len(sub),100*(sub.is_complete_like=='True').mean()))
genus_rows.sort(key=lambda x:-x[1])
fig,axes=plt.subplots(1,3,figsize=(13,4.6),gridspec_kw={'width_ratios':[1.25,1,1.35]})
ax=axes[0]; panel(ax,'A','Records by genus')
hbar(ax,['Unclassified/other' if g=='Unclassified_or_other' else g for g,_,_ in genus_rows],[n for _,n,_ in genus_rows],PALETTE[0])
for lbl in ax.get_yticklabels():
    if lbl.get_text()!='Unclassified/other': lbl.set_style('italic')
ax=axes[1]; panel(ax,'B','Complete-like share by genus')
rows=[r for r in genus_rows if r[1]>=30 and r[0]!='Unclassified_or_other']
y=np.arange(len(rows))[::-1]; ax.barh(y,[r[2] for r in rows],color=PALETTE[2],height=0.68)
ax.set_yticks(y,[r[0] for r in rows]); ax.set_xlabel('Complete-like records within genus (%)'); ax.set_xlim(0,100)
for lbl in ax.get_yticklabels(): lbl.set_style('italic')
for yi,r in zip(y,rows): ax.text(r[2],yi,f' {r[2]:.1f}%',va='center',fontsize=8)
ax=axes[2]; panel(ax,'C','Top ICTV species (MSL41)')
top=species_df.head(15)
hbar(ax,list(top.ictv_species_msl41),list(top.records),PALETTE[3])
for lbl in ax.get_yticklabels(): lbl.set_style('italic')
ax.tick_params(axis='y',labelsize=7.5)
save(fig,'Figure2_v12')

# Figure 6 v12: Korea species + global top species accumulation
korea=df[df.sample_country=='South Korea']
ko=korea[korea.ictv_species_msl41!=''].ictv_species_msl41.value_counts().head(12)
kg=korea.genus.value_counts()
fig,axes=plt.subplots(1,3,figsize=(13,4.4),gridspec_kw={'width_ratios':[1.25,1,1.35]})
ax=axes[0]; panel(ax,'A','South Korea sample cohort: ICTV species')
hbar(ax,list(ko.index),list(ko.values),PALETTE[5])
for lbl in ax.get_yticklabels(): lbl.set_style('italic')
ax.tick_params(axis='y',labelsize=7.5)
ax=axes[1]; panel(ax,'B','South Korea cohort: genera')
hbar(ax,['Unclassified/other' if g=='Unclassified_or_other' else g for g in kg.index],list(kg.values),PALETTE[1])
for lbl in ax.get_yticklabels():
    if lbl.get_text()!='Unclassified/other': lbl.set_style('italic')
ax=axes[2]; panel(ax,'C','All included records: cumulative totals')
for i,sp in enumerate(species_df.head(5).ictv_species_msl41):
    sub=df[df.ictv_species_msl41==sp]
    yc=pd.to_numeric(sub.year_created,errors='coerce').dropna().astype(int).value_counts().sort_index()
    ax.plot(yc.index,yc.cumsum().values,lw=2,color=PALETTE[i],label=sp)
ax.set_xlabel('GenBank create year'); ax.set_ylabel('Cumulative records'); ax.set_ylim(0,2650)
leg=ax.legend(frameon=False,fontsize=7,loc='upper left')
for txt in leg.get_texts(): txt.set_style('italic')
save(fig,'Figure6_v12')

# Supplementary workbook: append audit sheets, keep existing sheets
supp=TABLES/'Betaflexiviridae_PRISMA_supplementary_tables.xlsx'
with pd.ExcelWriter(supp,engine='openpyxl',mode='a',if_sheet_exists='replace') as xl:
    species_df.to_excel(xl,sheet_name='S16_ICTV_species_MSL41',index=False)
    labels.to_excel(xl,sheet_name='S17_label_to_ICTV_MSL41',index=False)
    dup.to_excel(xl,sheet_name='S18_multi_label_species',index=False)
    un_labels.to_excel(xl,sheet_name='S19_ICTV_unassigned',index=False)
print('done')
