"""Build the uniformly-named input files for the R pipeline (one-off conversion of the raw artifacts).
Raw sources: QIIME2 artifacts (3_table/3_tax/3_rep.qza), ku_metadata.txt, PICRUSt2 output.
Outputs go to draft/08_input/ with the naming scheme  <NN>_<content>.<ext>."""
import pandas as pd, numpy as np, re, gzip, os, shutil
RAW = '/home/claude/work/raw'
UP = '/mnt/user-data/uploads/3-KU-exercise'
OUT = '/home/claude/draft/08_input'
os.makedirs(OUT, exist_ok=True)

# ---------------- clinical metadata (43 participants with paired clinical and stool data)
meta = pd.read_csv(f'{UP}/input/ku_metadata.txt', sep='\t')
meta.columns = [c.strip() for c in meta.columns]
meta['SubjectID'] = meta['SubjectID'].str.replace(r'^(C|M|H)0([1-9])$', r'\1\2', regex=True)
meta['Group'] = meta['Group'].map({'C': 'Control', 'M': 'MICT', 'H': 'HIIT'})
meta = meta.sort_values(['Group', 'SubjectID'], key=lambda s: s.map({'Control': 0, 'MICT': 1, 'HIIT': 2}) if s.name == 'Group' else s.str.extract(r'(\d+)')[0].astype(int))
clin_vars = [c[:-2] for c in meta.columns if c.endswith('_1')]
assert len(clin_vars) == 78
# rename awkward source names
ren = {'Sit_anterior rolling': 'Sit_and_reach', 'TNFa': 'TNF_alpha', 'cP': 'Diastolic_viscosity', 'Sit_up': 'Sit_ups',
       'time_to_exhaustion': 'Time_to_exhaustion', 'IL6': 'IL_6', 'AGE': 'Skin_AGE', 'Fasting_glucose': 'Glucose_2nd_assay'}
def rn(c):
    for k, v in ren.items():
        if c == k or c.startswith(k + '_'):
            return v + c[len(k):]
    return c
meta.columns = [rn(c) for c in meta.columns]
clin_vars = [rn(c) for c in clin_vars]
# long/tidy: one row per subject, columns Var_1 (baseline) Var_2 (week 12)
cols = ['SubjectID', 'Group', 'Age', 'Height'] + [f'{v}_{t}' for v in clin_vars for t in (1, 2)]
meta[cols].to_csv(f'{OUT}/05_clinical_wide.tsv', sep='\t', index=False)
subjects = meta[['SubjectID', 'Group', 'Age', 'Height']].copy()
subjects['Exercise'] = np.where(subjects.Group == 'Control', 'Control', 'Exercise')
subjects.to_csv(f'{OUT}/04_subjects.tsv', sep='\t', index=False)

# sample metadata (86 samples): sample ID in the ASV table = <A|B><SubjectID>, A = after, B = before
sm = pd.DataFrame({'SampleID': [t + s for t in ('B', 'A') for s in subjects.SubjectID],
                   'SubjectID': list(subjects.SubjectID) * 2,
                   'Time': ['Before'] * len(subjects) + ['After'] * len(subjects)})
sm = sm.merge(subjects[['SubjectID', 'Group', 'Exercise']], on='SubjectID')
sm.to_csv(f'{OUT}/03_sample_metadata.tsv', sep='\t', index=False)

# ---------------- ASV table
asv = pd.read_csv(f'{RAW}/asv_counts.tsv', sep='\t', index_col=0)
asv = asv[sm.SampleID.tolist()]
asv = asv[(asv.sum(axis=1) > 0)]
asv = asv.astype(int)
asv.index.name = 'ASV'
asv.to_csv(f'{OUT}/01_asv_counts.tsv', sep='\t')
print('ASV table', asv.shape, 'depth', asv.sum().min(), asv.sum().max())

# ---------------- taxonomy (Greengenes2 / GTDB nomenclature kept verbatim)
tax = pd.read_csv([os.path.join(dp, f) for dp, dn, fn in os.walk(f'{RAW}/3_tax') for f in fn if f == 'taxonomy.tsv'][0], sep='\t')
tax = tax.rename(columns={'Feature ID': 'ASV'}).set_index('ASV')
ranks = ['Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species']
pref = ['d__', 'p__', 'c__', 'o__', 'f__', 'g__', 's__']
T = pd.DataFrame(index=tax.index, columns=ranks, dtype=object)
for i, s in tax.Taxon.items():
    parts = [p.strip() for p in s.split(';')]
    for r, pf in zip(ranks, pref):
        hit = [p[len(pf):] for p in parts if p.startswith(pf)]
        v = hit[0] if hit else ''
        T.loc[i, r] = v if v != '' else np.nan
T['Confidence'] = tax.Confidence
T = T.loc[asv.index]
# lineage-aware labels: unresolved ranks are labelled "Unclassified <lowest resolved taxon>"
def label_at(row, rank):
    k = ranks.index(rank)
    if pd.notna(row[rank]):
        return row[rank]
    for j in range(k - 1, -1, -1):
        if pd.notna(row[ranks[j]]):
            return f'Unclassified {row[ranks[j]]}'
    return 'Unclassified'
for r in ['Family', 'Genus', 'Species']:
    T[f'{r}_label'] = T.apply(lambda row: label_at(row, r), axis=1)
T.index.name = 'ASV'
T.to_csv(f'{OUT}/02_asv_taxonomy.tsv', sep='\t')
print('taxonomy', T.shape, 'genus labels', T.Genus_label.nunique(), 'species labels', T.Species_label.nunique(), 'family labels', T.Family_label.nunique())

# representative sequences
fa = [os.path.join(dp, f) for dp, dn, fn in os.walk(f'{RAW}/3_rep') for f in fn if f.endswith('.fasta')][0]
shutil.copy(fa, f'{OUT}/02b_asv_sequences.fasta')

# ---------------- clinical dictionary (label, unit, domain, direction of benefit)
# domain order requested: Body composition -> Fitness -> Bone -> Metabolic -> Inflammation/adipokines -> Cardiovascular -> Hematology
D = [
 ('Weight','Body weight','kg','Body composition',-1,'Weight'),
 ('BMI','Body mass index','kg/m²','Body composition',-1,'BMI'),
 ('Body_fat_mass','Body fat mass','kg','Body composition',-1,'Body fat mass'),
 ('Body_fat_pct','Body fat percentage','%','Body composition',-1,'Body fat (%)'),
 ('Muscle_mass','Muscle mass','kg','Body composition',1,'Muscle mass'),
 ('Skeletal_muscle_mass','Skeletal muscle mass','kg','Body composition',1,'Skeletal muscle mass'),
 ('Fat_free_mass','Fat-free mass','kg','Body composition',1,'Fat-free mass'),
 ('Waist_circumference','Waist circumference','cm','Body composition',-1,'Waist circumference'),
 ('Hip_circumference','Hip circumference','cm','Body composition',-1,'Hip circumference'),
 ('WHR','Waist-to-hip ratio','ratio','Body composition',-1,'Waist-to-hip ratio'),
 ('VO2peak','Peak oxygen uptake','mL·kg⁻¹·min⁻¹','Fitness',1,'VO2peak'),
 ('Time_to_exhaustion','Time to exhaustion','s','Fitness',1,'Time to exhaustion'),
 ('HRpeak','Peak heart rate','beats/min','Fitness',1,'HRpeak'),
 ('Grip_strength_R','Handgrip strength (right)','kg','Fitness',1,'Grip strength (R)'),
 ('Grip_strength_L','Handgrip strength (left)','kg','Fitness',1,'Grip strength (L)'),
 ('Sit_ups','Sit-ups','repetitions','Fitness',1,'Sit-ups'),
 ('Sit_and_reach','Sit-and-reach','cm','Fitness',1,'Sit-and-reach'),
 ('EOSS_PL','Postural sway, eyes open, stable surface','cm','Fitness',-1,'Sway (EO, stable)'),
 ('ECSS_PL','Postural sway, eyes closed, stable surface','cm','Fitness',-1,'Sway (EC, stable)'),
 ('EOUS_PL','Postural sway, eyes open, unstable surface','cm','Fitness',-1,'Sway (EO, unstable)'),
 ('ECUS_PL','Postural sway, eyes closed, unstable surface','cm','Fitness',-1,'Sway (EC, unstable)'),
 ('BMD','Total bone mineral density','g/cm²','Bone',1,'Total BMD'),
 ('BMC','Total bone mineral content','g','Bone',1,'Total BMC'),
 ('SBMD','Lumbar spine BMD','g/cm²','Bone',1,'Spine BMD'),
 ('SBMC','Lumbar spine BMC','g','Bone',1,'Spine BMC'),
 ('SArea','Lumbar spine bone area','cm²','Bone',1,'Spine area'),
 ('ST','Lumbar spine T-score','score','Bone',1,'Spine T-score'),
 ('SZ','Lumbar spine Z-score','score','Bone',1,'Spine Z-score'),
 ('FBMD','Femoral BMD','g/cm²','Bone',1,'Femur BMD'),
 ('FBMC','Femoral BMC','g','Bone',1,'Femur BMC'),
 ('FArea','Femoral bone area','cm²','Bone',1,'Femur area'),
 ('FT','Femoral T-score','score','Bone',1,'Femur T-score'),
 ('FZ','Femoral Z-score','score','Bone',1,'Femur Z-score'),
 ('Glucose','Glucose, point-of-care (finger-prick, SD LipidoCare lipid panel; raw column Glucose)','mg/dL','Metabolic',-1,'Glucose'),   # corrected 2026-10-19: NOT the laboratory fasting value
 ('Glucose_2nd_assay','Fasting glucose, laboratory (hexokinase UV, Cobas 8000; raw column Fasting_glucose)','mg/dL','Metabolic',-1,'Fasting glucose (lab)'),   # corrected 2026-10-19
 ('HbA1c','Glycated hemoglobin','%','Metabolic',-1,'HbA1c'),
 ('Insulin','Fasting insulin','µU/mL','Metabolic',-1,'Insulin'),
 ('TC','Total cholesterol','mg/dL','Metabolic',-1,'Total cholesterol'),
 ('TG','Triglycerides','mg/dL','Metabolic',-1,'Triglycerides'),
 ('HDL','HDL cholesterol','mg/dL','Metabolic',1,'HDL-C'),
 ('LDL','LDL cholesterol','mg/dL','Metabolic',-1,'LDL-C'),
 ('FFA','Free fatty acids','µEq/L','Metabolic',-1,'Free fatty acids'),
 ('Incretin','Incretin','pg/mL','Metabolic',1,'Incretin'),
 ('Skin_AGE','Skin autofluorescence (AGEs)','AU','Metabolic',-1,'Skin AGEs'),
 ('CRP','C-reactive protein','mg/dL','Inflammation/adipokines',-1,'CRP'),
 ('IL_6','Interleukin-6','pg/mL','Inflammation/adipokines',-1,'IL-6'),
 ('TNF_alpha','Tumor necrosis factor-α','pg/mL','Inflammation/adipokines',-1,'TNF-α'),
 ('Fibrinogen','Fibrinogen','mg/dL','Inflammation/adipokines',-1,'Fibrinogen'),
 ('Homocysteine','Homocysteine','µmol/L','Inflammation/adipokines',-1,'Homocysteine'),
 ('Leptin','Leptin','pg/mL','Inflammation/adipokines',-1,'Leptin'),
 ('Adiponectin','Adiponectin','ng/mL','Inflammation/adipokines',1,'Adiponectin'),
 ('Resistin','Resistin','pg/mL','Inflammation/adipokines',-1,'Resistin'),
 ('VEGF','Vascular endothelial growth factor','pg/mL','Inflammation/adipokines',0,'VEGF'),
 ('SBP','Systolic blood pressure','mmHg','Cardiovascular',-1,'SBP'),
 ('DBP','Diastolic blood pressure','mmHg','Cardiovascular',-1,'DBP'),
 ('MAP','Mean arterial pressure','mmHg','Cardiovascular',-1,'MAP'),
 ('PP','Pulse pressure','mmHg','Cardiovascular',-1,'Pulse pressure'),
 ('FMD','Flow-mediated dilation','%','Cardiovascular',1,'FMD'),
 ('PWV_R','Brachial–ankle pulse wave velocity (right)','cm/s','Cardiovascular',-1,'PWV (right)'),
 ('PWV_L','Brachial–ankle pulse wave velocity (left)','cm/s','Cardiovascular',-1,'PWV (left)'),
 ('ABI_R','Ankle–brachial index (right)','ratio','Cardiovascular',0,'ABI (right)'),
 ('ABI_L','Ankle–brachial index (left)','ratio','Cardiovascular',0,'ABI (left)'),
 ('HR','Resting heart rate','beats/min','Cardiovascular',-1,'Resting HR'),
 ('SV','Stroke volume','mL','Cardiovascular',1,'Stroke volume'),
 ('CO','Cardiac output','L/min','Cardiovascular',0,'Cardiac output'),
 ('SVR','Systemic vascular resistance','dyn·s·cm⁻⁵','Cardiovascular',-1,'SVR'),
 ('Blood_viscosity','Blood viscosity (systolic)','cP','Cardiovascular',-1,'Blood viscosity (systolic)'),
 ('Diastolic_viscosity','Blood viscosity (diastolic)','cP','Cardiovascular',-1,'Blood viscosity (diastolic)'),
 ('WBC','White blood cell count','10³/µL','Hematology',0,'WBC'),
 ('RBC','Red blood cell count','10⁶/µL','Hematology',0,'RBC'),
 ('Hb','Hemoglobin','g/dL','Hematology',0,'Hemoglobin'),
 ('Hct','Hematocrit','%','Hematology',0,'Hematocrit'),
 ('Lymphocyte','Lymphocytes','%','Hematology',0,'Lymphocytes (%)'),
 ('Monocyte','Monocytes','%','Hematology',0,'Monocytes (%)'),
 ('Eosinophil','Eosinophils','%','Hematology',0,'Eosinophils (%)'),
 ('Basophil','Basophils','%','Hematology',0,'Basophils (%)'),
 ('Platelet','Platelet count','10³/µL','Hematology',0,'Platelets'),
 ('Erythropoietin','Erythropoietin','mIU/mL','Hematology',0,'Erythropoietin'),
]
dic = pd.DataFrame(D, columns=['Variable', 'Name', 'Unit', 'Domain', 'Benefit_direction', 'Label'])
missing = set(clin_vars) - set(dic.Variable); extra = set(dic.Variable) - set(clin_vars)
assert not missing and not extra, (missing, extra)
dic['Domain_order'] = dic.Domain.map({d: i + 1 for i, d in enumerate(['Body composition', 'Fitness', 'Bone', 'Metabolic', 'Inflammation/adipokines', 'Cardiovascular', 'Hematology'])})
dic.to_csv(f'{OUT}/06_clinical_dictionary.tsv', sep='\t', index=False)

# ---------------- PICRUSt2
P = f'{UP}/cnu_ku/picrust2_out'
def rd(p):
    df = pd.read_csv(p, sep='\t', index_col=0)
    df = df[[c for c in sm.SampleID if c in df.columns]]
    return df
pw = rd(f'{P}/pathways_out/path_abun_unstrat.tsv.gz'); pw.index.name = 'pathway'
ko = rd(f'{P}/KO_metagenome_out/pred_metagenome_unstrat.tsv.gz'); ko.index.name = 'KO'
ec = rd(f'{P}/EC_metagenome_out/pred_metagenome_unstrat.tsv.gz'); ec.index.name = 'EC'
print('picrust', pw.shape, ko.shape, ec.shape)
pw.to_csv(f'{OUT}/07_picrust2_pathway_abundance.tsv', sep='\t')
ko.to_csv(f'{OUT}/08_picrust2_KO_abundance.tsv', sep='\t')
ec.to_csv(f'{OUT}/09_picrust2_EC_abundance.tsv', sep='\t')
nsti = pd.read_csv(f'{P}/KO_metagenome_out/weighted_nsti.tsv.gz', sep='\t')
nsti = nsti[nsti['sample'].isin(sm.SampleID)]
nsti.to_csv(f'{OUT}/10_picrust2_weighted_nsti.tsv', sep='\t', index=False)
# MetaCyc descriptions
desc = {}
with gzip.open('/mnt/user-data/uploads/2026 - 05 - 운동마이크로바이옴/claude/reference/metacyc_pathways_info.txt.gz', 'rt') as fh:
    for line in fh:
        a = line.rstrip('\n').split('\t')
        if len(a) >= 2: desc[a[0]] = a[1]
pd.DataFrame({'pathway': pw.index, 'description': [desc.get(p, '') for p in pw.index]}).to_csv(f'{OUT}/11_metacyc_pathway_descriptions.tsv', sep='\t', index=False)
print('pathways without description:', sum(1 for p in pw.index if p not in desc))
print(open(f'{OUT}/11_metacyc_pathway_descriptions.tsv').read()[:300])
