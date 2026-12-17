"""Reconstruct the five Jiang qualification tables from separate study inputs."""
import collections, csv, hashlib, itertools, json, pathlib, sys, urllib.parse
sys.stdout.reconfigure(encoding='utf-8')
from argparse import ArgumentParser
if not __debug__:
    raise RuntimeError('Run without -O, as this script validates inputs with assertions')
parser = ArgumentParser(description=__doc__)
parser.add_argument('--project', required=True, type=pathlib.Path)
parser.add_argument('--bridge', required=True, type=pathlib.Path)
parser.add_argument('--output', required=True, type=pathlib.Path)
args = parser.parse_args()
project = args.project
R = project / 'continuation_outputs/jiang_candidate_qualification_20261102'
OLD = R.parent / 'alternative_cohort_screen_20261102'
output = args.output
output.mkdir(exist_ok=False, parents=True)

def read(p):
    return json.loads(p.read_text(encoding='utf-8'))

def save(n, v):
    (output / n).write_text(json.dumps(v, ensure_ascii=False, indent=2, allow_nan=False) + '\n', encoding='utf-8')

def tsv(n, rr):
    with (output / n).open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rr[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rr)
manifest = read(R / 'inputs/SEPep_PMC_manifest.json')
assert manifest['doi'] == '10.1038/s41467-023-41558-2' and (not manifest['is_retracted'])
verified = []
for p, suffix in [(OLD / 'inputs/SEPep_dataset9.xlsx', 'MOESM12_ESM.xlsx'), (OLD / 'inputs/SEPep_dataset10.xlsx', 'MOESM13_ESM.xlsx'), (R / 'inputs/SEPep_dataset8.xlsx', 'MOESM11_ESM.xlsx'), (R / 'inputs/SEPep_article.xml', 'PMC10509223.1.xml')]:
    urls = manifest['media_urls'] + [manifest['xml_url']]
    url = next((u for u in urls if urllib.parse.urlparse(u).path.endswith(suffix)))
    md5 = urllib.parse.parse_qs(urllib.parse.urlparse(url).query)['md5'][0]
    assert hashlib.md5(p.read_bytes()).hexdigest() == md5
    verified.append({'file': str(p), 'official_md5': md5, 'sha256': hashlib.sha256(p.read_bytes()).hexdigest()})
mapping = read(OLD / 'SEPep_dataset9_source_audit.json')['sheets'][0]['SDH_rows']
mp = {r['values'][0]: r['values'] for r in mapping}
s8 = read(R / 'SEPep_dataset8_source_audit.json')['sheets'][0]
h8 = s8['first3_rows'][0]['values']
labels = h8[1:]
assert len(labels) == len(set(labels)) == 222
source8 = {r['values'][0]: dict(zip(labels, r['values'][1:])) for r in s8['SDH_rows']}
s10 = read(OLD / 'SEPep_dataset10_source_audit.json')['sheets'][0]
h10 = s10['first3_rows'][0]['values']
assert labels == h10[2:]
source10 = {r['values'][1]: dict(zip(labels, r['values'][2:])) for r in s10['SDH_rows']}
plan = read(OLD / 'qualification_before_effects.json')
candidate20 = plan['candidate_positive_CD_in_28']
assert len(candidate20) == 20
with args.bridge.open(encoding='utf-8-sig', newline='') as f:
    bridge = list(csv.DictReader(f, delimiter='\t'))
candidate28 = sorted({r['patient_id'] for r in bridge})
assert len(candidate28) == 28

def number(v):
    if v in [None, 'NA', '']:
        return None
    x = float(v)
    assert x >= 0
    return int(x) if x.is_integer() else x
long = []
dictionary = []
for unit, cc in source8.items():
    m = mp[unit]
    gene = m[6]
    assert gene in ['SDHA', 'SDHB', 'SDHC', 'SDHD'] and int(m[3]) == 1
    sequences = m[5].split(',')
    assert len(sequences) == int(m[1])
    dictionary.append({'SEPEP': unit, 'gene': gene, 'stripped_sequences': m[5], 'n_stripped_sequences': len(sequences), 'source_protein_ids': m[7], 'n_source_proteins': int(m[2]), 'source_single_gene': True})
    for label, v in cc.items():
        patient, tissue = label.rsplit('_', 1)
        x = number(v)
        long.append({'patient': patient, 'tissue': tissue, 'sample_label': label, 'gene': gene, 'SEPEP': unit, 'source_count': v, 'positive_observation': x is not None and x > 0, 'n_mapped_sequences': len(sequences), 'candidate20': patient in candidate20, 'preselected28': patient in candidate28})
tsv('SDH_SEPEP_observed_counts.tsv', long)
tsv('SDH_SEPEP_sequence_dictionary.tsv', dictionary)
dds = [r for r in dictionary if r['gene'] == 'SDHD']
assert len(dds) == 3 and all((r['n_stripped_sequences'] == 1 for r in dds))
dd_units = [r['SEPEP'] for r in dds]
dd_seq = {r['SEPEP']: r['stripped_sequences'] for r in dds}

def sum_observed(g, label):
    vv = [number(cc[label]) for u, cc in source8.items() if u.startswith(g + '_')]
    nonmissing = [x for x in vv if x is not None]
    return sum(nonmissing) if nonmissing else None

def n_dd_sequences(label):
    return sum((number(source8[u][label]) not in [None, 0] for u in dd_units))
seq_rows = []
for patient in candidate28:
    rr = {'patient': patient, 'candidate20_by_FragPipe': patient in candidate20}
    for tissue in ['N', 'T']:
        label = patient + '_' + tissue
        rr[tissue + '_SDHD_protein_PSM'] = source10['SDHD'][label]
        rr[tissue + '_SDHD_SEPEP_PSM_sum'] = sum_observed('SDHD', label)
        rr[tissue + '_SDHC_SEPEP_PSM_sum'] = sum_observed('SDHC', label)
        rr[tissue + '_SDHD_distinct_observed_sequences'] = n_dd_sequences(label)
        for u in dd_units:
            rr[tissue + '_' + dd_seq[u]] = source8[u][label]
    rr['both_tissues_SDHD_at_least_1_sequence'] = all((rr[t + '_SDHD_distinct_observed_sequences'] >= 1 for t in ['N', 'T']))
    rr['both_tissues_SDHD_at_least_2_sequences'] = all((rr[t + '_SDHD_distinct_observed_sequences'] >= 2 for t in ['N', 'T']))
    rr['both_tissues_SDHD_at_least_2_PSM'] = all((rr[t + '_SDHD_SEPEP_PSM_sum'] is not None and rr[t + '_SDHD_SEPEP_PSM_sum'] >= 2 for t in ['N', 'T']))
    rr['both_tissues_CD_SEPEP_positive'] = all((sum_observed(g, patient + '_' + t) not in [None, 0] for g in ['SDHC', 'SDHD'] for t in ['N', 'T']))
    seq_rows.append(rr)
tsv('preselected28_SDHD_sequence_coverage.tsv', seq_rows)
assert len({(q['patient_id'], q['tissue']) for q in bridge}) == len(bridge) == 56
assert set(candidate20) == {q for q in candidate28 if all(((number(source10[g][q + '_' + t]) or 0) > 0 for g in ('SDHC', 'SDHD') for t in ('T', 'N')))}
prior = bridge
import gzip, io, re, zipfile, openpyxl, pypdf
D = project / 'outputs/sdh-hcc-relative-v02/protein_sources/downloads/Jiang2019'
write = tsv
wb = openpyxl.load_workbook(D / 'MaxQuant_searching_supplement.xlsx', read_only=True, data_only=True)
author = {}
for name in ['Quality accessment (248) ', 'Quantitative analysis (222)']:
    rows = wb[name].iter_rows(values_only=True)
    heads = next(rows)
    records = []
    for values in rows:
        r = dict(zip(heads, values))
        if r['Experiment'] is not None:
            records.append(r)
    assert len(records) == (248 if name.startswith('Quality') else 222)
    named = [r for r in records if re.fullmatch('L\\d{3}_[NT]', str(r['Sample_ID']))]
    author[name] = {r['Sample_ID']: r for r in named}
    assert len(author[name]) == len(named)
description = [r[0] for r in wb['Description'].values if r[0]]
wb.close()
data8 = json.loads((R / 'SEPep_dataset8_source_audit.json').read_text(encoding='utf-8'))
new_labels = data8['sheets'][0]['first3_rows'][0]['values'][1:]
raw = json.loads((R.parent / 'validation_resource_search_20261026/known_cohort_refresh/official_metadata/Jiang_PXD006512_files_all.json').read_text(encoding='utf-8'))
raw = [r for r in raw if r['fileName'].lower().endswith('.raw')]
geo = {}
current = None
with gzip.open(D / 'GSE124535_family.soft.gz', 'rt', encoding='utf-8') as f:
    for line in f:
        line = line.rstrip('\n')
        if line.startswith('^SAMPLE = '):
            current = line.split(' = ', 1)[1]
            geo[current] = {}
        elif current is not None and line.startswith('!Sample_') and (' = ' in line):
            key, value = line.split(' = ', 1)
            geo[current].setdefault(key, []).append(value)
clinical_archive = D / '41586_2019_987_MOESM4_ESM.zip'
with zipfile.ZipFile(clinical_archive) as z:
    assert z.testzip() is None
    member = next((n for n in z.namelist() if n.endswith('Table 1.pdf')))
    data = z.read(member)
doc = pypdf.PdfReader(io.BytesIO(data))
clinical_text = '\n'.join((p.extract_text() or '' for p in doc.pages))
clinical = {}
for block in re.split('(?=L\\d{3}\\s+[MF]\\s+)', clinical_text)[1:]:
    values = block.split()[:22]
    assert len(values) == 22 and values[18] in ['Pass', 'Fail']
    clinical[values[0]] = {'clinical_QC': values[18], 'BCLC': values[6], 'RNAseq_flag': values[21]}
assert len(clinical) == 110
result = []
inventory = []
for old in prior:
    patient = old['patient_id']
    tissue = old['tissue']
    label = patient + '_' + tissue
    assert label in new_labels
    aa = author['Quality accessment (248) '][label]
    assert aa['Experiment'] == old['experiment_id']
    assert label in author['Quantitative analysis (222)']
    assert author['Quantitative analysis (222)'][label]['Experiment'] == aa['Experiment']
    gg = geo[old['geo_accession']]
    assert gg['!Sample_title'] == [old['sample_id_RNA']]
    assert aa['Experiment'] in gg['!Sample_description']
    chars = dict((x.split(': ', 1) for x in gg['!Sample_characteristics_ch1']))
    role = {'non-tumor': 'N', 'tumor': 'T', 'HCC': 'T'}[chars['tissue']]
    assert role == tissue
    prefix = aa['Raw_file']
    matched = [r for r in raw if r['fileName'].startswith(prefix + '_')]
    alias = aa['Experiment']
    alias_pattern = re.compile('(?:^|_)' + re.escape(alias[:-1]) + '_?' + re.escape(alias[-1]) + '(?:_|\\.raw$)')
    alias_matches = [r for r in raw if alias_pattern.search(r['fileName'])]
    assert clinical[patient]['clinical_QC'] == 'Pass'
    result.append({'patient': patient, 'tissue': tissue, 'new_FragPipe_and_SEPEP_label': label, 'original_author_sample_ID': aa['Sample_ID'], 'original_experiment_alias': aa['Experiment'], 'GEO_accession': old['geo_accession'], 'GEO_title': gg['!Sample_title'][0], 'GEO_original_experiment_alias': aa['Experiment'], 'GEO_tissue': chars['tissue'], 'original_author_RAW_prefix': prefix, 'official_RAW_fractions_exact_full_prefix': len(matched), 'official_RAW_fractions_Experiment_alias_only': len(alias_matches), 'strict_full_prefix_six': len(matched) == 6, **clinical[patient], 'candidate20': patient in plan['candidate_positive_CD_in_28'], 'bridge_level': 'Published sample-ID and original RAW-inventory metadata; any full-prefix exception remains unresolved, no new processing execution log or genotype/aliquot verification'})
    for r in alias_matches:
        inventory.append({'patient': patient, 'tissue': tissue, 'source_sample_ID': label, 'raw_filename': r['fileName'], 'exact_full_author_RAW_prefix': r['fileName'].startswith(prefix + '_'), 'size_bytes': int(r['fileSizeBytes']), 'source_SHA1': r['checksum']})
write('declared_sample_GEO_author_RAW_bridge.tsv', result)
write('original_RAW_inventory_for_28.tsv', inventory)

def tab(name):
    with (output / name).open(encoding='utf8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))
selected = [q['patient'] for q in seq_rows if q['candidate20_by_FragPipe'] and q['both_tissues_CD_SEPEP_positive']]
same = [q for q in selected if any((all(((number(source8[u][q + '_' + t]) or 0) > 0 for t in ('T', 'N'))) for u in dd_units))]
assert len(selected) == 8
bridge = tab('declared_sample_GEO_author_RAW_bridge.tsv')
coverage = tab('preselected28_SDHD_sequence_coverage.tsv')
raw = tab('original_RAW_inventory_for_28.tsv')
out = []
for rr in coverage:
    if rr['patient'] not in selected:
        continue
    b = {v['tissue']: v for v in bridge if v['patient'] == rr['patient']}
    row = {k: rr[k] for k in ['patient', 'N_SDHD_protein_PSM', 'T_SDHD_protein_PSM', 'N_SDHD_SEPEP_PSM_sum', 'T_SDHD_SEPEP_PSM_sum', 'N_SDHD_distinct_observed_sequences', 'T_SDHD_distinct_observed_sequences']}
    row.update(same_D_sequence_observed_both=rr['patient'] in same, original_clinical_QC='Pass', published_GEO_author_ID_bridge='confirmed', N_GSM=b['N']['GEO_accession'], T_GSM=b['T']['GEO_accession'], N_full_prefix_fraction_count=b['N']['official_RAW_fractions_exact_full_prefix'], T_full_prefix_fraction_count=b['T']['official_RAW_fractions_exact_full_prefix'], exact_later_execution_manifest='not_obtained', strict_Gao_patient_nonoverlap='not_established')
    out.append(row)
write('eight_sequence_observation_candidates.tsv', out)
exceptions = []
for b in bridge:
    matching = [a for a in raw if a['patient'] == b['patient'] and a['tissue'] == b['tissue']]
    fractions = []
    for a in matching:
        name = a['raw_filename']
        match = re.search('(?:_F|_)(0?[1-6])\\.raw$', name, re.I)
        fractions.append(int(match.group(1)) if match else None)
    assert sorted(fractions) == [1, 2, 3, 4, 5, 6], (b['patient'], b['tissue'], fractions)
    if b['strict_full_prefix_six'] == 'True':
        continue
    exceptions.append({'patient': b['patient'], 'tissue': b['tissue'], 'candidate20': b['candidate20'], 'candidate8': b['patient'] in selected, 'author_RAW_prefix': b['original_author_RAW_prefix'], 'strict_prefix_matches': b['official_RAW_fractions_exact_full_prefix'], 'experiment_alias_matches': len(matching), 'fraction_numbers': '1;2;3;4;5;6', 'filenames_without_full_prefix': ' ; '.join((a['raw_filename'] for a in matching if a['exact_full_author_RAW_prefix'] == 'False')), 'status': 'Alias and fractions documented; exact full-prefix discrepancy retained, no relabeling'})
write('RAW_prefix_exceptions_with_fraction_numbers.tsv', exceptions)
