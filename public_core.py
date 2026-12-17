"""Recover the pooled paired analysis and Table 2 using eight public exports.

This endpoint does not require the private study archive or any manuscript text.
Keep the generated individual-level table in a private output directory.
"""
import argparse
import itertools
import json
from collections import defaultdict
from pathlib import Path

from extract_pairs import (FIELDS, GENES, TISSUES, archive_quantities, check_unique,
                           pdc_quantities, read_archive, require, verify)
from focal_summary import aggregate
from reproduce import (CONTRASTS, add_table, contrast_statistics, inference_table_rows,
                       write_json, write_tsv)


HASHES = {
    'biospecimens.json': '084b980a119574abc4a46ab3da947357034e2c3c52d01b47859ff76400f9f6b0',
    'experimental_design.json': '684f7b956d09fdb1aa6dd6c1348b5550fdd4a6991e9f7e52b46ee4571878b345',
    'quant_log2_ratio.json': '7e7fd35a2613bd052641e63faa8243ff809a0744e9019171b921dbae32625330',
    'quant_unshared_log2_ratio.json': 'efbdc1b1a6fbf92d9450e603ff70facf2dc6ce8b79708fd78b45d77a17bade62',
    'HCCDB25.sample.zip': '2be806e344eeea47e4e05db5adb9b340bb7b64116a0f7276b5086f8f4f792b54',
    'HCCDB25_mRNA_level3.zip': '89bc3ca2b40e89ce115a58626c251eeb92a044ddc1ab5ad47e910545d6a107be',
    'Hu_sample.zip': '467db4db6b321d717f003ee49303640bf4f3d8fbe3a12a5e9b80c52aee1b0276',
    'Hu_abundance.zip': 'a7c8eea49dcdd20511e948302d922f7fcf630f421d13b0bec3c50fa615e3fe6c',
}
CHANNELS = ('tmt_126', 'tmt_127n', 'tmt_127c', 'tmt_128n', 'tmt_128c',
            'tmt_129n', 'tmt_129c', 'tmt_130n', 'tmt_130c', 'tmt_131', 'tmt_131c')


def load(path, field):
    return json.loads(path.read_text(encoding='utf-8'))['data'][field]


def protein_links(files):
    aliases = load(files['quant_log2_ratio.json'], 'quantDataMatrix')[0][1:]
    runs = dict(column.split(':', 1) for column in aliases)
    require(len(runs) == len(aliases) == 330, 'Unexpected PDC run count')
    specimens = load(files['biospecimens.json'], 'biospecimenPerStudy')
    check_unique((x['aliquot_id'] for x in specimens), 'aliquot')
    biospecimens = {x['aliquot_id']: x for x in specimens if x['pool'] == 'No'}
    meta = read_archive(files['Hu_sample.zip'])
    header = next(meta)
    hu = {}
    for fields in meta:
        record = dict(zip(header, fields, strict=True))
        if record['Tumor_code'] != 'LIHC' or not record['Patient_ID'].startswith('PDC000198.'):
            continue
        channel = int(record['TMT_plex'].split()[-1])
        key = record['Run_ID'].removesuffix('_raw'), channel
        require(key not in hu and 1 <= channel <= 11, 'Duplicate or invalid Hu channel')
        hu[key] = record
    require(len(hu) == 330, 'Unexpected Hu sample count')
    cases = defaultdict(dict)
    discordant = set()
    matched = set()
    for plex in load(files['experimental_design.json'], 'studyExperimentalDesign'):
        name = plex['plex_dataset_name']
        for i, key in enumerate(CHANNELS, 1):
            channel, = plex[key]
            run = channel['aliquot_run_metadata_id']
            if run not in runs:
                require(channel['aliquot_id'] not in biospecimens, 'Unexpected missing specimen')
                continue
            require(run not in matched, 'Repeated PDC run')
            matched.add(run)
            label = runs[run]
            bio = biospecimens[channel['aliquot_id']]
            case = bio['case_id']
            role = {'T': 'T', 'P': 'N'}[label[0]]
            bio_role = {'Primary Tumor': 'T', 'Solid Tissue Normal': 'N'}[bio['sample_type']]
            if role != bio_role:
                discordant.add(case)
            sample = hu[name, i]
            hu_role = {'NAT': 'N', 'Tumor': 'T'}[sample['Sample_type']]
            require(sample['Patient_ID'].split('.', 1)[1] == bio['case_submitter_id'],
                    'Hu patient and PDC case differ')
            require(hu_role == bio_role, 'Hu tissue and PDC biospecimen metadata differ')
            require(role not in cases[case], 'Repeated role within case')
            cases[case][role] = (run + ':' + label, sample['Sample_ID'], name, label)
    pairs = {c: a for c, a in cases.items() if set(a) == set(TISSUES)}
    require(matched == set(runs) and len(pairs) == 160 and len(discordant) == 1,
            'PDC pairing or tissue conflict count changed')
    return {c: a for c, a in pairs.items() if c not in discordant}


def linked_samples(files):
    protein = protein_links(files)
    require(len(protein) == 159, 'Unexpected eligible protein pair count')
    lookup = {pair['T'][3]: case for case, pair in protein.items()}
    require(len(lookup) == len(protein), 'Duplicate tumour alias')
    rows = {r[0]: r[1:] for r in read_archive(files['HCCDB25.sample.zip'])}
    rna = defaultdict(dict)
    for sample, patient, tissue, alias in zip(rows['SAMPLE_ID'], rows['PATIENT_ID'],
                                              rows['TYPE'], rows['SAMPLE_NAME'], strict=True):
        role = {'HCC': 'T', 'Adjacent': 'N'}[tissue]
        require(role not in rna[patient], 'Repeated RNA tissue')
        rna[patient][role] = sample, alias
    require(len(rna) == 158 and all(set(row) == set(TISSUES) for row in rna.values()), 'RNA pairing changed')
    cases, pdc, hu, rna_samples = {}, {}, {}, {}
    for pair in rna.values():
        # Only the tumour alias crosses modalities. Adjacent samples link within each patient.
        case = lookup.get(pair['T'][1])
        if case is None:
            continue
        require(case not in cases, 'Nonunique RNA to protein assignment')
        cases[case] = protein[case]['T'][2]
        for role in TISSUES:
            pdc[case, role], hu[case, role], plex, _ = protein[case][role]
            require(cases[case] == plex, 'Tissues span different plexes')
            rna_samples[case, role] = pair[role][0]
    for records in (pdc, hu, rna_samples):
        check_unique(records.values(), 'sample in linked cases')
    require(len(cases) == 156, 'Unexpected linked count')
    return cases, pdc, hu, rna_samples


def run(directory, output):
    files = {name: directory / name for name in HASHES}
    for name, path in files.items():
        verify(path, HASHES[name])
    cases, pdc, hu, samples = linked_samples(files)
    rna = archive_quantities(files['HCCDB25_mRNA_level3.zip'], samples, 'RNA')
    cdap, columns = pdc_quantities(files['quant_log2_ratio.json'], pdc)
    other, alternate = pdc_quantities(files['quant_unshared_log2_ratio.json'], pdc)
    require(columns == alternate, 'PDC measurement columns differ')
    mq = archive_quantities(files['Hu_abundance.zip'], hu, 'MaxQuant')
    output.mkdir(parents=True, exist_ok=False)
    values = []
    for case, role, gene in itertools.product(sorted(cases), TISSUES, GENES):
        cells = [source[gene][case, role] for source in (rna, cdap, mq, other)]
        values.append((case, role, gene[-1], *cells))
    path = output / 'paired_values.tsv'
    write_tsv(path, FIELDS, values)
    counts = aggregate(path)
    write_json(output / 'pooled_counts.json', counts)
    stats = []
    for contrast in CONTRASTS:
        a, b = contrast.split(' - ')
        def change(matrix, c):
            def delta(g):
                return matrix[g][c, 'T'] - matrix[g][c, 'N']
            return delta(a) - delta(b)
        rows = [dict(plex=plex, rna_patient_id=c, RNA_D=change(rna, c), protein_D=change(cdap, c))
                for c, plex in cases.items()]
        stats.append(contrast_statistics(contrast, rows))
    highest = 0.
    for i, row in enumerate(sorted(stats, key=lambda r: r['p'])):
        highest = max(highest, min(1., (len(stats) - i) * row['p']))
        row['holm'] = highest
    add_table(output, '2', ['Contrast', 'RNA positive', 'CDAP positive', 'Opposite signs',
                           'Difference, pp (95% CI)', 'Holm P'], inference_table_rows(stats))
    write_json(output / 'inference.json', stats)
    print(json.dumps(counts, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    run(args.source, args.output)
