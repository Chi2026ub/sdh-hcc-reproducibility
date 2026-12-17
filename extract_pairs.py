"""Extract paired SDH abundance values from the archived HCCDB, PDC and Hu exports.

Run with --project pointing to the study archive. Tissue IDs are linked by the
qualified case table. The adjacent tissue link is at patient level. No intensity
is inferred, centered or filled. Only the four target rows are retained.
"""

import argparse
import csv
import hashlib
import io
import itertools
import json
import math
from pathlib import Path
import zipfile


GENES = ('SDHA', 'SDHB', 'SDHC', 'SDHD')
ACCESSIONS = dict(zip(GENES, ('P31040', 'P21912', 'Q99643', 'O14521'), strict=True))
ENTREZ = dict(zip(GENES, ('6389', '6390', '6391', '6392'), strict=True))
TISSUES = ('T', 'N')
FIELDS = ('pdc_case_id', 'tissue', 'gene', 'RNA', 'CDAP', 'MaxQuant', 'unshared')


def require(ok, message):
    if not ok:
        raise ValueError(message)


def verify(path, digest):
    with path.open('rb') as stream:
        actual = hashlib.file_digest(stream, 'sha256').hexdigest()
    require(actual == digest, f'Archive checksum mismatch for {path.name}')


def records(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        fields = reader.fieldnames
        require(fields and len(set(fields)) == len(fields), f'Invalid header in {path.name}')
        for row in reader:
            require(None not in row and None not in row.values(), f'Invalid row in {path.name}')
            yield row


def read_archive(path):
    with zipfile.ZipFile(path) as archive:
        member, = [item for item in archive.infolist() if not item.is_dir()]
        with archive.open(member) as stream, io.TextIOWrapper(stream, encoding='utf-8-sig', newline='') as text:
            yield from csv.reader(text, delimiter='\t')


def number(token):
    if token is None or str(token).strip().lower() in ('', 'na', 'nan', 'null'):
        return None
    value = float(token)
    require(math.isfinite(value), 'Non-finite abundance')
    return value


def check_unique(values, field):
    values = list(values)
    require(all(values) and len(values) == len(set(values)), f'Missing or duplicate {field}')


def load_links(linkage, rna_metadata, pdc_metadata, hu_bridge):
    selected = [r for r in records(linkage) if r['primary_eligible'] == 'True']
    require(len(selected) == 156, 'Unexpected eligible case count')
    for key in ('pdc_case_id', 'pdc_patient_id', 'rna_patient_id'):
        check_unique((r[key] for r in selected), key)
    cases = {r['pdc_case_id']: r for r in selected}
    tissues = set(itertools.product(cases, TISSUES))

    sample_rows = list(read_archive(rna_metadata))
    check_unique(sample_rows[0][1:], 'HCCDB sample identifier')
    rna_meta = {r[0]: dict(zip(sample_rows[0][1:], r[1:], strict=True)) for r in sample_rows[1:]}
    rna = {}
    for case, tissue in tissues:
        link = cases[case]
        role = 'tumour' if tissue == 'T' else 'adjacent'
        sample = link[f'rna_{role}_sample_id']
        require(rna_meta['PATIENT_ID'][sample] == link['rna_patient_id']
                and rna_meta['TYPE'][sample] == ('HCC' if tissue == 'T' else 'Adjacent')
                and rna_meta['SAMPLE_NAME'][sample] == link[f'rna_{role}_alias'],
                'RNA patient or tissue assignment mismatch')
        rna[case, tissue] = sample
    check_unique(rna.values(), 'selected RNA sample')

    pdc = {}
    for row in records(pdc_metadata):
        case, tissue = row['case_id'], row['tissue']
        if case not in cases or row['primary_pair_eligible'] != 'True':
            continue
        pair = case, tissue
        require(pair in tissues and pair not in pdc, 'Invalid PDC case or tissue multiplicity')
        link = cases[case]
        role = 'tumour' if tissue == 'T' else 'normal'
        require(row['matrix_sample_label'] == link[f'pdc_{role}_sample_id']
                and row['patient_id'] == link['pdc_patient_id'] and row['plex'] == link['plex']
                and row['pool'] == 'No' and row['matrix_vs_biospecimen_tissue_agrees'] == 'True'
                and row['matrix_column'].split(':', 1)[1] == row['matrix_sample_label'], 'PDC specimen assignment mismatch')
        if tissue == 'T':
            require(row['matrix_sample_label'] == link['rna_tumour_alias'], 'Tumour alias mismatch')
        pdc[pair] = row
    require(set(pdc) == tissues, 'PDC tissue mapping incomplete')
    check_unique((r['matrix_column'] for r in pdc.values()), 'PDC matrix column')

    hu = {}
    for row in records(hu_bridge):
        case, tissue = row['pdc_case_id'], row['pdc_tissue']
        if case not in cases or row['status'] != 'agrees_pdc_primary':
            continue
        pair = case, tissue
        require(pair in tissues and pair not in hu, 'Invalid Hu case or tissue multiplicity')
        q = pdc[pair]
        require(row['hu_tissue'] == tissue and row['pdc_patient'] == row['hu_patient'] == q['patient_id']
                and row['pdc_mapped_sample'] == q['matrix_sample_label'] and row['plex'] == q['plex']
                and row['pdc_channel_interpreted'] == q['channel'].lower(), 'Hu reporter assignment mismatch')
        hu[pair] = row['hu_sample']
    require(set(hu) == tissues, 'Hu tissue mapping incomplete')
    check_unique(hu.values(), 'Hu sample')
    return rna, {key: q['matrix_column'] for key, q in pdc.items()}, hu


def archive_quantities(path, sample_keys, source):
    matrix = read_archive(path)
    header = next(matrix)
    require(len(header) == len(set(header)), f'Duplicate {source} column')
    offsets = {key: header.index(column) for key, column in sample_keys.items()}
    identifiers = ENTREZ if source == 'RNA' else ACCESSIONS
    gene_index = header.index('Symbol' if source == 'RNA' else 'gene_symbol')
    id_index = header.index('Entrez_ID' if source == 'RNA' else 'proID')
    result = {}
    for row in matrix:
        gene = row[gene_index]
        accession = row[id_index]
        if gene not in GENES and accession not in identifiers.values():
            continue
        require(len(row) == len(header) and gene not in result and identifiers.get(gene) == accession,
                f'Invalid or ambiguous {source} gene mapping')
        result[gene] = {key: number(row[index]) for key, index in offsets.items()}
    require(set(result) == set(GENES), f'Missing {source} gene')
    return result


def pdc_quantities(path, sample_keys):
    matrix = json.loads(path.read_text(encoding='utf-8'))['data']['quantDataMatrix']
    header = matrix[0]
    require(header[0] == 'Gene/Aliquot' and len(header) == 331 and len(matrix) == 10250,
            'Unexpected PDC matrix dimensions')
    check_unique(header, 'PDC column')
    offsets = {key: header.index(column) for key, column in sample_keys.items()}
    result = {}
    for row in matrix[1:]:
        gene = row[0]
        if gene not in GENES:
            continue
        require(gene not in result and len(row) == len(header), 'Invalid PDC gene row')
        result[gene] = {key: number(row[index]) for key, index in offsets.items()}
    require(set(result) == set(GENES), 'Missing PDC gene')
    return result, set(header[1:])


def extract(project):
    legacy = project / 'outputs/sdh-hcc-relative-v02'
    rna_dir = legacy / 'evidence_revision_v08/matched/access'
    pdc_dir = legacy / 'protein_sources/downloads/Gao2019'
    hu_dir = project / 'continuation_outputs/sdh_deepening_20261201'
    linkage = legacy / 'evidence_revision_v08/gao_matched/inputs/specimen_linkage.tsv'
    rna_meta = rna_dir / 'HCCDB25.sample.zip'
    pdc_meta = legacy / 'protein_sources/processed/Gao2019/sample_metadata_log2_ratio.tsv'
    hu_bridge = hu_dir / 'hu_bridge_final/hu_bridge_one_based_with_pdc_131_label.tsv'
    rna_source = rna_dir / 'HCCDB25_mRNA_level3_complete.zip'
    cdap_source = pdc_dir / 'quant_log2_ratio.json'
    unshared_source = pdc_dir / 'quant_unshared_log2_ratio.json'
    hu_source = hu_dir / 'inputs/Hu_abundance_20220316.zip'
    for path, expected in (
        (linkage, 'eefa000ef18d97f105a9d9c9ffd24be49aceac3e405ac068c2385b05a2cb5183'),
        (rna_meta, '2be806e344eeea47e4e05db5adb9b340bb7b64116a0f7276b5086f8f4f792b54'),
        (pdc_meta, '443de6753fb8ca5ef486dfe1c93bc3746f79275453d537758b7d34031a5e9324'),
        (hu_bridge, '96f4d6ebd57b697626808115d9249385e6570e55f3340fe5df30958610fecadf'),
        (rna_source, '89bc3ca2b40e89ce115a58626c251eeb92a044ddc1ab5ad47e910545d6a107be'),
        (cdap_source, '7e7fd35a2613bd052641e63faa8243ff809a0744e9019171b921dbae32625330'),
        (unshared_source, 'efbdc1b1a6fbf92d9450e603ff70facf2dc6ce8b79708fd78b45d77a17bade62'),
        (hu_source, 'a7c8eea49dcdd20511e948302d922f7fcf630f421d13b0bec3c50fa615e3fe6c'),
    ):
        verify(path, expected)

    rna_ids, pdc_ids, hu_ids = load_links(linkage, rna_meta, pdc_meta, hu_bridge)
    rna = archive_quantities(rna_source, rna_ids, 'RNA')
    cdap, columns = pdc_quantities(cdap_source, pdc_ids)
    unshared, other_columns = pdc_quantities(unshared_source, pdc_ids)
    require(columns == other_columns, 'PDC sample inventories differ')
    maxquant = archive_quantities(hu_source, hu_ids, 'MaxQuant')

    values = []
    incomplete = set()
    cases = sorted({case for case, tissue in rna_ids})
    for case, tissue, gene in itertools.product(cases, TISSUES, GENES):
        key = case, tissue
        cells = [matrix[gene][key] for matrix in (rna, cdap, maxquant, unshared)]
        require(cells[0] is not None and cells[1] is not None, 'Missing primary RNA or CDAP value')
        if None in cells:
            incomplete.add(case)
        values.append((case, tissue, gene[-1], *cells))
    require(len(values) == 1248 and len(cases) - len(incomplete) >= 152, 'Paired coverage changed')
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True, help='New TSV file')
    args = parser.parse_args()
    require(not args.output.exists(), 'Choose a new output file')
    values = extract(args.project)
    with args.output.open('x', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(FIELDS)
        writer.writerows(values)
    missing = {name: sum(row[i] is None for row in values) for i, name in enumerate(FIELDS[3:], 3)}
    print(json.dumps({'rows': len(values), 'missing': missing}, sort_keys=True))


if __name__ == '__main__':
    main()
