"""Check SDH observations in the original workbooks and verify RAW file hashes."""

import argparse
import hashlib
import math
from collections import defaultdict
from pathlib import Path, PureWindowsPath

from reproduce import GENES, check, read_json, records, write_json


RAW_BLOCK_BYTES = 4 * 1024 * 1024


def is_positive(value):
    if value in (None, '', 'NA'):
        return False
    number = float(value)
    return math.isfinite(number) and number > 0


def workbook_rows(path):
    from openpyxl import load_workbook

    workbook = load_workbook(path, read_only=True, data_only=True)
    try:
        yield from workbook.active.iter_rows(values_only=True)
    finally:
        workbook.close()


def protein_observations(path):
    rows = workbook_rows(path)
    tissue_columns = tuple(next(rows)[2:])
    check(len(tissue_columns)==222 and len(set(tissue_columns))==222, 'Tissue columns must be unique')
    observations = {}
    for row in rows:
        gene = row[1]
        if gene not in GENES:
            continue
        check(gene not in observations, 'Unexpected duplicate SDH protein row')
        observations[gene] = tuple(is_positive(value) for value in row[2:])
    check(set(observations) == set(GENES), 'Source protein workbook lacks one or more SDH targets')
    return tissue_columns, observations


def unique_sdh_labels(path):
    rows = workbook_rows(path)
    next(rows)
    mappings_by_label = defaultdict(set)
    for row in rows:
        if row[0]:
            mappings_by_label[str(row[0])].add(tuple(row[:8]))

    # A repeated label is usable only if its mapping records agree.
    genes_by_label = {}
    for label, mappings in mappings_by_label.items():
        if len(mappings) != 1:
            continue
        (mapping,) = mappings
        gene = mapping[6]
        if gene in GENES:
            genes_by_label[label] = gene
    return genes_by_label


def sepep_observations(path, tissue_columns, genes_by_label):
    rows = workbook_rows(path)
    check(tuple(next(rows)[1:]) == tissue_columns, 'Source tissue column identities or order differ')
    observations = {gene: [False] * len(tissue_columns) for gene in GENES}
    for row in rows:
        gene = genes_by_label.get(row[0])
        if gene is None:
            continue
        present_by_tissue = observations[gene]
        for column, value in enumerate(row[1:]):
            present_by_tissue[column] |= is_positive(value)
    return observations


def verify_jiang(paths, inputs):
    sepep_path, mapping_path, protein_path = paths
    tissue_columns, protein = protein_observations(protein_path)
    labels = unique_sdh_labels(mapping_path)
    sepep = sepep_observations(sepep_path, tissue_columns, labels)

    archived = records(inputs / 'tables/Table_S10A_gene_observation_summary.tsv')
    counts = []
    for gene in GENES:
        protein_positive = protein[gene]
        sepep_positive = sepep[gene]
        protein_only = sum(
            protein_present and not sepep_present
            for protein_present, sepep_present in zip(protein_positive, sepep_positive, strict=True)
        )
        observed = {
            'gene': gene,
            'protein_positive': sum(protein_positive),
            'SEPEP_positive': sum(sepep_positive),
            'protein_positive_SEPEP_absent': protein_only,
        }
        reference = next(
            row for row in archived
            if row['gene'] == gene and row['branch'] == 'gene_wide' and row['population'] == 'all222'
        )
        check(
            all(value == int(reference[key]) for key, value in observed.items() if key != 'gene'),
            f'Original workbook observation mismatch for {gene}',
        )
        counts.append(observed)

    return {
        'scope': 'Four SDH subunits in the original three workbooks',
        'columns': len(tissue_columns),
        'counts': counts,
    }


def raw_digests(path):
    # MD5 and SHA1 identify the archived files. SHA256 is also checked.
    digests = {
        'MD5': hashlib.md5(usedforsecurity=False),
        'SHA1': hashlib.sha1(usedforsecurity=False),
        'SHA256': hashlib.sha256(),
    }
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(RAW_BLOCK_BYTES), b''):
            for digest in digests.values():
                digest.update(block)
    return {name: digest.hexdigest() for name, digest in digests.items()}


def verify_raw(paths, inputs):
    expected = read_json(inputs / 'tables/Table_S15_RAW_input_hash_recheck.json')['files']
    files = []
    for path, reference in zip(paths, expected, strict=True):
        archived_name = PureWindowsPath(reference['file']).name
        check(path.name == archived_name, 'Unexpected RAW file name or order')
        check(path.stat().st_size == reference['bytes'], f'RAW input size differs: {path.name}')
        hashes = raw_digests(path)
        check(all(value == reference[name] for name, value in hashes.items()), f'RAW file hash differs: {path.name}')
        files.append({'file': path.name, 'bytes': reference['bytes'], **hashes})
    return {'scope': 'Whole-file identity for the two inputs, upstream of search', 'files': files}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', required=True, type=Path)
    parser.add_argument('--jiang', nargs=3, type=Path, metavar=('DATASET8', 'DATASET9', 'DATASET10'))
    parser.add_argument('--raw', nargs=2, type=Path, metavar=('ADJACENT', 'TUMOUR'))
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    if not args.jiang and not args.raw:
        parser.error('Choose --jiang, --raw or both')

    from reproduce import verify_inputs, INPUT_LOCK
    verify_inputs(args.inputs, read_json(INPUT_LOCK))
    results = {}
    if args.jiang:
        results['jiang'] = verify_jiang(args.jiang, args.inputs)
    if args.raw:
        results['raw'] = verify_raw(args.raw, args.inputs)
    write_json(args.output, results)
    print('Upstream verification written to', args.output)


if __name__ == '__main__':
    main()
