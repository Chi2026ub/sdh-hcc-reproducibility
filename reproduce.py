"""Build the SDH manuscript, figures and tables from the frozen inputs."""

import argparse
import csv
import hashlib
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path


REPO = Path(__file__).resolve().parent
INPUT_LOCK = REPO / 'inputs.lock.json'
GENES = ('SDHA', 'SDHB', 'SDHC', 'SDHD')
CONTRASTS = ('SDHC - SDHA', 'SDHC - SDHB', 'SDHC - SDHD',
             'SDHA - SDHB', 'SDHA - SDHD', 'SDHB - SDHD')
COUNT_INPUTS = (
    (
        'peptide_spectral_count_reconciliation.tsv',
        'Peptide counts across both branches',
        'Non-decoy PSM contributions and branch membership',
        'reported_Spectral_Count',
        'PSM_unique_spectrum_count_nondecoy_policy',
    ),
    (
        'protein_complete_occurrence_reconciliation.tsv',
        'Protein counts',
        'Intermediate support membership, mappings and contribution multiplicity',
        'reported_Total_Spectral_Count',
        'reconstructed_PP_mapping_occurrences_times_metadata_spectrum_multiplicity',
    ),
    (
        'SEPEP_preFDR_count_reconciliation.tsv',
        'SEPEP units before unit-level FDR filtering',
        'Processed peptide contributions',
        'reported_SEPEP_count',
        'sum_processed_peptide_count',
    ),
    (
        'SEPEP_matrix_reconciliation.tsv',
        'Final sample by label entries including missingness',
        'Assigned-label grouping and explicit exclusion mask',
        'matrix_count',
        'sample_filtered_count',
    ),
)
FROZEN_INFERENCE_FIELDS = (
    ('n', 'n'),
    ('plexes', 'occupied_plexes'),
    ('rna_positive', 'RNA_positive_n'),
    ('cdap_positive', 'protein_positive_n'),
    ('estimate', 'positive_share_difference_RNA_minus_protein'),
    ('low', 'cr1_ci_low'),
    ('high', 'cr1_ci_high'),
    ('holm', 'cr1_holm6_adjusted_p'),
)
MISSING_COUNTS = {'', 'NA', 'NaN', 'nan'}
TABLE_PLACEHOLDER = re.compile(r'^\{\{TABLE_(\w+)\}\}$', re.M)


def sha256(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def write_text(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(value, encoding='utf-8', newline='\n')


def write_json(path, value):
    write_text(path, json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + '\n')


def read_json(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def write_tsv(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def records(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        rows = list(reader)
    if not reader.fieldnames or any(None in row or None in row.values() for row in rows):
        raise ValueError(f'Invalid table shape: {path.name}')
    return rows


def check(condition, message):
    if not condition:
        raise ValueError(message)


def verify_inputs(directory, spec):
    for entry in spec['inputs']:
        filename = entry['file']
        path = directory / filename
        if not path.is_file():
            raise ValueError(f'Missing input: {filename}. See SOURCE_DATA.md.')
        valid = path.stat().st_size == entry['bytes'] and sha256(path) == entry['sha256']
        check(valid, f'Input checksum mismatch: {filename}')


def markup_table(header, rows):
    def escape(cell):
        return str(cell).replace('|', '\\|').replace('\r', '').replace('\n', '<br>')

    lines = [header, ['---'] * len(header), *rows]
    return '\n'.join('| ' + ' | '.join(map(escape, row)) + ' |' for row in lines) + '\n'


def add_table(output, table_id, header, rows):
    path = output / 'tables' / f'Table_{table_id}'
    write_tsv(path.with_suffix('.tsv'), header, rows)
    markdown = markup_table(header, rows)
    write_text(path.with_suffix('.md'), markdown.replace('](source_data/', '](../source_data/'))
    return markdown


def export_supplement_data(inputs, output, spec):
    inventory = []
    for item in spec['supplement_tables']:
        source = inputs / item['input']
        target = output / 'source_data' / source.name
        if source.suffix == '.tsv':
            with source.open(encoding='utf-8-sig', newline='') as stream:
                reader = csv.reader(stream, delimiter='\t')
                header = next(reader)
                rows = list(reader)
            check(all(len(row) == len(header) for row in rows), f'Ragged source table: {source.name}')
            write_tsv(target, header, rows)
            count = len(rows)
        else:
            write_json(target, read_json(source))
            count = None
        inventory.append({
            'table': item['id'],
            'file': target.relative_to(output).as_posix(),
            'rows': count,
            'sha256': sha256(target),
            'stage': item['stage'],
        })
    return inventory


def contrast_statistics(contrast, patients):
    from scipy.stats import t as student_t

    size = len(patients)
    patient_ids = {row['rna_patient_id'] for row in patients}
    check(size > 0 and len(patient_ids) == size, f'Empty or duplicated patient set: {contrast}')
    directions = [(float(row['RNA_D']), float(row['protein_D'])) for row in patients]
    check(all(abs(rna) > 1e-12 and abs(cdap) > 1e-12 for rna, cdap in directions), 'Unexpected zero in Gao156')
    differences = [int(rna > 0) - int(cdap > 0) for rna, cdap in directions]
    estimate = sum(differences) / size
    residuals_by_plex = defaultdict(list)
    for patient, difference in zip(patients, differences, strict=True):
        residuals_by_plex[patient['plex']].append(difference - estimate)

    # CR1 for the mean of paired sign indicators, clustered by TMT plex.
    plex_count = len(residuals_by_plex)
    df = plex_count - 1
    cluster_sum_squares = sum(math.fsum(group) ** 2 for group in residuals_by_plex.values())
    se = math.sqrt(plex_count / df * cluster_sum_squares) / size
    p_value = float(2 * student_t.sf(abs(estimate / se), df))
    half_width = float(student_t.ppf(.975, df)) * se
    return {
        'contrast': contrast,
        'n': size,
        'plexes': plex_count,
        'rna_positive': sum(rna > 0 for rna, _ in directions),
        'cdap_positive': sum(cdap > 0 for _, cdap in directions),
        'opposite': sum(rna * cdap < 0 for rna, cdap in directions),
        'estimate': estimate,
        'low': estimate - half_width,
        'high': estimate + half_width,
        'p': p_value,
    }


def matched_inference(inputs, output):
    patients = defaultdict(list)
    for row in records(inputs / 'analysis' / 'gao156_contrasts.tsv'):
        patients[row['contrast']].append(row)
    stats = [contrast_statistics(contrast, patients[contrast]) for contrast in CONTRASTS]
    running_max = 0.0
    for rank, result in enumerate(sorted(stats, key=lambda row: row['p'])):
        running_max = max(running_max, min(1.0, result['p'] * (len(stats) - rank)))
        result['holm'] = running_max

    baseline = {
        row['contrast']: row for row in records(inputs / 'tables' / 'Table_S3_matched_inference.tsv')
    }
    for row in stats:
        contrast = row['contrast']
        expected = baseline[contrast]
        for field, archived_field in FROZEN_INFERENCE_FIELDS:
            matches = math.isclose(row[field], float(expected[archived_field]), rel_tol=1e-8, abs_tol=1e-24)
            check(matches, f'Frozen Gao156 result changed: {contrast}, {field}')
        expected_opposite = int(expected['RNA_positive_protein_nonpositive']) + int(expected['RNA_nonpositive_protein_positive'])
        check(row['opposite'] == expected_opposite, f'Frozen Gao156 opposite-sign count changed: {contrast}')
    write_json(output / 'checks' / 'gao156_inference.json', stats)
    return stats


def evidence_summary(source, inputs, stats, observations):
    stages = source('Table_S5B_focal_stage_patient_values.tsv')
    common_patients = sum(row['contrast'] == 'SDHC-SDHD' for row in stages)
    coverage = source('Table_S8A_direct_standardization.tsv')
    eligible_proteins = sum(
        int(row['full_genes']) for row in coverage if row['mode'] == 'native' and float(row['tau']) == 0
    )
    matched_proteins = len({row['low_gene'] for row in source('Table_S8C_matched_low_gene_effects.tsv')})
    tissue_columns = {
        row['population']: int(row['source_columns'])
        for row in observations if row['branch'] == 'gene_wide' and row['gene'] == 'SDHD'
    }
    candidates = source('Table_S9A_preselected28_SDHD_sequence_coverage.tsv')
    protein_candidates = sum(row['candidate20_by_FragPipe'] == 'True' for row in candidates)
    sepep_candidates = sum(row['both_tissues_CD_SEPEP_positive'] == 'True' for row in candidates)
    sequence_summary = source('Table_S7C_CD_sequence_anchored_summary.tsv')
    dual_sequence_patients = int(next(row['n'] for row in sequence_summary if row['field'] == 'raw_field'))
    raw_files = read_json(inputs / 'tables' / 'Table_S15_RAW_input_hash_recheck.json')['files']
    complete_raw_files = sum(row['pass_'] is True for row in raw_files)
    linked_values = source('Table_S13_source_gene_values.tsv')
    linked_patients = len({row['rna_patient_id'] for row in linked_values if row['in_platform_44'] == 'True'})
    complete = source('Table_S18_same_TMT_case_coverage.tsv')
    counts = [sum(x['complete']=='True' and x['group']==g for x in complete)
              for g in ('DIA44','outside_DIA44')]
    return [
        ['Initial Gao RNA–CDAP comparison',
         f'{stats[0]["n"]} complete linked patients, {stats[0]["plexes"]} TMT plexes',
         'Initial comparison of RNA and protein'],
        ['CDAP and Hu MaxQuant', f'{counts[0]} with DIA and {counts[1]} other complete cases',
         'Two workflows for the same TMT acquisition'],
        ['Additional DIA comparison', f'{linked_patients} linked patients and {common_patients} with both DIA exports',
         'Comparison across acquisitions'],
        ['Dual-SDHD-sequence diagnostic', f'{dual_sequence_patients} of the {linked_patients} patients',
         'Dependence on sequence choice'],
        ['Gao protein coverage',
         f'{eligible_proteins:,} eligible proteins and {matched_proteins:,} matched low-coverage proteins',
         'Within-protein sign agreement'],
        ['Jiang public reanalysis export audit',
         f'{tissue_columns["all222"]} labelled tissue columns and {tissue_columns["prior56"]} selected columns for sensitivity',
         'Audit of protein and peptide-unit observations'],
        ['Jiang candidate qualification',
         f'{protein_candidates} protein-count candidates, {sepep_candidates} with dual-tissue C/D SEPEP observations',
         'Candidate availability only'],
        ['RAW technical pilot', f'One patient, adjacent and tumour fraction 1, {complete_raw_files} complete RAW files',
         'Spectral-count traceability'],
    ]


def inference_table_rows(stats):
    rows = []
    for result in stats:
        n = result['n']
        estimate = 100 * result['estimate']
        low = 100 * result['low']
        high = 100 * result['high']
        rows.append([
            result['contrast'], f'{result["rna_positive"]}/{n}', f'{result["cdap_positive"]}/{n}',
            f'{result["opposite"]}/{n}', f'{estimate:+.1f} ({low:.1f} to {high:.1f})', f'{result["holm"]:.3g}',
        ])
    return rows


def observation_table_rows(observation_by_gene):
    rows = []
    for gene in GENES:
        observation = observation_by_gene[gene]
        protein_positive = int(observation['protein_positive'])
        no_positive_sepep = protein_positive - int(observation['co_positive'])
        check(no_positive_sepep == int(observation['protein_positive_SEPEP_absent']),
              f'SEPEP absence definition changed for {gene}')
        rows.append([gene, protein_positive, int(observation['SEPEP_positive']), no_positive_sepep,
                     f'{100 * no_positive_sepep / protein_positive:.1f}%'])
    return rows


def peer_table_rows(members, sdhd_rate):
    labels = (
        'Basic comparable universe', 'Similar protein count and positive-column coverage',
        'Same global sequence-support category', 'Same annotated transmembrane category',
        'Same MitoCarta membership',
    )
    peer_sets = defaultdict(list)
    for member in members:
        if member['branch'] == 'gene_wide' and member['population'] == 'all222':
            peer_sets[int(member['nested_level'])].append(member)
    rows = []
    for level, label in enumerate(labels):
        group = peer_sets[level]
        check(len({member['gene'] for member in group}) == len(group), 'Unexpected duplicate peer gene')
        rates = [float(member['absent_rate']) for member in group]
        rows.append([label, f'{len(rates):,}', f'{100 * math.fsum(rates) / len(rates):.1f}%',
                     f'{100 * sdhd_rate:.1f}%', f'{sum(rate > sdhd_rate for rate in rates):,}'])
    return rows


def same_count(first, second):
    if first in MISSING_COUNTS or second in MISSING_COUNTS:
        return first in MISSING_COUNTS and second in MISSING_COUNTS
    return math.isclose(float(first), float(second), rel_tol=0, abs_tol=1e-10)


def reconciliation_table_rows(pilot):
    rows = []
    for filename, label, basis, reported, reconstructed in COUNT_INPUTS:
        entries = records(pilot / filename)
        discrepancies = 0
        for entry in entries:
            agrees = same_count(entry[reported], entry[reconstructed])
            check(agrees == (entry['match'] == 'True'), f'Count recheck differs: {filename}')
            discrepancies += not agrees
        rows.append([label, f'{len(entries):,}', basis, discrepancies])
    return rows


def main_tables(inputs, output, stats):
    def source(filename):
        return records(inputs / 'tables' / filename)

    observations = source('Table_S10A_gene_observation_summary.tsv')
    observation_by_gene = {
        row['gene']: row for row in observations if row['branch'] == 'gene_wide' and row['population'] == 'all222'
    }
    return {
        '1': add_table(output, '1', ['Evidence layer', 'Unit and retained size', 'Relationship and purpose'],
                       evidence_summary(source, inputs, stats, observations)),
        '2': add_table(output, '2', ['Contrast', 'RNA positive', 'CDAP positive', 'Opposite signs',
                                    'Difference, pp (95% CI)', 'Holm P'],
                       inference_table_rows(stats)),
        'SG': add_table(output, 'SG', ['Subunit', 'Protein-positive columns', 'SEPEP-positive columns',
                                    'Protein positive, no positive single-gene SEPEP', 'Conditional proportion'],
                       observation_table_rows(observation_by_gene)),
        'SH': add_table(output, 'SH', ['Cumulative restriction', 'Control genes', 'Mean control absence rate',
                                    'SDHD rate', 'Controls with higher rates than SDHD'],
                       peer_table_rows(source('Table_S11B_SDHD_nested_peer_members.tsv'),
                                       float(observation_by_gene['SDHD']['absent_rate']))),
        'SI': add_table(output, 'SI', ['Reporting layer', 'Rows or cells checked',
                                    'Retained evidence used for reconciliation', 'Residual discrepancies'],
                       reconciliation_table_rows(inputs / 'pilot')),
    }


def sample_size_range(rows, field):
    values = sorted({int(float(row[field])) for row in rows if row[field]})
    return str(values[0]) if len(values) == 1 else f'{values[0]}–{values[-1]}'


def supplement_tables(inputs, output, table_specs):
    strata = defaultdict(list)
    for row in records(inputs / 'tables' / 'Table_S1_current_mean_inference.tsv'):
        strata[row['dataset'], row['modality'], row['design']].append(row)
    cohort_rows = []
    for (dataset, modality, design), stratum in sorted(strata.items()):
        if design == 'paired':
            size = f'{sample_size_range(stratum, "n_pairs")} paired patients'
        else:
            tumours = sample_size_range(stratum, 'n_tumor_patients')
            donors = sample_size_range(stratum, 'n_normal_donors')
            size = f'{tumours} tumour patients and {donors} independent donors'
        cohort_rows.append([dataset, modality, design, size])
    tables = {'SA': add_table(output, 'SA', ['Source stratum', 'Modality', 'Design',
                                            'Contrast-specific units in Table S1'], cohort_rows)}
    for table_id, group in [('SB', 'historical'), ('SC', 'pilot'), ('SD', 'report'), ('SE', 'inputs'), ('SF', 'followup')]:
        rows = []
        for item in table_specs:
            if item['group'] == group:
                filename = Path(item['input']).name
                rows.append([item['id'], item['description'], f'[{filename}](source_data/{filename})'])
        if table_id == 'SC':
            for filename, description in [
                ('Figure_S1_values.tsv', 'Reconstructed contrasts for Figure S1'),
                ('Figure_2_gene_gaps.tsv', 'Reconstructed source gaps for Figure 2'),
            ]:
                rows.append(['—', description, f'[{filename}](source_data/{filename})'])
        tables[table_id] = add_table(output, table_id, ['Table', 'Description', 'File'], rows)
    return tables


def render_text(inputs, output, table_blocks, revision):
    used_tables = []
    for template, filename in [('manuscript.md.in', 'manuscript.md'), ('supplement.md.in', 'supplement.md')]:
        text = (inputs / 'templates' / template).read_text(encoding='utf-8')
        text = text.replace('{{REVISION}}', revision).replace('{{SHORT}}', revision[:12])
        check(not re.search(r'^\s*\|', text, flags=re.M), 'Handwritten table row found in manuscript template')
        for key in TABLE_PLACEHOLDER.findall(text):
            text = text.replace('{{TABLE_' + key + '}}', table_blocks[key].rstrip())
            used_tables.append(key)
        for link in re.findall(r'\]\(([^)]+)\)', text):
            if not link.startswith(('https://', 'http://', '#')):
                check((output / link).is_file(), f'Missing output linked from {filename}: {link}')
        write_text(output / filename, text)
    check(sorted(used_tables) == sorted(table_blocks),
          'Every generated table must appear once in the manuscript or supplement')


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, help='Directory containing the frozen input files')
    parser.add_argument('--output', required=True, type=Path, help='New or empty output directory')
    parser.add_argument('--figures-tables-only', action='store_true',
                        help='Use the 59 scientific inputs without the two manuscript templates')
    parser.add_argument('--revision', default='main',
                        help='Full Git commit ID for the version links in the paper (default: main)')
    return parser.parse_args()


def build(inputs, output, display_only=False, revision='main'):
    check(re.fullmatch(r'main|[0-9a-f]{40}', revision), 'Invalid revision')
    from figures import build_figures

    spec = read_json(INPUT_LOCK)
    if display_only:
        spec['inputs'] = [r for r in spec['inputs'] if not r['file'].startswith('templates/')]
        check(len(spec['inputs']) == 59, 'Scientific input inventory changed')
    check(not output.exists() or (output.is_dir() and not any(output.iterdir())), 'Use a new or empty output directory')
    verify_inputs(inputs, spec)
    output.mkdir(parents=True, exist_ok=True)

    inventory = export_supplement_data(inputs, output, spec)
    from paired_checks import analyze
    paired = analyze(inputs, output, records, write_json, write_tsv)
    build_figures(output)
    stats = matched_inference(inputs, output)
    main = main_tables(inputs, output, stats)
    supplement = supplement_tables(inputs, output, spec['supplement_tables'])
    main['3'] = add_table(output, '3', ['N','Pair','CDAP','MQ','Lost','Gained','Switched','Net, pp'],paired)
    supplement.update({key: main.pop(key) for key in ('SG','SH','SI')})
    if not display_only:
        render_text(inputs, output, main | supplement, revision)

    files = [
        {'file': path.relative_to(output).as_posix(), 'sha256': sha256(path), 'bytes': path.stat().st_size}
        for path in sorted(output.rglob('*')) if path.is_file()
    ]
    write_json(output / 'run_manifest.json', {
        'input_lock_sha256': sha256(INPUT_LOCK),
        'link_revision': None if display_only else revision,
        'inputs_verified': len(spec['inputs']),
        'figures': len(list((output / 'figures').glob('Figure_*.png'))),
        'main_tables': len(main),
        'supplement_inline_tables': len(supplement),
        'supplement_data_tables': inventory,
        'files': files,
        'python': sys.version.split()[0],
    })
    print(f'Built 7 figures, {len(main)} main tables, {len(supplement)} inline supplement tables '
          f'and {len(inventory)} supplement data exports.')


if __name__ == '__main__':
    args = arguments()
    try:
        build(args.inputs or (REPO / 'inputs'), args.output, args.figures_tables_only, args.revision)
    except (OSError, ValueError) as error:
        sys.exit(str(error))
