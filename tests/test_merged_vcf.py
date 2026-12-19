import csv
import gzip
import os
import shutil

import pytest

from dgva_extraction import merged_vcf
from dgva_extraction.cli import main

pytestmark = pytest.mark.skipif(not (shutil.which('bcftools') and shutil.which('bgzip')),
                                reason='needs bcftools and bgzip on the PATH')

STUDY = 'nstd9'
ASSEMBLY = 'GCA_000001405.15'


def header(samples, descriptions=('D1',), remapped=False):
    lines = ['##fileformat=VCFv4.4', '##source=dgva-extraction 1.0', f'##reference={ASSEMBLY}', '##contig=<ID=chr1,length=10000>',
             '##contig=<ID=chr2,length=10000>', f'##DGVa_study={STUDY}', '##DGVa_records=calls',
             '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
             '##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="Length">',
             '##INFO=<ID=EXPERIMENT_DESCRIPTION,Number=.,Type=String,Description="Description">',
             '##ALT=<ID=DEL,Description="Deletion">', '##ALT=<ID=DUP,Description="Duplication">']
    if remapped:
        lines.append('##DGVa_placements=remapped')
    lines += [f'##DGVa_experiment_description=<ID={description},Type=Discovery>' for description in descriptions]
    if samples:
        lines += ['##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
                  '##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">']
        lines += [f'##SAMPLE=<ID={sample},Type=Sample>' for sample in samples]
    columns = ['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO'] + (['FORMAT', *samples] if samples else [])
    return '\n'.join(lines + ['\t'.join(columns)]) + '\n'


def record(chrom, pos, identifier, alt, description, sample_value=None):
    end = pos + 99
    fields = [chrom, str(pos), identifier, 'N', alt, '.', '.',
              f'END={end};SVLEN={-99 if alt == "<DEL>" else 99};EXPERIMENT_DESCRIPTION={description}']
    if sample_value:
        fields += ['GT:CN', sample_value]
    return '\t'.join(fields) + '\n'


def write_vcf(directory, name, text):
    os.makedirs(directory, exist_ok=True)
    path = os.path.join(directory, name)
    with open(path, 'w') as handle:
        handle.write(text)
    return path


@pytest.fixture
def extraction(tmp_path):
    """Samples S1 (in descriptions D1 and D2) and S2 (D1); esv1 and esv2 are different calls at the same position
    and allele, in S1's and S2's files."""
    directory = str(tmp_path / 'extraction')
    write_vcf(directory, f'{STUDY}_{ASSEMBLY}_D1.S1.calls.vcf', header(['S1']) +
              record('chr1', 100, 'esv1', '<DEL>', 'D1', '0/1:1') + record('chr2', 500, 'esv3', '<DUP>', 'D1', '0/1:3'))
    write_vcf(directory, f'{STUDY}_{ASSEMBLY}_D2.S1.calls.vcf', header(['S1'], ('D2',)) +
              record('chr1', 300, 'esv4', '<DUP>', 'D2', '0/1:4'))
    write_vcf(directory, f'{STUDY}_{ASSEMBLY}_D1.S2.calls.vcf', header(['S2']) +
              record('chr1', 100, 'esv2', '<DEL>', 'D1', '1/1:0'))
    write_vcf(directory, f'{STUDY}_{ASSEMBLY}.regions.vcf', header([]).replace('calls', 'regions') +
              record('chr1', 90, 'esv10', '<DEL>', 'D1'))
    write_vcf(directory, f'{STUDY}_{ASSEMBLY}.stats.tsv', 'key\tvalue\n')
    return directory


def read_merged(path):
    """(samples, records as dicts) of a merged VCF."""
    samples, records = [], []
    with gzip.open(path, 'rt') as handle:
        for line in handle:
            if line.startswith('#CHROM'):
                samples = line.rstrip('\n').split('\t')[9:]
            elif not line.startswith('#'):
                fields = line.rstrip('\n').split('\t')
                records.append({'chrom': fields[0], 'pos': int(fields[1]), 'id': fields[2], 'info': fields[7],
                                'samples': dict(zip(samples, fields[9:]))})
    return samples, records


def header_lines(path):
    with gzip.open(path, 'rt') as handle:
        return [line.rstrip('\n') for line in handle if line.startswith('##')]


def test_the_calls_of_every_sample_and_description_in_one_record_per_call(extraction, tmp_path):
    output = str(tmp_path / 'merged')

    rows = merged_vcf.merge_study(extraction, STUDY, output, merged_vcf.Bcftools())

    assert [(row['assembly'], row['step'], row['state']) for row in rows] == [(ASSEMBLY, 'merge', 'ok')]
    samples, records = read_merged(os.path.join(output, f'{STUDY}_{ASSEMBLY}.calls.merged.vcf.gz'))
    assert samples == ['S1', 'S2']
    assert [(record['chrom'], record['pos'], record['id']) for record in records] == [
        ('chr1', 100, 'esv1'), ('chr1', 100, 'esv2'), ('chr1', 300, 'esv4'), ('chr2', 500, 'esv3')]
    by_id = {record['id']: record for record in records}
    # Each call keeps its own sample's values and its own INFO; the other sample is empty.
    assert by_id['esv1']['samples'] == {'S1': '0/1:1', 'S2': './.:.'}
    assert by_id['esv2']['samples'] == {'S1': './.:.', 'S2': '1/1:0'}
    # bcftools writes the Number=A keys (SVLEN) last: the same keys and values, in another order.
    assert set(by_id['esv4']['info'].split(';')) == {'END=399', 'SVLEN=99', 'EXPERIMENT_DESCRIPTION=D2'}
    assert os.path.exists(os.path.join(output, f'{STUDY}_{ASSEMBLY}.calls.merged.vcf.gz.csi'))


def test_the_header_keeps_every_description_and_sample_and_no_bcftools_line(extraction, tmp_path):
    output = str(tmp_path / 'merged')
    merged_vcf.merge_study(extraction, STUDY, output, merged_vcf.Bcftools())

    lines = header_lines(os.path.join(output, f'{STUDY}_{ASSEMBLY}.calls.merged.vcf.gz'))
    assert [line for line in lines if line.startswith('##DGVa_experiment_description')] == [
        '##DGVa_experiment_description=<ID=D1,Type=Discovery>', '##DGVa_experiment_description=<ID=D2,Type=Discovery>']
    assert [line for line in lines if line.startswith('##SAMPLE')] == [
        '##SAMPLE=<ID=S1,Type=Sample>', '##SAMPLE=<ID=S2,Type=Sample>']
    assert not [line for line in lines if line.startswith('##bcftools')]


def test_the_regions_vcf_is_compressed_apart(extraction, tmp_path):
    output = str(tmp_path / 'merged')
    merged_vcf.merge_study(extraction, STUDY, output, merged_vcf.Bcftools())

    samples, records = read_merged(os.path.join(output, f'{STUDY}_{ASSEMBLY}.regions.vcf.gz'))
    assert (samples, [record['id'] for record in records]) == ([], ['esv10'])
    assert os.path.exists(os.path.join(output, f'{STUDY}_{ASSEMBLY}.regions.vcf.gz.csi'))


def test_samples_merged_in_groups_give_the_same_file(extraction, tmp_path):
    write_vcf(extraction, f'{STUDY}_{ASSEMBLY}_D1.S3.calls.vcf', header(['S3']) +
              record('chr2', 100, 'esv5', '<DEL>', 'D1', '0/1:1'))
    merged_vcf.merge_study(extraction, STUDY, str(tmp_path / 'one'), merged_vcf.Bcftools())

    merged_vcf.merge_study(extraction, STUDY, str(tmp_path / 'groups'), merged_vcf.Bcftools(), group_size=2)

    name = f'{STUDY}_{ASSEMBLY}.calls.merged.vcf.gz'
    one, groups = read_merged(str(tmp_path / 'one' / name)), read_merged(str(tmp_path / 'groups' / name))
    assert groups[0] == one[0] == ['S1', 'S2', 'S3']
    assert groups[1] == one[1]


def test_a_study_without_samples_has_its_descriptions_joined(tmp_path):
    directory = str(tmp_path / 'extraction')
    write_vcf(directory, f'{STUDY}_{ASSEMBLY}_D1.calls.vcf', header([]) + record('chr1', 300, 'esv1', '<DEL>', 'D1'))
    write_vcf(directory, f'{STUDY}_{ASSEMBLY}_D2.calls.vcf', header([], ('D2',)) +
              record('chr1', 100, 'esv2', '<DEL>', 'D2'))

    rows = merged_vcf.merge_study(directory, STUDY, str(tmp_path / 'merged'), merged_vcf.Bcftools())

    assert rows[0]['state'] == 'ok'
    samples, records = read_merged(str(tmp_path / 'merged' / f'{STUDY}_{ASSEMBLY}.calls.merged.vcf.gz'))
    assert (samples, [record['id'] for record in records]) == ([], ['esv2', 'esv1'])


def test_remapped_placements_are_merged_apart(extraction, tmp_path):
    remappings = str(tmp_path / 'remappings')
    write_vcf(remappings, f'{STUDY}_GCA_000001405.14_D1.S1.remapped.calls.vcf', header(['S1'], remapped=True) +
              record('chr1', 100, 'esv1', '<DEL>', 'D1', '0/1:1'))
    write_vcf(remappings, f'{STUDY}_{ASSEMBLY}_D1.S2.remapped.calls.vcf', header(['S2'], remapped=True) +
              record('chr1', 200, 'esv7', '<DEL>', 'D1', '0/1:1'))
    output = str(tmp_path / 'merged')
    merged_vcf.merge_study(extraction, STUDY, output, merged_vcf.Bcftools())

    rows = merged_vcf.merge_study(remappings, STUDY, output, merged_vcf.Bcftools())

    assert [(row['assembly'], row['step'], row['state']) for row in rows] == [
        ('GCA_000001405.14', 'merge_remapped', 'ok'), (ASSEMBLY, 'merge_remapped', 'ok')]
    _samples, submitted = read_merged(os.path.join(output, f'{STUDY}_{ASSEMBLY}.calls.merged.vcf.gz'))
    _samples, remapped = read_merged(os.path.join(output, f'{STUDY}_{ASSEMBLY}.remapped.calls.merged.vcf.gz'))
    assert 'esv7' not in {record['id'] for record in submitted}
    assert [record['id'] for record in remapped] == ['esv7']
    assert '##DGVa_placements=remapped' in header_lines(
        os.path.join(output, f'{STUDY}_{ASSEMBLY}.remapped.calls.merged.vcf.gz'))


def test_an_unsorted_vcf_fails_the_merge_and_leaves_no_file(extraction, tmp_path):
    write_vcf(extraction, f'{STUDY}_{ASSEMBLY}_D1.S2.calls.vcf', header(['S2']) +
              record('chr1', 500, 'esv2', '<DEL>', 'D1', '1/1:0') + record('chr1', 100, 'esv6', '<DEL>', 'D1', '0/1:1'))
    output = str(tmp_path / 'merged')

    (row,) = merged_vcf.merge_study(extraction, STUDY, output, merged_vcf.Bcftools())

    assert (row['state'], row['cause']) == ('failed', 'merge failed')
    assert 'bcftools index' in row['detail']
    assert [name for name in os.listdir(output) if not name.startswith('.')] == []


def test_vcf_names(tmp_path):
    directory = str(tmp_path)
    for name in (f'{STUDY}_{ASSEMBLY}.1.calls.vcf', f'{STUDY}_{ASSEMBLY}_D3.KWS1.calls.vcf',
                 f'{STUDY}_{ASSEMBLY}_D3.remapped.calls.vcf', f'{STUDY}_{ASSEMBLY}.remapped.regions.vcf',
                 f'{STUDY}_{ASSEMBLY}.regions.vcf', f'{STUDY}_{ASSEMBLY}.regions.vcf.errors_summary.1.txt',
                 f'nstd90_{ASSEMBLY}.regions.vcf'):
        write_vcf(directory, name, '')

    found = merged_vcf.find_vcfs(directory, STUDY)

    assert [(vcfs.assembly, vcfs.remapped, [os.path.basename(path) for path in vcfs.calls],
             vcfs.regions and os.path.basename(vcfs.regions)) for vcfs in found] == [
        (ASSEMBLY, False, [f'{STUDY}_{ASSEMBLY}.1.calls.vcf', f'{STUDY}_{ASSEMBLY}_D3.KWS1.calls.vcf'],
         f'{STUDY}_{ASSEMBLY}.regions.vcf'),
        (ASSEMBLY, True, [f'{STUDY}_{ASSEMBLY}_D3.remapped.calls.vcf'], f'{STUDY}_{ASSEMBLY}.remapped.regions.vcf')]


def test_the_merge_vcfs_command(extraction, tmp_path, capsys):
    status = str(tmp_path / 'status.tsv')

    assert main(['merge-vcfs', '--study', STUDY, '--input-dir', extraction, '--output-dir', str(tmp_path / 'merged'),
                 '--status-output', status]) == 0

    assert f'{STUDY} {ASSEMBLY} merge: ok' in capsys.readouterr().out
    with open(status) as handle:
        (row,) = csv.DictReader(handle, delimiter='\t')
    assert (row['study'], row['assembly'], row['step'], row['state']) == (STUDY, ASSEMBLY, 'merge', 'ok')
    assert main(['merge-vcfs', '--study', 'nstd90', '--input-dir', extraction,
                 '--output-dir', str(tmp_path / 'other')]) == 1
    assert main(['merge-vcfs', '--study', STUDY, '--assembly', 'GCA_000001405.14', '--input-dir', extraction,
                 '--output-dir', str(tmp_path / 'other')]) == 1
