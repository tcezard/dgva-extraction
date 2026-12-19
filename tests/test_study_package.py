import csv
import gzip
import hashlib
import json
import os

import pytest

from dgva_extraction import pipeline_run, study_package, variant_counts
from dgva_extraction.cli import main
from dgva_extraction.pipeline_plan import STATUS_COLUMNS

STUDY = 'nstd9'
GCA = 'GCA_000001405.15'
GCF = 'GCF_000001405.13'
VCF_HEADER = '##fileformat=VCFv4.4\n##source=dgva-extraction 1.0\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'


def write(path, text=''):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as handle:
        handle.write(text)
    return path


def write_tsv(path, columns, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, columns, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def write_vcf(directory, name, records):
    return write(os.path.join(directory, name),
                 VCF_HEADER + ''.join(f'chr1\t{100 + i}\tesv{i}\tN\t<DEL>\t.\t.\t.\n' for i in range(records)))


def write_merged(run, name, records):
    """A merged file as merge-vcfs writes it, for its record count (the merge itself: test_merged_vcf)."""
    path = os.path.join(run, 'merged', STUDY, name)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with gzip.open(path, 'wt') as handle:
        handle.write(VCF_HEADER + ''.join(f'chr1\t{100 + i}\tesv{i}\tN\t<DEL>\t.\t.\t.\n' for i in range(records)))
    write(path + '.csi', 'index')


def write_counts(directory, assembly, category, vcfs):
    rows = [{'study': STUDY, 'assembly': assembly, 'category': category, 'vcf': name, 'kind': 'calls', 'type': 'all',
             'records': records, 'variants': records} for name, records in vcfs.items()]
    rows.append({**rows[0], 'vcf': variant_counts.ALL_VCFS, 'records': sum(vcfs.values()),
                 'variants': sum(vcfs.values())})
    suffix = '.remapped' if category == variant_counts.REMAPPED else ''
    variant_counts.write_counts(os.path.join(directory, f'{STUDY}_{assembly}{suffix}{variant_counts.FILE_SUFFIX}'),
                                rows)


@pytest.fixture
def run_dir(tmp_path):
    """A finished run of one study: submitted on GCA (submittable) and GCF (RefSeq-only), remapped to GCA_..14."""
    run = str(tmp_path / 'run')
    extraction = os.path.join(run, 'extraction', STUDY)
    vcfs = {GCA: {f'{STUDY}_{GCA}.regions.vcf': 2, f'{STUDY}_{GCA}_D1.S1.calls.vcf': 3},
            GCF: {f'{STUDY}_{GCF}.regions.vcf': 1, f'{STUDY}_{GCF}_D1.S1.calls.vcf': 1}}
    for assembly, files in vcfs.items():
        for name, records in files.items():
            write_vcf(extraction, name, records)
        write_counts(extraction, assembly, variant_counts.SUBMITTED, files)
        write(os.path.join(extraction, f'{STUDY}_{assembly}.side_list.tsv'), 'accession\n')
        write(os.path.join(extraction, f'{STUDY}_{assembly}.stats.tsv'), 'key\tvalue\n')
        write(os.path.join(extraction, f'{STUDY}_{assembly}.log'), 'log\n')
    write(os.path.join(extraction, f'{STUDY}.samples.tsv'), 'sample\n')
    write(os.path.join(extraction, f'{STUDY}.experiment_descriptions.tsv'), 'id\n')

    remappings = os.path.join(run, 'remappings', STUDY)
    remapped = {f'{STUDY}_GCA_000001405.14.remapped.regions.vcf': 2}
    write_vcf(remappings, next(iter(remapped)), 2)
    write(os.path.join(remappings, next(iter(remapped)) + '.errors_summary.1.txt'), 'ok\n')
    write_counts(remappings, 'GCA_000001405.14', variant_counts.REMAPPED, remapped)
    write_tsv(os.path.join(remappings, f'{STUDY}.remappings.tsv'), ['study', 'assembly', 'vcfs'],
              [{'study': STUDY, 'assembly': 'GCA_000001405.14', 'vcfs': ','.join(remapped)}])

    write(os.path.join(run, 'dgva_json', f'{STUDY}.dgva.json'), '{}')
    write(os.path.join(run, 'dgva_json', f'{STUDY}.dgva_json_sections.tsv'), 'section\n')

    submission = os.path.join(run, 'submission', STUDY)
    for name in vcfs[GCA]:
        write_vcf(submission, name, vcfs[GCA][name])
    write(os.path.join(submission, f'{STUDY}_{GCA}.reference.fna'), '>chr1\nN\n')
    write(os.path.join(submission, f'{STUDY}_{GCA}.reference.fna.fai'), 'chr1\t1\n')
    write(os.path.join(submission, f'{GCA}_assembly_report.txt'), '# report\n')
    write(os.path.join(submission, f'{STUDY}.metadata_losses.tsv'), 'loss\n')
    write(os.path.join(submission, 'metadata.json'),
          json.dumps({'files': [{'fileName': name} for name in vcfs[GCA]]}))
    work = '/work/ab/cdef/' + STUDY
    write(os.path.join(submission, 'vcf_mapping_file.csv'), 'vcf,fasta,report\n' + ''.join(
        f'{work}/{name},{work}/{STUDY}_{GCA}.reference.fna,{work}/{GCA}_assembly_report.txt\n' for name in vcfs[GCA]))
    write(os.path.join(run, 'validation', STUDY, 'validation_output', 'report.txt'), 'all valid\n')
    write(os.path.join(run, 'validation', STUDY, 'validation_output', 'report.html'), '<html/>\n')

    for assembly, files in vcfs.items():
        write_merged(run, f'{STUDY}_{assembly}.regions.vcf.gz', files[f'{STUDY}_{assembly}.regions.vcf'])
        write_merged(run, f'{STUDY}_{assembly}.calls.merged.vcf.gz', files[f'{STUDY}_{assembly}_D1.S1.calls.vcf'])
    write_merged(run, f'{STUDY}_GCA_000001405.14.remapped.regions.vcf.gz', 2)

    write_tsv(os.path.join(run, 'plan', 'plan', 'submitted.tsv'), ['study', 'assembly'],
              [{'study': STUDY, 'assembly': GCA}, {'study': STUDY, 'assembly': GCF}])
    steps = [{'study': STUDY, 'assembly': assembly, 'step': 'extract', 'state': 'ok', 'cause': '', 'detail': ''}
             for assembly in (GCA, GCF)]
    steps.append({'study': STUDY, 'assembly': '', 'step': 'validate', 'state': 'ok', 'cause': '', 'detail': ''})
    write_tsv(os.path.join(run, 'status', 'status_steps.tsv'), STATUS_COLUMNS, steps)
    write_tsv(os.path.join(run, 'status', 'status_studies.tsv'), ['study', 'state', 'cause', 'assemblies'],
              [{'study': STUDY, 'state': 'validated', 'cause': '', 'assemblies': f'{GCA},{GCF}'}])
    return run


def package_paths(run):
    with open(os.path.join(run, 'packages', STUDY, 'manifest.tsv')) as handle:
        return {row['path']: row for row in csv.DictReader(handle, delimiter='\t')}


def test_a_package_holds_the_study_archive_files_and_its_records(run_dir):
    rows = study_package.write_packages(run_dir)

    assert [(row['study'], row['step'], row['state']) for row in rows] == [(STUDY, 'package', 'ok')]
    manifest = package_paths(run_dir)
    assert {path: row['role'] for path, row in manifest.items()} == {
        'README.md': 'readme',
        f'{STUDY}.dgva.json': 'dgva_json',
        f'vcf/{STUDY}_{GCA}.regions.vcf': 'submitted_vcf',
        f'vcf/{STUDY}_{GCA}_D1.S1.calls.vcf': 'submitted_vcf',
        # The RefSeq-only assembly, which eva-sub-cli can't validate, is packaged too.
        f'vcf/{STUDY}_{GCF}.regions.vcf': 'submitted_vcf',
        f'vcf/{STUDY}_{GCF}_D1.S1.calls.vcf': 'submitted_vcf',
        f'remapped/{STUDY}_GCA_000001405.14.remapped.regions.vcf': 'remapped_vcf',
        f'remapped/{STUDY}.remappings.tsv': 'remappings_summary',
        'eva_sub_cli/metadata.json': 'eva_sub_cli_metadata',
        f'eva_sub_cli/{STUDY}_{GCA}.reference.fna': 'eva_sub_cli_reference',
        f'eva_sub_cli/{STUDY}_{GCA}.reference.fna.fai': 'eva_sub_cli_reference',
        f'eva_sub_cli/{GCA}_assembly_report.txt': 'eva_sub_cli_assembly_report',
        'eva_sub_cli/vcf_mapping_file.csv': 'eva_sub_cli_vcf_mapping',
        f'merged/{STUDY}_{GCA}.regions.vcf.gz': 'merged_vcf',
        f'merged/{STUDY}_{GCA}.regions.vcf.gz.csi': 'merged_vcf_index',
        f'merged/{STUDY}_{GCA}.calls.merged.vcf.gz': 'merged_vcf',
        f'merged/{STUDY}_{GCA}.calls.merged.vcf.gz.csi': 'merged_vcf_index',
        f'merged/{STUDY}_{GCF}.regions.vcf.gz': 'merged_vcf',
        f'merged/{STUDY}_{GCF}.regions.vcf.gz.csi': 'merged_vcf_index',
        f'merged/{STUDY}_{GCF}.calls.merged.vcf.gz': 'merged_vcf',
        f'merged/{STUDY}_{GCF}.calls.merged.vcf.gz.csi': 'merged_vcf_index',
        f'merged/{STUDY}_GCA_000001405.14.remapped.regions.vcf.gz': 'merged_vcf',
        f'merged/{STUDY}_GCA_000001405.14.remapped.regions.vcf.gz.csi': 'merged_vcf_index',
        'validation/report.txt': 'validation_report',
        'validation/report.html': 'validation_report',
        f'records/{STUDY}.samples.tsv': 'record',
        f'records/{STUDY}.experiment_descriptions.tsv': 'record',
        f'records/{STUDY}.metadata_losses.tsv': 'record',
        f'records/{STUDY}.dgva_json_sections.tsv': 'record',
        f'records/{STUDY}_{GCA}.side_list.tsv': 'record',
        f'records/{STUDY}_{GCF}.side_list.tsv': 'record',
        f'records/{STUDY}_{GCA}.stats.tsv': 'record',
        f'records/{STUDY}_{GCF}.stats.tsv': 'record',
        f'records/{STUDY}_{GCA}.variant_counts.tsv': 'record',
        f'records/{STUDY}_{GCF}.variant_counts.tsv': 'record',
        f'records/{STUDY}_GCA_000001405.14.remapped.variant_counts.tsv': 'record',
    }  # logs and the vcf_validator outputs stay in the run directory


def test_package_files_are_links_with_checksums(run_dir):
    study_package.write_packages(run_dir)

    package = os.path.join(run_dir, 'packages', STUDY)
    vcf = os.path.join(package, 'vcf', f'{STUDY}_{GCF}.regions.vcf')
    assert os.path.samefile(vcf, os.path.join(run_dir, 'extraction', STUDY, f'{STUDY}_{GCF}.regions.vcf'))
    for path, row in package_paths(run_dir).items():
        with open(os.path.join(package, path), 'rb') as handle:
            content = handle.read()
        assert row['md5'] == hashlib.md5(content).hexdigest()
        assert int(row['size']) == len(content)
    with open(os.path.join(package, 'md5sum.txt')) as handle:
        assert f'{package_paths(run_dir)["README.md"]["md5"]}  README.md\n' in handle.read()


def test_the_mapping_file_points_into_the_package(run_dir):
    study_package.write_packages(run_dir)

    with open(os.path.join(run_dir, 'packages', STUDY, 'eva_sub_cli', 'vcf_mapping_file.csv')) as handle:
        lines = handle.read().splitlines()
    assert lines == ['vcf,fasta,report',
                     f'../vcf/{STUDY}_{GCA}.regions.vcf,{STUDY}_{GCA}.reference.fna,{GCA}_assembly_report.txt',
                     f'../vcf/{STUDY}_{GCA}_D1.S1.calls.vcf,{STUDY}_{GCA}.reference.fna,{GCA}_assembly_report.txt']


def test_the_readme_gives_the_state_and_the_checks(run_dir):
    study_package.write_packages(run_dir)

    with open(os.path.join(run_dir, 'packages', STUDY, 'README.md')) as handle:
        readme = handle.read()
    assert '- Written by: dgva-extraction 1.0' in readme
    assert '- State in the run: validated' in readme
    assert f'| `{STUDY}.dgva.json` |' in readme
    assert 'Checks: complete.' in readme


def test_a_not_submittable_study_has_no_eva_sub_cli_part(run_dir):
    for name in os.listdir(os.path.join(run_dir, 'submission', STUDY)):
        if not name.endswith('.vcf'):
            os.remove(os.path.join(run_dir, 'submission', STUDY, name))
    write_tsv(os.path.join(run_dir, 'status', 'status_studies.tsv'), ['study', 'state', 'cause', 'assemblies'],
              [{'study': STUDY, 'state': 'not_submittable', 'cause': 'every assembly is RefSeq-only',
                'assemblies': ''}])

    rows = study_package.write_packages(run_dir)

    assert rows[0]['state'] == 'ok'
    paths = package_paths(run_dir)
    assert not [path for path in paths if path.startswith('eva_sub_cli/')]
    assert f'vcf/{STUDY}_{GCF}.regions.vcf' in paths


@pytest.mark.parametrize('damage, problem', [
    (lambda run: os.remove(os.path.join(run, 'dgva_json', f'{STUDY}.dgva.json')), f'no {STUDY}.dgva.json'),
    (lambda run: os.remove(os.path.join(run, 'extraction', STUDY, f'{STUDY}_{GCF}_D1.S1.calls.vcf')),
     f'{STUDY}_{GCF}_D1.S1.calls.vcf is counted but not in the package'),
    (lambda run: write_vcf(os.path.join(run, 'extraction', STUDY), f'{STUDY}_{GCF}_D1.S1.calls.vcf', 4),
     f'{STUDY}_{GCF}_D1.S1.calls.vcf: 1 records counted, 4 in the file'),
    (lambda run: write_vcf(os.path.join(run, 'extraction', STUDY), f'{STUDY}_{GCF}_D2.S1.calls.vcf', 1),
     f'{STUDY}_{GCF}_D2.S1.calls.vcf is in no variant counts file'),
    (lambda run: os.remove(os.path.join(run, 'extraction', STUDY, f'{STUDY}_{GCF}.variant_counts.tsv')),
     f'no variant counts for {GCF}'),
    (lambda run: os.remove(os.path.join(run, 'remappings', STUDY, f'{STUDY}_GCA_000001405.14.remapped.regions.vcf')),
     f'{STUDY}_GCA_000001405.14.remapped.regions.vcf is counted but not in the package'),
    (lambda run: write_vcf(os.path.join(run, 'submission', STUDY), f'{STUDY}_{GCA}.regions.vcf', 5),
     f'{STUDY}_{GCA}.regions.vcf differs from the copy eva-sub-cli validated'),
    (lambda run: os.remove(os.path.join(run, 'submission', STUDY, f'{STUDY}_{GCA}.reference.fna')),
     f'eva_sub_cli/{STUDY}_{GCA}.reference.fna of vcf_mapping_file.csv is not in the package'),
    (lambda run: write(os.path.join(run, 'submission', STUDY, 'vcf_mapping_file.csv')),
     'metadata.json, but no vcf_mapping_file.csv or an empty one'),
    (lambda run: os.remove(os.path.join(run, 'merged', STUDY, f'{STUDY}_{GCF}.calls.merged.vcf.gz')),
     f'no merged {STUDY}_{GCF}.calls.merged.vcf.gz'),
    (lambda run: write_merged(run, f'{STUDY}_{GCA}.regions.vcf.gz', 1),
     f'{STUDY}_{GCA}.regions.vcf.gz: 1 records, 2 in its VCFs'),
    (lambda run: os.remove(os.path.join(run, 'merged', STUDY, f'{STUDY}_{GCA}.regions.vcf.gz.csi')),
     f'{STUDY}_{GCA}.regions.vcf.gz has no index'),
    (lambda run: write_merged(run, f'{STUDY}_GCA_000001405.99.calls.merged.vcf.gz', 1),
     f'{STUDY}_GCA_000001405.99.calls.merged.vcf.gz holds no counted VCF'),
    (lambda run: os.remove(os.path.join(run, 'validation', STUDY, 'validation_output', 'report.txt')) or
     os.remove(os.path.join(run, 'validation', STUDY, 'validation_output', 'report.html')),
     'validated, but no validation report'),
])
def test_an_incomplete_package_fails_with_its_problems(run_dir, damage, problem):
    damage(run_dir)

    rows = study_package.write_packages(run_dir)

    assert rows[0]['state'] == 'failed' and rows[0]['cause'] == 'incomplete package'
    assert problem in rows[0]['detail'].split('; ')
    with open(os.path.join(run_dir, 'packages', STUDY, 'README.md')) as handle:
        assert f'- {problem}\n' in handle.read()


def test_a_study_not_fully_extracted_is_not_packaged(run_dir):
    write_tsv(os.path.join(run_dir, 'status', 'status_steps.tsv'), STATUS_COLUMNS,
              [{'study': STUDY, 'assembly': GCA, 'step': 'extract', 'state': 'ok', 'cause': '', 'detail': ''},
               {'study': STUDY, 'assembly': GCF, 'step': 'extract', 'state': 'failed', 'cause': 'time limit',
                'detail': ''}])

    assert study_package.write_packages(run_dir) == []
    assert study_package.write_packages(run_dir, [STUDY])[0]['detail'] == 'not every submitted assembly is extracted'
    assert not os.path.exists(os.path.join(run_dir, 'packages', STUDY))


def test_packaging_again_replaces_the_package(run_dir):
    study_package.write_packages(run_dir)
    os.remove(os.path.join(run_dir, 'validation', STUDY, 'validation_output', 'report.html'))

    study_package.write_packages(run_dir)

    assert 'validation/report.html' not in package_paths(run_dir)
    assert not os.path.exists(os.path.join(run_dir, 'packages', STUDY, 'validation', 'report.html'))


def test_the_package_step_goes_to_the_status_record(run_dir):
    os.remove(os.path.join(run_dir, 'dgva_json', f'{STUDY}.dgva.json'))
    pipeline_run.package_studies(run_dir)
    write(os.path.join(run_dir, 'dgva_json', f'{STUDY}.dgva.json'), '{}')

    pipeline_run.package_studies(run_dir)

    with open(os.path.join(run_dir, 'status', 'status_steps.tsv')) as handle:
        package_rows = [row for row in csv.DictReader(handle, delimiter='\t') if row['step'] == 'package']
    assert [(row['study'], row['state']) for row in package_rows] == [(STUDY, 'ok')]
    with open(os.path.join(run_dir, 'status', 'status_studies.tsv')) as handle:
        (state,) = csv.DictReader(handle, delimiter='\t')
    assert (state['state'], state['other_failures']) == ('validated', '')


def test_the_package_command(run_dir, capsys):
    assert main(['package', '--run-dir', run_dir]) == 0
    assert '1 studies packaged' in capsys.readouterr().out

    os.remove(os.path.join(run_dir, 'dgva_json', f'{STUDY}.dgva.json'))
    assert main(['package', '--run-dir', run_dir, '--study', STUDY]) == 1
    assert '0 studies packaged, 1 failed (nstd9)' in capsys.readouterr().out


def test_the_package_command_needs_a_finished_run(tmp_path):
    assert main(['package', '--run-dir', str(tmp_path)]) == 1


def test_the_pipeline_step_writes_its_status_rows_apart(run_dir, tmp_path):
    record = tmp_path / 'record'
    os.rename(os.path.join(run_dir, 'status'), record)
    os.remove(os.path.join(run_dir, 'dgva_json', f'{STUDY}.dgva.json'))
    output = tmp_path / 'package_status.tsv'

    assert main(['package', '--run-dir', run_dir, '--study', STUDY, '--status-dir', str(record),
                 '--status-output', str(output)]) == 0

    with open(output) as handle:
        (row,) = csv.DictReader(handle, delimiter='\t')
    assert (row['study'], row['step'], row['state'], row['cause']) == (STUDY, 'package', 'failed',
                                                                         'incomplete package')
    assert os.path.exists(os.path.join(run_dir, 'packages', STUDY, 'manifest.tsv'))
    assert not os.path.exists(os.path.join(run_dir, 'status'))
