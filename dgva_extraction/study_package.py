"""One package per study: everything EVA stores for a DGVa study, in one directory (docs/pipeline.md, "Packages").

A pipeline run publishes its outputs by type (extraction/, remappings/, dgva_json/, submission/, validation/). A
study's package gathers its files from there into <run>/packages/<study>/:

    vcf/            the submitted VCFs of every assembly, RefSeq-only ones included
    remapped/       the remappings VCFs and <study>.remappings.tsv
    <study>.dgva.json
    eva_sub_cli/    metadata.json, the cut-down FASTAs and assembly reports, and vcf_mapping_file.csv with paths
                    relative to eva_sub_cli/ (submittable studies only)
    validation/     eva-sub-cli's report.txt and report.html (validated studies only)
    merged/         per study-assembly, the merged calls VCF and the compressed regions VCF, submitted and remapped
                    apart, with their CSI indexes (merged_vcf)
    records/        the run's records of the study: samples, experiment descriptions, side lists, statistics,
                    variant counts, metadata losses, DGVa JSON section counts
    manifest.tsv    one row per file: path, role, size, md5
    md5sum.txt      the same checksums, in md5sum's format
    README.md       the study, its state in the run, what each directory holds, and the checks

The files are hard links to the published ones (a copy when the file system refuses a link). Logs and the
vcf_validator outputs of the remappings stay in the run directory.

A study is packaged once every submitted study-assembly the plan lists is extracted; a failed later step (metadata,
validation, DGVa JSON, remappings) still gives a package, with the state in its README. The package step fails when a
check fails (`check_package`): it is recorded in the status record as the `package` step, outside the submission path.
The pipeline's PACKAGE step packages one study at a time, after the status record (`dgva-extraction package`).
"""
import csv
import glob
import hashlib
import json
import os
import shutil
from dataclasses import dataclass
from datetime import date
from typing import Dict, Iterable, List, Optional

from dgva_extraction import merged_vcf, variant_counts
from dgva_extraction.pipeline_plan import STATUS_COLUMNS

EXTRACTION_DIR = 'extraction'
REMAPPINGS_DIR = 'remappings'
DGVA_JSON_DIR = 'dgva_json'
SUBMISSION_DIR = 'submission'
VALIDATION_DIR = 'validation'
STATUS_DIR = 'status'
# PLAN_RUN publishes its 'plan' directory into <run>/plan/.
PLAN_DIR = os.path.join('plan', 'plan')
PACKAGES_DIR = 'packages'
MERGED_DIR = 'merged'
PACKAGE_STEP = 'package'
MANIFEST_FILE = 'manifest.tsv'
MD5_FILE = 'md5sum.txt'
README_FILE = 'README.md'
MAPPING_FILE = 'vcf_mapping_file.csv'
MANIFEST_COLUMNS = ('path', 'role', 'size', 'md5')
REMAPPED_PART = '.remapped.'
# The remappings summary lists a study-assembly's VCFs in one field: thousands of names for the largest studies.
csv.field_size_limit(1 << 30)
RECORD_PATTERNS = {
    EXTRACTION_DIR: ('{study}.samples.tsv', '{study}.experiment_descriptions.tsv', '{study}_*.side_list.tsv',
                     '{study}_*.stats.tsv', '{study}_*' + variant_counts.FILE_SUFFIX),
    REMAPPINGS_DIR: ('{study}_*.side_list.tsv', '{study}_*.stats.tsv', '{study}_*' + variant_counts.FILE_SUFFIX,
                     '{study}.remappings_validation.tsv'),
    SUBMISSION_DIR: ('{study}.metadata_losses.tsv',),
}
DIRECTORY_DESCRIPTIONS = (
    ('vcf/', 'the submitted VCFs, one regions VCF and the calls VCFs per assembly'),
    ('remapped/', 'the placements DGVa or NCBI computed by remapping, never submitted, and <study>.remappings.tsv'),
    ('<study>.dgva.json', 'every DGVa metadata value of the study (docs/dgva-json.md)'),
    ('eva_sub_cli/', 'the eva-sub-cli metadata JSON, cut-down FASTAs, assembly reports and VCF mapping file'),
    ('validation/', 'the eva-sub-cli validation report'),
    ('merged/', 'per assembly, every sample and experiment description\'s calls in one VCF (bgzipped, indexed), and '
                'the regions VCF compressed; submitted and remapped placements apart; never submitted'),
    ('records/', 'the run\'s records: samples, experiment descriptions, side lists, statistics, variant counts, '
                 'metadata losses'),
)


@dataclass(frozen=True)
class PackageFile:
    source: str
    path: str  # relative to the package
    role: str


@dataclass
class StudyRun:
    """What the run says of one study: its state, its submitted assemblies, and whether each was extracted."""
    study: str
    state: str
    cause: str
    assemblies: List[str]
    extracted: List[str]

    @property
    def packageable(self):
        return bool(self.assemblies) and set(self.assemblies) <= set(self.extracted)


def _read_tsv(path) -> List[Dict[str, str]]:
    if not os.path.exists(path):
        return []
    with open(path, newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def read_study_runs(run_dir, status_dir=None) -> Dict[str, StudyRun]:
    """Each study of the run's status record (status_dir, by default <run>/status), with the submitted assemblies of
    its plan (or of its extract rows when the plan isn't there) and those extracted."""
    status_dir = status_dir or os.path.join(run_dir, STATUS_DIR)
    states = {row['study']: row for row in _read_tsv(os.path.join(status_dir, 'status_studies.tsv'))}
    steps = _read_tsv(os.path.join(status_dir, 'status_steps.tsv'))
    planned: Dict[str, List[str]] = {}
    for row in _read_tsv(os.path.join(run_dir, PLAN_DIR, 'submitted.tsv')):
        planned.setdefault(row['study'], []).append(row['assembly'])
    runs = {}
    for study, row in states.items():
        extract_rows = [step for step in steps if step['study'] == study and step['step'] == 'extract']
        assemblies = planned.get(study) or sorted({step['assembly'] for step in extract_rows})
        extracted = sorted({step['assembly'] for step in extract_rows if step['state'] == 'ok'})
        runs[study] = StudyRun(study, row['state'], row['cause'], sorted(assemblies), extracted)
    return runs


def _files(directory, *patterns, study):
    return sorted({path for pattern in patterns
                   for path in glob.glob(os.path.join(directory, pattern.format(study=study)))})


def package_files(run_dir, study) -> List[PackageFile]:
    """The files of a study's package, from the run's published directories."""
    extraction = os.path.join(run_dir, EXTRACTION_DIR, study)
    remappings = os.path.join(run_dir, REMAPPINGS_DIR, study)
    submission = os.path.join(run_dir, SUBMISSION_DIR, study)
    report_dir = os.path.join(run_dir, VALIDATION_DIR, study, 'validation_output')
    files = [PackageFile(path, f'vcf/{os.path.basename(path)}', 'submitted_vcf')
             for path in _files(extraction, f'{study}_*.vcf', study=study) if REMAPPED_PART not in path]
    files += [PackageFile(path, f'remapped/{os.path.basename(path)}', 'remapped_vcf')
              for path in _files(remappings, f'{study}_*{REMAPPED_PART}*vcf', study=study)]
    files += [PackageFile(path, f'remapped/{os.path.basename(path)}', 'remappings_summary')
              for path in _files(remappings, '{study}.remappings.tsv', study=study)]
    files += [PackageFile(path, os.path.basename(path), 'dgva_json')
              for path in _files(os.path.join(run_dir, DGVA_JSON_DIR), '{study}.dgva.json', study=study)]
    if os.path.exists(os.path.join(submission, 'metadata.json')):
        files.append(PackageFile(os.path.join(submission, 'metadata.json'), 'eva_sub_cli/metadata.json',
                                 'eva_sub_cli_metadata'))
        files += [PackageFile(path, f'eva_sub_cli/{os.path.basename(path)}', 'eva_sub_cli_reference')
                  for path in _files(submission, '*.fna', '*.fna.fai', '*.fa', '*.fa.fai', study=study)]
        files += [PackageFile(path, f'eva_sub_cli/{os.path.basename(path)}', 'eva_sub_cli_assembly_report')
                  for path in _files(submission, '*_assembly_report.txt', study=study)]
    merged = os.path.join(run_dir, MERGED_DIR, study)
    files += [PackageFile(path, f'merged/{os.path.basename(path)}', 'merged_vcf')
              for path in _files(merged, '{study}_*.vcf.gz', study=study)]
    files += [PackageFile(path, f'merged/{os.path.basename(path)}', 'merged_vcf_index')
              for path in _files(merged, '{study}_*.vcf.gz' + merged_vcf.INDEX_SUFFIX, study=study)]
    files += [PackageFile(path, f'validation/{os.path.basename(path)}', 'validation_report')
              for path in _files(report_dir, 'report.txt', 'report.html', study=study)]
    for directory_name, patterns in RECORD_PATTERNS.items():
        directory = os.path.join(run_dir, directory_name, study)
        files += [PackageFile(path, f'records/{os.path.basename(path)}', 'record')
                  for path in _files(directory, *patterns, study=study)]
    files += [PackageFile(path, f'records/{os.path.basename(path)}', 'record')
              for path in _files(os.path.join(run_dir, DGVA_JSON_DIR), '{study}.dgva_json_sections.tsv', study=study)]
    return files


def relative_mapping(submission_dir) -> Optional[str]:
    """The eva-sub-cli VCF mapping file with paths relative to the package's eva_sub_cli/ directory: the VCFs in
    ../vcf/, the FASTAs and reports beside it. None when the study has no metadata JSON or no mapping."""
    path = os.path.join(submission_dir, MAPPING_FILE)
    if not os.path.exists(os.path.join(submission_dir, 'metadata.json')) or not os.path.exists(path):
        return None
    with open(path, newline='') as handle:
        rows = [row for row in csv.reader(handle) if row]
    if not rows:
        return None
    lines = [','.join(rows[0])]
    for vcf, fasta, report in rows[1:]:
        lines.append(','.join((f'../vcf/{os.path.basename(vcf)}', os.path.basename(fasta), os.path.basename(report))))
    return '\n'.join(lines) + '\n'


def md5_of(path):
    digest = hashlib.md5()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


def data_lines(path):
    with open(path, 'rb') as handle:
        return sum(1 for line in handle if not line.startswith(b'#'))


def merged_name(vcf_name):
    """The merged file (merged_vcf) holding a VCF's records."""
    match = merged_vcf.CALLS_VCF.match(vcf_name) or merged_vcf.REGIONS_VCF.match(vcf_name)
    if not match:
        return None
    vcfs = merged_vcf.StudyAssemblyVcfs(match['study'], match['assembly'], bool(match['remapped']))
    return vcfs.merged_calls_name if vcf_name.endswith('.calls.vcf') else vcfs.regions_name


def check_merged_files(counted: Dict[str, int], roles: Dict[str, List[PackageFile]], package_dir) -> List[str]:
    """Every counted VCF's records are in its merged file, which has as many records as its VCFs, and an index."""
    expected: Dict[str, int] = {}
    for name, records in counted.items():
        target = merged_name(name)
        if target:
            expected[target] = expected.get(target, 0) + records
    present = {os.path.basename(item.path): item for item in roles.get('merged_vcf', [])}
    indexes = {os.path.basename(item.path) for item in roles.get('merged_vcf_index', [])}
    problems = []
    for name, records in sorted(expected.items()):
        if name not in present:
            problems.append(f'no merged {name}')
            continue
        lines = len(merged_vcf.data_records(os.path.join(package_dir, present[name].path)))
        if lines != records:
            problems.append(f'{name}: {lines} records, {records} in its VCFs')
        if name + merged_vcf.INDEX_SUFFIX not in indexes:
            problems.append(f'{name} has no index')
    for name in sorted(set(present) - set(expected)):
        problems.append(f'{name} holds no counted VCF')
    return problems


def check_package(run_dir, study_run: StudyRun, files: List[PackageFile], package_dir) -> List[str]:
    """What is missing or wrong in a written package; empty when it is complete."""
    study = study_run.study
    problems = []
    roles: Dict[str, List[PackageFile]] = {}
    for item in files:
        roles.setdefault(item.role, []).append(item)
    vcf_names = {os.path.basename(item.path): item for item in roles.get('submitted_vcf', []) +
                 roles.get('remapped_vcf', [])}
    # Every submitted study-assembly has its counts file; every VCF counted is in the package with as many records.
    counts_files = [item.source for item in roles.get('record', []) if item.path.endswith(variant_counts.FILE_SUFFIX)]
    for assembly in study_run.assemblies:
        if not any(os.path.basename(path) == f'{study}_{assembly}{variant_counts.FILE_SUFFIX}' for path in counts_files):
            problems.append(f'no variant counts for {assembly}')
    counted: Dict[str, int] = {}
    for path in counts_files:
        for row in variant_counts.read_counts(path):
            if row['vcf'] != variant_counts.ALL_VCFS:
                counted[row['vcf']] = counted.get(row['vcf'], 0) + row['records']
    for name, records in sorted(counted.items()):
        if name not in vcf_names:
            problems.append(f'{name} is counted but not in the package')
        else:
            lines = data_lines(os.path.join(package_dir, vcf_names[name].path))
            if lines != records:
                problems.append(f'{name}: {records} records counted, {lines} in the file')
    for name in sorted(set(vcf_names) - set(counted)):
        problems.append(f'{name} is in no variant counts file')
    problems += check_merged_files(counted, roles, package_dir)
    if 'dgva_json' not in roles:
        problems.append(f'no {study}.dgva.json')
    # The remappings summary lists the VCFs written per assembly.
    for item in roles.get('remappings_summary', []):
        for row in _read_tsv(item.source):
            for name in filter(None, (row.get('vcfs') or '').split(',')):
                if name not in vcf_names:
                    problems.append(f'remapped VCF {name} of {item.path} is not in the package')
    # eva-sub-cli: every file of the metadata JSON is in vcf/, identical to the one validated.
    for item in roles.get('eva_sub_cli_metadata', []):
        with open(item.source) as handle:
            names = [entry['fileName'] for entry in json.load(handle).get('files', [])]
        submission_dir = os.path.dirname(item.source)
        for name in names:
            if name not in vcf_names:
                problems.append(f'{name} of metadata.json is not in vcf/')
            elif os.path.exists(os.path.join(submission_dir, name)) and \
                    md5_of(os.path.join(submission_dir, name)) != md5_of(os.path.join(package_dir, 'vcf', name)):
                problems.append(f'{name} differs from the copy eva-sub-cli validated')
    if study_run.state in ('validated', 'submitted') and 'validation_report' not in roles:
        problems.append('validated, but no validation report')
    return problems


def check_mapping(package_dir) -> List[str]:
    """Every file the package's eva-sub-cli mapping names is in the package."""
    directory = os.path.join(package_dir, 'eva_sub_cli')
    with open(os.path.join(directory, MAPPING_FILE), newline='') as handle:
        rows = list(csv.reader(handle))[1:]
    missing = sorted({os.path.normpath(os.path.join('eva_sub_cli', name)) for row in rows for name in row
                      if not os.path.exists(os.path.join(directory, name))})
    return [f'{name} of {MAPPING_FILE} is not in the package' for name in missing]


def _link(source, target):
    os.makedirs(os.path.dirname(target), exist_ok=True)
    try:
        os.link(source, target)
    except OSError:
        shutil.copy2(source, target)


def vcf_source_line(files: List[PackageFile]):
    for item in files:
        if item.role == 'submitted_vcf':
            with open(item.source) as handle:
                for line in handle:
                    if line.startswith('##source='):
                        return line.rstrip('\n').split('=', 1)[1]
                    if not line.startswith('##'):
                        break
    return 'unknown'


def readme(study_run: StudyRun, run_dir, files: List[PackageFile], problems: List[str]):
    present = {item.path.split('/', 1)[0] + '/' if '/' in item.path else item.path for item in files}
    lines = [f'# DGVa study {study_run.study}', '',
             f'- Written by: {vcf_source_line(files)}',
             f'- Run: {os.path.abspath(run_dir)}',
             f'- Packaged: {date.today().isoformat()}',
             f'- State in the run: {study_run.state}' + (f' ({study_run.cause})' if study_run.cause else ''),
             f'- Submitted assemblies: {", ".join(study_run.assemblies)}', '',
             '| Path | Content |', '|---|---|']
    for name, description in DIRECTORY_DESCRIPTIONS:
        shown = name.replace('<study>', study_run.study)
        if shown in present:
            lines.append(f'| `{shown}` | {description.replace("<study>", study_run.study)} |')
    lines += ['', f'`{MANIFEST_FILE}` lists every file with its role, size and md5; `{MD5_FILE}` has the same '
                  f'checksums for `md5sum -c`.', '']
    lines.append('Checks: complete.' if not problems else 'Checks: incomplete.')
    lines += [f'- {problem}' for problem in problems]
    return '\n'.join(lines) + '\n'


def write_package(run_dir, study_run: StudyRun, packages_dir) -> List[str]:
    """Write one study's package (replacing an earlier one); returns the problems found by the checks."""
    study = study_run.study
    package_dir = os.path.join(packages_dir, study)
    if os.path.exists(package_dir):
        shutil.rmtree(package_dir)
    files = package_files(run_dir, study)
    for item in files:
        _link(item.source, os.path.join(package_dir, item.path))
    mapping = relative_mapping(os.path.join(run_dir, SUBMISSION_DIR, study))
    written = list(files)
    if mapping is not None:
        with open(os.path.join(package_dir, 'eva_sub_cli', MAPPING_FILE), 'w') as handle:
            handle.write(mapping)
        written.append(PackageFile('', f'eva_sub_cli/{MAPPING_FILE}', 'eva_sub_cli_vcf_mapping'))
    problems = check_package(run_dir, study_run, files, package_dir)
    if mapping is not None:
        problems += check_mapping(package_dir)
    elif any(item.role == 'eva_sub_cli_metadata' for item in files):
        problems.append(f'metadata.json, but no {MAPPING_FILE} or an empty one')
    with open(os.path.join(package_dir, README_FILE), 'w') as handle:
        handle.write(readme(study_run, run_dir, files, problems))
    written.append(PackageFile('', README_FILE, 'readme'))
    rows = []
    for item in sorted(written, key=lambda item: item.path):
        path = os.path.join(package_dir, item.path)
        rows.append({'path': item.path, 'role': item.role, 'size': os.path.getsize(path), 'md5': md5_of(path)})
    with open(os.path.join(package_dir, MANIFEST_FILE), 'w', newline='') as handle:
        writer = csv.DictWriter(handle, MANIFEST_COLUMNS, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    with open(os.path.join(package_dir, MD5_FILE), 'w') as handle:
        handle.writelines(f'{row["md5"]}  {row["path"]}\n' for row in rows)
    return problems


def write_packages(run_dir, studies: Optional[Iterable[str]] = None, status_dir=None) -> List[Dict[str, str]]:
    """Package every study of the run whose submitted assemblies are all extracted, or the given studies; returns
    the package step's status rows (STATUS_COLUMNS). status_dir: the run's status record, by default <run>/status."""
    runs = read_study_runs(run_dir, status_dir)
    chosen = sorted(runs) if studies is None else sorted(studies)
    packages_dir = os.path.join(run_dir, PACKAGES_DIR)
    os.makedirs(packages_dir, exist_ok=True)
    rows = []
    for study in chosen:
        study_run = runs.get(study)
        if study_run is None or not study_run.packageable:
            # A study whose extraction failed has its failure in the record already; one asked for is reported.
            if studies is not None:
                reason = 'not in the status record' if study_run is None else 'not every submitted assembly is extracted'
                rows.append(_status_row(study, 'failed', 'not packaged', reason))
            continue
        problems = write_package(run_dir, study_run, packages_dir)
        rows.append(_status_row(study, 'failed' if problems else 'ok', 'incomplete package' if problems else '',
                                '; '.join(problems)))
    return rows


def write_status_rows(path, rows):
    with open(path, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, STATUS_COLUMNS, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def _status_row(study, state, cause, detail):
    return {'study': study, 'assembly': '', 'step': PACKAGE_STEP, 'state': state, 'cause': cause,
            'detail': detail[:300]}
