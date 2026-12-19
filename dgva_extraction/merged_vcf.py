"""Merged VCFs (docs/pipeline.md, "Merged VCFs"): per study-assembly, the calls of every experiment description and
sample in one bgzipped, indexed VCF, for users and the archive. Never submitted: eva-sub-cli validates the
per-description, per-sample VCFs.

For each study-assembly of an extract (or remappings) output directory:
- `<study>_<assembly>[.remapped].calls.merged.vcf.gz`: every calls VCF of the study-assembly. A sample's files (one
  per experiment description) are joined (`bcftools concat --allow-overlaps`), then the samples merged
  (`bcftools merge -m id`). A call is in one sample's file, so each call stays one record, with its own sample's
  values and every other sample empty. `-m id` merges only records with the same ID: different calls at the same
  position and alleles stay apart, each with its own INFO. A study without samples: its description files are joined.
- `<study>_<assembly>[.remapped].regions.vcf.gz`: the regions VCF, compressed; it has no sample column.
Each with a CSI index (`bcftools index`, which also checks the records are sorted).

Submitted and remapped placements are merged apart (their headers differ: ##DGVa_placements=remapped). Within one
study-assembly and category, every VCF has the same plain header lines; the structured ones (##SAMPLE,
##DGVa_experiment_description, ##contig, ##INFO...) are kept by ID. `--no-version` keeps bcftools' own command lines
(work paths) out of the header.

Checks after the merge: as many records as the inputs, every input ID once, every input sample a column.
"""
import csv
import glob
import gzip
import logging
import os
import re
import resource
import shutil
import subprocess
import tempfile
from collections import OrderedDict
from dataclasses import dataclass, field
from typing import Dict, List, Optional

from dgva_extraction.pipeline_plan import STATUS_COLUMNS

logger = logging.getLogger(__name__)

REMAPPED_PART = '.remapped'
MERGED_CALLS_SUFFIX = '.calls.merged.vcf.gz'
REGIONS_SUFFIX = '.regions.vcf.gz'
INDEX_SUFFIX = '.csi'
NO_SAMPLE = ''
# Files bcftools merge may hold open at once: the rest of the open-file limit is left to the process.
OPEN_FILES_MARGIN = 64
MERGE_STEP = 'merge'
# <study>_<assembly>[_<description>][.<sample>][.remapped].calls.vcf (study_extraction)
CALLS_VCF = re.compile(r'^(?P<study>[a-z]+std\d+)_(?P<assembly>GC[AF]_\d+\.\d+)(?:_[^.]+)?(?:\.(?!remapped\.calls)[^.]+)?'
                       r'(?P<remapped>\.remapped)?\.calls\.vcf$')
REGIONS_VCF = re.compile(r'^(?P<study>[a-z]+std\d+)_(?P<assembly>GC[AF]_\d+\.\d+)(?P<remapped>\.remapped)?'
                         r'\.regions\.vcf$')


class MergeError(Exception):
    pass


@dataclass
class StudyAssemblyVcfs:
    study: str
    assembly: str
    remapped: bool
    calls: List[str] = field(default_factory=list)
    regions: Optional[str] = None

    @property
    def prefix(self):
        return f'{self.study}_{self.assembly}{REMAPPED_PART if self.remapped else ""}'

    @property
    def merged_calls_name(self):
        return self.prefix + MERGED_CALLS_SUFFIX

    @property
    def regions_name(self):
        return self.prefix + REGIONS_SUFFIX


def find_vcfs(input_dir, study) -> List[StudyAssemblyVcfs]:
    """The study's VCFs in an extract or remappings output directory, per assembly and category."""
    found: Dict[tuple, StudyAssemblyVcfs] = OrderedDict()
    for path in sorted(glob.glob(os.path.join(input_dir, f'{study}_*.vcf'))):
        name = os.path.basename(path)
        match = CALLS_VCF.match(name) or REGIONS_VCF.match(name)
        if not match or match['study'] != study:
            continue
        key = (match['assembly'], bool(match['remapped']))
        vcfs = found.setdefault(key, StudyAssemblyVcfs(study, match['assembly'], bool(match['remapped'])))
        if name.endswith('.calls.vcf'):
            vcfs.calls.append(path)
        else:
            vcfs.regions = path
    return list(found.values())


def vcf_samples(path) -> List[str]:
    opener = gzip.open if path.endswith('.gz') else open
    with opener(path, 'rt') as handle:
        for line in handle:
            if line.startswith('#CHROM'):
                return line.rstrip('\n').split('\t')[9:]
            if not line.startswith('#'):
                break
    raise MergeError(f'{path}: no #CHROM line')


def data_records(path):
    """The records of a VCF (compressed or not) and their IDs."""
    opener = gzip.open if path.endswith('.gz') else open
    ids = []
    with opener(path, 'rt') as handle:
        for line in handle:
            if not line.startswith('#'):
                ids.append(line.split('\t', 3)[2])
    return ids


class Bcftools:
    def __init__(self, bcftools='bcftools', bgzip='bgzip'):
        self.bcftools = bcftools
        self.bgzip = bgzip

    def run(self, *arguments):
        command = [self.bcftools, *arguments]
        result = subprocess.run(command, capture_output=True, text=True)
        if result.returncode != 0:
            raise MergeError(f'{" ".join(command[:3])}... failed (exit {result.returncode}): '
                             f'{result.stderr.strip()[-500:]}')

    def compress(self, source, target):
        with open(target, 'wb') as handle:
            result = subprocess.run([self.bgzip, '-c', source], stdout=handle, stderr=subprocess.PIPE)
        if result.returncode != 0:
            raise MergeError(f'bgzip {source} failed: {result.stderr.decode().strip()[-500:]}')

    def index(self, path):
        """CSI index; bcftools refuses an unsorted file."""
        self.run('index', '--csi', '--force', path)

    def compressed_and_indexed(self, source, target):
        self.compress(source, target)
        self.index(target)
        return target

    def concat(self, inputs, target):
        list_path = target + '.list'
        with open(list_path, 'w') as handle:
            handle.write(''.join(f'{path}\n' for path in inputs))
        self.run('concat', '--no-version', '--allow-overlaps', '--file-list', list_path, '-Oz', '-o', target)
        os.remove(list_path)
        self.index(target)
        return target

    def merge(self, inputs, target):
        list_path = target + '.list'
        with open(list_path, 'w') as handle:
            handle.write(''.join(f'{path}\n' for path in inputs))
        self.run('merge', '--no-version', '--merge', 'id', '--file-list', list_path, '-Oz', '-o', target)
        os.remove(list_path)
        self.index(target)
        return target


def merge_group_size():
    soft, _hard = resource.getrlimit(resource.RLIMIT_NOFILE)
    return max(2, soft - OPEN_FILES_MARGIN) if soft != resource.RLIM_INFINITY else 4096


def merge_calls(vcfs: StudyAssemblyVcfs, output_dir, bcftools: Bcftools, work_dir, group_size=None):
    """The merged calls VCF of one study-assembly and category; returns its path."""
    target = os.path.join(output_dir, vcfs.merged_calls_name)
    compressed_dir = os.path.join(work_dir, 'compressed')
    os.makedirs(compressed_dir, exist_ok=True)
    by_sample: Dict[str, List[str]] = OrderedDict()
    for path in vcfs.calls:
        samples = vcf_samples(path)
        if len(samples) > 1:
            raise MergeError(f'{path}: {len(samples)} sample columns; a calls VCF has one sample at most')
        compressed = bcftools.compressed_and_indexed(
            path, os.path.join(compressed_dir, os.path.basename(path) + '.gz'))
        by_sample.setdefault(samples[0] if samples else NO_SAMPLE, []).append(compressed)
    if NO_SAMPLE in by_sample and len(by_sample) > 1:
        raise MergeError(f'{vcfs.prefix}: calls VCFs with and without a sample column')
    per_sample = []
    for index, paths in enumerate(by_sample.values()):
        if len(paths) == 1:
            per_sample.append(paths[0])
        else:
            per_sample.append(bcftools.concat(paths, os.path.join(work_dir, f'sample_{index}.vcf.gz')))
    if len(per_sample) == 1:
        shutil.copyfile(per_sample[0], target)
        bcftools.index(target)
        return target
    # Merged in groups when there are more samples than files bcftools may open; the groups' samples don't overlap.
    group_size = group_size or merge_group_size()
    level = 0
    while len(per_sample) > group_size:
        groups = [per_sample[start:start + group_size] for start in range(0, len(per_sample), group_size)]
        per_sample = [group[0] if len(group) == 1 else
                      bcftools.merge(group, os.path.join(work_dir, f'group_{level}_{number}.vcf.gz'))
                      for number, group in enumerate(groups)]
        level += 1
    return bcftools.merge(per_sample, target)


def check_merged(vcfs: StudyAssemblyVcfs, merged_path) -> List[str]:
    """What the merged file lost or gained against its inputs."""
    input_ids, input_samples = [], set()
    for path in vcfs.calls:
        input_ids.extend(data_records(path))
        input_samples.update(vcf_samples(path))
    merged_ids = data_records(merged_path)
    problems = []
    if len(merged_ids) != len(input_ids):
        problems.append(f'{os.path.basename(merged_path)}: {len(merged_ids)} records, {len(input_ids)} in the inputs')
    if sorted(merged_ids) != sorted(input_ids):
        joined = sum(1 for identifier in merged_ids if ';' in identifier)
        problems.append(f'{os.path.basename(merged_path)}: IDs differ from the inputs\' ({joined} joined)')
    if set(vcf_samples(merged_path)) != input_samples:
        problems.append(f'{os.path.basename(merged_path)}: samples differ from the inputs\'')
    return problems


def merge_study(input_dir, study, output_dir, bcftools: Bcftools, group_size=None, assembly=None) -> List[Dict[str, str]]:
    """Merge every study-assembly of the study found in input_dir (or only the given assembly's); returns one status
    row per study-assembly and category (step `merge`, or `merge_remapped`)."""
    os.makedirs(output_dir, exist_ok=True)
    rows = []
    for vcfs in find_vcfs(input_dir, study):
        if assembly and vcfs.assembly != assembly:
            continue
        step = MERGE_STEP + ('_remapped' if vcfs.remapped else '')
        problems = []
        written = []
        try:
            with tempfile.TemporaryDirectory(dir=output_dir, prefix=f'.{vcfs.prefix}.') as work_dir:
                if vcfs.regions:
                    written.append(bcftools.compressed_and_indexed(
                        vcfs.regions, os.path.join(output_dir, vcfs.regions_name)))
                if vcfs.calls:
                    merged = merge_calls(vcfs, output_dir, bcftools, work_dir, group_size)
                    written.append(merged)
                    problems = check_merged(vcfs, merged)
        except MergeError as error:
            problems = [str(error)]
        if problems:
            for path in written:
                for name in (path, path + INDEX_SUFFIX):
                    if os.path.exists(name):
                        os.remove(name)
            logger.error('%s %s: %s', study, vcfs.assembly, '; '.join(problems))
        rows.append({'study': study, 'assembly': vcfs.assembly, 'step': step,
                     'state': 'failed' if problems else 'ok', 'cause': 'merge failed' if problems else '',
                     'detail': '; '.join(problems)[:300]})
    return rows


def write_status(path, rows):
    with open(path, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, STATUS_COLUMNS, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
