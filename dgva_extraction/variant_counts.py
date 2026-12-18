"""Variant counts: how many records and variants each VCF holds, by kind and type, submitted or remapped.

A record is a VCF data line; a variant is a DGVa accession. They differ in two ways:
- a variant with several placements is written as several records that share its accession in INFO EVENT
  (<accession>, <accession>_2...), and counts once;
- a call with several samples is written in each sample's VCF, and counts once in each.

`extract` writes <study>_<assembly>.variant_counts.tsv and `remappings` <study>_<assembly>.remapped.variant_counts.tsv:
one row per VCF, kind and type, then the same counts over all the study-assembly's VCFs (vcf 'all'), where a call in
several sample VCFs counts once. Only the VCFs written are counted: a study that fails has rows for none.

`variant-counts` combines the files of a run's output directory into one TSV: per study-assembly (the 'all' rows), per
study (summed over its assemblies), and the run's totals per category, kind and type. A variant placed on two
assemblies counts once on each: the sums over assemblies count placements per assembly, not distinct accessions.
"""
import glob
import os
from collections import Counter, defaultdict
from typing import Dict, Iterable, List, Set, Tuple

from dgva_extraction.report_helpers import write_rows

SUBMITTED = 'submitted'
REMAPPED = 'remapped'
CATEGORY_ORDER = {SUBMITTED: 0, REMAPPED: 1}
ALL_VCFS = 'all'
ALL_TYPES = 'all'
FILE_SUFFIX = '.variant_counts.tsv'
COLUMNS = ('study', 'assembly', 'category', 'vcf', 'kind', 'type', 'records', 'variants')
RUN_COLUMNS = ('level', 'study', 'assembly', 'category', 'kind', 'type', 'records', 'variants')
RUN_FILE = 'variant_counts.tsv'


class VariantCounter:
    """Records and distinct variants by (kind, type). A record without EVENT is a variant written as one record; the
    records of a variant written as several are counted once, by the accession in their EVENT."""

    def __init__(self):
        self.records: Counter = Counter()
        self.single_record_variants: Counter = Counter()
        self.multi_record_variants: Dict[Tuple[str, str], Set[str]] = defaultdict(set)

    def add(self, record):
        key = (record.kind.value, record.so_term)
        self.records[key] += 1
        event = record.info.get('EVENT')
        if event:
            self.multi_record_variants[key].add(event[0])
        else:
            self.single_record_variants[key] += 1

    def rows(self) -> List[Tuple[str, str, int, int]]:
        """(kind, type, records, variants), sorted by kind and type."""
        return [(kind, so_type, records,
                 self.single_record_variants[(kind, so_type)] + len(self.multi_record_variants.get((kind, so_type), ())))
                for (kind, so_type), records in sorted(self.records.items())]


def count_rows(study, assembly, category, per_vcf: Iterable[Tuple[str, VariantCounter]], all_vcfs: VariantCounter):
    """The rows of a study-assembly's counts file: per VCF (by file name), then over all its VCFs."""
    rows = []
    for vcf, counter in sorted(per_vcf):
        rows.extend(_row(study, assembly, category, vcf, row) for row in counter.rows())
    rows.extend(_row(study, assembly, category, ALL_VCFS, row) for row in all_vcfs.rows())
    return rows


def _row(study, assembly, category, vcf, row):
    kind, so_type, records, variants = row
    return {'study': study, 'assembly': assembly, 'category': category, 'vcf': vcf, 'kind': kind, 'type': so_type,
            'records': records, 'variants': variants}


def write_counts(path, rows):
    write_rows(path, COLUMNS, rows)


def read_counts(path) -> List[dict]:
    with open(path) as handle:
        columns = handle.readline().rstrip('\n').split('\t')
        if tuple(columns) != COLUMNS:
            raise ValueError(f'{path}: not a variant counts file (columns {columns})')
        rows = [dict(zip(columns, line.rstrip('\n').split('\t'))) for line in handle if line.strip()]
    for row in rows:
        row['records'], row['variants'] = int(row['records']), int(row['variants'])
    return rows


def find_count_files(directories) -> List[str]:
    """The counts files under each directory, recursively. A run's published directories (extraction/ and
    remappings/), not the run's directory as a whole: Nextflow's work directory holds copies of the same files."""
    return sorted(path for directory in directories
                  for path in glob.glob(os.path.join(directory, '**', '*' + FILE_SUFFIX), recursive=True))


def combine(paths: Iterable[str]) -> List[dict]:
    """The run's rows (RUN_COLUMNS): the run, each study (summed over its assemblies), each study-assembly; per
    category, kind and type, and per category and kind over all types (type 'all'). Built from the files' 'all' rows,
    so a call in several sample VCFs counts once."""
    totals = {level: Counter() for level in ('study_assembly', 'study', 'run')}
    seen = set()
    for path in paths:
        for row in read_counts(path):
            if row['vcf'] != ALL_VCFS:
                continue
            key = (row['study'], row['assembly'], row['category'], row['kind'], row['type'])
            if key in seen:
                raise ValueError(f'{path}: {" ".join(key)} is counted in two files (a copy of a counts file under '
                                 f'the directories given?)')
            seen.add(key)
            study, assembly, category, kind, so_type = key
            for level, level_key in (('study_assembly', (study, assembly)), ('study', (study, '')), ('run', ('', ''))):
                for type_key in (so_type, ALL_TYPES):
                    totals[level][(*level_key, category, kind, type_key, 'records')] += row['records']
                    totals[level][(*level_key, category, kind, type_key, 'variants')] += row['variants']
    rows = []
    for level in ('run', 'study', 'study_assembly'):
        # Submitted before remapped; each kind's types, then its total over types.
        keys = sorted({key[:-1] for key in totals[level]},
                      key=lambda key: (*key[:2], CATEGORY_ORDER.get(key[2], len(CATEGORY_ORDER)), key[2], key[3],
                                       key[4] == ALL_TYPES, key[4]))
        rows.extend({'level': level, 'study': study, 'assembly': assembly, 'category': category, 'kind': kind,
                     'type': so_type, 'records': totals[level][(study, assembly, category, kind, so_type, 'records')],
                     'variants': totals[level][(study, assembly, category, kind, so_type, 'variants')]}
                    for study, assembly, category, kind, so_type in keys)
    return rows


def write_run_counts(directories, output_path) -> List[dict]:
    """Combine the counts files under `directories` into `output_path`; returns the run-level rows."""
    rows = combine(find_count_files(directories))
    write_rows(output_path, RUN_COLUMNS, rows)
    return [row for row in rows if row['level'] == 'run']


def run_summary(run_rows) -> str:
    """One line: the records and variants per category and kind, over all types."""
    parts = [f'{row["category"]} {row["kind"]}s: {row["variants"]} variants in {row["records"]} records'
             for row in run_rows if row['type'] == ALL_TYPES]
    return '; '.join(parts) or 'no variant counted'
