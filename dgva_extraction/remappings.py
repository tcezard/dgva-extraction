"""DGVa's remapped placements of one study: the remappings files (decision D3, docs/remappings.md).

DGVa and NCBI remapped most studies from their submitted assembly to newer ones. Those placements are not the
submitter's data, so they are never in a submitted VCF. They are kept, labelled, in one VCF per study and target
assembly, <study>_<assembly>.remapped.vcf, archived with the study and never submitted:
- the records are read by the same reader as the submitted VCFs (StudyReader with the remapped class), so a remapped
  placement is written as its submitted one is, with PLACEMENT_METHOD=Remapped and the remap score, alignment pass
  and flags;
- 'Remap failed' placements have no position: they go on the assembly's side list with their failure code;
- a placement stored twice, under the GenBank and the RefSeq accession of one assembly (same assembly name), is kept
  once, under the GenBank accession; the RefSeq copy goes on the RefSeq accession's side list;
- placements of withdrawn variants are in no file, as in the submitted VCFs; they are counted in the summary.

Every remapped placement of the study is accounted for: written, on a side list, or counted as withdrawn. The run
fails if the numbers read differ from the database's counts.
"""
import os
import time
from collections import Counter
from dataclasses import dataclass
from typing import Callable, Dict, Iterable, List, Optional, Tuple

from ebi_eva_common_pyutils.logger import logging_config as log_cfg

from dgva_extraction.extraction_errors import ExtractionError
from dgva_extraction.reference_genome import FastaReference, Genome
from dgva_extraction.report_helpers import peak_memory_mb, write_rows
from dgva_extraction.study_reader import REMAPPED, SideListEntry, StudyReader, write_side_list
from dgva_extraction.vcf_writer import StudyVcfWriter, VcfLineBuilder

logger = log_cfg.get_logger(__name__)

GENBANK_PREFIX = 'GCA_'
REFSEQ_PREFIX = 'GCF_'
REMAP_FAILED = 'remap_failed'
REFSEQ_COPY = 'refseq_copy'
# The values that make a RefSeq placement a copy of a GenBank one (remapped_placement_details.sql): all but the
# placement ID and the assembly.
COPY_COLUMNS = (
    'accession', 'placement_method', 'chromosome_name', 'contig_id', 'start_pos', 'stop_pos', 'outer_start_pos',
    'inner_start_pos', 'inner_stop_pos', 'outer_stop_pos', 'ci_start_minus', 'ci_start_plus', 'ci_stop_minus',
    'ci_stop_plus', 'strand', 'breakpoint_order', 'remap_score', 'alignment', 'placement_rank',
    'placements_per_assembly', 'assembly_unit', 'alt_status', 'remap_failure_code', 'remap_diff_chr',
    'remap_best_within_cluster',
)
SUMMARY_COLUMNS = ('study', 'assembly', 'assembly_name', 'remapped_placements', 'remap_failed_placements',
                   'withdrawn_placements', 'refseq_copies', 'records_written', 'side_list', 'vcf')
# The VCF header says what the file is: not submitted data.
REMAPPED_META = (('DGVa_records', 'remapped'),
                 ('DGVa_remapped_placements', 'Placements computed by DGVa or NCBI remapping from the submitted '
                                              'placements. Not submitted data: never submitted to EVA (decision D3)'))


@dataclass(frozen=True)
class TargetAssembly:
    """An assembly holding remapped placements of the study (remapped_assemblies.sql)."""
    accession: str
    name: Optional[str]
    remapped_placements: int
    remap_failed_placements: int
    withdrawn_placements: int

    @classmethod
    def from_row(cls, row):
        return cls(row['assembly_accession'], row['assembly_name'], int(row['remapped_placements'] or 0),
                   int(row['remap_failed_placements'] or 0), int(row['withdrawn_placements'] or 0))


def read_target_assemblies(database, study) -> List[TargetAssembly]:
    return [TargetAssembly.from_row(row) for row in database.stream('remapped_assemblies', {'study': study})]


def genbank_twins(assemblies: Iterable[TargetAssembly]) -> Dict[str, str]:
    """RefSeq accession -> the GenBank accession of the same assembly (same name), when the study has remapped
    placements under both."""
    by_name: Dict[str, Dict[str, List[str]]] = {}
    for assembly in assemblies:
        if assembly.name:
            prefix = assembly.accession[:4]
            by_name.setdefault(assembly.name, {}).setdefault(prefix, []).append(assembly.accession)
    twins = {}
    for name, accessions in by_name.items():
        refseq, genbank = accessions.get(REFSEQ_PREFIX, []), accessions.get(GENBANK_PREFIX, [])
        if len(refseq) == 1 and len(genbank) == 1:
            twins[refseq[0]] = genbank[0]
        elif refseq and genbank:
            raise ExtractionError(f'Assembly {name} has several accessions of one kind: {", ".join(refseq + genbank)}')
    return twins


def _copy_key(row):
    return tuple(row[column] for column in COPY_COLUMNS)


def find_refseq_copies(genbank_rows, refseq_rows) -> Dict[int, Tuple[int, str]]:
    """RefSeq placement ID -> (the ID of the identical GenBank placement, the placement method). Each GenBank
    placement stands for one RefSeq placement at most; a RefSeq placement with no identical GenBank one is not a
    copy."""
    unmatched: Dict[tuple, List[int]] = {}
    for row in genbank_rows:
        unmatched.setdefault(_copy_key(row), []).append(row['placement_id'])
    copies = {}
    for row in refseq_rows:
        candidates = unmatched.get(_copy_key(row))
        if candidates:
            copies[row['placement_id']] = (candidates.pop(0), row['placement_method'])
    return copies


def read_refseq_copies(database, study, refseq, genbank) -> Dict[int, Tuple[int, str]]:
    def details(assembly):
        return database.stream('remapped_placement_details', {'study': study, 'assembly': assembly})
    return find_refseq_copies(details(genbank), details(refseq))


def remap_failed_entries(study, rows, left_out: Dict[str, Dict[int, Tuple[str, str]]]
                         ) -> Dict[str, List[SideListEntry]]:
    """Assembly -> side-list entries of its 'Remap failed' placements (or of their RefSeq copies)."""
    entries: Dict[str, List[SideListEntry]] = {}
    for row in rows:
        assembly, placement_id = row['assembly_accession'], row['placement_id']
        reason, detail = left_out.get(assembly, {}).get(placement_id) or (
            REMAP_FAILED, f'failure code {row["remap_failure_code"] or "none"}; rank {row["placement_rank"] or "none"}')
        entries.setdefault(assembly, []).append(
            SideListEntry(study, row['accession'], row['region_or_call'], reason, assembly, placement_id, detail))
    return entries


class RemappingExtraction:
    """Writes the remappings files of one study. `references` gives the (FASTA, assembly report) of an assembly."""

    def __init__(self, study, output_dir, references: Callable[[str], Tuple[str, str]], source):
        self.study = study
        self.output_dir = output_dir
        self.references = references
        self.source = source
        self.summary_rows: List[dict] = []
        self.lookups = None

    def prefix(self, assembly):
        return os.path.join(self.output_dir, f'{self.study}_{assembly}.remapped')

    def run(self, database) -> int:
        """Write every target assembly's files; returns the exit status (1 when a record was refused)."""
        assemblies = read_target_assemblies(database, self.study)
        twins = genbank_twins(assemblies)
        left_out: Dict[str, Dict[int, Tuple[str, str]]] = {}
        copied_remapped: Counter = Counter()
        for refseq, genbank in twins.items():
            copies = read_refseq_copies(database, self.study, refseq, genbank)
            left_out[refseq] = {placement_id: (REFSEQ_COPY, f'identical to placement {genbank_id} on {genbank}')
                                for placement_id, (genbank_id, _) in copies.items()}
            copied_remapped[refseq] = sum(1 for _, method in copies.values() if method.startswith('Remapped'))
        failed = remap_failed_entries(self.study, database.stream('remap_failed_placements', {'study': self.study}),
                                      left_out)
        to_write = [assembly for assembly in assemblies
                    if assembly.remapped_placements > copied_remapped[assembly.accession]]
        references = self._check_references(to_write)
        status = 0
        for assembly in assemblies:
            side_list = list(failed.get(assembly.accession, []))
            if len(side_list) != assembly.remap_failed_placements:
                raise ExtractionError(f'{self.study} {assembly.accession}: {len(side_list)} Remap failed placements '
                                      f'read, {assembly.remap_failed_placements} counted')
            written, vcf = 0, ''
            if assembly.remapped_placements:
                written, vcf, refused = self._write_assembly(database, assembly, references.get(assembly.accession),
                                                             left_out.get(assembly.accession, {}), side_list)
                status = max(status, refused)
            write_side_list(self.prefix(assembly.accession) + '.side_list.tsv', side_list)
            self.summary_rows.append({
                'study': self.study, 'assembly': assembly.accession, 'assembly_name': assembly.name or '',
                'remapped_placements': assembly.remapped_placements,
                'remap_failed_placements': assembly.remap_failed_placements,
                'withdrawn_placements': assembly.withdrawn_placements,
                'refseq_copies': len(left_out.get(assembly.accession, {})), 'records_written': written,
                'side_list': len(side_list), 'vcf': vcf})
        write_rows(os.path.join(self.output_dir, f'{self.study}.remappings.tsv'), SUMMARY_COLUMNS, self.summary_rows)
        return status

    def _check_references(self, assemblies) -> Dict[str, Tuple[str, str]]:
        """The FASTA and report of every assembly with placements to write; all missing ones fail the study at once,
        before anything is written."""
        references, missing = {}, []
        for assembly in assemblies:
            try:
                references[assembly.accession] = self.references(assembly.accession)
            except Exception as error:  # the resolver's own error says what is missing
                missing.append(f'{assembly.accession} ({error})')
        if missing:
            raise ExtractionError(f'{self.study}: no reference for the remapped assemblies {"; ".join(missing)}')
        return references

    def _write_assembly(self, database, assembly, reference, left_out, side_list):
        """The VCF of one assembly. Returns (records written, VCF file name or '', 1 if a record was refused).

        With no reference, every remapped placement of the assembly is a RefSeq copy: the reader still reads them,
        to put them on the side list and count them."""
        started = time.monotonic()
        prefix = self.prefix(assembly.accession)
        reader = StudyReader(database, self.study, assembly.accession, placement_class=REMAPPED,
                             placements_left_out=left_out, lookups=self.lookups)
        fasta = FastaReference(reference[0]) if reference else None
        writer = None
        if fasta is not None:
            writer = StudyVcfWriter(prefix + '.vcf', VcfLineBuilder(Genome(fasta, reference[1], assembly.accession)),
                                    reference_name=assembly.accession,
                                    meta_lines=[('DGVa_study', self.study), ('DGVa_assembly', assembly.accession),
                                                *REMAPPED_META],
                                    source=self.source)
        try:
            for record in reader.records():
                if writer is None:
                    raise ExtractionError(f'{record.accession}: a record to write on {assembly.accession}, whose '
                                          f'remapped placements are all RefSeq copies')
                writer.write(record)
            self.lookups = reader.lookups
            side_list.extend(reader.side_list)
            if reader.counts['placements'] != assembly.remapped_placements:
                raise ExtractionError(f'{self.study} {assembly.accession}: {reader.counts["placements"]} remapped '
                                      f'placements read, {assembly.remapped_placements} counted')
            refused = sum(writer.statistics.refused.values()) if writer else 0
            written = writer.statistics.written if writer and not refused else 0
            if refused:
                logger.error('%s %s: %s remapped record(s) refused; no remappings VCF was written. See %s',
                             self.study, assembly.accession, refused, prefix + '.stats.tsv')
            elif written:
                writer.finish()
            self._write_stats(prefix + '.stats.tsv', writer, reader, started)
            return written, os.path.basename(prefix + '.vcf') if written else '', 1 if refused else 0
        finally:
            if writer is not None:
                writer.abort()  # removes the temporary files; a finished VCF stays
            if fasta is not None:
                fasta.close()

    @staticmethod
    def _write_stats(path, writer, reader, started):
        with open(path, 'w') as handle:
            handle.write('file\tcategory\tvalue\tcount\n')
            if writer is not None:
                for category, value, count in writer.statistics.report_rows():
                    handle.write(f'remapped\t{category}\t{value}\t{count}\n')
            for name, count in sorted(reader.counts.items()):
                handle.write(f'all\treader\t{name}\t{count}\n')
            handle.write(f'all\trun\tseconds\t{time.monotonic() - started:.1f}\n')
            handle.write(f'all\trun\tpeak_memory_mb\t{peak_memory_mb():.1f}\n')

    def summary(self):
        written = sum(row['records_written'] for row in self.summary_rows)
        files = [row['vcf'] for row in self.summary_rows if row['vcf']]
        failed = sum(row['remap_failed_placements'] for row in self.summary_rows)
        copies = sum(row['refseq_copies'] for row in self.summary_rows)
        return (f'{self.study}: {written} remapped records in {len(files)} VCF(s) '
                f'({", ".join(files) or "none"}); {failed} Remap failed placements and {copies} RefSeq copies on the '
                f'side lists. Summary in {os.path.join(self.output_dir, f"{self.study}.remappings.tsv")}')
