# The remappings files

DGVa and NCBI remapped most studies from their submitted assembly to newer ones: 52 M placements of 169 studies,
mostly on GRCh37 and GRCh38. Those placements are not the submitter's data, so they are never in a submitted VCF
(plan decision D3). `dgva-extraction remappings` keeps them, labelled, in one VCF per study and target assembly,
archived with the study and never submitted.

```
dgva-extraction remappings --study nstd37 --reference-dir <dir with <assembly>/ FASTA and report> --output-dir <dir>
```

It writes, for each assembly holding remapped or `Remap failed` placements of the study:
- `<study>_<assembly>.remapped.vcf`: the remapped placements;
- `<study>_<assembly>.remapped.side_list.tsv`: the placements that aren't in the VCF, with their reason;
- `<study>_<assembly>.remapped.stats.tsv`: the writer's and reader's counts, as `extract` writes them;

and `<study>.remappings.tsv`, one row per assembly: its remapped, `Remap failed` and withdrawn placements, the RefSeq
copies, the records written, the side-list entries and the VCF. It is the study's status record for the remappings.

## Which placements

A placement is remapped when its method starts with `Remapped` (the rule of plan step 1.4). A study with no remapped
placement gets an empty summary and no other file.

| Placements | Where they go |
|---|---|
| `Remapped`, `Remapped ad-hoc` | The VCF of their assembly |
| `Remap failed` (no position) | The side list of their assembly: reason `remap_failed`, with the failure code and rank |
| A placement stored a second time under the RefSeq accession of an assembly that has a GenBank one (same assembly name, for example `GCF_000001405.28` and `GCA_000001405.17`, GRCh38.p2), identical in every value | Kept once, under the GenBank accession. The RefSeq copy goes on the side list of the RefSeq accession: reason `refseq_copy`, naming the GenBank placement. A RefSeq placement with no identical GenBank one is written under the RefSeq accession |
| Placements of withdrawn variants | In no file, as in the submitted VCFs; counted in `withdrawn_placements` |
| Placements the reader puts on the side list (no start, identical copies of one accession, second breakpoints merged into the first) | The side list, with the same reasons as the submitted VCFs (`docs/edge-cases.md`, section 3) |

**Every remapped placement is accounted for.** The placements the reader reads on an assembly, and the `Remap failed`
placements listed, must equal the database's counts for that assembly (`remapped_assemblies.sql`), or the study
fails. Each placement belongs to one assembly, so it is in one VCF or one side list.

## The VCF

The records are read and written as in the submitted VCFs (`docs/vcf-representation.md`): the same reader, with
the remapped placement class, and the same writer. So a remapped variant has the same ID, type, INFO values and
annotations as its submitted record, at its remapped position. A variant remapped to several places on one assembly
(`NotBest` placements) is written as linked records (`EVENT`, `<accession>_2`...), as a submitted variant with several
placements is.

What tells the file apart from a submitted VCF:
- its name ends in `.remapped.vcf`;
- its header has `##DGVa_records=remapped` and `##DGVa_remapped_placements=Placements computed by DGVa or NCBI
  remapping from the submitted placements. Not submitted data: never submitted to EVA (decision D3)`;
- every record has `PLACEMENT_METHOD=Remapped`.

The keys written only here (`etc/vcf_keys.yaml`):

| Key | Number | Type | Source |
|---|---|---|---|
| `REMAP_SCORE` | 1 | Float | `VARIANT_PLACEMENT_REMAP.REMAP_SCORE` |
| `REMAP_ALIGNMENT_PASS` | 1 | String | `VARIANT_PLACEMENT_ALIGN.ALIGNMENT`: `First Pass` or `Second Pass` of NCBI Remapper |
| `REMAPPED_TO_DIFFERENT_CHROMOSOME` | 0 | Flag | `VAR_PLAC_REMAP_DIFF_CHR` (always 1) |
| `REMAP_BEST_WITHIN_CLUSTER` | 0 | Flag | `VAR_PLAC_REMAP_BEST_CLUST` (always 1) |

`PLACEMENT_RANK` (`BestAvailable`, `NotBest`) is written as on submitted records. The placements per assembly and
the assembly unit follow from `EVENT` and from the contig, as for submitted placements.

The calls have no sample columns: one VCF holds the regions and the calls of an assembly, and each call's samples and
genotypes are in its submitted VCF, under the same accession.

A record the writer refuses (a contig missing from the reference, say) fails the assembly: its VCF isn't written, the
command exits with 1, and the statistics say why.

## References

`--reference-dir` holds `<assembly>/` with the uncompressed FASTA and the `*_assembly_report.txt` of each target
assembly, as for `metadata`. A remapped placement on a patch or alt contig (GRCh38.p2's `NW_` contigs) needs the
full assembly, patches included (`<accession>_genomic.fna`). Every missing reference is reported at once, before any
file is written. An assembly whose remapped placements are all RefSeq copies needs no reference.

## Queries

- `remapped_assemblies.sql`: the study's target assemblies and their counts;
- `remap_failed_placements.sql`: the `Remap failed` placements;
- `remapped_placement_details.sql`: every value of the placements of the two accessions of one assembly, to find the
  RefSeq copies (a few thousand placements at most);
- `study_records.sql`, `multi_placement_variants.sql` and `translocation_regions.sql`, with `placement_class` set to
  `remapped` (`submitted` for `extract`).
