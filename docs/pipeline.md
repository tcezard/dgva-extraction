# The pipeline (ticket 23)

A Nextflow pipeline (`nextflow/`) from the DGVa study list to validated eva-sub-cli submission directories, with
each study's remappings files and DGVa JSON, and a status record of the run. It calls the `dgva-extraction` commands
and eva-submission's tools, as convertGVFtoVCF's pipeline does. Nothing is submitted.

## Running it

```
nextflow run nextflow/main.nf -profile hpc -params-file dgva_run.yml [-resume]
```

`dgva_run.yml` holds paths and choices, never credentials: the database account is in the dgva-extraction
configuration, eva-submission's settings in its own.

```yaml
study_list: plan/study_list.tsv          # a list-studies output; leave out to run list-studies (whole database, off-hours)
studies: sample_studies.txt              # one accession per line; leave out for all
species_group: non-human                 # all, human or non-human
output_dir: /path/to/run
dgva_extraction: /path/to/dgva-extraction/.venv/bin/dgva-extraction
dgva_config: ~/.dgva_extraction_config.yml
eva_submission_dir: /path/to/eva-submission       # a checkout: bin/genome_downloader.py and eva_submission.steps
eva_submission_python: /path/to/eva-submission/.venv/bin/python
eva_submission_config: ~/.submission_config.yml   # genome_downloader.output_directory is where genomes go
eva_sub_cli_python: /path/to/eva-sub-cli/venv/bin/python
eva_sub_cli_bin: /path/to/eva-sub-cli/venv/bin    # vcf_validator, vcf_assembly_checker... on its PATH
```

Other parameters, with their defaults, are in `nextflow/nextflow.config`: time limits per step, memory, how many steps
read the database at once (`database_forks`, 2), tries (`max_attempts`, 3), `publish_mode`, `validate`.

Until they are released, eva-submission needs branch `allow-refseq-assembly-download` (genome_downloader.py refused
`GCF_` assemblies), and its ebi-eva-common-pyutils needs branch `refseq-assembly-without-duplicate-contigs` (a `GCF_`
download got every sequence twice).

`-resume` runs again only what failed or changed: after a VPN drop, or to run the light steps (contig names,
validation) in the day from outputs the night wrote.

## Steps

```
LIST_STUDIES ─► PLAN_RUN ─► genomes.tsv ─► DOWNLOAD_GENOME (per assembly)
                   │                              │
                   ├─► submitted.tsv ─► EXTRACT (per study-assembly) ─► RENAME_CONTIGS (per study-assembly)
                   │                         │                                  │
                   │                         ├─► DGVA_JSON (per study)          │
                   │                         └──────────────► METADATA (per study) ─► VALIDATE (per study)
                   ├─► remapped.tsv ─► REMAPPINGS (per study)
                   └─► status.tsv ──────────────────────────────────────► STATUS_RECORD
```

1. **LIST_STUDIES**: `dgva-extraction list-studies --study ALL`, unless `study_list` is given. A full scan: off-hours.
   It gives each assembly's species (`assembly_species`, from `ORGANISM_CV`).
2. **PLAN_RUN**: `dgva-extraction plan-run` (`dgva_extraction/pipeline_plan.py`) writes:
   - `submitted.tsv`: the study-assemblies to extract, largest first, each `small` or `large` (over 1 M submitted
     placements);
   - `remapped.tsv`: the study-assemblies holding remapped placements;
   - `genomes.tsv`: every assembly to download, submitted or remapped, with its species;
   - `status.tsv`: what can't run: no submitted placements (`estd235`, remapped-only studies), no assembly accession
     (`Sscrofa3`, `Sorbi1`).
3. **DOWNLOAD_GENOME**, once per assembly. `dgva-extraction download-accession` gives the accession to download:
   GenBank first (`dgva_extraction/genome_download.py`). Then
   `genome_downloader.py -a <accession> -s "<species>" --allow_refseq` stores it under
   `<genome_downloader.output_directory>/<species>/<accession>/`. An assembly already there is not downloaded again.
   The FASTA and report come from its `FASTA:` and `REPORT:` lines.
4. **EXTRACT**: `dgva-extraction extract`, against the downloaded FASTA and report. CHROM is the submitted name
   (`docs/vcf-representation.md`, "Record rules", point 9), whatever names the FASTA uses.
5. **REMAPPINGS**: `dgva-extraction remappings --genomes`, per study, with the genomes of its remapped assemblies.
   Never submitted. Each VCF is checked with vcf_validator and listed in `<study>.remappings_validation.tsv`.
6. **RENAME_CONTIGS**: eva-submission's `rename_contigs_from_insdc_in_assembly --get_contig_from_vcf data`, per
   study-assembly, on that study-assembly's VCFs (as convertGVFtoVCF's `RENAME_CONTIGS.nf`). The renamed FASTA is a
   whole genome; it stays in the work directory, and only `metadata`'s cut-down FASTA is published.
7. **DGVA_JSON**: `dgva-extraction dgva-json`, once every study-assembly of the study is extracted.
8. **METADATA**: `dgva-extraction metadata --genomes`, with the renamed FASTAs, once every study-assembly is extracted
   and renamed. A study whose assemblies are all RefSeq-only exits 3: not submittable. One study at a time: the
   BioSamples cache is a single file.
9. **VALIDATE**: eva-sub-cli, natively, with call-home off (`nextflow/bin/validate_submission.py`). Passes when
   eva-sub-cli records the submission as ready for EVA; otherwise the failed checks are the status detail.
10. **STATUS_RECORD**: `dgva-extraction status-record` (`dgva_extraction/pipeline_status.py`).

A study with a failed study-assembly goes no further than its extraction: the DGVa JSON, metadata and validation
wait for all of them.

## Parallelism

| Group | Steps | At once | Why |
|---|---|---|---|
| database | LIST_STUDIES, EXTRACT, REMAPPINGS, DGVA_JSON | `database_forks` (2) | SELECT-only shared database; the large studies run off-hours |
| network | DOWNLOAD_GENOME | 2 | NCBI FTP and eutils |
| cpu | RENAME_CONTIGS, VALIDATE | the executor's limit | no database |
| one | METADATA | 1 | the shared BioSamples cache |

Each study moves on as soon as its own study-assemblies are done. Large study-assemblies are listed first and get
`memory.large`.

## Failures and the status record

Every step runs through `nextflow/bin/run_step.sh`, which writes the step's status row
(`dgva-extraction step-status`):

- **ok**, **failed** with a cause, or **not_submittable** (exit code 3);
- the cause is short and shared by studies failing the same way:
  - `refused: unknown_chromosome` for refused records, from the statistics;
  - `DatabaseError ORA-01652` for an exception, with its database code;
  - `time limit` when the step ran out of time (`timeout`, so a silent database hang ends);
  - otherwise the logged error, without its study and numbers;
- the detail is this study's (counts, message).

A database or network error (`DPY-1001/4011/6005`, `gaierror`, lost connections, `URLError`) exits 75 and is tried
again after 2, then 4 minutes, up to `max_attempts`. Other failures are recorded and the run goes on.

`<output_dir>/status/`:

| File | One row per |
|---|---|
| `status_steps.tsv` | step of a study-assembly or study (study, assembly, step, state, cause, detail) |
| `status_studies.tsv` | study: its state, the cause, its assemblies, and the failures of its remappings or DGVa JSON (`other_failures`) |
| `status_failures.tsv` | state, step and cause: the number of studies and examples, for triage into tickets |

A study's state follows the submission path: **failed** (first failure and its step), **not_submittable**, or the
last step reached: **extracted**, **converted** (submission directory written), **validated**. A failed download is
charged to every study of its assembly; a study the run never reached is **not_started**.

## Outputs

```
<output_dir>/plan/                 study list and plan
<output_dir>/extraction/<study>/   VCFs, statistics, side lists, logs, samples and experiment descriptions
<output_dir>/remappings/<study>/   remappings files, their vcf_validator results
<output_dir>/dgva_json/            <study>.dgva.json and section counts
<output_dir>/submission/<study>/   eva-sub-cli submission directory (metadata.json, VCFs, cut-down FASTA, report)
<output_dir>/validation/<study>/   eva-sub-cli's validation_output
<output_dir>/status/               the status record
```

## Tested so far

- Unit tests of the plan, step status, status record and genome tables (`tests/test_pipeline.py`), and of the
  download accession (`tests/test_genome_download.py`).
- `nextflow lint`: no error.
- A local run with stand-ins for the database and network commands. Every step ran and was recorded:
  - a refused extraction, a RefSeq-only study, a study without submitted placements, a failed download charged to
    its study;
  - a network error retried and then passing.

Not yet run: the real commands (database, NCBI downloads), the VALIDATE step, the `hpc` profile.
