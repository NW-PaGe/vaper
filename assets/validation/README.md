# VAPER validation

There are two ways to validate VAPER assemblies:

| | Use it to |
|---|---|
| [Nextflow workflow](#nextflow-workflow) | validate a whole VAPER run: species and assemblies, against a truth set and between replicates |
| [`validate.py`](#validatepy-on-its-own) | compare any set of assemblies that you list yourself |

The workflow uses `validate.py` for every sequence comparison, so both give the same identity values.

# Nextflow workflow

- **Accuracy**: did VAPER recover each expected assembly, with the right species and sequence?
- **Precision**: do replicates of the same sample agree with each other?

## Step 1. Run VAPER

Create a samplesheet with these columns. VAPER uses only `sample`, `fastq_1` and `fastq_2`.

```csv
sample,id,run,replicate,fastq_1,fastq_2
VSP001,VSP001,run01,,path/to/VSP001_R1.fastq.gz,path/to/VSP001_R2.fastq.gz
VSP001-R2,VSP001,run06,R2,path/to/VSP001-R2_R1.fastq.gz,path/to/VSP001-R2_R2.fastq.gz
VSP019,VSP019,run05,,path/to/VSP019_R1.fastq.gz,path/to/VSP019_R2.fastq.gz
NTC-run05,NTC-run05,run05,,path/to/NTC-run05_R1.fastq.gz,path/to/NTC-run05_R2.fastq.gz
```

| Column | Description |
|---|---|
| `sample` | Unique sample name |
| `id` | Links the sample to its truth. Samples with the same `id` are replicates of each other. |
| `run` | Sequencing run. Links samples to the NTC of their run, so the names must match exactly. Required for NTCs. |
| `replicate` | Copied to the results. May be blank. |
| `fastq_1`, `fastq_2` | Reads |

Run VAPER with it, then copy the samplesheet into the VAPER output directory:

```bash
nextflow run vaper -profile docker --input samplesheet.csv --outdir vaper_results
cp samplesheet.csv vaper_results/
```

## Step 2. Create the truth CSV

Use one row for each virus expected in an `id`, or one row per segment for segmented viruses.

```csv
id,species,taxon,segment,assembly
VSP001,Mastadenovirus blackbeardi;Human mastadenovirus B,Mastadenovirus,wg,
VSP019,Betacoronavirus pandemicum,Sarbecovirus,wg,ON808942.1.fa
VSP091,Alphainfluenzavirus influenzae,Alphainfluenzavirus,4,NC_026433.1.fa
VSP091,Alphainfluenzavirus influenzae,Alphainfluenzavirus,6,NC_026434.1.fa
```

| Column | Description |
|---|---|
| `id` | Matches `id` in the samplesheet |
| `species` | Accepted species names, separated by `;` |
| `taxon`, `segment` | Used to find the VAPER assembly, whose reference is named `<taxon>-<segment>-<variant>` |
| `assembly` | Truth assembly: a FASTA file with one sequence, optionally gzipped. Leave it blank to check only the species. Replicates are still compared with each other. |

Assembly names are relative to the directory holding the truth CSV, or to `--truth_assemblies`. Full paths and
`s3://` locations also work.

## Step 3. Run the validation

Needs Nextflow 25.04 or later. Run it from outside the VAPER clone:

```bash
nextflow run vaper/assets/validation \
    -profile docker \
    --vaper vaper_results \
    --truth truth.csv \
    --outdir validation_results
```

Nextflow also reads any `nextflow.config` in the directory you run from. At the top of the VAPER clone that is
VAPER's own config, which does not work here. To run from there, use
`nextflow -C assets/validation/nextflow.config run assets/validation ...`.

| Option | Default | Description |
|---|---|---|
| `--vaper` | | VAPER output directory (local or `s3://`) |
| `--truth` | | Truth CSV |
| `--outdir` | | Where the results are written |
| `--samplesheet` | found in `--vaper` | Validation samplesheet, if it is not in the VAPER directory |
| `--truth_assemblies` | directory of `--truth` | Directory of the truth assemblies |
| `--min_identity` | `0.995` | An assembly is correct when its identity is at least this |
| `--ignore_termini` | `true` | Ignore insertions and deletions at the ends of the alignment |
| `--min_compared` | `0` | Also require this fraction of the truth to be compared. `0` only reports it. |
| `--ntc_pattern` | `^NTC` | Regular expression that finds no-template controls (NTCs) by `sample` or `id`, ignoring case |

## How results are judged

**QC comes first.** Only assemblies that pass both checks are used:

1. **Assembly QC**: `assembly_qc` is `PASS` in `VAPER-summary.csv`.
2. **Run QC**: no NTC of the run has an assembly that passes assembly QC, whatever the virus. If one does, every
   assembly of that run is treated as failing. A run without an NTC is reported as `NO_NTC` and is still used.

**Recovery** is correct when VAPER made an assembly for the expected taxon and segment, and it passes QC.

**Species** comes from the `species` column of `VAPER-summary.csv`, which lists the species of the reference used.
Names are compared without regard to case.

| | Correct when |
|---|---|
| Accuracy | at least one VAPER species is in the truth list |
| Precision | the two replicates have at least one species in common |

**Assembly** is correct when identity is at least `--min_identity`:

```
identity = matching positions / comparable positions
```

- Positions where either sequence has an `N` are not comparable.
- Internal insertions and deletions count as differences, one per base.
- Insertions and deletions at the ends are left out, whichever sequence is longer.
- A mixed site (such as `R`) counts as a difference unless both sequences have the same code.

Identity says nothing about how much was compared: an assembly that is half `N` can still be 100% identical.
Check `fraction_compared`, or set `--min_compared`.

**Missing assemblies** are listed in `missing_assemblies.csv` and counted as follows:

| | Result |
|---|---|
| Accuracy: no VAPER assembly, or no VAPER results for the sample | recovery, species and assembly incorrect |
| Accuracy: the assembly or the run fails QC | recovery incorrect; species and assembly not evaluated |
| Precision: the assembly or the run of either replicate fails QC | not evaluated |
| Precision: only one replicate has an assembly | species and assembly incorrect |
| Precision: neither replicate has an assembly | not evaluated |

**Truth rows without an assembly** are used only for recovery and species. Their `assembly_result` is
`species_only`, and they are left out of the assembly accuracy.

**Additional assemblies** are those that no truth row asks for. They are listed in `additional_assemblies.csv` and
never affect the metrics. They include assemblies in NTCs and in samples whose `id` is not in the truth CSV. Only
assemblies that pass assembly QC are listed.

If a sample has several passing assemblies for one taxon and segment, one is used and the others are additional. It
is chosen in this order: species in the truth list, highest genome fraction, highest depth. Identity to the truth is
never used to choose.

## Outputs

| File | Contents |
|---|---|
| `validation_summary.csv` | Number and percent correct for each metric |
| `accuracy_results.csv` | One row per sample and truth row |
| `precision_results.csv` | One row per pair of replicates and truth row |
| `missing_assemblies.csv` | Expected assemblies that VAPER did not recover, and why |
| `additional_assemblies.csv` | VAPER assemblies that were not expected, with their species, genome fraction and depth |
| `run_qc.csv` | QC of each run, with the passing assemblies found in its NTCs |
| `not_compared.csv` | NTCs, samples whose `id` is not in the truth CSV, and truth ids that are not in the samplesheet |
| `all_metrics.csv` | The metrics from `validate.py`. Use `fraction_compared` in the files above rather than `completeness`, which counts gaps as sequence. |
| `alignments/` | The alignment behind each comparison |

Comparisons are counted per segment, so an influenza sample with eight truth rows counts eight times.

# `validate.py` on its own

Needs Python 3, `numpy`, `screed` and [MAFFT](https://mafft.cbrc.jp/alignment/software/). Assemblies on S3 also
need `boto3`.

## Step 1. Create the samplesheet

Rows with the same `sample` and `segment` are compared with each other. The row whose `source` is `truth` is used
as the _truth_ assembly for the accuracy calculations. All other rows are compared in pairs for the precision
calculations. Each file must contain exactly one sequence and can be a local path or an `s3://` location.

`samplesheet.csv`:
```csv
sample,segment,source,assembly
sample01,wg,truth,path/to/truth/assembly/sample01.fa
sample01,wg,test,path/to/test/assembly/sample01.fa
sample02,wg,test-1,path/to/test/assembly/sample02-1.fa
sample02,wg,test-2,path/to/test/assembly/sample02-2.fa
sample02,wg,test-3,path/to/test/assembly/sample02-3.fa
```

Here the **accuracy** of sample01 is determined using the truth assembly, and the **precision** of sample02 is
determined from its three pairs of assemblies.

## Step 2. Run the script

```bash
python3 validate.py \
    --input samplesheet.csv \
    --outdir results \
    --ignore-termini
```

| Option | Default | Description |
|---|---|---|
| `--input` | | Samplesheet |
| `--outdir` | `./` | Where the alignments and metrics are written |
| `--outcsv` | `all_metrics.csv` | Name of the metrics file |
| `--ignore-termini` | off | Ignore insertions and deletions at the ends, which are normally artifacts of read mapping or reference selection |
| `--min-completeness` | `0.8` | Report comparisons with completeness below this |
| `--min-accuracy` | `0.995` | Report comparisons to a truth with accuracy below this |
| `--min-precision` | `0.995` | Report comparisons between replicates with precision below this |
| `--test` | off | Stop after the first sample and segment |

Unlike the workflow, the script counts terminal insertions and deletions unless `--ignore-termini` is given.

## Step 3. Examine the output

A summary is printed to the screen, followed by the comparisons below the thresholds. The thresholds only affect
this summary.

| File | Contents |
|---|---|
| `<outdir>/all_metrics.csv` | Every comparison |
| `<outdir>/<sample>_<segment>.aligned.fa` | The alignments |
| `summary.csv` | The summary. Written to the directory you run from, not to `--outdir`. |

Comparisons with no comparable positions, such as an assembly that is all `N`, have a blank or `nan` accuracy and
are not listed as below the thresholds.
