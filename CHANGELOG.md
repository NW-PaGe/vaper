# doh-jdj0303/vaper: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Alpha - [11/27/2023]
- Repo created

## Beta - [12/28/2023]
- Beta version released

## v1.0 - [06/05/2025]
- Version 1.0 released

## v2.0.0-rc.1 - [02/17/2026]
- Version 2.0.0 release candidate

## v2.0.0 - [02/17/2026]
- Version 2.0.0 release candidate

## Unreleased
- Alignments are now randomly subsampled with `rasusa aln` before consensus calling. `--cons_max_depth` sets the Rasusa target depth instead of the `samtools mpileup -d` limit, which kept the first reads in the coordinate-sorted BAM rather than a random subset.
- The full (`<sample>.bam`) and subsampled (`<sample>.subsampled.bam`) alignments are both saved to `<outdir>/<sample>/align/`. Read statistics are still calculated from the full alignment.
- New Nextflow workflow in `assets/validation` that validates the species and assemblies of a VAPER run against a truth set (accuracy) and between replicates (precision). Expected assemblies that were not recovered and additional assemblies are listed separately. Only assemblies that pass VAPER QC are used, and a run fails if its NTC has a passing assembly.
- `assets/validation/validate.py`: `--ignore-termini` now also ignores the ends of an assembly that extend past the truth. Previously these lowered its accuracy. `boto3` is only needed for assemblies on S3.
