# RV-EXCALIBER v2.1 — Exomes (20X)

Rare variant burden analysis of whole-exome sequencing
data using gnomAD v4.1 exomes.

## Reference configuration

- Genome assembly: GRCh38/hg38
- Reference: gnomAD v4.1 exomes
- Chromosomes: 1–22
- Exome 20X high-coverage coding regions
- GIAB HG001 GRCh38 v4.2.1 high-confidence regions
- Difficult-region exclusion mask
- Nine gnomAD population AF fields

## Scientific implementation

Internal variant eligibility includes explicit GIAB
harmonization.

The implementation retains the RV-EXCALIBER v2.1
individual and gene correction-factor calculations
and association-testing framework.

External AF fields are restored to source precision.
Internal AF and non-AF annotations are preserved.

## Dependencies

- Bash
- R and required RV-EXCALIBER R packages
- Python 3.9 or later
- ANNOVAR
- PLINK
- BEDTools intersectBed
- BCFtools

## Configuration

The existing matrix-generation command-line arguments
are unchanged.

Configure the external dependencies using these
environment variables:

    export RVEX_ANNOVAR_DIR="/path/to/annovar"
    export RVEX_ANNOVAR_HUMANDB="/path/to/annovar/humandb"
    export RVEX_PLINK="/path/to/plink2"
    export RVEX_INTERSECTBED="/path/to/intersectBed"
    export RVEX_BCFTOOLS="/path/to/bcftools"
    export RVEX_EXOME_SOURCE_VCF_DIR="/path/to/source_vcfs"

The ANNOVAR database directory must contain the hg38
refGene, gnomad41_exome and dbnsfp42a databases.

## Source allele-frequency VCFs

The source directory must contain standardized,
PASS-filtered, left-aligned, multiallelic-decomposed
gnomAD v4.1 exome sites VCFs.

Expected chromosome-specific filename pattern:

    gnomad.renamed.autosomes.PASS.indelaligned.multiallelicbreak.exomes.v4.1.sites.chr<N>.vcf.bgz

The source VCF files must match the allele representation
and precision of the packaged external reference.

Required INFO fields:

- AF_nfe
- AF_afr
- AF_sas
- AF_eas
- AF_amr
- AF_asj
- AF_fin
- AF_mid
- AF_remaining

Exact public acquisition or reconstruction instructions
must be finalized before publication.

## Execution

Configure input datasets using:

    scripts/shell/exec_gen_RV_matrix.clean.sh

Intermediate scientific outputs are retained.

## Release status

Release candidate pending end-to-end validation,
resource distribution documentation and publication approval.
