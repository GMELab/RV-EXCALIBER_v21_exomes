# RV-EXCALIBER Version 2.1 — Exomes (20X)

## Table of Contents

 - [Welcome](#welcome)
 - [Definitions](#definitions)
 - [Download](#download)
 - [Directory architecture](#directory-architecture)
 - [Quality control of genetic data](#quality-control-of-genetic-data)
 - [Input data required for
   RV-EXCALIBER](#input-data-required-for-rv-excaliber)
 - [Essential dependencies](#essential-dependencies)
 - [Retained dependency-generated
   files](#retained-dependency-generated-files)
 - [Definitions of script inputs](#definitions-of-script-inputs)
 - [Preparing the RV-EXCALIBER
   scripts](#preparing-the-rv-excaliber-scripts)
 - [Running the RV-EXCALIBER scripts](#running-the-rv-excaliber-scripts)
 - [Expected outputs from the RV-EXCALIBER
   scripts](#expected-outputs-from-the-rv-excaliber-scripts)
 - [A note on result interpretation](#a-note-on-result-interpretation)
 - [Release validation status](#release-validation-status)
 - [Contact information](#contact-information)
 - [Citation](#citation)

## Welcome

Welcome to the official GitHub repository for **R**are **V**ariant **EX**ome **CALIB**ration using **E**xternal **R**epositories (RV-EXCALIBER), a comprehensive framework for conducting rare variant association testing by leveraging large sequencing repositories as external controls.

**Version 2.1 update:** This implementation uses GRCh38/hg38, gnomAD v4.1 exomes, 20X high-coverage coding regions, difficult-region exclusion, explicit GIAB harmonization, multiple pathogenicity-score options, and LOFTEE-supported loss-of-function filtering.

### **Overarching aim:**

The summary-level allele frequencies derived from publicly available sequencing databases, such as the genome Aggregation Database (gnomAD), represent those expected to be found in the general population and can therefore be leveraged as a control distribution. However, using such databases in their raw form will lead to biased genetic associations.

### **High-level methodological overview:**

RV-EXCALIBER works by instituting **1)** a correction that accounts for the increased variance due to the presence of rare variants in linkage disequilibrium, **2)** an individual-level correction factor (iCF) that accounts for global variations in population substructure and sequencing technology, and **3)** a gene-level correction factor (gCF) that accounts for granular deviations in allele burden bias amongst gene sets. For the case association test with a pathogenicity score, an additional variance component (tau2) is estimated using synonymous variants.

## Definitions

**gnomAD**: the gnomAD v4.1 exomes resource containing _summary-level_ allele-count and allele-frequency information on GRCh38/hg38 that is used as the external comparator dataset in RV-EXCALIBER Version 2.1

**internal testing dataset**: a whole-exome sequencing dataset containing _individual-level_ genotypes that will be used in conjunction with the summary-level allele frequencies from gnomAD to conduct a gene-based rare variant association test using RV-EXCALIBER

**internal ranking dataset**: a whole-exome sequencing dataset containing _individual-level_ genotypes that will be used to calibrate association signals from the gene-based rare variant association test that was conducted using your testing dataset and gnomAD (see definition of testing dataset above)


## Download

Clone the repository using Git. All paths in this README are examples.

```bash
cd /genetics
git clone https://github.com/GMELab/RV-EXCALIBER_v21_exomes.git
```


The release candidate requires approximately 2 GiB for its
reference resources and scripts, excluding Git metadata,
ANNOVAR databases, source VCFs, temporary files and outputs.

The 22 chromosome-specific exome FILTER files are distributed
separately through Zenodo:

https://zenodo.org/records/25502345

Once the record is publicly available, download all 22 files
and place them in `gnomAD_41_exomes_hg38_filter/` without
decompressing them.

The corresponding normalized gnomAD v4.1 exome source VCFs
are also required for source allele-frequency restoration.
See the preparation instructions below.

## Directory architecture

```sh
# Enter the cloned RV-EXCALIBER directory

cd /genetics/RV-EXCALIBER_v21_exomes

# View directory architecture

ls -l | awk '{ print $9 }'
gnomAD_41_exomes_hg38
gnomAD_41_exomes_hg38_coverage
gnomAD_41_exomes_hg38_filter
exclusion_beds_hg38
pathogenicity_score_sources
scripts
```
### ```/gnomAD_41_exomes_hg38```
Contains 22 gzip-compressed, per-autosomal-chromosome gnomAD v4.1 exomes annotation files on GRCh38/hg38. These pruned files provide the summary-level gnomAD information used to construct ancestry-specific or ancestry-weighted external comparator rare variant burden matrices.


### `/gnomAD_41_exomes_hg38_coverage`

Contains the GRCh38/hg38 high-coverage coding-region BED
resource used for the gnomAD v4.1 exome 20X implementation.

This resource is used when the `coverage` argument is set
to `hcc`.

The supplied external annotation files correspond to this
20X high-coverage coding-region configuration.


### `/gnomAD_41_exomes_hg38_filter`

Contains instructions for obtaining the 22 gzip-compressed
gnomAD v4.1 exome FILTER lookup files:

`chr1_gnomAD_41_filter.txt.gz` through
`chr22_gnomAD_41_filter.txt.gz`.

The files are distributed separately through Zenodo and
must remain compressed.

Only internal variants identified as PASS in the
corresponding lookup resources are retained.


### `/exclusion_beds_hg38`

Contains the GRCh38/hg38 difficult-region exclusion
and Genome in a Bottle (GIAB) resources.

The difficult-region union mask excludes variants located
within the specified difficult genomic regions.

The GIAB high-confidence inclusion resource is used by the
explicit internal GIAB harmonization step.

Variant intersections use the single-base VCF position
interval `[POS-1, POS)`.

The supplied compressed resources should not be manually
modified or decompressed.

### `/pathogenicity_score_sources`

Contains chromosome-specific compressed RovHer and PrimateAI3D lookup resources. These are located automatically using `path_to_rvexcaliber`.

### ```/scripts```
Contains the RV-EXCALIBER shell and Rscripts.

## Quality control of genetic data
The quality-control of genetic data is essential towards achieving robust downstream results. A thorough description of the _variant-level_ and _sample-level_ quality control procedures that we implemented on our exome sequencing datasets can be found in the **Supplementary Appendix (Section 4-6) from our bioRxiv preprint**:
https://www.biorxiv.org/content/10.1101/2020.02.03.931519v1

## Input data required for RV-EXCALIBER

Use separate QCed case (testing) and control (ranking) datasets in PLINK binary format (.bed, .bim and .fam) on GRCh38/hg38. Both are required for the complete four-run workflow. Each must be split into autosomes 1-22, with names such as `chr1_example_controls.bed` and `chr1_example_cases.bed` and their matching BIM and FAM files.

For example, split an existing genome-wide PLINK binary control dataset using PLINK2:

```bash
plink="/genetics/tools/plink2"

mkdir -p /genetics/inData/controls

for chr in {1..22}; do
    "$plink" --bfile /genetics/inData/example_controls --chr "$chr" --make-bed --out "/genetics/inData/controls/chr${chr}_example_controls"
done
```

Repeat for the cases with the corresponding paths and dataset name. VCF inputs must first be converted to compatible PLINK binary files.

### Exome-specific variant harmonization

Internal variants must use GRCh38 coordinates and compatible,
normalized REF/ALT allele representations.

The exome implementation includes:

- gnomAD v4.1 exome PASS membership filtering.
- Restriction to the supplied 20X high-coverage coding regions.
- Difficult-region exclusion.
- Explicit internal GIAB high-confidence inclusion.
- ANNOVAR-based functional and frequency annotation.
- RovHer, PrimateAI3D and LOFTEE annotation integration.
- Restoration of allele frequencies from the corresponding
  normalized gnomAD v4.1 exome source VCFs.

Source allele frequencies are matched using chromosome,
position, reference allele and alternate allele. The internal
allele frequency remains associated with the internal dataset.

## Essential dependencies

RV-EXCALIBER makes use of the following dependencies to prepare the rare variant burden matrices that are used as input for rare variant association testing. Please ensure to have these dependencies downloaded to directories with appropriate read/write privileges.
| Dependency | Purpose in RV-EXCALIBER &emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp; | Version &emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp; | Download page | Reference&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp; |
| ------ | ------ | ------ | ------ | ------ |
| **ANNOVAR** | Region and filter-based annotation | version release: 2019-10-24 | https://annovar.openbioinformatics.org/en/latest/user-guide/download/ | Wang K, Li M, Hakonarson H. ANNOVAR: functional annotation of genetic variants from high-throughput sequencing data. Nucleic Acids Res. 2010;38(16):e164. doi:10.1093/nar/gkq603
| **PLINK** | Storage and filtering of genetic sequencing data, calculating rare variant burden scores | version 2.0 | https://www.cog-genomics.org/plink/2.0/ | Chang CC, Chow CC, Tellier LC, Vattikuti S, Purcell SM, Lee JJ. Second-generation PLINK: rising to the challenge of larger and richer datasets. Gigascience. 2015;4(1):7. doi:10.1186/s13742-015-0047-8 |
| **bedtools2** | Variant and region-based intersection with gnomAD PASS sites and gnomAD high coverage coding sites | version 2.25.0 | https://github.com/arq5x/bedtools2/releases | Quinlan AR and Hall IM, 2010. BEDTools: a flexible suite of utilities for comparing genomic features. Bioinformatics. 26, 6, pp. 841–842 |
| **The R Project for Statistical Computing** | Statistical analysis | version 3.6.0 "Planting of a Tree" | https://www.r-project.org/ | R Core Team (2019). R: A language and environment for statistical computing. R Foundation for Statistical Computing, Vienna, Austria. URL https://www.R-project.org/ |

Additional dependencies for the exome implementation:

| Dependency | Purpose |
| --- | --- |
| BCFtools | Query normalized gnomAD source VCFs |
| Python 3 | Exome input preparation and allele-frequency restoration |
| Perl | Execution of ANNOVAR scripts |
| Bash | Workflow execution |

BCFtools can be supplied through the `RVEX_BCFTOOLS`
environment variable or made available on `PATH`.

### Essential R packages to be installed
The following package versions are historical; verify compatibility with your installation. Please select the appropriate CRAN mirror during the install.
| R package | Previously tested version | Package install | Reference |
| ------ | ------ | ------ |------ |
| ggplot2 | version 3.3.2 | ```install.packages("ggplot2")``` |  H. Wickham. ggplot2: Elegant Graphics for Data Analysis. Springer-Verlag New York, 2016. |
| dplyr | version 1.0.2 | ```install.packages("dplyr")``` | Hadley Wickham, Romain François, Lionel Henry and Kirill Müller (2020). dplyr: A Grammar of Data Manipulation. R package version 1.0.2. https://CRAN.R-project.org/package=dplyr |
| data.table | version 1.13.0 | ```install.packages("data.table")``` |   Matt Dowle and Arun Srinivasan (2020). data.table: Extension of `data.frame`. R package version 1.13.0. https://CRAN.R-project.org/package=data.table |
| lme4 | Not specified | ```install.packages("lme4")``` | https://CRAN.R-project.org/package=lme4 |

Version information for ANNOVAR, bedtools and R is retained from the previous implementation. RV-EXCALIBER Version 2.1 uses PLINK2.

## Retained dependency-generated files
| File name | Dependency | File contents |
| ------ | ------ | ------ |
| ```.hg38_multianno.txt``` | ANNOVAR | Per-variant annotations from refGene, gnomAD v4.1 exomes, and dbNSFP v4.2a databases |
| ```.hg38_multianno_updated.txt.gz``` | ANNOVAR / RV-EXCALIBER | Per-variant annotations with appended RovHer, PrimateAI3D, and LOFTEE annotations |

## Definitions of script inputs

RV-EXCALIBER Version 2.1 uses two shell scripts: `gen_RV_matrix.sh` for chromosome-specific processing and genome-wide association testing, and `exec_gen_RV_matrix.clean.sh` to coordinate the four runs across all 22 autosomes.

This section functions to clearly define the necessary inputs for each RV-EXCALIBER shell script. For examples on how to run the following scripts, please refer to the [Running the RV-EXCALIBER scripts](#running-the-rv-excaliber-scripts) section

### ```gen_RV_matrix.sh``` (per-chromosome burden matrices and association test)
**Purpose:** For one chromosome of the internal dataset: annotate and filter variants, generate the internal and matching gnomAD rare variant burden matrices, and, once all 22 chromosomes of the dataset are complete, run the genome-wide iCF (controls) or iCF + gCF (cases) association test. The tool paths are given as arguments, so no paths need to be edited in the script header.
**Number of required input variables:** 16

| # | Variable name | Variable category | Variable description | Required input |
| ------ | ------ | ------ | ------ | ------ |
| 1 | ```indir``` | Directory & naming | full path to the directory containing the input binary plink files (```.bed```, ```.fam```, ```.bim```) | character string |
| 2 | ```outdir``` | Directory & naming | full path to the directory to where all output files will be directed; cases and controls can share one ```outdir```, as all outputs are named by dataset | character string |
| 3 | ```internal_dataset``` | Directory & naming | name of the binary plink files for one chromosome, including the ```chr<N>_``` prefix (e.g. **chr1_MyStudy_cases** for ```chr1_MyStudy_cases.bed/.bim/.fam```) | character string |
| 4 | ```gnomAD_MAF_threshold``` | Filter | upper-limit minor allele frequency threshold from **gnomAD** used to filter variants | single numeric value (e.g. **0.001**) |
| 5 | ```internal_MAF_threshold``` | Filter | upper-limit minor allele frequency threshold from your internal dataset used to filter variants | single numeric value (e.g. **0.01**) |
| 6 | ```FUNC_SCORE``` | Filter | pathogenicity score and lower-limit threshold used to select qualifying non-loss-of-function variants, or **SYN_0** for synonymous SNVs only | one ```SCORE_THRESHOLD``` token (e.g. **RovHer_0.15**, **MCAP_0.025**), or **SYN_0** |
| 7 | ```eth``` | Filter | ethnic group of the comparator gnomAD frequencies | **"nfe"**, **"afr"**, **"sas"**, **"eas"**, **"amr"**, **"asj"**, **"fin"** or **"mid"**, or a weighted mix (e.g. **"nfe90_afr10"**) whose weights add to 100 |
| 8 | ```coverage``` | Filter | conduct site-based intersection with gnomAD high-coverage coding regions | **"hcc"** for high-coverage coding, or **"rcc"** for regular-coverage coding. Use **"hcc"** with the supplied 20X exome resources. A matched regular-coverage reference is not provided. |
| 9 | ```chr``` | Miscellaneous | chromosome of ```internal_dataset``` | single integer from 1 to 22, without the ```chr``` prefix |
| 10 | ```adjust_type``` | Association test | type of adjustment applied to the gnomAD counts in the association test | **"iCFadjust"** for the controls (iCF only), or **"fulladjust"** for the cases (iCF, followed by gCF calculated from the case counts using gene bins defined by the controls) |
| 11 | ```ranking_file``` | Association test | control iCFadjust summary association file used to define the gene bins for gCF calculation | **NA** when ```adjust_type``` = iCFadjust; full path to the control file when ```adjust_type``` = fulladjust |
| 12 | ```syn_file``` | Association test | case SYN_0 summary association file, used to estimate the calibration variance (tau2) added to the case test statistics | **NA** for the controls and for the SYN_0 runs; full path to the case SYN_0 file for the cases with a pathogenicity ```FUNC_SCORE``` |
| 13 | ```path_to_rvexcaliber``` | Tool & resource path | full path to the cloned ```/RV-EXCALIBER_v21_exomes``` directory (see [Download](#download)) | character string (e.g. **/genetics/RV-EXCALIBER_v21_exomes**) |
| 14 | ```annovar``` | Tool & resource path | full path to the directory containing the ANNOVAR perl scripts; refGene, gnomad41_exome and dbnsfp42a must be in its humandb directory, or in the directory specified by `RVEX_ANNOVAR_HUMANDB` | character string (e.g. **/genetics/tools/annovar**) |
| 15 | ```plink``` | Tool & resource path | full path to the ```plink``` command-line executable | character string (e.g. **/genetics/tools/plink2**) |
| 16 | ```bedtools``` | Tool & resource path | full path to the ```intersectBed``` command-line executable in bedtools (version 2.25.0 or later); required for every run, as the difficult-region filter always uses it | character string (e.g. **/genetics/tools/bedtools2/bin/intersectBed**) |

### gnomAD exome ancestry frequencies

The external rarity filter includes the following nine
gnomAD v4.1 exome allele-frequency fields:

| Field | Genetic ancestry group |
| --- | --- |
| AF_nfe | Non-Finnish European |
| AF_afr | African / African American |
| AF_sas | South Asian |
| AF_eas | East Asian |
| AF_amr | Admixed American |
| AF_asj | Ashkenazi Jewish |
| AF_fin | Finnish |
| AF_mid | Middle Eastern |
| AF_remaining | Remaining individuals |

All nine external allele frequencies must be below the
specified gnomAD MAF threshold, and the internal allele
frequency must be below the internal MAF threshold.

The selected `eth` argument determines which ancestry
frequency, or weighted combination of ancestry frequencies,
is used to calculate the external expected burden.

`AF_remaining` contributes to the rarity filter but is not
an accepted standalone `eth` argument.

**Run order:** each dataset is run in 4 steps, and every step must be complete for all 22 chromosomes before the next one starts:

| Run | Dataset | ```FUNC_SCORE``` | ```adjust_type``` | ```ranking_file``` | ```syn_file``` |
| ------ | ------ | ------ | ------ | ------ | ------ |
| 1 | controls | SYN_0 | iCFadjust | NA | NA |
| 2 | cases | SYN_0 | fulladjust | control summary association file from run 1 | NA |
| 3 | controls | pathogenicity score (e.g. RovHer_0.15) | iCFadjust | NA | NA |
| 4 | cases | pathogenicity score (e.g. RovHer_0.15) | fulladjust | control summary association file from run 3 | case summary association file from run 2 |

The allele filter, genomic inflation and QQ plots are generated for run 4 only; run 4 also writes a second set of outputs with the tau2 calibration (named ```iCFgCFtau2adjust```).

**Execution script:** ```exec_gen_RV_matrix.clean.sh``` runs the 4 steps in this order for chromosomes 1-22, at most ```max_jobs``` chromosomes at a time, and builds the ```ranking_file``` and ```syn_file``` paths automatically. Fill in the variables in its **PREPARING THE SCRIPT** section (the 4 tool paths, the input directories and dataset names for cases and controls, ```outdir```, the filter variables and ```max_jobs```), then run:

```sh
nohup bash exec_gen_RV_matrix.clean.sh > exec_gen_RV_matrix.clean.log 2>&1 &
```

Per-chromosome logs are written to ```${outdir}/logs/```.



### Pathogenicity-score and LOFTEE filtering

RV-EXCALIBER Version 2.1 uses the `FUNC_SCORE` input to specify both the pathogenicity score and its lower-limit threshold. Use the format `SCORE_THRESHOLD`, for example `MCAP_0.025` or `REVEL_0.7`.

Supported pathogenicity scores are `MCAP`, `REVEL`, `PrimateAI3D`, `CADDphred`, and `RovHer`. `FUNC_SCORE` can also be set to `SYN_0` to select synonymous SNVs only (no pathogenicity score or loss-of-function variants are used).

The execution script uses `RovHer_0.15` for illustration. Any supported pathogenicity score can be specified through `FUNC_SCORE` using the `SCORE_THRESHOLD` format.


Threshold labels normally permit up to three significant
figures. The exome implementation also preserves the
explicitly supported thresholds `0.1501345`, `0.15013345`
and `0.1525085`.

Non-loss-of-function variants pass when they are classified as nonsynonymous SNVs and the selected pathogenicity score is greater than the specified threshold. Candidate loss-of-function variants (`splicing`, `stoploss`, `stopgain`, `frameshift_deletion`, and `frameshift_insertion`) pass only when `LOFTEE_annotation` is `HC` (high confidence); the pathogenicity score is not used for them. Low-confidence (`LC`) and unannotated (`.`) candidate loss-of-function variants do not pass. For internal variants, LOFTEE annotations are obtained from the corresponding chromosome-specific gnomAD annotation file.

## Preparing the RV-EXCALIBER scripts

### ANNOVAR databases

Install ANNOVAR and prepare the following GRCh38 databases in its humandb directory if they are not already installed. Replace the example path with your actual installation path.

```bash
annovar="/genetics/tools/annovar"

mkdir -p "$annovar/humandb"

for db in refGene gnomad41_exome dbnsfp42a; do
    perl "$annovar/annotate_variation.pl" -buildver hg38 -downdb -webfrom annovar "$db" "$annovar/humandb/"
done
```

### Normalized gnomAD v4.1 exome source VCFs

The exome implementation requires chromosome-specific
source VCFs with the following filename pattern:

`gnomad.renamed.autosomes.PASS.indelaligned.multiallelicbreak.exomes.v4.1.sites.chr<N>.vcf.bgz`

where `<N>` is the autosomal chromosome number, from 1 to 22.

These source files must contain the corresponding normalized
REF/ALT representations and all nine required ancestry
allele-frequency INFO fields.

Provide indexed source VCFs in a separate directory and
configure the following environment variables:

    export RVEX_EXOME_SOURCE_VCF_DIR="/genetics/gnomad_exome_source_vcfs"
    export RVEX_BCFTOOLS="/genetics/tools/bcftools"

If the ANNOVAR database directory differs from its default:

    export RVEX_ANNOVAR_HUMANDB="/genetics/annovar_databases/humandb"

### Preparing the source VCFs

Download the original chromosome-specific gnomAD v4.1 exome
sites VCFs and obtain the corresponding GRCh38 reference FASTA
and FASTA index.

The included preparation script performs PASS filtering,
removal of spanning deletion alleles, multiallelic splitting,
left alignment, chromosome renaming and VCF indexing.

Run from the repository root:

    bash scripts/shell/prepare_gnomad_exome_source_vcfs.sh \
        /genetics/gnomad_raw_vcfs \
        /genetics/reference/hg38.fa \
        /genetics/gnomad_exome_source_vcfs

All 22 autosomes are processed by default. Individual
chromosome numbers can optionally be supplied as additional
arguments.

The validation used BCFtools 1.14-25-gc304cb1 and
HTSlib 1.14-9-ge769401.

The GRCh38 FASTA used for validation had the following
SHA256 checksum:

`5be01555d98347fdb3714dc84c6f77c9d8bc774adcf32c6f7a8fa06f5baf5e51`

Reconstruction of chromosome 22 produced identical complete
variant records and identical values for all nine ancestry
allele-frequency fields when compared with the existing
reference VCF.

Raw, unprocessed gnomAD VCFs should not simply be renamed
to satisfy this filename pattern.

### Configure the execution script

Edit the PREPARING THE SCRIPT section of `exec_gen_RV_matrix.clean.sh`:

```bash
path_to_rvexcaliber="/genetics/RV-EXCALIBER_v21_exomes"
annovar="${RVEX_ANNOVAR_DIR:-/genetics/tools/annovar}"
plink="${RVEX_PLINK:-/genetics/tools/plink2}"
bedtools="${RVEX_INTERSECTBED:-/genetics/tools/bedtools2/bin/intersectBed}"

indir_controls="/genetics/inData/controls"
indir_cases="/genetics/inData/cases"

internal_dataset_controls="example_controls"
internal_dataset_cases="example_cases"

outdir="/genetics/outData"

gnomAD_MAF_threshold=0.001
internal_MAF_threshold=0.01
FUNC_SCORE="RovHer_0.15"
eth="nfe"
coverage="hcc"

max_jobs=8
```

Replace paths and dataset names, select appropriate filter settings and ancestry comparator, and set concurrency to suit available resources. Use separate output directories when repeating an analysis with a different `internal_MAF_threshold`, as this threshold is not included in the output file tag.

Ensure that the compressed difficult-region and GIAB resources, all 22 FILTER files, indexed source VCFs, and the required ANNOVAR databases are present.

The executor receives its tool paths as arguments; its header does not need editing.

## Running the RV-EXCALIBER scripts

After configuration, run the caller:

```bash
cd /genetics/RV-EXCALIBER_v21_exomes/scripts/shell

nohup bash exec_gen_RV_matrix.clean.sh > exec_gen_RV_matrix.clean.log 2>&1 &
```

The caller coordinates the four runs described in the input definitions. Each stage must complete for all 22 chromosomes before the next begins. Ranking and synonymous calibration file paths are supplied automatically.

Per-chromosome logs are saved under `${outdir}/logs/`.

## Expected outputs from the RV-EXCALIBER scripts

The pipeline generates variant annotations, filtered variant lists, internal and external rare-variant burden matrices, and gene-based association statistics. Intermediate analysis outputs from runs 1–3 are retained for quality control, reproducibility and downstream rare-variant genetic risk score analyses.

The association script provides the following outputs:

| Output identifier | Format | Description |
| --- | --- | --- |
| SummaryAssociations_allele_filter | TXT | Association results after the gnomAD allele-count filter |
| GenomicInflationFactor_allele_filter | TXT | Median and 95th-percentile genomic inflation diagnostics |
| QQPlot_allele_filter | PNG | Quantile-quantile plot |
| MountainPlot | PNG | Cumulative differences between observed and expected allele counts following iCF and iCF + gCF adjustment |
| tau2 | TXT | Estimated synonymous calibration variance (tau2), associated standard error, mean bias (mu), and calibration diagnostics |

The tau2-adjusted association file includes the observed and adjusted expected allele counts, odds ratio, log effect estimate, standard-error estimates, and P-values before and after tau2 calibration.

## A note on result interpretation
The genomic inflation factor (GIF) measures the calibration of the distribution of the observed P-values to a null uniform distribution of P-values. While GIF values closer to 1 are desired, the extent of the calibration is largely a function of sample size, variant filtering criteria, and the comparator gnomAD ethnicity.

Therefore, if your internal testing dataset has a small sample size (i.e. n < 500), is filtered against stringent gnomAD MAF and/or pathogenicity score and thresholds, or is assessed against a more genetically diverse ethnic group in gnomAD, then the RV-EXCALIBER rare variant association test will be inherently underpowered, which will result in deflation of the GIF.

## Release validation status

This repository contains the portable release candidate
for the GIAB-harmonized RV-EXCALIBER v2.1 exome 20X implementation.

The reference resources and calculation scripts have been
checked against the internal implementation, and script
syntax checks have been completed.

The portable source VCF preparation script has been
validated against the existing chromosome 22 reference.
Independent end-to-end validation of the complete portable
association workflow remains pending.

The availability of iCF and gCF calculation scripts does not
by itself establish successful calibration of a particular
testing or ranking dataset.

## Contact information
Any queries pertaining to the RV-EXCALIBER scripts or methodological framework can be addressed to either:
**Ricky Lali (lalir@mcmaster.ca)** or **Guillaume Paré (pareg@mcmaster.ca)**

## Citation

### _Nature Communications_
[Lali, R., Chong, M., Omidi, A. et al. Calibrated rare variant genetic risk scores for complex disease prediction using large exome sequence repositories. Nat Commun 12, 5852 (2021). https://doi.org/10.1038/s41467-021-26114-0](https://www.nature.com/articles/s41467-021-26114-0#citeas)

 ### Original software archive
 [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.5104893.svg)](https://doi.org/10.5281/zenodo.5104893)
