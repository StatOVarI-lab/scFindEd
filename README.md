[![Stable Version - v0.2.0](https://img.shields.io/badge/stable_version-v0.2.0-blue?logo=github)](https://github.com/StatOVarI-lab/scFindEd/releases/tag/v0.2.0)
[![Dev Version - v0.3.0](https://img.shields.io/badge/dev_version-v0.3.0-blue?logo=github)](https://github.com/StatOVarI-lab/scFindEd/tree/dev)
[![scFindEd-nf](https://img.shields.io/badge/scFindEd--nf-v0.2.0-purple?logo=github)](https://github.com/StatOVarI-lab/scFindEd-nf)

[![Documentation](https://img.shields.io/badge/documentation-white?logo=googledocs)](https://github.com/StatOVarI-lab/scFindEd/blob/main/vignettes/primary-vignette.Rmd)

## Overview 

*A toolkit for identity barcode extraction and genotyping of single-cell-based base editing experiments.* 

`scFindEd` provides a suite of functions that form a pipeline for barcoding and genotyping paired-end amplicon sequencing data. It is the complementary R package for `scFindEd-nf` - the upstream processing pipeline that aligns the raw sequencing reads and transforms the data ready for `scFindEd` analysis. There are three primary purposes that `scFindEd` serves, each forming a dedicated branch of the package. 

1. Barcode Extraction - based upon experiment summary data and pre-processed identity amplicon sequencing reads, each reads identity barcodes are extracted and used to assign each droplet barcode its identity barcode as a 'barcode system'. 
2. Genotyping - again based upon experiment summary data and all remaining pre-processed sequencing reads, each read is analysed for consistent variations from the reference. and ultimately each droplet barcode is assigned a genotype for each possible amplicon. Genotyping has been made agnostic to Barcode Extraction, meaning `scFindEd` can be used to genotype single-cell paired-end sequencing experiments that do not use a lineage tracing barcode system. 
3. Synthetic Experiment Generation - in order to validate the performance of `scFindEd`, a synthetic data generation pipeline has been implemented. The synthetic experiment generated is tailor-made to be run through `scFindEd-nf` pre-processing, and generates a complete ground-truth table for validating both identity barcode assignment and genotyping.

Users of `scFindEd` may also opt for several quality-control plots to be produced throughout the analysis pipeline. Examples of these may be found in `/plots/`.

Key experimental methodologies that `scFindEd` has been developed as an accompaniment for include both scSNV-seq $^{[1]}$ and Saturation-seq $^{[2]}$.

## Installation 

Please note, `scFindEd` remains in active development and is not yet public.

### For developers working locally: 

In order to work with this repository locally, click ![Code Dropdown](https://img.shields.io/badge/%3C%3E_code-green) at the top of this page and select `Download ZIP`. 

`scFindEd` then relies on the `devtools` and `usethis` packages for installation and setup.  

``` 
install.packages("devtools")
library(devtools)

devtools::install()
library(scFindEd)

# To learn more about an exported function
help("function_name")
```

### For developers working on a Compute Farm:

Alternatively, you may choose to clone the repository to your terminal or a compute farm:

```
git clone https://github.com/StatOVarI-lab/scFindEd.git
cd scFindEd
```

### Dependencies
Please see below for a complete list of `scFindEd` package dependencies. This information can also be found in `DESCRIPTION`.

```
CRAN-based:
- cli
- dplyr
- data.table
- ggplot2
- patchwork
- purrr
- readr
- rlang
- scales
- stringdist
- stringi
- stringr
- tibble
- tidyr
- truncnorm

Bioconductor-based:
- Biostrings
- cigarillo
- IRanges
- S4Vectors
```

## scFindEd Workflow

A vignette that walks through the application of each subsequent function in the Barcode Extraction $\rightarrow$ Genotyping pipeline can be found in `/vignettes/primary-vignette.Rmd`.

```
scFindEd
1. Barcode Extraction                   2. Genotyping  
├── extract_identity_barcode_info()     ├── summarise_variants()
├── evaluate_optimal_barcode_flanks()   ├── identify_true_mutations()
├── process_identity_barcodes()         ├── strip_mutations() # Optional
├── identify_whitelisted_barocdes()     ├── plot_variant_summary()
└── assign_identity_barcodes()          ├── genotype_cells() # Under development
                                        ├── call_identity_barcodes() # Under development
                                        └── identify_frameshift_indels() # Under development

3. Synthetic Data Generation
└── generate_synthetic_experiment()
```

## Getting Started

A complete walkthrough of `scFindEd` pipeline is detailed in our linked [vignette](https://github.com/StatOVarI-lab/scFindEd/blob/main/vignettes/primary-vignette.Rmd). If you are unsure where to start, we recommend reading through the linked documentation.

## Data Structure

In order for `scFindEd` to access both input data files as well as the intermediary files that `scFindEd` produces, we advise creating a directory such as the below, and instructing all functions to use this directory with both `source_dir` and `output_dir`.

```
data/ 
  ├── fragment_mutations/ 
  │     ├── {sample_name}_{AmpID}_fragment_mutations.tsv.gz
  │     ├── {sample_name}_{AmpID}_fragment_mutations.tsv.gz
  │     ├── ...
  │     ├── {sample_name}_{AmpID}_fragment_mutations.tsv.gz
  │     └── {sample_name}_{AmpID}_fragment_mutations.tsv.gz
  │
  ├── {sample_name}_{identity_AmpID}_reads.tsv.gz 
  │
  ├── {panel_ID}_design_summary_joined.csv
  │
  ├── ref_amplicons_sorted.fa
  │
  ├── {BC1_whitelist_file_name}
  ├── {BC2_whitelist_file_name}
  ├── {BC3_whitelist_file_name}
  └── ... # etc. for however many barcodes are in your identity barcode system
```

All files except for `BC1_whitelist_file_name`, `BC2_whitelist_file_name` etc. should be produced by [![scFindEd-nf](https://img.shields.io/badge/scFindEd--nf-v.0.1.0-purple?logo=github)](https://github.com/StatOVarI-lab/scFindEd-nf), and therefore should have standardised data structure. `BC1_whitelist_file_name`, `BC2_whitelist_file_name` etc. should be `.csv` files with the following structures:

```
{BC1_whitelist_file_name} e.g. "75K_barcode.csv"

identity_barcode_1A
identity_barcode_1B
identity_barcode_1C
identity_barcode_1D
...


{BC2_whitelist_file_name} e.g. "BC2_whitelist_barcodes.csv"

identity_barcode_2A
identity_barcode_2B
identity_barcode_2C
identity_barcode_2D
...
```

## Development Notes 

This package is currently under active development; the licence is pending and will be added soon. 

When adding new code: 
- Run `devtools::document()` to update documentation and NAMESPACE. 
- Run `devtools::load_all()` to test interactively. 
- Run `usethis::use_package("package_name")` to add a new package dependency.
- Run `usethis::use_test("function_name")` to add new tests. 
- Run `devtools::check()` to run all checks before committing.

Please feel free to suggest changes or point out bugs using GitHub's [Issues](https://github.com/StatOVarI-lab/scFindEd/issues) system, and we will aim to address them where possible.

### AI-Assisted Development

Generative AI tools, such as Google Gemini, Claude Sonnet 5.5 and Claude Opus 5.5, have been used during development of this project. In particular, AI models have assisted in acquiring efficiency gains, such as in `summarise_variants()`, and technical structuring of complex code, such as in `plot_variant_summary()`. All code included in the repository has been reviewed and validated by human contributors.

For future pull requests containing AI-assisted or AI-generated code, contributors should disclose the use of AI in the pull request description and confirm that the submitted code has been human-reviewed and appropriately tested. Commit-level AI attribution is not required unless contributors wish to include it.

By submitting a pull request, contributors are understood to take responsibility for the code they submit, including any AI-assisted content.

### Contributions

We want to thank each of the below authors who have contributed code, and time, to the project:
- Miles Rowbottom (https://github.com/m-row1709).
- Ruxandra Neatu (https://github.com/NeatuR).
- Jamie Billington (https://github.com/jamieb63).
- Magdalena Strauss (https://github.com/magStra), whose Saturation-seq software developed for NRF2 analysis laid the groundwork for several aspects of the scFindEd codebase, and thus has notable methods overlap $^{[3]}$. 

## Key Terms

| Term | Definition |
| :--- | :--- |
| **Droplet / Cell Barcode** | An identifier that associates each FASTQ sequencing read with a specific droplet. Assigned to FASTQ reads during [scFindEd-nf](https://github.com/StatOVarI-lab/scFindEd-nf). |
| **Identity Barcode** | An inserted, lineage-tracing barcode. This term covers a range of barcode types, including UTR barcodes and pegRNAs. |
| **Barcode System** | A look-up table generated by `scFindEd` that links each droplet / cell barcode with its extracted identity barcode combination. |
| **AmpID** | A unique identifier for each sequenced amplicon. |
| **Identity Amplicon / AmpID** | The unique identifier for each amplicon that contains an inserted identity barcode. |
| **Fragment Mutation(s)** | Reads on edited amplicons that have been processed by [scFindEd-nf](https://github.com/StatOVarI-lab/scFindEd-nf). |
| **Barcode Whitelist** | A list of all known barcodes that could have been inserted as an identity barcode (*optional*). |

## References
$^{[1]}$ Cooper SE, Coelho MA, Strauss ME, Gontarczyk AM, Wu Q, Garnett MJ, Marioni JC, Bassett AR. scSNV-seq: high-throughput phenotyping of single nucleotide variants by coupled single-cell genotyping and transcriptomics. Genome Biol. 2024 Jan 15;25(1):20. doi: 10.1186/s13059-024-03169-y.

$^{[2]}$ Strauss ME, Waters AJ, Robertson H, Brendler-Spaeth T, Gontarczyk A, Gupta P, Kataria S, Gitterman D, Ntereke T, Wells L, Billington J, Bassett A, Cooper SE, Adams DJ. Saturation-seq integrates single-cell saturation genome editing and RNA-seq to quantify _NFE2L2_ (NRF2) variant effects. bioRxiv. 2026 Jul. doi: 10.64898/2026.06.30.735631.

$^{[3]}$ Strauss ME. Saturation-seq. GitHub. 2026 Jun. URL: https://github.com/StatOVarI-lab/Saturation-seq.

