# Ecoli-AMR-Genome-Analysis
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24876568.svg)](https://doi.org/10.5281/zenodo.24876568)

Comparative screening of acquired antimicrobial resistance (AMR) genes and chromosomal point mutations in 10 public *Escherichia coli* genome assemblies from companion animals (dogs and cats) and poultry (chickens).

This is an independent, *in-silico*, descriptive project. It uses public data and database-based detection. It does not include phenotypic susceptibility testing, so no isolate is classified as resistant or susceptible.

## Research Question

Which known acquired AMR genes and point mutations are detected in selected *E. coli* assemblies from companion animals and poultry, and how do the detected profiles differ between the two groups?

## Dataset

Ten RefSeq `Complete Genome` assemblies (taxid 562), each from an independent BioProject. Selection was done from 6,090 RefSeq `Complete Genome` and `Chromosome` *E. coli* records.

| Sample | Host | Sample type | RefSeq accession | Country (year) |
| :--- | :--- | :--- | :--- | :--- |
| `EC01` | dog | clinical | `GCF_055901615.1` | Switzerland (2025) |
| `EC02` | dog | carriage | `GCF_055597325.1` | South Korea (2021) |
| `EC03` | dog | carriage | `GCF_056724875.1` | China (2022) |
| `EC04` | cat | clinical | `GCF_053169515.1` | Thailand (2020) |
| `EC05` | cat | clinical | `GCF_022699465.1` | Italy (2020) |
| `EC06` | chicken | clinical | `GCF_061140315.1` | USA (2020) |
| `EC07` | chicken | carriage | `GCF_058350685.1` | Lebanon (2018) |
| `EC08` | chicken | carriage | `GCF_056123305.1` | Pakistan (2024) |
| `EC09` | chicken | carriage | `GCF_055382605.1` | Japan (2024) |
| `EC10` | chicken | carriage | `GCF_039725815.1` | Italy (2017) |

Full metadata, including BioProject, BioSample, CheckM values, and access dates, is in `metadata/metadata_genomes.csv`. Genome FASTA files are not included in this repository. Download them from NCBI using the accessions above.

## Workflow

- **Metadata and selection:** NCBI Datasets v2, with inclusion and exclusion criteria applied (see `report/`).
- **Assembly quality:** QUAST v5.3.0 (Galaxy wrapper `5.3.0+galaxy3`), individual mode, no reference.
- **AMR detection:** NCBI AMRFinderPlus v4.2.7 (Galaxy wrapper `4.2.7+galaxy0`), database `2026-05-15.1`, with `--organism Escherichia`, `--ident_min -1`, `--coverage_min 0.5`, `--translation_table 11`, and `--plus` disabled.
- **Curation (`scripts/curate_amr.py`):** keep `Type == AMR`, classify acquired genes and point mutations by `Subtype`, flag partial hits, keep distinct duplicate copies in the curated table, and collapse to one call per gene per isolate in the presence/absence matrix.
- **Figures (`scripts/make_figures.py`):** Python 3.13.18, pandas 2.2.3, matplotlib 3.11.2.

Galaxy history used for the analysis: `bbd44e69cb8906b56552474e763542db` (UseGalaxy.org).

## Main Results

- **Assemblies:** 3 to 8 contigs, total length 5.00 to 5.43 Mb, GC 50.48% to 50.87%, no N's.
- **47 unique acquired AMR alleles** across nine antimicrobial classes.
- **Most common:** `blaTEM-1` and `tet(A)` (7 of 10 genomes each).
- **Mean unique acquired alleles per genome:** 12.4 (companion) and 11.4 (poultry). The difference is small and the groups are small (`n = 5` each), so this is descriptive only.
- **Carbapenemase genes** (`blaOXA-484`, `blaKPC-2`, `blaNDM-5`) were found only in companion animal genomes (4 of 5).
- **`mcr-1.1`** (2 of 5) and **`tet(X4)`** (1 of 5) were found only in poultry genomes.
- **`gyrA_S83L`** was the most common QRDR mutation (8 of 10).

## Repository Layout

```text
ecoli-amr-comparative-genomics/
├── README.md
├── LICENSE
├── requirements.txt
├── metadata/
│   └── metadata_genomes.csv
├── scripts/
│   ├── curate_amr.py
│   └── make_figures.py
├── results/
│   ├── quast/quast_summary.csv
│   ├── amr_curated.csv
│   ├── point_mutations.csv
│   ├── presence_absence_matrix.csv
│   ├── presence_absence_matrix_grouped.csv
│   └── acquired_gene_counts_summary.csv
├── amr_analysis/
│   └── raw_tool_outputs/        (EC01_amrfinder.tsv to EC10_amrfinder.tsv, unmodified)
├── figures/
│   ├── figure1_amr_genes_per_isolate.png
│   └── figure2_amr_heatmap.png
└── report/
    └── E_coli_AMR_Report.md
```

## Reproducing the Analysis

1. Download the 10 genomic FASTA files from NCBI using the accessions in `metadata/metadata_genomes.csv`. Rename them `EC01.fasta` to `EC10.fasta`.
2. Run QUAST on the 10 assemblies (Galaxy or local install), in individual mode without a reference.
3. Run AMRFinderPlus v4.2.7 on each nucleotide FASTA with the settings listed above, using database `2026-05-15.1`. Keep the raw TSV outputs unchanged in `amr_analysis/raw_tool_outputs/`.
4. Reproduce all curated CSVs, matrices, and 300 DPI figures from the raw TSV outputs locally:
   ```bash
   pip install -r requirements.txt
   python scripts/curate_amr.py
   python scripts/make_figures.py
   ```

Results may change with newer AMRFinderPlus database releases, so record the database version when you rerun the analysis.

## Limitations

- Only 10 genomes, so results are descriptive and cannot be generalised.
- Detection is genotypic. No phenotypic AST was performed.
- Sample types are unmatched between groups (companion: 3 clinical and 2 carriage; poultry: 1 clinical and 4 carriage).
- PlasmidFinder and MLST were not run.
- Two literature comparisons (Chanchaithong et al., 2025; Hiraoka Furuya et al., 2024) were assessed from abstracts only.

## Citation

If you use this analysis, cite the underlying tools and databases: NCBI Datasets, QUAST (Gurevich et al., 2013), AMRFinderPlus (Feldgarden et al., 2019), and CheckM (Parks et al., 2015). The full reference list is in `report/E_coli_AMR_Report.md`.

## License

This project is licensed under the [MIT License](LICENSE). Source NCBI RefSeq genome records remain subject to NCBI public data policies.

## Author

Ayush Kumar Kapsime, BVSc & AH Scholar, Faculty of Veterinary and Animal Sciences, Banaras Hindu University.
