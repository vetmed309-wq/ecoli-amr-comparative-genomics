# Comparative genomic analysis of antimicrobial resistance-associated genes in Escherichia coli assemblies from companion animals and poultry

Date: 2026-12-06

Tools: NCBI Datasets v2; QUAST v5.3.0 (5.3.0+galaxy3); NCBI AMRFinderPlus v4.2.7 (4.2.7+galaxy0, database 2026-05-15.1); Python 3.13.18 with pandas 2.2.3 and matplotlib 3.11.2

## Abstract

Escherichia coli is a common gut commensal and an opportunistic pathogen in humans, companion animals, and poultry, and it often carries mobile antimicrobial resistance (AMR) genes. This descriptive study screened 10 public NCBI RefSeq Complete Genome E. coli assemblies for acquired AMR genes and chromosomal resistance-associated point mutations. Five came from companion animals (three dogs, two cats) and five from poultry (chickens), each from a different BioProject. QUAST v5.3.0, run without a reference genome, showed that every assembly was contiguous: 3 to 8 contigs, total length 5.00 to 5.43 Mb, N50 4.77 to 5.18 Mb, GC content 50.48% to 50.87%, and no N's. AMRFinderPlus v4.2.7 (database 2026-05-15.1) was run with the same settings on every genome. After excluding 6 STRESS/BIOCIDE hits (qacL and qacEdelta1), 168 AMR-type annotations remained. These were 128 acquired gene hits, of which 2 were partial hits excluded from presence/absence counts, and 40 chromosomal point mutations. The 10 genomes carried 47 unique acquired AMR alleles across nine antimicrobial classes. blaTEM-1 and tet(A) were the most common, each in 7 of 10 genomes. aph(3'')-Ib, aph(6)-Id, sul2, mph(A), and mrx(A) were each found in 6 of 10, and floR and dfrA14 in 5 of 10. Companion animal genomes had a slightly higher mean number of unique acquired alleles than poultry genomes (12.4 vs 11.4). Carbapenemase genes (blaOXA-484, blaKPC-2, blaNDM-5) were found only in companion animal genomes (4 of 5), while mcr-1.1 (2 of 5) and tet(X4) (1 of 5) were found only in poultry. Quinolone resistance-determining region (QRDR) mutations were common, led by gyrA_S83L (8 of 10). The sample is small, is not matched by sample type, and rests on genotype alone, with no phenotypic susceptibility testing. For these reasons no isolate is called resistant or susceptible, and all comparisons are descriptive.

## 1. Introduction

Escherichia coli is a common gut commensal in humans and animals, and some strains cause disease in both. It is an important focus for antimicrobial resistance (AMR) research across hosts (de Sousa et al., 2025; Balasubramanian et al., 2026).

E. coli acquires resistance genes through horizontal gene transfer, which is mediated by mobile genetic elements (Hossen & Mascellino, 2026). Conjugative plasmids of the IncF, IncI, and IncX families carry clinically important determinants, including extended-spectrum β-lactamase (blaCTX-M), carbapenemase (blaNDM), quinolone (qnrS), and colistin (mcr-1) genes (Azour et al., 2026; Hossen & Mascellino, 2026). Transposons move resistance genes between plasmids and the chromosome, and integrons collect gene cassettes into multidrug-resistant arrays (Hossen & Mascellino, 2026). In some dominant clones, such as ST131, blaCTX-M-15 has also become integrated into the chromosome, which supports its vertical inheritance (Azour et al., 2026).

In poultry, a recent meta-analysis reported pooled resistance to at least one antibiotic of 76.96% and pooled multidrug resistance of 89.44%, with frequent tet, blaCTX-M, and mcr-1 genes (de Sousa et al., 2025). In companion dogs and cats, clinical E. coli isolates also show substantial multidrug resistance. In a South Korean monitoring study, 37.5% of dog isolates and 26.67% of cat isolates were multidrug resistant (Seo et al., 2025). Close household contact with people makes this a One Health concern (Balasubramanian et al., 2026). These studies differ in sampling design, geography, and testing methods, so their figures cannot be compared directly.

## 2. Aim and selection criteria

This study compares acquired AMR genes and chromosomal point mutations in E. coli genomes from companion animals (dogs and cats) and poultry (chickens). Assemblies were taken from NCBI RefSeq (taxid 562). Accession numbers and access dates were recorded in a metadata sheet (metadata_genomes.csv).

A genome was included if its host (dog, cat, or chicken) was clearly recorded in BioSample metadata. The assembly had to be at Complete Genome level, which all 10 selected assemblies met. The isolate had to come from a single host and be non-atypical, and it had to belong to an independent BioProject. NCBI-reported CheckM values had to show completeness above 98% and contamination below 2%. Genomes were excluded if the host or sample source was listed as "not reported" or if the sample was mixed or unclear.

The final dataset has 10 genomes: five companion animal genomes (3 dogs, 2 cats) and five poultry genomes (chickens). This sits within the planned range of 8 to 10 genomes, with 4 to 5 per group. Because the source studies differ in geography, isolation context, and sampling design, the comparison is descriptive. It does not test causal host effects.

## 3. Materials and methods

### 3.1 Genome selection, metadata, and retrieval

We queried the NCBI Datasets v2 API (dataset_report) for E. coli assemblies (taxid 562) on 2026-11-30. Of the 6,090 RefSeq Complete Genome and Chromosome E. coli assemblies scanned, 124 were dog, 25 cat, and 195 chicken non-atypical records. From these we selected 10 Complete Genome assemblies from 10 independent BioProjects in nine countries. The companion animal group is EC01 to EC03 (dogs) and EC04 to EC05 (cats). The poultry group is EC06 to EC10 (chickens).

The original NCBI BioSample host strings are kept in the host_ncbi_raw column. Standardised host labels (dog, cat, chicken) and the isolation context (sample_type: clinical or carriage) are in metadata_genomes.csv. CheckM completeness (98.35% to 99.37%) and contamination (0.44% to 1.64%) were taken from NCBI Datasets v2 metadata. That metadata reports CheckM v1.2.3 to v1.2.5 results using the E. coli species marker set (taxid 562) (Parks et al., 2015). We did not run CheckM ourselves. The full RefSeq genomic FASTA files (EC01.fasta to EC10.fasta, including chromosomal and plasmid contigs, 3 to 8 per genome) were downloaded on 2026-11-30 into data/raw_genomes/ and checked locally on 2026-12-02.

### 3.2 Assembly quality control

We evaluated the number of contigs, total length, largest contig, N50, L50, GC content, and N's per 100 kbp. The analysis ran on the UseGalaxy.org server (history bbd44e69cb8906b56552474e763542db) with QUAST v5.3.0 (Gurevich et al., 2013; Galaxy wrapper 5.3.0+galaxy3). We used individual assembly mode, no reference genome, and read mapping disabled. The run finished on 2026-12-03 (IST; 2026-12-02 UTC). The summary metrics are in results/quast/quast_summary.csv.

### 3.3 Detection of AMR genes and point mutations

We detected AMR genes and chromosomal point mutations in the complete nucleotide FASTA assemblies with NCBI AMRFinderPlus v4.2.7 (Feldgarden et al., 2019; Galaxy wrapper 4.2.7+galaxy0). The database version was 2026-05-15.1 (amrfinderplus_V4.2_2026-05-15.1), and the run finished on 2026-12-03 (IST; 2026-12-02 UTC). All 10 genomes used identical parameters: --nucleotide, --organism Escherichia, --ident_min -1.0 (curated, gene-specific identity thresholds), --coverage_min 0.5 (50% minimum alignment coverage), --translation_table 11, and --plus disabled. The raw reports (EC01_amrfinder.tsv to EC10_amrfinder.tsv) are unchanged in amr_analysis/raw_tool_outputs/.

### 3.4 Curation, matrix construction, and figures

We used Python 3.13.18, pandas 2.2.3, and matplotlib 3.11.2. The raw AMRFinderPlus output had 174 rows. We kept the 168 rows with Type equal to AMR and dropped 6 STRESS/BIOCIDE quaternary ammonium hits (qacL and qacEdelta1). Rows with Subtype AMR were classed as acquired genes, and rows with Subtype POINT or POINT_DISRUPT as point mutations. The chromosomal point mutations (40 rows) were also written to results/point_mutations.csv, and the curated table is in results/amr_curated.csv.

Two partial acquired hits were marked "partial hit" in the Notes column and left out of the binary matrix. They were blaTEM in EC03 (86.36% coverage) and catB3 in EC04 (70.00% coverage). Some genes appeared more than once in a genome on distinct contigs or plasmids, with non-overlapping coordinates. These copies were kept as separate rows in amr_curated.csv. Examples are tet(A) in EC02, blaTEM-1 and sul1 in EC04, and sul2, aph(3'')-Ib, aph(6)-Id, and floR in EC07. In the presence/absence matrix each gene counts once per isolate. The matrix (results/presence_absence_matrix.csv) has 47 acquired allele symbols across 10 isolates. Each cell is 1 if the gene was detected and 0 otherwise.

The alleles were grouped into nine antimicrobial classes in results/presence_absence_matrix_grouped.csv, with columns ordered dog, cat, chicken. We plotted Figure 1 (figures/figure1_amr_genes_per_isolate.png) and Figure 2 (figures/figure2_amr_heatmap.png) at 300 DPI. In Figure 2, aac(6')-Ib-cr5 sits in the aminoglycoside class with a footnote for its aminoglycoside and fluoroquinolone activity. erm(B) sits in the macrolide class with a footnote for macrolide-lincosamide-streptogramin B (MLS) activity. No phenotypic susceptibility testing was done, so isolates are described only by the genes and mutations detected.

## 4. Results

### 4.1 Assembly quality and metadata

All 10 assemblies met the inclusion thresholds. NCBI-reported CheckM completeness ranged from 98.35% to 99.37%, and contamination from 0.44% to 1.64% (Table 1). QUAST v5.3.0 found 3 to 8 contigs per genome, with total lengths from 5,002,775 to 5,431,156 bp. L50 was 1 in all 10 genomes, so the N50 equals the largest contig, which ranged from 4,771,841 to 5,175,777 bp. GC content ranged from 50.48% to 50.87%, and every genome had 0.00 N's per 100 kbp.

Companion animal isolates include three clinical samples (EC01, EC04, EC05) and two carriage samples (EC02, EC03). Poultry isolates include one clinical sample (EC06) and four carriage samples (EC07 to EC10).

Table 1. Metadata, NCBI-reported CheckM values, and QUAST v5.3.0 assembly metrics for the 10 E. coli Complete Genome assemblies.

| Sample ID | Group | Host (host_ncbi_raw) | Sample type (source) | Country (year) | RefSeq accession | BioProject | Contigs | Total length (bp) | N50 (bp) | GC (%) | CheckM completeness / contamination (%) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `EC01` | Companion | Dog (*Canis lupus familiaris*) | Clinical (urine) | Switzerland (2025) | `GCF_055901615.1` | `PRJNA1400415` | 4 | 5,314,014 | 5,015,987 | 50.61 | 98.54 / 1.64 |
| `EC02` | Companion | Dog (dog) | Carriage (rectal swab) | South Korea (2021) | `GCF_055597325.1` | `PRJNA1426955` | 8 | 5,034,199 | 4,771,841 | 50.63 | 99.37 / 0.58 |
| `EC03` | Companion | Dog (*Canis lupus familiaris*) | Carriage (anal swab) | China (2022) | `GCF_056724875.1` | `PRJNA1441856` | 4 | 5,002,775 | 4,816,405 | 50.87 | 98.35 / 0.44 |
| `EC04` | Companion | Cat (*Felis catus*) | Clinical (urine) | Thailand (2020) | `GCF_053169515.1` | `PRJNA847124` | 5 | 5,009,669 | 4,888,544 | 50.62 | 99.28 / 0.46 |
| `EC05` | Companion | Cat (*Felis catus*) | Clinical (liver) | Italy (2020) | `GCF_022699465.1` | `PRJNA816063` | 7 | 5,141,416 | 4,849,672 | 50.78 | 98.54 / 0.78 |
| `EC06` | Poultry | Chicken (*Gallus gallus*) | Clinical (pericarditis lesion swab) | USA (2020) | `GCF_061140315.1` | `PRJNA1520421` | 5 | 5,293,570 | 5,018,584 | 50.68 | 99.10 / 0.74 |
| `EC07` | Poultry | Chicken (*Gallus gallus*) | Carriage (feces) | Lebanon (2018) | `GCF_058350685.1` | `PRJNA1424553` | 6 | 5,371,361 | 5,012,591 | 50.55 | 98.77 / 0.44 |
| `EC08` | Poultry | Chicken (*Gallus gallus*) | Carriage (cloacal swab) | Pakistan (2024) | `GCF_056123305.1` | `PRJNA1433822` | 5 | 5,431,156 | 5,175,777 | 50.71 | 99.35 / 1.14 |
| `EC09` | Poultry | Chicken (*Gallus gallus*) | Carriage (broiler feces) | Japan (2024) | `GCF_055382605.1` | `PRJDB19974` | 5 | 5,346,784 | 5,098,687 | 50.48 | 99.13 / 0.69 |
| `EC10` | Poultry | Chicken (*Gallus gallus domesticus*) | Carriage (cloaca) | Italy (2017) | `GCF_039725815.1` | `PRJNA680234` | 3 | 5,234,915 | 4,989,356 | 50.48 | 99.27 / 1.31 |

Note: all assemblies had L50 of 1 and 0.00 N's per 100 kbp in QUAST v5.3.0. CheckM values are as reported in NCBI metadata (CheckM v1.2.3 to v1.2.5).

### 4.2 Acquired AMR gene burden

AMRFinderPlus detected 128 acquired gene hits across the 10 genomes. Of these, 126 are complete or near-complete hits and 2 are PARTIALX hits. The binary matrix contains 47 unique acquired alleles (results/presence_absence_matrix.csv). Unique acquired genes per isolate ranged from 8 to 19 in companion animals (mean 12.4) and from 5 to 17 in poultry (mean 11.4) (Table 2; Figure 1). By sample type, clinical isolates (n = 4: EC01, EC04, EC05, EC06) averaged 10.25 unique genes, with a range of 5 to 19. Carriage isolates (n = 6: EC02, EC03, EC07 to EC10) averaged 13.00, with a range of 8 to 17. The highest counts were in EC04 (cat, clinical urine, 19 genes) and EC08 (chicken, carriage cloacal swab, 17 genes). The lowest was EC06 (chicken, clinical pericarditis lesion swab, 5 genes).

Table 2. Per-isolate AMRFinderPlus summary and notable acquired determinants (EC01 to EC10).

| Sample ID | Group (host) | Sample type | Raw acquired hits | Unique acquired genes | Partial hits excluded | Point mutations | Notable acquired determinants detected |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| `EC01` | Companion (dog) | Clinical | 8 | 8 | 0 | 7 | `blaOXA-484`, `blaCMY-145`, `tet(B)`, `dfrA14`, `mph(A)`, `mrx(A)`, `erm(B)`, `qnrS1` |
| `EC02` | Companion (dog) | Carriage | 13 | 12 | 0 | 4 | `blaKPC-2`, `blaCTX-M-27`, `blaTEM-1`, `tet(A)`, `aph(3'')-Ib`, `aph(6)-Id`, `sul2`, `floR`, `dfrA14` |
| `EC03` | Companion (dog) | Carriage | 14 | 14 | 1 (`blaTEM`) | 1 | `blaCTX-M-55`, `blaTEM-1`, `tet(A)`, `floR`, `sul3`, `aadA1`, `aadA2`, `cmlA1`, `dfrA12`, `rmtB1`, `mph(A)`, `mrx(A)`, `erm(B)` |
| `EC04` | Companion (cat) | Clinical | 21 | 19 | 1 (`catB3`) | 6 | `blaNDM-5`, `blaCTX-M-15`, `blaCMY-2`, `blaOXA-1`, `blaTEM-1`, `aac(6')-Ib-cr5`, `aac(3)-IId`, `aadA2`, `aadA5`, `tet(B)`, `sul1`, `sul2`, `dfrA12`, `dfrA17`, `mph(A)`, `mrx(A)`, `ble` |
| `EC05` | Companion (cat) | Clinical | 9 | 9 | 0 | 7 | `blaNDM-5`, `aac(3)-IIe`, `tet(A)`, `aadA2`, `sul1`, `dfrA12`, `mph(A)`, `mrx(A)`, `ble` |
| `EC06` | Poultry (chicken) | Clinical | 5 | 5 | 0 | 2 | `dfrA5`, `tet(A)`, `sul1`, `aac(3)-VIa`, `aadA1` |
| `EC07` | Poultry (chicken) | Carriage | 18 | 14 | 0 | 4 | `blaCTX-M-55`, `blaTEM-1`, `tet(A)`, `tet(B)`, `aph(3')-Ia`, `aph(3'')-Ib`, `aph(6)-Id`, `sul2`, `floR`, `dfrA14`, `mph(A)`, `mrx(A)`, `fosA7.5`, `estT` |
| `EC08` | Poultry (chicken) | Carriage | 17 | 17 | 0 | 5 | `mcr-1.1`, `tet(X4)`, `blaCTX-M-15`, `blaTEM-1`, `blaTEM-176`, `blaTEM-215`, `tet(A)`, `aph(3')-Ia`, `aph(3'')-Ib`, `aph(6)-Id`, `sul1`, `sul2`, `floR`, `fosA4`, `dfrA12`, `mph(A)`, `mrx(A)` |
| `EC09` | Poultry (chicken) | Carriage | 8 | 8 | 0 | 2 | `mcr-1.1`, `blaCMY-2`, `blaTEM-1`, `qnrS1`, `dfrA14`, `sul2`, `aph(3'')-Ib`, `aph(6)-Id` |
| `EC10` | Poultry (chicken) | Carriage | 13 | 13 | 0 | 2 | `blaCTX-M-55`, `blaTEM-1`, `tet(A)`, `aac(3)-IIe`, `aadA1`, `aph(3')-Ia`, `aph(3'')-Ib`, `aph(6)-Id`, `sul2`, `sul3`, `floR`, `dfrA14`, `estX-3` |

Figure 1. Unique acquired AMR genes detected per E. coli genome (EC01 to EC10), excluding PARTIALX hits, intra-genome duplicate copies, and chromosomal point mutations. Dotted horizontal lines show group means (companion animals 12.4; poultry 11.4).

![Number of unique acquired AMR genes per isolate across companion animal and poultry E. coli genomes](../figures/figure1_amr_genes_per_isolate.png)

### 4.3 Distribution of acquired genes and host-associated patterns

The 47 unique acquired alleles fall into nine classes: beta-lactam (14), aminoglycoside (11), macrolide (5), trimethoprim (4), others (4), tetracycline (3), sulfonamide (3), phenicol (2), and quinolone (1) (Figure 2). The most common genes were blaTEM-1 (7 of 10: 3 companion, 4 poultry) and tet(A) (7 of 10: 3 companion, 4 poultry). Next came aph(3'')-Ib, aph(6)-Id, and sul2 (6 of 10 each: 2 companion, 4 poultry), then mph(A) and mrx(A) (6 of 10 each: 4 companion, 2 poultry), and floR and dfrA14 (5 of 10 each: 2 companion, 3 poultry).

Some determinants show a clear split by host. Carbapenemase genes were found in 4 of 5 companion genomes and none of the poultry genomes. blaOXA-484 was in EC01 (dog, Switzerland), blaKPC-2 in EC02 (dog, South Korea), and blaNDM-5 in EC04 (cat, Thailand) and EC05 (cat, Italy). The two feline isolates also carry ble, which confers bleomycin resistance. mcr-1.1 was found in EC08 (chicken, Pakistan) and EC09 (chicken, Japan), and tet(X4) in EC08. Neither gene was found in companion animals.

Extended-spectrum and AmpC β-lactamase genes occur in both groups. blaCTX-M-55 was found in EC03, EC07, and EC10 (3 of 10). blaCTX-M-15 was in EC04 and EC08 (2 of 10), and blaCTX-M-27 in EC02 (1 of 10). blaCMY-2 was in EC04 and EC09 (2 of 10), and blaCMY-145 in EC01 (1 of 10).

![Presence and absence heatmap of 47 unique acquired AMR genes, grouped by drug class and host](../figures/figure2_amr_heatmap.png)

Figure 2. Presence (1) and absence (0) of 47 unique acquired AMR alleles across 10 E. coli genomes, grouped into nine antimicrobial classes and ordered by host (dog, cat, chicken). Dark cells mark detected genes and light cells mark undetected genes. Footnotes cover the dual-class activity of aac(6')-Ib-cr5 and the MLS activity of erm(B).

### 4.4 Chromosomal point mutations

AMRFinderPlus reported 40 chromosomal point mutation annotations, representing 13 distinct mutation events (Table 3). Companion animals carried 1 to 7 per isolate, with 25 in total and a mean of 5.0. Poultry carried 2 to 5 per isolate, with 15 in total and a mean of 3.0.

QRDR mutations were the most frequent. gyrA_S83L was in 8 of 10 genomes (5 companion, 3 poultry). gyrA_D87N and parC_S80I were each in 6 of 10 (4 companion, 2 poultry). parE_S458A was in 4 of 10 (3 companion, 1 poultry). Three or four QRDR substitutions together (gyrA_S83L with gyrA_D87N and parC_S80I, with or without parE_S458A) occurred in 4 of 5 companion genomes (EC01, EC02, EC04, EC05) and 2 of 5 poultry genomes (EC07, EC08). EC06 has only gyrA_S83L. Outside the QRDRs, ftsI_N337NYRIN (a PBP3 insertion linked to altered β-lactam binding) appeared in 3 of 5 companion genomes (EC01, EC04, EC05). uhpT_E350Q (associated with fosfomycin) appeared in 3 of 5 poultry genomes (EC06, EC08, EC10).

Table 3. Chromosomal point mutations across the 10 E. coli genomes (results/point_mutations.csv).

| Mutation | Target or class | Companion (n = 5) | Poultry (n = 5) | Total (of 10) | Genomes carrying the mutation |
| :--- | :--- | :---: | :---: | :---: | :--- |
| `gyrA_S83L` | Quinolone (QRDR) | 5 | 3 | 8 | EC01 to EC08 |
| `gyrA_D87N` | Quinolone (QRDR) | 4 | 2 | 6 | EC01, EC02, EC04, EC05, EC07, EC08 |
| `parC_S80I` | Quinolone (QRDR) | 4 | 2 | 6 | EC01, EC02, EC04, EC05, EC07, EC08 |
| `parE_S458A` | Quinolone (QRDR) | 3 | 1 | 4 | EC01, EC04, EC05, EC08 |
| `ftsI_N337NYRIN` | Beta-lactam (PBP3) | 3 | 0 | 3 | EC01, EC04, EC05 |
| `uhpT_E350Q` | Fosfomycin | 0 | 3 | 3 | EC06, EC08, EC10 |
| `acrR_V29YfsTer44` | Efflux regulator (multidrug) | 2 | 0 | 2 | EC01, EC05 |
| `cirA_S90YfsTer15` | Cefiderocol and siderophore | 2 | 0 | 2 | EC01, EC05 |
| `cyaA_S352T` | Fosfomycin | 0 | 2 | 2 | EC09, EC10 |
| `cirA_W338Ter` | Cefiderocol and siderophore | 0 | 1 | 1 | EC09 |
| `nfsA_A190RfsTer66` | Nitrofuran | 1 | 0 | 1 | EC02 |
| `nfsA_R133S` | Nitrofuran | 0 | 1 | 1 | EC07 |
| `ompC_R195L` | Porin (beta-lactam) | 1 | 0 | 1 | EC04 |

## 5. Discussion

### 5.1 Comparison with published studies

Table 4 sets these results beside five recent whole-genome studies of companion animal and poultry E. coli. Three of the papers (Kürekci et al., 2025; Wang et al., 2025; Iriguchi et al., 2026) were checked against their full text. The other two (Chanchaithong et al., 2025; Hiraoka Furuya et al., 2024) are paywalled. Their entries come from PubMed abstracts, plus a ScienceDirect snippet for Chanchaithong et al. tools. Full-text checks for those two are still pending.

Table 4. Comparison with five recent WGS studies of companion animal and poultry E. coli.

| Study | Host (region) | Genomes | AMR tool | Main AMR genes found | Comparison with present results | Verification basis |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| Chanchaithong et al. (2025), *Vet Microbiol*, 301, 110338; PMID 39724788 | Dogs and cats with extraintestinal infections (Thailand) | 16 blaNDM-5-producing E. coli | NCBI AMRFinderPlus v3.11, ResFinder v4.5.0, CARD v3.2.9 | blaNDM-5 on IncF and IncX3 plasmids, in class 1 integron arrays dfrA17-aadA5-qacEΔ1-sul1 or dfrA12-aadA2-qacEΔ1-sul1 | Shows a gene combination similar to the feline isolates EC04 (Thailand) and EC05 (Italy). Both carry blaNDM-5 with dfrA12, aadA2, and sul1. EC04 also has dfrA17 and aadA5. Both also carry qacEdelta1, which we excluded as a STRESS hit. | PubMed abstract and ScienceDirect snippet (full text pending) |
| Hiraoka Furuya et al. (2024), *Vet Microbiol*, 298, 110220; PMID 39208596 | Diseased dogs and cats (Japan) | 96 CTX-resistant E. coli (51 dog, 45 cat) | Not named in abstract | blaCTX-M-27 (dogs 21.6%, cats 22.2%), blaCTX-M-14, blaCTX-M-15. Predominant IncF plasmid-borne genes included aadA5, aph(6)-Id, aph(3'')-Ib, sul1, sul2, tet(A), dfrA17, and mph(A). mdf(A) was in all isolates. Most isolates had double gyrA and parC mutations. No blaOXA-48, blaNDM, or blaIMP. | Matches our companion isolates for blaCTX-M-27 (EC02) and blaCTX-M-15 (EC04). Shared aph, sul, tet(A), and mph(A) genes. Multi-locus gyrA and parC mutations appear in EC01, EC02, EC04, and EC05. Unlike this cohort, 4 of our 5 companion genomes carried carbapenemases. | PubMed abstract (full text pending) |
| Kürekci et al. (2025), *Poult Sci*, 104(2), 104707; PMID 39721263; PMCID PMC11732488 | Healthy chickens and chicken or red meat (Türkiye) | 49 tet(X4) PCR-positive E. coli; 48 analysed by WGS after one QC exclusion | ResFinder (CGE), PlasmidFinder, MLST | tet(X4) was co-carried in the 48 WGS isolates with aadA2 (48), floR (48), tet(A) (48), blaTEM-1 (47), sul2 (47), dfrA12 (46), sul3 (46), qnrS1 (46), lnu(F) (46), aph(3'')-Ib (45), and aph(6)-Id (45). In 47 isolates tet(X4) was on an IncX1 plasmid and was transferable by conjugation. | Similar to poultry genome EC08 (chicken cloacal swab, Pakistan), which carries tet(X4) with floR, tet(A), aph(3'')-Ib, aph(6)-Id, sul2, dfrA12, and blaTEM-1. | Full text verified (PMC11732488); IncX1 detail checked in full text |
| Wang et al. (2025), *Antibiotics*, 14(1), 95; PMID 39858380; PMCID PMC11761920 | Clinical livestock and poultry (Shandong, China) | 158 clinical E. coli (75 livestock, 83 poultry) | ResFinder (CGE), PlasmidFinder, VirulenceFinder | blaTEM (69.62%), blaCTX-M (50.63%), blaOXA (19.62%), mcr-1.1 or mcr-3.24 (23.42%, found in both poultry and livestock), blaNDM-5 (2.53%, four chicken isolates), tet(X4) (1.90%, three pig isolates). A sequenced mcr-1.1 plasmid carried blaTEM-1B, sul2, aph(3'')-Ib, aph(6)-Id, tet(A), mph(A), and floR. | Consistent with poultry genomes EC08 and EC09, which carry mcr-1.1 with blaTEM-1, sul2, aph(3'')-Ib, aph(6)-Id, and floR (EC08). blaTEM-1 and tet(A) were each in 4 of 5 chicken genomes, and together in 3 of 5 (EC07, EC08, EC10). The paper reports higher phenotypic resistance rates in poultry isolates than in livestock for eight drugs. | Full text verified (PMC11761920) |
| Iriguchi et al. (2026), *One Health*, 23, 101646; PMID 43041806; PMCID PMC13771709 | Humans, cattle, poultry, and pigeons (Kolkata, India) | 255 non-redundant commensal E. coli (47 poultry) | NCBI AMRFinderPlus v4.0.22 | Genotypic MDR in 91.5% of poultry isolates (mean 6.0 ARGs per isolate). In poultry-derived isolates, tet(A), qnrS13, sul3, sul2, dfrA14, blaTEM-1, aph(3')-Ia, and aadA1 had high model attribution scores (above 50%). QRDR mutations were found in 53.2% of poultry and 98.6% of human isolates. | Uses AMRFinderPlus v4.0.22, an earlier version of the tool used here (v4.2.7). The genes with high attribution scores in poultry (tet(A), blaTEM-1, sul2, dfrA14, aph(3')-Ia, aadA1) match our chicken isolates. Poultry QRDR mutations, including a single gyrA S83L in EC06, fit their lower poultry QRDR burden. | Full text verified (PMC13771709) |

### 5.2 Interpretation

1. Shared legacy genes. blaTEM-1 (7 of 10), tet(A) (7 of 10), sul2 (6 of 10), aph(3'')-Ib and aph(6)-Id (6 of 10 each), mph(A) and mrx(A) (6 of 10 each), and floR and dfrA14 (5 of 10 each) form the most common acquired set in both groups. They confer resistance to older antimicrobial classes that are widely used in veterinary medicine and animal production: aminopenicillins, tetracyclines, sulfonamides, aminoglycosides, macrolides, phenicols, and trimethoprim. These genes often sit on the same mobile elements, which can select for several drug classes at once.

2. Last-resort determinants and companion carbapenemases. In poultry, mcr-1.1 (EC08, EC09) and tet(X4) (EC08) were found only in chicken genomes. Polymyxins and tigecycline are last-resort treatments for multidrug-resistant Gram-negative infections in humans. Finding these mobile genes in food-producing animals raises food-chain and farm-level One Health concerns. Past antimicrobial use may be a factor, but this study did not collect usage data. Carbapenemase genes (blaOXA-484 in EC01, blaKPC-2 in EC02, blaNDM-5 in EC04 and EC05) were found only in companion animal genomes, in 4 of 5. Carbapenemase carriage in dogs and cats with extraintestinal infections has been described (Chanchaithong et al., 2025). That supports closer One Health surveillance of companion animals, which live in close contact with their owners.

3. Group comparison. Companion animal genomes had a slightly higher mean number of unique acquired alleles (12.4, range 8 to 19) than poultry genomes (11.4, range 5 to 17). Sample type does not explain this. Clinical isolates averaged 10.25 and carriage isolates 13.00, so the clinical and carriage split does not track gene richness here. With five genomes per group and a wide spread within each group, the difference cannot support a firm conclusion.

4. QRDR mutations. gyrA_S83L (8 of 10), gyrA_D87N (6 of 10), parC_S80I (6 of 10), and parE_S458A (4 of 10) were common in both groups. Stepwise accumulation of gyrA and parC substitutions, with parE in some cases, is classically linked to higher fluoroquinolone MICs in E. coli. Three or four such substitutions appeared in 4 of 5 companion genomes (EC01, EC02, EC04, EC05) and in 2 of 5 poultry genomes (EC07, EC08). EC06 has only one. This pattern could reflect antimicrobial use in each sector, but usage data were not analysed here.

## 6. Limitations

1. Sample size. Five companion genomes (3 dogs, 2 cats) and five poultry genomes, drawn from nine countries over several years, cannot represent species-wide or regional AMR prevalence. All comparisons are descriptive.
2. Genotype only. AMRFinderPlus predicts resistance genes and mutations in silico. Without broth microdilution or disk diffusion testing, isolates cannot be called phenotypically resistant or susceptible. Gene expression levels are unknown.
3. Unmatched sample types. Companion isolates were 3 clinical and 2 carriage, while poultry isolates were 1 clinical and 4 carriage. Because the groups are not matched, the cross-host comparison stays observational. Clinical isolates here did not show higher gene richness (10.25 vs 13.00).
4. Allele-level naming and exclusions. Keeping 47 exact allele symbols keeps useful distinctions, such as the carbapenemase blaOXA-484 versus the narrow-spectrum blaOXA-1. It also makes gene-family summaries harder. Dropping PARTIALX hits (blaTEM in EC03, catB3 in EC04) and STRESS/BIOCIDE hits (qacL, qacEdelta1) from the binary counts gives a conservative count of incomplete or disinfectant-associated loci.
5. No plasmid or MLST typing. PlasmidFinder and MLST were not part of this workflow. Plasmid versus chromosomal location and sequence type were therefore not determined, so claims about clones such as ST131 or ST410 are not tested here.
6. Two of the five literature comparisons rest on abstracts only.

## 7. Conclusion

Across 10 complete E. coli assemblies from companion animals and poultry, acquired gene richness was high and similar between the two groups (mean 12.4 and 11.4 unique alleles). Common legacy genes (blaTEM-1, tet(A), aph(3'')-Ib, aph(6)-Id, sul2, mph(A), mrx(A), floR, dfrA14) and frequent QRDR mutations (gyrA_S83L, gyrA_D87N, parC_S80I) were present in both groups. The last-resort determinants separated by host. Carbapenemases (blaOXA-484, blaKPC-2, blaNDM-5) were found only in companion animal genomes (4 of 5), while mcr-1.1 (2 of 5 genomes) and tet(X4) (1 of 5) were found only in poultry. With 10 genomes and no phenotypic testing, these results are descriptive. They point to different One Health resistance profiles in companion and food-animal E. coli, which would need larger, phenotype-linked studies to confirm.

## 8. Data availability

NCBI RefSeq genomes (EC01 to EC10): GCF_055901615.1, GCF_055597325.1, GCF_056724875.1, GCF_053169515.1, GCF_022699465.1, GCF_061140315.1, GCF_058350685.1, GCF_056123305.1, GCF_055382605.1, GCF_039725815.1. Metadata are in metadata_genomes.csv.

Galaxy history: UseGalaxy.org history bbd44e69cb8906b56552474e763542db, with QUAST v5.3.0 (5.3.0+galaxy3) and AMRFinderPlus v4.2.7 (4.2.7+galaxy0, database 2026-05-15.1).

Workspace outputs: results/amr_curated.csv, results/point_mutations.csv, results/presence_absence_matrix.csv, results/presence_absence_matrix_grouped.csv, results/acquired_gene_counts_summary.csv, results/quast/quast_summary.csv, the figure-generation code, and 300 DPI figures (figures/figure1_amr_genes_per_isolate.png, figures/figure2_amr_heatmap.png).

## References

1. Azour, A., Matar, G. M., & Bilen, M. (2026). Plasmid-driven resistome diversity in 9700 Escherichia coli genomes across phylogroups and sequence types. *Antibiotics*, 15(3), 287. https://doi.org/10.3390/antibiotics15030287
2. Balasubramanian, B., Shanmugam, S., & Kim, I. H. (2026). Companion dogs and cats as key reservoirs of antimicrobial resistance: Evidence and One Health implications. *Antibiotics*, 15(5), 515. https://doi.org/10.3390/antibiotics15050515
3. Chanchaithong, P., Sroithongkham, P., Leelapsawas, C., Pinpimai, K., Yindee, J., Collaud, A., & Perreten, V. (2025). NDM-5-plasmid diversity in multiple international high-risk Escherichia coli clones associated with canine and feline extraintestinal infections. *Veterinary Microbiology*, 301, 110338. https://doi.org/10.1016/j.vetmic.2024.110338
4. de Sousa, D. L. C., Limeira, C. H., Casella, T., de Araújo, H. G., de Aquino, V. V. F., Neto, D. A., de Souto Sobrinho, J. D., de Azevedo, S. S., & Santos, C. S. A. B. (2025). Pooled prevalence of Escherichia coli phenotypic and genotypic antimicrobial resistance profiles in poultry: Systematic review and meta-analysis. *Brazilian Journal of Microbiology*, 56(1), 693-707. https://doi.org/10.1007/s42770-024-01560-2
5. Feldgarden, M., Brover, V., Haft, D. H., Prasad, A. B., Slotta, D. J., Tolstoy, I., Tyson, G. H., Zhao, S., Hsu, C.-H., McDermott, P. F., Tadesse, D. A., Morales, C., Simmons, M., Tillman, G., Wasilenko, J., Folster, J. P., & Klimke, W. (2019). Validating the AMRFinder tool and resistance gene database by using antimicrobial resistance genotype-phenotype correlations in a collection of isolates. *Antimicrobial Agents and Chemotherapy*, 63(11), e00483-19. https://doi.org/10.1128/AAC.00483-19
6. Gurevich, A., Saveliev, V., Vyahhi, N., & Tesler, G. (2013). QUAST: Quality assessment tool for genome assemblies. *Bioinformatics*, 29(8), 1072-1075. https://doi.org/10.1093/bioinformatics/btt086
7. Hiraoka Furuya, Y., Abo, H., Matsuda, M., Harada, S., Kumakawa, M., Shirakawa, T., Ozawa, M., Kawanishi, M., Sekiguchi, H., & Shimazaki, Y. (2024). Genomic characterization of third-generation cephalosporin-resistant Escherichia coli strains isolated from diseased dogs and cats: Report from Japanese Veterinary Antimicrobial Resistance Monitoring. *Veterinary Microbiology*, 298, 110220. https://doi.org/10.1016/j.vetmic.2024.110220
8. Hossen, N., & Mascellino, M. T. (2026). Molecular insights into antimicrobial resistance in human bacterial pathogens: Mechanisms, resistance genes, and translational diagnostic applications. *Frontiers in Microbiology*, 17, 1842688. https://doi.org/10.3389/fmicb.2026.1842688
9. Iriguchi, S., Chowdhury, G., Deb, A. K., Hoshiko, Y., Kitahara, K., Ghosh, D., Okuno, M., Ohno, A., Yamamoto, T., Miyoshi, S.-I., Das, S., Mukhopadhyay, A. K., & Ogura, Y. (2026). Host-specific antimicrobial selection shapes antimicrobial resistance in commensal Escherichia coli: A genome-based One Health study in Kolkata, India. *One Health*, 23, 101646. https://doi.org/10.1016/j.onehlt.2026.101646
10. Kürekci, C., Lu, X., Sahin, S., Celil, B. G., Soyer, Y., Yeniköylü, F., Wang, Z., & Li, R. (2025). Detection and whole-genome analysis of tigecycline resistant Escherichia coli in poultry and meat samples in Türkiye. *Poultry Science*, 104(2), 104707. https://doi.org/10.1016/j.psj.2024.104707
11. Parks, D. H., Imelfort, M., Skennerton, C. T., Hugenholtz, P., & Tyson, G. W. (2015). CheckM: Assessing the quality of microbial genomes recovered from isolates, single cells, and metagenomes. *Genome Research*, 25(7), 1043-1055. https://doi.org/10.1101/gr.186072.114
12. Seo, Y.-R., Choi, S.-Y., Kim, S., Kang, K.-S., Ro, C.-S., & Hyeon, J.-Y. (2025). Antimicrobial resistance profiles of Staphylococcus spp. and Escherichia coli isolated from dogs and cats in Seoul, South Korea during 2021-2023. *Frontiers in Veterinary Science*, 12, 1563780. https://doi.org/10.3389/fvets.2025.1563780
13. Wang, M., Wu, S., Wang, Y., Chen, F., Shen, Z., & Lan, Z. (2025). Antimicrobial resistance genes in clinical Escherichia coli strains from livestock and poultry in Shandong Province, China during 2015-2020. *Antibiotics*, 14(1), 95. https://doi.org/10.3390/antibiotics14010095
