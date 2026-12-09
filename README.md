# Breast Milk Urea

This study investigates the dynamics, regulation, and biological significance of breast milk urea across lactation. By integrating human and animal studies, molecular analyses, and microbiome profiling, we identify a maternal nitrogen axis linking mammary gland metabolism and breast milk composition to infant gut microbiome development.

**Preprint:** [bioRxiv](https://www.biorxiv.org/content/10.64898/2026.09.28.755206v2)

## Repository structure

This repository contains the R and Python code used for data analysis and visualization, organized into two main directories:

- **Main Text Code** – code for the Manuscript Figures.
- **Extended Data Code** – code for the Extended Data Figures.

Each directory contains individual figure folders with panel-specific analysis and visualization code.

## Data availability

All newly generated sequencing data and associated metadata are publicly available under [NCBI BioProject PRJNA1565446](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1565446).

All sequencing reads (n = 468) are accessible through [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra/PRJNA1565446). Direct links to the individual datasets are provided below:

- **Murine mammary tissue bulk RNA-seq (n = 38):** [GEO GSE355518](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE355518) and [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra/?term=PRJNA1565446+AND+%22Mus+musculus%22%5Borgn%5D).
- **Murine maternal stool 16S rRNA gene sequencing (n = 92):** [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra/?term=PRJNA1565446+AND+%22mouse+gut+metagenome%22%5Borgn%5D).
- **NJKS maternal and infant stool 16S rRNA gene sequencing (n = 237):** [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra/?term=PRJNA1565446+AND+%22human+gut+metagenome%22%5Borgn%5D).
- **NJKS maternal milk 16S rRNA gene sequencing (n = 63):** [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra/?term=PRJNA1565446+AND+%22human+milk+metagenome%22%5Borgn%5D+NOT+%28SRX36313592+OR+SRX36313591%29).
- **USA-1 milk shotgun metagenomic sequencing (n = 38):** [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra/?term=PRJNA1565446+AND+%28%22metagenome%22%5Borgn%5D+OR+SRX36313592+OR+SRX36313591%29).

Sample counts (n) refer to the deposited sequencing records. **Note:** The abstract displayed in NCBI SRA contains formatting errors, including incorrectly displayed units. For accurate experimental details and replication of sample processing and sequencing procedures, please refer to the Methods section of the published manuscript.

Accession numbers for previously published datasets are provided in the manuscript's Data Availability statement. The corresponding sample IDs and/or BioSample accession numbers are provided in the relevant Source Data files, enabling the identification of individual samples analyzed in this study.

Source Data files containing the underlying data and statistical results for the Main and Extended Data Figures will be made publicly available alongside the published manuscript. These files are organized by figure and panel and can be used in conjunction with the R and Python code provided in this repository to reproduce the corresponding figures.

## Code contributors

- Dr. Liisa Veerus ([GitHub](https://github.com/liisaveerus))
- Dr. Haipeng Sun ([GitHub](https://github.com/hpsunlearning))
- Dr. Axel A. Almet ([GitHub](https://github.com/axelalmet))
- Dr. Rachana Rao Battaje ([GitHub](https://github.com/rachanabattaje))
