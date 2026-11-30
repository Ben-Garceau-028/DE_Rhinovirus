## RNA-seq Differential Expression: Rhinovirus Response in Airway Epithelial Cells

A reanalysis of GEO [GSE152547](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152547): primary bronchial epithelial cells from non-asthma controls, infected with rhinovirus (RV-A16) or treated with vehicle (PBS) for 24 h. Reads were processed with **nf-core/rnaseq** (Salmon); downstream analysis uses **PyDESeq2** and **GSEApy**. All paths and settings live in one config file, so the scripts can be reused on other nf-core/rnaseq datasets.

## Data

Six runs, triplicate cultures per condition:

| Control_VEH | Control_RV |
|---|---|
| SRR12021329, SRR12021331, SRR12021335 | SRR12021337, SRR12021340, SRR12021344 |

## Pipeline

```
SRA → nf-core/rnaseq (FastQC, Trim Galore, Salmon, tximport) → gene counts
    → DifferentialExp.py (PyDESeq2) → Heatmaps.py, volcano.py, PCA.py, gsea.py
```

Salmon was chosen because differential expression needs reads per gene, not genome alignments: it's faster and lighter than full alignment, corrects for sequence and GC bias, and gives length-scaled gene counts suited to DESeq2.

## Setup

```bash
pip install pandas numpy matplotlib seaborn scikit-learn pydeseq2 gseapy
```

Layout (run everything from the project folder; config paths are relative to it):

```
Healthy_RV/
├── salmon.merged.gene_counts_length_scaled.csv
├── design.csv
├── Scripts/  config.py, DifferentialExp.py, Heatmaps.py, volcano.py, PCA.py, gsea.py
└── Dif_Exp_Results/   (created on first run)
```

`design.csv`: sample IDs in the first column (matching the count file headers), group in the second. Only listed samples are analyzed.

```
sample,group
SRR12021329,Control_VEH
SRR12021337,Control_RV
...
```

## Usage

Each script takes the config file as its argument. Run `DifferentialExp.py` first.

```bash
python Scripts/DifferentialExp.py Scripts/config.py
python Scripts/Heatmaps.py        Scripts/config.py
python Scripts/volcano.py         Scripts/config.py
python Scripts/PCA.py             Scripts/config.py
python Scripts/gsea.py            Scripts/config.py
```

| Script | What it does |
|---|---|
| `DifferentialExp.py` | Filters low-count genes, fits one DESeq2 model (`~group` + covariates), runs a Wald test with Benjamini–Hochberg correction for each comparison, and saves results and log2 normalized counts |
| `Heatmaps.py` | Z-scored, clustered heatmaps: all significant, top, top up and top down genes |
| `volcano.py` | log2 fold change vs −log10 padj, colored up / down / not significant |
| `PCA.py` | PCA of all samples on all filtered genes |
| `gsea.py` | GSEA prerank on genes ranked by DESeq2 `stat` (MSigDB Hallmark); table, bar chart and enrichment plots of the top pathways |

## Configuration

Key settings in `config.py` (values used here):

| Setting | Value | Purpose |
|---|---|---|
| `COUNTS_FILE`, `DESIGN_FILE` | count table, `design.csv` | inputs (`.csv` read as comma-, else tab-separated) |
| `GROUP_COLUMN` | `"group"` | group column (`None` = first column after sample IDs) |
| `COVARIATES` | `[]` | extra model terms, e.g. `["donor"]` |
| `COMPARISONS` | `[["Control_RV", "Control_VEH"]]` | `[experimental, control]` pairs, or `"reference"` / `"all"` |
| `MIN_READS`, `MIN_SAMPLES` | 10, 3 | low-count filter |
| `PADJ_CUTOFF` | 0.05 | significance threshold |
| `GENE_SETS` | `MSigDB_Hallmark_2020` | Enrichr library (needs internet) or `.gmt` path |
| `GSEA_FDR_CUTOFF` | 0.25 | pathways plotted |

All outputs go to `OUTPUT_FOLDER` (`Dif_Exp_Results/`): results, significant, up and down tables per comparison, `log_counts.csv`, and every plot.

## Results
- **12,927** genes tested; **607** significant (padj < 0.05): **432 up**, **175 down** in RV.
- Top genes are interferon-stimulated: *IFIT1*, *USP18*, *CXCL10*, *MX1*, *MX2* (up ~40–170×, padj down to 10⁻⁶⁴). Decreases are smaller (2–7×), led by *SLC40A1* and *TNFRSF10D*.
- PCA: vehicle cultures cluster tightly; all infected cultures separate from them.
- GSEA: interferon γ (NES 3.54), interferon α (3.53) and inflammatory response (2.85) up (FDR < 0.001); bile acid metabolism (−1.85) and Wnt-β-catenin signaling (−1.82) down (FDR ≈ 0.01).

## Comparison and limitations
Helling et al. (2020) reported 4,645 RV-responsive genes in non-asthma cells (9 donors in triplicate, STAR + limma-voom, paired design), with antiviral, inflammatory (JAK-STAT, NF-κB, TNF) and apoptosis pathways enriched. We recover the same interferon and inflammatory response but far fewer genes, as expected from six triplicate cultures, no donor pairing and a different pipeline. Because replicates are cultures rather than individuals, results shouldn't be generalized across people, and borderline p-values are likely optimistic. Only non-asthma samples at one time point were analyzed.

## References
- Helling BA, et al. *Communications Biology* 3, 678 (2020). doi:[10.1038/s42003-020-01411-4](https://doi.org/10.1038/s42003-020-01411-4)
- Ewels PA, et al. nf-core. *Nature Biotechnology* 38, 276–278 (2020)
- Patro R, et al. Salmon. *Nature Methods* 14, 417–419 (2017)
- Love MI, Huber W, Anders S. DESeq2. *Genome Biology* 15, 550 (2014); [PyDESeq2](https://github.com/owkin/PyDESeq2)
- Fang Z, et al. GSEApy. *Bioinformatics* 39, btac757 (2023)
- Liberzon A, et al. MSigDB Hallmark. *Cell Systems* 1, 417–425 (2015)
