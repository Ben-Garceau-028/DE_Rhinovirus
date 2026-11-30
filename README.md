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
Crystal, R. G., Randell, S. H., Engelhardt, J. F., Voynow, J., & Sunday, M. E. (2008). Airway epithelial cells: current concepts and challenges. Proceedings of the American Thoracic Society, 5(7), 772–777. https://doi.org/10.1513/pats.200805-041HR
Helling, B. A., Sobreira, D. R., Hansen, G. T., Sakabe, N. J., Luo, K., Billstrand, C., Laxman, B., Nicolae, R. I., Nicolae, D. L., Bochkov, Y. A., Gern, J. E., Nobrega, M. A., White, S. R., & Ober, C. (2020). Altered transcriptional and chromatin responses to rhinovirus in bronchial epithelial cells from adults with asthma. Communications biology, 3(1), 678. https://doi.org/10.1038/s42003-020-01411-4
Aneas, I., Decker, D. C., Howard, C. L., Sobreira, D. R., Sakabe, N. J., Blaine, K. M., Stein, M. M., Hrusch, C. L., Montefiori, L. E., Tena, J., Magnaye, K. M., Clay, S. M., Gern, J. E., Jackson, D. J., Altman, M. C., Naureckas, E. T., Hogarth, D. K., White, S. R., Gomez-Skarmeta, J. L., Schoetler, N., … Nóbrega, M. A. (2021). Asthma-associated genetic variants induce IL33 differential expression through an enhancer-blocking regulatory region. Nature communications, 12(1), 6115. https://doi.org/10.1038/s41467-021-26347-z
Mol, J., Volckmann, R., Ravi, A., Ravanetti, L., Calame, W., McKay, S., Albers, R., Koster, J., & Lutter, R. (2026). Temporal Nasal Epithelial Gene Expression Patterns in Healthy Individuals Infected With Rhinovirus-16, and Its Modulation by Carrot Rhamnogalacturonan-I. Journal of medical virology, 98(4), e70914. https://doi.org/10.1002/jmv.70914
Pelka K, Latz E. IRF5, IRF8, and IRF7 in human pDCs - the good, the bad, and the insignificant? Eur J Immunol. 2013 Jul;43(7):1693-7. doi: 10.1002/eji.201343739. PMID: 23828296.
Patro, R., Duggal, G., Love, M. et al. Salmon provides fast and bias-aware quantification of transcript expression. Nat Methods 14, 417–419 (2017). https://doi.org/10.1038/nmeth.4197

