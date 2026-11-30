import os
import runpy
import sys
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
#same configuration as all other scripts
config = runpy.run_path(sys.argv[1])
#PCA_genes.py - PCA where each dot is a GENE (placed by its pattern across samples), one per comparison
#Run after DifferentialExp.py: python PCA_genes.py config.py
log_counts = pd.read_csv(config["LOG_COUNTS_FILE"], index_col=0)
design = pd.read_csv(config["DESIGN_FILE"], index_col=0)   #first column = sample IDs
comparisons = pd.read_csv(config["COMPARISONS_FILE"])
#group column: the one named in config.py, or the first column after the sample IDs
group_col = config["GROUP_COLUMN"] or design.columns[0]
for exp, control in zip(comparisons["exp"], comparisons["control"]):
    name = exp + "_vs_" + control
    results = pd.read_csv(os.path.join(config["OUTPUT_FOLDER"], "results_" + name + ".csv"),
                          index_col="gene_id").sort_values("padj")
    #significant genes, measured in the two groups being compared
    sig = results[results["padj"] < config["PADJ_CUTOFF"]]
    samples = list(design.index[design[group_col].isin([control, exp])])
    genes = log_counts.loc[sig.index, samples]
    #z-score each gene, same as the heatmap
    #without this, PC1 would just sort genes by how highly they're expressed,
    #not by their pattern across samples
    z = genes.sub(genes.mean(axis=1), axis=0).div(genes.std(axis=1), axis=0)
    #PCA: rows are already genes, so no .T this time
    pca = PCA(n_components=2)
    coords = pd.DataFrame(pca.fit_transform(z), index=z.index, columns=["PC1", "PC2"])
    percent = pca.explained_variance_ratio_ * 100
    #color by direction: red = up in experimental group, blue = down
    colors = np.where(sig["log2FoldChange"] > 0, "firebrick", "steelblue")
    plt.figure(figsize=(7, 6))
    plt.scatter(coords["PC1"], coords["PC2"], c=colors, s=10)
    #label the most significant genes
    for gene_id in sig.head(config["TOP_N_LABELS"]).index:
        plt.annotate(sig.loc[gene_id, "gene_name"],
                     (coords.loc[gene_id, "PC1"], coords.loc[gene_id, "PC2"]), fontsize=7)

    plt.xlabel("PC1 (" + str(round(percent[0])) + "%)")
    plt.ylabel("PC2 (" + str(round(percent[1])) + "%)")
    plt.title("PCA of " + str(len(sig)) + " significant genes: " + exp + " vs " + control
              + "\n(red = up in " + exp + ", blue = down)")
    plt.tight_layout()
    plt.savefig(os.path.join(config["OUTPUT_FOLDER"], "pca_genes_" + name + ".png"), dpi=200)
    plt.show()
    #which samples drive each axis: each sample's weight on PC1 and PC2
    loadings = pd.DataFrame(pca.components_.T, index=z.columns, columns=["PC1", "PC2"])
    print("\n" + name + " sample loadings:")
    print(loadings)
