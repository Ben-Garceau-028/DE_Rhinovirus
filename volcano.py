import os
import runpy
import sys
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
#same configuration as all other scripts
config = runpy.run_path(sys.argv[1])
#Run after DifferentialExp.py
#one volcano plot per comparison
#x
# log2 fold change (left = down in experimental group, right = up)
#y
# -log10 padj (higher = more confident)
comparisons = pd.read_csv(config["COMPARISONS_FILE"])
for exp, control in zip(comparisons["exp"], comparisons["control"]):
    name = exp + "_vs_" + control
    #drop genes DESeq2 couldn't test (padj = NaN)
    # Sort most significant first
    results = pd.read_csv(os.path.join(config["OUTPUT_FOLDER"], "results_" + name + ".csv"),
                          index_col="gene_id").dropna(subset=["padj"]).sort_values("padj")
    #-log10 turns small p-values into big numbers so as they get bigger, confidence increases, easier to interpet
#clip stops padj = 0 from becoming infinity
    results["neglog10padj"] = -np.log10(results["padj"])
    #split into the same three groups as DifferentialExp.py
    sig = results[results["padj"] < config["PADJ_CUTOFF"]]
    upregulated = sig[sig["log2FoldChange"] > 0]
    downregulated = sig[sig["log2FoldChange"] < 0]
    notsig = results[results["padj"] >= config["PADJ_CUTOFF"]]
#one scatter/group so each gets its own color and legend entry
    plt.figure(figsize=(7, 6))
    plt.scatter(notsig["log2FoldChange"], notsig["neglog10padj"], s=5, color="lightgrey",
                label="not significant (" + str(len(notsig)) + ")")
    plt.scatter(upregulated["log2FoldChange"], upregulated["neglog10padj"], s=5, color="firebrick",
                label="up in " + exp + " (" + str(len(upregulated)) + ")")
    plt.scatter(downregulated["log2FoldChange"], downregulated["neglog10padj"], s=5, color="steelblue",
                label="down in " + exp + " (" + str(len(downregulated)) + ")")
    #label the most significant genes
    for gene_id in sig.head(config["TOP_N_LABELS"]).index:
        plt.annotate(results.loc[gene_id, "gene_name"],
                     (results.loc[gene_id, "log2FoldChange"], results.loc[gene_id, "neglog10padj"]),
                     fontsize=7)
    #dashed line at the significance cutoff
    plt.axhline(-np.log10(config["PADJ_CUTOFF"]), linestyle="--", color="black", linewidth=0.7)
    plt.xlabel("log2 fold change (" + exp + " / " + control + ")")
    plt.ylabel("-log10 adjusted p-value")
    plt.title("Volcano plot: " + exp + " vs " + control)
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(config["OUTPUT_FOLDER"], "volcano_" + name + ".png"), dpi=200)
    plt.show()