import os
import runpy
import sys
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
#same configuration as all other scripts
    #load the config file using sys.argv
config = runpy.run_path(sys.argv[1])
#heatmaps of the differentially expressed genes
    #Run after DifferentialExp.py
    #DifferentialExp.py provides all of the files needed for the heatmaps and other charts
log_counts = pd.read_csv(config["LOG_COUNTS_FILE"], index_col=0)
design = pd.read_csv(config["DESIGN_FILE"], index_col=0)   #first column = sample IDs
comparisons = pd.read_csv(config["COMPARISONS_FILE"])
#group column: the one named in config.py, or the first column after the sample IDs
group_col = config["GROUP_COLUMN"] or design.columns[0] #incase the user does not automatically upload a design file
#one color per group: automatic palette, then any colors fixed in config.py
groups = list(design[group_col].unique())
colors = dict(zip(groups, sns.color_palette(config["PALETTE"], len(groups)).as_hex()))
colors.update(config["GROUP_COLORS"])
def draw_heatmap(genes, samples, show_names, height, title, out_file):
#z-score the chosen genes across the chosen samples and save a clustered heatmap
    data = log_counts.loc[genes.index, samples]
    if show_names:
        data.index = genes["gene_name"]
    z = data.sub(data.mean(axis=1), axis=0).div(data.std(axis=1), axis=0)
    sample_colors = design.loc[samples, group_col].map(colors)
    grid = sns.clustermap(z, cmap="RdBu_r", center=0, col_colors=sample_colors, col_cluster=False,
                          yticklabels=show_names, figsize=(max(7, len(samples) * 0.5), height),
                          cbar_kws={"label": "z-score"})
    grid.figure.suptitle(title, y=1.01)
    grid.savefig(os.path.join(config["OUTPUT_FOLDER"], out_file), dpi=200)
    plt.show()
for exp, control in zip(comparisons["exp"], comparisons["control"]):#uses comparisons file to access the listed experimental and control group names
    name = exp + "_vs_" + control
    results = pd.read_csv(os.path.join(config["OUTPUT_FOLDER"], "results_" + name + ".csv"),
                          index_col="gene_id").sort_values("padj")
    sig = results[results["padj"] < config["PADJ_CUTOFF"]]
#columns: control samples, then experimental samples (or every sample, grouped, if HEATMAP_ALL_SAMPLES)
    shown_groups = [control, exp]
    if config["HEATMAP_ALL_SAMPLES"]:
        shown_groups = shown_groups + [g for g in groups if g not in shown_groups]
    samples = []
#one for loop to draw each heatmap(up/down/top-hjits/(unfiltered but significant))
    for g in shown_groups:
        samples = samples + list(design.index[design[group_col] == g])
    title_end = ": " + exp + " vs " + control
    top = sig.head(config["TOP_N_HEATMAP"])
    down = sig[sig["log2FoldChange"] < 0].head(config["TOP_N_DOWN_HEATMAP"])
    up = sig[sig["log2FoldChange"] > 0].head(config["TOP_N_DOWN_HEATMAP"])
    draw_heatmap(sig, samples, False, 10, "All " + str(len(sig)) + " significant genes" + title_end,
                 "heatmap_all_sig_" + name + ".png")
    draw_heatmap(top, samples, True, 9, "Top " + str(len(top)) + " differentially expressed genes" + title_end,
                 "heatmap_top_" + name + ".png")
    draw_heatmap(down, samples, True, 6, "Top " + str(len(down)) + " downregulated genes" + title_end,
                 "heatmap_top_down_" + name + ".png")
    draw_heatmap(up, samples, True, 6, "Top " + str(len(down)) + " upregulated genes" + title_end,
                 "heatmap_top_up_" + name + ".png")