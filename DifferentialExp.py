import itertools
import os
import runpy
import sys
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
#THIS FILE MUST BE RUN with config.py
    #stores data frames and cleaned tables in a newly created directory which we will use in our next scripts
#the user can load the settings file(config.py) on the command line  or set using sys.argv[1]
    #runpy run_path runs the setting file returns its variables as a DICTIONARY
    #this means that when we go to access the variables we can simply search our dictionary for stored values
config = runpy.run_path(sys.argv[1])
#DESeq2 differential expression for every comparison set in config.py
os.makedirs(config["OUTPUT_FOLDER"], exist_ok=True)#creates a separate folder for results(can be renamed in config.py)
pd.set_option("display.max_columns", None)
pd.set_option("display.width", 200)
#read the count file; gene_id becomes the row labels instead of a column
#separator picked from the file extension: tab for .tsv/.txt, comma for .csv
#this accounts for the fact that .tsv and .csv store the same information differently
if config["COUNTS_FILE"].endswith(".csv"):
    separator = ","
else:
    separator = "\t"
df = pd.read_csv(config["COUNTS_FILE"], sep=separator, index_col="gene_id")
print("Initial Data from Gene Count File", df, sep="\n", end="\n\n")
#save the gene names BEFORE dropping the column
gene_names = df["gene_name"]
#drop gene_name so only the sample count columns are left
counts = df.drop(columns=["gene_name"])
#round decimal Salmon counts to whole numbers for deseq
counts = counts.round().astype(int)
#read the design file; sample IDs become the row labels
design = pd.read_csv(config["DESIGN_FILE"], index_col=0)   #first column = sample IDs
print(design, end="\n\n")
#group column: the one named in config.py, or the first column after the sample IDs
group_col = config["GROUP_COLUMN"] or design.columns[0]
#keep only the design's samples, in the design's order
counts = counts[design.index]
#keep a gene if at least MIN_SAMPLES samples have MIN_READS+ reads
keep = (counts >= config["MIN_READS"]).sum(axis=1) >= config["MIN_SAMPLES"]
counts = counts[keep]
print("Kept " + str(len(counts)) + " genes after filtering")
#decide which comparisons to run
groups = list(design[group_col].unique())   #in the order they appear in the design file
#reference group:
#the one named in config.py
    # can also be the first group listed in the design file
reference = config["REFERENCE_GROUP"] or groups[0]
if config["COMPARISONS"] == "reference":
    #every group against the reference group
    comparisons = [[g, reference] for g in groups if g != reference]
elif config["COMPARISONS"] == "all":
    #every possible pair; the group listed later in the design file is the experimental group
    comparisons = [[b, a] for a, b in itertools.combinations(groups, 2)]
else:
    comparisons = config["COMPARISONS"]
#stop early with a clear message if a group name is misspelled
for exp, control in comparisons:
    for name in (exp, control):
        if name not in groups:
            sys.exit("Group '" + name + "' is not in the design file. Groups found: " + str(groups))
#save the list so the plotting scripts run the same comparisons
pd.DataFrame(comparisons, columns=["exp", "control"]).to_csv(config["COMPARISONS_FILE"], index=False)
print("Comparisons: " + str(comparisons))


# DESeq2
#model formula: extra covariates first, the group last, e.g. "~donor + group"
#the model uses ALL samples and groups, so every comparison shares the same normalization and dispersions
formula = "~" + " + ".join(config["COVARIATES"] + [group_col])
print("Design formula: " + formula)
dds = DeseqDataSet(counts=counts.T, metadata=design, design=formula)
dds.deseq2()
#log2 normalized counts (for the heatmaps and PCAs)
normalized = pd.DataFrame(dds.layers["normed_counts"].T, index=counts.index, columns=counts.columns)
log_counts = np.log2(normalized + 1)
log_counts.to_csv(config["LOG_COUNTS_FILE"])
for exp, control in comparisons:
    name = exp + "_vs_" + control
    print("\n========== " + name + " ==========")
#fold change = exp / control:  + higher in exp,  - higher in control
    stats = DeseqStats(dds, contrast=[group_col, exp, control])
    stats.summary()
    results = stats.results_df
    results.insert(0, "gene_name", gene_names.reindex(results.index))
    results = results.sort_values("padj")
#significant genes, split by regulation direction
    sigResults = results[results["padj"] < config["PADJ_CUTOFF"]]
    upregulated = sigResults[sigResults["log2FoldChange"] > 0]
    downregulated = sigResults[sigResults["log2FoldChange"] < 0]
    print("Genes tested: " + str(len(results)))
    print("Significant (padj < " + str(config["PADJ_CUTOFF"]) + "): " + str(len(sigResults))
          + "  (up " + str(len(upregulated)) + ", down " + str(len(downregulated)) + ")")
    print("\nMost up in " + exp + ":")
    print(upregulated.sort_values("log2FoldChange", ascending=False).head(10)[["gene_name", "baseMean", "log2FoldChange", "padj"]])
    print("\nMost down in " + exp + ":")
    print(downregulated.sort_values("log2FoldChange").head(10)[["gene_name", "baseMean", "log2FoldChange", "padj"]])
#save the tables
    results.to_csv(os.path.join(config["OUTPUT_FOLDER"], "results_" + name + ".csv"))
    sigResults.to_csv(os.path.join(config["OUTPUT_FOLDER"], "significant_" + name + ".csv"))
    upregulated.to_csv(os.path.join(config["OUTPUT_FOLDER"], "up_" + name + ".csv"))
    downregulated.to_csv(os.path.join(config["OUTPUT_FOLDER"], "down_" + name + ".csv"))