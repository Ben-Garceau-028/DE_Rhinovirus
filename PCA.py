import os
import runpy
import sys
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from sklearn.decomposition import PCA
#same configuration as all other scripts
config = runpy.run_path(sys.argv[1])
#Run after DifferentialExp.py
#PCA of ALL samples in the design file, colored by group
#(each dot is a sample; similar samples land close together)
#Run after DifferentialExp.py: python PCA.py config.py
log_counts = pd.read_csv(config["LOG_COUNTS_FILE"], index_col=0)
design = pd.read_csv(config["DESIGN_FILE"], index_col=0)   #first column = sample IDs
#group column: the one named in config.py, or the first column after the sample IDs
group_col = config["GROUP_COLUMN"] or design.columns[0]
#one color per group: automatic palette, then any colors fixed in config.py
groups = list(design[group_col].unique())
palette = dict(zip(groups, sns.color_palette(config["PALETTE"], len(groups)).as_hex()))
palette.update(config["GROUP_COLORS"])
#decided to use all genes
    #if wanting to use only the most variable
        #top =  log_counts.loc[log_counts.var(axis=1).nlargest(config["PCA_TOP_GENES"]).index].t
top = log_counts.T
#PC1, PC2 and PC3 for each sample
pca = PCA(n_components=3)#1 2 and 3 pcas
coords = pd.DataFrame(pca.fit_transform(top), index=top.index, columns=["PC1", "PC2", "PC3"])
coords[group_col] = design.loc[coords.index, group_col]
percent = pca.explained_variance_ratio_ * 100
coords.to_csv(os.path.join(config["OUTPUT_FOLDER"], "pca_coordinates.csv"))
#one plot per 2s of components
#simple for loop which does both PCA
for x, y in [("PC1", "PC2"), ("PC2", "PC3")]:
    plt.figure()
    sns.scatterplot(data=coords, x=x, y=y, hue=group_col, hue_order=groups, palette=palette,
                    s=100, edgecolor="black")
    plt.xlabel(x + " (" + str(round(percent[int(x[2]) - 1])) + "%)")
    plt.ylabel(y + " (" + str(round(percent[int(y[2]) - 1])) + "%)")
    plt.title("PCA of samples: " + x + " vs " + y)
    plt.tight_layout()
    plt.savefig(os.path.join(config["OUTPUT_FOLDER"], "pca_" + x + "_" + y + ".png"), dpi=200)
    plt.show()