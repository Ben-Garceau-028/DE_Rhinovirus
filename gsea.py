import os
import re
import runpy
import sys
import gseapy as gp
import matplotlib.pyplot as plt
import pandas as pd
#same configuration as previous files
config = runpy.run_path(sys.argv[1])
#Saves a table of every pathway, a bar chart of the significant ones, and a classic
        #Normaleized Enrichment scor > 0 = pathway up regulates in the experimental group
        #NES < 0 = pathway down regulated
comparisons = pd.read_csv(config["COMPARISONS_FILE"])
    #comparisons simply allocates groups to exp or control
#will provide a ranking of all genes in the terminal
for exp, control in zip(comparisons["exp"], comparisons["control"]):
    name = exp + "_vs_" + control
    print("\n------ " + name + "-------")
    results = pd.read_csv(os.path.join(config["OUTPUT_FOLDER"], "results_" + name + ".csv"), index_col="gene_id")
    #stat = log2FoldChange / its standard error, so it combines direction and confidence
        #essentially the main ranking we use
    #does not use a padj cutoff here
#GSEA looks for  small changes in the same direction
#data cleaning/dropping
    ranking = results.dropna(subset=["stat", "gene_name"])#drop untested genes and genes with no name
    ranking = ranking.drop_duplicates(subset="gene_name")#one value per gene name
    ranking = ranking.set_index("gene_name")["stat"].sort_values(ascending=False)
    gsea = gp.prerank(rnk=ranking, gene_sets=config["GENE_SETS"],
                      permutation_num=config["GSEA_PERMUTATIONS"],
                      min_size=config["GSEA_MIN_SIZE"], max_size=config["GSEA_MAX_SIZE"],
                      seed=42, outdir=None, verbose=False)

#keep the useful columns
    #sort by NES
    #save
    table = gsea.res2d[["Term", "NES", "FDR q-val", "Lead_genes"]].copy()
    table["NES"] = table["NES"].astype(float)
    table["FDR q-val"] = table["FDR q-val"].astype(float)
    table = table.sort_values("NES", ascending=False)
    table.to_csv(os.path.join(config["OUTPUT_FOLDER"], "gsea_" + name + ".csv"), index=False)
    print(table[["Term", "NES", "FDR q-val"]].to_string(index=False))
    #bar plot of pathways passing the FDR cutoff
    #Red > up in experimental group
    #blue > down
    sig = table[table["FDR q-val"] < config["GSEA_FDR_CUTOFF"]]
    print("\n" + str(len(sig)) + " pathways with FDR < " + str(config["GSEA_FDR_CUTOFF"]))

    plt.figure(figsize=(8, max(3, len(sig) * 0.35)))
    bar_colors = ["firebrick" if nes > 0 else "steelblue" for nes in sig["NES"]]
    plt.barh(sig["Term"], sig["NES"], color=bar_colors)
    plt.gca().invert_yaxis()    #biggest NES at the top
    plt.axvline(0, color="black", linewidth=0.7)
    plt.xlabel("Normalized enrichment score (NES)")
    plt.title("GSEA pathways (FDR < " + str(config["GSEA_FDR_CUTOFF"]) + "): " + exp + " vs " + control)
    plt.tight_layout()
    plt.savefig(os.path.join(config["OUTPUT_FOLDER"], "gsea_" + name + ".png"), dpi=200)
    plt.show()
#enrichment plots for the top pathways
#top GSEA_PLOT_TOP pathways in each direction that pass the FDR cutoff (sig is sorted by NES)
    top_up = sig[sig["NES"] > 0].head(config["GSEA_PLOT_TOP"])
    top_down = sig[sig["NES"] < 0].sort_values("NES").head(config["GSEA_PLOT_TOP"])
#nested for loop occurs through each iteration
    for term in list(top_up["Term"]) + list(top_down["Term"]):
        res = gsea.results[term]
#gseaplot draws three panels:
    #top
        #running enrichment score (green); its peak or dip is the ES
    #middle:
         #one black line per pathway gene at its place in the ranking, over a red (up in exp) to blue bar
    #bottom
        #the ranking metric (DESeq2 stat) for every gene, most up on the left
        axes = gp.gseaplot(term=term, hits=res["hits"], nes=res["nes"], pval=res["pval"], fdr=res["fdr"],
                           RES=res["RES"], rank_metric=gsea.ranking, pheno_pos=exp, pheno_neg=control)
        #this just helps clean the filename to make it easily savable and recduce errors
            #essentially gettting rid of any characters that may cause issues when reading in the file
        safe_term = re.sub(r"[^A-Za-z0-9]+", "_", term).strip("_")
        out_file = os.path.join(config["OUTPUT_FOLDER"], "gsea_plot_" + name + "_" + safe_term + ".png")
        axes[0].figure.savefig(out_file, dpi=200, bbox_inches="tight")
        print("Saved " + out_file)
        plt.show()

