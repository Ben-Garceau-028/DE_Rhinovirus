#config.py has the settings for the GSE152547 data analysis
    #should be edited to fits the groups/data size you want to analyze(i.e differing number of groups/samples and conditions)
#???????????????how does it work???????????????????????
    #Every script takes a config file as its argument, e.g.  python DifferentialExp.py config.py
#Which order should O run the scripts in:
    #DifferentialExp.py -> Heatmaps.py, Volcano.py, PCA.py, PCA_genes.py, GSEA.py
#Only the two input files are required. Everything else is detected from the data
#unless you fill it in.
#set COUNTS_FILE and DESIGN_FILE
    #pass that file to each script.
#input files
    #gene count table from nf-core/rnaseq (Salmon): columns gene_id, gene_name, then one column per sample
    #.tsv and trext files are read as tab-separated
#csv files as comma-separated
COUNTS_FILE = "salmon.merged.gene_counts_length_scaled.csv"
#design file:
    #first column = sample IDs (matching the count file's column headers),
#then the group column, then any extra columns (donor, batch, ...)
#only samples listed in the design file are analyzed
DESIGN_FILE = "design.csv" #must have a design file that has a column for samples (i.e. SRR12021329) and a group column(Control_VEH)
GROUP_COLUMN = "group"
#extra design columns to account for in the model, e.g. ["donor"] or ["batch"]
COVARIATES = [] #basically just allows for different conditions
#which comparisons to run; each comparison is [experimental group, control group]
    #"reference": every group compared against REFERENCE_GROUP (default)
    #"all": everey possible pair of groups

#a list of pairs:[["Treated", "Untreated"], ["Treated2", "Untreated"]]
COMPARISONS = [["Control_RV", "Control_VEH"]] #changeable as these are specific for this analysis
#control group for "reference"; None = the first group listed in the design file
REFERENCE_GROUP = "Control_VEH" # because we are looking at differential expression not a refernece genome alignment
#group colors picked automatically from seaborn...
#standardized across visuals for any number of groups
PALETTE = "tab10"
GROUP_COLORS = {"Control_VEH": "grey", "Control_RV": "firebrick"}
OUTPUT_FOLDER = "Dif_Exp_Results"
#analysis setting
    #essentially holds all of the
MIN_READS = 10 #filter: keep a gene if at least MIN_SAMPLES samples
MIN_SAMPLES = 3 #have at least MIN_READS reads
PADJ_CUTOFF = 0.05 #a gene is significant if padj < PADJ_CUTOFF
TOP_N_HEATMAP = 20 #genes in the top-significant heatmap
TOP_N_DOWN_HEATMAP = 20 #genes in the top-downregulated and up regulaed heatmap
TOP_N_LABELS = 20 #gene names written on the volcano and gene PCA
HEATMAP_ALL_SAMPLES = False #False = each heatmap shows only the two groups compared; True = every sample
PCA_TOP_GENES = 500 #most variable genes used in the sample PCA
GENE_SETS = "MSigDB_Hallmark_2020" #GSEA pathways: an Enrichr library name (needs internet) or a .gmt file path
GSEA_FDR_CUTOFF = 0.25 #pathways with FDR below this are plotted
GSEA_PERMUTATIONS = 1000 #shuffles used to estimate each pathway's FDR
GSEA_MIN_SIZE = 15 #skip pathways with fewer genes than this
GSEA_MAX_SIZE = 500 #skip pathways with more genes than this
GSEA_PLOT_TOP = 3
# file names (no need to edit)
LOG_COUNTS_FILE = OUTPUT_FOLDER + "/log_counts.csv"
COMPARISONS_FILE = OUTPUT_FOLDER + "/comparisons.csv"   #written by DifferentialExp.py, read by the other scripts
