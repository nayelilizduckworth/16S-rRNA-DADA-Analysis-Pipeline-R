#DADA2 Analysis of Ellermann 16S Data
#09/29/2025
#Nayeli Duckworth

if (!requireNamespace("BiocManager", quietly = TRUE))
install.packages("BiocManager")
BiocManager::install(version = '3.21', force = TRUE)
BiocManager::install("dada2", version = "3.21", force = TRUE)
library(BiocManager)
#Dada2 for sequencing processing
library(dada2); packageVersion("dada2")
library(dada2)
#DECIPHER for sequence alignment 
BiocManager::install("DECIPHER", force = TRUE)
library(DECIPHER)
#phangorn for phylogenetic tree generation
BiocManager::install("phangorn", force = TRUE)
library(phangorn)
#ggplot2 and phyloseq for data visualization and analysis
BiocManager::install("ggplot2", force = TRUE)
library(ggplot2)
BiocManager::install("phyloseq", force = TRUE)
library(phyloseq)
#I need to decompress my fastq.gz files into fastq files 
install.packages("R.utils")
library(R.utils)
install.packages("tidyverse")
library(tidyverse)
library(Biostrings); packageVersion("Biostrings")
library(phyloseq)   # for sample_data()
library(dplyr)
library(tidyr)
library(scales)
install.packages("microbiome")
library(microbiome)
library(scales)

#confirm we are in the right place that contains our fastq files
path <- "~/Documents/Nayeli/Analysis"
list.files(path)

#Optional if files are .gz
#To change all .fastq.gz files in a directory:
files <- list.files(path, pattern = "\\.fastq\\.gz$", full.names = TRUE)
#Decompress and delete the .gz files after extraction
sapply(files, gunzip, remove = TRUE)

#sort files to ensure forward/reverse reads are in same order
fnFs <- sort(list.files(path, pattern = "_R1_001.fastq", full.names = TRUE))
fnRs <- sort(list.files(path, pattern = "_R2_001.fastq", full.names = TRUE))

#extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
sample.names <- sapply(strsplit(basename(fnFs), "_"), '[', 1)

#specify the full path to the fnFs and fnRs
fnFs <- file.path(fnFs)
fnRs <- file.path(fnRs)

#Inspect read quality profiles
#We start by visualizing the quality profiles of the forward reads:
#This creates a heat map pf the frequency of each quality score at each base position. 
#The mean quality score at each position is shown by the green line, and the quartiles of the quality score distribution by the orange lines. 
#The red line shows the scaled proportion of reads that extend to at least that position (this is more useful for other sequencing technologies, illumina reads are all the same length which is why its flat)
#The forward reads are good quality up until about 240, so we will probably truncate the last 10 nucleotides.
#With this code, make sure the environment values are associated with the right files. fnFs should be R1, fnRs should be R2. 
plotQualityProfile(fnFs[1:2])
#Now we are doing the reverse reads. These reads are significantly worse, which is common in Illumina sequencing. We will truncate at position 160 where the quality distribution crashes. 
plotQualityProfile(fnRs[1:2])

#Filter and trim data 
#assign the filenames for the filtered fast
#create a new file path to store filtered and trimmed reads, place filtered files in filtered/subdirectory
filt_path <- file.path(path, "filtered")
#rename filtered files 
filtFs <- file.path(filt_path, paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(filt_path, paste0(sample.names, "_R_filt.fastq.gz"))

#we'll use standard filtering parameters: maxN=0 (DADA2 required no Ns), truncQ=2, rm.phix = TRUE and maxEE = 2
#the maxEE parameter sets the maximum number of 'expected errors' allowed in a read, which is a better filter than simply averagin quality scores
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, truncLen = c(240,160), 
                     maxN = 0, maxEE = c(2,2), truncQ = 2, rm.phix = TRUE, 
                     compress = TRUE, multithread = TRUE)
head(out)

#Learn the error rates 
#the error rates for each possible transition (A->C, A->G, A->T) are shown. points are observed error rates for each consensus quality score. 
#The black line shows the estimated error rates after convergance of the machine-learning algorithm. 
#The red line shows the error rates expected under the nominal definition of the Q score. 
#Here the estimated error rates (black line) are a good fit to the observed rates (points), and the error rates drop with increased quality as expected
errF <- learnErrors(filtFs, multithread = TRUE)
errR <- learnErrors(filtRs, multithread = TRUE)
plotErrors(errF, nominalQ = TRUE)


#Sample Interference
#ready to apply the core sample inference algorithm                                                                                           
dadaFs <- dada(filtFs, err=errF, multithread = TRUE)
dadaRs <- dada(filtRs, err=errR, multithread = TRUE)
#Inspecting the returned dad-class object
#dada2 algorithm inferred 356 true sequence variants from the 17987 unique sequences in the first sample. 
dadaFs[[1]]

#merge paired ends. We now merge the forward and reverse reads together to obtain the full denoised sequences. M
#Merging is performed by aligning the denoised forward reads with the reverse-complement of the corresponding denoised reverse reads, and then constructing the merges "contig" sequences
#By default, merged sequences are only output if the forward and reverse reads overlap by at leasr 12 bases, and are identical to each other in the overlap region (but these conditions can be changed)
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose = TRUE)
#Inspect the merger data.frame from the first sample.
#The mergers object is a list of data.frames from each sample. Each data.frame contains the merged $sequenc, its $abundance, and the indices of the $forward and $reverse sequence variants that were merged. 
#paired reads that did not exactly overlap were removed by mergePairs, further reducing spurious output 
head(mergers[[1]])

#construct sequence table 
#we can now construct an amplicon sequence variant table (ASV) table, a higher-resolution of the OTU table produced by traditional methods 
seqtab <- makeSequenceTable(mergers)
dim(seqtab)
#inspect distribution of sequence lengths 
#the sequence table is a matrix with rows corresponding to (and named by) the samples, and columns corresponding to (and named by) the sequence variants,
#This table contains 1814 ASVs, and the length of our merged sequences all fall within the expected range for this V4 amplicon.
table(nchar(getSequences(seqtab)))


#remove chimeras 
#the core dada method corrects substitution and indel errors, but chimeras remain. 
#Fortunately, the accuracy of sequence variants after denoising making identifying chimeric ASVs simpler than when dealing with fussy OTUs
#Chimeric sequences are identifies if they can be exactly reconstructed by combing a left-segment from two more abundant "parent". sequences
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE, verbose=TRUE)
dim(seqtab.nochim)
sum(seqtab.nochim)/sum(seqtab)
#the frequency of chimeric sequences varies substantially from dataset to dataset, and depends on factors including experimental procedures and sample complexity. 
#Here chimeras make up about 36% of the merged sequence variants, but when we account for the abundance of those variants we see they account for only about 2.5% of the merged sequence reads.

#Track reads through the pipeline 
#as a final check of our progress, we'll look at the number of reads that madie it through each step in the pipeline:
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names
head(track)

#assign taxonomy
#Naive Bayesian classifier method. assignTaxonomy function takes as input a set of sequences to be classified and a training set of reference sequences with known taxonomy
#and outputs taxonomic assignments with at least minBoot bootstrap confidence 
taxa <- assignTaxonomy(seqtab.nochim, "~/Documents/Nayeli/Analysis/silva_nr99_v138.2_toSpecies_trainset.fa.gz", multithread = TRUE)
taxa.print <- taxa
rownames(taxa.print) <- NULL
head(taxa.print)
#Unsurprisingly, the Bacteroidetes are well represented among the most abundant taxa in these fecal samples. Few species assignments were made, both because it is often 
#not possible to make unambiguous species assignments from subsegments of the 16S gene, and because there is surprisingly little coverage of the indigenous mouse gut microbiota in reference databases.
#First type of Group comparison will be between the "Controls" (which are Pre-Treatment controls and JZl, and Post-Treatment Controls), and JZL which are only post-treatment JZL

# Converting my mapping file into a useable format for phyloseq
# 1) path to mapping file (update if different)
map.path <- "~/Documents/Nayeli/Analysis/MappingFile.txt"
# 2) read the file robustly (handles header that may start with '#')
map_raw <- read.table(map.path,
                      header = TRUE,
                      sep = "",
                      stringsAsFactors = FALSE,
                      comment.char = "",    # don't treat '#' as comment in header
                      strip.white = TRUE)
# if header has a leading '#', remove it from the column name
names(map_raw) <- sub("^#", "", names(map_raw))
# quick check
print(colnames(map_raw))
head(map_raw)
# Assuming your data frame is called map_raw
colnames(map_raw)[colnames(map_raw) == "X.SampleID"] <- "SampleID"
# Check the result
colnames(map_raw)
head(map_raw)

# Ensure SampleID column exists and is character
map_raw$SampleID <- as.character(map_raw$SampleID)

# Set rownames to SampleID so later code that uses rownames(map_raw) will work
rownames(map_raw) <- map_raw$SampleID

# Quick check: print first few SampleIDs and dimensions
message("map_raw read: rows=", nrow(map_raw), " cols=", ncol(map_raw))
print(head(map_raw$SampleID, 10))

#Now do seqtab.nochim filtering
seqtab.nochim_backup <- seqtab.nochim

# 1) extract leading numeric sample ID from rownames robustly
sample_names <- rownames(seqtab.nochim)
sample_nums <- as.integer(sub("^([0-9]+).*", "\\1", sample_names))

# 2) define IDs to remove
remove_ids <- c(1:12, 25:36)

# 3) find which rows to remove (by numeric ID)
rows_to_remove <- which(!is.na(sample_nums) & (sample_nums %in% remove_ids))

# 4) perform removal and reorder remaining rows numerically
keep_mask <- !( !is.na(sample_nums) & (sample_nums %in% remove_ids) )
seqtab.nochim_filtered <- seqtab.nochim[keep_mask, , drop = FALSE]

# recompute numeric IDs for kept rows and order
kept_sample_names <- rownames(seqtab.nochim_filtered)
kept_sample_nums <- as.integer(sub("^([0-9]+).*", "\\1", kept_sample_names))
ord <- order(kept_sample_nums, na.last = TRUE)
seqtab.nochim_filtered <- seqtab.nochim_filtered[ord, , drop = FALSE]
rownames(seqtab.nochim_filtered) <- kept_sample_names[ord]

# 5) overwrite seqtab.nochim with filtered version (or assign to new name if you prefer)
seqtab.nochim <- seqtab.nochim_filtered

# 6) attempt to update common metadata objects (map_raw, samdf, map) if they exist
#    This keeps metadata in sync with seqtab.nochim.
updated_meta_names <- character(0)

if(exists("map_raw") && is.data.frame(map_raw) && !is.null(rownames(map_raw))) {
  map_raw <- map_raw[rownames(map_raw) %in% rownames(seqtab.nochim), , drop = FALSE]
  map_raw <- map_raw[order(as.integer(sub("^([0-9]+).*","\\1", rownames(map_raw))), na.last=TRUE), , drop = FALSE]
  updated_meta_names <- c(updated_meta_names, "map_raw")
}
if(exists("samdf") && is.data.frame(samdf) && !is.null(rownames(samdf))) {
  samdf <- samdf[rownames(samdf) %in% rownames(seqtab.nochim), , drop = FALSE]
  samdf <- samdf[order(as.integer(sub("^([0-9]+).*","\\1", rownames(samdf))), na.last=TRUE), , drop = FALSE]
  updated_meta_names <- c(updated_meta_names, "samdf")
}
if(exists("map") && inherits(map, "sample_data")) {
  # convert to data.frame, filter, reorder, then convert back
  sdf <- as.data.frame(map)
  sdf <- sdf[rownames(sdf) %in% rownames(seqtab.nochim), , drop = FALSE]
  ord_sdf <- order(as.integer(sub("^([0-9]+).*","\\1", rownames(sdf))), na.last=TRUE)
  sdf <- sdf[ord_sdf, , drop = FALSE]
  map <- sample_data(sdf)
  updated_meta_names <- c(updated_meta_names, "map (sample_data)")
}

# 7) diagnostics / confirmations
message("Removal complete.")
message("Samples remaining (count): ", nrow(seqtab.nochim))
message("Remaining sample numeric IDs (in order):")
print(as.integer(sub("^([0-9]+).*","\\1", rownames(seqtab.nochim))))

if(length(updated_meta_names) > 0) {
  message("Updated metadata objects: ", paste(unique(updated_meta_names), collapse = ", "))
} else {
  message("No metadata objects (map_raw/samdf/map) were found to update automatically.")
}

# If you want to revert to the original at any point, run:
# seqtab.nochim <- seqtab.nochim_backup
# (and restore metadata from backups if you made them)


#now I need to modify the seqtab.nochim to change the sample names of it so they match my mapping file 
# ensure SampleID is character for parsing
sdf$SampleID <- as.character(sdf$SampleID)

# Remove suffixes like "_F_filt.fastq.gz" from seqtab.nochim rownames
rownames(seqtab.nochim_filtered) <- gsub("_F_filt\\.fastq\\.gz$", "", rownames(seqtab.nochim_filtered))
#get sample names from sequence table
samples.out <- rownames(seqtab.nochim_filtered)   # must exist already
#remove samples from map_raw
map_raw <- map_raw[!as.integer(sub("^([0-9]+).*","\\1", rownames(map_raw))) %in% 1:12, , drop = FALSE]

## 2) build a minimal samdf from map_raw
# map_raw must have columns SampleID and Group
if(!all(c("SampleID", "Group") %in% colnames(map_raw))) {
  stop("map_raw must contain columns named 'SampleID' and 'Group'. Check colnames(map_raw).")
}

# ensure SampleID is character
map_raw$SampleID <- as.character(map_raw$SampleID)

# Check
head(rownames(seqtab.nochim_filtered))

# create samdf with Group column and sampleIDs as rownames
samdf <- data.frame(Group = map_raw$Group, stringsAsFactors = FALSE)
rownames(samdf) <- map_raw$SampleID

#build samdf:  set sensible defaults
sdf <- as.data.frame(map_raw, stringsAsFactors = FALSE)

## 3) reorder samdf to match seqtab.nochim row order
# check all seqtab samples are present in mapping
missing_in_map <- setdiff(samples.out, rownames(samdf))
if(length(missing_in_map) > 0) {
  stop("The following samples are in seqtab.nochim_filtered but not in your mapping file:\n",
       paste(missing_in_map, collapse = ", "),
       "\nMake sure mapping SampleIDs match the sample names in seqtab.nochim_filtered.")
}

# reorder (this also drops any extra mapping rows not present in seqtab)
samdf <- samdf[samples.out, , drop = FALSE]

## 4) inspect quickly
head(samdf)
all(rownames(samdf) == samples.out)   # should be TRUE

## 5) build phyloseq object
ps <- phyloseq(
  otu_table(seqtab.nochim_filtered, taxa_are_rows = FALSE),
  sample_data(samdf),
  tax_table(taxa)   # make sure 'taxa' exists and has matching taxa names
)

ps  # print summary

#We now construct a phyloseq object directly from the dada2 outputs.
ps <- phyloseq(otu_table(seqtab.nochim_filtered, taxa_are_rows=FALSE), 
               sample_data(samdf), 
               tax_table(taxa))

dna <- Biostrings::DNAStringSet(taxa_names(ps))
names(dna) <- taxa_names(ps)
ps <- merge_phyloseq(ps, dna)
taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps)))
ps

#plot aplha diversity

plot_richness(
  ps,                               # your phyloseq object
  x = "Group",                      # x-axis = your Group column
  measures = c("Shannon", "Simpson"),  # same diversity metrics
  color = "Group"                   # color points by Group as well
)

# ---------------------------------------------
# Alpha diversity (Shannon & Simpson)
# Control = gray, JZL = red
# ---------------------------------------------

library(phyloseq)
library(ggplot2)

p_alpha <- plot_richness(
  ps,
  x = "Group",
  measures = c("Shannon", "Simpson"),
  color = "Group"
) +
  geom_boxplot(aes(fill = Group), alpha = 0.3, color = "black", outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 3, alpha = 0.8) +
  scale_color_manual(values = c("Control" = "grey30", "JZL" = "#D73027")) +
  scale_fill_manual(values  = c("Control" = "grey60", "JZL" = "#FC4E2A")) +
  theme_bw(base_size = 14) +
  labs(
    title = "Alpha Diversity (Shannon & Simpson)",
    x = "Group",
    y = "Diversity Index"
  ) +
  theme(
    axis.title = element_text(size = 14, face = "bold"),
    axis.text  = element_text(size = 12, color = "black"),
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    legend.position = "none",   # hide legend if only two groups
    panel.grid.major = element_line(color = "gray70", linewidth = 0.4),
    panel.grid.minor = element_line(color = "gray85", linewidth = 0.3, linetype = "dotted")
  )

print(p_alpha)

# Save high-resolution figure (optional)
ggsave("AlphaDiversity_Shannon_Simpson_highquality.png", p_alpha,
       width = 6, height = 5, dpi = 600, bg = "white")
# ---------------------------------------------
# ---------------------------------------------
# Alpha diversity (Shannon & Simpson)
# Control = gray, JZL = red
# No box outlines (points only)
# ---------------------------------------------

library(phyloseq)
library(ggplot2)

p_alpha <- plot_richness(
  ps,
  x = "Group",
  measures = c("Shannon", "Simpson"),
  color = "Group"
) +
  geom_point(size = 4, alpha = 0.9) +    # points only
  scale_color_manual(values = c("Control" = "grey30", "JZL" = "#D73027")) +
  theme_bw(base_size = 14) +
  labs(
    title = "Alpha Diversity (Shannon & Simpson)",
    x = "Group",
    y = "Diversity Index"
  ) +
  theme(
    axis.title = element_text(size = 14, face = "bold"),
    axis.text  = element_text(size = 12, color = "black"),
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    legend.position = "none",  # hide legend for 2 groups
    panel.grid.major = element_line(color = "gray60", linewidth = 0.5),
    panel.grid.minor = element_line(color = "gray85", linewidth = 0.4, linetype = "dotted")
  )

# Show in viewer
print(p_alpha)

# Save high-resolution version (optional)
ggsave("AlphaDiversity_pointsOnly_highquality.png", p_alpha,
       width = 6, height = 5, dpi = 600, bg = "white")
# ---------------------------------------------



# Transform data to proportions as appropriate for Bray-Curtis distances
ps.prop <- transform_sample_counts(ps, function(otu) otu/sum(otu))
ord.nmds.bray <- ordinate(ps.prop, method="NMDS", distance="bray")
plot_ordination(ps.prop, ord.nmds.bray, color="Group", title="Bray NMDS")

#bray curtis with labels 
library(phyloseq)
library(ggplot2)

# optional but recommended: install ggrepel for nicer labels if you don't have it:
# install.packages("ggrepel")
# ---------------------------------------------
# High-quality Bray–Curtis NMDS plot for paper
# Control = gray, JZL = red
# Thicker/darker gridlines, clear minimalist style
# ---------------------------------------------

library(phyloseq)
library(ggplot2)
if(requireNamespace("ggrepel", quietly = TRUE)) library(ggrepel)

# 1. Compute NMDS using Bray–Curtis distances on relative abundances
ps.prop <- transform_sample_counts(ps, function(x) x / sum(x))
ord.nmds.bray <- ordinate(ps.prop, method = "NMDS", distance = "bray")

# 2. Base ordination plot (samples colored by Group)
p <- plot_ordination(ps.prop, ord.nmds.bray, type = "samples", color = "Group") +
  geom_point(aes(color = Group), size = 4, alpha = 0.9) +
  stat_ellipse(aes(x = NMDS1, y = NMDS2, color = Group, fill = Group),
               data = p$data,
               geom = "polygon",
               alpha = 0.2,
               level = 0.95,
               type = "t",
               show.legend = FALSE) +
  scale_color_manual(values = c("Control" = "grey30", "JZL" = "#D73027")) +
  scale_fill_manual(values = c("Control" = "grey60", "JZL" = "#FC4E2A")) +
  labs(title = "NMDS (Bray–Curtis distance)",
       x = "NMDS1",
       y = "NMDS2",
       color = "Group") +
  theme_bw(base_size = 14) +
  theme(
    # Axis lines
    axis.line = element_line(colour = "black", size = 0.8),
    # Make background grid darker/thicker
    panel.grid.major = element_line(color = "gray50", linewidth = 0.5),
    panel.grid.minor = element_line(color = "gray65", linewidth = 0.4, linetype = "dotted"),
    panel.background = element_rect(fill = "white", color = "black", linewidth = 0.8),
    # Text & title tweaks for print clarity
    axis.title = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 12, color = "black"),
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    legend.position = "top",
    legend.title = element_text(size = 13, face = "bold"),
    legend.text = element_text(size = 12)
  )

# Optional: add sample labels if space allows (comment out if too busy)
# if("SampleID" %in% colnames(p$data)) {
#   p <- p + ggrepel::geom_text_repel(aes(label = SampleID), size = 3.5)
# }

# 3. Display the plot
print(p)

# 4. Save high-resolution version (for publication)
ggsave("BrayCurtis_NMDS_highquality.png", p,
       width = 6, height = 5, dpi = 600, bg = "white")

# ---------------------------------------------


#bar plot 
# Get the 20 most abundant taxa
top20 <- names(sort(taxa_sums(ps), decreasing = TRUE))[1:20]

# Convert counts to relative abundance
ps.top20 <- transform_sample_counts(ps, function(OTU) OTU / sum(OTU))

# Keep only those top 20 taxa
ps.top20 <- prune_taxa(top20, ps.top20)

#one bar per sample but colored by group
plot_bar(ps.top20, x = "SampleID", fill = "Family") +
  facet_wrap(~Group, scales = "free_x") +
  theme_minimal() +
  labs(title = "Top 20 Taxa by Sample", x = "SampleID", y = "Relative Abundance") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5))
ggsave("Top 20 Diff.png", ps.top20,
       width = 6, height = 5, dpi = 600, bg = "white")



#### convert ASV names -> taxonomy, aggregate to Family, plot top-N families ####
# - seqtab.nochim: samples x ASV-sequences (rownames = sample identifiers like "1","10" or "1_F_...", columns = raw sequences)
# - taxa: rows = ASV-sequences (matching colnames(seqtab.nochim)), columns include Kingdom, Phylum, Class, Order, Family, Genus, Species

#Top 30
# ---------- USER CONFIG ----------
top_n_families <- 30    # set to 20, 30, 40 as you like
collapse_asvs_to_taxonomy <- TRUE   # TRUE -> collapse columns that share exact taxonomy string BEFORE plotting
use_reversed_log_axis <- FALSE       # TRUE -> reversed log-scale (100 -> 0 left->right). FALSE -> linear reversed
save_plot <- TRUE
save_filename <- "family_abundance_grouped.png"
plot_width <- 10
plot_height <- 14
# Group definitions: edit if your group ranges differ
control_min <- 13; control_max <- 18
jzl_min <- 19; jzl_max <- 24
# small pseudocount to avoid log(0)
pseudocount <- 1e-6
# ---------- END USER CONFIG ----------

# load libs
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)

# optional phyloseq (not required for plotting)
if(requireNamespace("phyloseq", quietly = TRUE)) { library(phyloseq) }

# ---------- safety checks ----------
if(!exists("seqtab.nochim_filtered")) stop("seqtab.nochim_filtered not found. Load it into the environment first.")
if(!exists("taxa")) stop("taxa not found. Load it into the environment first.")
if(is.null(rownames(seqtab.nochim_filtered))) stop("seqtab.nochim_filtered must have rownames that represent SampleIDs (e.g. '1','10', etc).")

# ---------- helper: build taxonomy string for each ASV ----------
tax_df <- as.data.frame(taxa, stringsAsFactors = FALSE)

asv_cols <- colnames(seqtab.nochim_filtered)
missing_in_taxa <- setdiff(asv_cols, rownames(tax_df))
if(length(missing_in_taxa) > 0) {
  warning("Some ASV columns in seqtab.nochim_filtered are not found in taxa. Those columns will keep their ASV sequence as name:\n",
          paste(head(missing_in_taxa, 20), collapse = ", "))
}

# function to create a taxonomy string from a taxa row
make_tax_string_full <- function(asv) {
  if(!asv %in% rownames(tax_df)) return(asv)
  ranks <- tax_df[asv, , drop = TRUE]
  ranks <- ranks[!is.na(ranks) & ranks != ""]
  if(length(ranks) == 0) return(asv)
  # join with semicolon
  paste(ranks, collapse = ";")
}

tax_strings <- vapply(asv_cols, make_tax_string_full, FUN.VALUE = character(1), USE.NAMES = FALSE)

# Optionally collapse identical taxonomy strings (so multiple ASVs that mapped to same taxonomy become one column)
if(collapse_asvs_to_taxonomy) {
  message("Collapsing ASV columns that share identical taxonomy strings (summing counts).")
  # transpose, rows = ASV (taxstring), cols = samples
  mat_t <- t(as.matrix(seqtab.nochim_filtered))
  rownames(mat_t) <- tax_strings
  collapsed_rows <- rowsum(mat_t, group = rownames(mat_t))  # collapse by taxonomy string
  seqtab_taxnamed <- t(collapsed_rows)
  # ensure unique column names
  colnames(seqtab_taxnamed) <- make.unique(colnames(seqtab_taxnamed), sep = "_")
} else {
  # just rename columns with taxonomy strings but keep separate ASVs
  seqtab_taxnamed <- as.matrix(seqtab.nochim_filtered)
  # replace NA/empty tax strings with ASV (already handled above)
  colnames(seqtab_taxnamed) <- make.unique(tax_strings, sep = "_")
}

# ---------- Reorder samples numerically by leading number in rowname ----------
sample_names <- rownames(seqtab_taxnamed)
sample_nums <- as.integer(sub("^([0-9]+).*", "\\1", sample_names))  # extract leading numeric
if(any(is.na(sample_nums))) {
  warning("Some sample rownames do not start with a number. Those rows will be placed after numeric ones in original order.")
  ord <- order(is.na(sample_nums), sample_nums)
} else {
  ord <- order(sample_nums)
}
seqtab_taxnamed_ordered <- seqtab_taxnamed[ord, , drop = FALSE]
rownames(seqtab_taxnamed_ordered) <- sample_names[ord]  # keep original full names (sorted order)

# ---------- Extract Family from taxonomy-based column names ----------
extract_family <- function(taxstring) {
  parts <- strsplit(as.character(taxstring), ";")[[1]]
  parts <- trimws(parts)
  if(length(parts) >= 5 && parts[5] != "") return(parts[5])
  parts_nonempty <- parts[parts != ""]
  if(length(parts_nonempty) >= 1) return(tail(parts_nonempty, 1))
  return("Unclassified")
}
families <- vapply(colnames(seqtab_taxnamed_ordered), extract_family, FUN.VALUE = character(1), USE.NAMES = FALSE)

# ---------- Aggregate to Family (sum ASV columns that share Family) ----------
mat_t <- t(as.matrix(seqtab_taxnamed_ordered))   # rows = taxa-columns, cols = samples
rownames(mat_t) <- families
family_rowsum <- rowsum(mat_t, group = rownames(mat_t))   # rows = unique families
fam_counts <- t(family_rowsum)   # samples x family

# ---------- Relative abundance per sample ----------
row_sums <- rowSums(fam_counts)
if(any(row_sums == 0)) {
  warning("Some samples have zero total counts at family level; relative abundance will have NaN for those rows.")
}
fam_rel <- sweep(fam_counts, 1, row_sums, FUN = "/")  # proportions

# ---------- Build long dataframe and assign Group strictly from numeric sample ID ----------
df_long <- as.data.frame(fam_rel, stringsAsFactors = FALSE) %>%
  mutate(Sample = rownames(fam_rel)) %>%
  pivot_longer(-Sample, names_to = "Family", values_to = "RelAbund")

df_long <- df_long %>%
  mutate(SampleNum = as.integer(sub("^([0-9]+).*", "\\1", Sample)),
         Group = case_when(
           !is.na(SampleNum) & SampleNum >= control_min & SampleNum <= control_max ~ "Control",
           !is.na(SampleNum) & SampleNum >= jzl_min & SampleNum <= jzl_max       ~ "JZL",
           TRUE ~ NA_character_
         )) %>%
  filter(!is.na(Group))

# quick check counts
grp_table <- table(unique(df_long[, c("Sample", "SampleNum", "Group")])$Group)
message("Assigned samples per group:")
print(grp_table)

# ---------- Summarize mean +/- sd per Family per Group ----------
summary_df <- df_long %>%
  group_by(Family, Group) %>%
  summarise(mean_abund = mean(RelAbund, na.rm = TRUE),
            sd_abund   = sd(RelAbund, na.rm = TRUE),
            n = n(),
            .groups = "drop")

# ---------- Order families by overall mean and choose top N ----------
order_df <- summary_df %>%
  group_by(Family) %>%
  summarise(overall_mean = mean(mean_abund, na.rm = TRUE)) %>%
  arrange(desc(overall_mean))

top_fams <- head(order_df$Family, top_n_families)
summary_df2 <- filter(summary_df, Family %in% top_fams)
df_long2 <- filter(df_long, Family %in% top_fams)

# set factor ordering so top family appears at top of plot
summary_df2$Family <- factor(summary_df2$Family, levels = rev(top_fams))
df_long2$Family <- factor(df_long2$Family, levels = levels(summary_df2$Family))

# ensure Group is factor with fixed order
summary_df2$Group <- factor(as.character(summary_df2$Group), levels = c("Control","JZL"))
df_long2$Group    <- factor(as.character(df_long2$Group), levels = c("Control","JZL"))

# ---------- Plotting (Option A style) ----------
# helper for reversed-log transform (if wanted)
reverselog10_trans <- function(base = 10) {
  trans_new(paste0("reverselog-", base),
            transform = function(x) -log(x, base),
            inverse = function(x) base^(-x))
}

# Build plot
p <- ggplot() +
  geom_col(data = summary_df2,
           aes(x = mean_abund + pseudocount, y = Family, fill = Group),
           position = position_dodge(width = 0.8),
           width = 0.5, color = "black", orientation = "y") +
  geom_errorbar(data = summary_df2,
                aes(xmin = pmax(mean_abund - sd_abund + pseudocount, pseudocount),
                    xmax = mean_abund + sd_abund + pseudocount,
                    y = Family, group = Group),
                position = position_dodge(width = 0.8),
                height = 0.25, orientation = "y") +
  geom_point(data = df_long2,
             aes(x = RelAbund + pseudocount, y = Family, color = Group),
             position = position_jitterdodge(jitter.width = 0.10, dodge.width = 0.8),
             size = 1, alpha = 0.9) +
  scale_fill_manual(values = c("Control" = "grey60", "JZL" = "tomato3")) +
  scale_color_manual(values = c("Control" = "grey20", "JZL" = "red3")) +
  theme_bw(base_size = 14) +
  labs(x = if(use_reversed_log_axis) "Relative abundance (log scale, reversed: high → low left→right)" else "Relative abundance (reversed: high → low left→right)",
       y = "",
       title = paste("Family-level abundance (top", top_n_families, "families): Control vs JZL")) +
  theme(legend.position = "right",
        axis.text.y = element_text(angle = 0, hjust = 1, size = 10),
        axis.text.x = element_text(size = 10),
        plot.title = element_text(hjust = 0.5))

# ---------- Apply chosen x-scale (LEFT -> RIGHT orientation) ----------
# We remove the 'reverse' transform so bars go left->right (small -> large).
if(use_reversed_log_axis) {
  # Reversed-log was requested earlier; if you *really* want a reversed log,
  # set use_reversed_log_axis = TRUE. Otherwise keep FALSE and use the linear scale below.
  p <- p + scale_x_continuous(
    trans = reverselog10_trans(10),   # WARNING: this makes the axis reversed-log; set use_reversed_log_axis = FALSE for normal log
    labels = scales::percent_format(accuracy = 0.01),
    breaks = c(1, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5)
  )
} else {
  # Standard linear x-axis (left -> right: low -> high)
  p <- p + scale_x_continuous(
    labels = scales::percent_format(accuracy = 0.01)
  )
}


# print and save
print(p)
if(save_plot) {
  ggsave(save_filename, p, width = plot_width, height = plot_height, dpi = 300)
  message("Plot saved to: ", save_filename)
}
ggsave("Top 30 Abundance 13-24.png", p,
       width = 8, height = 5, dpi = 600, bg = "white")



#TOP 20
# ---------- USER CONFIG ----------
top_20_families <- 20    # set to 20, 30, 40 as you like
collapse_asvs_to_taxonomy <- TRUE   # TRUE -> collapse columns that share exact taxonomy string BEFORE plotting
use_reversed_log_axis <- FALSE       # TRUE -> reversed log-scale (100 -> 0 left->right). FALSE -> linear reversed
save_plot <- TRUE
save_filename <- "family_abundance_grouped.png"
plot_width <- 10
plot_height <- 14
# Group definitions: edit if your group ranges differ
control_min <- 13; control_max <- 18
jzl_min <- 19; jzl_max <- 24
# small pseudocount to avoid log(0)
pseudocount <- 1e-6
# ---------- END USER CONFIG ----------

# load libs
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)

# optional phyloseq (not required for plotting)
if(requireNamespace("phyloseq", quietly = TRUE)) { library(phyloseq) }

# ---------- safety checks ----------
if(!exists("seqtab.nochim_filtered")) stop("seqtab.nochim_filtered not found. Load it into the environment first.")
if(!exists("taxa")) stop("taxa not found. Load it into the environment first.")
if(is.null(rownames(seqtab.nochim_filtered))) stop("seqtab.nochim_filtered must have rownames that represent SampleIDs (e.g. '1','10', etc).")

# ---------- helper: build taxonomy string for each ASV ----------
tax_df <- as.data.frame(taxa, stringsAsFactors = FALSE)

asv_cols <- colnames(seqtab.nochim_filtered)
missing_in_taxa <- setdiff(asv_cols, rownames(tax_df))
if(length(missing_in_taxa) > 0) {
  warning("Some ASV columns in seqtab.nochim_filtered are not found in taxa. Those columns will keep their ASV sequence as name:\n",
          paste(head(missing_in_taxa, 20), collapse = ", "))
}

# function to create a taxonomy string from a taxa row
make_tax_string_full <- function(asv) {
  if(!asv %in% rownames(tax_df)) return(asv)
  ranks <- tax_df[asv, , drop = TRUE]
  ranks <- ranks[!is.na(ranks) & ranks != ""]
  if(length(ranks) == 0) return(asv)
  # join with semicolon
  paste(ranks, collapse = ";")
}

tax_strings <- vapply(asv_cols, make_tax_string_full, FUN.VALUE = character(1), USE.NAMES = FALSE)

# Optionally collapse identical taxonomy strings (so multiple ASVs that mapped to same taxonomy become one column)
if(collapse_asvs_to_taxonomy) {
  message("Collapsing ASV columns that share identical taxonomy strings (summing counts).")
  # transpose, rows = ASV (taxstring), cols = samples
  mat_t <- t(as.matrix(seqtab.nochim_filtered))
  rownames(mat_t) <- tax_strings
  collapsed_rows <- rowsum(mat_t, group = rownames(mat_t))  # collapse by taxonomy string
  seqtab_taxnamed <- t(collapsed_rows)
  # ensure unique column names
  colnames(seqtab_taxnamed) <- make.unique(colnames(seqtab_taxnamed), sep = "_")
} else {
  # just rename columns with taxonomy strings but keep separate ASVs
  seqtab_taxnamed <- as.matrix(seqtab.nochim_filtered)
  # replace NA/empty tax strings with ASV (already handled above)
  colnames(seqtab_taxnamed) <- make.unique(tax_strings, sep = "_")
}

# ---------- Reorder samples numerically by leading number in rowname ----------
sample_names <- rownames(seqtab_taxnamed)
sample_nums <- as.integer(sub("^([0-9]+).*", "\\1", sample_names))  # extract leading numeric
if(any(is.na(sample_nums))) {
  warning("Some sample rownames do not start with a number. Those rows will be placed after numeric ones in original order.")
  ord <- order(is.na(sample_nums), sample_nums)
} else {
  ord <- order(sample_nums)
}
seqtab_taxnamed_ordered <- seqtab_taxnamed[ord, , drop = FALSE]
rownames(seqtab_taxnamed_ordered) <- sample_names[ord]  # keep original full names (sorted order)

# ---------- Extract Family from taxonomy-based column names ----------
extract_family <- function(taxstring) {
  parts <- strsplit(as.character(taxstring), ";")[[1]]
  parts <- trimws(parts)
  if(length(parts) >= 5 && parts[5] != "") return(parts[5])
  parts_nonempty <- parts[parts != ""]
  if(length(parts_nonempty) >= 1) return(tail(parts_nonempty, 1))
  return("Unclassified")
}
families <- vapply(colnames(seqtab_taxnamed_ordered), extract_family, FUN.VALUE = character(1), USE.NAMES = FALSE)

# ---------- Aggregate to Family (sum ASV columns that share Family) ----------
mat_t <- t(as.matrix(seqtab_taxnamed_ordered))   # rows = taxa-columns, cols = samples
rownames(mat_t) <- families
family_rowsum <- rowsum(mat_t, group = rownames(mat_t))   # rows = unique families
fam_counts <- t(family_rowsum)   # samples x family

# ---------- Relative abundance per sample ----------
row_sums <- rowSums(fam_counts)
if(any(row_sums == 0)) {
  warning("Some samples have zero total counts at family level; relative abundance will have NaN for those rows.")
}
fam_rel <- sweep(fam_counts, 1, row_sums, FUN = "/")  # proportions

# ---------- Build long dataframe and assign Group strictly from numeric sample ID ----------
df_long <- as.data.frame(fam_rel, stringsAsFactors = FALSE) %>%
  mutate(Sample = rownames(fam_rel)) %>%
  pivot_longer(-Sample, names_to = "Family", values_to = "RelAbund")

df_long <- df_long %>%
  mutate(SampleNum = as.integer(sub("^([0-9]+).*", "\\1", Sample)),
         Group = case_when(
           !is.na(SampleNum) & SampleNum >= control_min & SampleNum <= control_max ~ "Control",
           !is.na(SampleNum) & SampleNum >= jzl_min & SampleNum <= jzl_max       ~ "JZL",
           TRUE ~ NA_character_
         )) %>%
  filter(!is.na(Group))

# quick check counts
grp_table <- table(unique(df_long[, c("Sample", "SampleNum", "Group")])$Group)
message("Assigned samples per group:")
print(grp_table)

# ---------- Summarize mean +/- sd per Family per Group ----------
summary_df <- df_long %>%
  group_by(Family, Group) %>%
  summarise(mean_abund = mean(RelAbund, na.rm = TRUE),
            sd_abund   = sd(RelAbund, na.rm = TRUE),
            n = n(),
            .groups = "drop")

# ---------- Order families by overall mean and choose top N ----------
order_df <- summary_df %>%
  group_by(Family) %>%
  summarise(overall_mean = mean(mean_abund, na.rm = TRUE)) %>%
  arrange(desc(overall_mean))

top_fams <- head(order_df$Family, top_20_families)
summary_df2 <- filter(summary_df, Family %in% top_fams)
df_long2 <- filter(df_long, Family %in% top_fams)

# set factor ordering so top family appears at top of plot
summary_df2$Family <- factor(summary_df2$Family, levels = rev(top_fams))
df_long2$Family <- factor(df_long2$Family, levels = levels(summary_df2$Family))

# ensure Group is factor with fixed order
summary_df2$Group <- factor(as.character(summary_df2$Group), levels = c("Control","JZL"))
df_long2$Group    <- factor(as.character(df_long2$Group), levels = c("Control","JZL"))

# ---------- Plotting (Option A style) ----------
# helper for reversed-log transform (if wanted)
reverselog10_trans <- function(base = 10) {
  trans_new(paste0("reverselog-", base),
            transform = function(x) -log(x, base),
            inverse = function(x) base^(-x))
}

# Build plot
p <- ggplot() +
  geom_col(data = summary_df2,
           aes(x = mean_abund + pseudocount, y = Family, fill = Group),
           position = position_dodge(width = 0.8),
           width = 0.6, color = "black", orientation = "y") +
  geom_errorbar(data = summary_df2,
                aes(xmin = pmax(mean_abund - sd_abund + pseudocount, pseudocount),
                    xmax = mean_abund + sd_abund + pseudocount,
                    y = Family, group = Group),
                position = position_dodge(width = 0.8),
                height = 0.25, orientation = "y") +
  geom_point(data = df_long2,
             aes(x = RelAbund + pseudocount, y = Family, color = Group),
             position = position_jitterdodge(jitter.width = 0.10, dodge.width = 0.8),
             size = 2, alpha = 0.9) +
  scale_fill_manual(values = c("Control" = "grey60", "JZL" = "tomato3")) +
  scale_color_manual(values = c("Control" = "grey20", "JZL" = "red3")) +
  theme_bw(base_size = 14) +
  labs(x = if(use_reversed_log_axis) "Relative abundance (log scale, reversed: high → low left→right)" else "Relative abundance (reversed: high → low left→right)",
       y = "",
       title = paste("Family-level abundance (top", top_20_families, "families): Control vs JZL")) +
  theme(legend.position = "right",
        axis.text.y = element_text(angle = 0, hjust = 1, size = 10),
        axis.text.x = element_text(size = 10),
        plot.title = element_text(hjust = 0.5))

# ---------- Apply chosen x-scale (LEFT -> RIGHT orientation) ----------
# We remove the 'reverse' transform so bars go left->right (small -> large).
if(use_reversed_log_axis) {
  # Reversed-log was requested earlier; if you *really* want a reversed log,
  # set use_reversed_log_axis = TRUE. Otherwise keep FALSE and use the linear scale below.
  p <- p + scale_x_continuous(
    trans = reverselog10_trans(10),   # WARNING: this makes the axis reversed-log; set use_reversed_log_axis = FALSE for normal log
    labels = scales::percent_format(accuracy = 0.01),
    breaks = c(1, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5)
  )
} else {
  # Standard linear x-axis (left -> right: low -> high)
  p <- p + scale_x_continuous(
    labels = scales::percent_format(accuracy = 0.01)
  )
}


# print and save
print(p)
if(save_plot) {
  ggsave(save_filename, p, width = plot_width, height = plot_height, dpi = 300)
  message("Plot saved to: ", save_filename)
}
ggsave("Top 20 Abundance 13-24.png", p,
       width = 8, height = 5, dpi = 600, bg = "white")





##########

#Now we are going to try to make a plot with the differences between groups
#I want to find a way to pull out those families with big differences between groups, no matter the abundance.

#### Select top families by difference between Control (1:18) and JZL (19:24) ####

# USER SETTINGS (edit)
top_n_diff <- 30               # choose 20, 30, 40 as you like
metric <- "absdiff"            # "absdiff" or "log2fc"
pseudocount <- 1e-6            # small value to avoid division by zero in log2fc
control_min <- 13; control_max <- 18
jzl_min <- 19; jzl_max <- 24

# --- Required: seqtab_taxnamed_ordered must exist (samples x taxonomy-columns) ---
if(!exists("seqtab_taxnamed_ordered")) {
  stop("seqtab_taxnamed_ordered not found. Run ASV->taxonomy renaming and sample sorting first.")
}

# 1) Aggregate to Family (if you already have fam_rel from previous pipeline, skip this block)
extract_family <- function(taxstring) {
  parts <- strsplit(as.character(taxstring), ";")[[1]]
  parts <- trimws(parts)
  if(length(parts) >= 5 && parts[5] != "") return(parts[5])
  parts_nonempty <- parts[parts != ""]
  if(length(parts_nonempty) >= 1) return(tail(parts_nonempty, 1))
  return("Unclassified")
}
families <- vapply(colnames(seqtab_taxnamed_ordered), extract_family, FUN.VALUE = character(1), USE.NAMES = FALSE)

mat_t <- t(as.matrix(seqtab_taxnamed_ordered))   # rows = taxa-columns, cols = samples
rownames(mat_t) <- families
family_rowsum <- rowsum(mat_t, group = rownames(mat_t))  # collapse by family
fam_counts <- t(family_rowsum)                         # samples x family

# 2) convert to relative abundance per sample (proportions)
row_sums <- rowSums(fam_counts)
fam_rel <- sweep(fam_counts, 1, row_sums, FUN = "/")   # rows = samples, cols = Family

library(dplyr)
library(tidyr)
# 3) long form and group assignment (strict from numeric SampleID in rowname)
df_long <- as.data.frame(fam_rel, stringsAsFactors = FALSE) %>%
  mutate(Sample = rownames(fam_rel)) %>%
  pivot_longer(-Sample, names_to = "Family", values_to = "RelAbund") %>%
  mutate(SampleNum = as.integer(sub("^([0-9]+).*", "\\1", Sample)),
         Group = case_when(
           !is.na(SampleNum) & SampleNum >= control_min & SampleNum <= control_max ~ "Control",
           !is.na(SampleNum) & SampleNum >= jzl_min & SampleNum <= jzl_max ~ "JZL",
           TRUE ~ NA_character_
         )) %>%
  filter(!is.na(Group))

# 4) compute summary stats per Family & Group
summary_df <- df_long %>%
  group_by(Family, Group) %>%
  summarise(mean_abund = mean(RelAbund, na.rm = TRUE),
            sd_abund   = sd(RelAbund, na.rm = TRUE),
            n = n(), .groups = "drop")

# 5) compute metric of difference between groups
# pivot wider so we have mean_control and mean_jzl per Family
wide_means <- summary_df %>%
  select(Family, Group, mean_abund) %>%
  pivot_wider(names_from = Group, values_from = mean_abund, values_fill = 0)

# ensure columns exist
if(!("Control" %in% colnames(wide_means))) wide_means$Control <- 0
if(!("JZL" %in% colnames(wide_means))) wide_means$JZL <- 0

if(metric == "absdiff") {
  wide_means <- wide_means %>%
    mutate(metric_val = abs(Control - JZL))
} else if(metric == "log2fc") {
  wide_means <- wide_means %>%
    mutate(metric_val = log2((Control + pseudocount) / (JZL + pseudocount)))
  # If you want magnitude regardless of direction, use abs(log2fc)
  # wide_means$metric_val_abs <- abs(wide_means$metric_val)
} else {
  stop("metric must be 'absdiff' or 'log2fc'")
}

# 6) select top families by metric (largest absolute difference or largest absolute log2fc)
if(metric == "absdiff") {
  top_fams <- wide_means %>% arrange(desc(metric_val)) %>% pull(Family) %>% head(top_n_diff)
} else { # log2fc: choose top by absolute fold-change if many in both directions
  top_fams <- wide_means %>% mutate(metric_abs = abs(metric_val)) %>% arrange(desc(metric_abs)) %>% pull(Family) %>% head(top_n_diff)
}

# 7) prepare data for plotting (means/sd for just those families)
summary_df2 <- summary_df %>% filter(Family %in% top_fams)
df_long2   <- df_long %>% filter(Family %in% top_fams)

# order families for plotting: put largest metric on top
order_df <- wide_means %>% filter(Family %in% top_fams)
order_df <- order_df %>% mutate(order_val = if(metric=="absdiff") metric_val else abs(metric_val)) %>%
  arrange(desc(order_val))
plot_levels <- order_df$Family
# ensure factor levels: reverse so top appears at top when plotting without coord flip
summary_df2$Family <- factor(summary_df2$Family, levels = rev(plot_levels))
df_long2$Family    <- factor(df_long2$Family, levels = levels(summary_df2$Family))

# 8) Plot (same horizontal grouped bar layout; bars left->right small->large)
library(ggplot2)
pseudocount_for_plot <- 1e-6
p <- ggplot() +
  geom_col(data = summary_df2,
           aes(x = mean_abund + pseudocount_for_plot, y = Family, fill = Group),
           position = position_dodge(width = 0.8), width = 0.7, color = "black", orientation = "y") +
  geom_errorbar(data = summary_df2,
                aes(xmin = pmax(mean_abund - sd_abund + pseudocount_for_plot, pseudocount_for_plot),
                    xmax = mean_abund + sd_abund + pseudocount_for_plot,
                    y = Family, group = Group),
                position = position_dodge(width = 0.8),
                height = 0.25, orientation = "y") +
  geom_point(data = df_long2,
             aes(x = RelAbund + pseudocount_for_plot, y = Family, color = Group),
             position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.8),
             size = 1.0, alpha = 0.9) +
  scale_fill_manual(values = c("Control" = "grey60", "JZL" = "tomato3")) +
  scale_color_manual(values = c("Control" = "grey20", "JZL" = "red3")) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 0.01)) +
  theme_bw(base_size = 13) +
  labs(x = "Relative abundance (linear)", y = "", title = paste0("Top ", top_n_diff, " families by ", metric)) +
  theme(legend.position = "right",
        axis.text.y = element_text(angle = 0, hjust = 1, size = 10),
        panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        plot.title = element_text(hjust = 0.5))

print(p)

ggsave("Top 30 Diff.png", p,
       width = 8, height = 5, dpi = 600, bg = "white")



top_n_diff <- 20               # choose 20, 30, 40 as you like
metric <- "absdiff"            # "absdiff" or "log2fc"
pseudocount <- 1e-6            # small value to avoid division by zero in log2fc
control_min <- 13; control_max <- 18
jzl_min <- 19; jzl_max <- 24

# --- Required: seqtab_taxnamed_ordered must exist (samples x taxonomy-columns) ---
if(!exists("seqtab_taxnamed_ordered")) {
  stop("seqtab_taxnamed_ordered not found. Run ASV->taxonomy renaming and sample sorting first.")
}

# 1) Aggregate to Family (if you already have fam_rel from previous pipeline, skip this block)
extract_family <- function(taxstring) {
  parts <- strsplit(as.character(taxstring), ";")[[1]]
  parts <- trimws(parts)
  if(length(parts) >= 5 && parts[5] != "") return(parts[5])
  parts_nonempty <- parts[parts != ""]
  if(length(parts_nonempty) >= 1) return(tail(parts_nonempty, 1))
  return("Unclassified")
}
families <- vapply(colnames(seqtab_taxnamed_ordered), extract_family, FUN.VALUE = character(1), USE.NAMES = FALSE)

mat_t <- t(as.matrix(seqtab_taxnamed_ordered))   # rows = taxa-columns, cols = samples
rownames(mat_t) <- families
family_rowsum <- rowsum(mat_t, group = rownames(mat_t))  # collapse by family
fam_counts <- t(family_rowsum)                         # samples x family

# 2) convert to relative abundance per sample (proportions)
row_sums <- rowSums(fam_counts)
fam_rel <- sweep(fam_counts, 1, row_sums, FUN = "/")   # rows = samples, cols = Family

library(dplyr)
library(tidyr)
# 3) long form and group assignment (strict from numeric SampleID in rowname)
df_long <- as.data.frame(fam_rel, stringsAsFactors = FALSE) %>%
  mutate(Sample = rownames(fam_rel)) %>%
  pivot_longer(-Sample, names_to = "Family", values_to = "RelAbund") %>%
  mutate(SampleNum = as.integer(sub("^([0-9]+).*", "\\1", Sample)),
         Group = case_when(
           !is.na(SampleNum) & SampleNum >= control_min & SampleNum <= control_max ~ "Control",
           !is.na(SampleNum) & SampleNum >= jzl_min & SampleNum <= jzl_max ~ "JZL",
           TRUE ~ NA_character_
         )) %>%
  filter(!is.na(Group))

# 4) compute summary stats per Family & Group
summary_df <- df_long %>%
  group_by(Family, Group) %>%
  summarise(mean_abund = mean(RelAbund, na.rm = TRUE),
            sd_abund   = sd(RelAbund, na.rm = TRUE),
            n = n(), .groups = "drop")

# 5) compute metric of difference between groups
# pivot wider so we have mean_control and mean_jzl per Family
wide_means <- summary_df %>%
  select(Family, Group, mean_abund) %>%
  pivot_wider(names_from = Group, values_from = mean_abund, values_fill = 0)

# ensure columns exist
if(!("Control" %in% colnames(wide_means))) wide_means$Control <- 0
if(!("JZL" %in% colnames(wide_means))) wide_means$JZL <- 0

if(metric == "absdiff") {
  wide_means <- wide_means %>%
    mutate(metric_val = abs(Control - JZL))
} else if(metric == "log2fc") {
  wide_means <- wide_means %>%
    mutate(metric_val = log2((Control + pseudocount) / (JZL + pseudocount)))
  # If you want magnitude regardless of direction, use abs(log2fc)
  # wide_means$metric_val_abs <- abs(wide_means$metric_val)
} else {
  stop("metric must be 'absdiff' or 'log2fc'")
}

# 6) select top families by metric (largest absolute difference or largest absolute log2fc)
if(metric == "absdiff") {
  top_fams <- wide_means %>% arrange(desc(metric_val)) %>% pull(Family) %>% head(top_n_diff)
} else { # log2fc: choose top by absolute fold-change if many in both directions
  top_fams <- wide_means %>% mutate(metric_abs = abs(metric_val)) %>% arrange(desc(metric_abs)) %>% pull(Family) %>% head(top_n_diff)
}

# 7) prepare data for plotting (means/sd for just those families)
summary_df2 <- summary_df %>% filter(Family %in% top_fams)
df_long2   <- df_long %>% filter(Family %in% top_fams)

# order families for plotting: put largest metric on top
order_df <- wide_means %>% filter(Family %in% top_fams)
order_df <- order_df %>% mutate(order_val = if(metric=="absdiff") metric_val else abs(metric_val)) %>%
  arrange(desc(order_val))
plot_levels <- order_df$Family
# ensure factor levels: reverse so top appears at top when plotting without coord flip
summary_df2$Family <- factor(summary_df2$Family, levels = rev(plot_levels))
df_long2$Family    <- factor(df_long2$Family, levels = levels(summary_df2$Family))

# 8) Plot (same horizontal grouped bar layout; bars left->right small->large)
library(ggplot2)
pseudocount_for_plot <- 1e-6
p <- ggplot() +
  geom_col(data = summary_df2,
           aes(x = mean_abund + pseudocount_for_plot, y = Family, fill = Group),
           position = position_dodge(width = 0.8), width = 0.7, color = "black", orientation = "y") +
  geom_errorbar(data = summary_df2,
                aes(xmin = pmax(mean_abund - sd_abund + pseudocount_for_plot, pseudocount_for_plot),
                    xmax = mean_abund + sd_abund + pseudocount_for_plot,
                    y = Family, group = Group),
                position = position_dodge(width = 0.8),
                height = 0.25, orientation = "y") +
  geom_point(data = df_long2,
             aes(x = RelAbund + pseudocount_for_plot, y = Family, color = Group),
             position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.8),
             size = 1.0, alpha = 0.9) +
  scale_fill_manual(values = c("Control" = "grey60", "JZL" = "tomato3")) +
  scale_color_manual(values = c("Control" = "grey20", "JZL" = "red3")) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 0.01)) +
  theme_bw(base_size = 13) +
  labs(x = "Relative abundance (linear)", y = "", title = paste0("Top ", top_n_diff, " families by ", metric)) +
  theme(legend.position = "right",
        axis.text.y = element_text(angle = 0, hjust = 1, size = 10),
        panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        plot.title = element_text(hjust = 0.5))

print(p)
ggsave("Top 20 Diff.png", p,
       width = 8, height = 5, dpi = 600, bg = "white")


#I want to pull out specific bacteria familes: enterobacteriaceae clostridiaceae, Lactobacilleaceae, and Enterococcacaea

# ---- Libraries ----
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)

# ---- User choices ----
families_to_plot <- c("Enterobacteriaceae", "Clostridiaceae", "Lactobacillaceae", "Enterococcaceae")
control_range <- 1:18
jzl_range <- 19:24
save_plots <- TRUE
out_prefix <- "familybar"   # files will be familybar_Enterobacteriaceae.png etc.
plot_width <- 5
plot_height <- 5
pseudocount <- 1e-9   # tiny to avoid exact zeros when computing logs (not used here but safe)

# ---- Helper: function to extract family from taxonomy strings ----
extract_family <- function(taxstring) {
  parts <- strsplit(as.character(taxstring), ";")[[1]]
  parts <- trimws(parts)
  if(length(parts) >= 5 && nzchar(parts[5])) return(parts[5])
  parts_nonempty <- parts[parts != ""]
  if(length(parts_nonempty) >= 1) return(tail(parts_nonempty, 1))
  return("Unclassified")
}

# ---- Build seqtab_taxnamed_ordered if not already present ----
if(!exists("seqtab_taxnamed_ordered")) {
  if(!exists("seqtab.nochim") || !exists("taxa")) stop("Need either seqtab_taxnamed_ordered OR both seqtab.nochim and taxa in the environment.")
  # build taxonomy strings from taxa
  tax_df <- as.data.frame(taxa, stringsAsFactors = FALSE)
  asv_cols <- colnames(seqtab.nochim)
  make_tax_string_full <- function(asv) {
    if(!asv %in% rownames(tax_df)) return(asv)
    ranks <- tax_df[asv, , drop = TRUE]
    ranks <- ranks[!is.na(ranks) & ranks != ""]
    if(length(ranks) == 0) return(asv)
    paste(ranks, collapse = ";")
  }
  tax_strings <- vapply(asv_cols, make_tax_string_full, FUN.VALUE = character(1))
  seqtab_taxnamed <- as.matrix(seqtab.nochim)
  colnames(seqtab_taxnamed) <- make.unique(tax_strings, sep = "_")
  # reorder samples numerically by rowname if possible
  sample_names <- rownames(seqtab_taxnamed)
  sample_nums <- as.integer(sub("^([0-9]+).*","\\1", sample_names))
  ord <- order(sample_nums, na.last = TRUE)
  seqtab_taxnamed_ordered <- seqtab_taxnamed[ord, , drop = FALSE]
  rownames(seqtab_taxnamed_ordered) <- sample_names[ord]
  rm(seqtab_taxnamed)
} else {
  # make sure it's a matrix
  seqtab_taxnamed_ordered <- as.matrix(seqtab_taxnamed_ordered)
}

# ---- Aggregate to Family level ----
taxcols <- colnames(seqtab_taxnamed_ordered)
families_vec <- vapply(taxcols, extract_family, FUN.VALUE = character(1), USE.NAMES = FALSE)
mat_t <- t(as.matrix(seqtab_taxnamed_ordered))    # rows = taxa-columns, cols = samples
rownames(mat_t) <- families_vec
family_rowsum <- rowsum(mat_t, group = rownames(mat_t))  # collapse by Family
fam_counts <- t(family_rowsum)   # samples x family

# ---- Convert to relative abundance per sample ----
row_sums <- rowSums(fam_counts)
if(any(row_sums == 0)) warning("One or more samples have total 0 at family level; relative abundance will contain NaN for them.")
fam_rel <- sweep(fam_counts, 1, row_sums, FUN = "/")   # proportions (0-1)

# ---- Make long form and assign Group from numeric rowname part ----
df_long <- as.data.frame(fam_rel, stringsAsFactors = FALSE) %>%
  mutate(Sample = rownames(fam_rel)) %>%
  pivot_longer(-Sample, names_to = "Family", values_to = "RelAbund") %>%
  mutate(SampleNum = as.integer(sub("^([0-9]+).*","\\1", Sample)),
         Group = case_when(
           !is.na(SampleNum) & SampleNum %in% control_range ~ "Control",
           !is.na(SampleNum) & SampleNum %in% jzl_range     ~ "JZL",
           TRUE ~ NA_character_
         )) %>%
  filter(!is.na(Group))

# normalized Group factor and color mapping
df_long$Group <- factor(df_long$Group, levels = c("Control","JZL"))
fill_colors <- c("Control" = "grey60", "JZL" = "tomato3")
point_colors <- c("Control" = "grey30", "JZL" = "red3")

# ---- Make one plot per requested family ----
plots_list <- list()
for(fam in families_to_plot) {
  # case-insensitive matching of family names
  fam_matches <- unique(df_long$Family)[grepl(tolower(fam), tolower(unique(df_long$Family)))]
  if(length(fam_matches) == 0) {
    message("Family '", fam, "' not found in data. Skipping.")
    next
  }
  # if multiple matches (rare), pick exact match if present otherwise take first
  chosen_family <- if(fam %in% fam_matches) fam else fam_matches[1]
  df_fam <- df_long %>% filter(Family == chosen_family)
  if(nrow(df_fam) == 0) {
    message("No rows for family '", chosen_family, "'. Skipping.")
    next
  }
  # compute summary (mean +/- sd) by group
  sum_df <- df_fam %>%
    group_by(Group) %>%
    summarize(mean_abund = mean(RelAbund, na.rm = TRUE),
              sd_abund   = sd(RelAbund, na.rm = TRUE),
              n = n(), .groups = "drop")
  # ensure both groups present in summary (fill zeros if needed)
  if(!"Control" %in% sum_df$Group) sum_df <- bind_rows(sum_df, tibble(Group="Control", mean_abund=0, sd_abund=0, n=0))
  if(!"JZL" %in% sum_df$Group) sum_df <- bind_rows(sum_df, tibble(Group="JZL", mean_abund=0, sd_abund=0, n=0))
  sum_df$Group <- factor(sum_df$Group, levels = c("Control","JZL"))
  
  # plotting
  p <- ggplot() +
    geom_col(data = sum_df, aes(x = Group, y = mean_abund, fill = Group),
             width = 0.6, color = NA) +
    geom_errorbar(data = sum_df,
                  aes(x = Group, ymin = pmax(mean_abund - sd_abund, 0), ymax = mean_abund + sd_abund),
                  width = 0.2) +
    geom_jitter(data = df_fam, aes(x = Group, y = RelAbund, color = Group),
                width = 0.12, size = 2, alpha = 0.9) +
    scale_fill_manual(values = fill_colors) +
    scale_color_manual(values = point_colors) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 0.1)) +
    theme_bw(base_size = 13) +
    labs(title = chosen_family, x = "Group", y = "Relative abundance") +
    theme(legend.position = "none",
          plot.title = element_text(hjust = 0.5))
  
  print(p)   # shows plot in RStudio/plots pane
  plots_list[[chosen_family]] <- p
  
  if(save_plots) {
    fname <- paste0(out_prefix, "_", gsub("[^A-Za-z0-9]", "_", chosen_family), ".png")
    ggsave(fname, p, width = plot_width, height = plot_height, dpi = 300)
    message("Saved: ", fname)
  }
}

# ---- Output: list of ggplot objects ----
plots_list



