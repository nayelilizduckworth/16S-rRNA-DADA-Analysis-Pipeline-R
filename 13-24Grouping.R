#DADA2 Analysis of Ellermann 16S Data
#09/29/2025
#Nayeli Duckworth

install.packages("tidyverse")
library(tidyverse)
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
library(Biostrings); packageVersion("Biostrings")
library(phyloseq)   # for sample_data()
library(dplyr)
library(tidyr)
library(scales)
install.packages("microbiome")
library(microbiome)
library(ggrepel)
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

# 1) Read mapping file robustly
map.path <- "~/Documents/Nayeli/Analysis/MappingFile.txt"
map_raw <- read.table(map.path,
                      header = TRUE,
                      sep = "",
                      stringsAsFactors = FALSE,
                      comment.char = "",
                      strip.white = TRUE)

# Remove leading '#' in column names if present
colnames(map_raw) <- sub("^#", "", colnames(map_raw))

# If the mapping file used X.SampleID, rename to SampleID
if("X.SampleID" %in% colnames(map_raw)) {
  colnames(map_raw)[colnames(map_raw) == "X.SampleID"] <- "SampleID"
}

# Ensure we have SampleID and Group columns
if(!all(c("SampleID", "Group") %in% colnames(map_raw))) {
  stop("Mapping file must contain columns named 'SampleID' and 'Group'. Colnames found: ",
       paste(colnames(map_raw), collapse = ", "))
}

# Make SampleID character and set rownames to SampleID for easy subsetting
map_raw$SampleID <- as.character(map_raw$SampleID)
rownames(map_raw) <- map_raw$SampleID

message("Read mapping file: rows=", nrow(map_raw), " cols=", ncol(map_raw))
message("SampleID examples from mapping file: ", paste(head(map_raw$SampleID, 8), collapse = ", "))

# 2) Filter seqtab.nochim to keep sample numeric IDs 13:24
if(!exists("seqtab.nochim")) stop("seqtab.nochim not found. Load it before running this block.")

# Backup (safe)
seqtab.nochim_backup <- seqtab.nochim

# Extract numeric sample id from rownames (robust)
orig_sample_names <- rownames(seqtab.nochim)
sample_nums <- as.integer(sub("^([0-9]+).*", "\\1", orig_sample_names))

# Define keep IDs (explicit)
keep_ids <- 13:24

# Logical mask for rows where numeric id is in keep_ids
keep_mask <- !is.na(sample_nums) & (sample_nums %in% keep_ids)
if(sum(keep_mask) == 0) stop("No seqtab.nochim samples matched numeric IDs 13:24. Check rowname formats in seqtab.nochim.")

# Subset and reorder numerically by the extracted numeric IDs
seqtab.nochim_filtered <- seqtab.nochim[keep_mask, , drop = FALSE]
filtered_names <- rownames(seqtab.nochim_filtered)
filtered_nums <- as.integer(sub("^([0-9]+).*","\\1", filtered_names))
ord <- order(filtered_nums, na.last = TRUE)
seqtab.nochim_filtered <- seqtab.nochim_filtered[ord, , drop = FALSE]

# Normalize the sample rownames to be exactly the numeric IDs as character (so they match mapping SampleID)
new_sample_ids <- as.character(as.integer(sub("^([0-9]+).*","\\1", rownames(seqtab.nochim_filtered))))
rownames(seqtab.nochim_filtered) <- new_sample_ids

message("seqtab.nochim filtered: kept ", nrow(seqtab.nochim_filtered), " samples. New sample IDs (examples): ",
        paste(head(rownames(seqtab.nochim_filtered), 8), collapse = ", "))

# 3) Sync map_raw to seqtab.nochim_filtered (keep and reorder)
common_samples <- intersect(rownames(seqtab.nochim_filtered), rownames(map_raw))
if(length(common_samples) == 0) {
  stop("No common sample names between filtered seqtab.nochim and mapping file. Check naming conventions.")
}
# Subset mapping to only the common ones and reorder to match seqtab.nochim_filtered
map_filtered <- map_raw[common_samples, , drop = FALSE]
map_filtered <- map_filtered[rownames(seqtab.nochim_filtered), , drop = FALSE]  # ensure same order

message("Mapping rows after sync: ", nrow(map_filtered), ". Groups present: ", paste(names(table(map_filtered$Group)), collapse = ", "))

# 4) Build samdf (data.frame) for phyloseq
# Ensure Group column present
if(!"Group" %in% colnames(map_filtered)) stop("map_filtered missing 'Group' column after sync.")
samdf <- data.frame(Group = map_filtered$Group, stringsAsFactors = FALSE)
rownames(samdf) <- rownames(map_filtered)

# Quick checks: samples match
if(!all(rownames(samdf) == rownames(seqtab.nochim_filtered))) {
  stop("After syncing, sample names/order still do not match between samdf and seqtab.nochim_filtered.")
}
message("samdf built and matches seqtab.nochim_filtered: n=", nrow(samdf))

# 5) (Optional) If your seqtab.nochim_filtered rownames earlier had suffixes and you prefer the original full names in map,
#    you can keep a mapping vector. We already used numeric IDs to sync; that's robust.

# 6) Build phyloseq object
# Ensure taxa object exists and matches columns of seqtab.nochim_filtered (ASV names)
if(!exists("taxa")) {
  warning("taxa object not found. Building phyloseq without tax_table (you can add it later if available).")
  ps <- phyloseq(otu_table(seqtab.nochim_filtered, taxa_are_rows = FALSE),
                 sample_data(samdf))
} else {
  # If taxa rows are ASV sequence names that match column names of seqtab.nochim_backup,
  # ensure columns of seqtab.nochim_filtered match rownames(taxa) or are columns already taxonomy-named.
  ps <- phyloseq(otu_table(seqtab.nochim_filtered, taxa_are_rows = FALSE),
                 sample_data(samdf),
                 tax_table(as.matrix(taxa)))   # ensure taxa is a matrix
}

message("phyloseq object 'ps' created. Samples: ", nsamples(ps), ", taxa: ", ntaxa(ps))

# 7) Final diagnostics (print small summaries)
message("Sample groups (counts):")
print(table(sample_data(ps)$Group))
message("First few sample names in ps:")
print(sample_names(ps)[1: min(10, nsamples(ps))])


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


# compute richness metrics (Shannon, Simpson) from ps
rich_df <- phyloseq::estimate_richness(ps, measures = c("Shannon", "Simpson"))
rich_df$Sample <- rownames(rich_df)


# ensure a single Sample column (add only if missing)
if(!"Sample" %in% colnames(rich_df)) {
  rich_df$Sample <- rownames(rich_df)
} else {
  # if Sample exists, ensure there's no duplicate column names
  if(sum(colnames(rich_df) == "Sample") > 1) {
    stop("rich_df already contains multiple 'Sample' columns — please inspect rich_df column names.")
  }
}

# build sample metadata frame robustly and ensure single Sample column
sdat <- as.data.frame(sample_data(ps))
if(!"Sample" %in% colnames(sdat)) sdat$Sample <- rownames(sdat)
if(sum(colnames(sdat) == "Sample") > 1) stop("sample metadata has duplicate 'Sample' column names; fix before joining.")

# pivot richness to long format and join to metadata
plot_df <- rich_df %>%
  select(Sample, any_of(c("Shannon", "Simpson"))) %>%   # pick only Sample + metrics (avoid duplicating other cols)
  pivot_longer(cols = c("Shannon", "Simpson"), names_to = "Metric", values_to = "Value") %>%
  left_join(sdat, by = "Sample")

# quick sanity checks
if(any(duplicated(plot_df$Sample))) message("Note: plot_df contains duplicated Sample rows (expected after pivot_longer across metrics).")
if(!"Group" %in% colnames(plot_df)) stop("After join, 'Group' column is missing from plot_df. Check sample_data(ps).")


# ensure Group is a factor with desired order
plot_df$Group <- factor(plot_df$Group, levels = c("Control", "JZL"))

# Plot: boxplot (no outliers drawn) + jittered sample points (one per sample)
p_alpha <- ggplot(plot_df, aes(x = Group, y = Value, color = Group)) +
  geom_boxplot(aes(fill = Group), alpha = 0.25, color = "black", outlier.shape = NA, width = 0.6) +
  geom_jitter(aes(color = Group), width = 0.15, height = 0, size = 3, alpha = 0.9) +
  facet_wrap(~ Metric, scales = "free_y") +
  scale_color_manual(values = c("Control" = "grey30", "JZL" = "#D73027")) +
  scale_fill_manual(values  = c("Control" = "grey60", "JZL" = "#FC4E2A")) +
  theme_bw(base_size = 14) +
  labs(title = "Alpha Diversity (Shannon & Simpson)",
       x = "Group",
       y = "Diversity index") +
  theme(
    axis.title = element_text(size = 14, face = "bold"),
    axis.text  = element_text(size = 12, color = "black"),
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    legend.position = "none",
    panel.grid.major = element_line(color = "gray70", linewidth = 0.4),
    panel.grid.minor = element_line(color = "gray85", linewidth = 0.3, linetype = "dotted")
  )

print(p_alpha)

# optional: save high-res
ggsave("AlphaDiversity_points_boxplot.png", p_alpha, width = 7, height = 4.5, dpi = 600, bg = "white")
# --------------------------------------------------------------------------------------------


# Save high-resolution figure (optional)
ggsave("AlphaDiversity_Shannon_Simpson_highquality.png", p_alpha,
       width = 6, height = 5, dpi = 600, bg = "white")
# ---------------------------------------------
# ---------------------------------------------
# Alpha diversity (Shannon & Simpson)
# Control = gray, JZL = red
# No box outlines (points only)
# ---------------------------------------------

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
# -----------------------------------------------
# Compute Shannon & Simpson alpha diversity t-tests
# -----------------------------------------------


# 1. Calculate alpha diversity measures
alpha_df <- estimate_richness(ps, measures = c("Shannon", "Simpson"))

# Add group info from sample_data
alpha_df$Sample <- rownames(alpha_df)
meta_df <- as.data.frame(sample_data(ps))
meta_df$Sample <- rownames(meta_df)

# Merge to include group
alpha_df <- left_join(alpha_df, meta_df, by = "Sample")

# Check we have a Group column
if(!"Group" %in% colnames(alpha_df)) stop("Group column not found in sample_data(ps).")

# 2. Run unpaired t-tests for each metric
# Ensure Group is a factor with two levels: Control and JZL
alpha_df$Group <- factor(alpha_df$Group, levels = c("Control", "JZL"))

# Shannon
t_shannon <- t.test(Shannon ~ Group, data = alpha_df, var.equal = FALSE)  # Welch t-test
# Simpson
t_simpson <- t.test(Simpson ~ Group, data = alpha_df, var.equal = FALSE)

# 3. Print results
message("=== Shannon Diversity t-test ===")
print(t_shannon)
message("=== Simpson Diversity t-test ===")
print(t_simpson)

# 4. Optional: Make a tidy summary table
t_results <- data.frame(
  Metric = c("Shannon", "Simpson"),
  t_statistic = c(t_shannon$statistic, t_simpson$statistic),
  df = c(t_shannon$parameter, t_simpson$parameter),
  p_value = c(t_shannon$p.value, t_simpson$p.value),
  mean_Control = c(
    mean(alpha_df$Shannon[alpha_df$Group == "Control"], na.rm = TRUE),
    mean(alpha_df$Simpson[alpha_df$Group == "Control"], na.rm = TRUE)
  ),
  mean_JZL = c(
    mean(alpha_df$Shannon[alpha_df$Group == "JZL"], na.rm = TRUE),
    mean(alpha_df$Simpson[alpha_df$Group == "JZL"], na.rm = TRUE)
  )
)

print(t_results)

#Metric      t_statistic   df     p_value     mean_Control  mean_JZL
#1 Shannon   -1.756263    9.86567 0.1099770    3.7546217    4.0427551
#2 Simpson   -1.707033    7.16697 0.1305773    0.9459666    0.9633751


# 1. Compute NMDS using Bray–Curtis distances on relative abundances
# ---------- Fixed NMDS plotting block (copy-paste to replace your existing block) ----------

# 1. Compute NMDS using Bray–Curtis distances on relative abundances
ps.prop <- transform_sample_counts(ps, function(x) if(sum(x) > 0) x / sum(x) else x)
ord.nmds.bray <- ordinate(ps.prop, method = "NMDS", distance = "bray")

# Robust NMDS plot with explicit merge of sample metadata
library(phyloseq)
library(vegan)    # for scores()
library(ggplot2)
if(requireNamespace("ggrepel", quietly = TRUE)) library(ggrepel)

# 1) Compute NMDS on relative abundances
ps.prop <- transform_sample_counts(ps, function(x) if(sum(x) > 0) x / sum(x) else x)
ord.nmds.bray <- ordinate(ps.prop, method = "NMDS", distance = "bray")

# 2) Extract NMDS sample scores (works reliably for vegan::metaMDS objects)
scores_mat <- vegan::scores(ord.nmds.bray, display = "sites")
ord_df <- as.data.frame(scores_mat)
ord_df$Sample <- rownames(ord_df)

# 3) Extract sample metadata and ensure Sample column
sd_df <- as.data.frame(sample_data(ps.prop))
sd_df$Sample <- rownames(sd_df)

# 4) Merge explicitly by Sample (preserves ordination order)
merged <- merge(ord_df, sd_df, by = "Sample", all.x = TRUE, sort = FALSE)

# 5) Diagnostics: check Group presence and try simple fixes if missing
if(!"Group" %in% colnames(merged) || all(is.na(merged$Group))) {
  message("Warning: 'Group' missing or all NA after merge. Attempting fixes...")
  # trim whitespace if present
  if("Group" %in% colnames(merged)) merged$Group <- trimws(as.character(merged$Group))
  # try to fill from external samdf/map_raw by numeric ID if available
  get_num <- function(x) as.integer(sub("^([0-9]+).*","\\1", x))
  ord_nums <- get_num(merged$Sample)
  filled <- FALSE
  if(exists("samdf") && is.data.frame(samdf) && "Group" %in% colnames(samdf)) {
    msg <- "Trying to match merged$Sample to rownames(samdf) by numeric ID..."
    message(msg)
    mm <- match(ord_nums, get_num(rownames(samdf)))
    to_fill <- which(is.na(merged$Group) & !is.na(mm))
    if(length(to_fill) > 0) {
      merged$Group[to_fill] <- as.character(samdf[mm[to_fill], "Group"])
      filled <- TRUE
    }
  }
  if(!filled && exists("map_raw") && is.data.frame(map_raw) && "Group" %in% colnames(map_raw)) {
    message("Trying numeric-ID match using map_raw...")
    mm2 <- match(ord_nums, get_num(rownames(map_raw)))
    to_fill2 <- which(is.na(merged$Group) & !is.na(mm2))
    if(length(to_fill2) > 0) {
      merged$Group[to_fill2] <- as.character(map_raw[mm2[to_fill2], "Group"])
      filled <- TRUE
    }
  }
  # fallback: assign by numeric ranges you specified earlier
  if(any(is.na(merged$Group))) {
    message("Applying numeric-ID fallback: 13-18 -> Control, 19-24 -> JZL for any remaining NA samples.")
    merged$NumID <- ord_nums
    merged$Group[merged$NumID >= 13 & merged$NumID <= 18] <- "Control"
    merged$Group[merged$NumID >= 19 & merged$NumID <= 24] <- "JZL"
  }
}

# Final check
if(!"Group" %in% colnames(merged)) stop("Unable to find/create a 'Group' column for plotting. Inspect sample names and mapping.")
message("Group distribution after merging/fixes:")
print(table(merged$Group, useNA = "ifany"))

# 6) Normalize and factor Group
merged$Group <- as.character(merged$Group)
merged$Group <- ifelse(tolower(merged$Group) %in% c("control","ctrl","pre"), "Control", merged$Group)
merged$Group <- ifelse(tolower(merged$Group) %in% c("jzl","treat","post-jzl","postjzl"), "JZL", merged$Group)
merged$Group <- factor(merged$Group, levels = c("Control", "JZL"))

# 7) Plot (ggplot2) with filled ellipses
p_nmds <- ggplot(merged, aes(x = NMDS1, y = NMDS2, color = Group, fill = Group)) +
  geom_point(size = 4, alpha = 0.95) +
  stat_ellipse(aes(group = Group), geom = "polygon", alpha = 0.18, level = 0.95, type = "t", show.legend = FALSE) +
  scale_color_manual(values = c("Control" = "grey30", "JZL" = "#D73027"), na.value = "black") +
  scale_fill_manual(values  = c("Control" = "grey60", "JZL" = "#FC4E2A"), na.value = "grey80") +
  theme_bw(base_size = 14) +
  labs(title = "NMDS (Bray–Curtis distance)", x = "NMDS1", y = "NMDS2", color = "Group") +
  theme(
    axis.line = element_line(colour = "black", size = 1),
    panel.grid.major = element_line(color = "gray50", linewidth = 0.8),
    panel.grid.minor = element_line(color = "gray65", linewidth = 0.6, linetype = "dotted"),
    panel.background = element_rect(fill = "white", color = "black", linewidth = 1),
    axis.title = element_text(size = 28, face = "bold"),
    axis.text = element_text(size = 24, color = "black"),
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
    legend.position = "top"
  )
p_nmds <- p_nmds + theme(plot.margin = margin(10, 20, 10, 10))  # top, right, bottom, left in "pt"
print(p_nmds)

ggsave("BrayCurtis_NMDS_fixed.png", p_nmds, width = 6, height = 5, dpi = 600, bg = "white")


# ---------------------------------------------

#
# 0. quick diagnostics (optional but helpful)
message("Sample variables in ps (original):")
print(sample_variables(ps))
message("First rows of sample_data(ps):")
print(head(as.data.frame(sample_data(ps)), 10))

# 1. compute top taxa and prune, same as your block
top20 <- names(sort(taxa_sums(ps), decreasing = TRUE))[1:20]
ps.top20 <- transform_sample_counts(ps, function(OTU) OTU / sum(OTU))
ps.top20 <- prune_taxa(top20, ps.top20)

# 2. Ensure the sample_data in ps.top20 has a SampleID column (derived from rownames)
sd_top20 <- as.data.frame(sample_data(ps.top20))
# if SampleID already exists but is different, overwrite with rownames to guarantee matching
sd_top20$SampleID <- rownames(sd_top20)

# put it back into the phyloseq object
sample_data(ps.top20) <- sample_data(sd_top20)

# 3. Quick check that Group exists too
if(!"Group" %in% sample_variables(ps.top20)) {
  stop("No 'Group' variable found in sample_data(ps.top20). Add Group to sample_data(ps) before plotting.")
}
message("Sample variables in ps.top20 (after adding SampleID):")
print(sample_variables(ps.top20))
message("SampleID examples: ", paste(head(sd_top20$SampleID, 8), collapse = ", "))

# 4. Optional: reorder SampleID factor so facet ordering is reasonable (keeps sample order)
#    This makes sample ordering consistent left-to-right within each facet.
sample_order <- rownames(as.data.frame(sample_data(ps.top20)))   # numeric-like order
sample_data(ps.top20)$SampleID <- factor(as.character(sample_data(ps.top20)$SampleID),
                                         levels = sample_order)

# 5. Now plot (one bar per sample, colored by Family; facet by Group)
library(ggplot2)
p_bar <- plot_bar(ps.top20, x = "SampleID", fill = "Family") +
  facet_wrap(~ Group, scales = "free_x", nrow = 1) +
  theme_minimal(base_size = 12) +
  labs(title = "Top 20 Taxa by Sample", x = "SampleID", y = "Relative Abundance") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 8),
        legend.position = "right",
        plot.title = element_text(hjust = 0.5))

print(p_bar)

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
             size = 1, alpha = 0.9) +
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


#new method of finding difference. 
# ---- Taxon-wise log-relative abundance + test (drop-in) ----
# Requirements: seqtab_taxnamed_ordered exists (samples x taxa counts), and libraries below
# ---- Taxon-wise log-relative abundance + Welch t-tests + plotting (fixed) ----
library(dplyr)
library(tidyr)
library(ggplot2)
library(stats)

# USER SETTINGS (adjust if needed)
control_ids <- 13:18      # numeric sample IDs that define Controls
jzl_ids     <- 19:24     # numeric sample IDs that define JZL
pseudocount <- 1e-6      # tiny value to avoid log(0)
top_n_plot  <- 20        # number of taxa to plot
select_by   <- "abslog2fc" # "abundance" or "abslog2fc"

# sanity
if(!exists("seqtab_taxnamed_ordered")) stop("seqtab_taxnamed_ordered not found.")

# 1) Relative abundance per sample
mat <- as.matrix(seqtab_taxnamed_ordered)
row_sums <- rowSums(mat)
rel <- sweep(mat, 1, row_sums, FUN = "/")           # fractions (0..1)

# 2) Log2 transform of relative abundance
log_rel <- log2(rel + pseudocount)

# 3) Long-format data.frame + Group assignment
df_long <- as.data.frame(rel, check.names = FALSE) %>%
  mutate(Sample = rownames(rel)) %>%
  pivot_longer(cols = -Sample, names_to = "Taxon", values_to = "RelAbund")

log_long <- as.data.frame(log_rel, check.names = FALSE) %>%
  mutate(Sample = rownames(log_rel)) %>%
  pivot_longer(cols = -Sample, names_to = "Taxon", values_to = "Log2Rel")

df <- left_join(df_long, log_long, by = c("Sample","Taxon"))

df <- df %>%
  mutate(SampleNum = as.integer(sub("^([0-9]+).*","\\1", Sample)),
         Group = case_when(
           !is.na(SampleNum) & SampleNum %in% control_ids ~ "Control",
           !is.na(SampleNum) & SampleNum %in% jzl_ids     ~ "JZL",
           TRUE ~ NA_character_
         )) %>%
  filter(!is.na(Group))

# 4) Summarize and run Welch t-tests on Log2Rel
# permutation test function (two-sided, returns p-value)
perm_test_mean_diff <- function(x, g, nperm = 5000, seed = NULL) {
  if(!is.null(seed)) set.seed(seed)
  obs_diff <- abs(mean(x[g == "JZL"], na.rm = TRUE) - mean(x[g == "Control"], na.rm = TRUE))
  perm_diffs <- replicate(nperm, {
    g_perm <- sample(g)
    abs(mean(x[g_perm == "JZL"], na.rm = TRUE) - mean(x[g_perm == "Control"], na.rm = TRUE))
  })
  (sum(perm_diffs >= obs_diff, na.rm = TRUE) + 1) / (nperm + 1)  # +1 for inclusive p-value
}

taxa_list <- unique(df$Taxon)

res_list <- lapply(taxa_list, function(tax) {
  tmp <- df %>% filter(Taxon == tax)
  mean_control <- mean(tmp$RelAbund[tmp$Group == "Control"], na.rm = TRUE)
  mean_jzl     <- mean(tmp$RelAbund[tmp$Group == "JZL"], na.rm = TRUE)
  log2fc <- log2((mean_jzl + pseudocount) / (mean_control + pseudocount))
  
  vals_control <- tmp$Log2Rel[tmp$Group == "Control"]
  vals_jzl     <- tmp$Log2Rel[tmp$Group == "JZL"]
  
  n_control <- sum(!is.na(vals_control))
  n_jzl     <- sum(!is.na(vals_jzl))
  
  p_val <- NA_real_
  test_used <- NA_character_
  note <- NA_character_
  
  # require at least 2 observations per group to test
  if(n_control >= 2 && n_jzl >= 2) {
    var_control <- stats::var(vals_control, na.rm = TRUE)
    var_jzl     <- stats::var(vals_jzl, na.rm = TRUE)
    
    if(!is.na(var_control) && !is.na(var_jzl) && var_control > 0 && var_jzl > 0) {
      # both groups have variance -> Welch t-test
      t_res <- t.test(vals_jzl, vals_control, alternative = "two.sided", var.equal = FALSE)
      p_val <- t_res$p.value
      test_used <- "Welch t-test"
    } else {
      # one or both groups constant -> permutation fallback
      p_val <- perm_test_mean_diff(x = tmp$Log2Rel, g = tmp$Group, nperm = 5000, seed = 2025)
      test_used <- "permutation (mean diff)"
      note <- "Variance zero in one or both groups; used permutation fallback"
    }
  } else {
    note <- paste0("Insufficient samples: Control n=", n_control, ", JZL n=", n_jzl)
  }
  
  data.frame(
    Taxon = tax,
    mean_Control = mean_control,
    mean_JZL = mean_jzl,
    log2FC = log2fc,
    p_value = p_val,
    test_used = test_used,
    note = note,
    stringsAsFactors = FALSE
  )
})

res_df <- bind_rows(res_list)
res_df <- res_df %>% mutate(FDR = p.adjust(p_value, method = "fdr")) %>% arrange(FDR)

# quick look
print(head(res_df, 12))

# continue with plotting / writing out results_table as before
results_table <- res_df %>% select(Taxon, mean_Control, mean_JZL, log2FC, p_value, FDR, test_used, note)
write.csv(results_table, "taxa_group_diff_results_ttest_permutation.csv", row.names = FALSE)


#Same thing, but at a family level now 

# ---------- USER SETTINGS ----------
control_ids <- 13:18      # numeric sample IDs that define Controls
jzl_ids     <- 19:24      # numeric sample IDs that define JZL
pseudocount <- 1e-6       # tiny value to avoid log(0)
nperm_fallback <- 5000    # permutation replicates when variance = 0
seed_for_perm <- 2025
# -----------------------------------------------------------------------------------------------

if(!exists("seqtab_taxnamed_ordered")) stop("seqtab_taxnamed_ordered not found in the environment.")

# ---------- 0) helper: extract family from taxonomy string ----------
extract_family <- function(taxstring) {
  parts <- unlist(strsplit(as.character(taxstring), ";"))
  parts <- trimws(parts)
  # Family usually at index 5; fallback to last non-empty element
  if(length(parts) >= 5 && nzchar(parts[5])) return(parts[5])
  parts_nonempty <- parts[nzchar(parts)]
  if(length(parts_nonempty) >= 1) return(tail(parts_nonempty, 1))
  return("Unclassified")
}

# 1) Collapse ASV/full-taxon columns to Family
tax_strings <- colnames(seqtab_taxnamed_ordered)
families <- vapply(tax_strings, extract_family, FUN.VALUE = character(1), USE.NAMES = FALSE)

# transpose and rowsum by family
mat <- as.matrix(seqtab_taxnamed_ordered)   # samples x ASV-columns
mat_t <- t(mat)                             # rows = ASV, cols = samples
rownames(mat_t) <- families
family_rowsum <- rowsum(mat_t, group = rownames(mat_t))   # rows = unique families
fam_counts <- t(family_rowsum)              # samples x family

# 2) Relative abundance per sample (samples x family)
sample_totals <- rowSums(fam_counts)
if(any(sample_totals == 0)) warning("Some samples have zero total counts at family level; relative abundance will be NaN for those rows.")
fam_rel <- sweep(fam_counts, 1, sample_totals, FUN = "/")  # proportions 0..1

# 3) Log2 transform (for tests)
log_rel <- log2(fam_rel + pseudocount)

# 4) Build long dataframe and assign Group from numeric sample IDs
df_long <- as.data.frame(fam_rel, check.names = FALSE) %>%
  mutate(Sample = rownames(fam_rel)) %>%
  pivot_longer(cols = -Sample, names_to = "Family", values_to = "RelAbund")

log_long <- as.data.frame(log_rel, check.names = FALSE) %>%
  mutate(Sample = rownames(log_rel)) %>%
  pivot_longer(cols = -Sample, names_to = "Family", values_to = "Log2Rel")

df <- left_join(df_long, log_long, by = c("Sample", "Family"))

df <- df %>%
  mutate(SampleNum = as.integer(sub("^([0-9]+).*","\\1", Sample)),
         Group = case_when(
           !is.na(SampleNum) & SampleNum %in% control_ids ~ "Control",
           !is.na(SampleNum) & SampleNum %in% jzl_ids     ~ "JZL",
           TRUE ~ NA_character_
         )) %>%
  filter(!is.na(Group))

# 5) permutation helper (two-sided absolute mean-diff)
perm_test_mean_diff <- function(x, g, nperm = 5000, seed = NULL) {
  if(!is.null(seed)) set.seed(seed)
  obs_diff <- abs(mean(x[g == "JZL"], na.rm = TRUE) - mean(x[g == "Control"], na.rm = TRUE))
  perm_diffs <- replicate(nperm, {
    g_perm <- sample(g)
    abs(mean(x[g_perm == "JZL"], na.rm = TRUE) - mean(x[g_perm == "Control"], na.rm = TRUE))
  })
  (sum(perm_diffs >= obs_diff, na.rm = TRUE) + 1) / (nperm + 1)
}

# 6) iterate families and run tests
family_list <- sort(unique(df$Family))

res_list <- lapply(family_list, function(fam) {
  tmp <- df %>% filter(Family == fam)
  mean_control <- mean(tmp$RelAbund[tmp$Group == "Control"], na.rm = TRUE)
  mean_jzl     <- mean(tmp$RelAbund[tmp$Group == "JZL"], na.rm = TRUE)
  log2fc <- log2((mean_jzl + pseudocount) / (mean_control + pseudocount))
  
  vals_control <- tmp$Log2Rel[tmp$Group == "Control"]
  vals_jzl     <- tmp$Log2Rel[tmp$Group == "JZL"]
  
  n_control <- sum(!is.na(vals_control))
  n_jzl     <- sum(!is.na(vals_jzl))
  
  p_val <- NA_real_
  test_used <- NA_character_
  note <- NA_character_
  
  # require at least 2 observations per group to test
  if(n_control >= 2 && n_jzl >= 2) {
    var_control <- stats::var(vals_control, na.rm = TRUE)
    var_jzl     <- stats::var(vals_jzl, na.rm = TRUE)
    
    if(!is.na(var_control) && !is.na(var_jzl) && var_control > 0 && var_jzl > 0) {
      # both groups have variance -> Welch t-test
      t_res <- t.test(vals_jzl, vals_control, alternative = "two.sided", var.equal = FALSE)
      p_val <- t_res$p.value
      test_used <- "Welch t-test"
    } else {
      # one or both groups constant -> permutation fallback
      p_val <- perm_test_mean_diff(x = tmp$Log2Rel, g = tmp$Group, nperm = nperm_fallback, seed = seed_for_perm)
      test_used <- "permutation (mean diff)"
      note <- "Variance zero in one or both groups; used permutation fallback"
    }
  } else {
    note <- paste0("Insufficient samples: Control n=", n_control, ", JZL n=", n_jzl)
  }
  
  data.frame(
    Family = fam,
    mean_Control = mean_control,
    mean_JZL = mean_jzl,
    log2FC = log2fc,
    p_value = p_val,
    test_used = test_used,
    note = note,
    stringsAsFactors = FALSE
  )
})

res_df <- bind_rows(res_list)

# 7) multiple testing correction and ordering
res_df <- res_df %>% mutate(FDR = p.adjust(p_value, method = "fdr")) %>% arrange(FDR)

# 8) final results table
family_results_table <- res_df %>% select(Family, mean_Control, mean_JZL, log2FC, p_value, FDR, test_used, note)

# 9) quick look and save
message("Top results (first 12 rows):")
print(head(family_results_table, 12))
write.csv(family_results_table, "family_group_diff_results_ttest_permutation.csv", row.names = FALSE)

##########

#Now we are going to try to make a plot with the differences between groups
#I want to find a way to pull out those families with big differences between groups, no matter the abundance.

#### Select top families by difference between Control (1:18) and JZL (19:24) ####


# user options
control_ids <- 13:18
jzl_ids     <- 19:24
top_n <- 20
fill_cols  <- c("Control" = "grey60", "JZL" = "tomato3")
point_cols <- c("Control" = "grey20", "JZL" = "red3")
dodge_width <- 0.8

# 0) sanity checks and (if needed) rebuild fam-level long table
if(!exists("results_table") || !"Family" %in% colnames(results_table)) {
  message("results_table not found or missing Family column. Rebuilding family-level relative abundance table from seqtab_taxnamed_ordered...")
  if(!exists("seqtab_taxnamed_ordered")) stop("seqtab_taxnamed_ordered not found; cannot proceed.")
  # extract family same as used to build results_table
  extract_family <- function(taxstring) {
    parts <- unlist(strsplit(as.character(taxstring), ";"))
    parts <- trimws(parts)
    if(length(parts) >= 5 && nzchar(parts[5])) return(parts[5])
    parts_nonempty <- parts[nzchar(parts)]
    if(length(parts_nonempty) >= 1) return(tail(parts_nonempty, 1))
    return("Unclassified")
  }
  fams <- vapply(colnames(seqtab_taxnamed_ordered), extract_family, FUN.VALUE = character(1), USE.NAMES = FALSE)
  mat <- as.matrix(seqtab_taxnamed_ordered)
  mat_t <- t(mat); rownames(mat_t) <- fams
  fam_counts <- t(rowsum(mat_t, group = rownames(mat_t)))
  fam_rel <- sweep(fam_counts, 1, rowSums(fam_counts), FUN = "/")
  df_long <- as.data.frame(fam_rel, check.names = FALSE) %>%
    mutate(Sample = rownames(fam_rel)) %>%
    pivot_longer(-Sample, names_to = "Family", values_to = "RelAbund") %>%
    mutate(SampleNum = as.integer(sub("^([0-9]+).*","\\1", Sample)),
           Group = case_when(
             !is.na(SampleNum) & SampleNum %in% control_ids ~ "Control",
             !is.na(SampleNum) & SampleNum %in% jzl_ids     ~ "JZL",
             TRUE ~ NA_character_
           )) %>%
    filter(!is.na(Group))
  # if results_table missing, create a quick one (abs diff)
  results_table <- df_long %>%
    group_by(Family, Group) %>%
    summarize(mean_abund = mean(RelAbund, na.rm=TRUE), .groups = "drop") %>%
    pivot_wider(names_from = Group, values_from = mean_abund, values_fill = 0) %>%
    rename(mean_Control = Control, mean_JZL = JZL) %>%
    mutate(abs_diff = abs(mean_JZL - mean_Control)) %>%
    arrange(desc(abs_diff))
}

# 1) ensure results_table has Family and mean_Control/mean_JZL or abs_diff
if(!("Family" %in% colnames(results_table))) stop("results_table missing Family column.")
if(!("mean_Control" %in% colnames(results_table) && "mean_JZL" %in% colnames(results_table))) {
  if("abs_diff" %in% colnames(results_table)) {
    message("results_table lacks explicit mean_Control/mean_JZL but has abs_diff; will use results_table to pick top families and compute group stats from df_long.")
  } else {
    stop("results_table needs mean_Control & mean_JZL or abs_diff. Recreate results_table using the family diff script.")
  }
}

# 2) pick top families by abs difference (compute abs_diff if needed)
if(!("abs_diff" %in% colnames(results_table))) {
  results_table <- results_table %>% mutate(abs_diff = abs(mean_JZL - mean_Control))
}
top_fams <- results_table %>% arrange(desc(abs_diff)) %>% slice_head(n = top_n) %>% pull(Family)

# 3) prepare sample-level family table (df_long) if not present
if(!exists("df_long")) {
  # rebuild from seqtab_taxnamed_ordered (same as above)
  if(!exists("seqtab_taxnamed_ordered")) stop("seqtab_taxnamed_ordered not found; cannot build sample-level data.")
  extract_family <- function(taxstring) {
    parts <- unlist(strsplit(as.character(taxstring), ";"))
    parts <- trimws(parts)
    if(length(parts) >= 5 && nzchar(parts[5])) return(parts[5])
    parts_nonempty <- parts[nzchar(parts)]
    if(length(parts_nonempty) >= 1) return(tail(parts_nonempty, 1))
    return("Unclassified")
  }
  fams <- vapply(colnames(seqtab_taxnamed_ordered), extract_family, FUN.VALUE = character(1), USE.NAMES = FALSE)
  mat <- as.matrix(seqtab_taxnamed_ordered)
  mat_t <- t(mat); rownames(mat_t) <- fams
  fam_counts <- t(rowsum(mat_t, group = rownames(mat_t)))
  fam_rel <- sweep(fam_counts, 1, rowSums(fam_counts), FUN = "/")
  df_long <- as.data.frame(fam_rel, check.names = FALSE) %>%
    mutate(Sample = rownames(fam_rel)) %>%
    pivot_longer(-Sample, names_to = "Family", values_to = "RelAbund") %>%
    mutate(SampleNum = as.integer(sub("^([0-9]+).*","\\1", Sample)),
           Group = case_when(
             !is.na(SampleNum) & SampleNum %in% control_ids ~ "Control",
             !is.na(SampleNum) & SampleNum %in% jzl_ids     ~ "JZL",
             TRUE ~ NA_character_
           )) %>%
    filter(!is.na(Group))
}

# 4) compute group summary stats (mean, sd, n) for selected top families
summary_df <- df_long %>%
  filter(Family %in% top_fams) %>%
  group_by(Family, Group) %>%
  summarise(mean_abund = mean(RelAbund, na.rm = TRUE),
            sd_abund = sd(RelAbund, na.rm = TRUE),
            n = sum(!is.na(RelAbund)),
            .groups = "drop")

# 5) order families so largest abs_diff at top
family_order <- results_table %>% filter(Family %in% top_fams) %>% arrange(desc(abs_diff)) %>% pull(Family)
family_order <- rev(family_order)  # reverse so top appears at top of plot
summary_df$Family <- factor(summary_df$Family, levels = family_order)
summary_df$Group  <- factor(summary_df$Group, levels = c("Control","JZL"))

# 6) sample points data
plot_pts <- df_long %>%
  filter(Family %in% top_fams) %>%
  mutate(Family = factor(Family, levels = family_order),
         RelAbund = as.numeric(RelAbund))

# 7) build plot: bars = mean_abund, whisker = mean+sd, points aligned (no horizontal jitter), percent x axis
p_diff_family <- ggplot() +
  geom_col(data = summary_df,
           aes(x = mean_abund, y = Family, fill = Group),
           position = position_dodge(width = dodge_width),
           width = 0.6,
           color = "black", size = 0.25) +
  geom_errorbarh(data = summary_df,
                 aes(y = Family, xmin = mean_abund, xmax = mean_abund + sd_abund, group = Group),
                 position = position_dodge(width = dodge_width),
                 height = 0.25,
                 color = "black",
                 size = 0.3) +
  geom_point(data = plot_pts,
             aes(x = RelAbund, y = Family, color = Group),
             position = position_jitterdodge(jitter.width = 0, dodge.width = dodge_width, jitter.height = 0.12),
             size = 2, alpha = 0.95) +
  scale_fill_manual(values = fill_cols) +
  scale_color_manual(values = point_cols) +
  labs(title = paste0("Top ", length(top_fams), " families by absolute difference (Control vs JZL)"),
       x = "Relative abundance (%)", y = NULL) +
  theme_bw(base_size = 13) +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        plot.title = element_text(hjust = 0.5),
        legend.position = "right") +
  scale_x_continuous(labels = percent_format(accuracy = 0.01),
                     limits = c(0, NA),
                     expand = expansion(mult = c(0, 0.05)))

# 8) print and return
print(p_diff_family)
# done — p_diff_family is the ggplot object, results_table already contains the stats

# Optional: save
ggsave("family_top20_diff_plot.png", p_diff_family, width = 9, height = 7, dpi = 600)


# -------------------- Option A: Linear percent axis (zeros = 0) --------------------
library(dplyr); library(ggplot2); library(scales)

# Inputs required: summary_df and plot_pts as earlier, with RelAbund in proportions (0..1)
# summary_df: Family, Group, mean_abund, sd_abund
# plot_pts: Sample-level rows with RelAbund (0..1), Family, Group

# ----------------------------------------------------------------------------------------------------

# ------------------------------------------------------------------------------------------------



#log10 version
# params
pseudocount <- 1e-6
fill_cols  <- c("Control"="grey60","JZL"="tomato3")
point_cols <- c("Control"="grey20","JZL"="red3")
dodge_width <- 0.8
top_n <- 20
min_log_floor <- -6   # floor the minimum exponent to avoid huge shifts (10^-6 = 0.000001)

# Precondition: summary_df and plot_pts exist
if(!exists("summary_df") || !exists("plot_pts")) stop("summary_df and plot_pts must exist.")

# 1) compute log10 positions (positive with pseudocount)
summary_df <- summary_df %>%
  mutate(mean_pos = pmax(mean_abund, 0) + pseudocount,
         mean_plus_sd_pos = pmax(mean_abund + sd_abund, 0) + pseudocount,
         mean_log10 = log10(mean_pos),
         mean_plus_sd_log10 = log10(mean_plus_sd_pos))

plot_pts <- plot_pts %>%
  mutate(RelAbund_pos = pmax(RelAbund, 0) + pseudocount,
         RelAbund_log10 = log10(RelAbund_pos))

# 2) compute min/max log but cap min to floor
raw_min_log <- floor(min(c(plot_pts$RelAbund_log10, summary_df$mean_log10, summary_df$mean_plus_sd_log10), na.rm = TRUE))
raw_max_log <- ceiling(max(c(plot_pts$RelAbund_log10, summary_df$mean_log10, summary_df$mean_plus_sd_log10), na.rm = TRUE))
min_log <- max(raw_min_log, min_log_floor)
max_log <- raw_max_log
if(!is.finite(min_log)) min_log <- min_log_floor
if(!is.finite(max_log)) max_log <- 0

# 3) shift so plotted values >= 0
summary_df <- summary_df %>%
  mutate(mean_plot = mean_log10 - min_log,
         mean_plus_sd_plot = mean_plus_sd_log10 - min_log)

plot_pts <- plot_pts %>%
  mutate(RelAbund_plot = RelAbund_log10 - min_log)

# 4) prepare top family ordering (largest abs_diff on top)
if(exists("results_table") && "abs_diff" %in% colnames(results_table)) {
  fams <- results_table %>% arrange(desc(abs_diff)) %>% slice_head(n = top_n) %>% pull(Family)
} else {
  fams <- summary_df %>% group_by(Family) %>% summarise(m = mean(mean_abund, na.rm=TRUE), .groups="drop") %>%
    arrange(desc(m)) %>% slice_head(n = top_n) %>% pull(Family)
}
fams <- fams[fams %in% unique(summary_df$Family)]
family_levels_for_plot <- rev(fams)
summary_df$Family <- factor(summary_df$Family, levels = family_levels_for_plot)
plot_pts$Family <- factor(plot_pts$Family, levels = family_levels_for_plot)

# 5) tick positions (shifted) and labels (percent from original power-of-ten)
tick_logs <- seq(min_log, max_log, by = 1)
tick_positions <- tick_logs - min_log
tick_labels <- percent(10^tick_logs, accuracy = 0.01)

# 6) plot
p_shifted_log_cap <- ggplot() +
  geom_col(data = summary_df,
           aes(x = mean_plot, y = Family, fill = Group),
           position = position_dodge(width = dodge_width),
           width = 0.6,
           color = "black", size = 0.25) +
  geom_errorbarh(data = summary_df,
                 aes(y = Family, xmin = mean_plot, xmax = mean_plus_sd_plot, group = Group),
                 position = position_dodge(width = dodge_width),
                 height = 0.25, color = "black", size = 0.3) +
  geom_point(data = plot_pts,
             aes(x = RelAbund_plot, y = Family, color = Group),
             position = position_jitterdodge(jitter.width = 0, dodge.width = dodge_width, jitter.height = 0.12),
             size = 2, alpha = 0.95) +
  scale_fill_manual(values = fill_cols) +
  scale_color_manual(values = point_cols) +
  theme_bw(base_size = 13) +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        plot.title = element_text(hjust = 0.5),
        legend.position = "right") +
  labs(title = paste0("Top ", length(family_levels_for_plot),
                      " families by absolute difference (log10 axis, capped floor)"),
       x = paste0("Relative abundance (log10 scale, floor 10^", min_log, "); labels are percent"),
       y = NULL) +
  scale_x_continuous(breaks = tick_positions, labels = tick_labels,
                     limits = c(0, max(tick_positions) * 1.05),
                     expand = expansion(mult = c(0, 0.02))) +
  coord_cartesian(clip = "off")

print(p_shifted_log_cap)
# ---------------------------------------------------------------------------------------

# optional save:
ggsave("family_top20_diff_plot_shifted_log10_left_to_right.png", p_shifted_log, width = 9, height = 7, dpi = 600)










# done — p_diff_family is the ggplot object, results_table already contains the stats


# Optional: save
# ggsave("family_top20_diff_plot.png", p_diff_family, width = 9, height = 7, dpi = 600)











# ----------------- Family diff table + top-N difference plot -----------------
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)
library(stats)

# ---------- USER OPTIONS ----------
control_ids <- 1:18        # numeric sample IDs for Control
jzl_ids     <- 19:24       # numeric sample IDs for JZL
pseudocount <- 1e-6        # tiny value to avoid log(0)
nperm_fallback <- 5000     # perm replicates when variance = 0
top_n <- 20                # how many top families to plot (by abs_diff)
use_log10_x <- FALSE       # TRUE -> plot x axis on log10 scale (still shows percent labels)
# colors
fill_cols  <- c("Control" = "grey60", "JZL" = "tomato3")
point_cols <- c("Control" = "grey20", "JZL" = "red3")
# dodge settings for alignment
dodge_width <- 0.8
# ------------------------------------------------------------------------------

if(!exists("seqtab_taxnamed_ordered")) stop("seqtab_taxnamed_ordered not found")

# 1) Extract Family from full taxonomy string
extract_family <- function(taxstring) {
  parts <- unlist(strsplit(as.character(taxstring), ";"))
  parts <- trimws(parts)
  if(length(parts) >= 5 && nzchar(parts[5])) return(parts[5])
  parts_nonempty <- parts[nzchar(parts)]
  if(length(parts_nonempty) >= 1) return(tail(parts_nonempty, 1))
  return("Unclassified")
}
tax_strings <- colnames(seqtab_taxnamed_ordered)
families <- vapply(tax_strings, extract_family, FUN.VALUE = character(1), USE.NAMES = FALSE)

# 2) Collapse ASVs to Family (sum counts for columns sharing a family)
mat <- as.matrix(seqtab_taxnamed_ordered)   # samples x ASV-columns
mat_t <- t(mat)                             # rows = ASV, cols = samples
rownames(mat_t) <- families
family_rowsum <- rowsum(mat_t, group = rownames(mat_t))  # rows = unique families
fam_counts <- t(family_rowsum)               # samples x family

# 3) Relative abundance per sample
sample_totals <- rowSums(fam_counts)
if(any(sample_totals == 0)) warning("Some samples have zero total counts at family level; relative abundance will be NaN for those samples.")
fam_rel <- sweep(fam_counts, 1, sample_totals, FUN = "/")  # proportions 0..1

# 4) Long table and Group assignment
df_long <- as.data.frame(fam_rel, check.names = FALSE) %>%
  mutate(Sample = rownames(fam_rel)) %>%
  pivot_longer(-Sample, names_to = "Family", values_to = "RelAbund") %>%
  mutate(SampleNum = as.integer(sub("^([0-9]+).*","\\1", Sample)),
         Group = case_when(
           !is.na(SampleNum) & SampleNum %in% control_ids ~ "Control",
           !is.na(SampleNum) & SampleNum %in% jzl_ids     ~ "JZL",
           TRUE ~ NA_character_
         )) %>%
  filter(!is.na(Group))

# 5) log2 transform (for testing)
df_long <- df_long %>% mutate(Log2Rel = log2(RelAbund + pseudocount))

# 6) permutation fallback function
perm_test_mean_diff <- function(x, g, nperm = 5000) {
  obs <- abs(mean(x[g == "JZL"], na.rm = TRUE) - mean(x[g == "Control"], na.rm = TRUE))
  perms <- replicate(nperm, {
    gp <- sample(g)
    abs(mean(x[gp == "JZL"], na.rm = TRUE) - mean(x[gp == "Control"], na.rm = TRUE))
  })
  (sum(perms >= obs, na.rm = TRUE) + 1) / (nperm + 1)
}

# 7) Per-family summary + tests
family_list <- sort(unique(df_long$Family))
res_list <- lapply(family_list, function(fam) {
  tmp <- df_long %>% filter(Family == fam)
  mean_control <- mean(tmp$RelAbund[tmp$Group == "Control"], na.rm = TRUE)
  mean_jzl     <- mean(tmp$RelAbund[tmp$Group == "JZL"], na.rm = TRUE)
  abs_diff     <- abs(mean_control - mean_jzl)
  log2fc       <- log2((mean_jzl + pseudocount) / (mean_control + pseudocount))
  vals_control <- tmp$Log2Rel[tmp$Group == "Control"]
  vals_jzl     <- tmp$Log2Rel[tmp$Group == "JZL"]
  n_control <- sum(!is.na(vals_control)); n_jzl <- sum(!is.na(vals_jzl))
  p_val <- NA_real_; test_used <- NA_character_; note <- NA_character_
  if(n_control >= 2 && n_jzl >= 2) {
    vC <- var(vals_control, na.rm = TRUE); vJ <- var(vals_jzl, na.rm = TRUE)
    if(!is.na(vC) && !is.na(vJ) && vC > 0 && vJ > 0) {
      t_res <- t.test(vals_jzl, vals_control, alternative = "two.sided", var.equal = FALSE)
      p_val <- t_res$p.value; test_used <- "Welch t-test"
    } else {
      p_val <- perm_test_mean_diff(tmp$Log2Rel, tmp$Group, nperm = nperm_fallback)
      test_used <- "permutation (mean diff)"; note <- "zero variance fallback"
    }
  } else {
    note <- paste0("Insufficient samples: C=", n_control, ", J=", n_jzl)
  }
  data.frame(Family = fam,
             mean_Control = mean_control,
             mean_JZL = mean_jzl,
             abs_diff = abs_diff,
             log2FC = log2fc,
             p_value = p_val,
             test_used = test_used,
             note = note,
             stringsAsFactors = FALSE)
})
res_df <- bind_rows(res_list)

# 8) FDR correction
results_table <- res_df %>%
  mutate(FDR = p.adjust(p_value, method = "fdr")) %>%
  arrange(desc(abs_diff))   # keep table sorted by effect size by default

# 9) select top N families by absolute difference
top_families <- results_table %>% slice_head(n = top_n) %>% pull(Family)

# 10) build plot data (means + sd for bars; sample points aligned)
summary_df <- df_long %>%
  filter(Family %in% top_families) %>%
  group_by(Family, Group) %>%
  summarise(mean_abund = mean(RelAbund, na.rm = TRUE),
            sd_abund = sd(RelAbund, na.rm = TRUE),
            n = sum(!is.na(RelAbund)),
            .groups = "drop")

# ensure factor ordering: largest abs_diff on top
family_order <- results_table %>% filter(Family %in% top_families) %>% arrange(desc(abs_diff)) %>% pull(Family)
family_order <- rev(family_order)  # reverse so top shows at top
summary_df$Family <- factor(summary_df$Family, levels = family_order)
summary_df$Group <- factor(summary_df$Group, levels = c("Control","JZL"))

plot_pts <- df_long %>%
  filter(Family %in% top_families) %>%
  mutate(Family = factor(Family, levels = family_order),
         RelAbund_p = RelAbund + pseudocount,     # for optional log transform
         Log10Rel = log10(RelAbund_p))

# 11) build difference plot: mean bars (geom_col) + thin bar mean+sd (geom_errorbarh) + points aligned
# ---------- FINAL FIXED PLOT: no dots < 0, left→right, same colors ----------
p_diff <- ggplot() +
  # solid bars = group mean abundance
  geom_col(data = summary_df,
           aes(x = mean_abund, y = Family, fill = Group),
           position = position_dodge(width = dodge_width),
           width = 0.6,
           color = "black", size = 0.25) +
  # thin horizontal whisker = mean + SD
  geom_errorbarh(data = summary_df,
                 aes(y = Family,
                     xmin = mean_abund,
                     xmax = mean_abund + sd_abund,
                     group = Group),
                 position = position_dodge(width = dodge_width),
                 height = 0.25,
                 color = "black",
                 size = 0.3) +
  # sample dots — perfectly aligned on bars (no horizontal jitter)
  geom_point(data = plot_pts,
             aes(x = RelAbund, y = Family, color = Group),
             position = position_jitterdodge(jitter.width = 0,   # no horizontal jitter
                                             jitter.height = 0.12,
                                             dodge.width = dodge_width),
             size = 2, alpha = 0.9) +
  scale_fill_manual(values = c("Control" = "grey60", "JZL" = "tomato3")) +
  scale_color_manual(values = c("Control" = "grey20", "JZL" = "red3")) +
  labs(title = paste0("Top ", length(top_families), " families by absolute difference (Control vs JZL)"),
       x = "Relative abundance (%)", y = NULL) +
  theme_bw(base_size = 13) +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        plot.title = element_text(hjust = 0.5),
        legend.position = "right") +
  # x-axis forced to start at 0; show as percent
  scale_x_continuous(
    trans = scales::log10_trans(),
    labels = function(x) scales::percent(x),
    breaks = 10^seq(-5, -1, by = 1),
    limits = c(pseudocount, NA),
    expand = expansion(mult = c(0, 0.05))
  )



print(p_diff)

# 12) optional: if user wants log10 x-axis (still showing percent labels)
if(use_log10_x) {
  p_diff <- p_diff +
    scale_x_continuous(trans = "log10",
                       labels = function(x) scales::percent(x),
                       breaks = scales::trans_breaks("log10", function(x) 10^x)(c(-5,-4,-3,-2,-1,0)))
} else {
  p_diff <- p_diff + scale_x_continuous(labels = percent_format(accuracy = 0.01))
}

# 13) Print quick diagnostics and objects
message("Top families plotted (by abs_diff):")
print(top_families)
message("Showing first 12 rows of results_table:")
print(head(results_table, 12))

# return objects (assign to variables in your environment)
results_table <- results_table
p_diff <- p_diff

# To save:
# ggsave("family_topN_diff_plot.png", p_diff, width = 8, height = 6, dpi = 600)
# write.csv(results_table, "family_diff_results.csv", row.names = FALSE)

# End of block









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



