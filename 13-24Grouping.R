#M317-318 
#Nayeli Duckworth 
#11/5/25

install.packages("tidyverse")
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(version = '3.21', force = TRUE)
BiocManager::install("dada2", version = "3.21", force = TRUE)
BiocManager::install("DECIPHER", force = TRUE)
BiocManager::install("phangorn", force = TRUE)
BiocManager::install("ggplot2", force = TRUE)
BiocManager::install("phyloseq", force = TRUE)
install.packages("R.utils")
#Dada2 for sequencing processing
library(dada2)
#DECIPHER for sequence alignment 
library(DECIPHER)
#p0hangorn for phylogenetic tree generation
library(phangorn)
#ggplot2 and phyloseq for data visualization and analysis
library(ggplot2)
library(phyloseq)
#I need to decompress my fastq.gz files into fastq files 
library(R.utils)
library(Biostrings); packageVersion("Biostrings")
library(phyloseq)   # for sample_data()
library(dplyr)
library(tidyr)
library(scales)



#confirm we are in the right place that contains our fastq files
path <- "~/Documents/Nayeli/Ellermann-M317-318"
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
#dada2 algorithm inferred 358 true sequence variants from the 20861 unique sequences in the first sample. 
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
#This table contains 1234 ASVs, and the length of our merged sequences all fall within the expected range for this V4 amplicon.
table(nchar(getSequences(seqtab)))


#remove chimeras 
#the core dada method corrects substitution and indel errors, but chimeras remain. 
#Fortunately, the accuracy of sequence variants after denoising making identifying chimeric ASVs simpler than when dealing with fussy OTUs
#Chimeric sequences are identifies if they can be exactly reconstructed by combing a left-segment from two more abundant "parent". sequences
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE, verbose=TRUE)
dim(seqtab.nochim)
sum(seqtab.nochim)/sum(seqtab)
#the frequency of chimeric sequences varies substantially from dataset to dataset, and depends on factors including experimental procedures and sample complexity. 
#Here chimeras make up about 34% of the merged sequence variants, but when we account for the abundance of those variants we see they account for only about 1.2% of the merged sequence reads.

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

map.path <- "~/Documents/Nayeli/Ellermann-M317-318/textfile.txt"

map_raw <- read.table(map.path, header = TRUE, sep = "", stringsAsFactors = FALSE,
                      comment.char = "", strip.white = TRUE)
names(map_raw) <- sub("^#", "", names(map_raw))
names(map_raw)[names(map_raw) == "X.SampleID"] <- "SampleID"

map_raw$SampleID <- as.character(map_raw$SampleID)
map_raw$SampleID <- sub("^#", "", map_raw$SampleID)
map_raw$SampleID <- gsub('[\\"\\s\\+]', '', map_raw$SampleID)
map_raw$SampleID <- make.unique(map_raw$SampleID, sep = "_")

rownames(map_raw) <- map_raw$SampleID

# clean sample names in seqtab.nochim to match mapping
rownames(seqtab.nochim) <- sub("_F_filt\\.fastq\\.gz$|_R1_001\\.fastq\\.gz$|_R2_001\\.fastq\\.gz$|\\.fastq\\.gz$", "",
                               rownames(seqtab.nochim))

# ---- REMOVE samples 23 and 40 from both objects ----
remove_ids <- c("18", "19", "20", "21", "22", "23", "24", "25", "26", "27", "28", "29", "30", "31", "32", "33", "34")
map_raw <- map_raw[!rownames(map_raw) %in% remove_ids, , drop = FALSE]
seqtab.nochim <- seqtab.nochim[!rownames(seqtab.nochim) %in% remove_ids, , drop = FALSE]

# build samdf as before
samdf <- data.frame(Group = map_raw$Group,
                    row.names = map_raw$SampleID,
                    stringsAsFactors = FALSE)

## 4) inspect quickly
head(samdf)

## 5) build phyloseq object
ps <- phyloseq(
  otu_table(seqtab.nochim, taxa_are_rows = FALSE),
  sample_data(samdf),
  tax_table(taxa)   # make sure 'taxa' exists and has matching taxa names
)

ps  # print summary

#We now construct a phyloseq object directly from the dada2 outputs.
ps <- phyloseq(otu_table(seqtab.nochim, taxa_are_rows=FALSE), 
               sample_data(samdf), 
               tax_table(taxa))

dna <- Biostrings::DNAStringSet(taxa_names(ps))
names(dna) <- taxa_names(ps)
ps <- merge_phyloseq(ps, dna)
taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps)))
ps


#ALPHA DIVERSITY 
#Pre = LIGHT BLUE
#Vehicle = GRAY
#JZL = RED
#JZLCB1 = PURPLE 

plot_richness(
  ps,                               # your phyloseq object
  x = "Group",                      # x-axis = your Group column
  measures = c("Shannon", "Simpson"),  # same diversity metrics
  color = "Group"                   # color points by Group as well
)

plot_richness(
  ps,
  x = "Group",
  measures = c("Shannon", "Simpson"),
  color = "Group"
) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Alpha Diversity by Group",
       x = "Group",
       y = "Diversity Index")


# compute richness metrics (Shannon, Simpson) from ps
rich_df <- phyloseq::estimate_richness(ps, measures = c("Shannon", "Simpson"))
rich_df$Sample <- rownames(rich_df)


# build sample metadata frame robustly and ensure single Sample column
sdat <- as.data.frame(sample_data(ps))
if(!"Sample" %in% colnames(sdat)) sdat$Sample <- rownames(sdat)
if(sum(colnames(sdat) == "Sample") > 1) stop("sample metadata has duplicate 'Sample' column names; fix before joining.")

# pivot richness to long format and join to metadata
plot_df <- rich_df %>%
  select(Sample, any_of(c("Shannon", "Simpson"))) %>%   # pick only Sample + metrics (avoid duplicating other cols)
  pivot_longer(cols = c("Shannon", "Simpson"), names_to = "Metric", values_to = "Value") %>%
  left_join(sdat, by = "Sample")

# ensure Group is a factor with desired order
plot_df$Group <- factor(plot_df$Group, levels = c("Pre", "Vehicle", "JZL", "JZLCB1"))

# Plot: boxplot (no outliers drawn) + jittered sample points (one per sample)
p_alpha <- ggplot(plot_df, aes(x = Group, y = Value, color = Group)) +
  geom_boxplot(aes(fill = Group), alpha = 0.25, color = "black", outlier.shape = NA, width = 0.6) +
  geom_jitter(aes(color = Group), width = 0.15, height = 0, size = 3, alpha = 0.9) +
  facet_wrap(~ Metric, scales = "free_y") +
  scale_color_manual(values = c("Vehicle" = "grey30", "JZL" = "#D73027", "Pre" = "#4B9CD3", "JZLCB1" = "purple1")) +
  scale_fill_manual(values  = c("Vehicle" = "grey60", "JZL" = "#FC4E2A", "Pre" = "#7EB1D3", "JZLCB1" = "mediumpurple1")) +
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
ggsave("AlphaDiversity4Group_points_boxplot.png", p_alpha, width = 8, height = 4.5, dpi = 600, bg = "white")
#ggsave("AlphaDiversity4GroupOutliersRemoved_points_boxplot.png", p_alpha, width = 8, height = 4.5, dpi = 600, bg = "white")

#I also want to use Alpha Diversity for t-tests. One way ANOVA with Bonferroni multicomp test 
# ANOVA + Bonferroni pairwise tests for 3 groups (Shannon, Simpson)
# Robust ANOVA + pairwise comparisons (Welch t-test with permutation fallback; Bonferroni adjust)
library(dplyr)
library(tidyr)
library(ggplot2)
library(stats)

# Settings (adjust group definitions if needed)
# Copy-paste runnable block (fixed: no empty list element; correct lengths)
library(dplyr)

group_levels <- c("Pre", "Vehicle", "JZL", "JZLCB1")
pre_ids  <- 18:34
vehicle_ids <- 35:39
jzl_ids <- 40:45
jzlcb1_ids <- 46:51
pseudocount <- 1e-6
nperm_fallback <- 5000
set.seed(2025)
use_ggrepel = TRUE

# 1) alpha (assumes ps exists)
alpha_df <- estimate_richness(ps, measures = c("Shannon", "Simpson"))
alpha_df$Sample <- rownames(alpha_df)
meta_df <- as.data.frame(sample_data(ps)); meta_df$Sample <- rownames(meta_df)
alpha_df <- left_join(alpha_df, meta_df, by = "Sample")

alpha_df$Group <- factor(alpha_df$Group, levels = group_levels)
alpha_df <- alpha_df %>% filter(!is.na(Group))
message("Group counts:")
print(table(alpha_df$Group))

# permutation helper for a pair (two-sided)
perm_test_pair <- function(x1, x2, nperm = 5000) {
  x <- c(x1, x2)
  g <- c(rep("A", length(x1)), rep("B", length(x2)))
  obs <- abs(mean(x[g=="A"], na.rm=TRUE) - mean(x[g=="B"], na.rm=TRUE))
  perms <- replicate(nperm, {
    gperm <- sample(g)
    abs(mean(x[gperm=="A"], na.rm=TRUE) - mean(x[gperm=="B"], na.rm=TRUE))
  })
  (sum(perms >= obs, na.rm=TRUE) + 1) / (nperm + 1)
}

# robust pairwise test function for two vectors (returns list with p, method, note)
pair_test_robust <- function(x1, x2, fallback_perm = TRUE, nperm = 5000) {
  x1 <- x1[!is.na(x1)]; x2 <- x2[!is.na(x2)]
  if(length(x1) < 2 || length(x2) < 2) return(list(p = NA_real_, method = NA_character_, note = "Insufficient samples"))
  tt_try <- tryCatch({
    t_res <- t.test(x1, x2, alternative = "two.sided", var.equal = FALSE)
    list(p = t_res$p.value, method = "t.test", note = NA_character_)
  }, error = function(e) {
    if(fallback_perm) {
      p_perm <- perm_test_pair(x1, x2, nperm = nperm)
      list(p = p_perm, method = "permutation", note = "t.test error; used permutation fallback")
    } else {
      list(p = NA_real_, method = NA_character_, note = "t.test error and no fallback")
    }
  }, warning = function(w) {
    invokeRestart("muffleWarning")
  })
  if(is.null(tt_try$p) || is.nan(tt_try$p)) {
    if(fallback_perm) {
      p_perm <- perm_test_pair(x1, x2, nperm = nperm)
      return(list(p = p_perm, method = "permutation", note = "t.test returned NA; used permutation"))
    } else return(list(p = NA_real_, method = NA_character_, note = "t.test NA"))
  }
  return(list(p = tt_try$p, method = tt_try$method, note = tt_try$note))
}

# function to run ANOVA + all pairwise comparisons for one metric (4 groups => 6 pairs)
run_anova_and_pairs_robust <- function(df, metric) {
  fmla <- as.formula(paste0(metric, " ~ Group"))
  aov_res <- aov(fmla, data = df)
  aov_sum <- summary(aov_res)[[1]]
  F_val <- as.numeric(aov_sum[["F value"]][1])
  df1 <- as.integer(aov_sum[["Df"]][1]); df2 <- as.integer(aov_sum[["Df"]][2])
  p_anova <- as.numeric(aov_sum[["Pr(>F)"]][1])
  
  # prepare 6 pairwise comparisons
  pair_names <- c("Pre_vs_Vehicle","Pre_vs_JZL","Pre_vs_JZLCB1","Vehicle_vs_JZL","Vehicle_vs_JZLCB1","JZL_vs_JZLCB1")
  pair_labels <- list(
    c("Pre","Vehicle"),
    c("Pre","JZL"),
    c("Pre","JZLCB1"),
    c("Vehicle","JZL"),
    c("Vehicle","JZLCB1"),
    c("JZL","JZLCB1")
  )
  raw_p <- setNames(rep(NA_real_, length(pair_names)), pair_names)
  methods <- setNames(rep(NA_character_, length(pair_names)), pair_names)
  notes <- setNames(rep(NA_character_, length(pair_names)), pair_names)
  
  for(i in seq_along(pair_labels)) {
    g1 <- pair_labels[[i]][1]; g2 <- pair_labels[[i]][2]
    if(!(g1 %in% df$Group) || !(g2 %in% df$Group)) {
      notes[i] <- paste0("One or both groups missing (", g1, ", ", g2, ").")
      next
    }
    vals1 <- df[[metric]][df$Group == g1]
    vals2 <- df[[metric]][df$Group == g2]
    res_pair <- pair_test_robust(vals1, vals2, fallback_perm = TRUE, nperm = nperm_fallback)
    raw_p[i] <- res_pair$p
    methods[i] <- res_pair$method
    notes[i] <- res_pair$note
  }
  
  # Bonferroni adjust non-NA p-values
  adj_p <- rep(NA_real_, length(raw_p))
  if(any(!is.na(raw_p))) {
    adj_vals <- p.adjust(raw_p[!is.na(raw_p)], method = "bonferroni")
    adj_p[!is.na(raw_p)] <- adj_vals
  }
  names(adj_p) <- names(raw_p)
  
  # group means
  means <- df %>% group_by(Group) %>% summarise(mean = mean(.data[[metric]], na.rm=TRUE), n = sum(!is.na(.data[[metric]])), .groups="drop")
  mean_pre  <- if("Pre" %in% means$Group) means$mean[means$Group=="Pre"] else NA_real_
  mean_vehicle <- if("Vehicle" %in% means$Group) means$mean[means$Group=="Vehicle"] else NA_real_
  mean_jzl <- if("JZL" %in% means$Group) means$mean[means$Group=="JZL"] else NA_real_
  mean_jzlcb1 <- if("JZLCB1" %in% means$Group) means$mean[means$Group=="JZLCB1"] else NA_real_
  
  tidy_row <- data.frame(
    Metric = metric,
    F_statistic = F_val,
    df1 = df1,
    df2 = df2,
    p_anova = p_anova,
    mean_p = ifelse(length(mean_pre)==1, mean_pre, NA_real_),
    mean_veh = ifelse(length(mean_vehicle)==1, mean_vehicle, NA_real_),
    mean_j = ifelse(length(mean_jzl)==1, mean_jzl, NA_real_),
    mean_jc = ifelse(length(mean_jzlcb1)==1, mean_jzlcb1, NA_real_),
    p_Pre_vs_Vehicle = adj_p["Pre_vs_Vehicle"],
    p_Pre_vs_JZL = adj_p["Pre_vs_JZL"],
    p_Pre_vs_JZLCB1 = adj_p["Pre_vs_JZLCB1"],
    p_Vehicle_vs_JZL = adj_p["Vehicle_vs_JZL"],
    p_Vehicle_vs_JZLCB1 = adj_p["Vehicle_vs_JZLCB1"],
    p_JZL_vs_JZLCB1 = adj_p["JZL_vs_JZLCB1"],
    stringsAsFactors = FALSE
  )
  
  pairwise_details <- list(raw_p = raw_p, adj_p = adj_p, methods = methods, notes = notes)
  list(aov = aov_res, tidy = tidy_row, pairwise = pairwise_details)
}

# Run for Shannon & Simpson
res_shannon <- run_anova_and_pairs_robust(alpha_df, "Shannon")
res_simpson <- run_anova_and_pairs_robust(alpha_df, "Simpson")

# Print summaries and pairwise details
message("=== Shannon ANOVA ==="); print(summary(res_shannon$aov))
message("=== Shannon pairwise details ==="); print(res_shannon$pairwise)
message("=== Simpson ANOVA ==="); print(summary(res_simpson$aov))
message("=== Simpson pairwise details ==="); print(res_simpson$pairwise)

# combined tidy results
anova_results <- bind_rows(res_shannon$tidy, res_simpson$tidy)
print(anova_results)
write.csv(anova_results, "alpha_anova_bonferroni_results.csv", row.names = FALSE)
#write.csv(anova_results, "alpha_anova_bonferroni_results_outliersremoved.csv", row.names = FALSE)




# Transform data to proportions as appropriate for Bray-Curtis distances
ps.prop <- transform_sample_counts(ps, function(otu) otu/sum(otu))
ord.nmds.bray <- ordinate(ps.prop, method="NMDS", distance="bray")
plot_ordination(ps.prop, ord.nmds.bray, color="Group", title="Bray NMDS")

#bray curtis with labels 
library(phyloseq)
library(ggplot2)

# optional but recommended: install ggrepel for nicer labels if you don't have it:
# install.packages("ggrepel")


# 1) make sure SampleID exists in sample_data(ps)
sd <- as.data.frame(sample_data(ps))
if(! "SampleID" %in% colnames(sd)) {
  # create SampleID from rownames if needed
  sd$SampleID <- rownames(sd)
  sample_data(ps) <- sample_data(sd)
}

# 2) ensure Group is a factor (helps ggplot/legend)
sample_data(ps)$Group <- factor(as.character(sample_data(ps)$Group))

# 3) compute relative abundances and NMDS (if you already have ord.nmds.bray, skip compute)
ps.prop <- transform_sample_counts(ps, function(otu) otu / sum(otu))
ord.nmds.bray <- ordinate(ps.prop, method = "NMDS", distance = "bray")

# 4) base ordination plot object
p <- plot_ordination(ps.prop, ord.nmds.bray, type = "samples", color = "Group") +
  labs(title = "Bray–Curtis NMDS", color = "Group") +
  theme_minimal(base_size = 14)

# 5) add points (optional: adjust size) and sample labels using SampleID
p <- p + geom_point(aes(colour = Group), size = 3)

if(use_ggrepel) {
  library(ggrepel)
  p <- p + ggrepel::geom_text_repel(aes(label = SampleID), size = 3, max.overlaps = 50)
} else {
  p <- p + geom_text(aes(label = SampleID), vjust = -1.2, size = 3)
}

# 6) print
print(p)

# ---------- Robust NMDS plotting with consistent Group normalization ----------
library(phyloseq)
library(vegan)
library(ggplot2)
if(requireNamespace("ggrepel", quietly = TRUE)) library(ggrepel)

# compute relative abundances & NMDS (unchanged)
ps.prop <- transform_sample_counts(ps, function(x) if(sum(x) > 0) x / sum(x) else x)
ord.nmds.bray <- ordinate(ps.prop, method = "NMDS", distance = "bray")

# extract site scores
scores_mat <- vegan::scores(ord.nmds.bray, display = "sites")
ord_df <- as.data.frame(scores_mat)
ord_df$Sample <- rownames(ord_df)

# extract sample_data
sd_df <- as.data.frame(sample_data(ps.prop))
sd_df$Sample <- rownames(sd_df)

# merge by Sample, keep ordination order (all.x = TRUE)
merged <- merge(ord_df, sd_df, by = "Sample", all.x = TRUE, sort = FALSE)

# ---------- Robust Group normalization ----------
# canonical group labels you want
canonical_groups <- c("Pre", "Vehicle", "JZL", "JZLCB1")

# helper to standardize a single string to canonical names (many variants allowed)
normalize_group <- function(g) {
  if(is.null(g) || is.na(g)) return(NA_character_)
  s <- tolower(trimws(as.character(g)))
  # common variants mapping:
  if(s %in% c("pre", "pre-treatment", "pretreatment", "pre treatment")) return("Pre")
  if(s %in% c("veh", "vehicle", "ppst-control", "ctrl", "postctrl")) return("Vehicle")
  if(s %in% c("post-jzl", "post jzl", "postjzl", "jzl", "postjz", "jzltreatment")) return("JZL")
  if(s %in% c("post-jzlcb1", "jzl-CB1", "JZLCB1")) return("JZLCB1")
  # some files might have "Post-JZL " with trailing punctuation
  s2 <- gsub("[^a-z0-9]+", "", s)
  if(s2 %in% c("pre", "pretreatment")) return("Pre")
  if(s2 %in% c("vehicle", "veh")) return("Vehicle")
  if(s2 %in% c("postjzl","jzl","postjz")) return("JZL")
  if(s2 %in% c("postjzlcb1","cb1","JZLCB1")) return("JZL")
  # otherwise return NA so fallback logic can handle it
  return(NA_character_)
}

# apply normalization if Group exists, else create NA column
if(!"Group" %in% colnames(merged)) merged$Group <- NA_character_
merged$Group_orig <- merged$Group  # keep original for diagnostics
merged$Group <- vapply(merged$Group, normalize_group, FUN.VALUE = character(1), USE.NAMES = FALSE)

# fallback: fill remaining NA using numeric prefix of Sample (your specified ranges)
get_num <- function(x) as.integer(sub("^([0-9]+).*", "\\1", x))
nums <- get_num(merged$Sample)
# fill using numeric ranges only for rows still NA
to_fill <- which(is.na(merged$Group))
if(length(to_fill) > 0) {
  merged$Group[to_fill][nums[to_fill] >= 18 & nums[to_fill] <= 34] <- "Pre"
  merged$Group[to_fill][nums[to_fill] >= 35 & nums[to_fill] <= 39] <- "Vehicle"
  merged$Group[to_fill][nums[to_fill] >= 40 & nums[to_fill] <= 45] <- "JZL"
  merged$Group[to_fill][nums[to_fill] >= 46 & nums[to_fill] <= 51] <- "JZLCB1"
}

# any remaining NA -> label "Unknown" (so they are visible but non-black)
merged$Group[is.na(merged$Group)] <- "Unknown"

# set factor with canonical order (Unknown last)
merged$Group <- factor(merged$Group, levels = c(canonical_groups, "Unknown"))

# diagnostic print
message("Group counts after normalization / fallback:")
print(table(merged$Group, useNA = "ifany"))
# show any odd original values for troubleshooting
odd_idx <- which(is.na(vapply(merged$Group_orig, normalize_group, FUN.VALUE=character(1), USE.NAMES=FALSE)))
if(length(odd_idx) > 0) {
  message("Examples of original Group values that required fallback/failed normalization (first 10):")
  print(unique(head(merged$Group_orig[odd_idx], 10)))
}

# ---------- plotting: ensure color mapping exactly matches factor levels ----------
col_map <- c("Vehicle" = "grey30", "JZL" = "#D73027", "Pre" = "#4B9CD3", "JZLCB1" = "purple1")
fill_map <- c("Vehicle" = "grey60", "JZL" = "#FC4E2A", "Pre" = "#7EB1D3", "JZLCB1" = "mediumpurple1")

p_nmds <- ggplot(merged, aes(x = NMDS1, y = NMDS2, color = Group, fill = Group)) +
  geom_point(size = 4, alpha = 0.95) +
  stat_ellipse(aes(group = Group), geom = "polygon", alpha = 0.18, level = 0.95, type = "t", show.legend = FALSE) +
  scale_color_manual(values = col_map, breaks = names(col_map)) +
  scale_fill_manual(values = fill_map, breaks = names(fill_map)) +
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
  ) +
  coord_fixed()  # keep aspect ratio

p_nmds <- p_nmds + theme(plot.margin = margin(10, 20, 10, 10))
print(p_nmds)
ggsave("BrayCurtis_NMDS_4group.png", p_nmds, width = 6, height = 5, dpi = 600, bg = 'white')
#ggsave("BrayCurtis_NMDS_4group_OutliersRemoved.png", p_nmds, width = 6, height = 5, dpi = 600, bg = 'white')
# -------------------------------------------------------------------------------



#bar plot 
# Get the 20 most abundant taxa
top20 <- names(sort(taxa_sums(ps), decreasing = TRUE))[1:20]

# Convert counts to relative abundance
ps.top20 <- transform_sample_counts(ps, function(OTU) OTU / sum(OTU))

# Keep only those top 20 taxa
ps.top20 <- prune_taxa(top20, ps.top20)

# Plot bar chart: x-axis = Group, fill by Family
plot_bar(ps.top20, x = "Group", fill = "Family") +
  facet_wrap(~Group, scales = "free_x") +
  theme_minimal() +
  labs(title = "Top 20 Taxa by Group",
       x = "Group",
       y = "Relative Abundance") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

#one bar per sample but colored by group
top20_plot <- plot_bar(ps.top20, x = "SampleID", fill = "Family") +
  facet_wrap(~Group, scales = "free_x") +
  theme_minimal() +
  labs(title = "Top 20 Taxa by Sample", x = "SampleID", y = "Relative Abundance") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5))

ggsave("Top20Taxa.png", , width = 6, height = 5, dpi = 600, bg = 'white')
#ggsave("Top20Taxa_OutlierRemoved.png", , width = 6, height = 5, dpi = 600, bg = 'white')



# ---------- USER CONFIG (edit here) ----------
top_n_families <- 20          # set to 20, 30, 40 etc.
collapse_asvs_to_taxonomy <- FALSE   # TRUE merges ASVs that share identical taxonomy strings
use_reversed_log_axis <- FALSE       # TRUE = reversed log axis (rare); FALSE = linear left->right
plot_width <- 10
plot_height <- 14

# --- DEFINE GROUP RANGES HERE (change if needed) ---
pre_min <- 18; pre_max <- 34           # Pre-Treatment
vehicle_min <- 35; vehicle_max <- 39  # Vehicle
jzl_min <- 40; jzl_max <- 45          # JZL
jzlcb1_min <- 46; jzlcb1_max <- 51          # JZLCB1
# ---------- END USER CONFIG ----------

# ---------- Libraries ----------
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)

# optional phyloseq if you want to convert to sample_data later
if(requireNamespace("phyloseq", quietly = TRUE)) { library(phyloseq) }

# ---------- Safety checks ----------
if(!exists("seqtab.nochim")) stop("seqtab.nochim not found. Load it into the environment first.")
if(!exists("taxa")) stop("taxa not found. Load it into the environment first.")
if(is.null(rownames(seqtab.nochim))) stop("seqtab.nochim must have rownames representing SampleIDs (e.g. '1','10', etc).")

# ---------- Helper: build taxonomy string for each ASV ----------
tax_df <- as.data.frame(taxa, stringsAsFactors = FALSE)

asv_cols <- colnames(seqtab.nochim)
missing_in_taxa <- setdiff(asv_cols, rownames(tax_df))
if(length(missing_in_taxa) > 0) {
  warning("Some ASV columns in seqtab.nochim are not found in taxa. Those columns will keep their ASV sequence as name. Example(s): ",
          paste(head(missing_in_taxa, 10), collapse = ", "))
}

make_tax_string_full <- function(asv) {
  if(!asv %in% rownames(tax_df)) return(asv)
  ranks <- tax_df[asv, , drop = TRUE]
  ranks <- ranks[!is.na(ranks) & ranks != ""]
  if(length(ranks) == 0) return(asv)
  paste(ranks, collapse = ";")
}

tax_strings <- vapply(asv_cols, make_tax_string_full, FUN.VALUE = character(1), USE.NAMES = FALSE)

# ---------- Build seqtab_taxnamed (optionally collapsing identical taxonomy strings) ----------
if(collapse_asvs_to_taxonomy) {
  message("Collapsing ASV columns that share identical taxonomy strings (summing counts).")
  mat_t <- t(as.matrix(seqtab.nochim))
  rownames(mat_t) <- tax_strings
  collapsed_rows <- rowsum(mat_t, group = rownames(mat_t))
  seqtab_taxnamed <- t(collapsed_rows)
  colnames(seqtab_taxnamed) <- make.unique(colnames(seqtab_taxnamed), sep = "_")
} else {
  seqtab_taxnamed <- as.matrix(seqtab.nochim)
  colnames(seqtab_taxnamed) <- make.unique(tax_strings, sep = "_")
}

# ---------- Reorder samples numerically by leading number in rowname ----------
sample_names <- rownames(seqtab_taxnamed)
sample_nums <- as.integer(sub("^([0-9]+).*", "\\1", sample_names))
if(any(is.na(sample_nums))) {
  warning("Some sample rownames did not start with a number. Those rows will be placed after numeric samples in original order.")
  ord <- order(is.na(sample_nums), sample_nums)
} else {
  ord <- order(sample_nums)
}
seqtab_taxnamed_ordered <- seqtab_taxnamed[ord, , drop = FALSE]
rownames(seqtab_taxnamed_ordered) <- sample_names[ord]

# ---------- Extract Family from taxonomy-based column names ----------
# ---------- Extract Family from taxonomy-based column names (simplified & aggregated) ----------
# Use Family column from taxa table when available; otherwise fall back to parsing the taxonomy string.

# tax_df and tax_strings already defined earlier in your script
# asv_cols <- colnames(seqtab.nochim)

# Pull family directly from taxa table (vectorized). This avoids make.unique suffixes.
family_from_taxa <- as.character(tax_df[asv_cols, "Family"])

# For any missing/empty family values, parse from the taxonomy string (tax_strings)
missing_family_idx <- which(is.na(family_from_taxa) | family_from_taxa == "")

# parse fallback (vectorized via vapply)
fallback_families <- vapply(tax_strings[missing_family_idx], FUN.VALUE = character(1), USE.NAMES = FALSE, FUN = function(taxstring) {
  parts <- strsplit(as.character(taxstring), ";")[[1]]
  parts <- trimws(parts)
  # prefer 5th element if present, else last non-empty, else "Unclassified"
  if(length(parts) >= 5 && parts[5] != "") {
    parts[5]
  } else {
    parts_nonempty <- parts[parts != ""]
    if(length(parts_nonempty) >= 1) tail(parts_nonempty, 1) else "Unclassified"
  }
})

# assign fallbacks back into main family vector
family_from_taxa[missing_family_idx] <- fallback_families

# final families vector used for aggregation
families <- family_from_taxa

# ---------- Aggregate to Family-level counts (unchanged from your script) ----------
mat_t <- t(as.matrix(seqtab_taxnamed_ordered))   # rows = taxa-columns, cols = samples
rownames(mat_t) <- families
family_rowsum <- rowsum(mat_t, group = rownames(mat_t))
fam_counts <- t(family_rowsum)   # samples x family


# ---------- Convert to relative abundance per sample (proportions) ----------
row_sums <- rowSums(fam_counts)
if(any(row_sums == 0)) {
  warning("Some samples have zero total counts at Family level; relative abundance will contain NaN for those rows.")
}
fam_rel <- sweep(fam_counts, 1, row_sums, FUN = "/")

# ---------- Tidy long form and assign groups strictly from numeric SampleID ----------
df_long <- as.data.frame(fam_rel, stringsAsFactors = FALSE) %>%
  mutate(Sample = rownames(fam_rel)) %>%
  pivot_longer(-Sample, names_to = "Family", values_to = "RelAbund")

df_long <- df_long %>%
  mutate(SampleNum = as.integer(sub("^([0-9]+).*", "\\1", Sample)),
         Group = case_when(
           !is.na(SampleNum) & SampleNum >= pre_min & SampleNum <= pre_max ~ "Pre",
           !is.na(SampleNum) & SampleNum >= vehicle_min & SampleNum <= vehicle_max ~ "Vehicle",
           !is.na(SampleNum) & SampleNum >= jzl_min & SampleNum <= jzl_max ~ "JZL",
           !is.na(SampleNum) & SampleNum >= jzlcb1_min & SampleNum <= jzlcb1_max ~ "JZLCB1",
           TRUE ~ NA_character_
         )) %>%
  filter(!is.na(Group))

# quick confirmation of sample counts per group
message("Samples per group after assignment:")
print(table(unique(df_long[, c("Sample", "SampleNum", "Group")])$Group))

# ---------- Summarize means and SDs per Family per Group ----------
summary_df <- df_long %>%
  group_by(Family, Group) %>%
  summarise(mean_abund = mean(RelAbund, na.rm = TRUE),
            sd_abund   = sd(RelAbund, na.rm = TRUE),
            n = n(),
            .groups = "drop")

# ---------- Order families by overall mean and select top N ----------
order_df <- summary_df %>%
  group_by(Family) %>%
  summarise(overall_mean = mean(mean_abund, na.rm = TRUE)) %>%
  arrange(desc(overall_mean))

top_fams <- head(order_df$Family, top_n_families)
summary_df2 <- filter(summary_df, Family %in% top_fams)
df_long2 <- filter(df_long, Family %in% top_fams)

# set plotting order so top family appears at top
summary_df2$Family <- factor(summary_df2$Family, levels = rev(top_fams))
df_long2$Family <- factor(df_long2$Family, levels = levels(summary_df2$Family))

# ensure Group is factor with the desired order
desired_group_order <- c("Pre", "Vehicle", "JZL", "JZLCB1")
summary_df2$Group <- factor(as.character(summary_df2$Group), levels = desired_group_order)
df_long2$Group    <- factor(as.character(df_long2$Group), levels = desired_group_order)

# ---------- Plotting ----------
pseudocount <- 1e-6

# helper for reversed-log transform if you use it (not used by default)
reverselog10_trans <- function(base = 10) {
  trans_new(paste0("reverselog-", base),
            transform = function(x) -log(x, base),
            inverse = function(x) base^(-x))
}

# build plot (bars left->right low->high)
# --- Clean plotting block: thinner borders + fixed theme (no stray '...') ---
p <- ggplot() +
  geom_col(data = summary_df2,
           aes(x = mean_abund + pseudocount, y = Family, fill = Group),
           position = position_dodge(width = 0.8),
           width = 0.5, 
           color = "black",
           orientation = "y") +
  geom_errorbar(data = summary_df2,
                aes(xmin = pmax(mean_abund - sd_abund + pseudocount, pseudocount),
                    xmax = mean_abund + sd_abund + pseudocount,
                    y = Family, group = Group),
                position = position_dodge(width = 0.8),
                height = 0.25,
                orientation = "y") +
  geom_point(data = df_long2,
             aes(x = RelAbund + pseudocount, y = Family, color = Group),
             position = position_jitterdodge(jitter.width = 0.10, dodge.width = 0.8),
             size = 1, alpha = 0.9) +
  scale_fill_manual(values  = c("Vehicle" = "grey60", 
                                "JZL" = "#FC4E2A", 
                                "Pre" = "#7EB1D3", 
                                "JZLCB1" = "mediumpurple1")) +
  scale_color_manual(values = c("Vehicle" = "grey30", 
                                "JZL" = "#D73027", 
                                "Pre" = "#4B9CD3", 
                                "JZLCB1" = "purple1")) +
  theme_bw(base_size = 14) +
  labs(x = if(use_reversed_log_axis) "Relative abundance (log scale, reversed)" else "Relative abundance (linear)",
       y = "",
       title = paste("Family-level abundance (top", top_n_families, "families): 4-group comparison")) +
  theme(
    legend.position = "right",
    axis.text.y = element_text(angle = 0, hjust = 1, size = 10),
    axis.text.x = element_text(size = 10),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5)
  )

# apply x-scale (linear left->right)
if(use_reversed_log_axis) {
  p <- p + scale_x_continuous(trans = reverselog10_trans(10),
                              labels = scales::percent_format(accuracy = 0.01),
                              breaks = c(1, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5))
} else {
  p <- p + scale_x_continuous(labels = scales::percent_format(accuracy = 0.01))
}

print(p)
ggsave("Top20Abundance_4Group.png", p, width = 8, height = 10, dpi = 600, bg = 'white')
#ggsave("Top20Abundance_4Group_OutliersRemoved.png", p, width = 8, height = 10, dpi = 600, bg = 'white')

#write.csv(fam_counts, "fam_counts.csv", row.names = TRUE)
#write.csv(seqtab_taxnamed_ordered, "seqtab_taxnamed_ordered.csv", row.names = TRUE)

#Next: Doing those difference stats at family level
#First Comparison between Vehicle (35-39)vs JZL(40-45)

# ---------- USER SETTINGS (Vehicle vs JZL comparison) ----------
vehicle_ids <- 35:39      # numeric sample IDs that define Vehicle group
jzl_ids     <- 40:45      # numeric sample IDs that define JZL group
pseudocount <- 1e-6       # tiny value to avoid log(0)
nperm_fallback <- 5000    # permutation replicates when variance = 0
seed_for_perm <- 2025
# -----------------------------------------------------------------------------------------------

if(!exists("seqtab_taxnamed_ordered")) stop("seqtab_taxnamed_ordered not found in the environment.")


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
           !is.na(SampleNum) & SampleNum %in% vehicle_ids ~ "Vehicle",
           !is.na(SampleNum) & SampleNum %in% jzl_ids     ~ "JZL",
           TRUE ~ NA_character_
         )) %>%
  filter(!is.na(Group))

# 5) permutation helper (two-sided absolute mean-diff) comparing JZL vs Vehicle
perm_test_mean_diff <- function(x, g, nperm = 5000, seed = NULL) {
  if(!is.null(seed)) set.seed(seed)
  obs_diff <- abs(mean(x[g == "JZL"], na.rm = TRUE) - mean(x[g == "Vehicle"], na.rm = TRUE))
  perm_diffs <- replicate(nperm, {
    g_perm <- sample(g)
    abs(mean(x[g_perm == "JZL"], na.rm = TRUE) - mean(x[g_perm == "Vehicle"], na.rm = TRUE))
  })
  (sum(perm_diffs >= obs_diff, na.rm = TRUE) + 1) / (nperm + 1)
}

# 6) iterate families and run tests
family_list <- sort(unique(df$Family))

res_list <- lapply(family_list, function(fam) {
  tmp <- df %>% filter(Family == fam)
  mean_vehicle <- mean(tmp$RelAbund[tmp$Group == "Vehicle"], na.rm = TRUE)
  mean_jzl     <- mean(tmp$RelAbund[tmp$Group == "JZL"], na.rm = TRUE)
  log2fc <- log2((mean_jzl + pseudocount) / (mean_vehicle + pseudocount))
  
  vals_vehicle <- tmp$Log2Rel[tmp$Group == "Vehicle"]
  vals_jzl     <- tmp$Log2Rel[tmp$Group == "JZL"]
  
  n_vehicle <- sum(!is.na(vals_vehicle))
  n_jzl     <- sum(!is.na(vals_jzl))
  
  p_val <- NA_real_
  test_used <- NA_character_
  note <- NA_character_
  
  # require at least 2 observations per group to test
  if(n_vehicle >= 2 && n_jzl >= 2) {
    var_vehicle <- stats::var(vals_vehicle, na.rm = TRUE)
    var_jzl     <- stats::var(vals_jzl, na.rm = TRUE)
    
    if(!is.na(var_vehicle) && !is.na(var_jzl) && var_vehicle > 0 && var_jzl > 0) {
      # both groups have variance -> Welch t-test
      t_res <- t.test(vals_jzl, vals_vehicle, alternative = "two.sided", var.equal = FALSE)
      p_val <- t_res$p.value
      test_used <- "Welch t-test"
    } else {
      # one or both groups constant -> permutation fallback
      p_val <- perm_test_mean_diff(x = tmp$Log2Rel, g = tmp$Group, nperm = nperm_fallback, seed = seed_for_perm)
      test_used <- "permutation (mean diff)"
      note <- "Variance zero in one or both groups; used permutation fallback"
    }
  } else {
    note <- paste0("Insufficient samples: Vehicle n=", n_vehicle, ", JZL n=", n_jzl)
  }
  
  data.frame(
    Family = fam,
    mean_Vehicle = mean_vehicle,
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
family_results_table <- res_df %>% select(Family, mean_Vehicle, mean_JZL, log2FC, p_value, FDR, test_used, note)

# 9) quick look and save
message("Top results (first 12 rows):")
print(head(family_results_table, 12))
write.csv(family_results_table, "family_vehicle_vs_jzl_diff_results_ttest_permutation.csv", row.names = FALSE)
#write.csv(family_results_table, "family_vehicle_vs_jzl_diff_results_ttest_permutation_outliers_removed.csv", row.names = FALSE)


#Second Comparison between Veh (35-39)vs JZLCB1 (46-51)

# ---------- USER SETTINGS (Vehicle vs JZLCB1 comparison) ----------
vehicle_ids <- 35:39      # numeric sample IDs that define Vehicle group
jzlcb1_ids     <- 46:51      # numeric sample IDs that define JZL+CB1 group
pseudocount <- 1e-6       # tiny value to avoid log(0)
nperm_fallback <- 5000    # permutation replicates when variance = 0
seed_for_perm <- 2025
# -----------------------------------------------------------------------------------------------

if(!exists("seqtab_taxnamed_ordered")) stop("seqtab_taxnamed_ordered not found in the environment.")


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
           !is.na(SampleNum) & SampleNum %in% vehicle_ids ~ "Vehicle",
           !is.na(SampleNum) & SampleNum %in% jzlcb1_ids     ~ "JZLCB1",
           TRUE ~ NA_character_
         )) %>%
  filter(!is.na(Group))

# 5) permutation helper (two-sided absolute mean-diff) comparing JZLCB1 vs Vehicle
perm_test_mean_diff <- function(x, g, nperm = 5000, seed = NULL) {
  if(!is.null(seed)) set.seed(seed)
  obs_diff <- abs(mean(x[g == "JZLCB1"], na.rm = TRUE) - mean(x[g == "Vehicle"], na.rm = TRUE))
  perm_diffs <- replicate(nperm, {
    g_perm <- sample(g)
    abs(mean(x[g_perm == "JZLCB1"], na.rm = TRUE) - mean(x[g_perm == "Vehicle"], na.rm = TRUE))
  })
  (sum(perm_diffs >= obs_diff, na.rm = TRUE) + 1) / (nperm + 1)
}

# 6) iterate families and run tests
family_list <- sort(unique(df$Family))

res_list <- lapply(family_list, function(fam) {
  tmp <- df %>% filter(Family == fam)
  mean_vehicle <- mean(tmp$RelAbund[tmp$Group == "Vehicle"], na.rm = TRUE)
  mean_jzlcb1     <- mean(tmp$RelAbund[tmp$Group == "JZLCB1"], na.rm = TRUE)
  log2fc <- log2((mean_jzlcb1 + pseudocount) / (mean_vehicle + pseudocount))
  
  vals_vehicle <- tmp$Log2Rel[tmp$Group == "Vehicle"]
  vals_jzlcb1     <- tmp$Log2Rel[tmp$Group == "JZLCB1"]
  
  n_vehicle <- sum(!is.na(vals_vehicle))
  n_jzlcb1     <- sum(!is.na(vals_jzlcb1))
  
  p_val <- NA_real_
  test_used <- NA_character_
  note <- NA_character_
  
  # require at least 2 observations per group to test
  if(n_vehicle >= 2 && n_jzlcb1 >= 2) {
    var_vehicle <- stats::var(vals_vehicle, na.rm = TRUE)
    var_jzlcb1     <- stats::var(vals_jzlcb1, na.rm = TRUE)
    
    if(!is.na(var_vehicle) && !is.na(var_jzlcb1) && var_vehicle > 0 && var_jzlcb1 > 0) {
      # both groups have variance -> Welch t-test
      t_res <- t.test(vals_jzlcb1, vals_vehicle, alternative = "two.sided", var.equal = FALSE)
      p_val <- t_res$p.value
      test_used <- "Welch t-test"
    } else {
      # one or both groups constant -> permutation fallback
      p_val <- perm_test_mean_diff(x = tmp$Log2Rel, g = tmp$Group, nperm = nperm_fallback, seed = seed_for_perm)
      test_used <- "permutation (mean diff)"
      note <- "Variance zero in one or both groups; used permutation fallback"
    }
  } else {
    note <- paste0("Insufficient samples: Vehicle n=", n_vehicle, ", JZLCB1 n=", n_jzlcb1)
  }
  
  data.frame(
    Family = fam,
    mean_Vehicle = mean_vehicle,
    mean_JZLCB1 = mean_jzlcb1,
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
family_results_table <- res_df %>% select(Family, mean_Vehicle, mean_JZLCB1, log2FC, p_value, FDR, test_used, note)

# 9) quick look and save
message("Top results (first 12 rows):")
print(head(family_results_table, 12))
write.csv(family_results_table, "family_vehicle_vs_jzlcb1_diff_results_ttest_permutation.csv", row.names = FALSE)










#Third Comparison between JZL (40-45)vs JZLCB1(46-51)
# ---------- USER SETTINGS (Vehicle vs JZL comparison) ----------
jzl_ids     <- 40:45      # numeric sample IDs that define Vehicle group
jzlcb1_ids     <- 46:51      # numeric sample IDs that define JZL+CB1 group
pseudocount <- 1e-6       # tiny value to avoid log(0)
nperm_fallback <- 5000    # permutation replicates when variance = 0
seed_for_perm <- 2025
# -----------------------------------------------------------------------------------------------

if(!exists("seqtab_taxnamed_ordered")) stop("seqtab_taxnamed_ordered not found in the environment.")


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
           !is.na(SampleNum) & SampleNum %in% jzl_ids ~ "JZL",
           !is.na(SampleNum) & SampleNum %in% jzlcb1_ids     ~ "JZLCB1",
           TRUE ~ NA_character_
         )) %>%
  filter(!is.na(Group))

# 5) permutation helper (two-sided absolute mean-diff) comparing JZLCB1 vs Vehicle
perm_test_mean_diff <- function(x, g, nperm = 5000, seed = NULL) {
  if(!is.null(seed)) set.seed(seed)
  obs_diff <- abs(mean(x[g == "JZLCB1"], na.rm = TRUE) - mean(x[g == "JZL"], na.rm = TRUE))
  perm_diffs <- replicate(nperm, {
    g_perm <- sample(g)
    abs(mean(x[g_perm == "JZLCB1"], na.rm = TRUE) - mean(x[g_perm == "JZL"], na.rm = TRUE))
  })
  (sum(perm_diffs >= obs_diff, na.rm = TRUE) + 1) / (nperm + 1)
}

# 6) iterate families and run tests
family_list <- sort(unique(df$Family))

res_list <- lapply(family_list, function(fam) {
  tmp <- df %>% filter(Family == fam)
  mean_jzl <- mean(tmp$RelAbund[tmp$Group == "JZL"], na.rm = TRUE)
  mean_jzlcb1     <- mean(tmp$RelAbund[tmp$Group == "JZLCB1"], na.rm = TRUE)
  log2fc <- log2((mean_jzlcb1 + pseudocount) / (mean_jzl + pseudocount))
  
  vals_jzl <- tmp$Log2Rel[tmp$Group == "JZL"]
  vals_jzlcb1     <- tmp$Log2Rel[tmp$Group == "JZLCB1"]
  
  n_jzl <- sum(!is.na(vals_jzl))
  n_jzlcb1     <- sum(!is.na(vals_jzlcb1))
  
  p_val <- NA_real_
  test_used <- NA_character_
  note <- NA_character_
  
  # require at least 2 observations per group to test
  if(n_jzl >= 2 && n_jzlcb1 >= 2) {
    var_jzl <- stats::var(vals_jzl, na.rm = TRUE)
    var_jzlcb1     <- stats::var(vals_jzlcb1, na.rm = TRUE)
    
    if(!is.na(var_jzl) && !is.na(var_jzlcb1) && var_jzl > 0 && var_jzlcb1 > 0) {
      # both groups have variance -> Welch t-test
      t_res <- t.test(vals_jzlcb1, vals_jzl, alternative = "two.sided", var.equal = FALSE)
      p_val <- t_res$p.value
      test_used <- "Welch t-test"
    } else {
      # one or both groups constant -> permutation fallback
      p_val <- perm_test_mean_diff(x = tmp$Log2Rel, g = tmp$Group, nperm = nperm_fallback, seed = seed_for_perm)
      test_used <- "permutation (mean diff)"
      note <- "Variance zero in one or both groups; used permutation fallback"
    }
  } else {
    note <- paste0("Insufficient samples: JZL n=", n_jzl, ", JZLCB1 n=", n_jzlcb1)
  }
  
  data.frame(
    Family = fam,
    mean_JZL = mean_jzl,
    mean_JZLCB1 = mean_jzlcb1,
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
family_results_table <- res_df %>% select(Family, mean_JZL, mean_JZLCB1, log2FC, p_value, FDR, test_used, note)

# 9) quick look and save
message("Top results (first 12 rows):")
print(head(family_results_table, 12))
write.csv(family_results_table, "family_jzl_vs_jzlcb1_diff_results_ttest_permutation.csv", row.names = FALSE)



