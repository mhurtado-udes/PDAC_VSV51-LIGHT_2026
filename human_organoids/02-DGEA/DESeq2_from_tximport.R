#VARIABLES DEFINITION
wd <- "[WORKING DIRECTORY]"

counts_dir <- "[SALMON FILES DIRECTORY]"
sample_metadata_file <- "[WORKING DIRECTORY]/study_design_group.txt"
tx2gene_file <- "[WORKING DIRECTORY]/tx2gene_gencode.v49.primary_assembly.annotation.txt"
gene_IDs2name_file <- "[WORKING DIRECTORY]/all_human_genes_ID_MHU_dups_removed.txt"

factor <- "group"
group1 <- "Non_infected"
group2 <- "VSVp"
group3 <- "VSV_hLIGHT"

max_padj <- 0.05
min_LFC <- 2

#CHANGE INTO WD AND LOG GENERATION
setwd(wd)

sink(file.path(wd, "output.log"), type = "output", split = TRUE)
sink(file(file.path(wd, "messages.log"), open = "a"), type = "message")

#PROCESS START
print("**************************************************")
print("STARTING PROCESS ...")

Sys.time()
version$version.string
print(paste("Working directory is", getwd()))

#LIBRARIES LOAD
print("**************************************************")
print("LOADING LIBRARIES ...")

library("tximport")
library("readr")
library("DESeq2")
library("IHW")
library("limma")
library("gplots")
library("pheatmap")
library("ggplot2")
library("ggrepel")
library("dplyr")
library("tidyr")
library("purrr")
library("ggpubr")

#DATA LOAD
print("**************************************************")
print("LOADING DATA ...")

samples <- read.table(sample_metadata_file, header=TRUE)
tx2gene <- read.csv(tx2gene_file, header = FALSE)
gene_IDs2name <- read.table(gene_IDs2name_file, header = FALSE, sep = "\t")

#SCRIPT BODY
print("**************************************************")
print("EXECUTING SCRIPT BODY ...")

#1-Input data
##1.1-Transcript abundance files and tximport / tximeta

colnames(gene_IDs2name) <- c("Gene_ID", "Gene_name")
dir <- counts_dir

rownames(samples) <- samples$sample
samples[,c("sample","organoid", "group", "sample_organoid")]

#samples_sel <- subset(samples, group %in% c(group1, group2))
#samples <- samples_sel

samples$organoid <- factor(samples$organoid)
samples$group <- factor(samples$group)
samples$sample_organoid <- factor(samples$sample_organoid)

files <- file.path(dir,paste0(samples$sample,"_salmon_std_quant.sf"))
names(files) <- samples$sample

txi <- tximport(files, type="salmon", tx2gene=tx2gene)

ddsTxi <- DESeqDataSetFromTximport(txi,
                                   colData = samples,
                                   design = ~ organoid + group)

dds <- ddsTxi

#2-Differential expression analysis
dds <- DESeq(dds)

res_list <- list()
res_list[[paste0(group2, "_vs_", group1)]] <- results(dds, contrast=c(factor, group2, group1), alpha=max_padj)
res_list[[paste0(group3, "_vs_", group1)]] <- results(dds, contrast=c(factor, group3, group1), alpha=max_padj)
res_list[[paste0(group3, "_vs_", group2)]] <- results(dds, contrast=c(factor, group3, group2), alpha=max_padj)

#2.2-p-values and adjusted p-values

for (name in names(res_list)){
  res_list[[name]] <- as.data.frame(res_list[[name]])
  res_list[[name]]$Gene_ID_original <- rownames(res_list[[name]])
  res_list[[name]]$Gene_ID <- sub("\\..*$", "", rownames(res_list[[name]]))
  res_list[[name]]$Gene_ID_2 <- res_list[[name]]$Gene_ID
  res_list[[name]]$reg <- ifelse(res_list[[name]]$log2FoldChange > 0, "up", "down")
  res_list[[name]]$gene_reg <- paste0(res_list[[name]]$Gene_ID_original, "_", res_list[[name]]$reg)
  res_list[[name]] <- merge(res_list[[name]], gene_IDs2name, by = "Gene_ID", all.x = TRUE)
  rownames(res_list[[name]]) <- res_list[[name]]$Gene_ID_original
  res_list[[name]]$Gene_ID_original <- NULL
  res_list[[name]]$Gene_ID <- rownames(res_list[[name]])
}

resOrdered_list <- list()
for (name in names(res_list)){
  resOrdered_list[[name]] <- res_list[[name]][order(res_list[[name]]$pvalue),]
}

resOrderedpadj_list <- list()
for (name in names(res_list)){
  resOrderedpadj_list[[name]] <- res_list[[name]][order(res_list[[name]]$padj),]
}

DEGs_extraction <- function(res) {
  DEGs_true_false <- res$padj < max_padj & abs(res$log2FoldChange) > min_LFC
  DEGs_true_false[is.na(DEGs_true_false)] <- FALSE
  DEGs <- rownames(res)[DEGs_true_false]
  return(DEGs)
}

DEGs_reg_extraction <- function(res) {
  DEGs_true_false <- res$padj < max_padj & abs(res$log2FoldChange) > min_LFC
  DEGs_true_false[is.na(DEGs_true_false)] <- FALSE
  DEGs <- res$gene_reg[DEGs_true_false]
  return(DEGs)
}

DEGs_up_extraction <- function(res) {
  DEGs_true_false <- res$padj < max_padj & res$log2FoldChange > min_LFC
  DEGs_true_false[is.na(DEGs_true_false)] <- FALSE
  DEGs <- rownames(res)[DEGs_true_false]
  return(DEGs)
}

DEGs_down_extraction <- function(res) {
  DEGs_true_false <- res$padj < max_padj & res$log2FoldChange < -min_LFC
  DEGs_true_false[is.na(DEGs_true_false)] <- FALSE
  DEGs <- rownames(res)[DEGs_true_false]
  return(DEGs)
}

DEGs_list <- list()
for (name in names(res_list)){
  DEGs_list[[name]] <- DEGs_extraction(res_list[[name]])
}

DEGs <- unique(unlist(DEGs_list))
n_DEGs <- length(DEGs)
n_DEGs

DEGs_reg_list <- list()
for (name in names(res_list)){
  DEGs_reg_list[[name]] <- DEGs_reg_extraction(res_list[[name]])
}

DEGs_reg <- unique(unlist(DEGs_reg_list))
n_DEGs_reg <- length(DEGs_reg)
n_DEGs_reg

DEGs_up_list <- list()
for (name in names(res_list)){
  DEGs_up_list[[name]] <- DEGs_up_extraction(res_list[[name]])
}

DEGs_down_list <- list()
for (name in names(res_list)){
  DEGs_down_list[[name]] <- DEGs_down_extraction(res_list[[name]])
}

################################################################################
ntd <- normTransform(dds)

matrix_all <- assay(ntd)
sample_names <- as.character(samples$sample[match(colnames(matrix_all), samples$sample)])
colnames(matrix_all) <- sample_names

#select <- order(res$padj, na.last=NA)[1:n_DEGs]
#matrix_DEGs <- assay(ntd)[select,]
matrix_DEGs <- assay(ntd)[DEGs, , drop = FALSE]
colnames(matrix_DEGs) <- sample_names

mat <- matrix_DEGs
mat_z <- t(scale(t(mat)))
mat_to_use <- mat_z

# coolmap(mat, margins=c(7,7), lhei=c(1,6), lwid=c(1,3))

# heatmap.2((mat_z), trace="none", scale="none", density.info="none", col=redblue(2766), margins=c(7,7), lhei=c(2,6), lwid=c(1,3))

df <- as.data.frame(colData(dds)[,c(factor, "organoid"), drop = FALSE])
rownames(df) <- colnames(mat_to_use)
colnames(df) <- c(factor, "organoid")

# pheatmap(mat_to_use, cluster_rows=TRUE, show_rownames=FALSE, cluster_cols=FALSE, annotation_col=df, angle_col = 45)

################################################################################
# PCA_plot <- plotPCA(ntd, intgroup=c("group")) +
#   theme(
#     axis.title = element_text(size = 30),
#     axis.text  = element_text(size = 30),
#     plot.title = element_text(size = 30, face = "bold"),
#     legend.text = element_text(size = 30),
#     legend.title = element_text(size = 30)
#   )

#####
# pca_data <- plotPCA(ntd, intgroup = "group", returnData = TRUE)
# percentVar <- round(100 * attr(pca_data, "percentVar"))
# xr <- range(pca_data$PC1, na.rm = TRUE)
# yr <- range(pca_data$PC2, na.rm = TRUE)
# lim <- range(c(xr, yr))
# 
# 
# PCA_plot_2 <- ggplot(pca_data, aes(PC1, PC2, color = group)) +
#   geom_point(size = 6) +
#   geom_text_repel( aes(label = patient), size = 8, show.legend = FALSE ) +
#   xlab(paste0("PC1: ", percentVar[1], "% variance")) +
#   ylab(paste0("PC2: ", percentVar[2], "% variance")) +
#   coord_fixed(ratio = 1, xlim = lim, ylim = lim) +
#   theme_minimal() +
#   theme(
#     axis.title = element_text(size = 30),
#     axis.text  = element_text(size = 30),
#     plot.title = element_text(size = 30, face = "bold"),
#     legend.text = element_text(size = 30),
#     legend.title = element_text(size = 30)
#   )

#####
rv <- rowVars(matrix_all)
select <- order(rv, decreasing = TRUE)[1:500]

pca <- prcomp(t(matrix_all[select, ]), scale. = FALSE)
df_pca <- data.frame(
  sample = rownames(pca$x),
  PC1 = pca$x[,1],
  PC2 = pca$x[,2]
)
df_pca_complete <- merge(df_pca, samples, by = "sample")
var_exp <- (pca$sdev^2) / sum(pca$sdev^2)
var_exp_table <- data.frame(PC = paste0("PC", seq_along(var_exp)),
                            Percent = round(100 * var_exp, 1))
xr_2 <- range(df_pca_complete$PC1, na.rm = TRUE)
yr_2 <- range(df_pca_complete$PC2, na.rm = TRUE)
lim_2 <- range(c(xr_2, yr_2))

PCA_plot_3 <- ggplot(df_pca_complete, aes(PC1, PC2, color = group)) +
  geom_point(size = 6) +
  geom_text_repel( aes(label = sample_organoid), size = 8, show.legend = FALSE ) +
  xlab(paste0("PC1: ", round(var_exp_table[1,2], 1), "% variance")) +
  ylab(paste0("PC2: ", round(var_exp_table[2,2], 1), "% variance")) +
  coord_fixed(ratio = 1, xlim = lim_2, ylim = lim_2) +
  theme_minimal() +
  theme(
    axis.title = element_text(size = 30),
    axis.text  = element_text(size = 30),
    plot.title = element_text(size = 30, face = "bold"),
    legend.text = element_text(size = 30),
    legend.title = element_text(size = 30)
  )

################################################################################
plot_table <- function(res) {
	res_df <- as.data.frame(res)
	res_df$log2baseMean <- log2(res_df$baseMean + 1)
	res_df$significance <- ifelse(
	!is.na(res_df$padj) & !is.na(res_df$log2FoldChange) &
	res_df$padj < max_padj & abs(res_df$log2FoldChange) > min_LFC,
	"Significant", "Not Significant")
	res_df$Gene_name[is.na(res_df$Gene_name)] <- sub("\\.[^.]*$", "", res_df$Gene_ID[is.na(res_df$Gene_name)])
	res_df_no_NA <- na.omit(res_df)
	return(res_df_no_NA)
}

volcano_plot <- function(res) {
	res_df_no_NA <- plot_table(res)
	
	volcano_plot <- ggplot(res_df_no_NA, aes(x = log2FoldChange, y = -log10(padj), color = significance)) +
    geom_point(alpha = 0.8) +
    scale_color_manual(values = c("grey", "red")) +
    theme_minimal() +
    labs(x = "log2 Fold Change", y = "-log10(p-value)") +
    geom_vline(xintercept = c(-min_LFC, min_LFC), linetype = "solid") +
    geom_hline(yintercept = -log10(max_padj), linetype = "solid") +
    theme(
      axis.title = element_text(size = 32),
      axis.text  = element_text(size = 28),
      legend.text = element_text(size = 28),
      legend.title = element_text(size = 28),
      plot.title = element_text(size = 30, face = "bold")) +
    guides(color = guide_legend(override.aes = list(size = 25)))
    return(volcano_plot)
}

ma_plot <- function(res) {
	res_df_no_NA <- plot_table(res)
	
	
	ma_plot <- ggplot(res_df_no_NA, aes(x = log2baseMean, y = log2FoldChange, color = significance)) +
	geom_point(alpha = 0.8) +
	scale_color_manual(values = c("grey", "red")) +
	theme_minimal() +
	labs(x = "log2 normalized counts", y = "log2 Fold Change") +
	geom_hline(yintercept = c(-min_LFC, min_LFC), linetype = "solid")
	return(ma_plot)
}

volcano_plots_list <- list()
for (name in names(res_list)){
  volcano_plots_list[[name]] <- volcano_plot(res_list[[name]])
}

ma_plots_list <- list()
for (name in names(res_list)){
  ma_plots_list[[name]] <- ma_plot(res_list[[name]])
}

################################################################################

df_barplot <- data.frame(
  group = names(DEGs_up_list),
  up    = sapply(DEGs_up_list, length),
  down  = sapply(DEGs_down_list, length)
)

df_barplot$down_neg <- -df_barplot$down

df_barplot$group <- factor(df_barplot$group, levels = df_barplot$group)

DEGs_by_comp_barplot <- ggplot(df_barplot, aes(y = group)) +
  geom_col(aes(x = down_neg), fill = "steelblue") +
  geom_col(aes(x = up),       fill = "firebrick") +
  geom_vline(xintercept = 0, color = "black") +
  labs(
    x = "DEGs number",
    y = "",
    title = "DEGs by comparison"
  ) +
  theme_minimal()

################################################################################
#3-Exploring and exporting results
#3.1-Exporting results to CSV files

resSig_list <- list()
for (name in names(res_list)){
  resSig_list[[name]] <- subset(resOrderedpadj_list[[name]], padj < max_padj & abs(log2FoldChange) > min_LFC)
  resSig_list[[name]]
  
}

resSig_up_list <- list()
for (name in names(resSig_list)){
  resSig_up_list[[name]] <- subset(resSig_list[[name]], log2FoldChange > 0)
  resSig_up_list[[name]]
  
}

resSig_down_list <- list()
for (name in names(resSig_list)){
  resSig_down_list[[name]] <- subset(resSig_list[[name]], log2FoldChange < 0)
  resSig_down_list[[name]]
  
}

################################################################################
#Different regulation in DEA DEGs
resSig_list2 <- resSig_list
for (name in names(resSig_list2)){
  resSig_list2[[name]]$comparison <- name
}

all_DEA_sig_genes_sub <- bind_rows(resSig_list2, .id = "source_table")

DEA_diff_reg_genes <- all_DEA_sig_genes_sub %>%
  group_by(Gene_ID) %>%
  filter(n_distinct(reg) > 1) %>%
  ungroup() %>%
  arrange(Gene_ID) %>%
  transmute(
    Gene_ID,
    Gene_ID_2,
    reg,
    Gene_name,
    comparison,
  )

################################################################################

all_sig_genes_repeated <- unlist(DEGs_reg_list, use.names = FALSE)
sig_genes_freq_table <- as.data.frame(table(all_sig_genes_repeated))
colnames(sig_genes_freq_table) <- c("gene_reg", "n_comparison")

gene_to_analysis <- map(
  names(DEGs_reg_list),
  ~ tibble(
    gene_reg = DEGs_reg_list[[.x]],  
    analysis = .x                                  
  )
) %>%
  bind_rows() %>%
  group_by(gene_reg) %>%
  summarise(analysis = paste(unique(analysis), collapse = ", "))

sig_genes_freq_table <- sig_genes_freq_table %>%
  left_join(gene_to_analysis, by = "gene_reg")

histogram <- ggplot(sig_genes_freq_table, aes(x = n_comparison)) +
  geom_histogram(binwidth = 1, fill = "steelblue", color = "white") +
  scale_x_continuous( breaks = seq(min(sig_genes_freq_table$n_comparison), max(sig_genes_freq_table$n_comparison), by = 1) ) +
  labs(
    title = "sig_genes n comparison",
    x = "n comparison",
    y = "Frequency"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(size = 24, face = "bold"), axis.title = element_text(size = 24), axis.text = element_text(size = 24))

sig_genes_freq_table <- sig_genes_freq_table %>%
  separate(gene_reg, into = c("Gene_ID", "Reg"), sep = "_(?=[^_]+$)", remove = TRUE) %>%
  select(Gene_ID, Reg, n_comparison, analysis)
sig_genes_freq_table$Gene_ID_original <- sig_genes_freq_table$Gene_ID
sig_genes_freq_table$Gene_ID <- sub("\\..*$", "", sig_genes_freq_table$Gene_ID)
sig_genes_freq_table$Gene_ID_2 <- sig_genes_freq_table$Gene_ID

sig_genes_freq_table_w_info <- merge(gene_IDs2name, sig_genes_freq_table, by = "Gene_ID", all.y = TRUE)
sig_genes_freq_table_w_info <- sig_genes_freq_table_w_info[order(-sig_genes_freq_table_w_info$n_comparison), ]

sig_genes_freq_table_w_info$Gene_ID <- sig_genes_freq_table_w_info$Gene_ID_original
sig_genes_freq_table_w_info$Gene_ID_original <- NULL
sig_genes_freq_table_w_info <- sig_genes_freq_table_w_info[, c(names(sig_genes_freq_table_w_info)[1], "Gene_ID_2", setdiff(names(sig_genes_freq_table_w_info), c(names(sig_genes_freq_table_w_info)[1], "Gene_ID_2")))]

histogram <- ggarrange(histogram, ncol=1, nrow=1, common.legend = FALSE, legend="right")


#DATA EXPORT
print("**************************************************")
print("EXPORTING DATA ...")

dir.create(file.path(getwd(), "output"))

for (name in names(res_list)) {
  write.csv(res_list[[name]], file = file.path(wd, "output", paste0("DEA_", name, "_all", ".csv")))
}

for (name in names(resSig_list)) {
  write.csv(resSig_list[[name]], file = file.path(wd, "output", paste0("DEA_", name, "_sig", ".csv")))
}

for (name in names(resSig_up_list)) {
  write.csv(resSig_up_list[[name]], file = file.path(wd, "output", paste0("DEA_", name, "_sig_upreg", ".csv")))
}

for (name in names(resSig_down_list)) {
  write.csv(resSig_down_list[[name]], file = file.path(wd, "output", paste0("DEA_", name, "_sig_downreg", ".csv")))
}

ggsave(file.path(getwd(), "output", "PCA_plot.png"), PCA_plot_3, width = 12, height = 12, dpi = 300)
ggsave(file.path(getwd(), "output", "PCA_plot.pdf"), PCA_plot_3, width = 12, height = 12, dpi = 300, device = "pdf")

for (name in names(volcano_plots_list)) {
  ggsave(file.path(getwd(), "output", paste0("DEA_", name, "_volcano", ".png")), volcano_plots_list[[name]], width = 12, height = 9, dpi = 300)
  ggsave(file.path(getwd(), "output", paste0("DEA_", name, "_volcano", ".pdf")), volcano_plots_list[[name]], width = 12, height = 9, dpi = 300, device = "pdf")
}

for (name in names(ma_plots_list)) {
  ggsave(file.path(getwd(), "output", paste0("DEA_", name, "_ma", ".png")), ma_plots_list[[name]], width = 12, height = 9, dpi = 300)
  ggsave(file.path(getwd(), "output", paste0("DEA_", name, "_ma", ".pdf")), ma_plots_list[[name]], width = 12, height = 9, dpi = 300, device = "pdf")
}

ggsave(file.path(getwd(), "output", "DEGs_by_comp_barplot.png"), DEGs_by_comp_barplot, width = 12, height = 9, dpi = 300)
ggsave(file.path(getwd(), "output", "DEGs_by_comp_barplot.pdf"), DEGs_by_comp_barplot, width = 12, height = 9, dpi = 300, device = "pdf")

ggsave(file.path(getwd(), "output", "shared_DEGs_barplot.png"), histogram, width = 18, height = 14, dpi = 300)
ggsave(file.path(getwd(), "output", "shared_DEGs_barplot.pdf"), histogram, width = 18, height = 14, dpi = 300, device = "pdf")

write.table(sig_genes_freq_table_w_info, file = file.path(getwd(), "output", "sig_Genes_n_comparison.txt"), quote = FALSE, col.names = TRUE, row.names = FALSE, sep = "\t")
write.table(DEA_diff_reg_genes, file = file.path(getwd(), "output", "diff_reg_genes.txt"), quote = FALSE, col.names = TRUE, row.names = FALSE, sep = "\t")

# pdf("output/heatmap_coolmap.pdf")
# coolmap(mat, margins=c(7,7), lhei=c(1,6), lwid=c(1,3))
# dev.off()
# 
# pdf("output/heatmap_heatmap2.pdf")
# heatmap.2((mat_z), trace="none", scale="none", density.info="none", col=redblue(2766), margins=c(7,7), lhei=c(2,6), lwid=c(1,3))
# dev.off()

pdf("output/heatmap_pheatmap.pdf")
pheatmap(mat_to_use, cluster_rows=TRUE, show_rownames=FALSE, cluster_cols=FALSE, annotation_col=df, angle_col = 45)
dev.off()

#ENVIRONMENT SAVING
print("**************************************************")
print("SAVING ENVIRONMENT ...")

dir.create(file.path(getwd(), "run"))
save.image(file = file.path(getwd(), "run", "environment.RData"))

#PROCESS END
print("**************************************************")
print("ENDING PROCESS ...")

Sys.time()

#END
print("**************************************************")

#LOG CLOSING
sink(NULL, type = "output")
sink(NULL, type = "message")
