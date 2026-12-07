# LD_PRELOAD=/mnt/share1/scratch/haodong/software/pixi_env/base/.pixi/envs/default/lib/libstdc++.so.6 R

library(DESeq2)
library(pheatmap)
library(ggplot2)
library(dplyr)
library(matrixStats)
library(PCAtools)
library(ggalt)
library(sva)
library(biomaRt)
library(ComplexHeatmap)
library(RColorBrewer)
library(EDASeq)
library(edgeR)

#### Environment setting ####

counts <- read.delim("/mnt/share1/scratch/haodong/Project/Merge_EN00012678_1/EN00012678_1/No_downsample_RNA/Annotation/featureCounts.countTable.annotated.tsv", check.names = FALSE, stringsAsFactors = FALSE, quote = "", na.strings = "NA")
OUTDIR <- "/mnt/share1/scratch/haodong/Project/Merge_EN00012678_1/EN00012678_1/NormalDE"

samples <- data.frame(
  Sample = c("81", "88", "G3A", "G3B", "N1", "N2"),
  BAM = c("H9SETD1BiN81", "H9SETD1BiN88", "H9SETD1BiNG3A", "H9SETD1BiNG3B", "H9WTiN1", "H9WTiN2"),
  Group = c("M8188", "M8188", "G3", "G3", "WT", "WT"),
  stringsAsFactors = FALSE
)

#### load the raw count matrix ####

sample_order <- c("N1", "N2", #WT
                  "81", "88",  #frameshift mutation
                  "G3A","G3B"  #G3
                  )
counts <- counts[!is.na(counts$Geneid), , drop = FALSE]
bam_order <- samples$BAM[match(sample_order, samples$Sample)] # reoder samples$Sample according to sample_order, then reorder the BAM too
rawcount <- counts[, bam_order, drop = FALSE]
colnames(rawcount) <- sample_order
rownames(rawcount) <- counts$Geneid
dim(rawcount)

## design matrix (anno table)
anno <- data.frame(
    Sample = c(
        "N1", "N2",
        "81", "88",
        "G3A", "G3B"
    ),
    Condition = c(
        "WT", "WT",
        "M8188", "M8188",
        "G3", "G3"
    )
)

rownames(anno) <- anno$Sample
anno <- anno[colnames(rawcount), , drop = FALSE]
anno$Condition <- factor(anno$Condition, levels = c("WT", "M8188", "G3"))

## check the raw count quality
rawcount_list <- newSeqExpressionSet(as.matrix(rawcount),phenoData = anno)
group_colors <- c(WT = "purple", M8188 = "yellow", G3 = "green")
colors <- unname(group_colors[as.character(anno$Condition)])

## bar plot by EDAseq
pdf(file.path(OUTDIR, "RLE_rawcount_plot.pdf"), width = 10, height = 6)
plotRLE(rawcount_list, las = 2, ylab = "Relative Log Expression",
        outline = FALSE, cex.axis = 0.5, col = colors,
        main = "Boxplots", cex.main = 1)
dev.off()

## PCA plots by PCA tools
anno <- anno[match(colnames(rawcount), anno$Sample),] ## reordering anno rows with colnames of rawcount
lograwcount <- as.matrix(log2(rawcount +1))  ## log transformation of rawcount for PCA plot 

top1000.order <- head(order(matrixStats::rowVars(lograwcount), decreasing = TRUE), 1000) ## taking top 1000 genes having highest variance selected from all the genes in the input
p <- PCAtools::pca(mat = lograwcount[top1000.order,], metadata = anno, removeVar = 0.01) ## performing PCA

pca_plot <- PCAtools::biplot(
    p,
    lab = p$metadata$Sample,
    colby = "Condition",
    colkey = group_colors,
    hline = 0, vline = 0,
    legendPosition = "right",
    encircle = FALSE
)
ggplot2::ggsave(
    file.path(OUTDIR, "PCA_rawcount_plot.pdf"),
    plot = pca_plot,
    width = 10, height = 7
)
print(pca_plot)

####################### 2. filter low counts #######################

## plot counts -> cpm
raw_cpm<-cpm(rawcount)
pdf(file.path(OUTDIR, "counts_vs_CPM1.pdf"), width = 7, height = 6)
plot(
    raw_cpm[, 1], rawcount[, 1], # Using G3 as an example
    ylim = c(0, 200), xlim = c(0, 6),
    xlab = "CPM", ylab = "count",
    main = colnames(rawcount)[10]
)
abline(v = 4.5, h = 135, col = "red")
dev.off() # check the cpm results

### filter low cpm gene

## CPM cut-off=2
filtered <- rowSums(raw_cpm > 2) >= 2
table(filtered)
filtercount <- rawcount[filtered,]
dim(filtercount)
filtercount_list <- EDASeq::newSeqExpressionSet(as.matrix(filtercount),phenoData = anno)

## bar plot by EDAseq

pdf(file.path(OUTDIR, "RLE_plot_filter.pdf"), width = 10, height = 6)
plotRLE(filtercount_list, las = 2, ylab = "Relative Log Expression",
        outline = FALSE, cex.axis = 0.5, col = colors,
        main = "Boxplots", cex.main = 1)
dev.off()

## PCA plots by PCA tools

anno <- anno[match(colnames(filtercount), anno$Sample), , drop = FALSE]
logfiltercount <- log2(as.matrix(filtercount) + 1)

top1000.order <- head(order(matrixStats::rowVars(logfiltercount), decreasing = TRUE),1000)

p_filtered <- PCAtools::pca(mat = logfiltercount[top1000.order, , drop = FALSE],metadata = anno,removeVar = 0.01)

pca_filtered <- PCAtools::biplot(
    p_filtered,
    lab = p_filtered$metadata$Sample,
    colby = "Condition",
    colkey = group_colors,
    hline = 0, vline = 0,
    legendPosition = "right",
    encircle = FALSE
)

ggplot2::ggsave(
    file.path(OUTDIR, "PCA_plot_filter.pdf"),
    plot = pca_filtered,
    width = 10, height = 7
)
print(pca_filtered)
############################### 3. Create DESeq2 datasets #############################

### filter counts

## CPM cut-off = numeric threshold or using filterByExpr function to give

##dds <- DESeqDataSetFromMatrix(countData = rawcount, colData = anno, design = ~Condition )   ##rawcount ## simpledesign
##dds <- DESeqDataSetFromMatrix(countData = rawcount, colData = anno, design =  ~Batch+Condition )  ###USE this one if you have extra col in anno data with Batch info
dds = DESeq2::DESeqDataSetFromMatrix(countData = filtercount, colData = anno, design = ~ Condition)  ## have to keep integer count initially ##https://github.com/zhangyuqing/ComBat-seq/issues/7

##When considering batch effects in group design of Deseq2, it takes into account the mean differences across batch, not necessarily the variance differences. ComBat-Seq is designed to address both mean and variance batch effects.
###In theory, no, you do not need to include batch as a covariate any more. However, you can always try both and evaluate the results. 
##https://github.com/zhangyuqing/ComBat-seq/issues/7

##View(counts(dds))

dds <- DESeq2::estimateSizeFactors(dds)

rld <- DESeq2::rlog(dds, blind = TRUE) ### Transform counts for data visualization #options (1) vst > 30 samples (2) rld < 30 samples so I decided to use rlog normalization
##rld <- DESeq2::rlog(dds, blind = TRUE)
##vsd <- DESeq2::vst(dds, blind = TRUE)

## Extract rlog-transformed values for visualization
rlog_counts <- as.data.frame(SummarizedExperiment::assay(rld))

## Run DESEQ2
dds <- DESeq(dds)

##ensure your data is a good fit for the DESeq2 model
plotDispEsts(dds)
pdf(file.path(OUTDIR, "Dispersion_estimates.pdf"), width = 7, height = 6)
DESeq2::plotDispEsts(dds)
dev.off()
table(S4Vectors::mcols(dds)$betaConv, useNA = "ifany") # back TRUE means a good fit

## check the rlog-transformed counts quality
normalizedcount_list <- newSeqExpressionSet(as.matrix(rlog_counts),phenoData = anno)

## bar plot by EDAseq
pdf(file.path(OUTDIR, "RLE_plot_normalised.pdf"), width = 10, height = 6)
plotRLE(normalizedcount_list, las = 2, ylab = "Relative Log Expression",
        outline = FALSE, cex.axis = 0.5, col = colors,
        main = "Boxplots", cex.main = 1)
dev.off()

## PCA plots by PCA tools
anno <- anno[match(colnames(rlog_counts), anno$Sample),]
lograwcount <- as.matrix(log2(rlog_counts +1))

top1000.order <- head(order(matrixStats::rowVars(lograwcount), decreasing = TRUE), 1000)
p <- PCAtools::pca(mat = lograwcount[top1000.order,], metadata = anno, removeVar = 0.01)

pca_plot <- PCAtools::biplot(
    p,
    lab = p$metadata$Sample,
    colby = "Condition",
    colkey = group_colors,
    hline = 0, vline = 0,
    legendPosition = "right",
    encircle = FALSE
)
ggplot2::ggsave(
    file.path(OUTDIR, "PCA_plot_normalised.pdf"),
    plot = pca_plot,
    width = 10, height = 7
)
print(pca_plot)

## Density plots of raw data, filtered data and rlog-transformed data

pdf(file.path(OUTDIR, "Expression_density_plots.pdf"), width = 15, height = 5)

nsamples <- ncol(rawcount)
col <- brewer.pal(nsamples, "Paired") # select 10 kinds color from Paired
par(mfrow=c(1,3))

lcpm <- cpm(rawcount, log=TRUE)
plot(density(lcpm[,1]), col=col[1], lwd=2, ylim=c(0,1), las=2, 
     main="", xlab="")
title(main="Raw data", xlab="Log-cpm")
for (i in 2:nsamples){
  den <- density(lcpm[,i])
  lines(den$x, den$y, col=col[i], lwd=2)
}
legend("topright", colnames(rawcount), text.col=col, bty="n")

lcpm <- cpm(filtercount, log=TRUE)
plot(density(lcpm[,1]), col=col[1], lwd=2, ylim=c(0,0.30), las=2, 
     main="", xlab="")
title(main="Filtered data", xlab="Log-cpm")
for (i in 2:nsamples){
  den <- density(lcpm[,i])
  lines(den$x, den$y, col=col[i], lwd=2)
}
legend("topright", colnames(rawcount), text.col=col, bty="n")

lcpm <- cpm(rlog_counts, log=TRUE)
plot(density(lcpm[,1]), col=col[1], lwd=2, ylim=c(0,2), las=2, 
     main="", xlab="")
title(main="Normalized data", xlab="Log-cpm")
for (i in 2:nsamples){
  den <- density(lcpm[,i])
  lines(den$x, den$y, col=col[i], lwd=2)
}
legend("topright", colnames(rawcount), text.col=col, bty="n")

dev.off()

########################## 4. contrast based comparison ##########################

res_M8188VSwt <- DESeq2::results(dds, contrast = c("Condition", "M8188", "WT"))
res_G3VSwt <- DESeq2::results(dds, contrast = c("Condition", "G3", "WT"))

DE_M8188VSwt <- as.data.frame(res_M8188VSwt) %>%
    mutate(DE = case_when(
        is.na(padj) ~ "NA_padj",
        padj < 0.05 & log2FoldChange < -0.58 ~ "Down",
        padj < 0.05 & log2FoldChange > 0.58 ~ "Up",
        TRUE ~ "NotSig"
    ))

DE_G3VSwt <- as.data.frame(res_G3VSwt) %>%
    mutate(DE = case_when(
        is.na(padj) ~ "NA_padj",
        padj < 0.05 & log2FoldChange < -0.58 ~ "Down",
        padj < 0.05 & log2FoldChange > 0.58 ~ "Up",
        TRUE ~ "NotSig"
    ))

########################## 5. calculate TPM ##########################

## calculate TPMs
normalized_counts <- DESeq2::counts(dds, normalized = TRUE)  ## Extract normalized counts on the count scale for TPM calculation
geneLengths <- counts[, c("Geneid", "Length")]
geneLengths <- geneLengths[match(rownames(normalized_counts), geneLengths$Geneid),, drop = FALSE]

tpm <- function(counts, lengths) {
  rate <- counts / lengths
  rate / sum(rate) * 1e6
}

tpms <- apply(normalized_counts, 2, function(x) tpm(x, geneLengths$Length))

########################## 6. concatenate DE and TPMs tables ##########################

####### function of merge multiple data frames by rownames
multimerge <- function (mylist) {
  ## mimics a recursive merge or full outer join
 
  unames <- unique(unlist(lapply(mylist, rownames)))
 
  n <- length(unames)
 
  out <- lapply(mylist, function(df) {
    tmp <- matrix(
        nrow = n, ncol = ncol(df), 
        dimnames = list(unames,colnames(df))
    )
    tmp[rownames(df), ] <- as.matrix(df)
    return(tmp)
  })
 
  stopifnot(all(sapply(out, function(x) identical(rownames(x), unames))))
 
  bigout <- do.call(cbind, out)
  colnames(bigout) <- paste(rep(names(mylist), sapply(mylist, ncol)), 
  unlist(sapply(mylist, colnames)), sep = "_")
  return(bigout)
}

dat_lst <- list(
    TPM = tpms[, sample_order, drop = FALSE],
    M8188VSwt = DE_M8188VSwt[, c("log2FoldChange", "padj", "DE")],
    G3VSwt = DE_G3VSwt[, c("log2FoldChange", "padj", "DE")]
)

DEexpr_tab <- as.data.frame(multimerge(dat_lst))

colnames(DEexpr_tab) <- c(
    sample_order,
    "M8188vsWT_log2FoldChange", "M8188vsWT_padj", "M8188vsWT_Sig",
    "G3vsWT_log2FoldChange", "G3vsWT_padj", "G3vsWT_Sig"
)

numeric_cols <- setdiff(names(DEexpr_tab), grep("_Sig$", names(DEexpr_tab), value = TRUE))
DEexpr_tab[numeric_cols] <- lapply(DEexpr_tab[numeric_cols], as.numeric)

genes.table <- counts[, c("Geneid", "GeneSymbol")]
DEexpr_tab$Geneid <- rownames(DEexpr_tab)

DEexpr_tab <- DEexpr_tab %>%
    left_join(genes.table, by = "Geneid") %>%
    dplyr::select(Geneid, GeneSymbol, everything()) %>%
    unique()

write.csv(DEexpr_tab,file.path(OUTDIR, "H9_DESeq2_TPM_results.csv"),row.names = FALSE,na = "NA")

#### Plot ####

### correlation plot
library(corrplot)
DEexpr_tab <- read.csv("/mnt/share1/scratch/haodong/Project/Merge_EN00012678_1/EN00012678_1/NormalDE/H9_DESeq2_TPM_results.csv",row.names = 1,check.names = FALSE)
sample_cols <- c("N1", "N2", "81", "88", "G3A", "G3B")
logMat_exp <- log2(as.matrix(DEexpr_tab[, sample_cols, drop = FALSE]) + 1)
pdf(file.path(OUTDIR, "correlation_plot.pdf"), width = 10, height = 8)
corrplot(cor(logMat_exp))
dev.off()

# bubble plot

DEexpr_tab$GeneName <- DEexpr_tab$GeneSymbol
DEexpr_tab["ENSG00000258702", "GeneName"] <- "ENSG00000258702"

selected_genes_M8188 <- c("GRIN3A")

selected_tpm_M8188 <- DEexpr_tab[
    DEexpr_tab$GeneName %in% selected_genes_M8188,
    c("GeneName", "N1", "N2", "81", "88")
] %>%
    tidyr::gather(key = "Sample", value = "TPM", -GeneName) %>%
    dplyr::left_join(anno[, c("Sample", "Condition")], by = "Sample") %>%
    dplyr::group_by(Condition, GeneName) %>%
    dplyr::summarise_at(dplyr::vars(TPM), list(Mean_TPM = mean))

selected_genes_G3 <- c(
    "GBA1", "H19", "IFI27L1", "TTYH1", "PCDHB5",
    "CUTA", "NAPRT", "PTP4A3", "ENSG00000258702"
)

selected_tpm_G3 <- DEexpr_tab[
    DEexpr_tab$GeneName %in% selected_genes_G3,
    c("GeneName", "N1", "N2", "G3A", "G3B")
] %>%
    tidyr::gather(key = "Sample", value = "TPM", -GeneName) %>%
    dplyr::left_join(anno[, c("Sample", "Condition")], by = "Sample") %>%
    dplyr::group_by(Condition, GeneName) %>%
    dplyr::summarise_at(dplyr::vars(TPM), list(Mean_TPM = mean))

p_M8188 <- ggplot(selected_tpm_M8188) +
    geom_point(aes(x = Condition, y = Mean_TPM,
                   color = GeneName, size = Mean_TPM)) +
    labs(title = "M8188 vs WT", x = "Condition", y = "Mean TPM") +
    theme_bw()

p_G3 <- ggplot(selected_tpm_G3) +
    geom_point(aes(x = Condition, y = Mean_TPM,
                   color = GeneName, size = Mean_TPM)) +
    labs(title = "G3 vs WT", x = "Condition", y = "Mean TPM") +
    theme_bw()

p_bubble <- patchwork::wrap_plots(p_M8188, p_G3, ncol = 2)

ggsave(file.path(OUTDIR, "bubble_plot.pdf"),
       plot = p_bubble, width = 12, height = 6)

#### Heatmap for all samples ####

heatmap_dat <- subset(
    DEexpr_tab,
    M8188vsWT_Sig %in% c("Up", "Down") |
        G3vsWT_Sig %in% c("Up", "Down")
)

logMat_exp <- log2(as.matrix(heatmap_dat[, sample_cols, drop = FALSE]) + 1)
heat_colors <- colorRampPalette(c("navy", "white", "firebrick3"))(50)
annotation_col <- anno[sample_cols, "Condition", drop = FALSE]

pheatmap::pheatmap(
    logMat_exp,
    labels_row = heatmap_dat$GeneName,
    scale = "row",
    border_color = NA,
    cluster_cols = FALSE,
    cluster_rows = TRUE,
    treeheight_col = 0,
    main = paste("All samples:", nrow(logMat_exp), "DE genes"),
    color = heat_colors,
    annotation_col = annotation_col,
    filename = file.path(OUTDIR, "all_samples_heatmap.pdf"),
    width = 8,
    height = 6
)

#### Volcano plots ####

volcano_colors <- c(Down = "blue", NotSig = "grey", Up = "red")

volcano_theme <- theme_bw(base_size = 12, base_family = "Times") +
    theme(
        legend.position = "right",
        panel.grid = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(face = "bold", color = "black", size = 8),
        plot.title = element_text(hjust = 0.5),
        axis.text = element_text(color = "black", size = 12),
        axis.title = element_text(face = "bold", color = "black", size = 12)
    )

volcano_M8188 <- ggplot(DEexpr_tab, aes(
    x = M8188vsWT_log2FoldChange,
    y = -log10(M8188vsWT_padj),
    color = M8188vsWT_Sig
)) +
    geom_point(alpha = 0.6, size = 2, na.rm = TRUE) +
    scale_color_manual(values = volcano_colors) +
    geom_hline(yintercept = -log10(0.05), linetype = 2, linewidth = 0.6) +
    geom_vline(xintercept = c(-0.58, 0.58), linetype = 2, linewidth = 0.6) +
    ggrepel::geom_text_repel(
        data = subset(DEexpr_tab, M8188vsWT_Sig %in% c("Up", "Down")),
        aes(label = GeneName), color = "black", family = "Times",
        size = 3, max.overlaps = Inf, seed = 1, show.legend = FALSE
    ) +
    labs(x = "log2 (Fold Change)", y = "-log10 (padj)", title = "M8188 vs WT") +
    volcano_theme

ggsave(file.path(OUTDIR, "M8188_vs_WT_volcano.pdf"),
       plot = volcano_M8188, width = 7, height = 6)

volcano_G3 <- ggplot(DEexpr_tab, aes(
    x = G3vsWT_log2FoldChange,
    y = -log10(G3vsWT_padj),
    color = G3vsWT_Sig
)) +
    geom_point(alpha = 0.6, size = 2, na.rm = TRUE) +
    scale_color_manual(values = volcano_colors) +
    geom_hline(yintercept = -log10(0.05), linetype = 2, linewidth = 0.6) +
    geom_vline(xintercept = c(-0.58, 0.58), linetype = 2, linewidth = 0.6) +
    ggrepel::geom_text_repel(
        data = subset(DEexpr_tab, G3vsWT_Sig %in% c("Up", "Down")),
        aes(label = GeneName), color = "black", family = "Times",
        size = 3, max.overlaps = Inf, seed = 1, show.legend = FALSE
    ) +
    labs(x = "log2 (Fold Change)", y = "-log10 (padj)", title = "G3 vs WT") +
    volcano_theme

ggsave(file.path(OUTDIR, "G3_vs_WT_volcano.pdf"),
       plot = volcano_G3, width = 7, height = 6)
