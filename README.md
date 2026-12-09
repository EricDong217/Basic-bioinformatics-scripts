# There are several basic bioinformatics scripts for reference

## CUT&RUN Analysis

1. Environment setup and name maps
2. Rename FASTQ files and first QC
3. Trimming and second QC
4. Alignment and deduplication
5. SEACR peak calling (IgG file or 0.01 numeric threshold)
6. Remove blacklist regions
7. Consensus peaks for downstream analysis
8. Visualization in IGV

## Bulk RNAseq Differential Analysis

### 1 Preprocessing

1. Environment setup
2. Merge technical replicates
3. Rename FASTQ files and first QC
4. Trimming and second QC
5. Alignment and gene quantification
6. Organising gene quantification
7. Annotation

### 2 Differential analysis

1. Environment setup
2. Load raw counts matrix and quality check
3. Filter counts and quality check
4. Create DESeq2 datasets and quality check
5. Density plots of raw counts, filtered counts, and rlog-transformed counts
6. Contrast based comparison
7. Calculate TPM
8. Concatenate DE and TPM tables

### 3 Visualization

1. Correlation plot
2. Bubble plot
3. Heatmap plot
4. Volcano plot

## From WGS to SNPs Analysis

1. Environment setup
2. First QC
3. Merge FASTQ runs, keeping the same run order for both mates
4. Align and sort the merged FASTQ pair
5. Remove duplicate reads from the merged, sorted alignment
6. Recalibrate base quality using BQSR
7. Generate gVCF with reference confidence information
8. Genotype gVCF to generate a standard variant VCF
9. Retain SNP
10. Detection of SNP quality using VQSR
11. Add sample genotype quality tags
12. Keep pass SNP
13. Retain complete genotypes, excluding fully or partially missing GT
14. Add dbSNP rs IDs to high-quality variants

## Vireo Bulk Analysis

1. Generate donors reference
2. CellSNP
3. Annotation
4. Vireobulk
5. Separate different donors proportions
6. Estimated_Donors_Proportions
