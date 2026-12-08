# There are several basic bioinformatics scripts for reference

# 1. CUT&RUN Analysis script:
   1) Environment setup and name maps
   2) Rename FASTQ files and first QC
   3) Trimming and second QC
   4) Alignment and deduplication
   5) SEACR peak calling (IgG file or 0.01 numeric threshold)
   6) Remove blacklist regions
   7) Consensus peaks for downstream analysis
   8) Visualization in IGV

# 2. Differential Analysis script:
   1) Preprocessing:
      1> Environment setup;
      2> Merge technical replicates;
      3> Rename FASTQ files and first QC;
      4> Trimming and second QC;
      5> Alignment and gene quantification;
      6> Organising gene quantification;
      7> Annotation.
   2) Differential analysis:
      1> Environment setup;
      2> Load raw counts matrix and quality check;
      3> Filter counts and quality check;
      4> Create DESeq2 datasets and quality check;
      5> Density plots of raw counts, filtered counts, and rlog-transformed counts;
      6> Contrast based comparison;
      7> Calculate TPM;
      8> Concatenate DE and TPM tables.
   3) Visualization:
      1> Correlation plot;
      2> Bubble plot;
      3> Heatmap plot;
      4> Volcano plot.   
    
