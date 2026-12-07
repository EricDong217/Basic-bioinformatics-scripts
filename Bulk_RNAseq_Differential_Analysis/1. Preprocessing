############################################## 1. bash script #############################################
#!/usr/bin/env bash
set -euo pipefail

#### Environment setup ####

eval "$(pixi shell-hook --manifest-path /mnt/share1/scratch/haodong/software/pixi_env/base)"

Software=/mnt/share1/scratch/haodong/software
Genome=/mnt/share1/scratch/haodong/genome
Adapters=/mnt/share1/scratch/haodong/genome/adapters
dir=/mnt/share1/scratch/haodong/Project/Merge_EN00012678_1/EN00012678_1

#### Merge technically replicates ####

### 81
cat "${dir}"/Data/H9SETD1BiN81A_1.fastq.gz "${dir}"/Data/H9SETD1BiN81B_1.fastq.gz > "${dir}"/Data/H9SETD1BiN81_1.fastq.gz
cat "${dir}"/Data/H9SETD1BiN81A_2.fastq.gz "${dir}"/Data/H9SETD1BiN81B_2.fastq.gz > "${dir}"/Data/H9SETD1BiN81_2.fastq.gz
### 88
cat "${dir}"/Data/H9SETD1BiN88A_1.fastq.gz "${dir}"/Data/H9SETD1BiN88B_1.fastq.gz > "${dir}"/Data/H9SETD1BiN88_1.fastq.gz
cat "${dir}"/Data/H9SETD1BiN88A_2.fastq.gz "${dir}"/Data/H9SETD1BiN88B_2.fastq.gz > "${dir}"/Data/H9SETD1BiN88_2.fastq.gz
### WT1
cat "${dir}"/Data/H9WTiN1A_1.fastq.gz "${dir}"/Data/H9WTiN1B_1.fastq.gz > "${dir}"/Data/H9WTiN1_1.fastq.gz
cat "${dir}"/Data/H9WTiN1A_2.fastq.gz "${dir}"/Data/H9WTiN1B_2.fastq.gz > "${dir}"/Data/H9WTiN1_2.fastq.gz
### WT2
cat "${dir}"/Data/H9WTiN2A_1.fastq.gz "${dir}"/Data/H9WTiN2B_1.fastq.gz > "${dir}"/Data/H9WTiN2_1.fastq.gz
cat "${dir}"/Data/H9WTiN2A_2.fastq.gz "${dir}"/Data/H9WTiN2B_2.fastq.gz > "${dir}"/Data/H9WTiN2_2.fastq.gz
### Do not merge G3A and G3B cause the PCA plot shows large variance between them

rm -- "${dir}"/Data/H9SETD1BiN81A_1.fastq.gz
rm -- "${dir}"/Data/H9SETD1BiN81A_2.fastq.gz
rm -- "${dir}"/Data/H9SETD1BiN81B_1.fastq.gz
rm -- "${dir}"/Data/H9SETD1BiN81B_2.fastq.gz

rm -- "${dir}"/Data/H9SETD1BiN88A_1.fastq.gz
rm -- "${dir}"/Data/H9SETD1BiN88A_2.fastq.gz
rm -- "${dir}"/Data/H9SETD1BiN88B_1.fastq.gz
rm -- "${dir}"/Data/H9SETD1BiN88B_2.fastq.gz

rm -- "${dir}"/Data/H9WTiN1A_1.fastq.gz
rm -- "${dir}"/Data/H9WTiN1A_2.fastq.gz
rm -- "${dir}"/Data/H9WTiN1B_1.fastq.gz
rm -- "${dir}"/Data/H9WTiN1B_2.fastq.gz

rm -- "${dir}"/Data/H9WTiN2A_1.fastq.gz
rm -- "${dir}"/Data/H9WTiN2A_2.fastq.gz
rm -- "${dir}"/Data/H9WTiN2B_1.fastq.gz
rm -- "${dir}"/Data/H9WTiN2B_2.fastq.gz

#### Rename FASTQ files and first QC ####

### Rename FASTQ files to required format

for sample in "${dir}"/Data/*_1.fastq.gz; do
    base=$(basename "$sample" "_1.fastq.gz")
    echo "${base}"
    mv "${dir}/Data/${base}_1.fastq.gz" "${dir}/Data/${base}_R1.fastq.gz"
    mv "${dir}/Data/${base}_2.fastq.gz" "${dir}/Data/${base}_R2.fastq.gz"
done 

### First QC

mkdir -p ${dir}/No_downsample_RNA/QC/QC_1

fastqc -t 8 ${dir}/Data/*.gz --outdir ${dir}/No_downsample_RNA/QC/QC_1/
multiqc ${dir}/No_downsample_RNA/QC/QC_1/. --outdir ${dir}/No_downsample_RNA/QC/QC_1/

echo "First_QC is finished"

################################done##############################

#### Trimming and second QC ####

### Trimming

mkdir -p ${dir}/No_downsample_RNA/Trim

for sample in "${dir}"/Data/*_R1.fastq.gz; do 
    base=$(basename "$sample" "_R1.fastq.gz")
    echo "${base}"
    trimmomatic -Xmx16g PE -threads 8 -phred33 \
    "${dir}/Data/${base}_R1.fastq.gz" "${dir}/Data/${base}_R2.fastq.gz" \
    "${dir}/No_downsample_RNA/Trim/${base}_R1.trim.fastq.gz" "${dir}/No_downsample_RNA/Trim/${base}_R1.unpaired.trim.fastq.gz" \
    "${dir}/No_downsample_RNA/Trim/${base}_R2.trim.fastq.gz" "${dir}/No_downsample_RNA/Trim/${base}_R2.unpaired.trim.fastq.gz" \
    ILLUMINACLIP:"${Adapters}"/TruSeq3-PE-2.fa:2:30:10:8:true MINLEN:20
done

rm ${dir}/No_downsample_RNA/Trim/*.unpaired.trim.fastq.gz

echo "Trimming is finished"

### Second QC 

mkdir -p ${dir}/No_downsample_RNA/QC/QC_2

fastqc -t 8 ${dir}/No_downsample_RNA/Trim/*.gz --outdir ${dir}/No_downsample_RNA/QC/QC_2/
multiqc ${dir}/No_downsample_RNA/QC/QC_2/. --outdir ${dir}/No_downsample_RNA/QC/QC_2/

echo "Second_QC is finished"

################################done##############################

#### Alignment and gene quantification ####
# hisat2：During RNA processing, introns are removed and adjacent exons are joined together, 
# so an RNA-seq read may span an exon–exon junction. 
# Although this read is continuous in the mature RNA, its alignment to the genome must span the intervening intron. 
# HISAT2 supports spliced alignment, allowing different parts of the same read to align to separate exons while skipping the intron.

### Alignment

mkdir -p $dir/No_downsample_RNA/Align_hg38

for sample in "${dir}"/No_downsample_RNA/Trim/*_R1.trim.fastq.gz;do
    base=$(basename "$sample" "_R1.trim.fastq.gz")
    echo ${base}
    hisat2 -p 8 \
    -x ${Genome}/Genome_Index/GRCH_38/GRCH-38_RefGenome/HISAT2/hg38/genome \
    -1 ${dir}/No_downsample_RNA/Trim/${base}_R1.trim.fastq.gz  -2 ${dir}/No_downsample_RNA/Trim/${base}_R2.trim.fastq.gz \
    --summary-file ${dir}/No_downsample_RNA/Align_hg38/${base}.hisat2.summary \
    | samtools view -u - \
    | samtools sort -@ 8 - \
    | samtools view -@ 8 -h -b -q 30 > ${dir}/No_downsample_RNA/Align_hg38/${base}.bam
done

### Gene quantification for raw count

mkdir -p ${dir}/No_downsample_RNA/Quantification 

# -t exon: Counts reads overlapping exon features in the GTF annotation.
featureCounts -T 8 -t exon -p --countReadPairs -s 2 -g gene_id \
-a "${Genome}/Genome_Index/GRCH_38/GRCH-38_Annotation/hg38.ensGene.gtf" \
-o "${dir}/No_downsample_RNA/Quantification/featureCounts.countTable.txt" \
"${dir}"/No_downsample_RNA/Align_hg38/*.bam

echo "Alignment and gene quantification is finished"

################################done##############################

# Why do we not remove duplicates?
# For conventional bulk RNA-seq without UMIs, reads from distinct RNA molecules
# can share the same mapping coordinates, especially for highly expressed genes.
# Coordinate-based deduplication cannot reliably distinguish these reads from
# PCR duplicates and may underestimate gene expression.

#####################################################2.R script #####################################################
#### organising the output from featurecount results ####
DIR <- "/mnt/share1/scratch/haodong/Project/Merge_EN00012678_1/EN00012678_1/No_downsample_RNA/Quantification"

#### Read featureCounts ####
counts <- read.delim(
  file.path(DIR, "featureCounts.countTable.txt"),
  comment.char = "#",
  quote = "",
  check.names = FALSE
)

#### Remove Start, End, and Strand; retain Geneid, Chr, Length and counts ####
counts <- counts[, -c(3:5)]

#### Simplify sample column names ####
colnames(counts)[-(1:3)] <- sub(
  "\\.bam$", "",
  basename(colnames(counts)[-(1:3)])
)

#### Save simplified count table ####
write.table(
  counts,
  file.path(DIR, "Merged_samples_EN00012678_1_samples.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

#####count table of Annotation

library(biomaRt)

#### Input and output ####
cache_file <- "/mnt/share1/scratch/haodong/Project/Merge_EN00012678_1/EN00012678_1/No_downsample_RNA/Annotation/cache.genes.table"
counts <- read.delim(
    "/mnt/share1/scratch/haodong/Project/Merge_EN00012678_1/EN00012678_1/No_downsample_RNA/Quantification/Merged_samples_EN00012678_1_samples.txt",
    comment.char = "#", quote = "", check.names = FALSE
)
ensembl_ids <- counts$Geneid

#### Retrieve annotation from Ensembl on every run ####
message("Retrieving genes table from Ensembl...")
mart <- biomaRt::useMart("ensembl", host = "https://jun2026.archive.ensembl.org")
mart@host <- "https://jun2026.archive.ensembl.org/biomart/martservice?redirect=no"
mart <- biomaRt::useDataset("hsapiens_gene_ensembl", mart = mart)
genes.table <- biomaRt::getBM(
    filters = "ensembl_gene_id",
    attributes = c("ensembl_gene_id", "external_gene_name"),
    values = ensembl_ids, mart = mart
)
save(genes.table, file = cache_file)

#### Annotate counts and save ####
genes <- genes.table
colnames(genes) <- c("Geneid", "GeneSymbol")

annotated <- merge(counts, genes, by = "Geneid", all.x = TRUE, sort = FALSE)
annotated <- annotated[, c("Geneid", "GeneSymbol", names(counts)[-1])]

write.table(
    annotated,
    "/mnt/share1/scratch/haodong/Project/Merge_EN00012678_1/EN00012678_1/No_downsample_RNA/Annotation/featureCounts.countTable.annotated.tsv",
    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)

message("Gene annotation is finished.")

