## 需要安装的包
- fastqc=0.13.0
- trim_galore=2.7.0
- STAR=2.7.11b
- subread=2.1.1
- DESeq2=1.50.2 / edgeR=4.10.7
- AnnotationDbi=1.72.0

## 1. fastQC 质量报告
用户配置:
```bash
project="CRA005193"
mkdir -p 01_fastQC
mkdir -p "01_fastQC/${project}/"
inputData_dir="rawdata/${project}/"
suffix_r1="_R1.fq.gz"
suffix_r2="_R2.fq.gz"
```
复制运行:
```bash
for dir in ${inputData_dir}*/; do
    sample_name=$(basename "$dir")
    fastqc --outdir "01_fastQC/${project}/" \
        "${inputData_dir}${sample_name}/${sample_name}${suffix_r1}" \
        "${inputData_dir}${sample_name}/${sample_name}${suffix_r2}"
done
```

## 2. 若需要去接头：数据 cleaning
用户配置:
```bash
project="CRA005193"
mkdir -p 02_trimReads
mkdir -p "02_trimReads/${project}"
inputData_dir="rawdata/${project}/"
outputData_dir="02_trimReads/${project}"
suffix_r1="_R1.fq.gz"
suffix_r2="_R2.fq.gz"
```
复制运行:
```bash
export inputData_dir suffix_r1 suffix_r2 outputData_dir
nohup bash -c '
for dir in ${inputData_dir}*/; do
    sample_name=$(basename "$dir")
    mkdir -p "${outputData_dir}/${sample_name}"
    trim_galore --paired --illumina \
        "${inputData_dir}${sample_name}/${sample_name}${suffix_r1}" \
        "${inputData_dir}${sample_name}/${sample_name}${suffix_r2}" \
        --quality 25 --stringency 4 -j 8 --fastqc -o "${outputData_dir}/${sample_name}" \
        > "${outputData_dir}/${sample_name}/${sample_name}.log" 2>&1
    echo "Done!"
done
' > "${outputData_dir}/run_all.log" 2>&1 &
```

## 3. 比对
如需建索引：
```bash
mkdir -p ref_genome/gencode_m39/star_index
STAR --runThreadN 12 \
    --runMode genomeGenerate \
    --genomeDir ref_genome/gencode_m39/star_index \
    --genomeFastaFiles ref_genome/gencode_m39/GRCm39.primary_assembly.genome.fa \
    --sjdbGTFfile ref_genome/gencode_m39/gencode.vM39.annotation.gtf \
    --sjdbOverhang 149
```
用户配置:
```bash
mkdir -p 03_alignment
GENOME_GTF="ref_genome/gencode_m39/gencode.vM39.annotation.gtf"
STAR_INDEX="ref_genome/gencode_m39/star_index/"
N_CPUS=12
project="CRA005193"
mkdir -p "03_alignment/${project}"
inputData_dir="02_trimReads/${project}/"
outputData_dir="03_alignment/${project}"
suffix_r1="_R1_val_1.fq.gz"
suffix_r2="_R2_val_2.fq.gz"
```
复制运行:
```bash
export GENOME_GTF STAR_INDEX N_CPUS inputData_dir outputData_dir suffix_r1 suffix_r2
nohup bash -c '
for dir in ${inputData_dir}*/; do
    sample_name=$(basename "$dir")
    mkdir -p "${outputData_dir}/${sample_name}"
    STAR \
        --genomeDir $STAR_INDEX \
        --sjdbGTFfile $GENOME_GTF \
        --runThreadN $N_CPUS \
        --outFileNamePrefix "${outputData_dir}/${sample_name}/${sample_name}" \
        --readFilesCommand zcat \
        --readFilesIn \
        "${inputData_dir}${sample_name}/${sample_name}${suffix_r1}" \
        "${inputData_dir}${sample_name}/${sample_name}${suffix_r2}" \
        --outSAMtype BAM SortedByCoordinate \
        --outReadsUnmapped Fastx \
        > "${outputData_dir}/${sample_name}/${sample_name}.log" 2>&1
    echo "Done!"
done
' > "${outputData_dir}/run_all.log" 2>&1 &
```

## 4. 定量
用户配置：
```bash
mkdir -p 04_featureCounts
N_CPUS=12
project="CRA005193"
mkdir -p "04_featureCounts/${project}"
inputData_dir="03_alignment/${project}/"
outputData_dir="04_featureCounts/${project}"
GENOME_GTF="ref_genome/gencode_m39/gencode.vM39.annotation.gtf"
suffix="Aligned.sortedByCoord.out.bam"
```
复制运行：
```bash
export N_CPUS inputData_dir outputData_dir GENOME_GTF suffix
nohup bash -c '
for dir in ${inputData_dir}*/; do
    sample_name=$(basename "$dir")
    mkdir -p "${outputData_dir}/${sample_name}"
    outname="${outputData_dir}/${sample_name}/${sample_name}.count.txt"
    bam="${inputData_dir}${sample_name}/${sample_name}${suffix}"
    featureCounts \
        -T $N_CPUS \
        -t exon \
        -g gene_id \
        -a $GENOME_GTF \
        -p --countReadPairs \
        -o $outname \
        $bam \
        > "${outputData_dir}/${sample_name}/${sample_name}.log" 2>&1
    cut -f 1,7 $outname |grep -v "^#" >"${outputData_dir}/${sample_name}/${sample_name}_featureCounts.txt"
    echo "Done!"
done
' > "${outputData_dir}/run_all.log" 2>&1 &

cd $outputData_dir
paste */*_featureCounts.txt > Counts.txt
cd ../
cd ../
```

## 5. 差异分析
用户配置：
```R
project <- "CRA005193"
inputData_dir <- paste0("04_featureCounts/", project, '/')
outputData_dir <- paste0("05_diffExpression/", project)
species_db <- 'org.Mm.eg.db' #需安装

min_mean_counts <- 10
groups <- factor(c('ko','ko','ko','wt','wt','wt','wt')) #需与列名顺序一致
compare_pairs <- list(c('ko', 'wt')) # 前比后
```
复制运行：
```R
library(AnnotationDbi)
library(species_db, character.only=T)
dir.create(outputData_dir, recursive = TRUE)

counts_data <- read.table(file = paste0(inputData_dir, 'Counts.txt'), header = T, sep = '\t', stringsAsFactors = F)
Geneid <- counts_data$Geneid
counts_data <- counts_data[, -grep('Geneid', colnames(counts_data))]
colnames(counts_data) <- list.dirs(path = inputData_dir, full.names = FALSE, recursive = FALSE)
rownames(counts_data) <- Geneid
counts_data <- counts_data[rowSums(counts_data)>0, ]
genes <- sub("\\.[0-9]+$", "", rownames(counts_data))
rownames(counts_data) <- genes
GeneSymbol <- mapIds(get(species_db), keys = genes, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
GeneSymbol <- GeneSymbol[!is.na(GeneSymbol)]
counts_data <- counts_data[names(GeneSymbol), ]
counts_data1 <- rowsum(counts_data, group = as.vector(GeneSymbol))
write.csv(counts_data1, paste0(outputData_dir, '/counts_data.csv'), quote=F)
print(paste0('表达矩阵形状：', nrow(counts_data1), '行，', ncol(counts_data1), '列'))
```
DESeq2 差异分析，复制运行：
```R
library(DESeq2)
get_deg <- function(compare_pair) {
  group1 <- compare_pair[1]
  group2 <- compare_pair[2]
  group_samples <- metadata$id[metadata$group %in% c(group1, group2)]
  sub_metadata <- metadata[metadata$id %in% group_samples, ]
  sub_metadata$group <- factor(sub_metadata$group, levels=compare_pair)
  sub_metadata <- sub_metadata[order(sub_metadata$group), ]
  sub_counts_data <- counts_data1[, sub_metadata$id]
  
  dds <- DESeqDataSetFromMatrix(countData = sub_counts_data, colData = sub_metadata, design = ~ group)
  dds <- DESeq(dds)
  res <- results(dds, contrast = c("group", group1, group2))
  res <- res[order(res$pvalue),]
  res <- as.data.frame(res)
  res$compare_pair <- rep(paste0(group1, '_vs_', group2), nrow(res))
  return(res)
}

counts_data1 <- read.csv(paste0(outputData_dir, '/counts_data.csv'), row.names=1)
counts_data1 <- counts_data1[rowMeans(counts_data1)>min_mean_counts,]
print(paste0('过滤后表达矩阵形状：', nrow(counts_data1), '行，', ncol(counts_data1), '列'))
metadata <- data.frame(id = colnames(counts_data1), group = groups)

all_deg_results <- data.frame()
for (compare_pair in compare_pairs) {
  res <- get_deg(compare_pair)
  all_deg_results <- rbind(all_deg_results, res)
}
write.csv(all_deg_results, paste0(outputData_dir, '/deseq2_all_deg_results.csv'))
```
edgeR 差异分析，复制运行：
```R
library(edgeR)
get_deg <- function(compare_pair) {
  group1 <- compare_pair[1]
  group2 <- compare_pair[2]
  group_samples <- metadata$id[metadata$group %in% c(group1, group2)]
  sub_metadata <- metadata[metadata$id %in% group_samples, ]
  sub_metadata$group <- factor(sub_metadata$group, levels=rev(compare_pair)) #对照组在前，处理组在后
  sub_metadata <- sub_metadata[order(sub_metadata$group), ]
  sub_counts_data <- counts_data1[, sub_metadata$id]
  condition <- sub_metadata$group

  dgelist <- DGEList(counts = sub_counts_data, group = condition)
  dgelist_norm <- calcNormFactors(dgelist, method = 'TMM')
  design <- model.matrix(~condition)
  dge <- estimateDisp(dgelist_norm, design, robust = TRUE)
  fit <- glmQLFit(dge, design, robust = TRUE)
  lrt <- topTags(glmQLFTest(fit), n = nrow(dgelist$counts))
  res <- as.data.frame(lrt)
  res$compare_pair <- rep(paste0(group1, '_vs_', group2), nrow(res))
  return(res)
}

counts_data1 <- read.csv(paste0(outputData_dir, '/counts_data.csv'), row.names=1)
counts_data1 <- counts_data1[rowMeans(counts_data1)>min_mean_counts,]
print(paste0('过滤后表达矩阵形状：', nrow(counts_data1), '行，', ncol(counts_data1), '列'))
metadata <- data.frame(id = colnames(counts_data1), group = groups)

all_deg_results <- data.frame()
for (compare_pair in compare_pairs) {
  res <- get_deg(compare_pair)
  all_deg_results <- rbind(all_deg_results, res)
}
write.csv(all_deg_results, paste0(outputData_dir, '/edger_all_deg_results.csv'))
```