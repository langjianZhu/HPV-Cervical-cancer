##############################################################################################################
# Run Cell Ranger count to align paired-end FASTQ data from GSE208653 (public) and in-house samples against the combined HPV + human reference, generating count matrices and BAM files.
# Each line of sample_fastq_list.txt is a sample folder name under 02_fastq_rawdata containing its R1/R2 FASTQ files.
##############################################################################################################


#!/bin/bash
while read sample; do
/home/.../Cellranger/cellranger-9.0.1/bin/cellranger count \
--id=${gsm} \
--transcriptome=/home/.../00_Reference_Genome/05_HPV_Human_cellranger_index/HPV_Human_index \
--fastqs=/home/.../02_fastq_rawdata/${sample} \
--localcores=32 \
--localmem=64 \
--create-bam=true
done < /home/.../02_fastq_rawdata/sample_fastq_list.txt