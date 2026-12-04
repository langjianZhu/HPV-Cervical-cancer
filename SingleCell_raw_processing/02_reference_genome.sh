##########################################################################
# Build a custom Cell Ranger reference genome combining Human and HPV
##########################################################################


#!/bin/bash
# Define variables for the genome name, FASTA file, and GTF file
GENOME_NAME="HPV_Human_index"   ## Define new genome name
FASTA_FILE="/home/.../00_Reference_Genome/04_HPV_Human/Human_HPV_genomic.fa"  # Please construct the integrated FASTA file yourself and provide the path
GTF_FILE="/home/.../00_Reference_Genome/04_HPV_Human/Human_HPV_genomic.gtf"  # Please construct the integrated GTF file yourself and provide the path

# Run the cellranger mkref command with the specified parameters
/home/.../Cellranger/cellranger-9.0.1/bin/cellranger mkref \
    --genome=${GENOME_NAME} \
    --fasta=${FASTA_FILE} \
    --genes=${GTF_FILE} \
    --nthreads=32