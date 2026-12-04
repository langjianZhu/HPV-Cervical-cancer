##########################################################################################################################
# Batch download SRA files from an SRR list, convert them to split FASTQ files, and compress them into .fastq.gz using gzip.
# SRR list extracted from public dataset GSE208653.
##########################################################################################################################

while read srr; do
    prefetch $srr
    fasterq-dump $srr --split-files
    gzip ${srr}*.fastq
done < /.../SRR_Acc_List-All.txt   # A text file containing the SRR accessions for samples in GSE208653.