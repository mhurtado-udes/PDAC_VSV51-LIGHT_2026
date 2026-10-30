#!/bin/bash
cd /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11
mkdir fastqc_1
mkdir fastqc_2
module load java
/project/def-mathieuq/software/FastQC-v0.12.1/fastqc /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11_R1.fastq.gz -o /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/fastqc_1 
/project/def-mathieuq/software/FastQC-v0.12.1/fastqc /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11_R2.fastq.gz -o /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/fastqc_2 
/project/def-mathieuq/software/bbmap-39.65/bbduk.sh in=/project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11_R1.fastq.gz in2=/project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11_R2.fastq.gz out=/project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/sample_11_val_1.fastq.gz out2=/project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/sample_11_val_2.fastq.gz ref=/project/def-mathieuq/mathieuq/tools/bbmap/resources/adapters.fa ktrim=r k=23 mink=11 hdist=1 minlength=35 tpe tbo qtrim=r trimq=10 threads=6
mkdir fastqc_1_trimmed
mkdir fastqc_2_trimmed
/project/def-mathieuq/software/FastQC-v0.12.1/fastqc /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/sample_11_val_1.fastq.gz -o /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/fastqc_1_trimmed
/project/def-mathieuq/software/FastQC-v0.12.1/fastqc /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/sample_11_val_2.fastq.gz -o /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/fastqc_2_trimmed
/project/def-mathieuq/software/STAR-2.7.11b-2026_01_28a/STAR --genomeDir /project/def-mathieuq/genome_references/mouse/indexes/GRCm39.primary_assembly.genome_STAR-2.7.11b --readFilesIn /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/sample_11_val_1.fastq.gz /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/sample_11_val_2.fastq.gz --runThreadN 6 --outSAMtype BAM Unsorted --outFileNamePrefix /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/sample_11. --limitBAMsortRAM 60000000 --outSAMattributes All --alignSJoverhangMin 8 --readFilesCommand zcat --outSAMunmapped Within
mkdir tmp
/project/def-mathieuq/software/samtools-1.23-2026_01_26a/bin/samtools sort /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/sample_11.Aligned.out.bam -o /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/sample_11.bam -T ./tmp -@ 6
rm /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/sample_11.Aligned.out.bam
/project/def-mathieuq/software/samtools-1.23-2026_01_26a/bin/samtools index /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/sample_11.bam -@ 6
rm -r /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/tmp
module load apptainer
/project/def-mathieuq/software/SIF_images/salmon-1.10.3.sif salmon quant -i /project/def-mathieuq/genome_references/mouse/indexes/gencode.vM38.primary_assembly.annotation_transcripts_salmon_1.10.3 -l A -1 /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/sample_11_val_1.fastq.gz -2 /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/sample_11_val_2.fastq.gz  -o /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/sample_11_salmon -p 6 --validateMappings
source /project/def-mathieuq/software/python-venvs/majiq_venv/bin/activate
export LD_LIBRARY_PATH=/project/def-mathieuq/software/htslib-1.23-2026_01_26a/lib:$PATH
majiq build /project/def-mathieuq/genome_references/mouse/gencode.vM38.primary_assembly.annotation.gff3 /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/sample_11_experiments.tsv /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads/sample_11/sample_11_majiq/ -j 6
cd /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC/reads
echo "successfully completed job"
