#!/bin/bash
cd /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3
mkdir fastqc_1
mkdir fastqc_2
module load java
/project/def-mathieuq/software/FastQC-v0.12.1/fastqc /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3_R1.fastq.gz -o /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/fastqc_1 
/project/def-mathieuq/software/FastQC-v0.12.1/fastqc /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3_R2.fastq.gz -o /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/fastqc_2 
/project/def-mathieuq/software/bbmap-39.65/bbduk.sh in=/project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3_R1.fastq.gz in2=/project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3_R2.fastq.gz out=/project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/sample_3_val_1.fastq.gz out2=/project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/sample_3_val_2.fastq.gz ref=/project/def-mathieuq/mathieuq/tools/bbmap/resources/adapters.fa ktrim=r k=23 mink=11 hdist=1 minlength=35 tpe tbo qtrim=r trimq=10 threads=6
mkdir fastqc_1_trimmed
mkdir fastqc_2_trimmed
/project/def-mathieuq/software/FastQC-v0.12.1/fastqc /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/sample_3_val_1.fastq.gz -o /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/fastqc_1_trimmed
/project/def-mathieuq/software/FastQC-v0.12.1/fastqc /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/sample_3_val_2.fastq.gz -o /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/fastqc_2_trimmed
/project/def-mathieuq/software/STAR-2.7.11b-2026_01_28a/STAR --genomeDir /project/def-mathieuq/genome_references/human/indexes/GRCh38.primary_assembly.genome_STAR-2.7.11b --readFilesIn /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/sample_3_val_1.fastq.gz /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/sample_3_val_2.fastq.gz --runThreadN 6 --outSAMtype BAM Unsorted --outFileNamePrefix /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/sample_3. --limitBAMsortRAM 60000000 --outSAMattributes All --alignSJoverhangMin 8 --readFilesCommand zcat --outSAMunmapped Within
mkdir tmp
/project/def-mathieuq/software/samtools-1.23-2026_01_26a/bin/samtools sort /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/sample_3.Aligned.out.bam -o /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/sample_3.bam -T ./tmp -@ 6
rm /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/sample_3.Aligned.out.bam
/project/def-mathieuq/software/samtools-1.23-2026_01_26a/bin/samtools index /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/sample_3.bam -@ 6
rm -r /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/tmp
module load apptainer
/project/def-mathieuq/software/SIF_images/salmon-1.10.3.sif salmon quant -i /project/def-mathieuq/genome_references/human/indexes/gencode.v49.primary_assembly.annotation_transcripts_salmon_1.10.3 -l A -1 /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/sample_3_val_1.fastq.gz -2 /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/sample_3_val_2.fastq.gz -o /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/sample_3_salmon_std -p 6 --validateMappings
/project/def-mathieuq/software/SIF_images/salmon-1.10.3.sif salmon quant -i /project/def-mathieuq/genome_references/human/indexes/REdiscoverTE_whole_transcriptome_hg38_salmon_1.10.3 -l A -1 /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/sample_3_val_1.fastq.gz -2 /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/sample_3_val_2.fastq.gz -o /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/sample_3_salmon_REs -p 6 --validateMappings --seqBias --gcBias
source /project/def-mathieuq/software/python-venvs/majiq_venv/bin/activate
export LD_LIBRARY_PATH=/project/def-mathieuq/software/htslib-1.23-2026_01_26a/lib:$PATH
majiq-v3 sj /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/sample_3.bam /project/def-mathieuq/genome_references/human/majiq_splicegraphs/gencode.v49.primary_assembly.annotation_majiq-3.0.17.dev1+g11dc0f55_sg.zarr /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads/sample_3/sample_3_majiq/sample_3.sj -j 6
cd /project/def-mathieuq/hurtadom/projects/collabs/project_PDAC_2/reads
echo "successfully completed job"
