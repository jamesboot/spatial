#!/bin/bash 

## Running spaceranger for count analysis

# Job settings (cores, memory, time, array size): see README.md

## load the module
module load spaceranger
    
## Commands to run count 
# --id is the name of the output folder created by spaceranger count
# --fastqs is the directory containing the fastq files produced by spaceranger mkfastq
# --transcriptome is the reference to align the data to
# --sample is the sample ID of the fastq files
# --image is the directory of the image file (TIFF)

spaceranger count --id=GC-AB-9124-GEX_full \
                 --fastqs=/data/WHRI-GenomeCentre/shares/Projects/NGS_Projects/10x_Chromium/Biddle_Adrian/GC-AB-9124/Analysis/GC-AB-9124_fastq_full/outs/fastq_path/HGJY5BGXH \
                 --transcriptome=/data/WHRI-GenomeCentre/Genome/cellranger_5.0_references/human/refdata-gex-GRCh38-2020-A/ \
                 --sample=GC-AB-9124-GEX
                 --image=/path/to/image/file.tif
                 --slide=<<SLIDEREF>>
                 --area=<<SLIDE AREA>>
