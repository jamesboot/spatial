#!/bin/bash 

## Running Spaceranger mkfastq to demultiplex raw sequence data (.bcl) into fastq files for downstream analysis. 

# Job settings (cores, memory, time, array size): see README.md

### load the module ## 
module load spaceranger

### load bcl2fastq2 ##
module load bcl2fastq2

## run Spaceranger mkfastq ##
## --id is the name of the folder that will be created by Spaceranger mkfastq ##
## --run is the full path to the sequencing run folder ##
## --csv is the full path to the .csv file containing sample and index information
spaceranger mkfastq --id=PROJECT_fastq_full \
                   --run=/path/to/project/Data/211102_NS500784_0827_AHHVM5BGXK \
                   --csv=/path/to/project/Analysis/PROJECT-mkfastq-simple.csv
