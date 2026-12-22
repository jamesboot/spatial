# This script is for renaming fastq files if they are missing L001 from file name
# Needs to be run before GeoMx NGS Pipeline or will result in error

#!/bin/bash

# Job settings (cores, memory, time, array size): see README.md

# For R1s
for FILE in *_R1_001.fastq.gz; do
	mv ${FILE} $(echo ${FILE} | sed 's/_R1/_L001_R1/g')
done

# For R2s
for FILE in *_R2_001.fastq.gz; do
	mv ${FILE} $(echo ${FILE} | sed 's/_R2/_L001_R2/g')
done

