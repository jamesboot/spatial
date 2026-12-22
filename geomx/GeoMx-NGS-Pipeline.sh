# This script is for running GeoMx NGS Pipeline to pre-process data and generate DCC files

#!/bin/bash

# Job settings (cores, memory, time, array size): see README.md

CONFIG=/path/to/project/Analysis/GeoMx_NGS_Pipeline_Outs/PROJECT_20230606T1621_GNP_config.ini
OUT=/path/to/project/Analysis/GeoMx_NGS_Pipeline_Outs
IN=/path/to/project/Data/230615_VH01330_50_AAC3FCGHV/Analysis/3/Data/Intensities/BaseCalls

/data/WHRI-GenomeCentre/software/GeoMxNGSPipeline/geomxngspipeline --in=$IN \
--out=$OUT \
--ini=$CONFIG
