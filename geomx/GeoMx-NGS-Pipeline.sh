# This script is for running GeoMx NGS Pipeline to pre-process data and generate DCC files

#!/bin/bash

# Job settings (cores, memory, time, array size): see README.md

CONFIG=/data/WHRI-GenomeCentre/shares/Projects/NGS_Projects/NanostringGeoMX/Projects/Martin-Gutierrez-Lucia/GC-LM-10326/Analysis/GeoMx_NGS_Pipeline_Outs/GC-LM-10326_20230606T1621_GNP_config.ini
OUT=/data/WHRI-GenomeCentre/shares/Projects/NGS_Projects/NanostringGeoMX/Projects/Martin-Gutierrez-Lucia/GC-LM-10326/Analysis/GeoMx_NGS_Pipeline_Outs
IN=/data/WHRI-GenomeCentre/shares/Projects/NGS_Projects/NanostringGeoMX/Projects/Martin-Gutierrez-Lucia/GC-LM-10326/Data/230615_VH01330_50_AAC3FCGHV/Analysis/3/Data/Intensities/BaseCalls

/data/WHRI-GenomeCentre/software/GeoMxNGSPipeline/geomxngspipeline --in=$IN \
--out=$OUT \
--ini=$CONFIG
