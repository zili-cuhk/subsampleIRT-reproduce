#!/bin/bash
# Submit the complete TIMSS pipeline for grades 4 and 8 from the package root:
#   bash lsf/timss_all.sh
# Earlier full-data outputs (fitted with the previous evaluation code) are
# moved aside so that all reported timings come from the same code.
mkdir -p logs
stamp=$(date +%m%d%H%M)
for G in 4 8; do
  if [ -d output/timss/G$G ]; then mv output/timss/G$G output/timss/G${G}_previous_$stamp; fi
  bsub < lsf/timss_full_G$G.lsf
  bsub < lsf/timss_cold_G$G.lsf
  bsub -w "done(timss_full_G$G)" < lsf/timss_rep_G$G.lsf
  bsub -w "done(timss_full_G$G)" < lsf/timss_path_G$G.lsf
done
bjobs -w | grep timss
