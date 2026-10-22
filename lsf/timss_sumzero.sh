#!/bin/bash
# Self-test, then the complete TIMSS pipeline (grades 4 and 8) with the
# sum-to-zero latent-mean constraint; results go to output/timss/G4_sumzero
# and G8_sumzero (the earlier reference-country results are kept). From the
# package root:   bash lsf/timss_sumzero.sh
# If the self-test fails, the dependent jobs stay pending; remove them with
#   bkill -J "timss_*"
mkdir -p logs
export LEGACY_R_DIR=${LEGACY_R_DIR:-legacy_v8/R}
bsub < lsf/test_core.lsf
for G in 4 8; do
  bsub -w "done(test_core)" < lsf/timss_full_G$G.lsf
  bsub -w "done(test_core)" < lsf/timss_cold_G$G.lsf
  bsub -w "done(timss_full_G$G)" < lsf/timss_rep_G$G.lsf
  bsub -w "done(timss_full_G$G)" < lsf/timss_path_G$G.lsf
done
bjobs -w | grep -E "test_core|timss"
