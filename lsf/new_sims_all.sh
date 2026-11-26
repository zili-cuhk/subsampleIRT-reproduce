#!/bin/bash
# Submits the Study A extension and the path-reuse study. Run from the package
# root after lsf/test_new_sims.lsf has passed.
mkdir -p logs
bsub < lsf/studyA_ext.lsf
bsub < lsf/path_reuse.lsf
