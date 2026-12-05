#!/bin/bash
# Submits the December 2026 computations. Run from the package root after
# lsf/test_round3.lsf has passed.
mkdir -p logs
bsub < lsf/variance_timing.lsf
bsub < lsf/timss_variance_timing.lsf
bsub < lsf/joint_scales.lsf
bsub < lsf/studyB_reference_extra.lsf
