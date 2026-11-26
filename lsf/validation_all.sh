#!/bin/bash
# Submits all validation jobs (Online Resource 1, Section 6). From the
# package root:   bash lsf/validation_all.sh
mkdir -p logs
for j in val_twostage val_quad val_curv val_stress val_mirt; do bsub < lsf/$j.lsf; done
bjobs -w | grep val_
