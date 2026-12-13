#!/usr/bin/env bash
# Regenerate every paper figure (PDF + PNG) in this folder.
set -e
cd "$(dirname "$0")"
for s in fig1_spectrum fig2_coupling fig34_scaling fig6_relsize figD_convergence fig_angle_stability; do
  echo "== $s"; python "$s.py"
done
