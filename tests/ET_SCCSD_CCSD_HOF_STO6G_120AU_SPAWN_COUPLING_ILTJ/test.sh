#!/bin/bash
set -eu

if [[ $1 == clean ]]; then
  rm -f BackendDecisionSummary.dat
  exit 0
fi

"$1" &> err.out
awk -f ../et_decisions.awk et_scc_cc_backend_decision.dat > BackendDecisionSummary.dat
