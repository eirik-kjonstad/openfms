#!/bin/bash

set -euo pipefail

if [[ "$1" = "clean" ]]; then
  rm -f BackendDecisionSummary.dat FMS.out err.out libndi-eT.out
  exit 0
fi

FMSEXE=$1
if [[ ! -f $FMSEXE ]]; then
  echo "ERROR when running test in $PWD"
  echo "FMS executable '$FMSEXE' does not exist!"
  exit 1
fi

ET_LOG_FILE=${NDI_ET_LOG_FILE:-libndi-eT.out}
NDI_ET_LOG_FILE=$ET_LOG_FILE "$FMSEXE" &> err.out

awk '
function yn(v) { return v ~ /T/ ? "T" : "F" }
function emit_summary() {
  print "cc_path_count", cc + 0
  print "scc_path_count", scc + 0
  print "scc_restart_true_count", scc_rt + 0
  print "scc_restart_false_count", scc_rf + 0
  print "scc_prev_false_restart_false_count", scc_prev_f_rf + 0
  print "scc_prev_false_restart_true_count", scc_prev_f_rt + 0
  print "scc_prev_true_restart_false_count", scc_prev_t_rf + 0
  print "scc_prev_true_restart_true_count", scc_prev_t_rt + 0
  print "cc_prev_false_count", cc_prev_f + 0
  print "cc_prev_true_count", cc_prev_t + 0
  print "cc_to_scc_transitions", cc_to_scc + 0
  print "scc_to_cc_transitions", scc_to_cc + 0
}
/SCC enabled in trajectory:/ { prev_scc = yn($NF) }
/run: about to run CC path/ {
  cc++
  if (prev_scc == "T") cc_prev_t++; else cc_prev_f++
  if (last_path == "SCC") scc_to_cc++
  last_path = "CC"
}
/run: about to run SCC path/ {
  pending_scc_prev = prev_scc
  if (last_path == "CC") cc_to_scc++
  last_path = "SCC"
}
/Restart SCCSD calculation:/ {
  scc++
  restart = yn($NF)
  if (restart == "T") scc_rt++; else scc_rf++
  if (pending_scc_prev == "T" && restart == "T") scc_prev_t_rt++
  if (pending_scc_prev == "T" && restart == "F") scc_prev_t_rf++
  if (pending_scc_prev != "T" && restart == "T") scc_prev_f_rt++
  if (pending_scc_prev != "T" && restart == "F") scc_prev_f_rf++
}
END { emit_summary() }
' "$ET_LOG_FILE" > BackendDecisionSummary.dat
