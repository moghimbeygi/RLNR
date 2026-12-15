# ============================================================================
# rerun_new_analyses.R -- regenerates the median-pilot and local-check results.
# Requires only base R. Run from the folder containing robust_shape_regression.R:
#   Rscript rerun_new_analyses.R        (about 25 minutes on one core)
# Outputs: study_results.csv (Section 4.4, Tables medpilot and mech),
#          rlnr_local_checks_results.csv (Section 4.3 / Appendix C),
#          local_tables.tex (LaTeX bodies of the Appendix C tables),
#          sessionInfo_new_analyses.txt
# ============================================================================
source("study.R")                 # sources robust_shape_regression.R and ext.R; seeds 1 and 2026
source("rlnr_local_checks.R")     # seed 20260921
source("make_tables.R")
writeLines(capture.output(sessionInfo()), "sessionInfo_new_analyses.txt")
