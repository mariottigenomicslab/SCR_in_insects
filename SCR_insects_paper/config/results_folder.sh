# Sourced by every runner (from SCR_insects_paper/). Sets RES = RESULTS = the results folder as an absolute path, and refuses
# folders where a run could mix with, or overwrite, the pipeline itself.
PYTHON=${PYTHON:-python3}
RES=$("$PYTHON" -I config/check_outputs.py --resolve "${SCR_RESULTS:-results}") || exit 1
RESULTS=$RES; export SCR_RESULTS="$RES" PYTHON
# finish_step <step>: check every expected output and write the marker that lets run_all.sh skip the step next time
finish_step() { "$PYTHON" -I config/check_outputs.py "$RES" "$1" --mark || { echo "FAILED: step $1 did not produce all its outputs (logs: $RES/logs/)" >&2; exit 1; }; }
