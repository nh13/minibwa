#!/bin/sh
# Walking single-occurrence SMEMs along the text must give the intervals of the BWT search.
. "$(dirname -- "$0")/run.sh"
run_check text
