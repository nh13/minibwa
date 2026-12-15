#!/bin/sh
# The queue that feeds the batch SMEM loop must not lose, repeat or change a job.
. "$(dirname -- "$0")/run.sh"
run_check queue
