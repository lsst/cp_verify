#!/bin/bash
#SBATCH --job-name=cpv-calib-plots
#SBATCH --account=rubin:developers
#SBATCH --partition=milano
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=01:00:00
#SBATCH --output=cpv-calib-plots-%j.log
#
# Plot the calibrations in a collection and write the HTML report.
# Submit from a shell with the stack and cp_verify set up:
#
#   sbatch slurm/cpv_calib_plots.sh LSSTCam/calib/DM-12345 ~/public_html/DM-12345
#
# The output directory can then be viewed at
# https://s3df.slac.stanford.edu/people/$USER/DM-12345/index.html

collection=$1
output=$2
repo=${3:-/repo/main}

python "$CP_VERIFY_DIR/bin.src/cpv_calib_plots.py" "$repo" "$collection" "$output" -j "$SLURM_CPUS_PER_TASK"
