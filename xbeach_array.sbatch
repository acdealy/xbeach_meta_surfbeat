#!/bin/bash
# SLURM job array for the 5000-case surfbeat rerun: each array task runs ONE case
# (line N+1 of the list file):
#   python post_process.py --case_list case_list.txt --write_pending pending.txt
#   sbatch --array=0-$(( $(wc -l < pending.txt) - 1 ))%5 xbeach_array.sbatch pending.txt
# Command-line --time / --mem override the defaults below.
#
#SBATCH --job-name=xb_sb5000
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=logs/xb_%A_%a.out
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=acd99@duke.edu

export PYTHON=/hpc/home/acd99/.conda/envs/bluemath2/bin/python
export XBEACH_BIN=/hpc/home/acd99/xbeach_new/src/xbeach/xbeach       # new build with the theta_s fix
export KEEP_NC=0                                                      # delete xboutput.nc once q_tot.json is saved
export BACKUP_DIR=/hpc/dctrl/acd99/xbeach_metamodel_surfbeat_backup   # this study's own backup folder

LIST="${1:?usage: sbatch --array=0-N%K xbeach_array.sbatch <case_list_file>}"
cd "$SLURM_SUBMIT_DIR" || exit 1

CASE_DIR="$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$LIST")"
if [[ -z "$CASE_DIR" ]]; then
    echo "No line $((SLURM_ARRAY_TASK_ID + 1)) in $LIST"
    exit 1
fi

module load OpenMPI/4.1.6

# 1 task x 40 CPUs with --oversubscribe: the layout that runs XBeach at full speed
export NP="${SLURM_CPUS_PER_TASK:-40}"
export MPI_EXTRA="--oversubscribe"

echo "array task $SLURM_ARRAY_TASK_ID on $(hostname): $CASE_DIR"
bash ./run_case.sh "$CASE_DIR"
