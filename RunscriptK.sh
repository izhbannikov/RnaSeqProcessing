#!/bin/bash
#SBATCH -J Ktest_vaish # A single job name for the array
#SBATCH --cpus-per-task=8
#SBATCH -N 1 # All cores on one machine
#SBATCH --mem 15GB
#SBATCH -o KtestVaish_%A_%a.out # Standard output
#SBATCH -e KtestVaish_%A_%a.out # Standard error (put in same file for this set of jobs)

command=$(head -${SLURM_ARRAY_TASK_ID} /datacommons/henao/Projects/VaishTransition/Vaish/slurmK.txt | tail -1)
$command
