#!/usr/bin/bash

# loop over all lines in the slurm.txt, print the command (so we have some visual progress indicator), then submit the
# job to SLURM
#

logs_dir=logs_mRNA

if [ ! -d ${logs_dir} ]; then
    mkdir ${logs_dir}
else
    rm -r ${logs_dir}
    mkdir ${logs_dir}
fi

l=0
maxjobs=10000
while IFS="" read -r p || [ -n "$p" ]
do
    echo "Job: " $l $p
    sbatch -p common --mem=15GB --wrap="${p}" -o ${logs_dir}/slurm.%N.%j.out -e ${logs_dir}/slurm.%N.%j.out
    sleep 1 # pause to be kind to the scheduler
    ((l++))
    if (( $l==${maxjobs} ))
    then
        break
    fi
done <$1
