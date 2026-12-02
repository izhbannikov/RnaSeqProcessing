#!/usr/bin/bash

# Check pending 'PD' jobs on common node
pending_cm_jobs=( $(squeue -u iz12 -h -t PD -p common -o %i) )
cnt_cm_jobs=${#pending_cm_jobs[@]}
echo "Number of pending COMMON jobs is:" $cnt_cm_jobs


#for i in $(squeue -u iz12 -h -t R -o %i)
#do
#    echo $i
#done

## repeat every n=30 secs
n=30

while true
do
    if [ $cnt_cm_jobs -lt 4 ]; then
        # Check pending 'PD' jobs on CAGPM node
        pending_cgpm_jobs=( $(squeue -u iz12 -h -t PD -p cagpm -o %i) )
        cnt_cgpm_jobs=${#pending_cgpm_jobs[@]}
        echo "Number of pending jobs on CAGPM:" $cnt_cgpm_jobs
        if [ $cnt_cgpm_jobs -gt 0 ]; then
            num=$cnt_cm_jobs
            echo "Number of available slots on COMMON:" $num
            while (($num<5 && $cnt_cgpm_jobs>0))
            do
                aaa=${pending_cgpm_jobs[0]}
                job=${aaa:0:8}
                echo $job
                # Update the job: map it to the cagpm node
                #scontrol update job $job Partition=common Account=common
                ((num++))
                pending_cgpm_jobs=( $(squeue -u iz12 -h -t PD -p cagpm -o %i) )
                cnt_cgpm_jobs=${#pending_cgpm_jobs[@]}
            done
        else 
            echo "No available pending jobs on COMMON. Exiting..."
            break
        fi
    fi
    sleep $n
done    
