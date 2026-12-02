#!/usr/bin/bash

# Check pending 'PD' jobs on cagpm node
pending_cagpm_jobs=( $(squeue -u iz12 -h -t PD -p cagpm -o %i) )
cnt_cagpm_jobs=${#pending_cagpm_jobs[@]}
echo "Number of pending CAGPM jobs is:" $cnt_cagpm_jobs


#for i in $(squeue -u iz12 -h -t R -o %i)
#do
#    echo $i
#done

## repeat every n=30 secs
n=30

while true
do
    if [ $cnt_cagpm_jobs -lt 4 ]; then
        # Check pending 'PD' jobs on common node
        pending_common_jobs=( $(squeue -u iz12 -h -t PD -p common -o %i) )
        cnt_common_jobs=${#pending_common_jobs[@]}
        echo "Number of pending jobs on COMMON:" $cnt_common_jobs
        if [ $cnt_common_jobs -gt 0 ]; then
            num=$cnt_cagpm_jobs
            echo "Number of available slots on CAGPM:" $num
            while (($num<5 && $cnt_common_jobs>0))
            do
                aaa=${pending_common_jobs[0]}
                job=${aaa:0:8}
                echo $job
                # Update the job: map it to the cagpm node
                scontrol update job $job Partition=cagpm Account=cagpm
                ((num++))
                pending_common_jobs=( $(squeue -u iz12 -h -t PD -p common -o %i) )
                cnt_common_jobs=${#pending_common_jobs[@]}
            done
        else 
            echo "No available pending jobs on COMMON. Exiting..."
            break
        fi
    fi
    sleep $n
done    
