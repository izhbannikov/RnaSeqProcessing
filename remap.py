import subprocess
import time


"""
Transfers pending processes from COMMON to CAGPM partition.
Should be executed in background or in a separate screen.

Example output:
....
Number CAGPM jobs currently running or pending: 9
Number of pending jobs on COMMON: 701
Available slots on CAGPM: 1
Job 50297330 was transferred to cagpm partition.
Current date and time: Mon Mar 11 13:53:22 2019
....



Version: 1.2

News: 
2024-04-04: Bug fixes. Still not Adopted for Python3
2019-03-11: Minor bug fixes 
2018-11-30: First version has been created.

"""


def get_cagpm_jobs():
    # Total jobs currently running or pending on CAGPM
    #squeue -u iz12 -p cagpm -h
    jobs = subprocess.check_output(['squeue', '-u', 'iz12', '-p', 'cagpm', '-h']).split('\n')[:-1]
    return(jobs)

def get_common_jobs():
    # Returns IDs of total number of jobs currently pending on COMMON
    # squeue -u iz12 -p common -h -t PD
    jobs = subprocess.check_output(['squeue', '-u', 'iz12', '-p', 'common', '-h', '-t', 'PD']).split('\n')[:-1]
    ids = []
    #print jobs
    for i in range(len(jobs)):
        job = jobs[i].split(' ')
        job = ' '.join(job).split()
        ids.append(job[0].strip())
    return(ids)

def transfer_jobs(jobs, to="cagpm", acc="cagpm"):
    # Transfer pending jobs from COMMON to CAGPM partition
    # shell command: scontrol update job $job_id Partition=cagpm Account=cagpm
    # jobs - list of job ids 
    # to - destination
    # acc - account
    for i in range(len(jobs)) :
        print jobs[i]
        subprocess.call(['scontrol', 'update', 'job', jobs[i], 'Partition='+to, 'Account='+acc])
        print "Job", jobs[i], "was transferred to " + to + " partition."


def run(N):
    jobs_cagpm = get_cagpm_jobs()
    print("Number CAGPM jobs currently running or pending:", len(jobs_cagpm))
    jobs_common = get_common_jobs()
    print("Number of pending jobs on COMMON:", len(jobs_common))
    avail = N - len(jobs_cagpm) # Available slots
    print("Available slots on CAGPM:", avail)
    #print jobs_common
    
    if avail > 0:
        if len(jobs_common) > 0:
            jobs_to_map = []
            if len(jobs_common) > avail :
                jobs_to_map = jobs_common[-avail:]
            else :
                jobs_to_map = jobs_common
            
            #print jobs_to_map
            transfer_jobs(jobs_to_map)
        else :
            print "No pending jobs on COMMON, nothing to transfer."
    else :
        print "No available slots found."
        
    return(len(jobs_common))

def main():
    # Number of allowed processes on CAGPM
    N = 20
    
    print("Start : %s" % time.ctime())
    while(run(N) > 0):
        print("Current date and time:", time.ctime())
        time.sleep( 300 ) # Sleep for 5 minutes
        
    print("End : %s" % time.ctime())

if __name__ == '__main__':
    main()


