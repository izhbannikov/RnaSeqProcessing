#!/usr/bin/python

# Trimming with Trimmomatic

import sys,os
import argparse
import logging
import re
import string
import warnings
import string
import collections
import math
import sets
import glob
from time import strftime
import subprocess
from subprocess import call
#import numpy as np
from io import StringIO

import configure as conf

def callTrimmomatic(read1, read2, read, args, logger):
    """Function to trim the reads using Trimmomatic
       Input: 
       - read1 - paired-end read1 (full path)
       - read2 - paired-end read2 (full path)
       - read - single-end read (full path)
       - args object
       - logger object
       Output:
       - Processed libraries filename(s) (full path(s)), a list of five: trimmed reads 1,2, trimmed SE read and trimmed unpaired reads 1,2.
    """
    
    #java -jar /opt/apps/rhel7/Trimmomatic-0.36/trimmomatic-0.36.jar SE -phred33 4582-S5_S25_L003_R1_001.fastq.gz trimmed_4582-S5_S25_L003_R1_001.fastq.gz ILLUMINACLIP:TruSeqMiRNA-SE.fa:3:20:7:1:true LEADING:5 TRAILING:5 SLIDINGWINDOW:4:10 MINLEN:19
    
    trimmed_read1 = None
    trimmed_read1 = None
    trimmed_read = None
    trimmed_read1_unpaired = None
    trimmed_read2_unpaired = None
    
    cmd = ["java", "-jar", conf.trimmomatic_bin]
    
    if read == None:
        # Paired-end mode
        logger.info('Trimming PE reads with Trimmomatic')
        
        trimmed_read1 = args.out+"/triM" + read1.split('/')[-1]
        trimmed_read1_unpaired = args.out+"/triM_unpaired_" + read1.split('/')[-1]
        trimmed_read2 = args.out+"/triM" + read2.split('/')[-1]
        trimmed_read2_unpaired = args.out+"/triM_unpaired_" + read2.split('/')[-1]
        
        cmd.append("PE")
        cmd.append(read1)
        cmd.append(read2)
        cmd.append(trimmed_read1)
        cmd.append(trimmed_read1_unpaired)
        cmd.append(trimmed_read2)
        cmd.append(trimmed_read2_unpaired)
        
        setattr(args, 'trimmed_read1', trimmed_read1)
        setattr(args, 'trimmed_read2', trimmed_read2)
        setattr(args, 'trimmed_read1_unpaired', trimmed_read1_unpaired)
        setattr(args, 'trimmed_read2_unpaired', trimmed_read2_unpaired)
    else :
        # Single-end mode
        logger.info('Trimming SE reads with Trimmomatic')
        cmd.append("SE")
        cmd.append(read)
        trimmed_read = args.out + "/triM" + read.split('/')[-1]
        cmd.append(trimmed_read)

        setattr(args, 'trimmed_read', read_fname_out)
        
    # Adding adapter sequences if supplied
    if args.trimmomatic_illuminaclip != None :
        cmd.append(args.trimmomatic_illuminaclip)
        
    # Adding other options to Trimmomatic run command
    cmd.append("LEADING:" + str(args.trimmomatic_leading))
    
    cmd.append('TRAILING:' + str(args.trimmomatic_trailing))
    
    cmd.append('SLIDINGWINDOW:' + args.trimmomatic_slidingwindow)
    
    cmd.append('MINLEN:' + str(args.trimmomatic_minlen))
    
    if args.trimmomatic_phred33 == True:        
        cmd.append('-phred33')
    
    cmd.append("-threads")
    cmd.append( str(args.thread) )
    
    # Execute the command
    #print cmd
    call(cmd) 
    
    return([trimmed_read1, trimmed_read2, trimmed_read, trimmed_read1_unpaired, trimmed_read2_unpaired])
