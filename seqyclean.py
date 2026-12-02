#!/usr/bin/python

"""
A wrapper for fastp program 
"""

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
import ntpath

# Custom modules
import configure
import utils


def Trimming_seqyclean(read1, read2, read, args, logger):
    """Function to trim the reads using seqyclean
       Input: 
           - read1 - path to paired-end read 1
           - read2 - path to paired-end read 2
           - read - path to single-end read
       Return:
           A triple:
               - trimmed_read1
               - trimmed_read2
               - trimmed_read
    """
    
    trimmed_read1 = None
    trimmed_read2 = None
    trimmed_read = None
    
    cmd = [configure.seqyclean_bin]
    
    output_prefix = args.out+"/cleaned"
    
    if args.read == None:
        # Paired-end mode
        logger.info('Trimming PE reads with fastp')
        
        trimmed_read1 = args.out + "/cleaned_PE1.fastq.gz"
        trimmed_read2 = args.out + "/cleaned_PE2.fastq.gz"
        
        cmd.append("-1")
        cmd.append(read1)
        cmd.append("-2")
        cmd.append(read2)
        cmd.append("-o")
        cmd.append(output_prefix)
        
    else :
        # Single-end mode
        logger.info('Cleaning SE reads with SeqyClean')
        
        trimmed_read = args.out + "/cleaned_SE.fastq.gz"
        
        cmd.append("-U")
        cmd.append(read)
        cmd.append("-o")
        cmd.append(output_prefix)
        
        
    
    
    cmd.append("-qual")
    cmd.append("-polyat")
    cmd.append('-ow')
    cmd.append('-gz')
    
    # Minimum length to accept
    cmd.append("-minlen")
    cmd.append(str(args.trimlen))
    
    
        
    # Adding adapter sequences if supplied
    if args.fastp_adapter_sequence != None :
        cmd.append('-adp')
        cmd.append(args.fastp_adapter_sequence)
    
    
    # Execute the command
    #print cmd
    call(cmd) 
    
    return([trimmed_read1, trimmed_read2, trimmed_read])
