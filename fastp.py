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


def Trimming_fastp(read1, read2, read, args, logger):
    """Function to trim the reads using fastp https://github.com/OpenGene/fastp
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
    
    cmd = [configure.fastp_bin]
    
    if args.read == None:
        # Paired-end mode
        logger.info('Trimming PE reads with fastp')
        trimmed_read1 = args.out+"/triM"+read1.split('/')[-1]
        trimmed_read2 = args.out+"/triM"+read2.split('/')[-1]
        cmd.append("--in1")
        cmd.append(read1)
        cmd.append("--out1")
        cmd.append(trimmed_read1)
        cmd.append("--in2")
        cmd.append(read2)
        cmd.append("--out2")
        cmd.append(trimmed_read2)
        setattr(args, 'trimmed_read1', trimmed_read1)
        setattr(args, 'trimmed_read2', trimmed_read2)
    else :
        # Single-end mode
        logger.info('Trimming SE reads with fastp')
        trimmed_read = args.out+"/triM"+read.split('/')[-1]
        cmd.append("--in1")
        cmd.append(read)
        cmd.append("--out1")
        cmd.append(trimmed_read)
        setattr(args, 'trimmed_read', trimmed_read)
        
    # Adding adapter sequences if supplied
    if args.fastp_adapter_sequence != None :
        cmd.append('--adapter_sequence')
        cmd.append(args.fastp_adapter_sequence)
        
    if args.fastp_adapter_sequence_r2 != None :
        cmd.append('--adapter_sequence_r2')
        cmd.append(args.fastp_adapter_sequence_r2)
            
    if args.fastp_compression != None :
        cmd.append('--compression')
        cmd.append(args.fastp_compression)
    
    # Setting the polyG and polyX trimming options
    # polyG
    if args.fastp_trim_poly_g == True :
        cmd.append('--trim_poly_g')
    
    if args.fastp_poly_g_min_len != None :
        cmd.append("--poly_g_min_len")
        cmd.append(args.fasp_poly_g_min_len)
    
    if args.fastp_disable_trim_poly_g == True :
        cmd.append('--disable_trim_poly_g')
    
    #polyX
    if args.fastp_trim_poly_x == True :
        cmd.append('--trim_poly_x')
    
    if args.fastp_poly_x_min_len != None :
        cmd.append("--poly_x_min_len")
        cmd.append(args.fastp_poly_x_min_len)
    
    # Setting the filenames for the report
    cmd.append("--json")
    #fname = utils.fname_wo_ext(args.out)
    fname = list(filter(lambda a: a != '', args.out.split("/")))[-1]
    cmd.append(args.out+"/" + fname + "_fastp.json")
    cmd.append("--html")
    cmd.append(args.out+"/" + fname  +  "_fastp.html")
    
    # Setting the fastp report title
    #cmd.append('-R')
    #cmd.append("fastp report")
    
    # Execute the command
    #print cmd
    # Temporary commented
    call(cmd) 
    
    return([trimmed_read1, trimmed_read2, trimmed_read])
