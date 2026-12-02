#!/usr/bin/python

"""
A wrapper for SortMeRNA program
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
import configure
import utils

def callSortMeRNA(read1, read2, read, args, logger):
    read1_fname_out = None
    read2_fname_out = None
    read_fname_out = None
    
    cmd = ['time', configure.sortmerna_bin]
    # Reference 
    cmd.append( '--ref' )
    cmd.append( args.sortmerna_ref )
    
    if (read == None) and (read1 != None and read2 != None):
        # TODO: add support for paired-end reads
        read1_fname_out += + ".fastq"
        read2_fname_out += + ".fastq"
    elif read != None and (read1 == None and read2 == None):
        """ Doing single-end reads """
        # Reads
        cmd.append( '--reads' )
        cmd.append( read )
        # Output to sam formatted file flag
        if args.sortmerna_sam == True:
            cmd.append( '--sam' )
        # Num alignments
        cmd.append( '--num_alignments' )
        cmd.append( str(args.sortmerna_num_align) )
        # output to FASTA/FASTQ file 
        cmd.append( '--fastx' )
        # Aligned file prefix 
        cmd.append( '--aligned' )
        aligned_prefix = os.path.splitext(ntpath.basename(read))[0] + '_rRNA'
        aligned_fname_out = args.out + "/" + aligned_prefix
        cmd.append( aligned_fname_out )
        # Other (outputs non-aligned reads)
        cmd.append( '--other' )
        other_prefix = os.path.splitext(ntpath.basename(read))[0] + '_non_rRNA'
        other_fname_out = args.out + "/" + other_prefix
        cmd.append( other_fname_out )
        # Log file
        cmd.append( '--log' )
        # Verbose output
        cmd.append( '-v' )
        # Number of threads
        cmd.append( '-a' )
        cmd.append( str(args.thread) )
        read_fname_out = other_fname_out + ".fastq"
    else:
        print( "Either PE1 or/and PE2 is None and SE is also None. Exiting..." )
        sys.exit()
    
    # Execute the command:
    print( ' '.join(map(str,cmd)) )
    call(cmd)
    
    
    
    
    
    # Return unaligned filenames (full paths)
    return([read1_fname_out, read2_fname_out, read_fname_out, aligned_fname_out + ".fastq"])
    
def filterRRNA(input, cleanup, args, logger) :
    """ Filtering rRNA contaminants """
    # TODO: add paired-end reads support
    logger.info("Unzipping .gz file...")
    unzipped_read = args.out + "/" + ntpath.basename(os.path.splitext(input)[0])
    #unzipped_read = "/datacommons/henao/staff/iz12/Projects/2015_PROMISE_Hs_O/Data/abbott/Plasma/Phase2_mRNASeq_processed/DEEPAK_5225_181024B1/0160905733_S34_L005_R1_001/triM0160905733_S34_L005_R1_001.fastq"
    #print input
    #print unzipped_read
    utils.gunzip(input, unzipped_read)
    read = unzipped_read
    filter_output = callSortMeRNA(None, None, read, args, logger)
    #filter_output = [None, None, "/datacommons/henao/staff/iz12/Projects/2015_PROMISE_Hs_O/Data/abbott/Plasma/Phase2_mRNASeq_processed/DEEPAK_5225_181024B1/0160905733_S34_L005_R1_001/triM0160905733_S34_L005_R1_001_non_rRNA.fastq"]
    zipped_read = filter_output[2] + ".gz"
    #zipped_read = "/datacommons/henao/staff/iz12/Projects/2015_PROMISE_Hs_O/Data/abbott/Plasma/Phase2_mRNASeq_processed/DEEPAK_5225_181024B1/0160905733_S34_L005_R1_001/triM0160905733_S34_L005_R1_001_non_rRNA.fastq.gz"
    utils.compress_gzip(filter_output[2])
    utils.compress_gzip(filter_output[3]) # Zipping rRNA reads
    read = zipped_read
    
    return([read, unzipped_read, filter_output[2], filter_output[3]])
    
