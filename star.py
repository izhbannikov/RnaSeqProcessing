#!/usr/bin/python

"""
A wrapper for STAR program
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
import tophat
import express
import featureCounts

    
def star(read1, read2, read, args, logger):
    #Function to run STAR
    logger.info("Starting STAR...")
    
    cmd = []
    
    # STAR binary
    cmd.append(configure.star_bin)
    
    # Genome index
    cmd.append('--genomeDir')
    cmd.append(args.star_index)
    
    # Libraries
    if read == None:
        # Paired-end reads
        cmd.append('--readFilesIn')
        cmd.append(read1)
        cmd.append(read2)
    else:
        # Single-end reads
        cmd.append('--readFilesIn')
        cmd.append(read)
    
    # Compressed files    
    cmd.append('--readFilesCommand')
    cmd.append('zcat')
    
    # Output
    cmd.append('--outFileNamePrefix')
    cmd.append(args.out + "/")
    cmd.append('--outSAMtype')
    cmd.append('None')
    cmd.append('--outSAMmode')
    cmd.append('None')
    cmd.append('--quantMode')
    cmd.append('GeneCounts')
    

    # Other
    if args.star_limitOutSJcollapsed != None :
        cmd.append('--limitOutSJcollapsed')
        cmd.append( args.star_limitOutSJcollapsed )

    if args.star_outReadsUnmapped != None :
        cmd.append("--outReadsUnmapped")
        cmd.append( args.star_outReadsUnmapped )


    call(cmd)
    #/datacommons/henao/staff/iz12/Projects/2015_PROMISE_Hs_O/Code/Phase2_mRNASeq/star/STAR-2.7.1a/bin/Linux_x86_64/STAR --genomeDir /datacommons/henao/RNASeqResources/References/genome/STAR_index --readFilesIn triM0160905733_S34_L005_R1_001.fastq.gz --outFileNamePrefix alignment/star --readFilesCommand zcat --outSAMtype BAM Unsorted  --quantMode TranscriptomeSAM GeneCounts
       
    return(0)



