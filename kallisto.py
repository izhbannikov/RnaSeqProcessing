#!/usr/bin/python

"""
A wrapper for Kallisto program 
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


def Kallisto(read1, read2, read, args, logger):
    #Function to run Kallisto
    index = args.kindex
    if args.kref != 'Na':
        logger.info('Starting kallisto Indexing step...')
        call([configure.kallisto_bin,"index","-i",args.out+"/kallisto_indexfile.idx","-k",str(args.kkmer),args.kref])
        index = out+"/kallisto_indexfile.idx"
        
    cmd = [configure.kallisto_bin, "quant","-t", str(args.thread), "-b", str(args.kboost), "-i", index, "-o", args.out+"/Kallisto_Output"]
    
    logger.info("Starting Kallisto Quantification...")
    if read == None:
	    cmd.append(read1)
	    cmd.append(read2)
	    if args.kfr_stranded :
	        cmd.append("--kfr-stranded")
	    if args.krf_stranded :
	        cmd.append('--krf-stranded')
	    
	    cmd.append('-b')
	    cmd.append(str(args.kboost))
	    # Call the Kallisto
	    call(cmd)
	    
    else:
        cmd.append("--single")
        cmd.append(read)
        cmd.append("-l")
        cmd.append(str(args.length))
        cmd.append("-s")
        cmd.append(str(args.sd))
        if args.kbias :
            cmd.append("--bias")
        if args.kpseudobam :
            cmd.append("--pseudobam")
        cmd.append('-b')
        cmd.append(str(args.kboost))
        
        # Call the Kallisto
        call(cmd) 
		

