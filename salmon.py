#!/usr/bin/python

"""
A wrapper for the Salmon program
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


def Salmon(read1, read2, read, args, logger):
    #Function to run Salmon
    index = args.salmon_index
    
    cmd = [configure.salmon_bin, "quant", "-i", index, "-l", args.salmon_libtype]
    
    logger.info("Starting quantification...")
    if read == None:
        cmd.append("-1")
        cmd.append(read1)
        cmd.append("-2")
        cmd.append(read2)
    else:
        cmd.append("-r")
        cmd.append(read)
        cmd.append('--fldMean')
        cmd.append(str(args.length))
        cmd.append('--fldSD')
        cmd.append(str(args.sd))
    
    if args.salmon_validate_mapping == True:
        cmd.append("--validateMappings")
        
    cmd.append('--numBootstraps')
    cmd.append(str(args.kboost))
    cmd.append("-p")
    cmd.append(str(args.thread))
    cmd.append("-o")
    cmd.append(args.out+"/salmon_quant/")
    
    #print ' '.join(cmd)
    
    call(cmd) 

