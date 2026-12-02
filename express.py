#!/usr/bin/python

"""
A wrapper for eXpress program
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


def eXpress(file, sam, strand, extra, logger, out):
    #Function to run express analysis
    logger.info("Running analysis on output files...")

    #cmd = "express --rf-stranded "+file+" " +sam+" -o "+out+"/express "+extra
    #cmd = configure.express_bin + " --rf-stranded "+file+" " +sam+" -o "+out+"/express " + extra
    
    cmd = [configure.express_bin]
    
    if strand != None:
        cmd.append( "--" + strand) # Strand
    
    cmd.append( file ) # Reference file
    cmd.append( sam ) # Alignments
    cmd.append( "-o")
    cmd.append( out + "/express")
    # Extra terms
    cmd.append( extra )
    command = ' '.join(map(str,cmd))
    # Execute the command:
    print( "eXpress command:" )
    print( command )
    os.system(command)
    
    logger.info("Results are written into results.xprs")
    
