#!/usr/bin/python

"""
A wrapper for featureCounts program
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

# /datacommons/henao/RNASeqResources/bin/featureCounts -a /datacommons/henao/RNASeqResources/References/Annotation/Ensembl/Homo_sapiens.GRCh38.96.gtf.gz -o counts.txt Bowtie2.sam.sorted 

def featureCounts(sam, out, args, logger):
    #Function to run express analysis
    logger.info("featureCounts: running analysis on output files...")
    
    cmd = [configure.featureCounts_bin]
    
    if args.isStrandSpecific != None:
        cmd.append( "-s " + str(args.isStrandSpecific)) # Strand
    if args.GTFfeatureType != None:
        cmd.append( "-t " + str(args.GTFfeatureType)) # 
    if args.GTFattrType != None:
        cmd.append( "-g " + str(args.GTFattrType)) # 
    
    cmd.append( "-a " + args.gtf ) # Annotaion GTF file
    cmd.append( "-o " + out + "/featureCounts.txt")
    cmd.append( sam ) # Alignments
    
    command = ' '.join(map(str,cmd))
    # Execute the command:
    logger.info("featureCounts command:")
    logger.info(command)
    
    os.system(command)
    
    logger.info("featureCounts results are written into featureCounts.txt")
    
