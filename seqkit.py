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

def callSeqkit(read, type, out, args, logger):
    logger.info('Running seqkit stats...')
    cmd = [configure.seqkit_bin, 'stats']
    cmd.append(read)
    # Output file
    cmd.append('-o')
    cmd.append(out+"/"+type+"_seqit.stats")
    # Setting number of threads to use
    cmd.append('--threads')
    cmd.append(str(args.thread))
    #call([configure.seqkit_bin, 'stats', read,'-o',out+"/"+type+"_seqit.stats", '--threads', str(args.thread)])
    # Temporary commented
    call(cmd)
