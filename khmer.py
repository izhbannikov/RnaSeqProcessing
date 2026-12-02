#!/usr/bin/python

# khmer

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




def khmer(read1,read2,kmer,logger):
	#function to normalize reads based on given kmer length
	logger.info("Normalizing the given reads...")
	call(["normalize-by-median.py","-k",kmer,read1,read2])
