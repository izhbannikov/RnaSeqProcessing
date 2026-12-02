"""This is a script that will run annotation."""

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
import gzip
#import gffutils # Temprarily commented


def annotation(args) :
    dbfn = args.dbfn
    if args.create_dbfn == True :
        try:
            dbfn = args.dbfn
            db = gffutils.create_db(args.gtf, dbfn=dbfn, force=True, disable_infer_genes=True, disable_infer_transcripts = True) 
        except:
            pass
        
    db = gffutils.FeatureDB(dbfn, keep_order=True)
    
    with open(args.annofn, 'w') as fout:
        fout.write("gene\ttranscript\n")
        for line in db.features_of_type('transcript'):
            line = str(line)
            line = line.split(";") #make your parsing changes here
            gene = line[2].strip().split(' ')[1]
            transcript = line[7].strip().split(' ')[1]
            to_write = gene + '\t' + transcript
            fout.write(str(to_write) + '\n')
            
        