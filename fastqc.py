#!/usr/bin/python

"""
A wrapper for FastQC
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


def Quality_Assessment(read,kmer,logger,out,type, args):
    #Function to run Fastqc
    logger.info('Running FastQC...')
    call([configure.fastqc_bin,'--kmers',str(kmer),'--extract',read,'--outdir',out+"/"+type+"FastqcMetrics/", '--threads', str(args.thread)])
    
    read = utils.remove_suffix_from(read, '.gz')
    #output = out+"/"+read.split('/')[-1].split('.')[0]+"_"+type+"process_Summary.txt"
    output = out + "/" + os.path.splitext(os.path.basename(read))[0] + "_" + type + "process_Summary.txt" 
    print( output )
    print( read )
    fout = open(output,'w')  
    
    #Parsing FastQC Results
    fout.write("\nBasic Statistics:\n")
    fout.write("--------------------------------\n\n")
    #with open(out+"/"+type+"FastqcMetrics/"+read.split('/')[-1].split('.')[0]+"_fastqc/fastqc_data.txt",'r') as f:
    with open(out + "/" + type + "FastqcMetrics/" + os.path.splitext(os.path.basename(read))[0] + "_fastqc/fastqc_data.txt",'r') as f:
        for line in f:
            lines = line.strip().split("\t")
            if "Sequence length" in line:
                fout.write(lines[0] +"\t" + lines[1]+"\n")
            elif "%GC" in line:
                fout.write(lines[0] +"\t" + lines[1]+"\n")
            elif "Sequences flagged as poor quality" in line:
                fout.write(lines[0] +"\t" + lines[1]+"\n")
            elif "Total Sequences" in line:
                fout.write(lines[0] +"\t" + lines[1]+"\n")
            elif ">>END_MODULE" in line:
                break
    
    fout.write("\nOther Statistics Summary:\n")
    fout.write("--------------------------------\n")
    #with open(out+"/"+type+"FastqcMetrics/"+read.split('/')[-1].split('.')[0]+"_fastqc/summary.txt",'r') as f:	 
    with open(out + "/" + type + "FastqcMetrics/" + os.path.splitext(os.path.basename(read))[0] + "_fastqc/summary.txt",'r') as f:		
        fout.write("Metrics \t\t Result")
        for line in f:
            line = line.split('\t')
            fout.write(line[1]+"\t"+line[0]+"\n")
            if "Per base sequence content" in line:
                if line[0] == "FAIL":
                    fout.write("\t\t\tThis could've failed due to fragmentation bias in the first 13bp. Checking...\n")
                    #with open(out+"/"+type+"FastqcMetrics/"+read.split('/')[-1].split('.')[0]+"_fastqc/fastqc_data.txt",'r') as f:
                    with open(out + "/" + type + "FastqcMetrics/" + os.path.splitext(os.path.basename(read))[0] + "_fastqc/fastqc_data.txt",'r') as f:
                        for i, line in enumerate(f, 1):
                            if "Per base sequence content" in line:
                                start = i
                            elif "Per sequence GC content" in line:
                                end = i
                                
                    #with open(out+"/"+type+"FastqcMetrics/"+read.split('/')[-1].split('.')[0]+"_fastqc/fastqc_data.txt",'r') as f:
                    with open(out + "/" + type + "FastqcMetrics/" + os.path.splitext(os.path.basename(read))[0] + "_fastqc/fastqc_data.txt",'r') as f:
                        lines = f.readlines()
                    i = start+1
                    bp = 1
                    check = 1
                    while i < end-2:
                        if bp > 13:
                            values = lines[i].strip().split('\t')
                            if abs(float(values[1]) - float(values[4])) > 20 or abs(float(values[3])-float(values[4])) > 20:
                                fout.write("\t\tThe error isn't just due to fragment bias. Please check the reads to remove possible adapter contamination\n")
                                check = 0
                                break
                        i+=1
                        bp+=1
                    if check == 1:
                        fout.write("\t\t Only fragment bias in the first 13bp found.\n")
    fout.close()

