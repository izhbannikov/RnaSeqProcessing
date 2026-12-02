#!/usr/bin/python

"""
A wrapper for bwa program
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


def Bwa(read1,read2,read,index,ref,algo,extra,logger,out,thread,ribo):
    global post
    #Function to run bwa
    if ref != 'Na':
        logger.info("Starting bwa indexing step...")
        call(["bwa","index",ref])
        index = ref

    logger.info("Starting BWA Quantification...")
    if read == None:
        cmd = "bwa "+algo+" "+"-t "+str(thread)+" "+index+" "+read1+" "+read2+" > "+out+"/Bwa_output.sam"
    else:
        cmd = "bwa "+algo+" "+"-t "+str(thread)+" "+index+" "+read+" > "+out+"/Bwa_output.sam"
    os.system(cmd)

    logger.info("Sorting sam file...")
    cmd = "samtools sort -n --threads "+str(thread)+" "+out+"/Bwa_output.sam > "+out+"/Bwa.hits.sam.sorted"
    os.system(cmd)

    call(["rm",out+"/Bwa_output.sam"])

    cmd = "echo 'Post Mapping Metrics' > "+out+"/PostMappingMetrics.txt"
    os.system(cmd)

    if ribo != 'Na':
        RibosomalStat(out+"/Bwa.hits.sam.sorted",ribo,out,logger)
        cmd = "cat "+out+"/RibosomalStat.txt > "+out+"/PostMappingMetrics.txt"
        os.system(cmd)

    #PostMapping(out+"/Bwa.hits.sam.sorted",logger,out)
    if post=="True":
        print( "" )
        PostQuality(out+"/Bwa.hits.sam.sorted",out,logger)
	
    express.eXpress(index, out+"/Bwa.hits.sam.sorted",extra,logger,out)


def BwaAlignSamtools(read1,read2,read,index,ref,algo,extra,logger,out,thread,ribo):
    global post
    #Function to run bwa
    if ref != 'Na':
        logger.info("Starting bwa indexing step...")
        call(["bwa","index",ref])
        index = ref
    
    logger.info("Starting BWA alignment...")
    if read == None:
        cmd = "bwa "+algo+" "+"-t "+str(thread)+" "+index+" "+read1+" "+read2+" > "+out+"/sample.sam"
    else:
        cmd = "bwa "+algo+" "+"-t "+str(thread)+" "+index+" "+read+" > "+out+"/sample.sam"
    #print cmd
    os.system(cmd)
    
    logger.info("Converting sam to bam...")
    cmd = "samtools view -S -b " + out + "/sample.sam > " + out+"/sample.bam"
    os.system(cmd)
    
    call(["rm",out+"/sample.sam"])
    
    logger.info("Sorting sam file...")
    #cmd = "samtools sort -n --threads "+str(thread)+" "+out+"/Bwa_output.sam > "+out+"/Bwa.hits.sam.sorted"
    cmd = "samtools sort --threads "+str(thread)+" "+out+"/sample.bam > "+out+"/sample.sorted.bam"
    os.system(cmd)
    
    call(["rm",out+"/sample.bam"])
    
    logger.info("Indexing sorted bam file...")
    cmd = "samtools index " + out + "/sample.sorted.bam"
    os.system(cmd)
    
    cmd = "echo 'Post Mapping Metrics' > "+out+"/PostMappingMetrics.txt"
    os.system(cmd)
    
    #if ribo != 'Na':
    #    RibosomalStat(out+"/Bwa.hits.sam.sorted",ribo,out,logger)
    #    cmd = "cat "+out+"/RibosomalStat.txt > "+out+"/PostMappingMetrics.txt"
    #    os.system(cmd)
    
    #PostMapping(out+"/Bwa.hits.sam.sorted",logger,out)
    #if post=="True":
    #    print ""
    #    PostQuality(out+"/Bwa.hits.sam.sorted",out,logger)
    #    express.eXpress(index, out+"/Bwa.hits.sam.sorted",extra,logger,out)
        
    return([out+"/sample.sorted.bam", out+"/sample.sorted.bam.bai"])
