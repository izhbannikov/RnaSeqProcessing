#!/usr/bin/python

"""
A wrapper for bowtie2 program to filter rRNA and other tasks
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


def bowtie2rRNAFilterPaired(read1, read2, args, logger):
    cmd = [configure.bowtie2_bin] 
    #cmd = ['time', configure.bowtie2_bin]
    # Reference 
    cmd.append( '-x' )
    cmd.append( args.bowtie2_rrna_index )
    
    #rname = os.path.splitext(os.path.splitext(ntpath.basename(read))[0])[0] # without extension
    # Reads
    cmd.append( '-1' )
    cmd.append( read1 )
    cmd.append( '-2' )
    cmd.append( read2 )
        
    # Output to sam formatted file flag
    #if args.bowtie2_sam == True:
    cmd.append( '-S' )
    #sam_file = args.out + "/aligned_rrna.sam"
    #cmd.append( sam_file )
    sam_file = "/dev/null"
    cmd.append( sam_file )
        
    # Aligned file prefix 
    #cmd.append( '--al-gz' )
    #aligned_fname_out = args.out + "/aligned_rrna.fastq.gz"
    #cmd.append( aligned_fname_out )
    #cmd.append( "/dev/null" )
        
    # Other (outputs non-aligned reads)
    cmd.append( '--un-conc-gz' )
    unpaired_prefix_out = args.out + "/non_rRNA.fastq.gz"
    cmd.append( unpaired_prefix_out )
    
    # Number of threads
    cmd.append( '--threads' )
    cmd.append( str(args.thread) )
    
    # Execute the command:
    logger.info(' '.join(map(str,cmd)))
    call(cmd)
    
    read1_fname_out = args.out + "/non_rRNA_1.fastq.gz"
    read2_fname_out = args.out + "/non_rRNA_2.fastq.gz"

    call(['mv', unpaired_prefix_out[:-2] + "1.gz", read1_fname_out])
    call(['mv', unpaired_prefix_out[:-2] + "2.gz", read2_fname_out])
    
    return([read1_fname_out, read2_fname_out])


def bowtie2rRNAFilter(read, args, logger):
    #cmd = ['time', configure.bowtie2_bin]
    cmd = [configure.bowtie2_bin]
    # Reference 
    cmd.append( '-x' )
    cmd.append( args.bowtie2_rrna_index )
    
    rname = os.path.splitext(os.path.splitext(ntpath.basename(read))[0])[0] # without extension
    # Reads
    cmd.append( '-U' )
    cmd.append( read )
        
    # Output to sam formatted file flag
    #if args.bowtie2_sam == True:
    cmd.append( '-S' )
    #sam_file = args.out + "/" + rname + ".sam"
    #cmd.append( sam_file )
    cmd.append( "/dev/null" )
        
    # Aligned file prefix 
    #cmd.append( '--al-gz' )
    #aligned_prefix = rname + '_rRNA'
    #aligned_fname_out = args.out + "/" + aligned_prefix + ".fastq.gz"
    #cmd.append( aligned_fname_out )
    #cmd.append( "/dev/null" )
        
    # Other (outputs non-aligned reads)
    cmd.append( '--un-gz' )
    other_prefix = rname + '_non_rRNA'
    read_fname_out = args.out + "/" + other_prefix + ".fastq.gz"
    cmd.append( read_fname_out )
        
    # Number of threads
    cmd.append( '--threads' )
    cmd.append( str(args.thread) )
    
    # Execute the command:
    logger.info(' '.join(map(str,cmd)))
    call(cmd)
    
    return([read_fname_out])


def callBowtie2FilterRRNA(read1, read2, read, args, logger):
    
    if (read == None) and (read1 != None and read2 != None):
        """ Doing paired-end reads """
        res = bowtie2rRNAFilterPaired(read1, read2, args, logger)
        read1_fname_out = res[0]
        read2_fname_out = res[1]
        
        if args.cleanup :
            call(['rm', read1])
            call(['rm', read2])
        
        # Return filenames (full paths)
        return([read1_fname_out, read2_fname_out])
        
    elif read != None and (read1 == None and read2 == None):
        res = bowtie2rRNAFilter(read, args, logger)
        read_fname_out = res[0]
        
        if args.cleanup :
            call(['rm', read])
        
        # Return filenames (full paths)
        return([read_fname_out])
        
    else:
        logger.info("Either PE1 or/and PE2 is None and SE is also None. Exiting...")
        sys.exit()
    
    
    
def filterRRNA(read1, read2, read, cleanup, args, logger) :
    """ Filtering rRNA contaminants """
    if read != None: # Single-end reads
        filter_output = callBowtie2FilterRRNA(None, None, read, args, logger)
    elif read1 != None and read2 != None: # Paired-end reads
        filter_output = callBowtie2FilterRRNA(read1, read2, None, args, logger)
    
    return(filter_output)
    
def BowtieAlign(extra, read1, read2, read, index, ref, logger, out, thread, ribo, phred, exon, strand, args):
    #Function to run bowtie2
    logger.info("Starting Bowtie2...")
    
    if read == None:
        call(["bowtie2",phred,"-p",str(thread),"-x",index,"-1",read1,"-2",read2,"-S", out+"/Bowtie2.sam","--very-sensitive-local","--met-file",out+"/Bowtie2.metrics"], shell=True)
    else:
        call(["bowtie2",phred,"-p",str(thread),"-x",index,"-U",read,"-S", out+"/Bowtie2.sam","--very-sensitive-local","--met-file",out+"/Bowtie2.metrics"], shell=True)
        
    logger.info("Sorting sam file...")
    cmd = "samtools sort -n --threads "+str(thread)+" "+out+"/Bowtie2.sam > "+out+"/Bowtie2.sam.sorted"
    os.system(cmd)
    
    call(["rm",out+"/Bowtie2.sam"])
    
    cmd = "echo 'Post Mapping Metrics' > "+out+"/PostMappingMetrics.txt"
    os.system(cmd)
    
    '''
    if post=="True":
    PostQuality(out+"/Bowtie2.sam.sorted",out,logger)
    '''
    
    if args.type == "NV":
        featureCounts.featureCounts(out+"/Bowtie2.sam.sorted", out, args, logger)
    else :
        express.eXpress(ref, out+"/Bowtie2.sam.sorted", strand, extra,logger,out)
        
    return([out+"/Bowtie2.sam.sorted"])
    


def BowtieIndex(file,out,logger,libtype,bowalgo,read1,read2,read,thread,gtf,multi,mask,ribo,exon):
    #Function to build bowtie index
    logger.info("Starting Bowtie indexing...")
    
    cmd = "bowtie2-build "+file+" "+file
    os.system(cmd)
    tophat.TopHat(read1,read2,read,file,out,libtype,bowalgo,thread,logger,gtf,multi,mask,ribo)

def PostMapping(file,logger,out):
    logger.info("Doing Post Mapping analysis...")
    cmd = "echo ' ' >> "+out+"/PostMappingMetrics.txt"
    os.system(cmd)
    cmd = "echo ' ' >> "+out+"/PostMappingMetrics.txt"
    os.system(cmd)
    cmd = "samtools flagstat "+file+" >> "+out+"/PostMappingMetrics.txt"
    os.system(cmd)
    logger.info("Post Mapping Metrics can be accessed from "+out+"/PostMappingMetrics.txt")


def PostQuality(file,out,logger):
    #Function to reimplement Read_quality.py and read_duplication.py from RSeQC-2.6.3 package written by Liguo Wang
    if (os.path.exists(file)):
        logger.info("Reading in alignment file to compile post alignment stats...")
        obj = SAM.ParseBAM(file)
        #bam_stats.py implementation from RSeqC
        fout = open(out+"/tempStat.txt",'w')
        backup = sys.stdout
        sys.stdout = StringIO()
        obj.stat(q_cut = 30)
        op = sys.stdout.getvalue()
        sys.stdout.close()
        sys.stdout = backup
        logger.info("Restored backup")
        fout.write(op)
        fout.close()
        cmd = "cat "+out+"/tempStat.txt >> "+out+"/PostMappingMetrics.txt"
        print( cmd )
        os.system(cmd)
        logger.info("Post Mapping Metrics can be accessed from "+out+"/PostMappingMetrics.txt")
        logger.info("Plotting post mapping quality graph...")
        obj2 = SAM.ParseBAM(file)
        obj2.readsQual_boxplot(outfile=out+"/"+out, q_cut = 30, shrink = 1000)
        try:
            subprocess.call("Rscript " + out+"/"+out+ ".qual.r",shell=True)
        except:
            pass
        logger.info("Plotting duplication rate graph")
        backobj = SAM.ParseBAM(file)
        backobj.readDupRate(outfile=out+"/"+out,up_bound = 500, q_cut = 30)
        try:
            subprocess.call("Rscript " + out +"/"+out+  ".DupRate_plot.r", shell=True)
        except:
            pass
        else:
            logger.error("Failed to plot graphs")
            sys.exit(0)

def BowtieAlignSamtools(extra, read1, read2, read, index, ref, logger, out, thread, ribo, phred, exon, strand, args):
    #Function to run bowtie2 + sorting with samtools + indexing
    logger.info("Starting Bowtie2...")
    print( index )
    if read == None:
        call(["bowtie2", phred, "-p", str(thread), "-x", index, "-1", read1, "-2", read2, "-S", out+"/sample.sam", "--"+args.bowalgo, "--met-file", out+"/sample.metrics"])
    else:
        call(["bowtie2", phred, "-p", str(thread), "-x", index, "-U", read, "-S", out+"/sample.sam", "--"+args.bowalgo, "--met-file", out+"/sample.metrics"])
    
    logger.info("Converting sam to bam...")    
    cmd = "samtools view -S -b " + out + "/sample.sam > " + out+"/sample.bam"    
    os.system(cmd)
    
    call(["rm", out+"/sample.sam"])
        
    logger.info("Sorting bam file...")
    cmd = "samtools sort --threads "+str(thread)+" "+out+"/sample.bam > "+out+"/sample.sorted.bam"
    #cmd = "samtools sort "+out+"/sample.bam > "+out+"/sample.sorted.bam"
    os.system(cmd)
    
    logger.info("Indexing sorted bam file...")
    cmd = "samtools index " + out + "/sample.sorted.bam"
    os.system(cmd)
    
    call(["rm", out+"/sample.bam"])
    
    cmd = "echo 'Post Mapping Metrics' > "+out+"/PostMappingMetrics.txt"
    os.system(cmd)
    
       
    return([out+"/sample.sorted.bam", out+"/sample.sorted.bam.bai"])
