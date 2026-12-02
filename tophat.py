#!/usr/bin/python

"""
A wrapper for TopHat program to filter rRNA and other tasks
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

###Functions from RSEQC###	
def searchit(exon_range, exon_list):
        '''return 1 if find, return 0 if cannot find'''
        for chrom, st, end in exon_list:
                if chrom.upper() not in exon_range:
                        return 0
                elif len(exon_range[chrom].find(st,end)) >=1:
                        return 1
        return 0

def build_bitsets(list):
        '''build intevalTree from list'''
        ranges={}
        for l in list:
                chrom =l[0].upper()
                st = int(l[1])
                end = int(l[2])
                if chrom not in ranges:
                        ranges[chrom] = Intersecter()
                ranges[chrom].add_interval( Interval( st, end ) )
        return ranges
###Functions from RSEQC###



def ExonCalc(bam,exon,out,logger):
	#Function to calculate location of mapping regions using RSEQC package read_distribution.py
	logger.info("Calculating Mapping Locations...")
	cmd = "read_distribution.py -i "+bam+" -r "+exon+" > "+out+"/MappingLocation.txt"
	print( cmd )
	os.system(cmd)

def RibosomalStat(bam,ribo,out,logger):
    #Funcetion to call split_bam.py to calculate ribosomal stats
    logger.info("Reading Ribosome bed file to compute contamination...")
    obj = BED.ParseBED(ribo)
    exons = obj.getExon()
    exon_ranges = build_bitsets(exons)
    samfile = pysam.Samfile(bam,'rb')
    fout = open(out+"/RibosomalStat.txt",'w') 
    total_alignment = 0
    in_alignment = 0
    ex_alignment = 0
    bad_alignment = 0
    logger.info("Computing Contamination...")
    try:
        while(1):
            aligned_read = samfile.next()
            total_alignment += 1
            if aligned_read.is_qcfail:
                bad_alignment +=1
                continue
            if aligned_read.is_unmapped:
                bad_alignment +=1
                continue
                        
            chrom = samfile.getrname(aligned_read.tid)
            chrom=chrom.upper()     
            read_start = aligned_read.pos
            mate_start = aligned_read.mpos
                                
            #read_exons = bam_cigar.fetch_exon(chrom, aligned_read.pos, aligned_read.cigar)
            if aligned_read.mate_is_unmapped:       #only one end mapped
                if chrom not in exon_ranges:
                    ex_alignment += 1
                    continue                
                else:           
                    if len(exon_ranges[chrom].find(read_start, read_start +1)) >= 1:
                        in_alignment += 1
                        continue
                    elif len(exon_ranges[chrom].find(read_start, read_start +1)) == 0:
                        ex_alignment += 1
                        continue
                    else:                                                   #both end mapped
                        if chrom not in exon_ranges:
                            ex_alignment += 1
                            continue
                        else:
                            if (len(exon_ranges[chrom].find(read_start, read_start +1)) >= 1) or (len(exon_ranges[chrom].find(mate_start, mate_start +1)) >= 1):
                                in_alignment += 1
                            else:
                                ex_alignment += 1
    except StopIteration:
         logger.info("Done")
         fout.write("\nRibosomal RNA Content Stats:\n")
         fout.write("-----------------------------------\n")
         fout.write("\nTotal Records: "+ str(total_alignment))
         fout.write("\nReads consumed by Ribosomal input file: "+ str(in_alignment))
         fout.write("\nReads not consumed by Ribosomal input file: "+ str(ex_alignment))
         fout.write("\nQC Failed/Unmapped reads: "+ str(bad_alignment))
         fout.close()



def TopHat(read1,read2,read,bowref,out,libtype,bowalgo,thread,logger,gtf,multi,mask,ribo,exon):
    #Function to run tophat
    logger.info("Running TopHat...")
    if read == None:
        cmd = "tophat "+libtype+" "+bowalgo+" -o "+out+"/TopHat "+"-p "+str(thread)+" "+bowref+" "+read1+" "+read2
    else:
        cmd = "tophat "+libtype+" "+bowalgo+" -o "+out+"/TopHat "+"-p "+str(thread)+" "+bowref+" "+read
	    
    print( cmd )	
    os.system(cmd)
    cmd = "cat "+ out+"/TopHat/align_summary.txt > "+out+"/PostMappingMetrics.txt"
    os.system(cmd)
    cmd = "echo ' ' >> "+out+"/PostMappingMetrics.txt"
    os.system(cmd)
    cmd = "echo ' ' >> "+out+"/PostMappingMetrics.txt"
    os.system(cmd)
	
    if ribo != 'Na':
        RibosomalStat(out+"/TopHat/accepted_hits.bam",ribo,out,logger)
        cmd = "cat "+out+"/RibosomalStat.txt > "+out+"/PostMappingMetrics.txt"
        os.system(cmd)
	    
    if exon != 'Na':
        ExonCalc(out+"/Bowtie2.sam.sorted",exon,out,logger)
        cmd = "cat "+out+"/MappingLocation.txt > "+out+"/PostMappingMetrics.txt"
        os.system(cmd)
	    
    Cufflinks(out+"/TopHat/accepted_hits.bam",gtf,thread,libtype,multi,out,logger,mask)

def Cufflinks(file,gtf,thread,libtype,multi,out,logger,mask):
    logger.info("Running Cufflinks...")
    if gtf == "Na":
        logger.warning("Running cufflinks without GTF file! This is not recommended")
        gtf = ''
    else:
        gtf = " --GTF-guide "+gtf

    if mask == "Na":
        logger.warning("Running cufflinks without mask file! This is NOT recommended")
        mask = ''
    else:
        mask = " --mask-file  "+mask

    if libtype!="":
        libtype = " --library-type "+libtype

    call(["cufflinks",file,"-o",out+"/Cufflinks","-u",multi,"--library-type",libtype,"-p",str(thread),gtf,mask])
    cmd = "cufflinks "+file+" -o "+out+"/Cufflinks -u "+multi+" -p "+str(thread)+" "+gtf+" "+mask+" "+libtype
    os.system(cmd)
    logger.info("Outputs can be accessed from "+out+"/Cufflinks/isoforms.fpkm_tracking")	
    TPMCalculator(out,logger)

def TPMCalculator(out,logger):
    #Function to add TPM metrics to Cufflinks output file
    logger.info("Adding TPM metrics to Cufflinks output...")

    with open(out+"/Cufflinks/isoforms.fpkm_tracking") as f:
        sum = 0
        for line in f:
            line = line.strip().split('\t')
            if line[0] != 'tracking_id':
                sum += float(line[9])

    fout = open(out+"/Cufflinks/Final.isoforms.fpkm_tracking",'w')
    with open(out+"/Cufflinks/isoforms.fpkm_tracking") as f:
        for line in f:
            lines = line.strip().split('\t')
            if lines[0] != 'tracking_id':
                tpm = (float(lines[9])/sum)*(10**6)
                fout.write(line.strip()+"\t"+str(tpm)+"\n")
            else:
                fout.write(line.strip()+"\tTPM\n")

    logger.info("Outputs can be accessed from "+out+"/Cufflinks/Final.isoforms.fpkm_tracking")
			
