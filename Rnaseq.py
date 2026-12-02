

'''
This is a script that will help run rna-seq Analysis.

Dependencies:
	>Python 2.7
	For pre-processing:
		>FastQC
		>sekit
		>Trimmomatic
		
	For fast pre-processing:
	    >sekit
		>fastp

	For fast assmebly:
		>Kallisto
		>Salmon

	For general assembly:
		>Bwa
		>samtools sort
		>eXpress

	For Novel Transcript Detection:
		>Bowtie2
		>TopHat
		>Cufflinks

	For report generation:
		>pylatex
		>pdflatex (or maclatex)
	
	For rRNA filtering:
	    >bowtie2
'''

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
import sortmerna
import configure
import seqkit
import bowtie2
import tophat
import trimmomatic
import annotation
import salmon
import bwa
import express
import kallisto
import fastp
import khmer
import fastqc
import star
import seqyclean
import utils

#Global Variable:
post = "False"

def DeterminePhred(read,out,type,logger):
    logger.info("Determining read quality encoding...")
    read = utils.remove_suffix_from(read, ['.gz'])
    #with open(out + "/" + type + "FastqcMetrics/" + read.split('/')[-1].split('.')[0] + "_fastqc/fastqc_data.txt",'r') as f:
    with open(out + "/" + type + "FastqcMetrics/" + os.path.splitext(os.path.basename(read))[0] + "_fastqc/fastqc_data.txt",'r') as f:
        for line in f:
            lines = line.strip().split("\t")
            if "Encoding" in line:
                print( lines[1].split(" ")[-1] )
                encoding = float(lines[1].split(" ")[-1])
            elif ">>END_MODULE" in line:
                break
    if encoding >= 1.8:
        return("--phred33")
    else:
        return("--phred64")
	

def main():
    global post
    parser = argparse.ArgumentParser(prog='pipeline',description="Program to help run RNA-seq and other type of genomic analyses")
    required = parser.add_argument_group("Required Options")
    required.add_argument('-t','--type',dest='type',help="Enter the type of analysis you want to do (F=Fast, S=Slow, N=Novel, FO=FastOld, NV=Naive, anno=annotation, STAR=STAR tool, varcall=Variant calling) [default=F]",choices=['F','S','N', 'FO', 'anno', 'salmon', 'NV', 'STAR', 'varcall'],required=True, default="F")
    required.add_argument('-r1','--read1',dest='read1',help="Enter the location of read 1", metavar="\b",default=None)
    required.add_argument('-r2','--read2',dest='read2',help="Enter the location of read 2", metavar="\b",default=None)
    required.add_argument('-r','--read',dest='read',help="Enter the location of single ended read",metavar="\b",default=None)
    required.add_argument('-o','--output',dest="out",help="Enter the prefix to your output files", required=True, metavar="\b",default="out")	
    
    parser.add_argument_group("FastQC options")
    parser.add_argument('-fk','--fastqck',dest='fastqck',help="Set the kmer size for running fastqc [Default=7]",default=7,type=int,metavar="kmer-size(int)")
    
    parser.add_argument('--qc-type', dest='qc_type',help="Quality control accessment type: seqkit or FastQC quality acessment", default='seqkit', type=str, choices=['seqkit','fastqc'], required=False)
    parser.add_argument('--threads',dest="thread",help="Set the number of threads [Default=4]",default=4,type=int,metavar="number(int)")
	
	
    #trimmomatic = parser.add_argument_group("Trimmomatic options")
    # Options to be compatible with the old Trimmomatic routine
    parser.add_argument('--leading',dest="trimlead",help="Specify the minimum quality to keep a base towards the start of the sequence [Default = 5]",type=int,default=5,metavar="quality(int)")
    parser.add_argument('--trailing',dest="trimtrail",help="Specify the minimum quality to keep a base towards the end of the sequence [Default = 5]",type=int,default=5,metavar="quality(int)")
    parser.add_argument('--headcrop',dest="trimcrop",help="Specify the number of bases to remove, from the start of the read [Default = 0]",type=int,default=0,metavar="length(int)")	
    parser.add_argument('--minlen',dest="trimlen",help="Specify the minimum lengths of read to keep [Default = 0]",type=int,default=0,metavar="length(int)")
    parser.add_argument('--window',dest="trimwindow",help="Specify the number of bases to average across for sliding window [Default=0]",type=int,default=0,metavar="size(int)")
    parser.add_argument('--quality',dest="trimq",help="Specify the average quality required [Default = 0]", type=int, default=0, metavar="quality(int)")
    parser.add_argument('--adapter',dest="adapter",help="Specify the adapter file to use to clip from reads", default="/datacommons/henao/RNASeqResources/UsefulFiles/adapters/TruSeq3-PE.fa", metavar="<path to adapter file>")
    # Options for a new Trimmomatic routine
    parser.add_argument("--trimmomatic-illuminaclip", dest="trimmomatic_illuminaclip", help="ILLUMINACLIP:<fastaWithAdaptersEtc>:<seed mismatches>:<palindrome clip threshold>:<simple clip threshold>", type=str, required=False, default=None)
    parser.add_argument("--trimmomatic-phred33", dest="trimmomatic_phred33", help="Phred33 flag is ON", required=False, default=True)
    parser.add_argument("--trimmomatic-leading", dest="trimmomatic_leading", help="Cut bases off the start of a read, if below a threshold quality", required=False, type=int, default=5)
    parser.add_argument("--trimmomatic-trailing", dest="trimmomatic_trailing", help="Cut bases off the end of a read, if below a threshold quality", required=False, type=int, default=5)
    parser.add_argument("--trimmomatic-minlen", dest="trimmomatic_minlen", help="Drop the read if it is below a specified length", required=False, type=int, default=15)
    parser.add_argument("--trimmomatic-slidingwindow", dest="trimmomatic_slidingwindow", help="Scan the read with a m-base wide sliding window, cutting when the average quality per base drops below n. Examples: 4:10 , here m=4, n=15", required=False, type=str, default="4:10")

    #parser.add_argument_group("Fast Alginment Option - Kallisto")
    parser.add_argument('--kref',dest='kref',help="Enter the fasta file to be used to construct index",metavar="<path to file>",default="Na")
    parser.add_argument('--kindex',dest='kindex',help="Enter the kallisto index to be used for quantification",metavar="<path to file>",default="Na")
    parser.add_argument('--kkmer',dest='kkmer',help="Specify the kmer length to be used [Default = 31]", type=int, default=31,metavar="kmer-size(int)")
    parser.add_argument('--kboost',dest='kboost',help="Specify the number of bootstraps to perform [Default = 0]", type=int, default=0, metavar="num(int)")		
    parser.add_argument('-l','--fragment-length-mean',dest='length',help="Specify the fragment length mean of the read",type=int, metavar="num(int)",default=200, required=False)
    parser.add_argument('-s','--std-dev',dest='sd',help="Specify the standard deviation of the read",type=int,metavar="num(int)",default=30, required=False)
    parser.add_argument('--kbias',dest='kbias',help="Perform sequence based bias correction", default=False, action='store_true', required=False)
    parser.add_argument('--kfr-stranded',dest='kfr_stranded',help="Strand specific reads, first read forward", default=False, action='store_true', required=False)
    parser.add_argument('--krf-stranded',dest='krf_stranded',help="Strand specific reads, first read reverse", default=False, action='store_true', required=False)
    parser.add_argument('--kpseudobam',dest='kpseudobam',help="Outputs all pseudoalignments to a file pseudoalignments.bamt", default=False, action='store_true', required=False)
    
    parser.add_argument('--salmon-index',dest='salmon_index',help="Enter the salmon index to be used for quantification",metavar="<path to file>",default=None)
    parser.add_argument('--salmon-libtype',dest='salmon_libtype',help="Library type for Salmon",type=str, default='A')
    parser.add_argument('--salmon-ref',dest='salmon_ref',help="Enter the salmon reference to build the index",metavar="<path to file>",default=None)
    parser.add_argument('--validateMappings',dest='salmon_validate_mapping',help="Perform mapping validation (Salmon mode)", default=False, action='store_true', required=False)
    
    
    slow = parser.add_argument_group("Slow Allignment Option - BWA + eXpress")
    slow.add_argument('--bref',dest='bref',help="Enter the fasta file to be used to construct the index", metavar="<path to .fa file>",default="Na")
    slow.add_argument('--bindex',dest='bindex',help="Enter the bwa index file to be used for quantification", metavar="<path to bwa index file>", default="Na")
    slow.add_argument('--algo',dest='algo',help="Specify the algorithm to be used for algorithm [Default = mem]", choices=["mem","bwasw","sampe"], default="mem") 
    slow.add_argument('--strand',dest='strand',help="Specify Strand option to run eXpress", choices=['fr-stranded','rf-stranded','f-stranded','r-stranded'], default=None)	
    slow.add_argument('--bwa',dest='useBwa',help="Use this option if you want the pipeline to force use BWA [Default=False]", action="store_const",const="True")

    novel = parser.add_argument_group("Novel Transcription Detection - TopHat + Cufflinks")
    novel.add_argument('--bowref',dest="bowref",help="Enter the file to be used to construct bowtie index", metavar="<path to file>", default="Na")
    novel.add_argument('--bowindex',dest="bowindex", help="Enter the bowtie index", metavar="<path to file>", default="Na")
    novel.add_argument('--libtype',dest="libtype",help="Specify the library type", choices=['fr-unstranded','fr-firststrand','fr-secondstrand','Na'], default="Na")
    novel.add_argument('--bowmode',dest="bowalgo",help="Specify the bowtie mode", choices=['b2-very-fast','b2-fast','b2-sensitive','b2-very-sensitive', 'fast', 'very-fast', 'sensitive', 'very-sensitive', 'very-sensitive-local'], default="very-sensitive-local")		
    novel.add_argument('-g','--gtf',dest="gtf",help="Enter the GTF file to be used for annotations",metavar="<path to file>",default=None)	
    novel.add_argument('-u','--multi-read-correct',dest="multi",help="Use 'rescue method' for multi-reads(more accurate)",choices=['True','False'],default="False")
    novel.add_argument('-m','--mask-file',dest="mask",help="Ignore all alignment within transcripts in this file",metavar="<path to file>",default="Na")

    post = parser.add_argument_group("Post Mapping Metrics Graph")
    post.add_argument('-p','--post',dest="post",help="Use this option if you want post mapping metrics graph [Default=True]", action="store_const",const="True",default="True")
    post.add_argument('--ribosome',dest='rrna',help="Specifiy the ribosomal bed file in order to calculate statistics of ribosomal content", default='Na', metavar="<path to file>")
    post.add_argument('--exon',dest='exon',help="Specify the refGene bed file to calculate statistics on mapping to exons, introns and intergenice regions", default='Na', metavar="<path to file>")

    parser.add_argument("--skippre",dest="skippre",help="Use this option if you want to skip pre processing steps [Default=False]",action="store_const",const="True",default="False")
    parser.add_argument("--normalize", dest="norm",help="Use this option if you want to normalize the input data [Default=False]", action="store_const",const="True",default="False")
    parser.add_argument('-v','--version', action='version', version='%(prog)s 2.1.1')
	
    # fastp options
    parser.add_argument_group("fastp options")
    ## I/O options
    parser.add_argument("--fastp_thread",dest="thread",help="Set the number of worker threads to use for fastp [Default=2]",default=2,type=int,metavar="number(int)")
    parser.add_argument("-6", "--phred64", dest="fastp_phred64",help="indicate the input is using phred64 scoring (it'll be converted to phred33, so the output will still be phred33)",default="False", required=False, action="store_true")
    parser.add_argument("-z", "--compression", dest="fastp_compression", help="compression level for gzip output (1 ~ 9). 1 is fastest, 9 is smallest, default is 4. (int [=4])",type=int, default=None, required=False)
    ## adapter trimming options
    parser.add_argument("-A", "--disable_adapter_trimming",dest="fastp_disable_adapter_trimming",help="Adapter trimming is enabled by default. If this option is specified, adapter trimming is disabled",default="False", required=False, action="store_true")	
    parser.add_argument("-a", "--adapter_sequence", dest="fastp_adapter_sequence", help="The adapter for read1. For SE data, if not specified, the adapter will be auto-detected. For PE data, this is used if R1/R2 are found not overlapped. (string [=auto])", type=str, required=False, default=None)
    parser.add_argument("--adapter_sequence_r2", dest="fastp_adapter_sequence_r2", help="The adapter for read2 (PE data only). This is used if R1/R2 are found not overlapped. If not specified, it will be the same as <adapter_sequence> (string [=])", type=str, required=False, default=None)
    parser.add_argument("--detect_adapter_for_pe", dest="fastp_detect_adapter_for_pe", help="By default, the adapter sequence auto-detection is enabled for SE data only, turn on this option to enable it for PE data.", type=str, required=False, default=None)
    ## global trimming options
    #fastp.add_argument('--adapter',dest="adapter",help="Specify the adapter file to use to clip from reads", default="/datacommons/henao/RNASeqResources/UsefulFiles/adapters/TruSeq3-PE.fa", metavar="<path to adapter file>")
    ## polyG tail trimming, useful for NextSeq/NovaSeq data
    parser.add_argument("--trim_poly_g", dest="fastp_trim_poly_g", help="Force polyG tail trimming, by default trimming is automatically enabled for Illumina NextSeq/NovaSeq data.", required=False, default="False", action="store_true")
    parser.add_argument("--poly_g_min_len", dest="fastp_poly_g_min_len", help="The minimum length to detect polyG in the read tail. 10 by default. (int [=10])", required=False, default=None, type=int)
    parser.add_argument('-G', "--disable_trim_poly_g", dest="fastp_disable_trim_poly_g", help="Disable polyG tail trimming, by default trimming is automatically enabled for Illumina NextSeq/NovaSeq data", required=False, default="False", action="store_true")
    # polyX tail trimming
    parser.add_argument("--trim_poly_x", dest="fastp_trim_poly_x", help="Enable polyX trimming in 3' ends.", required=False, default="False", action="store_true")
    parser.add_argument("--poly_x_min_len", dest="fastp_poly_x_min_len", help="The minimum length to detect polyX in the read tail. 10 by default. (int [=10])", required=False, default=None, type=int)
	
    # rRNA filtering options
    parser.add_argument('--filter-rrna', dest="filter_rrna", action='store_true', default=False, required=False)
    parser.add_argument('--filter-rrna-method', dest='filter_rrna_method',help="rRNA filtering method: Bowtie2 (default) or SortMeRNA (more precise)", default='bowtie2', type=str, choices=['bowtie2','sortmerna'], required=False)
    ## rRNA filtering Bowtie2 options
    parser.add_argument('--bowtie2-rrna-index', dest="bowtie2_rrna_index", help="Reference index for Bowtie2 rRNA filtering. Will be created if not found", type=str, required=False)
    parser.add_argument('--bowtie2-sam', dest='bowtie2_sam', help="Flag to output Bowtie2 aligned reads to SAM-formatted file.", action='store_true', default=False, required=False)
    ## rRNA filtering SortMeRNA options
    parser.add_argument('--sortmerna-ref', dest="sortmerna_ref", help="Reference string for SortMeRNA. See its user manual for correct input format.", type=str, required=False)
    parser.add_argument('--sortmerna-sam', dest='sortmerna_sam', help="Flag to output SortMeRNA aligned reads to SAM-formatted file.", action='store_true', default=False, required=False)
    parser.add_argument('--sortmerna-num-align', dest='sortmerna_num_align', help="Number of alignments for SortMeRNA", default=1, type=int, required=False)
	
    # Annotation options
    parser.add_argument('--create_dbfn', dest="create_dbfn", help="Make a new annotation database file", required=False, action='store_true', default=False)
    parser.add_argument('--dbfn', dest="dbfn", help="Annotation database file name (full path)", required=False, type=str, default='sample.db')
    parser.add_argument('--annofn', dest="annofn", help="Annotation file name (full path)", required=False, type=str, default='sample.tsv')
    
    # featureCounts options
    parser.add_argument('--isStrandSpecific', dest="isStrandSpecific", help="Strand for featureCounts. Default: 0", required=False, type=str, default=None)
    parser.add_argument('--GTFattrType', dest="GTFattrType", help="Specify the attribute type used to group features (eg. exons) into meta-features (eg. genes) when GTF annotation is provided. Default: gene_id", required=False, type=str, default=None)
    parser.add_argument('--GTFfeatureType', dest="GTFfeatureType", help="Specify the feature type. Only rows which have the matched feature type in the provided GTF annotation file will be included for read counting. Default: exon", required=False, type=str, default=None)
    
    # STAR options
    parser.add_argument('--genomeDir', dest="star_index", help="STAR index directory", required=False, type=str, default=None)
    parser.add_argument('--limitOutSJcollapsed', dest="star_limitOutSJcollapsed", help="Buffer size for SJ output", required=False, type=str, default=None)  
    parser.add_argument('--outReadsUnmapped', dest="star_outReadsUnmapped", help="Output of unmapped and partially mapped (i.e. mapped only one mate of a paired end read) reads in separate file(s). Values: None (no output), Fastx (output in separate fasta/fastq files, Unmapped.out.mate1/2)", required=False, type=str, default=None, choices=["None", "Fastx"])
    
    # Other options
    parser.add_argument('--cleaning-tool', dest="cleaning_tool", help="Software tool used for trimming reads", required=False, type=str, default="fastp", choices=['trimmomatic','fastp', 'seqyclean'])
    parser.add_argument('--cleanup', dest="cleanup", help="Delete temporary files", required=False, default=False, action='store_true')
    parser.add_argument('--aligner-type', dest="aligner_type", help="Software tool used for alignment for variant calling", required=False, type=str, default="bwa", choices=['bwa','bowtie2'])
    
    
    
    args = parser.parse_args() # Reading input arguments
    post = args.post

    if( os.path.isdir(args.out) == False ):
        try:
            os.makedirs(args.out)
        except OSError as e:
            logger.error(errno.EEXIST)
            if errno.EEXIST != e.errno:
                raise
	
    logger = logging.getLogger('Main')
    logger.setLevel(logging.DEBUG)
    stream = logging.StreamHandler()
    stream.setLevel(logging.DEBUG)
    formats = logging.Formatter('[%(asctime)s %(name)s %(levelname)s]: %(message)s')
    stream.setFormatter(formats)
    logger.addHandler(stream)
    
    
    if args.type=="anno":
        if args.gtf == None:
            logger.error("Annotation was chosen but No GTF file provided.")
            parser.print_help()
            sys.exit()
            
        annotation.annotation(args)
        sys.exit()
    
    #Check the existance of files
    if(args.read == None and args.read1 == None and args.read2 == None):
        logger.error("No reads given")
        parser.print_help()
        sys.exit()
        
    if(args.read != None and args.read1 != None and args.read2 != None):
        logger.error("Please choose between single end read and paired end read")
        parser.print_help()
        sys.exit()

    if(args.read != None and not os.path.exists(args.read)):
        logger.error("Single read not readable")
        sys.exit()

    if(args.read1 != None and not os.path.exists(args.read1) and args.read == None):
        logger.error("The read 1 file is not readable")
        print(args.read1)
        print(os.path.exists(args.read1))
        parser.print_help()
        sys.exit()
        
    if(args.read2 != None and not os.path.exists(args.read2) and args.read == None):
        logger.error("The read 2 file is not readable")
        parser.print_help()
        sys.exit()
        adapter = args.adapter
        
    if(not os.path.exists(args.adapter)):
        logger.warning("The adapter file to clip reads is not specified")
        adapter = 'Na'

    if(args.type == "F"):
        if (args.kindex == "Na" and args.kref == "Na"):
            logger.error("Please enter either a reference file to build kallisto reference [--kref] or a kallisto index [--kindex]")
            sys.exit()
        elif (args.kindex == 'Na' and not os.path.exists(args.kref)):
            logger.error("The file for building index is not readable")
            sys.exit()
        elif (args.kref == 'Na' and not os.path.exists(args.kindex)):
            logger.error("Trouble reading kallisto index file")
            sys.exit()
            
        if args.read != None:
            if args.length == 0 or args.sd == -1:
                logger.error("Fragment length mean and sd must be supplied for single-end reads using -l and -s")
                sys.exit()
                
    if(args.type == "S"):
        args.qc_type = 'fastqc'
        
        if (args.bindex == "Na" and args.bref == "Na"):
            logger.error("Please enter either a reference file to build reference [--bref] or an index file [--bindex]")
            sys.exit()
        elif (args.bindex == 'Na' and not os.path.exists(args.bref)):
            logger.error("The file for building index is not readable")
            sys.exit()
        elif (args.bref == 'Na' and not os.path.exists(args.bindex)):
            logger.error("Trouble reading bwa index file")
            sys.exit()	
        
        if args.useBwa != "True":
            
            if (args.bref == 'Na' and not os.path.exists(args.bindex+".1.bt2")):
                logger.error("Trouble reading bowtie files (.1.bt2)")
                if (args.bref == 'Na' and not os.path.exists(args.bindex+".rev.1.bt2")):
                    logger.error("Trouble reading bowtie reference files (.rev.1.bt2)")
    
    if(args.type == "varcall"):
        args.qc_type = 'fastqc'
        
        if (args.bindex == "Na" and args.bref == "Na"):
            logger.error("Please enter either a reference file to build reference [--bref] or an index file [--bindex]")
            sys.exit()
        elif (args.bindex == 'Na' and not os.path.exists(args.bref)):
            logger.error("The file for building index is not readable")
            sys.exit()
            
        if (args.aligner_type == "bwa") :
            if (args.bref == 'Na' and not os.path.exists(args.bindex+".bwt")):
                logger.error("Trouble reading bwa index file")
                sys.exit()	
        elif (args.aligner_type == "bowtie"): 
            if (args.bref == 'Na' and not os.path.exists(args.bindex+".1.bt2")):
                logger.error("Trouble reading bowtie files (.1.bt2)")
                if (args.bref == 'Na' and not os.path.exists(args.bindex+".rev.1.bt2")):
                    logger.error("Trouble reading bowtie reference files (.rev.1.bt2)")
                    sys.exit()
     
    
                    
    if(args.type == "N"):
        if (args.bowindex == "Na" and args.bowref == "Na"):
            logger.error("Please enter either a reference file to build bowtie reference [--bowref] or a bowtie2 index (.ebwt) [--bowindex]")
            sys.exit()
        elif (args.bowindex == 'Na' and not os.path.exists(args.bowref)):
            logger.error("The file for building index is not readable")
            sys.exit()
        elif (args.bowref == 'Na' and not os.path.exists(args.bowindex+".1.bt2")):
            logger.error("Trouble reading bowtie files (.1.bt2)")
        elif (args.bowref == 'Na' and not os.path.exists(args.bowindex+".rev.1.bt2")):
            logger.error("Trouble reading bowtie reference files (.rev.1.bt2)")
            
        if (args.gtf == "Na"):
            logger.warning("GTF file for annotation not specified. Might lead to inaccurate analysis.")
        else:
            if(not os.path.exists(args.gtf)):
                logger.error("GTF file not readable")
                sys.exit()
        
        if (args.mask == "Na"):
            logger.warning("Mask file for ignoring rRNA contamination not specified. This is a recommended option.")
        else:
            if(not os.path.exists(args.mask)):
                logger.error("Mask file not readable")
                sys.exit()
    
    
    if(args.type == "salmon"):
        if (args.salmon_index == None and args.salmon_ref == None):
            logger.error("Please enter either a reference file to build  index [--salmon_ref] or a salmon index index [--salmon_index]")
            sys.exit()
        elif (args.salmon_index == None and not os.path.exists(args.salmon_ref)):
            logger.error("The file for building index is not readable")
            sys.exit()
        elif (args.salmon_ref == None and not os.path.exists(args.salmon_index)):
            logger.error("Trouble reading index file")
            sys.exit()
            
    if args.type == "NV":
        args.qc_type = 'fastqc'
        
        if args.gtf == None or not os.path.exists(args.gtf):
            logger.error("The file annotation GTF is not readable or not provided.")
            sys.exit()
        elif (args.bindex == 'Na' or not os.path.exists(args.bindex+".1.bt2")):
            logger.error("The file for building index is not readable or not provided")
            sys.exit()
            
    read1 = args.read1
    read2 = args.read2
    read = args.read
    tmp_stuff = [] # temporary files to delete later
    
    #Creating Directory Structure
    call(['mkdir',args.out])
    
    # Writing input parameters to JSON file
    utils.writeJSON(args, args.out)
        
    #Pre Processing Data
    if (args.skippre=="False"):
        log = logging.getLogger('Pre Processing')
        log.setLevel(logging.DEBUG)
        log.addHandler(stream)
        
        if (args.read == None):	
            logger.info("Running pre-processing quality accessment for paired-end reads")
            
            if args.qc_type == 'fastqc':
                call(['mkdir',args.out+'/preFastqcMetrics'])
                fastqc.Quality_Assessment(read1,args.fastqck,log,args.out,"pre", args)
                fastqc.Quality_Assessment(read2,args.fastqck,log,args.out,"pre", args)
            elif args.qc_type == 'seqkit':
                seqkit.callSeqkit(read1, "pre", args.out, args, logger)
                seqkit.callSeqkit(read2, "pre", args.out, args, logger)
            
            logger.info("Running pre-processing for paired--end reads")
            if args.cleaning_tool == "fastp":
                result = fastp.Trimming_fastp(read1, read2, read, args, logger)
            elif args.cleaning_tool == "trimmomatic":
                result = trimmomatic.callTrimmomatic(read1, read2, read, args, logger)
                
            read1 = result[0]
            read2 = result[1]
            # Don't forget to remove trimmed later if rRNA filtering was used
            tmp_stuff.append(read1)
            tmp_stuff.append(read2)
            
            # TODO: add rRNA filtering stage for paired-end reads
            if args.filter_rrna == True: # TODO: wrap this code below into a single method
                logger.info("Running rRNA filtering step for paired-end reads...")
                result = bowtie2.filterRRNA(read1, read2, None, True, args, logger)
                read1 = result[0] # Cleaned reads (un-aligned)
                read2 = result[1] # Cleaned reads (un-aligned)
                
            logger.info("Running post-processing quality accessment for paired-end reads")
            if args.qc_type == 'fastqc':
                #Renaming preProcessing Summary files for reads
                call(['mv', args.out+"/preFastqcMetrics/"+args.read1.split('/')[-1].split('.')[0]+"_fastqc", args.out+"/preFastqcMetrics/"+read1.split('/')[-1].split('.')[0]+"_fastqc"])
                call(['mv', args.out+"/preFastqcMetrics/"+args.read2.split('/')[-1].split('.')[0]+"_fastqc", args.out+"/preFastqcMetrics/"+read2.split('/')[-1].split('.')[0]+"_fastqc"])
                call(['mv', args.out+"/"+args.read1.split('/')[-1].split('.')[0]+"_preprocess_Summary.txt", args.out+"/"+read1.split('/')[-1].split('.')[0]+"_preprocess_Summary.txt"])
                call(['mv', args.out+"/"+args.read2.split('/')[-1].split('.')[0]+"_preprocess_Summary.txt", args.out+"/"+read2.split('/')[-1].split('.')[0]+"_preprocess_Summary.txt"])
                call(['mkdir',args.out+'/postFastqcMetrics'])
                fastqc.Quality_Assessment(read1, args.fastqck, log,args.out,"post", args)
                fastqc.Quality_Assessment(read2, args.fastqck, log,args.out,"post", args)
            elif args.qc_type == 'seqkit':
                seqkit.callSeqkit(read1, "post", args.out, args, logger)
                seqkit.callSeqkit(read2, "post", args.out, args, logger)
                		    
        else:
            logger.info("Running pre-processing quality accessment for single-end reads")
            
            if args.qc_type == 'fastqc':
                call(['mkdir',args.out+'/preFastqcMetrics'])
                fastqc.Quality_Assessment(read, args.fastqck,log,args.out,"pre", args)
            elif args.qc_type == 'seqkit':
                seqkit.callSeqkit(read, "pre", args.out, args, logger)
            
            logger.info("Running pre-processing for single-end reads")
            if args.cleaning_tool == "fastp":
                result = fastp.Trimming_fastp(read1, read2, read, args, logger)
            elif args.cleaning_tool == "trimmomatic":
                result = trimmomatic.callTrimmomatic(read1, read2, read, args, logger)
            elif args.cleaning_tool == "seqyclean":
                result = seqyclean.Trimming_seqyclean(read1, read2, read, args, logger)
            
            
            read = result[2] # Don't forget to remove trimmed later if rRNA filtering was used
            tmp_stuff.append(read)		        
            
            if args.filter_rrna == True: # TODO: wrap this code below into a single method
                logger.info("Running rRNA filtering step for single-end reads...")
                result = bowtie2.filterRRNA(None, None, read, True, args, logger)
                read = result[0] # Cleaned reads (un-aligned)
                
            logger.info("Running post-processing quality accessment for single end reads")
            if args.qc_type == 'fastqc':
                #Renaming preProcessing Summary files for reads
                call(['mv', args.out + "/preFastqcMetrics/" + args.read.split('/')[-1].split('.')[0]+"_fastqc", args.out + "/preFastqcMetrics/" + read.split('/')[-1].split('.')[0]+"_fastqc"])
                call(['mv', args.out + "/" + args.read.split('/')[-1].split('.')[0] + "_preprocess_Summary.txt", args.out + "/" + read.split('/')[-1].split('.')[0] + "_preprocess_Summary.txt"])
                call(['mkdir',args.out+'/postFastqcMetrics'])
                fastqc.Quality_Assessment(read, args.fastqck, log, args.out, "post", args)
            elif args.qc_type == 'seqkit':
                seqkit.callSeqkit(read, "post", args.out, args, logger)
		    
    else:
        logger.info("User opted to skip Pre Processing step")
        
        log = logging.getLogger('Quality accessment')
        log.setLevel(logging.DEBUG)
        log.addHandler(stream)
        
        if (args.read == None):	
            logger.info("Running quality accessment for paired-end reads")
            
            if args.qc_type == 'fastqc':
                call(['mkdir',args.out+'/preFastqcMetrics'])
                fastqc.Quality_Assessment(read1,args.fastqck,log,args.out,"pre", args)
                fastqc.Quality_Assessment(read2,args.fastqck,log,args.out,"pre", args)
            elif args.qc_type == 'seqkit':
                seqkit.callSeqkit(read1, "pre", args.out, args, logger)
                seqkit.callSeqkit(read2, "pre", args.out, args, logger)
        else :
            logger.info("Running quality accessment for single-end reads")
            if args.qc_type == 'fastqc':
                call(['mkdir',args.out+'/preFastqcMetrics'])
                fastqc.Quality_Assessment(read,args.fastqck,log,args.out,"pre", args)
            elif args.qc_type == 'seqkit':
                seqkit.callSeqkit(read, "pre", args.out, args, logger)
        
    #Running RNA-seq according to what the user selected:
    log = logging.getLogger('RNA Seq')
    log.setLevel(logging.DEBUG)
    log.addHandler(stream)
    
    if args.type=="F":
        log.info("User opted for fast analysis, Prepping for Kallisto...")
        kallisto.Kallisto(read1, read2, read, args, logger)
        
        if args.skippre=="False":
            if read1 != None:
                tmp_stuff.append(read1)
            if read2 != None:
                tmp_stuff.append(read2)
            if read != None:
                tmp_stuff.append(read)
            
    elif args.type=="S" or args.type == "NV":
        extra = ""
        if args.useBwa=="True":
            log.info("User opted for slow analysis, Prepping for bwa and eXpress...")
            if args.strand != "None":
                extra = "--"+args.strand
            bwa.Bwa(read1, read2, read, args.bindex, args.bref, args.algo, extra, logger, args.out, args.thread, args.rrna)
        else:
            log.info("User opted for slow analysis, Prepping for bowtie2 and eXpress or featureCounts...")
            #determine phred score of reads
            if read != None:
                phred = DeterminePhred(read,args.out,"pre",logger)
            else:
                phred = DeterminePhred(read1,args.out,"pre",logger)
                
            #calling bowtie2
            res = bowtie2.BowtieAlign(extra, read1, read2, read, args.bindex, args.bref, logger, args.out, args.thread, args.rrna, phred, args.exon, args.strand, args)
            
            tmp_stuff.append(res[0])
            
            #if args.skippre=="False":
            #    if read1 != 'Na':
            #        tmp_stuff.append(read1)
            #    if read2 != 'Na':
            #        tmp_stuff.append(read2)
            #    if read != 'Na':
            #        tmp_stuff.append(read)
            
            
    elif args.type == "salmon":
        log.info("User opted for Salmon...")
        salmon.Salmon(read1, read2, read, args, logger)
        
        if args.skippre=="False":
            if read1 != None:
                tmp_stuff.append(read1)
            if read2 != None:
                tmp_stuff.append(read2)
            if read != None:
                tmp_stuff.append(read)
            
    elif args.type == "STAR":
        log.info("User opted for STAR...")
        res = star.star(read1, read2, read, args, logger)
        
        if args.skippre=="False":
            if read1 != None:
                tmp_stuff.append(read1)
            if read2 != None:
                tmp_stuff.append(read2)
            if read != None:
                tmp_stuff.append(read)
    
    else:
        log.info("User opted to perform analysis to detect novel transcripts, Prepping for Tophat, Cufflinks and eXpress...")	
        libtype = ""
        bowalgo = ""
        if args.libtype != "Na":
            libtype = "--library-type "+args.libtype
        if args.bowalgo != "Na":
            bowalgo = "--"+args.bowalgo
        if args.bowref != "Na":
            log.info("Building Bowtie2 index before proceeding with TopHat")
            bowtie2.BowtieIndex(args.bowref,args.out,logger,libtype,bowalgo,read1,read2,read,args.thread,args.gtf,args.multi,args.mask,args.rrna,args.exon)
        else:
            print( args.bowindex )
            tophat.TopHat(read1,read2,read,args.bowindex,args.out,libtype,bowalgo,args.thread,logger,args.gtf,args.multi,args.mask,args.rrna,args.exon)
	
    #GeneratePDF(args.read1,args.read2,args.read,read1,read2,read,args.out,logger)	
    # Cleaning up
    if args.cleanup:
        utils.cleanup(tmp_stuff, logger)

if __name__ == "__main__":
	main()
