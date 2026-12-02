#!/usr/bin/python

import sys,os
import argparse
from os import listdir
import glob
from subprocess import call
import xlrd

kallisto_index = "/datacommons/henao/RNASeqResources/References/transcriptome/kallisto_index/Ensembl/Homo_sapiens.GRCh38.cdna.all"
rnaseq_exec = "/datacommons/henao/staff/iz12/Projects/RnaSeqProcessing/Rnaseq.py"

# rRNA references: a pair <reference1 fasta,reference1 db>
# If you have several ones, split them by ':' , i.e.
# <reference1 fasta,reference1 db>:<reference2 fasta,reference2 db>
# For more information, consult SortMeRNA user manual
fasta_path = "/datacommons/henao/staff/iz12/References/rRNA/rRNA_databases"
index_path = "/datacommons/henao/staff/iz12/References/rRNA/sortmerna_index"
rrna_ref = fasta_path + "/silva-euk-18s-id95.fasta" + ',' + index_path + "/silva-euk-18s-db" + ':' + \
           fasta_path + "/silva-euk-28s-id98.fasta" + ',' + index_path + "/silva-euk-28s" + ':' + \
           fasta_path + "/rfam-5s-database-id98.fasta" + ',' + index_path + "/rfam-5s-db" + ':' + \
           fasta_path + "/rfam-5.8s-database-id98.fasta" + ',' + index_path + "/rfam-5.8s-db" + ':' + \
           fasta_path + "/silva-bac-16s-id90.fasta" + ',' + index_path + "/silva-bac-16s-db" + ':' + \
           fasta_path + "/silva-bac-23s-id98.fasta" + ',' + index_path + "/silva-bac-23s-db" + ':' + \
           fasta_path + "/silva-arc-16s-id95.fasta" + ',' + index_path + "/silva-arc-16s-db" + ':' + \
           fasta_path + "/silva-arc-23s-id98.fasta" + ',' + index_path + "/silva-arc-23s-db"

bowtie2_rrna_index = "/datacommons/henao/staff/iz12/References/rRNA/bowtie2_index_rRNA/rrna_index"

cleaning_tool = "fastp"
adapters = "/datacommons/henao/RNASeqResources/UsefulFiles/adapters/TruSeq3-SE.fa" # Adapters for Trimmomatic

rrna_filtering = True

walk_dir = sys.argv[1]
out_dir = sys.argv[2]


fastq_files = []
for root, subdirs, files in os.walk(walk_dir):
    for filename in files:
        if "fastq" in filename :
            file_path = os.path.join(root, filename)
            fastq_files.append(file_path)
            

fastq_files = sorted(fastq_files)

for i in range(0, len(fastq_files), 2) :
    read1 = fastq_files[i]
    read2 = fastq_files[i+1]
    
    # This is the custom part: adopt it for you filenames
    sample = os.path.basename(read1).split('_')
    sample = sample[0] + '_' + sample[1] + '_' + sample[2]
    
    output_dir = out_dir + "/" + sample + "/"
    
    if (not os.path.exists(output_dir)):
        os.makedirs(output_dir)
    
    # Building command:
    cmd = ["time python", rnaseq_exec]
    # Type (F: fast)
    cmd.append( '-t F' )
    # reads (paired-end)
    cmd.append( '-r1 ' +  read1)
    cmd.append( '-r2 ' +  read2)
    
    # Kallisto index
    cmd.append( "--kindex " + kallisto_index)
    
    # trim poly g tails
    cmd.append( "--trim_poly_g" )
    # trim poly x tails
    cmd.append( "--trim_poly_x" )
    
    # Output path
    cmd.append( '-o' )
    cmd.append( output_dir )
    
    cmd.append("--cleaning-tool") # Cleaning tool could be fastp or Trimmomatic
    cmd.append( cleaning_tool )
           
    # Bootstrap
    cmd.append("--kboost")
    cmd.append("100")
            
    cmd.append('--cleanup') # Delete temporary files after finishing
            
    cmd.append('--threads 4')
            
    # Output log file
    cmd.append( '2>' + output_dir + "/run.out" )
    
    print ' '.join(map(str,cmd))

