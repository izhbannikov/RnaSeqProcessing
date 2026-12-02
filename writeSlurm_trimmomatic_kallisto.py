#!/usr/bin/python

import sys,os
import argparse
from os import listdir
import glob
from subprocess import call
import xlrd

kallisto_index = "/datacommons/henao/RNASeqResources/UsefulFiles/UpdatedReference/hg38/kallisto_index"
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

cleaning_tool = "trimmomatic"
adapters = "/datacommons/henao/RNASeqResources/UsefulFiles/adapters/TruSeq3-SE.fa" # Adapters for Trimmomatic

rrna_filtering = True

walk_dir = sys.argv[1]
out_dir = sys.argv[2]
mean_len_sd = sys.argv[3]



# If your current working directory may change during script execution, it's recommended to
# immediately convert program arguments to an absolute path. Then the variable root below will
# be an absolute path as well. Example:
# walk_dir = os.path.abspath(walk_dir)
#print('walk_dir (absolute) = ' + os.path.abspath(walk_dir))


# Loading fragment length and s.d. from an Excel file to a dictionary
fLenSd = dict() # First item contains mean, second - s.d. keys are sample names.

wb = xlrd.open_workbook(mean_len_sd)
sheet = wb.sheets()[0]
number_of_rows = sheet.nrows
number_of_columns = sheet.ncols

for row in range(1, number_of_rows):
    sample = sheet.cell(row,16).value
    values  = [int(round(sheet.cell(row,23).value)), int((sheet.cell(row,25).value))]
    
    fLenSd[sample] = values
    

for root, subdirs, files in os.walk(walk_dir):
    for filename in files:
        if "fastq" in filename :
            file_path = os.path.join(root, filename)
            # creating an output directory
            output_dir = out_dir + "/" + os.path.basename(root) + "/" + filename.split('.')[0]
            if (not os.path.exists(output_dir)):
                os.makedirs(output_dir)
            
            sample = filename.split('_')[0]
            if len(sample) == 9:
                sample = '0' + sample
            
            # Building command:
            cmd = ["time python", rnaseq_exec]
            # Type (F: fast)
            cmd.append( '-t' )
            cmd.append( 'F' )
            # read (single-end)
            cmd.append( '-r' )
            cmd.append( file_path )
            # Kallisto index
            cmd.append( "--kindex" )
            cmd.append( kallisto_index )
            # trim poly g tails
            cmd.append( "--trim_poly_g" )
            # trim poly x tails
            cmd.append( "--trim_poly_x" )
            # Mean fragment length
            cmd.append( '-l' )
            cmd.append( fLenSd[sample][0])
            # SD fragment lengths
            cmd.append( '-s' )
            cmd.append( fLenSd[sample][1] )
            # Pseudo-bam file ON
            #cmd.append( '--kpseudobam' )
            # Output path
            cmd.append( '-o' )
            cmd.append( output_dir )
            
            if rrna_filtering == True :
                """ rRNA filtering flags and parameters """
                cmd.append("--filter-rrna")
                cmd.append("--bowtie2-rrna-index")
                cmd.append(bowtie2_rrna_index)
                            
            cmd.append("--cleaning-tool") # Cleaning tool will be Trimmomatic in this case
            cmd.append( cleaning_tool )
            # Adding trimming options for Trimmomatic
            cmd.append( '--trimmomatic-illuminaclip' ) 
            cmd.append( 'ILLUMINACLIP:' + adapters + ':3:20:7:1:true' )
            
            cmd.append('--cleanup') # Delete temporary files after finishing
            
            cmd.append('--threads')
            cmd.append('2') # Two threads will be used because Bowtie2 often fails on multithreading!
            
            # Output log file
            cmd.append( '2>' + output_dir + "/run.out" )
            
            #cmd = ["time python", rnaseq_exec, "-t", "F", "-r", file_path, "--kindex", kallisto_index, "--trim_poly_g", "--trim_poly_x", "-l", fLenSd[sample][0], "-s", fLenSd[sample][1], "-o", output_dir, '2>' + output_dir + "/run.out"]
            
            print ' '.join(map(str,cmd))

