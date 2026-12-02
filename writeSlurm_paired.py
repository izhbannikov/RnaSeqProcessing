#!/usr/bin/python

import sys,os
import argparse
from os import listdir
import glob
from subprocess import call
import xlrd
import utils

kallisto_index = "/datacommons/henao/RNASeqResources/References/transcriptome/kallisto_index/Ensembl/Homo_sapiens.GRCh38.cdna.all"
rnaseq_exec = "/hpc/group/cagpm/RNASeqResources/Software/RnaSeqProcessing/Rnaseq.py"

bowtie2_rrna_index = "/hpc/group/cagpm/RNASeqResources/References/rRNA/bowtie2_index_rRNA/rrna_index"
adapters = "/hpc/group/cagpm/RNASeqResources/UsefulFiles/adapters/TruSeq3-SE.fa" # Adaptors for Trimmomatic


bowtie2_index = "/hpc/group/cagpm/RNASeqResources/References/transcriptome/bowtie2_index/hg38/Ensembl/Homo_sapiens.GRCh38.cdna.all"
bowtie2_ref = "/hpc/group/cagpm/RNASeqResources/References/transcriptome/ensembl/Homo_sapiens.GRCh38.cdna.all.fa"

#star_index = "/hpc/group/cagpm/RNASeqResources/References/genome/STAR_index" # Older index
star_index = "/hpc/group/cagpm/RNASeqResources/References/genome/STAR_index_2.7.11" # Newer index, for v2.7.11

cleaning_tool = "fastp"
rrna_filtering = True
#qctype = "fastqc"
qctype = "seqkit"


def prepare_directory_structure(args):
    # Samples
    samples = dict()
    for root, subdirs, files in os.walk(args.walk_dir):
        for filename in files:
            if "fastq" in filename :
                path = os.path.join(root, filename)
                sample = os.path.basename(path)
                sample = utils.clip_string(sample, args)
                if sample not in samples:
                    samples[sample] = []
                    samples[sample].append(path)
                else:
                    samples[sample].append(path)
                    samples[sample] = sorted(samples[sample])
    

    # Directory structure and commands
    for sample in samples.keys() :
        read1 = read2 = read = ""
    
        # This is the custom part: adopt it for you filenames #
    
        output_dir = args.out_dir + "/" + sample + "/"
    
        if (not os.path.exists(output_dir)):
            os.makedirs(output_dir)
    
        # Building command:
        cmd = ["time python", rnaseq_exec]
        # Type (STAR: STAR tool)
        cmd.append( '-t STAR' )
        # reads (paired-end)
        
        #print(sample)

        if len(samples[sample]) == 2:
            read1 = samples[sample][0]
            read2 = samples[sample][1]
            cmd.append( '-r1 ' +  read1)
            cmd.append( '-r2 ' +  read2)
        elif len(samples[sample]) == 1:
            read = samples[sample][0]
            cmd.append( '-r ' +  read)
        else:
            #stop()
            sys.exit()
        
    
        # STAR Index
        cmd.append( "--genomeDir" )
        cmd.append( star_index )    
    
        # trim poly g tails
        cmd.append( "--trim_poly_g" )
        # trim poly x tails
        cmd.append( "--trim_poly_x" )
    
        # Output path
        cmd.append( '-o' )
        cmd.append( output_dir )
    
        cmd.append("--cleaning-tool") # Cleaning tool could be fastp or Trimmomatic
        cmd.append( cleaning_tool )
        
        cmd.append("--qc-type")
        cmd.append(qctype)
   
        cmd.append('--cleanup') # Delete temporary files after finishing
            
        cmd.append('--threads 2')

        if rrna_filtering == True :
            # rRNA filtering flags and parameters 
            cmd.append("--filter-rrna")
            cmd.append("--bowtie2-rrna-index")
            cmd.append(bowtie2_rrna_index)
    
        # Output log file
        cmd.append( '1>' + output_dir + "/run.out 2>&1" )
    
        print( ' '.join(map(str,cmd)) )
    



def main():
    parser = argparse.ArgumentParser(prog='writeSlurm_paired.py',description="Program to prepare a directory structure for paired-end libraries")
    required = parser.add_argument_group("Required Options")
    required.add_argument('-f','--folder',dest='walk_dir',help="Enter the location of the folder containing the reads", metavar="\b",default="Na",required=True)
    parser.add_argument('--prefix-to-clip', dest='prefix_to_clip', help="Prefix to clip from single file with counts.", default=None, required=False)
    parser.add_argument('--suffix-to-clip', dest='suffix_to_clip', help="Suffix to clip from single file with counts.", default=None, required=False)
    parser.add_argument('-o', '--output', dest='out_dir', help="Output directory. Will be created if not exists.", default='', required=False)
    parser.add_argument('-v', '--verbose', dest='verbose', help="Verbosing output.", default=False, action='store_true', required=False)
    required.add_argument('-t','--type',dest='type',help="Enter the type of analysis you want to do (Kallisto=kallisto, Salmon=salmon, STAR=STAR) [default=kallisto]",choices=['kallisto', 'salmon', 'express', 'featureCounts', 'STAR'],required=False, default="kallisto")
    args = parser.parse_args()
    
    prepare_directory_structure(args)


if __name__ == "__main__":
    main()    
