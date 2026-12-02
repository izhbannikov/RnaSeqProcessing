#!/urs/bin/python

"""
Script to process output results from:
    - fastp (total # of raw reads, total # of reads filtered)
    - Kallisto (# of mapped reads)
into the output table in .txt format.

Input: -f <data directory>, -o <output directory>
Output: SummaryQC.txt - a table with following columns:
sample_id
raw_reads
flt_reads
read_mean_length_raw
read_mean_length_trim
q20_rate_raw
q30_rate_raw
q20_rate_trim
q30_rate_trim
duplication_rate
mapped_reads
pmap

This program assumes the following directory structure:

 --Root--|
         |--Sample1--|
                     |--Kallisto_output--|
                                         |--abundance.csv
                                         |--abundance.h5
                                         |--run_info.json
                     |--preFastqcMetrics
                     |--postFastqcMetrics
                     |--fastp.json
                     |--fastp.html
                     |--processed_data.fastq.gz
                     |--pre_seqit.stats
                     |--post_seqit.stats
         
         |--Sample2--|...
         ...
         ...
         ...
         |--SampleN--|...

and may not work on different structure.

"""
import errno
import sys,os
import argparse
import logging
import json
import re
import utils
import configure
import subprocess
from subprocess import call

def mkdir_p(path):
    try:
        os.makedirs(path)
    except OSError as exc:  # Python >2.5
        if exc.errno == errno.EEXIST and os.path.isdir(path):
            pass
        else:
            raise
            
def readOneLine(file, i):
    f = open(file, 'rU')
    line = f.readlines()[i]
    f.close()
    return(line)
    
def parse_run_out(filename) :
    f = open(filename, 'r')
    lines = f.readlines()
    f.close()
    sample_id = os.path.basename(os.path.dirname(filename)) # sample_id
    aligned_once = 0
    aligned_mult = 0
    rate = 0.0
    for line in lines:
        if 'aligned concordantly exactly 1 time' in line:
            aligned_once += long(line.strip().split(' ')[0].strip())
        if 'aligned concordantly >1 times' in line:
            aligned_mult += long(line.strip().split(' ')[0].strip())
        if 'overall alignment rate' in line:
            rate = float(line.strip().split(' ')[0][0:-1])
    
    return([sample_id, aligned_once, aligned_mult, rate])

def SummarizeDataQC(args, logger) :
    tableFilename = os.path.join(args.output_dir, 'SummaryQC.txt')
    cnt = 0
    # Writing header:
    cout = open(tableFilename, 'w')
    
    if args.type == "featureCounts":
        cout.write("sample_id\traw_reads\ttrim_reads\tread_mean_length_raw\tread_mean_length_trim\tq20_rate_raw\tq30_rate_raw\tq20_rate_trim\tq30_rate_trim\tduplication_rate\trRNA\tmapped_reads\tpmap\tpquant\n")
        data_to_write = ['NA']*14
    else :
        cout.write("sample_id\traw_reads\ttrim_reads\tread_mean_length_raw\tread_mean_length_trim\tq20_rate_raw\tq30_rate_raw\tq20_rate_trim\tq30_rate_trim\tduplication_rate\trRNA\tmapped_reads\tpmap\n")
        data_to_write = ['NA']*13
    
    for root, subdirs, files in os.walk(args.folder):
        for filename in files:
            #if "pre_seqit.stats" in filename: # Parsing summary statistics before and after trimming
            #    # raw_reads
            #    val = filter(None, readOneLine(os.path.join(root, filename), 1).strip().split(' '))[3]
            #    data_to_write[1] = str(long(val.replace(',','')))  
            #    # Mean lengths
            #    val = filter(None, readOneLine(os.path.join(root, filename), 1).strip().split(' '))[6] 
            #    data_to_write[3] = str(float(val.replace(',','')))
            #
            #if "post_seqit.stats" in filename:
            #    # filtered reads
            #    val = filter(None, readOneLine(os.path.join(root, filename), 1).strip().split(' '))[3]
            #    data_to_write[2] = str(long(val.replace(',','')))  
            #    # Mean lengths
            #    val = filter(None, readOneLine(os.path.join(root, filename), 1).strip().split(' '))[6]
            #    data_to_write[4] = str(float(val.replace(',',''))) 
            
            # Parsing fastp output
            if "fastp.json" in filename :
                # Found data to write
                fname = os.path.join(root, filename)
                if args.verbose :
                    print( "Processing file:", fname )
                with open(fname,'r') as f:
                    data = json.load(f)
                    # Read numbers
                    data_to_write[1] = data['summary']['before_filtering']['total_reads'] # raw_reads
                    data_to_write[2] = data['summary']['after_filtering']['total_reads'] # flt_reads
                    # Quality scores
                    data_to_write[5] = data['summary']['before_filtering']['q20_rate']
                    data_to_write[6] = data['summary']['before_filtering']['q30_rate'] 
                    data_to_write[7] = data['summary']['after_filtering']['q20_rate']
                    data_to_write[8] = data['summary']['after_filtering']['q30_rate'] 
                    # Duplication
                    data_to_write[9] = data['duplication']['rate']
            
            
            # Parsing SortMeRNA logfile in order to find rRNA contamination percentage
            if '_rRNA.log' in filename:
                fname = os.path.join(root, filename)
                if args.verbose:
                    print( "Processing file:", fname )
                f = open(fname, 'r')
                for line in f.readlines():
                    if 'Total reads passing E-value threshold' in line:
                        # Extracting rRNA contamination percentage
                        data_to_write[10] = re.findall(r'(\d*(\.\d*)?%)', line)[0][0][:-1]
                    
            
            if args.type == "kallisto" :
                # Parsing Kallisto output
                if 'run_info.json' in filename:
                    fname = os.path.join(root, filename)
                    if args.verbose :
                        print( "Processing file:", fname )
                    with open(fname,'r') as f:
                        data = json.load(f)
                        data_to_write[11] = data['n_pseudoaligned'] # mapped_reads
                        data_to_write[12] = data['p_pseudoaligned'] # mapping rate
                        cout.write( '\t'.join(map(str, data_to_write)) )
                        cout.write( '\n' )
                    cnt+=1
                    data_to_write = ['NA']*13
            elif args.type == "salmon":
                # Parsing Salmon output
                if 'meta_info.json' in filename:
                    fname = os.path.join(root, filename)
                    if args.verbose :
                        print( "Processing file:", fname )
                    with open(fname,'r') as f:
                        data = json.load(f)
                        data_to_write[11] = data['num_mapped'] # mapped_reads
                        data_to_write[12] = data['percent_mapped'] # mapping rate
                        cout.write( '\t'.join(map(str, data_to_write)) )
                        cout.write( '\n' )
                    cnt+=1
                    data_to_write = ['NA']*13
            elif args.type == "featureCounts" or args.type == "express":
                # Parsing featureCounts output
                if 'featureCounts.txt.summary' in filename:
                    fname = os.path.join(root, filename)
                    if args.verbose :
                        print( "Processing file:", fname )
                    f = open(fname, 'r')
                    flines = f.readlines()
                    Assigned = long(flines[1].split('\t')[-1].strip())
                    Unassigned_Unmappedflines = int(flines[2].split('\t')[-1].strip())
                    Unassigned_MappingQuality = int(flines[3].split('\t')[-1].strip())
                    Unassigned_Chimera = int(flines[4].split('\t')[-1].strip())
                    Unassigned_FragmentLength = int(flines[5].split('\t')[-1].strip())
                    Unassigned_Duplicate = int(flines[6].split('\t')[-1].strip())
                    Unassigned_MultiMapping = int(flines[7].split('\t')[-1].strip())
                    Unassigned_Secondary = int(flines[8].split('\t')[-1].strip())
                    Unassigned_NonSplit = int(flines[9].split('\t')[-1].strip())
                    Unassigned_NoFeatures = int(flines[10].split('\t')[-1].strip())
                    Unassigned_Overlapping_Length = int(flines[11].split('\t')[-1].strip())
                    Unassigned_Ambiguity = int(flines[12].split('\t')[-1].strip())
                    
                    data_to_write[13] = 100.00*float(Assigned)/float(Assigned + Unassigned_Unmappedflines + Unassigned_MappingQuality + Unassigned_Chimera + Unassigned_FragmentLength + Unassigned_Duplicate + Unassigned_MultiMapping + Unassigned_Secondary + Unassigned_NonSplit + Unassigned_NoFeatures + Unassigned_Overlapping_Length + Unassigned_Ambiguity)
                    
                if 'run.out' in files:
                    runout_data = parse_run_out(os.path.join(root, 'run.out')) #[sample_id, aligned_once, aligned_mult, rate]
                    if len(runout_data) != 0:
                        data_to_write[0]  = runout_data[0]
                        data_to_write[11] = runout_data[1] + runout_data[2]
                        data_to_write[12] = runout_data[3]
                        # Writing on disk
                        cout.write( '\t'.join(map(str, data_to_write)) )
                        cout.write( '\n' )
                        cnt+=1
                        if args.type == "featureCounts":
                            data_to_write = ['NA']*14
                        else :
                            data_to_write = ['NA']*13
                
            #elif args.type == "express":
            #    if 'run.out' in filename:
            #        runout_data = parse_run_out(os.path.join(root, filename)) #[sample_id, aligned_once, aligned_mult, rate]
            #        cout.write( '\t'.join(map(str, data_to_write)) )
            #        cout.write( '\n' )
            #        cnt+=1
            #        data_to_write = ['NA']*13
            
            elif args.type == 'STAR':
                # Parsing STAR output
                if 'Log.final.out' in filename:
                    fname = os.path.join(root, filename)
                    sample_id = os.path.basename(os.path.dirname(fname))
                    data_to_write[0]  = sample_id
                    if args.verbose :
                        print( "Processing file:", fname )
                    f = open(fname, 'r')
                    lines = f.readlines()
                    data_to_write[11] = lines[8].strip().split('|')[-1].strip()
                    data_to_write[12] = lines[9].strip().split('|')[-1].strip()[:-1]
                    cout.write( '\t'.join(map(str, data_to_write)) )
                    cout.write( '\n' )
                    cnt+=1
                    data_to_write = ['NA']*13
            
            #else : 
            #    print "Unknown type. Exiting..."
                
            
    cout.close()
                
    if args.verbose :
        print( "Total number of samples processed:", cnt )


def SummarizeDataQC2(args, logger) :
    tableFilename = os.path.join(args.output_dir, 'SummaryQC.txt')
    cnt = 0
    
    samples = dict()
    
    # Adding names
    sample = ""
    for root, subdirs, files in os.walk(args.folder):
        data_to_write = [None]*15
        
        if "run.out" in files:
            sample = os.path.basename(root)
            sample = utils.clip_string(sample, args)
            file_path = os.path.join(root, "run.out")
            
            if args.verbose :
                print( "Processing file:", file_path )
            
            if sample not in samples:
                samples[sample] = data_to_write
                
            with open(file_path, 'r') as f:
                rrna_flag = False
                for line in f:
                    if "Running rRNA filtering step" in line:
                        rrna_flag = True
                    if "overall alignment rate" in line:
                        rrna = float(line.split(' ')[0][:-1])
                        samples[sample][11] = rrna
            
                        
            #print sample
        
        for filename in files:
            #if "pre_seqit.stats" in filename: # Parsing summary statistics before and after trimming
            #    # Mean lengths
            #    try:
            #        val = float(filter(None, readOneLine(os.path.join(root, filename), 1).strip().split(' '))[6].replace(',',''))
            #        if samples[sample][2] != None:
            #            samples[sample][2] = (samples[sample][2] + val)/2.0
            #        else :
            #            samples[sample][2] = val
            #
            #
            #        val = long(filter(None, readOneLine(os.path.join(root, filename), 1).strip().split(' '))[3].replace(',',''))
            #        if samples[sample][0] != None:
            #            samples[sample][0] += val # raw_reads/pairs
            #        else :
            #            samples[sample][0] = val
            #
            #    except:
            #        pass
            #
            #if "post_seqit.stats" in filename:
            #    # filtered reads
            #    val = float(filter(None, readOneLine(os.path.join(root, filename), 1).strip().split(' '))[6].replace(',',''))
            #    if samples[sample][3] != None:
            #        samples[sample][3] = (samples[sample][3] + val)/2.0
            #    else :
            #        samples[sample][3] = val 
            #
            #    val = long(filter(None, readOneLine(os.path.join(root, filename), 1).strip().split(' '))[3].replace(',',''))
            #    if samples[sample][1] != None:
            #        samples[sample][1] += val # flt_reads/pairs
            #    else :
            #        samples[sample][1] = val
            #        
            #
            #
            # Parsing fastp output
            if "fastp.json" in filename :
                # Found data to write
                fname = os.path.join(root, filename)
                if args.verbose :
                    print( "Processing file:", fname )
                with open(fname,'r') as f:
                    data = json.load(f)
                    # Read numbers
                    if samples[sample][0] != None:
                        samples[sample][0] += int(data['summary']['before_filtering']['total_reads']) # raw_reads
                    else :
                        samples[sample][0] = int(data['summary']['before_filtering']['total_reads'])
                    
                    if samples[sample][1] != None:
                        samples[sample][1] += int(data['summary']['after_filtering']['total_reads']) # flt_reads
                    else :
                        samples[sample][1] = int(data['summary']['after_filtering']['total_reads'])
                    
                    # Quality scores
                    if samples[sample][2] != None:
                        samples[sample][2] = (samples[sample][2]+100.00*float(data['summary']['before_filtering']['q20_rate']))/2.0
                    else :
                        samples[sample][2] = 100.00*float(data['summary']['before_filtering']['q20_rate'])
                    
                    if samples[sample][3] != None:
                        samples[sample][3] = (samples[sample][3]+100.00*float(data['summary']['before_filtering']['q30_rate']))/2.0
                    else :
                        samples[sample][3] = 100.00*float(data['summary']['before_filtering']['q30_rate'])
                    
                    if samples[sample][4] != None:
                        samples[sample][4] = (samples[sample][4]+100.00*float(data['summary']['after_filtering']['q20_rate']))/2.0
                    else :
                        samples[sample][4] = 100.00*float(data['summary']['after_filtering']['q20_rate'])
                    
                    if samples[sample][5] != None:
                        samples[sample][5] = (samples[sample][5]+100.00*float(data['summary']['after_filtering']['q30_rate']))/2.0
                    else :
                        samples[sample][5] = 100.00*float(data['summary']['after_filtering']['q30_rate']) 
                    
                    # Mean length
                    # Before filtering
                    # read 1
                    if samples[sample][6] != None:
                        samples[sample][6] = (samples[sample][6]+float(data['summary']['before_filtering']['read1_mean_length']))/2.0
                    else :
                        samples[sample][6] = float(data['summary']['before_filtering']['read1_mean_length']) 
                    # read 2
                    if samples[sample][7] != None:
                        samples[sample][7] = (samples[sample][7]+float(data['summary']['before_filtering']['read2_mean_length']))/2.0
                    else :
                        samples[sample][7] = float(data['summary']['before_filtering']['read2_mean_length']) 
                    # After filtering
                    if samples[sample][8] != None:
                        samples[sample][8] = (samples[sample][8]+float(data['summary']['after_filtering']['read1_mean_length']))/2.0
                    else :
                        samples[sample][8] = float(data['summary']['after_filtering']['read1_mean_length']) 
                    # read 2
                    if samples[sample][9] != None:
                        samples[sample][9] = (samples[sample][9]+float(data['summary']['after_filtering']['read2_mean_length']))/2.0
                    else :
                        samples[sample][9] = float(data['summary']['after_filtering']['read2_mean_length']) 
                    
                    # Duplication rate
                    if samples[sample][10] != None:
                        # Duplication
                        samples[sample][10] = (samples[sample][10]+100.00*float(data['duplication']['rate']))/2.0
                    else :
                        # Duplication
                        samples[sample][10] = 100.00*float(data['duplication']['rate'])
            
            if args.type == "kallisto" :
                # Parsing Kallisto output
                if 'run_info.json' in filename:
                    fname = os.path.join(root, filename)
                    if args.verbose :
                        print( "Processing file:", fname )
                    with open(fname,'r') as f:
                        data = json.load(f)
                        
                        if samples[sample][12] != None:
                            samples[sample][12] += int(data['n_pseudoaligned']) # mapped_reads
                        else :
                            samples[sample][12] = int(data['n_pseudoaligned'])
                            
                        if samples[sample][13] != None:
                            samples[sample][13] = (samples[sample][13]+float(data['p_pseudoaligned']))/2.0
                        else :
                            samples[sample][13] = float(data['p_pseudoaligned']) # mapping rate
            elif args.type == "salmon":
                # Parsing Salmon output
                if 'meta_info.json' in filename:
                    fname = os.path.join(root, filename)
                    if args.verbose :
                        print( "Processing file:", fname )
                    with open(fname,'r') as f:
                        data = json.load(f)
                        if samples[sample][12] != None:
                            samples[sample][12] += int(data['num_mapped']) # mapped_reads
                        else :
                            samples[sample][12] = int(data['num_mapped'])
                        
                        if samples[sample][13] != None:
                            samples[sample][13] = (samples[sample][13]+float(data['percent_mapped']))/2.0
                        else :
                            samples[sample][13] = float(data['percent_mapped']) # mapping rate
                        
            elif args.type == "featureCounts" or args.type == "express":
                # Parsing featureCounts output
                if 'featureCounts.txt.summary' in filename:
                    fname = os.path.join(root, filename)
                    if args.verbose :
                        print( "Processing file:", fname )
                    f = open(fname, 'r')
                    flines = f.readlines()
                    Assigned = int(flines[1].split('\t')[-1].strip())
                    Unassigned_Unmappedflines = int(flines[2].split('\t')[-1].strip())
                    Unassigned_MappingQuality = int(flines[3].split('\t')[-1].strip())
                    Unassigned_Chimera = int(flines[4].split('\t')[-1].strip())
                    Unassigned_FragmentLength = int(flines[5].split('\t')[-1].strip())
                    Unassigned_Duplicate = int(flines[6].split('\t')[-1].strip())
                    Unassigned_MultiMapping = int(flines[7].split('\t')[-1].strip())
                    Unassigned_Secondary = int(flines[8].split('\t')[-1].strip())
                    Unassigned_NonSplit = int(flines[9].split('\t')[-1].strip())
                    Unassigned_NoFeatures = int(flines[10].split('\t')[-1].strip())
                    Unassigned_Overlapping_Length = int(flines[11].split('\t')[-1].strip())
                    Unassigned_Ambiguity = int(flines[12].split('\t')[-1].strip())
                    
                    val = 100.00*float(Assigned)/float(Assigned + Unassigned_Unmappedflines + Unassigned_MappingQuality + Unassigned_Chimera + Unassigned_FragmentLength + Unassigned_Duplicate + Unassigned_MultiMapping + Unassigned_Secondary + Unassigned_NonSplit + Unassigned_NoFeatures + Unassigned_Overlapping_Length + Unassigned_Ambiguity)
                    
                    if samples[sample][14] != None:
                        samples[sample][14] = (samples[sample][14] + val)/2.0
                    else :
                        samples[sample][14] = val
                    
                if 'run.out' in filename:
                    runout_data = parse_run_out(os.path.join(root, filename)) #[sample_id, aligned_once, aligned_mult, rate]
                    if len(runout_data) != 0:
                        if samples[sample][14] != None:
                            samples[sample][14] += int(runout_data[1] + runout_data[2])
                        else :
                            samples[sample][14] = int(runout_data[1] + runout_data[2])
                        
                        if samples[sample][15] != None:
                            samples[sample][15] = (samples[sample][15] + runout_data[3])/2.0
                            #print "!"
                        else :
                            samples[sample][15] = runout_data[3]
                # TODO: write routine for eXpress    
            elif args.type == 'STAR':
                # Parsing STAR output
                if 'Log.final.out' in filename:
                    fname = os.path.join(root, filename)
                    if args.verbose :
                        print( "Processing file:", fname )
                    f = open(fname, 'r')
                    lines = f.readlines()
                    
                    if samples[sample][12] != None:
                        samples[sample][12] += int(lines[8].strip().split('|')[-1].strip()) # mapped_reads
                    else :
                        samples[sample][12] = int(lines[8].strip().split('|')[-1].strip())
                            
                    if samples[sample][13] != None:
                        samples[sample][13].append(float(lines[9].strip().split('|')[-1].strip()[:-1]))
                    else :
                        samples[sample][13] = list()
                        samples[sample][13].append(float(lines[9].strip().split('|')[-1].strip()[:-1]))
                    
            else : 
                print( "Unknown type. Exiting..." )
    
    # Writing on disk
    # Header
    print( samples )
    cout = open(tableFilename, 'w')
    cout.write("sample\t"
"total_reads_before_filtering\t"
"total_reads_after_filtering\t"
"q20_rate_before_filtering\t"
"q30_rate_before_filtering\t"
"q20_rate_after_filtering\t"
"q30_rate_after_filtering\t"
"read1_mean_length_before_filtering\t"
"read2_mean_length_before_filtering\t"
"read1_mean_length_before_filtering\t"
"read2_mean_length_after_filtering\t"
"duplication_rate\t"
"p_rrna_contamination\t"
"uniquely_mapped_reads\t"
"p_uniquely_mapped_reads\t"
"p_quantified\n")

    # Rows
    for k in samples.keys():
        
        if samples[k][13] != None :
            samples[k][13] = sum(samples[k][13])/float(len(samples[k][13]))
            towrite = str(k) + '\t' + '\t'.join(map(str, samples[k])) + '\n'
        else :
            towrite = str(k) + '\t' + '\t'.join(map(str, samples[k])) + '\n'

        cout.write(towrite)
        cnt += 1
    cout.close()
                
    if args.verbose :
        print( "Total number of samples processed:", cnt )


def multiqc(args, logger):
    # MultiQC
    cmd = [configure.multiqc_bin]
    logger.info("Multiqc...")
    if args.multiqc_config != None:
        cmd.append("--config")
        cmd.append(args.multiqc_config)
    
    if args.folder != None:
        cmd.append(args.folder)
    else :
        cmd.append(".")
    
    call(cmd)

    logger.info("Done with MultiQC...")


def main():
    parser = argparse.ArgumentParser(prog='ResultsSummaryQC',description="Program to summarize the results from RNA-seq data processing")
    required = parser.add_argument_group("Required Options")
    required.add_argument('-f','--folder',dest='folder',help="Enter the location of the folder containing the reads", metavar="\b",default="Na",required=True)
    parser.add_argument('-o', '--output', dest='output_dir', help="Output directory. Will be created if not exists.", default='', required=False)
    parser.add_argument('-v', '--verbose', dest='verbose', help="Verbosing output.", default=False, action='store_true', required=False)
    required.add_argument('-t','--type',dest='type',help="Enter the type of analysis you want to do (Kallisto=kallisto, Salmon=salmon) [default=kallisto]",choices=['kallisto', 'salmon', 'STAR', 'express'],required=False, default="kallisto")
    parser.add_argument('--prefix-to-clip', dest='prefix_to_clip', help="Prefix to clip from single file with counts.", default=None, required=False)
    parser.add_argument('--suffix-to-clip', dest='suffix_to_clip', help="Suffix to clip from single file with counts.", default=None, required=False)

    args = parser.parse_args()
    
    logger = logging.getLogger('Main')
    logger.setLevel(logging.DEBUG)
    stream = logging.StreamHandler()
    stream.setLevel(logging.DEBUG)
    formats = logging.Formatter('[%(asctime)s %(name)s %(levelname)s]: %(message)s')
    stream.setFormatter(formats)
    logger.addHandler(stream)
    
    reads =  os.listdir(args.folder)
    
    # Create output directory if exists:
    if (not os.path.isdir(args.output_dir)) and (args.output_dir != ""):
        mkdir_p(args.output_dir)



if __name__ == "__main__":
    main()
