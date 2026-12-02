#!/usr/bin/python

import sys,os
import argparse
import logging
import json
import errno

import ResultsSummaryQC
import utils


def mkdir_p(path):
    try:
        os.makedirs(path)
    except OSError as exc:  # Python >2.5
        if exc.errno == errno.EEXIST and os.path.isdir(path):
            pass
        else:
            raise

def ParseKallistoJson(fname) :
    """This function parses Json file given by Kallisto and 
    returns the input fastq file."""
    with open(fname,'r') as f:
        data=json.load(f)
    
    # Looking for ".fastq" with 'call' item
    # This should be an input file, but not always!
    splitted = data['call'].split('/')
    for s in splitted :
        if '.fastq' in s :
            return s
 
    
def ParseJson(fname) :
    """This function parses Json file given and returns its content."""
    with open(fname,'r') as f:
        data=json.load(f)
    return data

    
def writePath(handle, sampleID, path):
    handle.write(sampleID)
    handle.write('\t')
    handle.write(path)
    handle.write('\n')
    

def CollectSalmonCounts(folders, output_dir, logger, verbose) :
    tpmFilename = os.path.join(output_dir, 'SalmonTPMFileT.txt')
    estFilename = os.path.join(output_dir, 'SalmonEstCountFileT.txt')
    
    filepaths = os.path.join(output_dir, 'filepaths.csv')
    cout_filepaths = open(filepaths, 'w')
    cout_filepaths.close()
    
    cnt = 0 # Counter
    header = False # Indicates if the header is written
    
    for root, subdirs, files in os.walk(folders):
        for filename in files:
            if "quant.sf" in filename :
                file_path = os.path.join(root, filename)
                if verbose :
                    print( "Processing file:", file_path )
                if header == False :
                    # Writing header
                    with open(file_path,'r') as f:
                        # Writing header for Kallisto counts and TPM
                        cout_counts = open(estFilename, 'w')
                        cout_tpm = open(tpmFilename, 'w')
                        for line in f:
                            word = line.strip().split()
                            name = word[0]
                            # Counts
                            cout_counts.write(name)
                            cout_counts.write(' ')
                            # TPM
                            cout_tpm.write(name)
                            cout_tpm.write(' ')
                            
                        cout_counts.write('\n')
                        cout_tpm.write('\n')
                        cout_counts.close()
                        cout_tpm.close()
                        
                    header = True # HEader written
                # Writing the rest of the file
                with open(file_path,'r') as f:
                    # Getting sample ID
                    sampleID = ParseJson(os.path.join(root, "cmd_info.json"))['output'].split('/')[-3]
                    # Writing counts
                    cout_counts = open(estFilename,'a')
                    cout_counts.write(sampleID)
                    cout_counts.write(' ')
                    # Writing TPMs
                    cout_tpm = open(tpmFilename,'a')
                    cout_tpm.write(sampleID)
                    cout_tpm.write(' ')
                    for line in f:
                        word = line.strip().split()
                        # Writing counts
                        count = word[4]
                        cout_counts.write(str(count))
                        cout_counts.write(' ')
                        # Writing TPMs
                        tpm = word[3]
                        cout_tpm.write(str(tpm))
                        cout_tpm.write(' ')
                    
                    cout_counts.write('\n')
                    cout_counts.close()
                    cout_tpm.write('\n')
                    cout_tpm.close()
                    
                    cout_filepaths = open(filepaths, 'a')
                    writePath(cout_filepaths, sampleID, root)
                    cout_filepaths.close()
                
                cnt+=1
    if verbose :
        print( "Total number of files merged:", cnt )



def CollectKallCounts(folders, output_dir, logger, verbose) :
    tpmFilename = os.path.join(output_dir, 'KallistoTPMFileT.txt')
    kallistoFilename = os.path.join(output_dir, 'KallistoEstCountFileT.txt')
    
    sleuthFilename = os.path.join(output_dir, 'Sleuth.csv')
    cout_sleuth = open(sleuthFilename, 'w')
    cout_sleuth.close()
    
    cnt = 0 # Counter
    header = False # Indicates if the header is written
    
    for root, subdirs, files in os.walk(folders):
        for filename in files:
            if "abundance.tsv" in filename :
                file_path = os.path.join(root, filename)
                if verbose :
                    print( "Processing file:", file_path )
                if header == False :
                    # Writing header
                    with open(file_path,'r') as f:
                        # Writing header for Kallisto counts and TPM
                        cout_counts = open(kallistoFilename, 'w')
                        cout_tpm = open(tpmFilename, 'w')
                        for line in f:
                            word = line.strip().split()
                            name = word[0]
                            # Counts
                            cout_counts.write(name)
                            cout_counts.write(' ')
                            # TPM
                            cout_tpm.write(name)
                            cout_tpm.write(' ')
                            
                        cout_counts.write('\n')
                        cout_tpm.write('\n')
                        cout_counts.close()
                        cout_tpm.close()
                        
                    header = True # HEader written
                # Writing the rest of the file
                with open(file_path,'r') as f:
                    # Getting sample ID
                    #sampleID = ParseKallistoJson(os.path.join(root, "run_info.json")).split("_")[0]
                    sampleID = ParseJson(os.path.join(root, "run_info.json"))['call'].split(' ')[-1].split('/')[-1]
                    # Writing counts
                    cout_counts = open(kallistoFilename,'a')
                    cout_counts.write(sampleID)
                    cout_counts.write(' ')
                    # Writing TPMs
                    cout_tpm = open(tpmFilename,'a')
                    cout_tpm.write(sampleID)
                    cout_tpm.write(' ')
                    for line in f:
                        word = line.strip().split()
                        # Writing counts
                        count = word[3]
                        cout_counts.write(str(count))
                        cout_counts.write(' ')
                        # Writing TPMs
                        tpm = word[4]
                        cout_tpm.write(str(tpm))
                        cout_tpm.write(' ')
                    
                    cout_counts.write('\n')
                    cout_counts.close()
                    cout_tpm.write('\n')
                    cout_tpm.close()
                    
                    cout_sleuth = open(sleuthFilename, 'a')
                    writePath(cout_sleuth, sampleID, root)
                    cout_sleuth.close()
                
                cnt+=1
    if verbose :
        print( "Total number of files merged:", cnt )



def CollectExpressCounts(args, logger) :
    output_filename = os.path.join(args.output_dir, 'ExpressEffCountFileT.csv')
    cnt = 0 # Counter - to track how many files were processed
    genes = dict() # transcript IDs
    samples = dict() # SampleID Path Processed
    
    # Adding names
    for root, subdirs, files in os.walk(args.folder):
        for filename in files:
            if "rnaseq.json" in filename:
                print( filename, root )
                sample = parseParameterFile(root, args)
                #sample = os.path.basename(root)
                if sample not in samples:
                    samples[sample] = []
                    samples[sample].append(os.path.dirname(os.path.join(root, filename)))
                    samples[sample].append('No')
        
        for filename in files:
            if "results.xprs" in filename :
                sample = parseParameterFile(os.path.dirname(root), args)
                #sample = os.path.basename(os.path.dirname(root))
                file_path = os.path.join(root, filename)
                if args.verbose :
                    print( "Processing file:", file_path )
                # Getting header
                with open(file_path,'r') as f:
                    next(f) # skip the first line
                    for line in f:
                        words = line.strip().split('\t')
                        name = words[1].strip()
                        if name not in genes:
                            genes[name] = dict()
                            genes[name][sample] = 0
    
    
    # Adding counts
    for root, subdirs, files in os.walk(args.folder):
        for filename in files:
            if "results.xprs" in filename :
                sample = parseParameterFile(os.path.dirname(root), args)
                #sample = os.path.basename(os.path.dirname(root))
                file_path = os.path.join(root, filename)
                if args.verbose :
                    print( "Processing file:", file_path )
                # Getting counts
                with open(file_path,'r') as f:
                    next(f) # skip 
                    for line in f:
                        words = line.strip().split('\t')
                        name = words[1].strip()
                        if sample in genes[name]:
                            # Effective counts: https://pachterlab.github.io/eXpress/faq.html
                            genes[name][sample] = genes[name][sample] + float(words[7].strip()) # Counts will be summed up for identical samples
                        else :
                            # Effective counts: https://pachterlab.github.io/eXpress/faq.html
                            genes[name][sample] = float(words[7].strip())
                if sample in samples:
                    samples[sample][1] = 'Yes'
                        
    
    ## -----------Writing output---------------- #
    counts = open(output_filename,'w')
    # Writing header
    counts.write('target_id')
    for v in genes[genes.keys()[0]].keys():
        counts.write(',')
        counts.write("\""+v+"\"")
    counts.write('\n')
    # Writing rows
    for k in genes.keys() :
        counts.write("\""+k+"\"")
        for kk in genes[k].keys():
            counts.write(',')
            counts.write(str(genes[k][kk]))
        
        counts.write('\n')
    counts.close()  
    
    # Writing statistics of processed samples
    samples_processed = os.path.join(args.output_dir, 'samples_processed.csv')
    with open(samples_processed, 'w') as f:
        f.write('SampleID,Path,Processed\n')
        for k in samples.keys():
            f.write(k + ',' + ','.join(samples[k]))
            f.write('\n')
    f.close()
    
    # Failed samples
    failed = os.path.join(args.output_dir, 'failed.csv')
    with open(failed, 'w') as f:
        f.write('SampleID,Path,Processed\n')
        for k in samples.keys():
            if samples[k][1] == "No":
                f.write(k + ',' + ','.join(samples[k]))
                f.write('\n')
    f.close()
    
    ## -----------End of writing output---------------- #   




def CollectTCounts(folder,reads,logger):
        first = 1
        cout = open('TotalCountFileT.txt',"w")
        cout.close()
        for read in reads:
                #print read
                cmd = "sort -k2 "+ folder+"/"+read+"/express/results.xprs > "+ folder+"/"+read+"/results.xprs.sorted"
                #print cmd
                os.system(cmd)
                if first == 1:
                        first = 100
                        with open(folder+"/"+read+"/results.xprs.sorted",'r') as f:
                                cout = open('TotalCountFileT.txt','a')
                                for line in f:
                                        word = line.strip().split()
                                        name = word[1]
                                        cout.write(name)
                                        cout.write(' ')
                                cout.write('\n')
                                cout.close()
                        

                with open(folder+"/"+read+"/results.xprs.sorted",'r') as f:
                        cout = open('TotalCountFileT.txt','a')
                        cout.write(read.split("_")[0])
                        cout.write(' ')
                        for line in f:
                                word = line.strip().split()
                                count = word[4]
                                cout.write(str(count))
                                cout.write(' ')
                        cout.write('\n')
                        cout.close()

def CollectUCounts(folder,reads,logger):
        first = 1
        cout = open('UniqueCountFileT.txt',"w")
        cout.close()
        for read in reads:
                #print read
                cmd = "sort -k2 "+ folder+"/"+read+"/express/results.xprs > "+ folder+"/"+read+"/results.xprs.sorted"
        	#print cmd
                if first == 1:
                        first = 100
                        with open(folder+"/"+read+"/results.xprs.sorted",'r') as f:
                                cout = open('UniqueCountFileT.txt','a')
                                for line in f:
                                        word = line.strip().split()
                                        name = word[1]
                                        cout.write(name)
                                        cout.write(' ')
                                cout.write('\n')
                                cout.close()


                with open(folder+"/"+read+"/results.xprs.sorted",'r') as f:
                        cout = open('UniqueCountFileT.txt','a')
                        cout.write(read.split("_")[0])
                        cout.write(' ')
                        for line in f:
                                word = line.strip().split()
                                count = word[5]
                                cout.write(str(count))
                                cout.write(' ')
                        cout.write('\n')
                        cout.close()

def CollectEstCounts(folder,reads,logger):
    first = 1
    cout = open('EstCountFileT.txt',"w")
    cout.close()
    for read in reads:
        cmd = "sort -k2 "+ folder+"/"+read+"/express/results.xprs > "+ folder+"/"+read+"/results.xprs.sorted"
        if first == 1:
            first = 100
            with open(folder+"/"+read+"/express/results.xprs.sorted",'r') as f:
                                cout = open('EstCountFileT.txt','a')
                                for line in f:
                                        word = line.strip().split()
                                        name = word[1]
                                        cout.write(name)
                                        cout.write(' ')
                                cout.write('\n')
                                cout.close()
        
            with open(folder+"/"+read+"/express/results.xprs.sorted",'r') as f:
                        cout = open('EstCountFileT.txt','a')
                        cout.write(read.split("_")[0])
                        cout.write(' ')
                        for line in f:
                                word = line.strip().split()
                                count = word[6]
                                cout.write(str(count))
                                cout.write(' ')
                        cout.write('\n')
                        cout.close()

def CollectEffCounts(folder,reads,logger):
    first = 1
    cout = open('EffCountFileT.txt',"w")
    cout.close()
    for read in reads:
        cmd = "sort -k2 "+ folder+"/"+read+"/express/results.xprs > "+ folder+"/"+read+"/express/results.xprs.sorted"
        os.system(cmd)
        if first == 1 and read != "DU1704S0019817":
            first = 100
            with open(folder+"/"+read+"/express/results.xprs.sorted",'r') as f:
                cout = open('EffCountFileT.txt','a')
                for line in f:
                    word = line.strip().split()
                    name = word[1]
                    cout.write(name)
                    cout.write(' ')
                cout.write('\n')
                cout.close()

        if read != "DU1704S0019817":
            with open(folder+"/"+read+"/express/results.xprs.sorted",'r') as f:
                cout = open('EffCountFileT.txt','a')
                cout.write(read.split("_")[0])
                cout.write(' ')
                for line in f:
                    word = line.strip().split()
                    count = word[7]
                    cout.write(str(count))
                    cout.write(' ')
                cout.write('\n')
                cout.close()
                        	
def CollectFeatureCountsCounts(args, logger) :
    estFilename = os.path.join(args.output_dir, 'featureCountsCounts.csv')
    
    sleuthFilename = os.path.join(args.output_dir, 'Sleuth.csv')
    cout_sleuth = open(sleuthFilename, 'w')
    
    failedSamples = os.path.join(args.output_dir, 'failed.csv')
    cout_failed = open(failedSamples, 'w')
    
    cnt = 0 # Counter
    header = False # Indicates if the header is written
    
    est_counts = dict() # estimated counts
    
    # Adding names
    sample = ""
    failed = True
    for root, subdirs, files in os.walk(args.folder):
        if "rnaseq.json" in files:
            sample = ParseJson(os.path.join(root, "rnaseq.json"))['out'].split('/')[-1]
            sample = utils.remove_prefix(sample.split('.')[0], args.prefix_to_clip)
            sample = utils.remove_suffix(sample, args.suffix_to_clip)
        
        for filename in files:
            if filename == "featureCounts.txt":
                file_path = os.path.join(root, filename)
                writePath(cout_sleuth, sample, root)
                # Getting header
                with open(file_path,'r') as f:
                    next(f) # skip the first line
                    next(f) # skip the second line
                    for line in f:
                        words = line.strip().split('\t')
                        name = words[0].strip()
                        if name not in est_counts:
                            est_counts[name] = dict()
                            est_counts[name][sample] = '0'
                failed = False
        if failed == True and "rnaseq.json" in files:
            cout_failed.write(sample + "\n")
                   
    # Adding counts
    sample = ""
    for root, subdirs, files in os.walk(args.folder):
        if "rnaseq.json" in files:
            sample = ParseJson(os.path.join(root, "rnaseq.json"))['out'].split('/')[-1]
            sample = utils.remove_prefix(sample.split('.')[0], args.prefix_to_clip)
            sample = utils.remove_suffix(sample, args.suffix_to_clip)
        for filename in files:
            if filename == "featureCounts.txt":
                file_path = os.path.join(root, filename)
                if args.verbose :
                    print( "Processing file:", file_path )
                # Getting counts
                with open(file_path,'r') as f:
                    next(f) # skip the first line
                    next(f) # skip the second line
                    for line in f:
                        words = line.strip().split('\t')
                        name = words[0].strip()
                        if sample in est_counts[name]:
                            est_counts[name][sample] = str(float(est_counts[name][sample]) + float(words[6].strip())) # Counts will be summed up for identical samples
                        else :
                            est_counts[name][sample] = words[6].strip()
                            
                cnt+=1
    
    
    ## -----------Writing output---------------- #
    counts = open(estFilename,'w')
    # Writing header
    counts.write('target_id')
    
    for v in est_counts[est_counts.keys()[0]].keys():
        counts.write(',')
        counts.write("\""+v+"\"")
    counts.write('\n')
    # Writing rows
    for k in est_counts.keys() :
        counts.write("\""+k+"\"")
        for kk in est_counts[k].keys():
            counts.write(',')
            counts.write(est_counts[k][kk])
        
        counts.write('\n')
    counts.close()  
    cout_sleuth.close()
    cout_failed.close()
    ## -----------End of writing output---------------- #
    
    if args.verbose :
        print( "Total number of files merged:", cnt )

def CollectKallCounts2(args, logger) :
    """ Collect counts from Kallisto output """
    
    output_filename = os.path.join(args.output_dir, 'KallistoEstCountFileT.csv')
    cnt = 0 # Counter - to track how many files were processed
    genes = dict() # transcript IDs
    samples = dict() # SampleID Path Processed
    
    # Adding names
    for root, subdirs, files in os.walk(args.folder):
        for filename in files:
            if "rnaseq.json" in filename:
                sample = parseParameterFile(root, args)
                if sample not in samples:
                    samples[sample] = []
                    samples[sample].append(os.path.dirname(os.path.join(root, filename)))
                    samples[sample].append('No')
                    
        for filename in files:
            if "abundance.tsv" in filename :
                sample = os.path.join(root, filename)
                sample = os.path.basename(os.path.dirname(os.path.dirname(sample)))
                sample = utils.clip_string(sample, args)
                file_path = os.path.join(root, filename)
                if args.verbose :
                    print( "Processing file:", file_path )
                # Getting header
                with open(file_path,'r') as f:
                    next(f) # skip the first line
                    for line in f:
                        words = line.strip().split()
                        name = words[0]
                        if name not in genes:
                            genes[name] = dict()
                            genes[name][sample] = 0
                        
    # Adding counts
    for root, subdirs, files in os.walk(args.folder):
        for filename in files:
            if "abundance.tsv" in filename :
                sample = os.path.join(root, filename)
                sample = os.path.basename(os.path.dirname(os.path.dirname(sample)))
                sample = utils.clip_string(sample, args)
                file_path = os.path.join(root, filename)
                if args.verbose :
                    print( "Processing file:", file_path )
                # Getting counts
                with open(file_path,'r') as f:
                    next(f) # skip 
                    for line in f:
                        words = line.strip().split('\t')
                        name = words[0].strip()
                        if sample in genes[name]:
                            genes[name][sample] = genes[name][sample] + float(words[3].strip()) # Counts will be summed up for identical samples
                        else :
                            genes[name][sample] = float(words[3].strip())
                if sample in samples:
                    samples[sample][1] = 'Yes'
        
        
            #if "abundance.tsv" in filename :
            #    sample = ParseJson(os.path.join(root, "run_info.json"))['call'].split(' ')[-1].split('/')[-1]
            #    sample = clip_string(sample, args)
            #    file_path = os.path.join(root, filename)
            #    if args.verbose :
            #        print "Processing file:", file_path
            #    # Getting counts
            #    with open(file_path,'r') as f:
            #        next(f) # skip the first line
            #        for line in f:
            #            words = line.strip().split()
            #            name = words[0].strip()
            #            if sample in genes[name]:
            #                genes[name][sample] = genes[name][sample] + float(words[3].strip()) # Counts will be summed up for identical samples
            #            else :
            #                genes[name][sample] = float(words[3].strip())
            #    if sample in samples:
            #        samples[sample][1] = 'Yes'
                        
    
    ## -----------Writing output---------------- #
    counts = open(output_filename,'w')
    # Writing header
    counts.write('target_id')
    for v in genes[genes.keys()[0]].keys():
        counts.write(',')
        counts.write("\""+v+"\"")
    counts.write('\n')
    # Writing rows
    for k in genes.keys() :
        counts.write("\""+k+"\"")
        for kk in genes[k].keys():
            counts.write(',')
            counts.write(str(genes[k][kk]))
        
        counts.write('\n')
    counts.close()  
    
    # Writing statistics of processed samples
    samples_processed = os.path.join(args.output_dir, 'samples_processed.csv')
    with open(samples_processed, 'w') as f:
        f.write('SampleID,Path,Processed\n')
        for k in samples.keys():
            f.write(k + ',' + ','.join(samples[k]))
            f.write('\n')
    f.close()
    
    # Failed samples
    failed = os.path.join(args.output_dir, 'failed.csv')
    with open(failed, 'w') as f:
        f.write('SampleID,Path,Processed\n')
        for k in samples.keys():
            if samples[k][1] == "No":
                f.write(k + ',' + ','.join(samples[k]))
                f.write('\n')
    f.close()
    
    ## -----------End of writing output---------------- #


def parseParameterFile(root, args) :
    sample = ""
    if ParseJson(os.path.join(root, "rnaseq.json"))['read'] != None :
        sample = ParseJson(os.path.join(root, "rnaseq.json"))['read'].split(' ')[-1].split('/')[-1]
    else :
        sample = ParseJson(os.path.join(root, "rnaseq.json"))['read1'].split(' ')[-1].split('/')[-1]
    
    if args.prefix_to_clip != None:
        sample = utils.remove_symbols_upto(sample.split('.')[0], args.prefix_to_clip)
    if args.suffix_to_clip != None:
        sample = utils.remove_suffix_from(sample, args.suffix_to_clip).strip('_')
    return sample

def CollectSTARCounts(args, logger) :
    """ Collect counts from STAR output """
    
    output_filename = os.path.join(args.output_dir, 'STAREstCountFileT.csv')
    cnt = 0 # Counter - to track how many files were processed
    genes = dict() # transcript IDs
    
    samples = dict() # SampleID Path Processed
    
    read_index = args.star_column_index # default index in ReadsPerGene.out.tab
    if read_index == None :
        read_index = 2
    
    # Adding names
    for root, subdirs, files in os.walk(args.folder):
        for filename in files:
            if "rnaseq.json" in filename:
                sample = parseParameterFile(root, args)
                if sample not in samples:
                    samples[sample] = dict()
                    samples[sample][os.path.dirname(os.path.join(root, filename))] = "No"
                else :
                    samples[sample][os.path.dirname(os.path.join(root, filename))] = "No"
        
        for filename in files:
            if "ReadsPerGene.out.tab" in filename :
                sample = parseParameterFile(root, args)
                file_path = os.path.join(root, filename)
                if args.verbose :
                    print( "Processing file:", file_path )
                
                # Getting header: determine appropriate read_index
                f = open(file_path, 'r')
                lines = f.readlines()
                line = lines[2]
                splitted = line.strip().split('\t')
                
                #if long(splitted[2]) < long(splitted[3]):
                #    read_index = 2
                #else :
                #    read_index = 3
                #
                #if read_index == None:
                #    read_index = 2
                
                with open(file_path,'r') as f:
                    next(f) # skip the first line
                    next(f) # skip the second line
                    next(f) # skip the third line
                    next(f) # skip the fourth line
                    for line in f:
                        words = line.strip().split('\t')
                        name = words[0]
                        if name not in genes:
                            genes[name] = dict()
                            genes[name][sample] = 0
                        
    # Adding counts
    for root, subdirs, files in os.walk(args.folder):
        for filename in files:
            if "ReadsPerGene.out.tab" in filename :
                sample = parseParameterFile(root, args)
                file_path = os.path.join(root, filename)
                if args.verbose :
                    print( "Processing file:", file_path )
                # Getting counts
                with open(file_path,'r') as f:
                    next(f) # skip 
                    next(f) # skip 
                    next(f) # skip 
                    next(f) # skip 
                    for line in f:
                        words = line.strip().split('\t')
                        name = words[0].strip()
                        if sample in genes[name]:
                            genes[name][sample] = genes[name][sample] + float(words[read_index].strip()) # Counts will be summed up for identical samples
                        else :
                            genes[name][sample] = float(words[read_index].strip())
                if sample in samples:
                    samples[sample][os.path.dirname(os.path.join(root, filename))] = 'Yes'
                        
    
    ## -----------Writing output---------------- #
    counts = open(output_filename,'w')
    # Writing header
    counts.write('target_id')
    for v in genes[list(genes.keys())[0]].keys():
        counts.write(',')
        counts.write("\""+v+"\"")
    counts.write('\n')
    # Writing rows
    for k in genes.keys() :
        counts.write("\""+k+"\"")
        for kk in genes[k].keys():
            counts.write(',')
            counts.write(str(genes[k][kk]))
        
        counts.write('\n')
    counts.close()  
    
    # Writing statistics of processed samples
    samples_processed = os.path.join(args.output_dir, 'samples_processed.csv')
    with open(samples_processed, 'w') as f:
        f.write('SampleID,Path,Processed\n')
        for k in samples.keys():
            s = samples[k]
            for kk in s.keys(): # path
                f.write(k + ',' + kk + ',' + s[kk])
                f.write('\n')
    f.close()
    
    # Failed samples
    failed = os.path.join(args.output_dir, 'failed.csv')
    with open(failed, 'w') as f:
        f.write('SampleID,Path,Processed\n')
        for k in samples.keys():
            s = samples[k]
            for kk in s.keys():
                if s[kk] == "No":
                    f.write(k + ',' + kk + ',' + s[kk])
                    f.write('\n')
    f.close()
    
    ## -----------End of writing output---------------- #                           	

def main():
    parser = argparse.ArgumentParser(prog='rnaseq',description="Program to collect counts from RNA-seq Analysis")
    required = parser.add_argument_group("Required Options")
    required.add_argument('-f','--folder',dest='folder',help="Enter the location of the folder containing the reads", metavar="\b",default="Na",required=True)
    parser.add_argument('--prefix-to-clip', dest='prefix_to_clip', help="Prefix to clip from single file with counts.", default=None, required=False)
    parser.add_argument('--suffix-to-clip', dest='suffix_to_clip', help="Suffix to clip from single file with counts.", default='', required=False)
    parser.add_argument('-o', '--output', dest='output_dir', help="Output directory. Will be created if not exists.", default='', required=False)
    parser.add_argument('--star-column-index', dest='star_column_index', help="Index in ReadsPerGene.out.tab (STAR mode)", type=int, default=2, required=False)
    parser.add_argument('-v', '--verbose', dest='verbose', help="Verbosing output.", default=False, action='store_true', required=False)
    parser.add_argument('--make-sum-stat', dest='make_sum_stat', help="Make summary statistics for samples.", default=False, action='store_true', required=False)
    required.add_argument('-t','--type',dest='type',help="Enter the type of analysis you want to do (Kallisto=kallisto, Salmon=salmon, STAR=STAR) [default=kallisto]",choices=['kallisto', 'salmon', 'express', 'featureCounts', 'STAR'],required=False, default="kallisto")
    parser.add_argument('--multiqc', dest='multiqc', help="Allows for MultiQC after processing.", default=True, required=False, action='store_true')
    parser.add_argument('--multiqc_config', dest='multiqc_config', help="Multiqc configuration file.", default=None, required=False)
    #parser.add_argument('--multiqc_input_dir', dest='multiqc_input_dir', help="Multiqc input directory.", default=None, required=True)

    args = parser.parse_args()
    
    logger = logging.getLogger('Main')
    logger.setLevel(logging.DEBUG)
    stream = logging.StreamHandler()
    stream.setLevel(logging.DEBUG)
    formats = logging.Formatter('[%(asctime)s %(name)s %(levelname)s]: %(message)s')
    stream.setFormatter(formats)
    logger.addHandler(stream)
    
    reads =  os.listdir(args.folder)  
    print( reads )
    
    # Create output directory if exists:
    if (not os.path.isdir(args.output_dir)) and (args.output_dir != ""):
        mkdir_p(args.output_dir)
        
	
    ## For express uncomment below lines
    #CollectEffCounts(args.folder,reads,logger)
    
    if args.type == "kallisto" :
        CollectKallCounts2(args, logger)
    elif args.type == "salmon" :
        CollectSalmonCounts(args.folder, args.output_dir, logger, args.verbose)
    elif args.type == "express" :
        CollectExpressCounts(args, logger)
    elif args.type == "featureCounts" :
        CollectFeatureCountsCounts(args, logger)
    elif args.type == "STAR" :
        CollectSTARCounts(args, logger)
    
    if args.make_sum_stat == True :
        # Make summary statistics
        if args.type == "kallisto":
            ResultsSummaryQC.SummarizeDataQC2(args, logger)
        else :
            #ResultsSummaryQC.SummarizeDataQC(args, logger)
            ResultsSummaryQC.SummarizeDataQC2(args, logger)

    if args.multiqc == True:
        ResultsSummaryQC.multiqc(args, logger)
    
    print( "Done." )


if __name__ == "__main__":
    main()
