#!/dscrhome/vv39/bin/bin/python2.7

import sys,os
import argparse
from os import listdir
import glob
from subprocess import call

kallisto_index = "/datacommons/henao/RNASeqResources/UsefulFiles/UpdatedReference/hg38/kallisto_index"
rnaseq_exec = "/dscrhome/iz12/Projects/rnaseq_pipeline_test/Rnaseq.py"
walk_dir = sys.argv[1]
out_dir = sys.argv[2]

#print('walk_dir = ' + walk_dir)

# If your current working directory may change during script execution, it's recommended to
# immediately convert program arguments to an absolute path. Then the variable root below will
# be an absolute path as well. Example:
# walk_dir = os.path.abspath(walk_dir)
#print('walk_dir (absolute) = ' + os.path.abspath(walk_dir))

for root, subdirs, files in os.walk(walk_dir):
    for filename in files:
        if "fastq" in filename :
            file_path = os.path.join(root, filename)
            # creating an output directory
            output_dir = out_dir + "/" + os.path.basename(root) + "/" + filename.split('.')[0]
            if not os.path.exists(output_dir):
                os.makedirs(output_dir)
            print "time python " + rnaseq_exec  + " -t F -r " + file_path + " --kindex " + kallisto_index + " --trim_poly_x" + " -o " + output_dir
 


#reads = os.listdir("../data/")
#
#seen = list()
#
#for read in reads:
#        name = read.split(".")[0]
#        sub_name = name.split("_")
#        name = sub_name[0]+"_"+sub_name[1]+"_"+sub_name[2]
#
#	## MODIFY PATH BELOW ##
#        if "fastq" in read and name not in seen:
#		#Running kallisto from pipeline
#		print "time /datacommons/henao/Projects/VaishTransition/Vaish/scripts/Rnaseq.py -t F -r1 data/"+name+"_1.fastq.gz -r2 data/"+name+"_2.fastq.gz --kindex /datacommons/henao/RNASeqResources/UsefulFiles/UpdatedReference/hg38/kallisto_index -o "+ name+"_K"	
#
#		#To only run kallisto and not the pipeline, use below line
#		##print "time kallisto quant -t 8 -i /datacommons/henao/RNASeqResources/UsefulFiles/UpdatedReference/hg38/kallisto_index -o /datacommons/henao/Projects/VaishTransition/Vaish/processing/"+name+"/kallisto /datacommons/henao/Projects/VaishTransition/Vaish/data/"+name+"_1.fastq.gz /datacommons/henao/Projects/VaishTransition/Vaish/data/"+name+"_2.fastq.gz" 
#		seen.append(name)

