#!/usr/bin/python

import sys,os
from os import listdir


walk_dir = sys.argv[1]
out_dir = sys.argv[2]

out = open("paths.csv", "w")
out.write("raw,output.dir,sample\n")

for root, subdirs, files in os.walk(walk_dir):
    for filename in files:
        if "fastq" in filename :
            file_path = os.path.join(root, filename)
            output_dir = out_dir + "/" + os.path.basename(root) + "/" + filename.split('.')[0]
            sample = filename.split('_')[0]
            cmd = []
            cmd.append( file_path )
            cmd.append( output_dir )
            cmd.append( sample )
            
            out.write(','.join(map(str,cmd)))
            out.write('\n')

