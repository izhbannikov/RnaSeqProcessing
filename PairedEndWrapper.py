#!/Users/vv39/anaconda2/bin/python #change path as necessary to run python

#This is a wrapper script for rnaseq.py to run runseq.py for all the paired ended samples in a directory

import sys,os
import argparse
import logging
from os import listdir
import glob
from subprocess import call

from pylatex import Document, Section, Subsection, Tabular, Math, TikZ, Axis, \
    Plot, Figure, Package, Matrix, Command, Itemize, SubFigure
from pylatex.utils import italic, NoEscape

def main():
	parser = argparse.ArgumentParser(prog='rnaseq',description="Program to help run RNA-seq Analysis")
        required = parser.add_argument_group("Required Options")
	
	required.add_argument('-t','--type',dest='type',help="Enter the type of analysis you want to do (F=Fast, S=Slow, N=Novel) [default=F]",choices=['F','S','N'],required=True, default="F")
        required.add_argument('-f','--folder',dest='folder',help="Enter the location of the folder containing the reads", metavar="\b",default="Na",required=True)
	required.add_argument('-i','--index',dest='index',help="Enter the location of the index file for the run u choose",default="Na",required=True)

	parser.add_argument('-g','--gtf',dest='gtf',help="Enter the location of the gtf file", default='Na')
	parser.add_argument('-m','--ribo',dest='ribo',help="Enter the location of the ribosomal file", default='Na')
	args = parser.parse_args()

	logger = logging.getLogger('Main')
        logger.setLevel(logging.DEBUG)
        stream = logging.StreamHandler()
        stream.setLevel(logging.DEBUG)
        formats = logging.Formatter('[%(asctime)s %(name)s %(levelname)s]: %(message)s')
        stream.setFormatter(formats)
        logger.addHandler(stream)
	
	if not os.path.exists(args.index):
		logger.error("The index file is not readable")
		sys.exit()

	reads =  os.listdir(args.folder)	
	extension = ''	
	
	#Running the pipeline
	for read in reads:
		logger.info("Processing "+read+" ...")
		out = read.split('/')[-1].split('_')[0]	
		print glob.glob(args.folder+"/"+out+"*")
		read1 =  glob.glob(args.folder+"/"+out+"*")[0]
		read2 =  glob.glob(args.folder+"/"+out+"*")[1]
		print read1,read2

		if args.type == "F" and not os.path.exists(out+"_Kallisto"):
			call(["time","./rnaseq.py","-t","F","-r1",read1,"-r2",read2,"--kindex",args.index,"-l","54","-s","10","-o",out+"_Kallisto"])
			logger.info("Ouputs written into "+out+"_Kallisto")
			extension = "_Kallisto"

		elif args.type == "S" and not os.path.exists(out+"_Bowtie2"):
			extra = ''
			if args.ribo != 'Na':
				extra = "-m "+args.ribo
			call(["time","./rnaseq.py","-t","S","-r1",read1,"-r2",read2,"--bindex",args.index,"-o",out+"_Bowtie2",extra])
			logger.info("Ouputs written into "+out+"_Bowtie2")
			extension = "_Bowtie2"

		elif args.type == "N" and not os.path.exists(out+"_TopHat"):
			extra = '' 
			if args.gtf != 'Na':
				extra = "-g "+args.gtf
			if args.ribo != 'Na':
				extra = extra+" -m "+args.ribo
			call(["time","./rnaseq.py","-t","N","-r1",read1,"-r2",read2,"--bowindex",args.index,"-o",out+"_TopHat",extra])
			extension = "_TopHat"

		else:
			logger.info("Going to next read...")
		
if __name__ == "__main__":
        main()
