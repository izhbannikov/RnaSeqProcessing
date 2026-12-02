#!/usr/bin/python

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
from io import StringIO
import ntpath


def GeneratePDF(pre1,pre2,pre,read1,read2,read,out,logger):
	#Function to generate pdf report summary of all the stats
	logger.info("Generating PDF report of summary data")
	doc = Document()
	doc.packages.append(Package('geometry', options=['tmargin=1cm','lmargin=1cm','rmargin=1cm']))

	doc.preamble.append(Command('title', 'Combined Summary Report'))
	doc.append(NoEscape(r'\maketitle'))

	with doc.create(Section('Pre-Processing Data')):
		doc.append(italic("This section contains the input read data before processing."))

        with doc.create(Subsection('Base Quality Graph')):
		doc.append(italic("This graph shows an overview of the range of quality values across all bases at each position in the FastQ file."))
		if read == None:
			with doc.create(Figure(position='h!')) as pic:
                		pic.add_image("preFastqcMetrics/"+read1.split('/')[-1].split('.')[0]+"_fastqc/Images/per_base_quality.png", width='160px')
                		pic.add_caption(pre1.split('/')[-1].split('.')[0])
		
			with doc.create(Figure(position='h')) as pic2:
                        	pic2.add_image("preFastqcMetrics/"+read2.split('/')[-1].split('.')[0]+"_fastqc/Images/per_base_quality.png", width='160px')
                        	pic2.add_caption(pre2.split('/')[-1].split('.')[0])
		else:
			with doc.create(Figure(position='h')) as pic2:
                                pic2.add_image("preFastqcMetrics/"+read.split('/')[-1].split('.')[0]+"_fastqc/Images/per_base_quality.png", width='160px')
                                pic2.add_caption(pre.split('/')[-1].split('.')[0])

	with doc.create(Subsection('Per Base Sequence Content Graph')):
                doc.append(italic("This graph plots out the proportion of each base position in a file for which each of the four normal DNA bases has been called."))
                if read == None:
                        with doc.create(Figure(position='h!')) as pic:
                                pic.add_image("preFastqcMetrics/"+read1.split('/')[-1].split('.')[0]+"_fastqc/Images/per_base_sequence_content.png", width='160px')
                                pic.add_caption(pre1.split('/')[-1].split('.')[0])

                        with doc.create(Figure(position='h')) as pic2:
                                pic2.add_image("preFastqcMetrics/"+read2.split('/')[-1].split('.')[0]+"_fastqc/Images/per_base_sequence_content.png", width='160px')
                                pic2.add_caption(pre2.split('/')[-1].split('.')[0])
                else:
                        with doc.create(Figure(position='h')) as pic2:
                                pic2.add_image("preFastqcMetrics/"+read.split('/')[-1].split('.')[0]+"_fastqc/Images/per_base_sequence_content.png", width='160px')
                                pic2.add_caption(pre.split('/')[-1].split('.')[0])

	with doc.create(Subsection('Data Summary')):
		with doc.create(Itemize()) as itemize:
			if read == None:
				itemize.add_item(pre1.split('/')[-1].split('.')[0])
				with open(out+"/"+read1.split('/')[-1].split('.')[0]+"_preprocess_Summary.txt") as f:
					for line in f:
						doc.append(line)

				itemize.add_item(pre2.split('/')[-1].split('.')[0])
                        	with open(out+"/"+read2.split('/')[-1].split('.')[0]+"_preprocess_Summary.txt") as f:
                                	for line in f:
                                        	doc.append(line)
			else:
				itemize.add_item(pre.split('/')[-1].split('.')[0])
                                with open(out+"/"+read.split('/')[-1].split('.')[0]+"_preprocess_Summary.txt") as f:
                                        for line in f:
                                                doc.append(line)
	
	with doc.create(Section('Post-Processing Data')):
                doc.append("")

        with doc.create(Subsection('Base Quality Graph')):
		doc.append(italic("This graph shows an overview of the range of quality values across all bases at each position in the FastQ file."))
                if read == None:
			with doc.create(Figure(position='h!')) as pic3:
                        	pic3.add_image("postFastqcMetrics/"+read1.split('/')[-1].split('.')[0]+"_fastqc/Images/per_base_quality.png", width='160px')
                        	pic3.add_caption(pre1.split('/')[-1].split('.')[0])

                	with doc.create(Figure(position='h')) as pic4:
                        	pic4.add_image("postFastqcMetrics/"+read2.split('/')[-1].split('.')[0]+"_fastqc/Images/per_base_quality.png", width='160px')
                        	pic4.add_caption(pre2.split('/')[-1].split('.')[0])
		else:
			with doc.create(Figure(position='h')) as pic4:
                                pic4.add_image("postFastqcMetrics/"+read.split('/')[-1].split('.')[0]+"_fastqc/Images/per_base_quality.png", width='160px')
                                pic4.add_caption(pre.split('/')[-1].split('.')[0])
	
	with doc.create(Subsection('Per Base Sequence Content Graph')):
                doc.append(italic("This graph plots out the proportion of each base position in a file for which each of the four normal DNA bases has been called."))
                if read == None:
                        with doc.create(Figure(position='h!')) as pic:
                                pic.add_image("postFastqcMetrics/"+read1.split('/')[-1].split('.')[0]+"_fastqc/Images/per_base_sequence_content.png", width='160px')
                                pic.add_caption(pre1.split('/')[-1].split('.')[0])

                        with doc.create(Figure(position='h')) as pic2:
                                pic2.add_image("postFastqcMetrics/"+read2.split('/')[-1].split('.')[0]+"_fastqc/Images/per_base_sequence_content.png", width='160px')
                                pic2.add_caption(pre2.split('/')[-1].split('.')[0])
                else:
                        with doc.create(Figure(position='h')) as pic2:
                                pic2.add_image("postFastqcMetrics/"+read.split('/')[-1].split('.')[0]+"_fastqc/Images/per_base_sequence_content.png", width='160px')
                                pic2.add_caption(pre.split('/')[-1].split('.')[0])

        with doc.create(Subsection('Data Summary')):
		with doc.create(Itemize()) as itemize:
			if read == None:
                		itemize.add_item(pre1.split('/')[-1].split('.')[0])
                        	with open(out+"/"+read1.split('/')[-1].split('.')[0]+"_postprocess_Summary.txt") as f:
                                	for line in f:
                                        	doc.append(line)

                		itemize.add_item(pre2.split('/')[-1].split('.')[0])
                        	with open(out+"/"+read2.split('/')[-1].split('.')[0]+"_postprocess_Summary.txt") as f:
                                	for line in f:
                                        	doc.append(line)
			else:
				itemize.add_item(pre.split('/')[-1].split('.')[0])
                                with open(out+"/"+read.split('/')[-1].split('.')[0]+"_postprocess_Summary.txt") as f:
                                        for line in f:
                                                doc.append(line)

	if os.path.exists(out+"/PostMappingMetrics.txt"):
		with doc.create(Section('Post Mapping Data')):
			doc.append("")

		with doc.create(Subsection('Data Summary')):
			with open(out+"/PostMappingMetrics.txt") as f:
				for line in f:
					doc.append(line)
		
		if os.path.exists(out+"/"+out+".qual.heatmap.pdf"):
			cmd = "convert -density 150 "+out+"/"+out+".qual.heatmap.pdf -quality 90 "+out+"/"+out+".qual.heatmap.png"
			#cmd = "sips -s format png "+out+"/"+out+".qual.heatmap.pdf --out "+out+"/"+out+".qual.heatmap.png"
			os.system(cmd)
			
			cmd = "convert -density 150 "+out+"/"+out+".DupRate_plot.pdf -quality 90 "+out+"/"+out+".DupRate_plot.png"
			#cmd = "sips -s format png "+out+"/"+out+".DupRate_plot.pdf --out "+out+"/"+out+".Duprate_plot.png"
			os.system(cmd)

			with doc.create(Subsection('Visual Summary')):
				doc.append(italic("This graph shows an overview of the range of quality values across all bases at each position in the alignment file."))
				with doc.create(Figure(position='h!')) as pic:
					pic.add_image(out+".qual.heatmap.png", width='160px')
					pic.add_caption("Alignment Quality")

				doc.append(italic("This graph shows read duplication rate."))
				with doc.create(Figure(position='h')) as pic2:
					pic2.add_image(out+".DupRate_plot.png", width='160px')
					pic2.add_caption("Duplication Rate")
				with doc.create(Itemize()) as itemize:
					itemize.add_item(italic("Sequence based: reads with identical sequence are regarded as duplicated reads."))
					itemize.add_item(italic("Mapping based: reads mapped to the exactly same genomic location are regarded as duplicated reads."))
		
	else:
		logger.info("No Post Mapping Data available. The rest of the informtation can be accessed from 'Summary_Report.pdf'")	
	
	doc.generate_pdf(out+'/Summary_Report', clean=False)
	
