#!/usr/bin/python

"""
Correct the reference (remove version number)
"""

import gzip

with gzip.open('/Users/iz12/Downloads/Homo_sapiens.GRCh38.cdna.all.fa_corrected.gz', 'wt') as fout:
    with gzip.open('/Users/iz12/Downloads/Homo_sapiens.GRCh38.cdna.all.fa.gz','r') as fin:
        for line in fin:
            if line[0] == ">":
                l = (line.split(' ')[0]).split('.')[0] + '\r\n'
            else :
                l = line
            fout.write( l )
    fin.close()
fout.close()
        