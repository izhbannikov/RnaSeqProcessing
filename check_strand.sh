#!/usr/bin/bash

#SBATCH -J check_strand
#SBATCH -o check_strand.out
#SBATCH -e check_strand.err
#SBATCH --mem 30G
#SBATCH -p common,cagpm


/datacommons/henao/staff/iz12/Software/salmon-latest_linux_x86_64/bin/salmon quant \
--index /datacommons/henao/RNASeqResources/References/transcriptome/salmon_index/salmon_index21_GRCh38_ensembl/salmon_index21_GRCh38_ensembl.idx \
--libType A \
--output . \
-1 <put your sample R1 here, ex: /datacommons/henao/Projects/2019_Sepsis_Tanzania/RNASeq/Burke_7088/DU16-02S0004057_S170_L004_R1_001.fastq.gz> \
-2 <put your sample R2 here, ex:/datacommons/henao/Projects/2019_Sepsis_Tanzania/RNASeq/Burke_7088/DU16-02S0004057_S170_L004_R2_001.fastq.gz>

