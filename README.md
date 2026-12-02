# A pipeline for RNA-seq and other data processing tasks (such as variant calling)

Last updated: 2020-07-13

## Checklist for before running

### Scripts
* Pipeline source directory: ```RnaSeqProcessing``` (on cluster: ```Projects/RnaSeqProcessing```). 
* Scripts that must be in the work directory:
    * ```writeSlurm.py```: that writes the commands to run the pipeline for each sample. The user  has to modify it according to his/her needs.
    * ```submit.sh```: Script that can be submitted to ```slurm``` to run the pipeline.

### Files
These files required for adapter trimming and mapping/annotation:
#### Adapter file if trimming with ```Trimmomatic```.
Example: ```RNASeqResources/Homo_sapiens/adapters```
#### References, annotations and indexes
##### References
###### Genome 
 * ENSEMBL: ```RNASeqResources/References/genome/hg38/ensembl/Homo_sapiens.GRCh38.dna.primary_assembly.fa```
###### Transcriptome 
* ENSEMBL: ```RNASeqResources/References/transcriptome/ensembl/Homo_sapiens.GRCh38.cdna.all.fa```
* UCSC: ```RNASeqResources/References/transcriptome/UCSC/hg38/refMrna.fa```
#### Annotations 
##### Genome
* ENSEMBL: ```RNASeqResources/References/Annotation/Ensembl/Homo_sapiens.GRCh38.96.gtf```
* UCSC: ```RNASeqResources/References/Annotation/UCSC/```

#### Indexes
##### Genome
* Bowtie2 (ENSEMBL): ```RNASeqResources/References/genome/bowtie2_index/hg38/ensembl/```
* STAR (ENSEMBL): ```RNASeqResources/References/genome/STAR_index/```
##### Transcriptome
###### Kallisto: 
* ENSEMBL: ```RNASeqResources/References/transcriptome/kallisto_index/Ensembl/Homo_sapiens.GRCh38.cdna.all```
* UCSC: ```RNASeqResources/References/transcriptome/kallisto_index/UCSC/kallisto_index21_hg38_ucsc.idx```
###### Bowtie2:
* ENSEMBL: ```RNASeqResources/References/transcriptome/bowtie2_index/hg38/Ensembl/```
* UCSC: ```RNASeqResources/References/transcriptome/bowtie2_index/hg38/UCSC/``` 

### Make sure everything is in your path or type:
*  ```module load FastQC/0.11.5```
* ```module load Python/2.7.11```
* ```module load Trimmomatic/0.38```
* ```module load Bowtie2/2.3.3.1```

### Optional: add ```express```, ```kallisto```, ```salmon``` to your path:
* In your ```~/.bash_profile``` add the line: ```export PATH=\$PATH:RNASeqResources/bin```. Save and exit file
* In terminal type: source ```~/.bash_profile```

## Single Sample Usage
### Fast mode (```Kallisto``` + ```fastp```)
Use ```-t F``` and provide ```-kindex <path kallisto reference file>```
#### Examples
##### Single-end reads
You also have to provide an average fragment length: ```-l <value>``` and S.D. of the average fragment length: ```-s <value>```. This is not required for paired-end reads.

```time python Projects/RnaSeqProcessing/Rnaseq.py -t F -r read.fastq.gz --kindex RNASeqResources/References/transcriptome/kallisto_index/Ensembl/Homo_sapiens.GRCh38.cdna.all --trim_poly_g --trim_poly_x -l 232 -s 103 -o . --cleaning-tool fastp --kboost 100 --cleanup --threads 2 2>run.out```

##### Paired-end reads
```time python Projects/RnaSeqProcessing/Rnaseq.py -t F -r1 read1.fastq.gz -r2 read2.fastq.gz --kindex RNASeqResources/References/transcriptome/kallisto_index/Ensembl/Homo_sapiens.GRCh38.cdna.all --trim_poly_g --trim_poly_x -o . --cleaning-tool fastp --kboost 100 --cleanup --threads 2 2>run.out```

### Slow mode (```Bowtie2``` + ```eXpress```): NOT ADVISED TO USE
Use ```-t S```, provide Bowtie-2 transcriptome index: ```--bindex RNASeqResources/References/bowtie2_index/hg38/Ensembl/Homo_sapiens.GRCh38.cdna.all```, a reference: ```--bref RNASeqResources/References/transcriptome/ensembl/Homo_sapiens.GRCh38.cdna.all.fa``` and a strand type: ```--strand f-stranded``` (can be ```f-stranded```, ```r-stranded```, ```fr-stranded```, ```rf-stranded```).

#### Examples
##### Single-end reads
```time python Projects/RnaSeqProcessing/Rnaseq.py -t S -r read.fastq.gz --bindex RNASeqResources/References/bowtie2_index/hg38/Ensembl/Homo_sapiens.GRCh38.cdna.all --bref RNASeqResources/References/transcriptome/ensembl/Homo_sapiens.GRCh38.cdna.all.fa --strand f-stranded --trim_poly_g --trim_poly_x -o . --threads 2 2>run.out --cleanup```
##### Paired-end reads
TODO

### Slow mode (```Bowtie2``` + ```featureCounts```)
Use ```-t NV```, provide Bowtie2 genome index: ```--bindex <directory index path>``` a GTF annotation file: ```--gtf <path to the file>```.

#### Examples
##### Single-end reads
```time python Projects/RnaSeqProcessing/Rnaseq.py -t NV -r read.fastq.gz --bindex RNASeqResources/References/genome/bowtie2_index/hg38/ensembl/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz --gtf RNASeqResources/References/Annotation/Ensembl/Homo_sapiens.GRCh38.96.gtf.gz --isStrandSpecific 1 --GTFfeatureType transcript --GTFattrType gene_id --trim_poly_g --trim_poly_x -o . --threads 2 2>run.out --cleanup```

##### Paired-end reads
TODO

### STAR
Use ```-t STAR``` and provide ```--genomeDir <path>``` to the STAR index.

#### Examples:
##### Single-end reads
```time python Projects/RnaSeqProcessing/Rnaseq.py -t STAR -r read.fastq.gz --genomeDir RNASeqResources/References/genome/STAR_index -o . --cleaning-tool fastp --cleanup --threads 2 2>run.out```
##### Paired-end reads
```time python Projects/RnaSeqProcessing/Rnaseq.py -t STAR -r1 read1.fastq.gz -r2 read2.fastq.gz --genomeDir RNASeqResources/References/genome/STAR_index -o . --cleaning-tool fastp --cleanup --threads 2 2>run.out```

## Main steps to run on cluster
1. Move all the fastq files into a folder called ```data``` or whatever you name it. 
2. Write a script to generate the command line prompt to run ```RnaSeqProcessing/Rnaseq.py``` for every sample in the data folder. By default ```writeSlurm.py``` is provided as an example script.
3. Always remember to link the right adapter file depending in single end mode or paired end mode
 * ```TruSeq2``` is for GAII machines and TruSeq3 is for HiSeq and MiSeq
 * ```--adapter <file to adapter>``` can change the adapter file in the ```Rnaseq.py```
 * SE: ```RNASeqResources/Homo_sapiens/adapters/TruSeq3-SE.fa```
 * PE: ```RNASeqResources/Homo_sapiens/adapters/TruSeq3-PE.fa```
4. Run the script in step2 and store it in a text file.
#### Example
   ```
   module load Python/2.7.11
   chmod +x writeSlurm.py
   python writeSlurm.py > slurm.txt
   ```
5. Write a bash script to batch run the code in ```slurm.txt```. Example: ```RnaSeqProcessing/submit.sh```
6. **Always remember to check the file path in slurm.txt to make sure it is pointing to the right place before you submit it**
7. **Assemble all the script in the main project folder and run it from there only**
8. Suggested work directory structure:
    * RnaSeqProcessing
    * * Rnaseq.py
    * * writeSlurm.py
    * * submit.sh
    * * Other pipeline files
    * slurm.txt
    * data/
    * processed/
    * scripts/

9. Submit the job to queue: ```./submit.sh slurm.txt```

10.  Wait till all the jobs are run
    * How to check what is in queue: ```squeue -u <userid>```
11.  Organize the folder (up to you)
    * Put all the folders under a new folder called ```processed```: ```mkdir processing```
    * Move all .out files to a new folder called ```logs```
    * Put all the other scripts in a folder called ```scripts```
11.  Aggregate the counts from each folder in processing using a script ```mergecounts.py``` (this is only a sample script. This file will need to be tricked according to folder name and what counts you need). That example ```RnaSeqProcessing/mergecounts.py``` has several modes depending on the tools used. Examples
* Kallisto: ```python Projects/RnaSeqProcessing/mergecounts.py -t kallisto -f processed_data -v -o .```
* Salmon: ```python Projects/RnaSeqProcessing/mergecounts.py -t salmon -f processed_data -v -o .```
* STAR: ```python Projects/RnaSeqProcessing/mergecounts.py -t STAR -f processed_data -v -o .```
* featureCounts: ```python Projects/RnaSeqProcessing/mergecounts.py -t featureCounts -f processed_data -v -o .```
* eXpress: ```python Projects/RnaSeqProcessing/mergecounts.py -t express -f processed_data -v -o .```
12. File is ready for analysis

## Submission of jobs
Sometime there are too many files in queue and it might take a while to process. CAGPM has reserved nodes for this reason. But only 4 samples can be run at a time using this. I usually divide the sample and run 1/4th of them in the reserved nodes and rest in the common cluster. If the common cluster samples finish, I move runs from cagpm to common and vice versa.
* Running a job in cagpm
* -   ```sbatch -p cagpm <rest of the command>```
* Moving job from common to cagpm
* -   ```scontrol update job <job_number> Partition=cagpm Account=cagpm```
* Moving job from cagpm to common
* - ```scontrol update job <job_number> Partition=common```

## Things needed for analysis
1. Transposed count matrix produced
2. Annotation files (whole genome or transcriptome).

## Usage and list of options

```Rnaseq.py [-h] -t {F,S,N,FO,salmon,NV,STAR} {--kindex,--bowindex,--salmon_index, --genomeDir} [-r1] [-r2] [-r] -o```

Required options:
* ```-t``` - Type of analysis: F-fast (Kallisto), salmon (Salmon), S-slow (Bowtie2+eXpress), STAR (STAR), NV (Bowtie2+featureCounts).
* ```-r1 <path>``` - Read one (paired-end mode)
* ```-r2 <path>``` - Read two (paired-end mode)
* ```-r <path>``` - Read one (single-end mode)
* ```-o <path>``` - Output directory
* ```--kindex <path>``` - Enter the ```kallisto``` index to be used for quantification for ```F``` mode.
* ```--bowindex <path>``` - Enter the bowtie index
* ```--salmon_index <path>``` - Salmon index to be used for quantification.
* ```--genomeDir <path>``` - path to the STAR index.

Kallisto options:
* ```--kkmer kmer-size(int)``` - Specify the kmer length to be used [Default = 31] (```Kallisto```)
* ```--kboost num(int)``` - Specify the number of bootstraps to perform [Default = 0] (```Kallisto```)
* ```-l <value(int)>``` - Average fragment length (```Kallisto```)
* ```-s <value(int)>``` - S.D. of fragment length (```Kallisto```) 
* ```--kbias``` - Correct for rNA-seq bias (```Kallisto```)
* ```--kfr-stranded``` - Strand specific reads, first read forward (```Kallisto```)
* ```--krf-stranded```- Strand specific reads, first read reverse (```Kallisto```)
* ```--kpseudobam``` - Generate pseudo-bam file (```Kallisto```) 

Salmon options:
* ```--salmon_libtype <value(string)>``` - Library type for Salmon, default='A'.

STAR options:
* ```--genomeDir``` - path to the STAR index.

eXpress options:
* ```--bref <path to file>``` - FASTA reference file for eXpress
* ```--libtype {fr-unstranded,fr-firststrand,fr-secondstrand,Na}``` - Specify the library type
* ```-g <path to file>``` - Enter the GTF file to be used for annotations

fastp specific options:
* ```--fastp_thread number <value (int)>``` - Number of threads for ```fastp```
* ```-a <string value>``` - Adapter sequence for read 1 or single-end read for ```fastp```
* ```--adapter_sequence_r2``` - Adapter sequence for read 2 or single-end read for ```fastp```
* ```--detect_adapter_for_pe``` - Automatically detect adapter in paired-end mode for ```fastp```
* ```--trim_poly_g``` - Trim poly-G tails
* ```--poly_g_min_len <int value>``` - Minimum length for poly-G tails
* ```--trim_poly_x``` - Trim poly-X (A/T) tails
* ```--poly_x_min_len``` - Minimum length for poly-X tails

Trimmomatic specific options
* ```--leading <quality(int)>``` - Specify the minimum quality to keep a base towards the start of the sequence [Default = 5] (```Trimmomatic```)
* ```--trailing <quality(int)>``` - Specify the minimum quality to keep a base towards the end of the sequence [Default = 5] (```Trimmomatic```)
* ```--headcrop length(int)``` - Specify the number of bases to remove, from the start of the read [Default = 0] (```Trimmomatic```)
* ```--minlen <value(int)>``` - Minimum read length to keep (```Trimmomatic```)
* ```--window size(int)``` - Window size for quality trimming (```Trimmomatic```)
* ```--quality <value(int)>``` - Specify the average quality required [Default = 0] (```Trimmomatic```)
* ```--adapter <path to adapter file>``` - Path to the adapter file (```Trimmomatic```)
* ```--kref <path to file>``` - Path to ```Kallisto``` reference. Enter the fasta file to be used to construct index.

rRNA filtering options
* ```--filter-rrna``` - Turn ON rRNA filtering. Default: OFF.
* ```--bowtie2-rrna-index``` - Path to ```Bowtie2``` rRNA index
* ```--bowtie2-sam``` - Output SAM file during rRNA filtering stage with ```Bowtie2```

featureCounts specific options:
* ```--gtf``` - GTF annotation file to be used for naive counting with featureCounts. This option is required in ```NV``` mode.
* ```--isStrandSpecific``` - Strand for ```featureCounts``` tool. Default: 0
* ```--GTFattrType``` - Specify the attribute type used to group features (eg. exons) into meta-features (eg. genes) when GTF annotation is provided. Default: gene_id

Other options
* ```--skippre``` - Use this option if you want to skip pre processing steps [Default=False]
* ```--qc-type <value>``` - Quality control software: ```seqkit``` (default) or ```fastqc```
* ```--threads <number(int)>``` - Number of threads
* ```--cleaning_tool {trimmomatic,fastp}``` - Cleaning tool used. Default: ```fastp```.
* ````--cleanup```` - remove temporary files after the work done.
* ```-v``` - Version
* ```-h``` - Pring help and exit


## Variant calling pipeline

*****************
    Description
*****************

pipeline.py - for RNA-seq and other sequencing data processing tasks

Pipeline stages:

QC + cleaning (FastQC + fastp) ---> alignment (BWA or bowtie2) ---> convering SAM to BAM (samtools) ---> sorting BAM file (samtools) ---> indexing sorted BAM file (samtools)

*****************
    How to use
*****************

Load modules:

module load BWA/0.7.17 
module load Bowtie2/2.3.5.1
module load samtools/1.9
module load FastQC/0.11.7


###  BWA + samtools mode

```
python Projects/VariantCalling/pipeline.py \
-t varcall \
-r1 r1.fastq.gz -r2 r2.fastq.gz \
--bindex RNASeqResources/References/genome/bwa_index/hg38/ensembl/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz \
--aligner-type bwa \
-o test1 --cleanup  
```

where: 
```Projects/VariantCalling/pipeline.py``` - path to pipeline
```-t varcall``` - type of analysis, in this case it is variant calling
```-r1 r1.fastq.gz, -r2 r2.fastq.gz``` - read 1, read 2
```--bindex RNASeqResources/References/genome/bwa_index/hg38/ensembl/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz``` - path to BWA index prefix
```--aligner-type bwa``` - bwa mode (default if not specified)
```-o test1``` - output directory (test1 in this case)
```--cleanup``` - clean temporary files

By default, BWA is set to "mem". You can specify another algorithm by using algo flag: --algo <algorithm>. Example: --algo bwasw 

For single-end reads use -r. Example:

```python Projects/VariantCalling/pipeline.py -t varcall -r r1.fastq.gz --bindex RNASeqResources/References/genome/bwa_index/hg38/ensembl/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz -o test1 --cleanup```

### Bowtie2 + samtools mode

```python Projects/VariantCalling/pipeline.py \
-t varcall \
-r1 r1.fastq.gz -r2 r2.fastq.gz \
--bindex RNASeqResources/References/genome/bowtie2_index/hg38/ensembl/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz \
--aligner-type bowtie2 \
 -o test1 \
--cleanup
```

where:
```--bindex RNASeqResources/References/genome/bowtie2_index/hg38/ensembl/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz``` - path to bowtie2 index prefix
```--aligner-type bowtie2``` - specifies bowtie2 mode

By default, bowtie2 set to very-sensitive-local. You can specify other type of alignment by alternating bowalgo flag: --bowalgo <alignment type>. Example: --bowalgo very-sensitive


### Output

Output files are located in the output folder specified by -o:

- sample.sorted.bam - sorted BAM file (command "samtools sort")
- sample.sorted.bai - index for sorted BAM file (command "samtools index")


## TODO
* Add description of summary file.
