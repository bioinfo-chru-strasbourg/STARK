############################
# BWA Aligner Rules
# Author: Antony Le Bechec
############################
# Release
MK_RELEASE=0.9.4.1
MK_DATE=27/10/2025

# Release note
# 25/07/20140.2b: add clipping step (".unclipped" on targets)
# 10/03/20150.9.1b: change genome reference location, in the file %.genome
# 29/09/2016-0.9.2b: Cleaning, PICARD new release picard.jar
# 13/04/2021-0.9.3.0: Cleaning, removing old BWA alignment release
# 23/05/2021-0.9.3.1: Remove samtools view step
# 12/05/2023-0.9.4.0: BWA MEM2
# 27/10/2025-0.9.4.1: Add checks for BWA2 MEM success


####################################
# BWA-MEM2 By Default (FROM FASTQ) #
####################################

## BWA MEM2 (Last powerful algorithm, including SW, HMM...)
## A lockfile is used to check BWA ressources. This is due to occasional BWA failures on some systems (e.g. memory issue).

# Options

# BWA MEM flags to set specific parameters (see BWA help)
BWAMEM2_FLAGS?=-C -M 

# Add flag to post alignment samtools view to remove specific reads (e.g. secondary -F 0x100, supplementary -F 0x800)
BWAMEM2_SAMTOOLS_FILTER_FLAG?=

# Memory management
# Use a minimum of 16 Go per BWA MEM process
# The calculation of MAX_CONCURRENT_ALIGNMENTS_BWAMEM is done to avoid overloading the system memory
BWAMEM2_MIN_MEM?=16
MAX_CONCURRENT_ALIGNMENTS_BWAMEM2?=$(shell if [ $(shell echo "$(MEMTOTAL_IN_GO)/$(BWAMEM2_MIN_MEM)/$(NB_ALIGNERS)" | bc) -lt 1 ]; then echo 1; else echo "$(MEMTOTAL_IN_GO)/$(BWAMEM2_MIN_MEM)/$(NB_ALIGNERS)" | bc; fi)

# Threads per BWA MEM2 process
THREADS_BWAMEM2?=$(shell echo " if ($(MAX_CONCURRENT_ALIGNMENTS_BWAMEM2)<$(NB_SAMPLE)) ($(THREADS)/$(MAX_CONCURRENT_ALIGNMENTS_BWAMEM2)) else ($(THREADS)/$(NB_SAMPLE))" | bc)


# Rule
%.bwamem2$(POST_ALIGNMENT).bam: %.R1$(POST_SEQUENCING).fastq.gz %.R2$(POST_SEQUENCING).fastq.gz
	# List of FASTQs
	if (($$($(UNGZ) -c $*.R2.fastq.gz | head -n 1 | wc -l))); then \
		echo "$*.R1$(POST_SEQUENCING).fastq.gz $*.R2$(POST_SEQUENCING).fastq.gz" > $@.fastq_list; \
	else \
		echo "$*.R1$(POST_SEQUENCING).fastq.gz" > $@.fastq_list; \
	fi;
	# Alignment
	$(PYTHON3) $(STARK_FOLDER_BIN)/concurrency.py launch \
		--cmd "$(BWA2) mem $(BWAMEM2_FLAGS) -t $(THREADS_BWAMEM2) -R '@RG\tID:1\tPL:ILLUMINA\tPU:PU\tLB:001\tSM:$(*F)' $(GENOME) $$(cat $@.fastq_list) | $(SAMTOOLS) view $(BWAMEM2_SAMTOOLS_FILTER_FLAG) -h --threads $(THREADS_SAMTOOLS) | $(SAMTOOLS) sort -l 1 -O BAM -o $@.tmp.bam -T $@.SAMTOOLS_PREFIX --threads $(THREADS_SAMTOOLS)" \
		--lockfile_prefix $$(echo $@ | xargs -0 dirname | xargs -0 dirname)/lockfile.bwamem2. \
		--target $@ \
		--max_jobs $(MAX_CONCURRENT_ALIGNMENTS_BWAMEM2);
	# AddOrReplaceReadGroups
	if (($$($(SAMTOOLS) view $@.tmp.bam -H | grep "^@RG" -c))); then \
		echo "#[INFO] BAM $@.tmp with read group"; \
		mv $@.tmp.bam $@; \
	else \
		echo "#[INFO] BAM $@.tmp.bam without read group"; \
		$(JAVA) $(JAVA_FLAGS) -jar $(PICARD) AddOrReplaceReadGroups $(PICARD_FLAGS) -I $@.tmp.bam O=$@ -COMPRESSION_LEVEL 1 -RGSM $(*F); \
	fi;
	# Quick check the generated BAM file for validity
	$(SAMTOOLS) quickcheck -v "$@" || { status=$$?; rm -f "$@"; exit $$status; }
	# Clean
	-rm $@.tmp.bam $@.RG $@.fastq_list


# Documentation
$(file >>$(RELEASE_INFOS),## ALIGNER bwamem2 '$(MK_RELEASE)': BWA MEM2 generates an aligned BAM file from FASTQ file. Parameters BWAMEM2_FLAGS='$(BWAMEM2_FLAGS)', BWAMEM2_SAMTOOLS_FILTER_FLAG='$(BWAMEM2_SAMTOOLS_FILTER_FLAG)')
$(file >>$(PIPELINES_INFOS),ALIGNER:bwamem2:BWA MEM2 - Last powerful algorithm:BWAMEM2_FLAGS='$(BWAMEM2_FLAGS)', BWAMEM2_SAMTOOLS_FILTER_FLAG='$(BWAMEM2_SAMTOOLS_FILTER_FLAG)')
