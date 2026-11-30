############################
# BWA Aligner Rules
# Author: Antony Le Bechec
############################
# Release
MK_RELEASE=1.0.0
MK_DATE=29/11/2026

# Release note
# 25/07/20140.2b: add clipping step (".unclipped" on targets)
# 10/03/20150.9.1b: change genome reference location, in the file %.genome
# 29/09/2016-0.9.2b: Cleaning, PICARD new release picard.jar
# 13/04/2021-0.9.3.0: Cleaning, removing old BWA alignment release
# 23/05/2021-0.9.3.1: Remove samtools view step
# 12/05/2023-0.9.4.0: BWA MEM2
# 27/10/2025-0.9.4.1: Add checks for BWA2 MEM success
# 29/11/2026-1.0.0: Configure BWA MEM3



####################################
# BWA-MEM3 By Default (FROM FASTQ) #
####################################

## BWA MEM3 (Last powerful algorithm, including SW, HMM...)
## A lockfile is used to check BWA ressources. This is due to occasional BWA failures on some systems (e.g. memory issue).
## Add share memory management for BWA MEM3

# Options

# BWA MEM flags to set specific parameters (see BWA help)
BWAMEM3_SHARE_FLAGS?=-C -M --fast

# Add flag to post alignment samtools view to remove specific reads (e.g. secondary -F 0x100, supplementary -F 0x800)
BWAMEM3_SHARE_SAMTOOLS_FILTER_FLAG?=

# Memory management
# Use a minimum of 16 Go per BWA MEM process
# The calculation of MAX_CONCURRENT_ALIGNMENTS_BWAMEM is done to avoid overloading the system memory
BWAMEM3_SHARE_MIN_MEM?=24
MAX_CONCURRENT_ALIGNMENTS_BWAMEM3_SHARE?=$(shell if [ $(shell echo "$(MEMTOTAL_IN_GO)/$(BWAMEM3_SHARE_MIN_MEM)/$(NB_ALIGNERS)" | bc) -lt 1 ]; then echo 1; else echo "$(MEMTOTAL_IN_GO)/$(BWAMEM3_SHARE_MIN_MEM)/$(NB_ALIGNERS)" | bc; fi)

# Threads per BWA MEM3 process
THREADS_BWAMEM3_SHARE?=$(shell echo " if ($(MAX_CONCURRENT_ALIGNMENTS_BWAMEM3_SHARE)<$(NB_SAMPLE)) ($(THREADS)/$(MAX_CONCURRENT_ALIGNMENTS_BWAMEM3_SHARE)) else ($(THREADS)/$(NB_SAMPLE))" | bc)


# Rule
%.bwamem3_share$(POST_ALIGNMENT).bam: %.R1$(POST_SEQUENCING).fastq.gz %.R2$(POST_SEQUENCING).fastq.gz
	# List of FASTQs
	if (($$($(UNGZ) -c $*.R2.fastq.gz | head -n 1 | wc -l))); then \
		echo "$*.R1$(POST_SEQUENCING).fastq.gz $*.R2$(POST_SEQUENCING).fastq.gz" > $@.fastq_list; \
	else \
		echo "$*.R1$(POST_SEQUENCING).fastq.gz" > $@.fastq_list; \
	fi;
	# Share memory with bwamem3 shm tool
	$(PYTHON3) $(STARK_FOLDER_BIN)/concurrency.py launch \
		--cmd "$(BWA3) shm $(GENOME)" \
		--lockfile_prefix $$(echo $@ | xargs -0 dirname | xargs -0 dirname)/lockfile.load_bwamem3_share_genome. \
		--target $@ \
		--max_jobs 1;
	# Alignment
	$(PYTHON3) $(STARK_FOLDER_BIN)/concurrency.py launch \
		--cmd "$(BWA3) mem $(BWAMEM3_SHARE_FLAGS) -t $(THREADS_BY_ALIGNER) -R '@RG\tID:1\tPL:ILLUMINA\tPU:PU\tLB:001\tSM:$(*F)' $(GENOME) $$(cat $@.fastq_list) | $(SAMTOOLS) view $(BWAMEM3_SHARE_SAMTOOLS_FILTER_FLAG) -h --threads $(THREADS_SAMTOOLS) | $(SAMTOOLS) sort -l 1 -O BAM -o $@.tmp.bam -T $@.SAMTOOLS_PREFIX --threads $(THREADS_SAMTOOLS)" \
		--lockfile_prefix $$(echo $@ | xargs -0 dirname | xargs -0 dirname)/lockfile.bwamem3_share. \
		--target $@ \
		--max_jobs $(THREADS);
	# Create endppoint file to indicate that STAR alignment is done. This is used to manage the lockfile system and to ensure that the genome is unloaded from memory when all STAR alignments are done.
	touch $*.bwamem3_share.bam.tmp.done; 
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
	# Check if all BAM files are generated, if yes, unload BWAMEM3 genome from shared memory to free up memory for other processes. This is done to avoid keeping the BWAMEM3 genome in memory if all alignments are done, and to free up memory for other processes that may need it.
	if (( $$(ls $$(echo $(BAM) | tr " " "\n" | grep "bwamem3_share.bam$$" | sort -u | sed 's/bwamem3_share.bam$$/bwamem3_share.bam.tmp.done/gi') | wc -w) == $$(echo $$(echo $(BAM) | tr " " "\n" | grep "bwamem3_share.bam$$" | sort -u) | wc -w) )); then \
		echo "All BWAMEM3 BAM files are generated, unloading BWAMEM3 genome from shared memory..."; \
		$(BWA3) shm -d; \
		rm -rf $$(dirname $$(dirname $@))/*/*bwamem3_share.bam.tmp.done; \
	else \
		echo "Not all BWAMEM3 BAM files are generated yet, keeping BWAMEM3 genome in shared memory..."; \
	fi;


# Documentation
$(file >>$(RELEASE_INFOS),## ALIGNER bwamem3_share '$(MK_RELEASE)': BWA MEM3 generates an aligned BAM file from FASTQ file. Parameters BWAMEM3_FLAGS='$(BWAMEM3_FLAGS)', BWAMEM3_SHARE_SAMTOOLS_FILTER_FLAG='$(BWAMEM3_SHARE_SAMTOOLS_FILTER_FLAG)')
$(file >>$(PIPELINES_INFOS),ALIGNER:bwamem3_share:BWA MEM3 - Last powerful algorithm:BWAMEM3_FLAGS='$(BWAMEM3_FLAGS)', BWAMEM3_SHARE_SAMTOOLS_FILTER_FLAG='$(BWAMEM3_SHARE_SAMTOOLS_FILTER_FLAG)')
