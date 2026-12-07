############################
# NO ALIGNMENT Rules
# Author: Antony Le Bechec
############################
# Release
MK_RELEASE=1.1.0
MK_DATE=05/12/2026

# Release note
# 12/11/2026-1.0.0: Initial release with NO_ALIGNMENT and EMPTY_ALIGNMENT rules
# 05/12/2026-1.1.0: Updated release date and version for EMPTY_ALIGNMENT rules



###################
# EMPTY_ALIGNMENT #
###################


%.empty_alignment.bam: %.R1.fastq.gz %.R2.fastq.gz $(DICT)
	# Directly sort the DICT (as an empty SAM header) file without performing any alignment, but sorting it into a BAM file with the specified compression level
	@set -euo pipefail; \
	$(SAMTOOLS) sort $(DICT) -O BAM -@ $(THREADS_SAMTOOLS) -o "$@"


# Documentation
$(file >>$(RELEASE_INFOS),## ALIGNER empty_alignment '$(MK_RELEASE)': EMPTY_ALIGNMENT generates an empty BAM file. Parameters BAM_COMPRESSION='$(BAM_COMPRESSION)')
$(file >>$(PIPELINES_INFOS),ALIGNER:empty_alignment:EMPTY_ALIGNMENT - Generates empty BAM:BAM_COMPRESSION='$(BAM_COMPRESSION)')
