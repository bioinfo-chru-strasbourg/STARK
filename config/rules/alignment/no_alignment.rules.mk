############################
# NO ALIGNMENT Rules
# Author: Antony Le Bechec
############################
# Release
MK_RELEASE=1.1.0
MK_DATE=05/12/2026

# Release note
# 12/11/2026-1.0.0: Initial release with NO_ALIGNMENT and EMPTY_ALIGNMENT rules
# 05/12/2026-1.1.0: Updated release date and version for NO_ALIGNMENT rules



################
# NO_ALIGNMENT #
################


%.no_alignment.bam: %.R1.fastq.gz %.R2.fastq.gz $(DICT)
	@set -euo pipefail; \
	if [ -n "$*" ] && [ -s "$*.R2.fastq.gz" ]; then \
		$(SAMTOOLS) import \
			-1 "$*.R1.fastq.gz" \
			-2 "$*.R2.fastq.gz" \
			-T '*' \
			-@ $(THREADS_SAMTOOLS) \
			-O "BAM,level=1" \
		| $(SAMTOOLS) reheader -P "$(DICT)" - | $(SAMTOOLS) sort -O BAM,level=$(BAM_COMPRESSION) -@ $(THREADS_SAMTOOLS) -o "$@"; \
	else \
		$(SAMTOOLS) import \
			-1 "$*.R1.fastq.gz" \
			-T '*' \
			-@ $(THREADS_SAMTOOLS) \
			-O "BAM,level=1" \
		| $(SAMTOOLS) reheader -P "$(DICT)" - | $(SAMTOOLS) sort -O BAM,level=$(BAM_COMPRESSION) -@ $(THREADS_SAMTOOLS) -o "$@"; \
	fi;


# Documentation
$(file >>$(RELEASE_INFOS),## ALIGNER no_alignment '$(MK_RELEASE)': NO_ALIGNMENT generates a BAM file without performing any alignment. Parameters BAM_COMPRESSION='$(BAM_COMPRESSION)')
$(file >>$(PIPELINES_INFOS),ALIGNER:no_alignment:NO_ALIGNMENT - Generates BAM without alignment:BAM_COMPRESSION='$(BAM_COMPRESSION)')
