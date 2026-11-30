############################
# MarkDuplicates Rules
# Author: PACHCHEK Sinthuja and SARAROLS Pauline
############################
# Release
MK_RELEASE=1.1.0
MK_DATE=27/11/2026

## Release note
# 25/07/2014: DEV into PROD. Creation V0.9. Splitting clipping. Option file from BED file. Checking Option file empty. Merge resulting SAM
# 19/01/2022: Changing UMI options
# 12/11/2026: Add MARKDUPLICATES_FLAGS for MarkDuplicates configuration
# 27/11/2026: Change from PICARD to GATK MarkDuplicates


##################
# MarkDuplicates #
##################

# Barcode tag
BARCODE_TAG?=
BARCODE_TAG_FLAG?=$(shell if [ "$(BARCODE_TAG)" != "" ]; then echo "--BARCODE_TAG $(BARCODE_TAG)"; fi;)
UMI_TYPE?=
UMI_TYPE_FLAG?=$(shell if [ "$(UMI_TYPE)" == "duplex" ]; then echo "--DUPLEX_UMI True"; fi;)

# Flags
MARKDUPLICATES_FLAGS?= \
	$(BARCODE_TAG_FLAG) \
	$(UMI_TYPE_FLAG) \
	$(PICARD_MARKDUP_OPTICAL_DEDUP)


# Rule markDuplicates
# Mark duplicates with GATK4 MarkDuplicates
%.bam: %.markduplicates.bam %.markduplicates.bam.bai
	@mkdir -p $(@D)
	@mkdir -p $<.metrics
	@echo "MarkDuplicates: $<"
	$(JAVA) $(JAVA_FLAGS_GATK) \
		-Dsamjdk.compression_level=1 \
		-jar $(GATK) MarkDuplicates \
		--INPUT $< \
		--OUTPUT $@ \
		--METRICS_FILE $<.metrics/$(*F).markDuplicates.metrics \
		--COMPRESSION_LEVEL 1 \
		--VALIDATION_STRINGENCY SILENT \
		--TMP_DIR $(TMP_FOLDER_TMP) \
		$(MARKDUPLICATES_FLAGS) \
		1>$<.metrics/$(*F).markDuplicates.metrics.log \
		2>$<.metrics/$(*F).markDuplicates.metrics.err \
	|| { \
		echo "ERROR: GATK MarkDuplicates failed for $<"; \
		rm -f $@; \
		exit_1; \
	}
	@echo "MarkDuplicates completed: $@"
	@rm -f $*.markduplicates.bam $*.markduplicates.bam.bai


# Documentation
$(file >>$(RELEASE_INFOS),## POST_ALIGNMENT markduplicates '$(MK_RELEASE)': Mark duplicated reads in BAM with GATK MarkDuplicates. Parameters MARKDUPLICATES_FLAGS='$(MARKDUPLICATES_FLAGS)')
$(file >>$(PIPELINES_INFOS),POST_ALIGNMENT:markduplicates:Mark duplicated reads in BAM with GATK MarkDuplicates:MARKDUPLICATES_FLAGS='$(MARKDUPLICATES_FLAGS)')
