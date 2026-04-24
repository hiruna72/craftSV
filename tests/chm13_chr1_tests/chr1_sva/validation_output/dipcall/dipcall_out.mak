ROOT=/install/dipcall-0.3/dipcall.kit
N_THREADS=8
MAPPER=minimap2
MM2_IDX=/data/hirsam/data_craftsv/T2Tchm13/chr1.fa
MM2_OPT=-xasm5 --cs -t$(N_THREADS)
REF_FA=/data/hirsam/data_craftsv/T2Tchm13/chr1.fa

all:dipcall_out.dip.bed dipcall_out.dip.vcf.gz

dipcall_out.hap1.paf.gz:sv_ref_h1.fa
	$(ROOT)/$(MAPPER) -c --paf-no-hit $(MM2_OPT) $(MM2_IDX) $< 2> $@.log | gzip > $@
dipcall_out.hap2.paf.gz:sv_ref_h2.fa
	$(ROOT)/$(MAPPER) -c --paf-no-hit $(MM2_OPT) $(MM2_IDX) $< 2> $@.log | gzip > $@

dipcall_out.hap1.sam.gz:sv_ref_h1.fa
	$(ROOT)/$(MAPPER) -a $(MM2_OPT) $(MM2_IDX) $< 2> $@.log | gzip > $@
dipcall_out.hap2.sam.gz:sv_ref_h2.fa
	$(ROOT)/$(MAPPER) -a $(MM2_OPT) $(MM2_IDX) $< 2> $@.log | gzip > $@

dipcall_out.hap1.bam:dipcall_out.hap1.sam.gz
	$(ROOT)/k8 $(ROOT)/dipcall-aux.js samflt $< | $(ROOT)/samtools sort -m4G --threads 4 -o $@ -
dipcall_out.hap2.bam:dipcall_out.hap2.sam.gz
	$(ROOT)/k8 $(ROOT)/dipcall-aux.js samflt $< | $(ROOT)/samtools sort -m4G --threads 4 -o $@ -

dipcall_out.pair.vcf.gz:dipcall_out.hap1.bam dipcall_out.hap2.bam
	$(ROOT)/htsbox pileup -q5 -evcf $(REF_FA) $^ | $(ROOT)/htsbox bgzip > $@
dipcall_out.dip.vcf.gz:dipcall_out.pair.vcf.gz
	$(ROOT)/k8 $(ROOT)/dipcall-aux.js vcfpair  $< | $(ROOT)/htsbox bgzip > $@

dipcall_out.hap1.var.gz:dipcall_out.hap1.paf.gz
	gzip -dc $< | sort -k6,6 -k8,8n | $(ROOT)/k8 $(ROOT)/paftools.js call - 2> $@.vst | gzip > $@
dipcall_out.hap2.var.gz:dipcall_out.hap2.paf.gz
	gzip -dc $< | sort -k6,6 -k8,8n | $(ROOT)/k8 $(ROOT)/paftools.js call - 2> $@.vst | gzip > $@
dipcall_out.hap1.bed:dipcall_out.hap1.var.gz
	gzip -dc $< | grep ^R | cut -f2- > $@
dipcall_out.hap2.bed:dipcall_out.hap2.var.gz
	gzip -dc $< | grep ^R | cut -f2- > $@
dipcall_out.dip.bed:dipcall_out.hap1.bed dipcall_out.hap2.bed
	$(ROOT)/bedtk isec -m $^ > $@
