
nextflow.enable.dsl=2

include { fromSamplesheet } from 'plugin/nf-validation'

// Include local subworkflows
include { FASTQ_QC_PRE_MAPPING } from '../subworkflows/local/fastq_qc_pre_mapping/main.nf'

include { FASTQ_ALIGN } from '../subworkflows/local/fastq_align/main.nf'
include { BAM_MERGE_LANES } from '../subworkflows/local/bam_merge_lanes/main.nf'
include { BAM_MARKDUPLICATES } from '../subworkflows/local/bam_markduplicates/main.nf'
include { BAM_QC_POST_MAPPING } from '../subworkflows/local/bam_qc_post_mapping/main.nf'
include { BAM_FINGERPRINT } from '../subworkflows/local/bam_fingerprint/main.nf'
include { BAM_CONVERT_TO_CRAM } from '../subworkflows/local/bam_convert_to_cram/main.nf'
include { CRAM_CONVERT_TO_BAM } from '../subworkflows/local/cram_convert_to_bam/main.nf'
include { BAM_TELOMERES } from '../subworkflows/local/bam_telomeres/main.nf'
include { QCREPORT } from '../modules/local/qcreport/main.nf'
include { GVCF_CALLABLE_LOCI } from '../subworkflows/local/gvcf_callable_loci/main.nf'

include { BAM_GERMLINE_SHORT_VARIANT_DISCOVERY } from '../subworkflows/local/bam_germline_short_variant_discovery/main.nf'
include { BAM_GERMLINE_COPY_NUMBER_DISCOVERY } from '../subworkflows/local/bam_germline_copy_number_discovery/main.nf'
include { BAM_GERMLINE_STRUCTURAL_VARIANT_DISCOVERY } from '../subworkflows/local/bam_germline_structural_variant_discovery/main.nf'



include { VCF_GERMLINE_SHORT_VARIANT_FILTRATION } from '../subworkflows/local/vcf_germline_short_variant_filtration/main.nf'
include { VCF_GERMLINE_REGENOTYPING } from '../subworkflows/local/vcf_germline_regenotyping/main.nf'
include { regenotypingShardCount; regenotypingIntervalsPerShard } from '../subworkflows/local/vcf_germline_regenotyping/shards.nf'
include { VCF_STRATIFICATION_ANNOTATION } from '../subworkflows/local/vcf_stratification_annotation/main.nf'
include { VCF_GNOMAD_ANNOTATION } from '../subworkflows/local/vcf_gnomad_annotation/main.nf'
include { VCF_SHORT_VARIANT_ANNOTATION } from '../subworkflows/local/vcf_short_variant_annotation/main.nf'
include { VCF_STRUCTURAL_VARIANT_FILTRATION } from '../subworkflows/local/vcf_structural_variant_filtration/main.nf'

include { VCF_GERMLINE_SHORT_VARIANT_SOMATIC_FILTRATION } from '../subworkflows/local/vcf_germline_short_variant_somatic_filtration/main.nf'

include { BAM_HLA_TYPE_CALLING } from '../subworkflows/local/bam_hla_type_calling/main.nf'

// Include nf-core modules
include { GATK4_SPLITINTERVALS as GATK4_SPLITINTERVALS_DISCOVERY } from '../modules/nf-core/gatk4/splitintervals/main'
include { GATK4_SPLITINTERVALS as GATK4_SPLITINTERVALS_REGENOTYPING } from '../modules/nf-core/gatk4/splitintervals/main'
include { SAMTOOLS_INDEX as SAMTOOLS_INDEX_ALIGNED } from '../modules/nf-core/samtools/index/main'
include { CUSTOM_DUMPSOFTWAREVERSIONS } from '../modules/nf-core/custom/dumpsoftwareversions/main.nf'

workflow ASAP {

    // Start-up checks for run.config files written for an earlier version
    // A tool selector that is still a list (the old tools.config style, e.g. tool = ["GATK4spark"]) would otherwise
    // fail later with an obscure "toLowerCase() on ArrayList" error. Selectors are single strings now.
    def stale_tool_lists = params.findAll{ key, value -> value instanceof Map && value.containsKey('tool') && value.tool instanceof List }.keySet()
    if ( stale_tool_lists ) {
        error "params.${stale_tool_lists.join(', params.')}: `tool` must be a single string now (e.g. tool = \"GATK4spark\"), not a list - update this run.config (see configs/tools.config)"
    }
    // The gcp profile fills gcp_project / gcp_network from gcloud and the GCE metadata server without checking
    // the exit status of those commands; an empty result would otherwise fail late and obscurely in Google Batch.
    if ( workflow.profile.tokenize(',').contains('gcp') && ( !params.gcp_project || !params.gcp_network ) ) {
        error "gcp profile: could not determine params.gcp_project (`gcloud config get-value project`) and/or params.gcp_network (GCE metadata server, only reachable from a GCP VM) - check gcloud login and where Nextflow is launched"
    }
    if ( params.genomes[params.genome].containsKey('interval_list') ) {
        error "genomes.${params.genome}.interval_list no longer exists: use interval_list_discovery (scatter shards for BQSR + HaplotypeCaller), interval_list_regenotyping (stage 3, re-genotyping) (see configs/genomic_resources.config)"
    }
    // Resource keys renamed in v1.1.0 to fix typos (bsqr -> bqsr, vsqr -> vqsr): an old override would be ignored silently
    def renamed_keys = [ known_sites_bsqr: 'known_sites_bqsr', known_vsqr_snp: 'known_vqsr_snp', known_vsqr_indel: 'known_vqsr_indel' ]
        .findAll{ old_key, new_key -> params.genomes[params.genome].containsKey(old_key) }
    if ( renamed_keys ) {
        error "genomes.${params.genome}: renamed resource key(s) still set in this run.config: " + renamed_keys.collect{ old_key, new_key -> "${old_key} -> ${new_key}" }.join(', ')
    }
    if ( params.run.bam_germline_short_variant_discovery && params.run.vcf_germline_regenotyping ) {
        error "params.run.bam_germline_short_variant_discovery and params.run.vcf_germline_regenotyping are both true: Discovery (BAM to VCF and gVCFs) and Re-genotyping (gVCFs to a cohort VCF at curated positions) are separate runs, each with its own run.config and samplesheet"
    }

    // Genome resources: the keys of a stage are required only when the stage is on, so a genome that has only some resources (mm39) works for the
    // stages it covers and stops here, with a clear message, when a stage needs a human-only resource.
    def genome_keys = [
        [ 'run.bam_fingerprint',                          params.run.bam_fingerprint,                          [ 'haplotype', 'gatk_fingerprint_vcf' ] ],
        [ 'bam_germline_short_variant_discovery.vqsr',    params.run.bam_germline_short_variant_discovery && params.bam_germline_short_variant_discovery.vqsr, [ 'known_vqsr_snp', 'known_vqsr_indel' ] ],
        [ 'run.vcf_stratification_annotation',            params.run.vcf_stratification_annotation,            [ 'stratification_sets' ] ],
        [ 'run.vcf_gnomad_annotation',                    params.run.vcf_gnomad_annotation,                    [ 'gnomad_common' ] ],
        [ 'run.bam_germline_copy_number_discovery',       params.run.bam_germline_copy_number_discovery,       [ 'freec_chr_files', 'freec_mappability', 'freec_len' ] ],
        [ 'run.bam_germline_structural_variant_discovery', params.run.bam_germline_structural_variant_discovery, [ 'gridss_blacklist', 'gridss_properties', 'gridss_repeatmaskerbed', 'gridss_viralreference', 'bwa' ] ],
        [ 'run.bam_hla_type_calling',                     params.run.bam_hla_type_calling,                     [ 'lilac_dir', 'lilac_slice', 'lilac_chr_version' ] ],
        [ 'run.vcf_germline_short_variant_somatic_filtration (SMuRF)', params.run.vcf_germline_short_variant_somatic_filtration, [ 'smurf_blacklist' ] ],
        [ 'run.vcf_short_variant_annotation (VEP)',       params.run.vcf_short_variant_annotation && params.vcf_short_variant_annotation.tool.toLowerCase() == 'vep', [ 'vep_species', 'vep_cache_version', 'vep_cache_dir' ] ],
        [ 'run.vcf_short_variant_annotation (SnpEff)',    params.run.vcf_short_variant_annotation && params.vcf_short_variant_annotation.tool.toLowerCase() == 'snpeff', [ 'snpeff_db', 'snpeff_cache' ] ],
    ]
    genome_keys.each{ stage, is_on, keys ->
        def missing = is_on ? keys.findAll{ k -> params.genomes[params.genome][k] == null } : []
        if ( missing ) {
            error "genome '${params.genome}' has no resource for ${stage}: missing genomes.${params.genome}.${missing.join(', genomes.' + params.genome + '.')} (configs/genomic_resources.config). Turn the stage off in the run.config or add the resource."
        }
    }
    if ( params.genomes[params.genome].fasta.toString().contains('null/') ) {
        error "genome '${params.genome}': the resource directory is not set (params.resource_dir / params.resource_dir_mm39 is null for this profile, see configs/nextflow.config)"
    }

    if ( params.run.callableloci && params.run.bam_germline_short_variant_discovery && !params.bam_germline_short_variant_discovery.publish_gvcf ) {
        error "params.run.callableloci needs the per-sample gVCFs: set params.bam_germline_short_variant_discovery.publish_gvcf = true, or turn callableloci off"
    }

    // SMuRF v5: the settings are chosen per run ("15x" / "30x" = the configs inside the SMuRF image, or an own ini)
    if ( params.genomes[params.genome].containsKey('smurf_config') ) {
        error "genomes.${params.genome}.smurf_config is no longer used (SMuRF v5): set params.vcf_germline_short_variant_somatic_filtration.config = \"15x\" or \"30x\" (the configs inside the SMuRF image), or the path of an own ini"
    }
    if ( params.run.vcf_germline_short_variant_somatic_filtration ) {
        def smurf_config = params.vcf_germline_short_variant_somatic_filtration.config?.toString()?.trim()
        if ( !smurf_config ) {
            error "SMuRF is on (params.run.vcf_germline_short_variant_somatic_filtration) but no SMuRF settings are chosen: set params.vcf_germline_short_variant_somatic_filtration.config = \"30x\" (30X bulk / clonal expansions) or \"15x\" (15X PTA cells) in the run.config, or the path of an own ini"
        }
        if ( !( smurf_config.toLowerCase() in [ '15x', '30x' ] ) && !file( smurf_config ).exists() ) {
            error "params.vcf_germline_short_variant_somatic_filtration.config = '${smurf_config}': not \"15x\" or \"30x\", and no such file"
        }
        if ( !params.genomes[params.genome].smurf_blacklist ) {
            error "SMuRF: genomes.${params.genome}.smurf_blacklist is empty; SMuRF would fall back on the blacklist paths inside its ini, which do not exist in the container"
        }
        log.info "SMuRF settings: ${smurf_config}"
    }

    if ( params.run.bam_fingerprint ) {
        def source = ( params.bam_fingerprint.source ?: 'gvcf' ).toString().toLowerCase()
        if ( !( source in [ 'gvcf', 'bam' ] ) ) {
            error "params.bam_fingerprint.source = '${params.bam_fingerprint.source}': use \"gvcf\" (default) or \"bam\""
        }
        if ( fingerprintFromGvcf() ) {
            log.info "Fingerprint: from the per-sample gVCFs (params.bam_fingerprint.source = \"gvcf\")"
        } else if ( source == 'gvcf' ) {
            log.info "Fingerprint: from the BAMs - " + ( params.run.bam_germline_short_variant_discovery ? "params.bam_germline_short_variant_discovery.publish_gvcf is off, so there are no per-sample gVCFs" : "Discovery is off in this run" )
        } else {
            log.info "Fingerprint: from the BAMs (params.bam_fingerprint.source = \"bam\")"
        }
    }

    // Every samplesheet row and every file in it is checked here, before any task starts (a wrong path used to surface only inside a task)
    validateSamplesheet( params.input )

    ch_input = parseSampleSheet( Channel.fromSamplesheet("input") )
    checkSampleInputs( ch_input )

    ch_input_type = ch_input.branch{
            companion: it[0].has_gvcf == true   // BAM of a sample that also has a gVCF: fingerprint and SMuRF only
            bam:   it[0].data_type == "bam"
            fastq: it[0].data_type == "fastq"
            cram: it[0].data_type == "cram"
            gvcf: it[0].data_type == "gvcf"
        }

    // Create empty channels
    ch_versions = Channel.empty()
    ch_bam_bai = Channel.empty()
    ch_other_bam_bai = Channel.empty()
    ch_germline_vcfs = Channel.empty()
    ch_germline_tbi = Channel.empty()
    ch_input_annotation_vcfs = Channel.empty()
    ch_annotation_vcf_tbi = Channel.empty()
    ch_hla_vcf = Channel.empty()
    ch_hla_sf_vcf = Channel.empty()
    ch_rna_bam = Channel.empty()
    ch_called_gvcf_tbi = Channel.empty()
    ch_cnv_dir = Channel.empty()
    
    // Define variables
    def fasta = file( params.genomes[params.genome].fasta, checkIfExists: true )
    def fai = file( params.genomes[params.genome].fai, checkIfExists: true )
    def dict = file( params.genomes[params.genome].dict, checkIfExists: true )
    def fasta_dict = file( params.genomes[params.genome].fasta_dict, checkIfExists: true )
    
    // Create channels of the variables
    ch_fasta = Channel.value( fasta )
      .map{ genome_fasta -> [ [ id:'fasta' ], genome_fasta ] }    
    ch_fai = Channel.value( fai )
      .map{ genome_fai -> [ [ id:'fai' ], genome_fai ] }
    ch_dict = Channel.value( dict )
      .map{ genome_dict -> [ [ id:'dict' ], genome_dict ] }
    ch_fasta_dict = Channel.value( dict )
      .map{ genome_fasta_dict -> [ [ id:'fasta_dict' ], genome_fasta_dict ] }

    // Convert Cram to Bam
    CRAM_CONVERT_TO_BAM(ch_input_type.cram, ch_fasta, ch_fai)
    ch_input_bam = ch_input_type.bam.mix(CRAM_CONVERT_TO_BAM.out.bam_bai)

    // Split bams from the input data into dedupped and not dedupped (other)
    ch_bam_types = ch_input_bam.branch{
        dedup: it[1].toString() =~ /.*dedup.bam$/
        other: true
    }

    // Assign the other type of bam and cram files 
    ch_other_bam_bai = ch_bam_types.other
    //ch_other_cram_crai = ch_cram_types.other

    // FASTQ QC PRE MAPPING
    if ( params.run.fastq_qc_pre_mapping ) {
        FASTQ_QC_PRE_MAPPING( ch_input_type.fastq )    
        ch_versions = ch_versions.mix( FASTQ_QC_PRE_MAPPING.out.versions )
    }

    // FASTQ ALIGN
    if ( params.run.fastq_align ) {
        FASTQ_ALIGN( ch_input_type.fastq, ch_fasta )
        ch_versions = ch_versions.mix( FASTQ_ALIGN.out.versions )

        // One BAM per FASTQ pair. Samples with a single pair pass straight through; samples with several are merged.
        // (The merged / passed-through BAM is coordinate-sorted already: no second sort, index or stats.)
        ch_lane_counts = ch_input_type.fastq
            .map{ meta, _reads ->
                meta.sample
            }
            .toList()
            .map{ samples ->
                samples.countBy{ sample_name -> sample_name }
            }

        BAM_MERGE_LANES( FASTQ_ALIGN.out.bam, ch_lane_counts, ch_fasta, ch_fai )
        ch_versions = ch_versions.mix( BAM_MERGE_LANES.out.versions )

        // Add non dedupped bams files to the "other" channel. MarkDuplicates only reads the BAM, so no index is made
        // unless MarkDuplicates is switched off and a later step needs one.
        if ( params.run.bam_markduplicates ) {
            ch_other_bam_bai = ch_other_bam_bai.mix( BAM_MERGE_LANES.out.bam.map{ meta, bam -> [ meta, bam, [] ] } )
        } else {
            SAMTOOLS_INDEX_ALIGNED( BAM_MERGE_LANES.out.bam )
            ch_versions = ch_versions.mix( SAMTOOLS_INDEX_ALIGNED.out.versions.first() )

            ch_other_bam_bai = ch_other_bam_bai.mix( BAM_MERGE_LANES.out.bam.join( SAMTOOLS_INDEX_ALIGNED.out.bai ) )
        }
    }
    
    // MARK DUPLICATES
    if ( params.run.bam_markduplicates ) {

        BAM_MARKDUPLICATES( ch_other_bam_bai, ch_fasta, ch_fai, ch_dict )
        ch_versions = ch_versions.mix( BAM_MARKDUPLICATES.out.versions )

        // Join bam files and bai files    
        ch_dedup_bam_bai = BAM_MARKDUPLICATES.out.bam
            .join( BAM_MARKDUPLICATES.out.bai )
        
        // Mix dedupped input bam files with the "new" dedupped bam files
        ch_bam_bai = ch_bam_types.dedup
            .mix( ch_dedup_bam_bai )
    } else {        
        // Mix dedupped input bam files with the non dedupped bam files IF Mark duplicated is skipped 
        ch_bam_bai = ch_bam_types.dedup
            .mix( ch_other_bam_bai )
    }

    // Convert bam files to cram files (for backup). Own toggle params.run.bam_convert_to_cram; a run.config without it keeps the
    // conversion on (the behaviour before the toggle existed).
    // BAM and CRAM rows of the samplesheet are left out of the CRAM conversion and the post-mapping QC (they already exist, mostly with their
    // CRAM and stats, from an earlier ASAP run) unless params.run.bam_input_cram_and_qc is true. Samples that start from FASTQ always get both.
    ch_bam_bai_cram_qc = params.run.bam_input_cram_and_qc == true
        ? ch_bam_bai
        : ch_bam_bai.filter{ meta, _bam, _bai -> !( meta.data_type in [ 'bam', 'cram' ] ) }

    if ( params.run.bam_convert_to_cram != false && ( params.run.fastq_align || params.run.bam_markduplicates ) ) {
        BAM_CONVERT_TO_CRAM( ch_bam_bai_cram_qc, ch_fasta, ch_fai )
        ch_versions = ch_versions.mix( BAM_CONVERT_TO_CRAM.out.versions.first() )
        ch_cram_crai = BAM_CONVERT_TO_CRAM.out.cram_crai
    }

    // POST MAPPING
    if ( params.run.bam_qc_post_mapping ) {
        BAM_QC_POST_MAPPING( ch_bam_bai_cram_qc, ch_fasta, ch_fai, ch_dict )
        ch_versions = ch_versions.mix( BAM_QC_POST_MAPPING.out.versions )

        // <run_id>.qcreport.pdf: one report for all cells that got Picard metrics in this run (same script as PTATO's PreQC report).
        // Own toggle params.run.bam_qc_report (a run.config without it keeps the report on).
        if ( params.run.bam_qc_report != false ) {
            ch_qc_metrics = BAM_QC_POST_MAPPING.out.alignment_summary
                .join( BAM_QC_POST_MAPPING.out.wgs_metrics, by: 0 )
                .map{ meta, alignment, wgs -> [ meta.run_id, meta.sample ?: meta.id, alignment, wgs ] }
                .toList()
                .filter{ it }
                .map{ rows ->
                    def sorted = rows.sort{ it[1] }
                    [ sorted[0][0], sorted.collect{ it[1] }, sorted.collect{ it[2] }, sorted.collect{ it[3] } ]
                }
            QCREPORT( ch_qc_metrics )
        }
    }

    // BAMs used to identify samples and to look at reads (fingerprint, SMuRF): the processed BAMs plus the BAMs given next to a gVCF.
    // The latter go nowhere else (no MarkDuplicates, CRAM, QC, calling, copy number or structural variants).
    ch_bam_bai_all = ch_bam_bai.mix( ch_input_type.companion )

    // GET TELOMERES
    if ( params.run.bam_telomeres ) {
        BAM_TELOMERES( ch_bam_bai )
        ch_versions = ch_versions.mix( BAM_TELOMERES.out.versions )
    }   
   
    // Variant calling. Each job has its own interval list (genomic_resources.config) and its own scatter.
    ch_split_intervals = Channel.empty()
    ch_split_intervals_regenotyping = Channel.empty()

    // BQSR + HaplotypeCaller shards (whole genome)
    if ( params.run.bam_germline_short_variant_discovery ) {
        def interval_list_discovery = file( params.genomes[params.genome].interval_list_discovery, checkIfExists: true )

        ch_intervals = Channel.value( interval_list_discovery )
            .map{ genome_interval -> [ [ id:'intervals' ], genome_interval ] }

        GATK4_SPLITINTERVALS_DISCOVERY( ch_intervals, ch_fasta, ch_fai, ch_dict )
        ch_versions = ch_versions.mix( GATK4_SPLITINTERVALS_DISCOVERY.out.versions )

        ch_split_intervals = toIntervalShards( GATK4_SPLITINTERVALS_DISCOVERY.out.split_intervals )
    }

    // Re-genotyping targets (stage 3). The flags used there only make sense for a small target list, so a
    // list that looks genome-wide is refused before anything runs.
    if ( params.run.vcf_germline_regenotyping ) {
        def interval_list_regenotyping = file( params.genomes[params.genome].interval_list_regenotyping, checkIfExists: true )
        def target_lines = interval_list_regenotyping.readLines()
            .findAll{ line -> line.trim() && !line.startsWith('@') }
        if ( target_lines.isEmpty() ) {
            error "Re-genotyping: ${interval_list_regenotyping} has no intervals (genomes.${params.genome}.interval_list_regenotyping)"
        }
        def target_bases = target_lines
            .sum( 0 ){ line ->
                def fields = line.split('\t')
                (fields[2] as long) - (fields[1] as long) + 1
            }
        if ( target_bases > params.regenotyping.max_target_bases ) {
            error "Re-genotyping: ${interval_list_regenotyping} covers ${target_bases} bases (limit params.regenotyping.max_target_bases = ${params.regenotyping.max_target_bases}). Re-genotyping needs the curated target list (genomes.${params.genome}.interval_list_regenotyping), not a genome-wide one - with --include-non-variant-sites a genome-wide list would emit every base."
        }

        log.info params.regenotyping.trim_gvcfs ? "Re-genotyping: each gVCF is trimmed to the target positions first (regenotyping.trim_gvcfs)" : "Re-genotyping: every shard reads the genome-wide gVCFs (regenotyping.trim_gvcfs = false; slow for many cells or positions)"

        // Number of shards: params.regenotyping.scatter_count if set, else about intervals_per_shard intervals per shard
        // (regenotypingShardCount). The joint VCF depends very slightly on it, so it is logged.
        def n_shards = regenotypingShardCount( target_lines.size(), target_bases )
        def shard_source = params.regenotyping.scatter_count ? 'params.regenotyping.scatter_count' : "derived, about ${regenotypingIntervalsPerShard()} intervals per shard, at most ${params.regenotyping.max_scatter}"
        log.info "Re-genotyping: ${target_lines.size()} target intervals, ${target_bases} bases -> ${n_shards} shards (${shard_source}); the joint VCF depends very slightly on the shard count"

        ch_intervals_genotyping = Channel.value( interval_list_regenotyping )
            .map{ target_interval -> [ [ id:'intervals_genotyping', scatter_count: n_shards ], target_interval ] }

        GATK4_SPLITINTERVALS_REGENOTYPING( ch_intervals_genotyping, ch_fasta, ch_fai, ch_dict )
        ch_versions = ch_versions.mix( GATK4_SPLITINTERVALS_REGENOTYPING.out.versions )

        ch_split_intervals_regenotyping = toIntervalShards( GATK4_SPLITINTERVALS_REGENOTYPING.out.split_intervals )
    }

    // Germline short variant calling (Discovery): BAM -> BQSR -> HaplotypeCaller -> per-batch genotyping
    if ( params.run.bam_germline_short_variant_discovery ) {
        // Samplesheet rows with gvcf + gvcf_tbi are existing per-sample gVCFs (e.g. the germline control, called once in an earlier
        // run, or a whole batch): they skip BQSR and HaplotypeCaller and are joined at the per-shard GenomicsDBImport. Discovery can
        // start from gVCFs only.
        ch_extra_gvcf = ch_input_type.gvcf
            .map{ meta, gvcf, tbi -> [ meta, gvcf, tbi ] }
        BAM_GERMLINE_SHORT_VARIANT_DISCOVERY( ch_bam_bai, ch_extra_gvcf, ch_split_intervals, ch_fasta, ch_fai, ch_dict )
        ch_versions = ch_versions.mix( BAM_GERMLINE_SHORT_VARIANT_DISCOVERY.out.versions )

        ch_germline_vcfs = BAM_GERMLINE_SHORT_VARIANT_DISCOVERY.out.vcf
        ch_germline_tbi = BAM_GERMLINE_SHORT_VARIANT_DISCOVERY.out.tbi
        ch_called_gvcf_tbi = BAM_GERMLINE_SHORT_VARIANT_DISCOVERY.out.gvcf.join( BAM_GERMLINE_SHORT_VARIANT_DISCOVERY.out.gvcf_tbi )
    }

    // Callable loci per sample, from the gVCFs made in this run and the gVCFs given in the samplesheet
    if ( params.run.callableloci ) {
        // the germline control(s) of the samplesheet, for the corrected callable table
        ch_normals = ch_input.map{ row -> row[0] }.filter{ m -> m.sample_type == "normal" }.map{ m -> m.sample }.unique().toList()
        GVCF_CALLABLE_LOCI( ch_called_gvcf_tbi.mix( ch_input_type.gvcf ), ch_fasta, ch_fai, ch_normals )
        ch_versions = ch_versions.mix( GVCF_CALLABLE_LOCI.out.versions )
    }

    // FINGERPRINT: from the per-sample gVCFs when Discovery makes them (params.bam_fingerprint.source = "gvcf", the default since
    // 2026-12-14), otherwise from the BAMs (Discovery off, publish_gvcf off, or source = "bam"); see fingerprintFromGvcf()
    if ( params.run.bam_fingerprint ) {
        BAM_FINGERPRINT( ch_bam_bai_all, ch_called_gvcf_tbi.mix( ch_input_type.gvcf ), fingerprintFromGvcf(), ch_fasta, ch_fai, ch_dict )
        ch_versions = ch_versions.mix( BAM_FINGERPRINT.out.versions )
    }

    // Germline re-genotyping (stage 3): per-sample gVCFs from the samplesheet -> one multi-sample VCF
    if ( params.run.vcf_germline_regenotyping ) {
        ch_gvcf_tbi = ch_input_type.gvcf
            .map{ meta, gvcf, tbi ->
                [ meta, gvcf, tbi ]
            }

        VCF_GERMLINE_REGENOTYPING( ch_gvcf_tbi, ch_split_intervals_regenotyping, ch_fasta, ch_fai, ch_dict )
        ch_versions = ch_versions.mix( VCF_GERMLINE_REGENOTYPING.out.versions )

        ch_germline_vcfs = VCF_GERMLINE_REGENOTYPING.out.vcf
        ch_germline_tbi = VCF_GERMLINE_REGENOTYPING.out.tbi
    }

    // Germline variant filtration (optional VQSR is in the discovery step; this is the hard filter)
    if ( ( params.run.bam_germline_short_variant_discovery || params.run.vcf_germline_regenotyping ) && params.run.vcf_germline_short_variant_filtration ) {
        ch_germline_variant_filtration = ch_germline_vcfs
            .join( ch_germline_tbi )

        VCF_GERMLINE_SHORT_VARIANT_FILTRATION( ch_germline_variant_filtration, ch_fasta, ch_fai, ch_dict )
        ch_versions = ch_versions.mix( VCF_GERMLINE_SHORT_VARIANT_FILTRATION.out.versions )

        ch_germline_vcfs = VCF_GERMLINE_SHORT_VARIANT_FILTRATION.out.vcf
        ch_germline_tbi = VCF_GERMLINE_SHORT_VARIANT_FILTRATION.out.tbi
    }

    // Stratification annotation (region labels + GC bin; annotates only), between the hard filter and VEP
    if ( ( params.run.bam_germline_short_variant_discovery || params.run.vcf_germline_regenotyping ) && params.run.vcf_stratification_annotation ) {
        VCF_STRATIFICATION_ANNOTATION( ch_germline_vcfs.join( ch_germline_tbi ) )
        ch_versions = ch_versions.mix( VCF_STRATIFICATION_ANNOTATION.out.versions )

        ch_germline_vcfs = VCF_STRATIFICATION_ANNOTATION.out.vcf
        ch_germline_tbi = VCF_STRATIFICATION_ANNOTATION.out.tbi
    }

    // gnomAD common-allele annotation (INFO/GNOMAD_COMMON; annotates only), after stratification and before VEP
    if ( ( params.run.bam_germline_short_variant_discovery || params.run.vcf_germline_regenotyping ) && params.run.vcf_gnomad_annotation ) {
        VCF_GNOMAD_ANNOTATION( ch_germline_vcfs.join( ch_germline_tbi ) )
        ch_versions = ch_versions.mix( VCF_GNOMAD_ANNOTATION.out.versions )

        ch_germline_vcfs = VCF_GNOMAD_ANNOTATION.out.vcf
        ch_germline_tbi = VCF_GNOMAD_ANNOTATION.out.tbi
    }

    // Germline copy number discovery 
    if ( params.run.bam_germline_copy_number_discovery ) {
        BAM_GERMLINE_COPY_NUMBER_DISCOVERY( ch_bam_bai, ch_fasta )
        ch_versions = ch_versions.mix( BAM_GERMLINE_COPY_NUMBER_DISCOVERY.out.versions )
    }   

    // Germline structural variant discovery 
    if ( params.run.bam_germline_structural_variant_discovery ) {
        BAM_GERMLINE_STRUCTURAL_VARIANT_DISCOVERY( ch_bam_bai, ch_fasta, ch_fai, ch_fasta_dict )
        ch_versions = ch_versions.mix( BAM_GERMLINE_STRUCTURAL_VARIANT_DISCOVERY.out.versions )

        ch_gridss_vcf = BAM_GERMLINE_STRUCTURAL_VARIANT_DISCOVERY.out.gridss_vcf
    }

    ch_bam_bai_sample_type = ch_bam_bai.branch{
        normal: it[0].sample_type == "normal"
        tumor: it[0].sample_type == "tumor"
    }
     
    // Short variant annotation 
    if ( params.run.vcf_short_variant_annotation ) {
        if (params.run.bam_germline_short_variant_discovery || params.run.vcf_germline_regenotyping){
            ch_input_annotation_vcfs = ch_input_annotation_vcfs.mix(ch_germline_vcfs)
        }

        VCF_SHORT_VARIANT_ANNOTATION( ch_input_annotation_vcfs, ch_fasta )
        ch_annotation_vcf_tbi = VCF_SHORT_VARIANT_ANNOTATION.out.vcf_tbi
    }

    // Structural variant filtration
    if ( params.run.vcf_somatic_structural_variant_filtration || params.run.vcf_germline_structural_variant_filtration || params.run.vcf_tumoronly_structural_variant_filtration || params.run.vcf_structural_variant_filtration ) {
        
        VCF_STRUCTURAL_VARIANT_FILTRATION( ch_gridss_vcf, ch_bam_bai_sample_type.normal, ch_bam_bai_sample_type.tumor, ch_fasta, ch_fai, ch_fasta_dict )
        ch_versions = ch_versions.mix( VCF_STRUCTURAL_VARIANT_FILTRATION.out.versions )
    }

    // Somatic filtering
    if ( params.run.vcf_germline_short_variant_somatic_filtration ) {
        ch_germline_vcf_tbi = ch_annotation_vcf_tbi
            .map{ meta, vcf, tbi ->
                if ( meta.calling_type == "germline" ) {
                    [ meta, vcf, tbi]
                }
            }
        
        VCF_GERMLINE_SHORT_VARIANT_SOMATIC_FILTRATION( ch_germline_vcf_tbi, ch_bam_bai_all )
        ch_versions = ch_versions.mix( VCF_GERMLINE_SHORT_VARIANT_SOMATIC_FILTRATION.out.versions )
        
        // Define input for HLA type calling 
        ch_hla_sf_vcf = VCF_GERMLINE_SHORT_VARIANT_SOMATIC_FILTRATION.out.filtered_vcf.join( VCF_GERMLINE_SHORT_VARIANT_SOMATIC_FILTRATION.out.filtered_tbi )
    }

    // HLA type calling 
    if (params.run.bam_hla_type_calling) {
        ch_hla_vcf = ch_hla_sf_vcf

        BAM_HLA_TYPE_CALLING(ch_bam_bai_sample_type.normal, ch_bam_bai_sample_type.tumor, ch_rna_bam, ch_cnv_dir, ch_hla_vcf,  ch_fasta, ch_fai)
        ch_versions = ch_versions.mix( BAM_HLA_TYPE_CALLING.out.versions )
    }

    CUSTOM_DUMPSOFTWAREVERSIONS(ch_versions.unique().collectFile(name: 'collated_versions.yml'))
    version_yaml = CUSTOM_DUMPSOFTWAREVERSIONS.out.mqc_yml.collect()
}

// scattered interval files -> [ [ id: shard number ], interval_file ]
def toIntervalShards( ch_split ) {
    return ch_split
        .map{ meta, intervals ->
            [ intervals ]
        }
        .flatten()
        .map{ interval_file ->
            def m = file(interval_file).getName() =~ /^(\d+)-scattered.interval_list/
            [ [id: m[0][1] ], interval_file ]
        }
}

def parseSampleSheet( ch_csv ) {
    def run_id
    if ( ! params.run_id ) {
        run_id = params.out_dir.split('/')[-1]
        if ( params.out_dir == './' ) {
            run_id = System.getenv('PWD').split('/')[-1]
        }
    } else {
        run_id = params.run_id
    }

    // flatMap: a row with a BAM and a gVCF gives two entries
    ch_csv
        .flatMap{ meta, fastq_1, fastq_2, bam, bai, cram, crai, gvcf, gvcf_tbi, sample_type, platform ->
            meta = meta + [ run_id: run_id, sample_type: sample_type ]

            if ( ( gvcf as boolean ) != ( gvcf_tbi as boolean ) ) {
                error "Samplesheet row for sample '${meta.sample}': give both gvcf and gvcf_tbi, or neither"
            }
            // A gVCF may be accompanied by a BAM only (used for fingerprint and SMuRF; the gVCF is used for calling)
            if ( gvcf && ( fastq_1 || fastq_2 || cram ) ) {
                error "Samplesheet row for sample '${meta.sample}': a gvcf can only be combined with bam + bai, not with fastq or cram"
            }
            if ( gvcf && bam ) {
                if ( !bai ) {
                    error "Samplesheet row for sample '${meta.sample}': bam without bai"
                }
                return [ [ meta + [ id: bam.getBaseName(), data_type: "bam", has_gvcf: true ], bam, bai ],
                         [ meta + [ id: meta.sample, data_type: "gvcf" ], gvcf, gvcf_tbi ] ]
            }

            if ( fastq_1 && fastq_2 ) {
                // Map per lane OLD WAY

                // def (flowcell, lane, machine, run_nr) = flowcellLaneFromFastq(fastq_1)
                // def rg_id = "${meta.sample}_${flowcell}_${lane}"
                // def read_group  = "\"@RG\\tID:${rg_id}\\tSM:${meta.sample}\\tPL:${platform}\\tLB:${meta.sample}\\tPU:${flowcell}\""
                
                // Map per fastq NEW APPROACH                
                def rg_id = fastq_1.getSimpleName()
                def read_group  = "\"@RG\\tID:${rg_id}\\tSM:${meta.sample}\\tPL:${platform}\\tLB:${meta.sample}\""
                meta = meta + [ id: rg_id.toString() ]
                meta = meta + [ read_group: read_group.toString() ]
                meta = meta + [ data_type: "fastq" ]
                return [ [ meta, [ fastq_1, fastq_2 ] ] ]
            }

            // ToDo: Add statement that you can start with one fastq? Or create error

            if ( bam ) {
                meta = meta + [ id: bam.getBaseName() ]
                meta = meta + [ data_type: "bam" ]
                return [ [ meta, bam, bai ] ]
            }

            if ( cram ) {
                meta = meta + [ id: cram.getBaseName() ]
                meta = meta + [ data_type: "cram" ]
                return [ [ meta, cram, crai ] ]
            }

            // gVCF as input: Discovery or Re-genotyping (stage 3). One row per gVCF; leave a sample out to exclude it.
            if ( gvcf ) {
                meta = meta + [ id: meta.sample ]
                meta = meta + [ data_type: "gvcf" ]
                return [ [ meta, gvcf, gvcf_tbi ] ]
            }

            // ToDo: Add statement makes sure that you don't have a combination that doesn't make sense: fastq + bam + cram within one row, for example 
            error "Samplesheet row for sample '${meta.sample}' has no input data: give fastq_1 + fastq_2, bam + bai, cram + crai or gvcf + gvcf_tbi"
        }
}

// Checks the samplesheet BEFORE the run starts: columns, sample names and types, the input combination of every row, and every file
// (exists, not empty, extension; BAM and gVCF: the sample name in the header equals the row's `sample`). All problems are listed at once.
// Called in the workflow body, so an error stops the run before any task is submitted (on Google Cloud: before any VM starts).
def validateSamplesheet( input ) {
    def sheet = file( input )
    if ( !sheet.exists() ) {
        error "Samplesheet not found: ${input}"
    }
    def name = sheet.getName().toLowerCase()
    if ( !( name.endsWith('.csv') || name.endsWith('.tsv') ) ) {
        log.warn "Samplesheet ${sheet.getName()}: only .csv / .tsv are checked before the run; this one is checked by nf-validation only"
        return
    }
    def known = [ 'sample', 'fastq_1', 'fastq_2', 'bam', 'bai', 'cram', 'crai', 'gvcf', 'gvcf_tbi', 'sample_type', 'platform' ]
    def extension = [ fastq_1: ~/.+\.f(ast)?q\.gz$/, fastq_2: ~/.+\.f(ast)?q\.gz$/, bam: ~/.+\.bam$/, bai: ~/.+\.bai$/,
                      cram: ~/.+\.cram$/, crai: ~/.+\.crai$/, gvcf: ~/.+\.g\.vcf\.gz$/, gvcf_tbi: ~/.+\.g\.vcf\.gz\.tbi$/ ]
    def pairs = [ fastq: [ 'fastq_1', 'fastq_2' ], bam: [ 'bam', 'bai' ], cram: [ 'cram', 'crai' ], gvcf: [ 'gvcf', 'gvcf_tbi' ] ]
    def sep = name.endsWith('.tsv') ? '\t' : ','

    def lines = sheet.readLines()
    def header = lines ? lines[0].split(sep, -1).collect{ c -> c.trim() } : []
    def problems = []
    def unknown = header - known
    if ( !( 'sample' in header ) ) {
        error "Samplesheet ${input}: no 'sample' column in the header line (columns: ${known.join(sep)})"
    }
    if ( unknown ) {
        problems << "unknown column(s) ${unknown.join(', ')} in the header (known: ${known.join(', ')}); a misspelt column is otherwise ignored"
    }

    def seen = [:]          // file path -> line number
    def rows = 0
    def files = 0
    def normals = []
    lines.drop(1).eachWithIndex{ line, i ->
        def n = i + 2       // line number in the file
        if ( !line.trim() ) {
            return
        }
        rows += 1
        def values = line.split(sep, -1).collect{ v -> v.trim().replaceAll(/^"|"$/, '') }
        if ( values.size() > header.size() ) {
            problems << "line ${n}: ${values.size()} fields, the header has ${header.size()}"
        }
        def row = [ header, values ].transpose().collectEntries{ c, v -> [ c, v ] }
        def sample = row.sample ?: ''
        def where = "line ${n}" + ( sample ? " (${sample})" : '' )
        if ( !sample ) {
            problems << "${where}: no sample name"
        } else if ( sample =~ /\s/ ) {
            problems << "${where}: the sample name contains a space"
        }
        if ( row.sample_type && !( row.sample_type in [ 'tumor', 'normal' ] ) ) {
            problems << "${where}: sample_type '${row.sample_type}' (must be 'tumor', 'normal' or empty = tumor)"
        }
        if ( row.sample_type == 'normal' && sample ) {
            normals << sample
        }

        // the input of the row: exactly one of fastq / bam / cram / gvcf, or bam + gvcf (the BAM for fingerprint / SMuRF only)
        def types = pairs.findAll{ _type, cols -> cols.any{ c -> row[c] } }.keySet() as List
        pairs.each{ _type, cols ->
            def given = cols.findAll{ c -> row[c] }
            if ( given.size() == 1 ) {
                problems << "${where}: ${given[0]} without ${( cols - given )[0]}"
            }
        }
        if ( !types ) {
            problems << "${where}: no input files (give fastq_1 + fastq_2, bam + bai, cram + crai or gvcf + gvcf_tbi)"
        } else if ( types.size() > 1 && types.toSet() != [ 'bam', 'gvcf' ].toSet() ) {
            problems << "${where}: more than one input type (${types.join(' + ')}); only bam + gvcf may share a row"
        }

        // every file: extension, exists, not a folder, not empty, listed only once
        extension.each{ col, pattern ->
            def path = row[col]
            if ( !path ) {
                return
            }
            files += 1
            if ( !( path ==~ pattern ) ) {
                problems << "${where}: ${col} '${path}' does not have the expected extension"
            }
            if ( seen.containsKey( path ) ) {
                problems << "${where}: ${col} '${path}' is also on line ${seen[path]}"
            }
            seen[path] = n
            def f = file( path )
            if ( !f.exists() ) {
                problems << "${where}: ${col} not found: ${path}"
                return
            }
            if ( f.isDirectory() ) {
                problems << "${where}: ${col} is a folder: ${path}"
                return
            }
            if ( f.size() == 0 ) {
                problems << "${where}: ${col} is empty: ${path}"
                return
            }
            // the sample name inside the file must be the row's sample: HaplotypeCaller, SMuRF (-n, BAM matching) and the gVCF slicing use it
            if ( col in [ 'bam', 'gvcf' ] && sample ) {
                def names
                try {
                    names = col == 'bam' ? bamSampleNames( f ) : gvcfSampleNames( f )
                } catch ( Exception e ) {
                    problems << "${where}: ${col} could not be read as a ${col == 'bam' ? 'BAM' : 'bgzipped gVCF'} (${e.getClass().getSimpleName()}: ${e.getMessage()}): ${path}"
                    return
                }
                if ( names != [ sample ] ) {
                    def what = col == 'bam' ? 'read-group SM' : 'sample column'
                    problems << "${where}: the ${col}'s ${what} is ${names ? names.join(', ') : 'missing'}, not '${sample}': ${path}"
                }
            }
        }
    }
    if ( !rows ) {
        problems << "no sample rows"
    }
    if ( params.run.vcf_germline_short_variant_somatic_filtration && !normals ) {
        problems << "SMuRF is on but no row has sample_type 'normal' (SMuRF needs the germline control(s), -n)"
    }
    if ( problems ) {
        def shown = problems.take(50)
        error "Samplesheet ${input}: ${problems.size()} problem(s), nothing was started:\n  - " + shown.join("\n  - ") +
            ( problems.size() > shown.size() ? "\n  ... and ${problems.size() - shown.size()} more" : '' )
    }
    log.info "Samplesheet checked: ${rows} rows, ${files} files (all exist; sample names in BAM / gVCF headers match)"
}

// The decompressed start of a BGZF file (BAM, bgzipped VCF), block by block, until `enough` says stop. Java's GZIPInputStream can stop after
// the first gzip member on cloud streams, and a BAM header with all GRCh38 contigs spans several BGZF blocks, hence this reader.
def bgzfHead( f, enough ) {
    def out = new ByteArrayOutputStream()
    f.withInputStream{ raw ->
        def din = new DataInputStream( new BufferedInputStream( raw, 65536 ) )
        // block by block, at most 5000 blocks (about 300 MB decompressed, far more than any header); find stops at the first true
        ( 0..<5000 ).find{ _block ->
            if ( enough.call( out ) ) {
                return true
            }
            def head = din.readNBytes( 12 )
            if ( head.length < 12 ) {
                return true         // end of the file
            }
            if ( ( head[0] & 0xff ) != 0x1f || ( head[1] & 0xff ) != 0x8b || ( head[3] & 0x04 ) == 0 ) {
                throw new IOException( "not BGZF compressed" )
            }
            def xlen = ( head[10] & 0xff ) | ( ( head[11] & 0xff ) << 8 )
            def extra = din.readNBytes( xlen )
            // the BC subfield (SI1 66, SI2 67, SLEN 2) holds the block size - 1
            def bc = ( 0..<Math.max( 0, xlen - 5 ) ).find{ p -> ( extra[p] & 0xff ) == 66 && ( extra[p + 1] & 0xff ) == 67 && ( extra[p + 2] & 0xff ) == 2 && extra[p + 3] == 0 }
            if ( bc == null ) {
                throw new IOException( "not BGZF compressed (no BC field)" )
            }
            def bsize = ( extra[bc + 4] & 0xff ) | ( ( extra[bc + 5] & 0xff ) << 8 )
            def cdata = din.readNBytes( bsize - xlen - 19 )
            din.readNBytes( 8 )     // CRC32 + ISIZE
            def block = new java.util.zip.InflaterInputStream( new ByteArrayInputStream( cdata ), new java.util.zip.Inflater( true ) ).readAllBytes()
            if ( block.length == 0 ) {
                return true         // the empty end-of-file block
            }
            out.write( block, 0, block.length )
            return false
        }
    }
    return out.toByteArray()
}

// SM values of the @RG lines of a BAM header (sorted, unique)
def bamSampleNames( f ) {
    def le = { b, at -> java.nio.ByteBuffer.wrap( b, at, 4 ).order( java.nio.ByteOrder.LITTLE_ENDIAN ).getInt() }
    def bytes = bgzfHead( f ){ o -> o.size() >= 8 && o.size() >= 8 + le.call( o.toByteArray(), 4 ) }
    if ( bytes.length < 8 || new String( bytes, 0, 4, 'ISO-8859-1' ) != "BAM\u0001" ) {
        throw new IOException( "no BAM magic number" )
    }
    def text = new String( bytes, 8, Math.min( le.call( bytes, 4 ), bytes.length - 8 ), 'UTF-8' )
    return text.readLines()
        .findAll{ l -> l.startsWith('@RG') }
        .collect{ l -> l.split('\t').find{ field -> field.startsWith('SM:') }?.substring(3) }
        .findAll{ sm -> sm }
        .unique().sort()
}

// Sample columns of a bgzipped (g)VCF: the fields after FORMAT on the #CHROM line
def gvcfSampleNames( f ) {
    def bytes = bgzfHead( f ){ o -> def t = o.toString('UTF-8'); t.contains('\n#CHROM') && t.indexOf('\n', t.indexOf('\n#CHROM') + 1) > 0 }
    def line = new String( bytes, 'UTF-8' ).readLines().find{ l -> l.startsWith('#CHROM') }
    if ( !line ) {
        throw new IOException( "no #CHROM line in the header" )
    }
    return line.split('\t').drop(9).toList()
}

// Checks that need all samplesheet rows at once
def checkSampleInputs( ch_input ) {
    ch_input
        .map{ row -> row[0] }
        .toList()
        .subscribe{ metas ->
            def given = metas.findAll{ m -> m.data_type == "gvcf" }.collect{ m -> m.sample }
            def with_bam = metas.findAll{ m -> m.has_gvcf == true }.collect{ m -> m.sample }
            def called = metas.findAll{ m -> m.data_type != "gvcf" && m.has_gvcf != true }.collect{ m -> m.sample }.unique()
            def calling_run = params.run.bam_germline_short_variant_discovery || params.run.vcf_germline_regenotyping

            def twice = given.countBy{ s -> s }.findAll{ s, n -> n > 1 }.keySet()
            if ( calling_run && twice ) {
                error "Samplesheet: more than one gVCF for sample(s) ${twice.join(', ')}"
            }
            def both = given.intersect( called )
            if ( params.run.bam_germline_short_variant_discovery && both ) {
                error "Samplesheet: sample(s) ${both.join(', ')} have a gVCF row AND another row with reads to call from. For a BAM that should only serve fingerprint / SMuRF, put bam, bai, gvcf and gvcf_tbi on ONE row."
            }
            def no_bam = given - with_bam - called
            if ( params.run.vcf_germline_short_variant_somatic_filtration && no_bam ) {
                error "SMuRF (params.run.vcf_germline_short_variant_somatic_filtration) needs a BAM of every sample: no bam + bai for ${no_bam.join(', ')}"
            }
            def normals = metas.findAll{ m -> m.sample_type == "normal" }.collect{ m -> m.sample }.unique()
            if ( params.run.callableloci && normals.size() != 1 ) {
                log.warn "Callable loci: no germline-corrected tables, they need exactly one sample with sample_type 'normal' (found: ${normals.join(', ') ?: 'none'})"
            }
            if ( no_bam ) {
                log.info "Samples given as a gVCF without a BAM (not in BAM QC" + ( fingerprintFromGvcf() ? "" : " or fingerprint" ) + "): ${no_bam.join(', ')}"
            }
            def bam_fingerprint = params.run.bam_fingerprint && !fingerprintFromGvcf()
            if ( with_bam && !bam_fingerprint && !params.run.vcf_germline_short_variant_somatic_filtration ) {
                log.warn "BAMs given next to a gVCF are used by a BAM fingerprint and SMuRF only, and neither runs: ${with_bam.join(', ')}"
            }
        }
}

// Fingerprint from the gVCFs only when asked (source "gvcf", the default) AND this run makes per-sample gVCFs: Discovery on with
// publish_gvcf. A fingerprint run without Discovery (e.g. to check sample identity before calling) reads the BAMs.
def fingerprintFromGvcf() {
    def source = ( params.bam_fingerprint.source ?: 'gvcf' ).toString().toLowerCase()
    return params.run.bam_fingerprint && source == 'gvcf' && params.run.bam_germline_short_variant_discovery && params.bam_germline_short_variant_discovery.publish_gvcf
}

def flowcellLaneFromFastq(path) {
    // expected format:
    // xx:yy:FLOWCELLID:LANE:... (seven fields)
    // or
    // FLOWCELLID:LANE:xx:... (five fields)
    def line
    path.withInputStream {
        InputStream gzipStream = new java.util.zip.GZIPInputStream(it)
        Reader decoder = new InputStreamReader(gzipStream, 'ASCII')
        BufferedReader buffered = new BufferedReader(decoder)
        line = buffered.readLine()
    }
    assert line.startsWith('@')
    line = line.substring(1)
    def fields = line.split(':')
    String fcid
    def machine
    def run_nr
    def lane

    if (fields.size() >= 7) {
        // CASAVA 1.8+ format, from  https://support.illumina.com/help/BaseSpace_OLH_009008/Content/Source/Informatics/BS/FileFormat_FASTQ-files_swBS.htm
        // "@<instrument>:<run number>:<flowcell ID>:<lane>:<tile>:<x-pos>:<y-pos>:<UMI> <read>:<is filtered>:<control number>:<index>"
        machine = fields[0]
        run_nr = fields[1].toInteger()
        fcid = fields[2]
        lane = fields[3].toInteger()

    } else if (fields.size() == 5) {
        fcid = fields[0]
        lane = fields[1].toInteger()
    }
    return [fcid, lane, machine, run_nr]
}
