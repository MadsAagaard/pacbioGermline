#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include { karyotypeFlag; 
          expectedCnFlag;
          prefixBase;
          prefixHifi;
          prefixFail;
          prefixStr;
          prefixCaseHifi;
          pbmm2AlignScript;
          svdbQueryScript;
          pblabIndex;
          assemblyStoreRoot;
          assemblyStoreFolder;
          pbCallSaveAs } from './lrsFunctions.nf'
////////////////////////////////////////////
/////// ------- RUN BOOKKEEPING ------- ////
////////////////////////////////////////////

process write_input_summary {
    label "low"
    publishDir ( 
        path: {"${params.outputDirBase}/runInfo/${params.dateStamp}_${params.ssBase}/"}, 
        mode: 'copy', 
        pattern: "*.txt")

    publishDir (
        path: {"${params.lrsDocuments}/summaryData/allSamples/"}, 
        mode: 'copy', 
        pattern: "*.txt")

    publishDir (
        path: {"${params.lrsDocuments}/labWareExport/runSummaries/allSamples/"}, 
        mode: 'copy', 
        pattern: "*.txt")

    input:
    val(summary_ch)

    output:
    path("*.txt")

    script:
    """
    cat > ${params.ssBase}.${params.inputReadSet}.input.allSamples.summary.txt << 'EOF'
    ${summary_ch}
    """
}

process write_dropped_samples_summary {
    label "low"
    publishDir (
        path: {"${params.outputDirBase}/runInfo/${params.dateStamp}_${params.ssBase}/"}, 
        mode: 'copy', 
        pattern: "*.txt")
    publishDir (
        path: {"${params.lrsDocuments}/summaryData/droppedSamples/"}, 
        mode: 'copy', 
        pattern: "*.txt")

    publishDir (
        path: {"${params.lrsDocuments}/labWareExport/runSummaries/droppedSamples/"}, 
        mode: 'copy', 
        pattern: "*.txt")

    input:
    val(summary_ch)

    output:
    path("*.txt")

    script:
    """
    cat > ${params.ssBase}.${params.inputReadSet}.dropped.samples.summary.txt << 'EOF'
    ${summary_ch}
    """
}

process write_analyzed_samples_summary {
    label "low"
    publishDir (
        path: {"${params.outputDirBase}/runInfo/${params.dateStamp}_${params.ssBase}/"}, 
        mode: 'copy', 
        pattern: "*.txt")
    publishDir (
        path: {"${params.lrsDocuments}/summaryData/analyzedSamples/"}, 
        mode: 'copy', 
        pattern: "*.txt")
    publishDir (
        path: {"${params.lrsDocuments}/labWareExport/runSummaries/analyzedSamples/"}, 
        mode: 'copy', 
        pattern: "*.txt")


    input:
    val(summary_ch)

    output:
    path("*.txt")

    script:
    """
    cat > ${params.ssBase}.${params.inputReadSet}.analyzed.samples.summary.txt << 'EOF'
    ${summary_ch}
    """
}


////////////////////////////////////////////
/////// ------- PREPROCESS + ALN ------- ///
////////////////////////////////////////////

process create_fofn {
    label "low"
    tag "$meta.id"

    publishDir (
        path: {"${params.outBase(meta)}/documents/"}, 
        mode: 'copy', 
        pattern: "*.fofn",
        overwrite: true,
        enabled: !params.assemblyOnly)     // would replace the file list of the sample's own run

    input:
    tuple val(meta), path(data)   // unmapped BAMs

    output:
    tuple val(meta), path("${meta.id}.fofn"),                emit: allReads
    tuple val(meta), path("${meta.id}.hifi_reads.fofn"),     emit: hifiReads
    tuple val(meta), path("${meta.id}.fail_reads.fofn"),     emit: failReads

    script:

    def failCheck = params.hifiReads
        ? "true"
        : """if [ ! -s ${meta.id}.fail_reads.fofn ]; then
                 echo "ERROR: no fail_reads uBAMs found for sample ${meta.id}." >&2
                 echo "       Use --hifiReads to run HiFi-only, or fix the input glob." >&2
                 exit 1
             fi"""
    """
    realpath ${data} > ${meta.id}.fofn

    grep 'fail_reads' ${meta.id}.fofn > ${meta.id}.fail_reads.fofn || true
    grep 'hifi_reads' ${meta.id}.fofn > ${meta.id}.hifi_reads.fofn || true

    if [ ! -s ${meta.id}.hifi_reads.fofn ]; then
        echo "ERROR: no hifi_reads uBAMs found for sample ${meta.id}." >&2
        exit 1
    fi

    ${failCheck}
    """
}

process inputFiles_symlinks_ubam {
    label "low"
    tag "$meta.id"
    publishDir (
        path: {"${params.outBase(meta)}/documents/inputSymlinks/"}, 
        mode: 'symlink', 
        pattern: '*.{bam,pbi}', 
        overwrite: true)

    input:
    tuple val(meta), path(data)

    output:
    tuple val(meta), path(data)

    script:
    """
    """
}

process symlinks_ubam_dropped {
    label "low"
    tag "$meta.id"

    publishDir (
        path: {"${params.outputDirBase}/runInfo/${params.dateStamp}_${params.ssBase}/dropped_samples_ubam_symlinks/"}, 
        mode: 'symlink', 
        pattern: '*.{bam,pbi}', 
        overwrite: true)

    input:
    tuple val(meta), path(data)

    output:
    tuple val(meta), path(data)

    script:
    """
    """
}

process pbmm2_align_hifi {
    label "veryHigh"
    tag "$meta.id"
    conda "${params.condaEnvs.pbmm2}"

    input:
    tuple val(meta), path(fofn)

    output:
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.pbmm2.merged.bam"),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.pbmm2.merged.bam.bai"), emit: bam

    script:
    // KI-001: groups the input uBAMs by @HD line (mixed Revio ICS 13.3/13.5 runs); see lrsFunctions.nf
    pbmm2AlignScript(fofn, meta.id, "${meta.id}.${params.genomeVersion}.${params.tagHifi}.pbmm2.merged.bam", task.cpus, task.process)
}

process pbmm2_align_failedOnly {
    label "intermediate"
    tag "$meta.id"
    conda "${params.condaEnvs.pbmm2}"

    input:
    tuple val(meta), path(fofn)

    output:
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.tagFail}.pbmm2.bam"),
          path("${meta.id}.${params.genomeVersion}.${params.tagFail}.pbmm2.bam.bai"), emit: bam

    script:
    // KI-001: groups the input uBAMs by @HD line (mixed Revio ICS 13.3/13.5 runs); see lrsFunctions.nf
    pbmm2AlignScript(fofn, meta.id, "${meta.id}.${params.genomeVersion}.${params.tagFail}.pbmm2.bam", task.cpus, task.process)
}


////////////////////////////////////////////
/////// ------- SMALL VARIANTS ------- /////
////////////////////////////////////////////

process deepvariant {
    label "veryHigh"
    tag "$meta.id"

    publishDir (
        path: {"${params.lrsStorage}/deepVariant/gvcf/"}, 
        mode: 'copy',
        pattern: "*.deepVariant.g.vcf.*",
        enabled: params.lrsStorageOn)
    
    publishDir ( 
        path: {"${params.outBase(meta)}/SNV_and_INDELs/gvcf/"},
        mode: 'copy',
        pattern: "*.deepVariant.g.vcf.*")

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.deepVariant.vcf.gz"),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.deepVariant.vcf.gz.tbi"),   emit: dv_vcf

    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.deepVariant.g.vcf.gz"),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.deepVariant.g.vcf.gz.tbi"), emit: dv_gvcf

    script:
    """
    singularity run -B ${params.sBind} ${params.deepvariantSif} /opt/deepvariant/bin/run_deepvariant \
    --model_type=PACBIO \
    --ref=${params.genomeFasta} \
    --reads=${data.hifiBam} \
    --output_vcf=${meta.id}.${params.genomeVersion}.${params.tagHifi}.deepVariant.vcf.gz \
    --output_gvcf=${meta.id}.${params.genomeVersion}.${params.tagHifi}.deepVariant.g.vcf.gz \
    --num_shards=${task.cpus}
    """
}

process glNexus_jointCall {
    label "high"
    tag "$meta.caseID"
    conda "${params.condaEnvs.glnexus}"

    publishDir (
        path: {"${params.outBase(meta)}/jointCalls/"}, 
        mode: 'copy', 
        pattern: "*.jointCall.*")
    
    publishDir (
        path: {"${params.outBase(meta)}/documents/"},   
        mode: 'copy', 
        pattern: "*.manifest")

    input:
    tuple val(meta), path(manifest)

    output:
    tuple val(meta),
          path("${meta.caseID}.${params.genomeVersion}.${params.tagHifi}.deepVariant.jointCall.vcf.gz"),
          path("${meta.caseID}.${params.genomeVersion}.${params.tagHifi}.deepVariant.jointCall.vcf.gz.tbi"),          emit: glnexus_vcf
    
    tuple val(meta),
          path("${meta.caseID}.${params.genomeVersion}.${params.tagHifi}.deepVariant.jointCall.WES_ROI.vcf.gz"),
          path("${meta.caseID}.${params.genomeVersion}.${params.tagHifi}.deepVariant.jointCall.WES_ROI.vcf.gz.tbi"),  emit: glnexus_wes_roi_vcf
    
    tuple val(meta), path("${manifest}"), emit: glnexus_manifest

    script:

    """
    glnexus_cli \
    --config DeepVariant \
    --threads ${task.cpus} \
    --list ${manifest} > ${meta.caseID}.glnexus.bcf

    bcftools view -Oz -o ${meta.caseID}.${params.genomeVersion}.${params.tagHifi}.deepVariant.jointCall.vcf.gz ${meta.caseID}.glnexus.bcf
    bcftools index -t ${meta.caseID}.${params.genomeVersion}.${params.tagHifi}.deepVariant.jointCall.vcf.gz

    bcftools view -R ${params.roiBed} \
    ${meta.caseID}.${params.genomeVersion}.${params.tagHifi}.deepVariant.jointCall.vcf.gz \
    -Oz -o ${meta.caseID}.${params.genomeVersion}.${params.tagHifi}.deepVariant.jointCall.WES_ROI.vcf.gz

    bcftools index -t ${meta.caseID}.${params.genomeVersion}.${params.tagHifi}.deepVariant.jointCall.WES_ROI.vcf.gz
    """
}


///////////////////////////////////////////////////
////// ------- PHASING ------- ////////////////////
///////////////////////////////////////////////////

process hiPhaseTwoAln {
    tag "$meta.id"
    label "intermediate"
    conda "${params.condaEnvs.hiphase}"

    publishDir (
        path: {"${params.outBase(meta)}/alignments/"},                  
        mode: 'copy', 
        pattern: "*.${params.tagHifi}.hiphase.ba*")

    publishDir (
        path: {"${params.outBase(meta)}/alignments/failedReads/"},      
        mode: 'copy', 
        pattern: "*.${params.tagFail}.hiphase.ba*")

    publishDir (
        path: {"${params.outBase(meta)}/SNV_and_INDELs/"},              
        mode: 'copy', 
        pattern: "*.hiphase.deepvariant.*")

    publishDir (
        path: {"${params.outBase(meta)}/structuralVariants/"},          
        mode: 'copy', 
        pattern: "*.hiphase.sawfish.*")

    publishDir (
        path: {"${params.outBase(meta)}/repeatExpansions/TRGT/diseaseSTRs/"}, 
        mode: 'copy', 
        pattern: "*.hiphase.trgt4.*")
    

    publishDir (
        path: {"${params.lrsStorage}/deepVariant/vcfs/"},                        
        mode: 'copy', 
        pattern: "*.hiphase.deepvariant.vcf.*",
        enabled: params.lrsStorageOn)

/*

    publishDir (
        path: {"${params.outBase(meta)}/repeatExpansions/TRGT5_all/adotto/"}, 
        mode: 'copy', 
        pattern: "*.hiphase.trgt5.adotto.sorted.*")


    publishDir (
        path: {"${params.outBase(meta)}/QC/hiphaseStats/"},
        mode: 'copy',
        pattern: "*.hiphase.{stats,blocks,summary}.{csv,tsv}"
        )
*/

    input:
    tuple val(meta), val(data)
    // data keys: hifiBam, hifiBai, failBam, failBai, dvVcf, sawfishVcf, str4Vcf, str5AdottoVcf

    output:
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.hiphase.bam"),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.hiphase.bam.bai"),                            emit: hifi_bam

    // optional: absent in --hifiReads mode, where there is no fail alignment.
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.tagFail}.hiphase.bam"),
          path("${meta.id}.${params.genomeVersion}.${params.tagFail}.hiphase.bam.bai"), optional: true,            emit: fail_bam

    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.hiphase.deepvariant.vcf.gz"),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.hiphase.deepvariant.vcf.gz.tbi"),             emit: dv_vcf

    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.hiphase.deepvariant.WES_ROI.vcf.gz"),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.hiphase.deepvariant.WES_ROI.vcf.gz.tbi"),     emit: dv_wes_roi_vcf

    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.hiphase.sawfish.vcf.gz"),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.hiphase.sawfish.vcf.gz.tbi"),                 emit: sawfish_vcf

    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.hiphase.trgt4.STRchive.sorted.vcf.gz"),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.hiphase.trgt4.STRchive.sorted.vcf.gz.tbi"),    emit: trgt4_disease_vcf

    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.hiphase.trgt5.adotto.sorted.vcf.gz"),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.hiphase.trgt5.adotto.sorted.vcf.gz.tbi"),      emit: trgt5_adotto_vcf
/*
    tuple val(meta),
          path("${prefix}.hiphase.stats.csv"),
          path("${prefix}.hiphase.blocks.tsv"),
          path("${prefix}.hiphase.summary.tsv"), emit: hiphase_stats
*/


    script:
    def prefix  = "${meta.id}.${params.genomeVersion}"

    def bamArgs = "--bam ${data.hifiBam} --output-bam ${prefix}.${params.tagHifi}.hiphase.bam"
    if (data.failBam) {
        bamArgs += " --bam ${data.failBam} --output-bam ${prefix}.${params.tagFail}.hiphase.bam"
    }
    """
    hiphase \
    ${bamArgs} \
    --vcf ${data.dvVcf} \
    --output-vcf ${prefix}.${params.tagHifi}.hiphase.deepvariant.vcf.gz \
    --vcf ${data.sawfishVcf} \
    --output-vcf ${prefix}.${params.tagHifi}.hiphase.sawfish.vcf.gz \
    --vcf ${data.str4Vcf} \
    --output-vcf ${prefix}.${params.strTag}.hiphase.trgt4.STRchive.sorted.vcf.gz \
    --vcf ${data.str5AdottoVcf} \
    --output-vcf ${prefix}.${params.strTag}.hiphase.trgt5.adotto.sorted.vcf.gz \
    --reference ${params.genomeFasta} \
    --threads ${task.cpus} \
   #--stats-file ${prefix}.hiphase.stats.csv \
    #--blocks-file ${prefix}.hiphase.blocks.tsv \
    #--summary-file ${prefix}.hiphase.summary.tsv \
    --io-threads ${task.cpus}

    bcftools index -t -f ${prefix}.${params.tagHifi}.hiphase.deepvariant.vcf.gz
    bcftools index -t -f ${prefix}.${params.tagHifi}.hiphase.sawfish.vcf.gz
    bcftools index -t -f ${prefix}.${params.strTag}.hiphase.trgt4.STRchive.sorted.vcf.gz
    bcftools index -t -f ${prefix}.${params.strTag}.hiphase.trgt5.adotto.sorted.vcf.gz

    ${params.gatkExec} SelectVariants \
    -R ${params.genomeFasta} \
    -V ${prefix}.${params.tagHifi}.hiphase.deepvariant.vcf.gz \
    -L ${params.roiBed} \
    -O ${prefix}.${params.tagHifi}.hiphase.deepvariant.WES_ROI.vcf.gz
    """
}


///////////////////////////////////////////////////
////// ------- CNV AND STRUCTURAL VARIANTS ------ /
///////////////////////////////////////////////////

process sawFish2 {
    tag "$meta.id"
    label "high"
    conda "${params.condaEnvs.sawfish2}"

    publishDir (
        path: {"${params.outBase(meta)}/structuralVariants/${meta.id}.sawfishSV/supportingFiles/"}, 
        mode: 'copy',
        pattern: "*.{bedgraph,bw,json,json.gz}")

    publishDir (
        path: {"${params.outBase(meta)}/structuralVariants/${meta.id}.sawfishSV/"},
        mode: 'copy',
        pattern: "${meta.id}.sawfishDiscover")

    // Depth + copy-number files kept centrally for a later panel-of-normals depth reference
    // (germline visualizations, 2026-11-23).
    publishDir (
        path: "${params.lrsStorage}/structuralVariants/sawfishDepthFiles/bigwig/",
        mode: 'copy',
        pattern: "*.sawfishSV.gc_bias_corrected_depth.bw",
        enabled: params.lrsStorageOn)

    publishDir (
        path: "${params.lrsStorage}/structuralVariants/sawfishDepthFiles/bedgraph/",
        mode: 'copy',
        pattern: "*.sawfishSV.copynum.bedgraph",
        enabled: params.lrsStorageOn)

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("*.sawfishSV.*")
    tuple val(meta), path("*.sawfishSV.vcf.gz"), path("*.sawfishSV.vcf.gz.tbi"),      emit: sv_vcf
    tuple val(meta), path("${meta.id}.sawfishDiscover"), val("${data.hifiBam}"),      emit: sv_discover_dir2
    tuple val(meta), path("*.sawfishSV.supporting_reads.json.gz"),                    emit: sv_supporting_reads
    tuple val(meta), path("${meta.id}.sawfishSV/"),                                   emit: sawfish_out_dir
    // ADDED: named emit for the germline summary (section 05, PWS/AS copy number).
    // The file was already produced and published through the "*.sawfishSV.*" glob above.
    tuple val(meta), path("*.sawfishSV.copynum.bedgraph"),                            emit: copynum
    // Named emit for germline_circos (read-depth ring). Already produced and published above.
    tuple val(meta), path("*.sawfishSV.gc_bias_corrected_depth.bw"),                  emit: depth_bw

    script:
    def exclude = params.genome == "hg38" ? "--cnv-excluded-regions ${params.sawfishExcludeRegions}" : ""
    // FAIL-CLOSED: throws rather than silently assuming XX.
    //def sex     = params.sawfishExpectedCn(meta)
    def sex     = expectedCnFlag(meta)
    def prefix  = "${meta.id}.${params.genomeVersion}.${params.tagHifi}"
    """
    sawfish discover \
    --threads ${task.cpus} \
    --ref ${params.genomeFasta} \
    --bam ${data.hifiBam} \
    $exclude \
    $sex \
    --output-dir ${meta.id}.sawfishDiscover

    sawfish joint-call \
    --threads ${task.cpus} \
    --report-supporting-reads \
    --sample ${meta.id}.sawfishDiscover \
    --output-dir ${meta.id}.sawfishSV

    mv ${meta.id}.sawfishSV/genotyped.sv.vcf.gz            ${prefix}.sawfishSV.vcf.gz
    mv ${meta.id}.sawfishSV/genotyped.sv.vcf.gz.tbi        ${prefix}.sawfishSV.vcf.gz.tbi
    mv ${meta.id}.sawfishSV/supporting_reads.json.gz       ${prefix}.sawfishSV.supporting_reads.json.gz
    mv ${meta.id}.sawfishSV/samples/*/gc_bias_corrected_depth.bw ${prefix}.sawfishSV.gc_bias_corrected_depth.bw
    mv ${meta.id}.sawfishSV/samples/*/depth.bw             ${prefix}.sawfishSV.depth.bw
    mv ${meta.id}.sawfishSV/samples/*/copynum.bedgraph     ${prefix}.sawfishSV.copynum.bedgraph
    mv ${meta.id}.sawfishSV/samples/*/copynum.summary.json ${prefix}.sawfishSV.copynum.summary.json
    """
}

process svdb_SawFish {
    tag "$meta.id"
    label "low"
    conda "${params.condaEnvs.svdb}"

    // No lrsStorage copy with --latestVersions or --skipLrsStorage (params.lrsStorageOn, conf/germline.config).
    publishDir (
        path: "${params.lrsStorage}/structuralVariants/sawfish/", 
        mode: 'copy',
        pattern: "*.sawfishSV.hiphase.svdb.vcf*",
        enabled: params.lrsStorageOn)
    
    publishDir (
        path: {"${params.outBase(meta)}/structuralVariants/"},
        mode: 'copy',
        pattern: "*.sawfishSV.hiphase.svdb.*")

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("*.sawfishSV.hiphase.svdb.*")
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.sawfishSV.hiphase.svdb.AF_below10pct.vcf.gz"),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.sawfishSV.hiphase.svdb.AF_below10pct.vcf.gz.tbi"), emit: sawfishAF10
    // Full SVDB-annotated VCF (INFO/OCC, INFO/FRQ on every record): germline summary section 05.
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.sawfishSV.hiphase.svdb.vcf.gz"),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.sawfishSV.hiphase.svdb.vcf.gz.tbi"),             emit: svdb_vcf

    script:
    def prefix = "${meta.id}.${params.genomeVersion}.${params.tagHifi}"
    // svdb_fastquery (svdb 2.12 on sawfishSvdb212; plain svdb with --svdbLatest false) + the extra query (lrsFunctions.nf svdbQueryScript)
    """
    ${svdbQueryScript(data.sawfish_vcf, "${prefix}.sawfishSV.hiphase.svdb.vcf")}

    bgzip ${prefix}.sawfishSV.hiphase.svdb.vcf
    bcftools index -t ${prefix}.sawfishSV.hiphase.svdb.vcf.gz

    bcftools view -e 'INFO/FRQ>0.1' ${prefix}.sawfishSV.hiphase.svdb.vcf.gz \
    -Oz -o ${prefix}.sawfishSV.hiphase.svdb.AF_below10pct.vcf.gz

    bcftools index -t ${prefix}.sawfishSV.hiphase.svdb.AF_below10pct.vcf.gz
    """
}

// TEST PHASE (--svdbCompare; not with --svdbLatest false): the shadow arm of the svdb_fastquery trial.
// Plain svdb queries the fast arm's output again with its own tags (OCC_PLAIN/FRQ_PLAIN), so one VCF
// holds both annotations, and svdb_compare_tags.py checks every site: PASS when all pairs are identical
// and every record plain svdb dropped has FRQ > 1. Plain svdb takes ~15 h per sample on the
// 1,143-sample DB; nothing downstream waits for it. Failures are ignored (conf/germline.config section 8).
process svdb_SawFish_shadow {
    tag "$meta.id"
    label "low"
    conda "${params.condaEnvs.svdb}"
    maxForks params.svdbShadowMaxForks

    publishDir (
        path: {"${params.outBase(meta)}/structuralVariants/svdbCompare/"},
        mode: 'copy')

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path("*.sawfishSV.hiphase.svdb.fastVsPlain.vcf.gz"), path("*.sawfishSV.hiphase.svdb.fastVsPlain.vcf.gz.tbi")
    path("*.svdbCompare.summary.tsv"), emit: summary
    path("*.svdbCompare.{json,records.tsv}")

    script:
    def prefix = "${meta.id}.${params.genomeVersion}.${params.tagHifi}"
    """
    svdb --query \
    --query_vcf ${vcf} \
    --sqdb ${params.sawfishSvdb} \
    --out_occ OCC_PLAIN \
    --out_frq FRQ_PLAIN > ${prefix}.sawfishSV.hiphase.svdb.fastVsPlain.vcf

    bgzip ${prefix}.sawfishSV.hiphase.svdb.fastVsPlain.vcf
    bcftools index -t ${prefix}.sawfishSV.hiphase.svdb.fastVsPlain.vcf.gz

    python ${params.lrsCustomToolsBase}/svdb/svdb_compare_tags.py \
    --fast ${vcf} \
    --shadow ${prefix}.sawfishSV.hiphase.svdb.fastVsPlain.vcf.gz \
    --out-prefix ${prefix}.sawfishSV.hiphase \
    --sample ${meta.id}
    """
}

process sawFish2_jointCall_all {
    label "high"
    conda "${params.condaEnvs.sawfish2}"

    input:
    val(x)

    output:
    tuple path("*.sawfishSV_jointCall.vcf.gz"), path("*.sawfishSV_jointCall.vcf.gz.tbi"), emit: sv_jointCall_vcf

    script:
    """
    sawfish joint-call \
    --threads ${task.cpus} \
    ${x} \
    --output-dir ${params.rundir}.sawfishSV_jointCall

    mv ${params.rundir}.sawfishSV_jointCall/genotyped.sv.vcf.gz     ${params.rundir}.${params.genomeVersion}.${params.tagHifi}.sawfishSV_jointCall.vcf.gz
    mv ${params.rundir}.sawfishSV_jointCall/genotyped.sv.vcf.gz.tbi ${params.rundir}.${params.genomeVersion}.${params.tagHifi}.sawfishSV_jointCall.vcf.gz.tbi
    """
}

process svdb_sawFish2_jointCall_all {
    label "low"
    conda "${params.condaEnvs.svdb}"

    publishDir (
        path: "${params.outputDirBase}/jointCalls_All/",
        mode: 'copy',
        pattern: "*_jointCall.svdb.*")

    input:
    tuple path(vcf), path(idx)

    output:
    path("*_jointCall.svdb.*")

    script:
    def prefix = "${params.rundir}.${params.genomeVersion}.${params.tagHifi}"
    """
    ${svdbQueryScript(vcf, "${prefix}.sawfishSV_jointCall.svdb.vcf")}

    bgzip ${prefix}.sawfishSV_jointCall.svdb.vcf
    bcftools index -t ${prefix}.sawfishSV_jointCall.svdb.vcf.gz

    bcftools view -e 'INFO/FRQ>0.1' ${prefix}.sawfishSV_jointCall.svdb.vcf.gz \
    -Oz -o ${prefix}.sawfishSV_jointCall.svdb.AF_below10pct.vcf.gz

    bcftools index -t ${prefix}.sawfishSV_jointCall.svdb.AF_below10pct.vcf.gz
    """
}

process sawFish2_jointCall_caseID {
    tag "$meta.caseID"
    label "high"
    conda "${params.condaEnvs.sawfish2}"

    // FIX: pattern was "*.sawfishSV.hiphase.svdb.*", which never matched this
    // process's outputs — nothing was ever published.
    
    publishDir (
        path: {"${params.outBase(meta)}/jointCalls/"},
        mode: 'copy',
        pattern: "*.sawfishSV_jointCall.vcf.gz*")
    
    publishDir (
        path: {"${params.outBase(meta)}/documents/"}, 
        mode: 'copy',
        pattern: "*.csv")

    input:
    tuple val(meta), path(manifest)

    output:
    tuple val(meta), path("*.sawfishSV_jointCall.vcf.gz"), path("*.sawfishSV_jointCall.vcf.gz.tbi"), emit: sv_jointCall_caseID_vcf
    tuple val(meta), path("${manifest}")

    script:
    def prefix = "${meta.caseID}.${params.genomeVersion}.${params.tagHifi}"
    """
    sawfish joint-call \
    --threads ${task.cpus} \
    --sample-csv ${manifest} \
    --output-dir ${meta.caseID}.sawfishSV_jointCall

    mv ${meta.caseID}.sawfishSV_jointCall/genotyped.sv.vcf.gz     ${prefix}.sawfishSV_jointCall.vcf.gz
    mv ${meta.caseID}.sawfishSV_jointCall/genotyped.sv.vcf.gz.tbi ${prefix}.sawfishSV_jointCall.vcf.gz.tbi
    """
}

process svdb_sawFish2_jointCall_caseID {
    tag "$meta.caseID"
    label "low"
    conda "${params.condaEnvs.svdb}"

    publishDir (
        path: {"${params.outBase(meta)}/jointCalls/"},
        mode: 'copy',
        pattern: "*_jointCall.svdb.*")

    input:
    tuple val(meta), path(vcf), path(idx)

    output:
    path("*_jointCall.svdb.*")
    tuple val(meta),
          path("${meta.caseID}.${params.genomeVersion}.${params.tagHifi}.sawfishSV_jointCall.svdb.AF_below10pct.vcf.gz"),
          path("${meta.caseID}.${params.genomeVersion}.${params.tagHifi}.sawfishSV_jointCall.svdb.AF_below10pct.vcf.gz.tbi"), emit: sawfish_caseID_AF10

    script:
    def prefix = "${meta.caseID}.${params.genomeVersion}.${params.tagHifi}"
    """
    ${svdbQueryScript(vcf, "${prefix}.sawfishSV_jointCall.svdb.vcf")}

    bgzip ${prefix}.sawfishSV_jointCall.svdb.vcf
    bcftools index -t ${prefix}.sawfishSV_jointCall.svdb.vcf.gz

    bcftools view -e 'INFO/FRQ>0.1' ${prefix}.sawfishSV_jointCall.svdb.vcf.gz \
    -Oz -o ${prefix}.sawfishSV_jointCall.svdb.AF_below10pct.vcf.gz

    bcftools index -t ${prefix}.sawfishSV_jointCall.svdb.AF_below10pct.vcf.gz
    """
}

process svTopo {
    tag "$meta.id"
    label "medium"
    conda "${params.condaEnvs.svtopo}"

    publishDir (
        path: {"${params.outBase(meta)}/structuralVariants/SVtopo/"},
        mode: 'copy')

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("${meta.id}.svtopo_out/")

    script:
    def exclude = params.genome == "hg38" ? "--exclude-regions ${params.sawfishExcludeRegions}" : ""
    """
    mkdir ${meta.id}.svtopo_out

    svtopo \
    --bam ${data.bam} \
    --vcf ${data.sawfish_vcf} \
    --variant-readnames ${data.sawfish_reads} \
    --prefix ${meta.id} \
    $exclude \
    --svtopo-dir ${meta.id}.svtopo_out/

    svtopovz \
    --svtopo-dir ${meta.id}.svtopo_out/ \
    --genes ${params.gencodeV36Gtf} \
    --image-type jpg

    mv ${meta.id}.svtopo_out/index.html ${meta.id}.svtopo_out/${meta.id}.sawfishSV.svtopo.html
    """
}

process svTopo_filtered {
    tag "$meta.id"
    label "high"
    conda "${params.condaEnvs.svtopo}"

    publishDir (
        path: {"${params.outBase(meta)}/structuralVariants/SVtopo_filtered/"},
        mode: 'copy')

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("${meta.id}.svtopo_out/")

    script:
    def exclude = params.genome == "hg38" ? "--exclude-regions ${params.sawfishExcludeRegions}" : ""
    """
    mkdir ${meta.id}.svtopo_out

    svtopo \
    --bam ${data.bam} \
    --vcf ${data.sawfish10_vcf} \
    --variant-readnames ${data.sawfish_reads} \
    --prefix ${meta.id} \
    $exclude \
    --svtopo-dir ${meta.id}.svtopo_out/

    svtopovz \
    --svtopo-dir ${meta.id}.svtopo_out/ \
    --genes ${params.gencodeV36Gtf} \
    --image-type jpg

    mv ${meta.id}.svtopo_out/index.html ${meta.id}.svtopo_out/${meta.id}.sawfishSV.svtopo.html
    """
}


///////////////////////////////////////////////////
/////// --- PSEUDOGENES, REPEATS, MITO --- ////////
///////////////////////////////////////////////////

process mitorsaw {
    tag "$meta.id"
    label "medium"
    conda "${params.condaEnvs.mitorsaw}"

    publishDir (
        path: {"${params.outBase(meta)}/specialAnalysis/mitochondrialVariants/"},
        mode: 'copy')

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("*.mitorsaw.*")

    script:
    def prefix = "${meta.id}.${params.genomeVersion}.${params.tagHifi}"
    """
    mitorsaw haplotype \
    --reference ${params.genomeFasta} \
    --bam ${data.bam} \
    --output-vcf ${prefix}.mitorsaw.vcf.gz \
    --output-hap-stats ${prefix}.mitorsaw.hapstats.json
    """
}


process trgt4_diseaseSTRs {
    tag "$meta.id"
    label "low"
    conda "${params.condaEnvs.trgt4}"

    publishDir (
        path: {"${params.outBase(meta)}/repeatExpansions/TRGT/bam"},
        mode: 'copy',
        pattern: "*.sorted.ba*")
    
    publishDir (
        path: "${params.lrsStorage}/repeatExpansions/TRGT/diseaseSTRs/",
        mode: 'copy',
        pattern: "*.sorted.vcf.*",
        enabled: params.lrsStorageOn)

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.trgt4.STRchive.sorted.vcf.gz"),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.trgt4.STRchive.sorted.vcf.gz.tbi"), emit: str4_vcf
    
    tuple val(meta), path("*.sorted.*")
   
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.trgt4.STRchive.sorted.bam"),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.trgt4.STRchive.sorted.bam.bai"),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.trgt4.STRchive.sorted.vcf.gz"),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.trgt4.STRchive.sorted.vcf.gz.tbi"), emit: trgt_full

    script:
    def karyotype = karyotypeFlag(meta)
    def prefix    = "${meta.id}.${params.genomeVersion}.${params.strTag}.trgt4.STRchive"
    def merged    = "${meta.id}.${params.genomeVersion}.AllReads.pbmm2.merged.bam"

    """
    # ---- merge HiFi + failed reads into a single allReads BAM (TRGT4 has no --fail-reads)
    samtools merge \
    --threads ${task.cpus} \
    -c -p \
    -o ${merged} \
    ${data.hifiBam} ${data.failBam}

    samtools index -@ ${task.cpus} ${merged}

    trgt genotype \
    --genome ${params.genomeFasta} \
    --repeats ${params.trDiseaseCatalog} \
    --reads ${merged} \
    $karyotype \
    --min-read-quality 0 \
    --output-prefix ${prefix}

    bcftools sort -Oz -o ${prefix}.sorted.vcf.gz ${prefix}.vcf.gz
    bcftools index -t ${prefix}.sorted.vcf.gz

    samtools sort -o ${prefix}.sorted.bam ${prefix}.spanning.bam
    samtools index ${prefix}.sorted.bam
    """
}

process trgt4_diseaseSTRs_plots {
    tag "$meta.id"
    label "low"
    conda "${params.condaEnvs.trgt4}"

    publishDir (
        path: {"${params.outBase(meta)}/repeatExpansions/TRGT/Plots/"},
        mode: 'copy',
        pattern: "*.{pdf,png,svg}")

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("*.{pdf,png,svg}"), emit: plots

    script:
    def geneList = params.puretargetPlotGenes.join(' ')
    def prefix   = "${meta.id}.${params.genomeVersion}.${params.strTag}"
    """
    for gene in ${geneList}; do
      trgt plot \
      --genome ${params.genomeFasta} \
      --repeats ${params.trDiseaseCatalog} \
      --vcf ${data.vcf} \
      --spanning-reads ${data.bam} \
      --repeat-id \$gene \
      --squished \
      -o ${prefix}.\$gene.allele.pdf

      trgt plot \
      --genome ${params.genomeFasta} \
      --repeats ${params.trDiseaseCatalog} \
      --vcf ${data.vcf} \
      --spanning-reads ${data.bam} \
      --repeat-id \$gene \
      --plot-type waterfall \
      -o ${prefix}.\$gene.waterfall.pdf
    done
    """
}

process trgt4_diseaseSTRs_plots_meth {
    tag "$meta.id"
    label "medium"
    conda "${params.condaEnvs.trgt4}"

    publishDir (
        path: {"${params.outBase(meta)}/repeatExpansions/TRGT/METHplots/"},
        mode: 'copy',
        pattern: "*.{pdf,png,svg}")

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("*.{pdf,png,svg}"), emit: plots

    script:
    def prefix = "${meta.id}.${params.genomeVersion}.${params.strTag}"
    """
    trgt plot \
    --genome ${params.genomeFasta} \
    --repeats ${params.trDiseaseCatalog} \
    --vcf ${data.vcf} \
    --spanning-reads ${data.bam} \
    --repeat-id FXS_FMR1 \
    --show meth \
    --squished \
    --max-allele-reads 75 \
    -o FXS_FMR1.${prefix}.METH.alleleSquished.pdf

    trgt plot \
    --genome ${params.genomeFasta} \
    --repeats ${params.trDiseaseCatalog} \
    --vcf ${data.vcf} \
    --spanning-reads ${data.bam} \
    --repeat-id FXS_FMR1 \
    --plot-type waterfall \
    --show meth \
    --max-allele-reads 75 \
    -o FXS_FMR1.${prefix}.METH.waterfall.pdf
    """
}

process trgt5_all_adotto {
    tag "$meta.id"
    label "intermediate"
    conda "${params.condaEnvs.trgt51}"

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/repeatExpansions/TRGT5_all/adotto/"},
        mode: 'copy',
        pattern: "*.LPS.txt")

    publishDir (
        path: "${params.lrsStorage}/repeatExpansions/TRGT5_all/adotto_LPS/",
        mode: 'copy',
        pattern: "*.LPS.txt",
        enabled: params.lrsStorageOn)

    publishDir (
        path: "${params.lrsStorage}/repeatExpansions/TRGT5_all/adotto/",
        mode: 'copy',
        pattern: "*.trgt5.adotto.sorted.vcf.*",
        enabled: params.lrsStorageOn)

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/repeatExpansions/TRGT5_all/adotto/"},
        mode: 'copy',
        pattern: "*.sorted.*")
    

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.trgt5.adotto.sorted.vcf.gz"),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.trgt5.adotto.sorted.vcf.gz.tbi"), emit: adotto_vcf

    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.trgt5.adotto.sorted.bam"),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.trgt5.adotto.sorted.bam.bai"), emit: adotto_bam

    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.trgt5.adotto.LPS.txt"),           emit: adotto_LPS

    script:
    def karyotype = karyotypeFlag(meta)
    def failReads = data.failBam ? "--fail-reads ${data.failBam}" : ""
    def prefix    = "${meta.id}.${params.genomeVersion}.${params.strTag}.trgt5.adotto"
    """
    trgt genotype \
    --genome ${params.genomeFasta} \
    --repeats ${params.trAdottoCatalog} \
    --reads ${data.hifiBam} \
    $failReads \
    $karyotype \
    --threads ${task.cpus} \
    --output-prefix ${prefix}

    bcftools sort -Oz -o ${prefix}.sorted.vcf.gz ${prefix}.vcf.gz
    bcftools index -t ${prefix}.sorted.vcf.gz

    samtools sort -o ${prefix}.sorted.bam ${prefix}.spanning.bam
    samtools index ${prefix}.sorted.bam

    ${params.trgtLps} \
    --vcf ${prefix}.sorted.vcf.gz \
    --threads ${task.cpus} > ${prefix}.LPS.txt
    """
}
  //--disable-bam-output \
process trgt5_all_TRexplorer {
    tag "$meta.id"
    label "intermediate"
    conda "${params.condaEnvs.trgt51}"


    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/repeatExpansions/TRGT5_all/trexplorer/"},
        mode: 'copy',
        pattern: "*.sorted.vcf.*")

    publishDir (
        path: "${params.lrsStorage}/repeatExpansions/TRGT5_all/trexplorer/",
        mode: 'copy',
        pattern: "*.sorted.vcf.*",
        enabled: params.lrsStorageOn)

    publishDir (
        path: "${params.lrsStorage}/repeatExpansions/TRGT5_all/trexplorer_LPS/",
        mode: 'copy',
        pattern: "*.LPS.txt",
        enabled: params.lrsStorageOn)

    input:
    tuple val(meta), val(data)

    output:
    
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.trgt5.trexplorer.sorted.vcf.gz"),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.trgt5.trexplorer.sorted.vcf.gz.tbi"), emit: trexplorer_vcf
    
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.trgt5.trexplorer.LPS.txt"),           emit: trexplorer_LPS

    script:
    def karyotype = karyotypeFlag(meta)
    def failReads = data.failBam ? "--fail-reads ${data.failBam}" : ""
    def prefix    = "${meta.id}.${params.genomeVersion}.${params.strTag}.trgt5.trexplorer"
    """
    trgt genotype \
    --genome ${params.genomeFasta} \
    --repeats ${params.trExplorerCatalog} \
    --reads ${data.hifiBam} \
    $failReads \
    $karyotype \
    --threads ${task.cpus} \
    --disable-bam-output \
    --output-prefix ${prefix}

    bcftools sort -Oz -o ${prefix}.sorted.vcf.gz ${prefix}.vcf.gz
    bcftools index -t ${prefix}.sorted.vcf.gz

    ${params.trgtLps} \
    --vcf ${prefix}.sorted.vcf.gz \
    --threads ${task.cpus} > ${prefix}.LPS.txt
    """
}

process trgt5_diseaseSTRs {
    tag "$meta.id"
    label "low"
    conda "${params.condaEnvs.trgt51}"

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/repeatExpansions/TRGT5/bam"},
        mode: 'copy',
        pattern: "*.sorted.ba*")

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/repeatExpansions/TRGT5/diseaseSTRs"},
        mode: 'copy',
        pattern: "*.sorted.vcf*")

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("*.sorted.*")
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.trgt5.STRchive.sorted.bam"),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.trgt5.STRchive.sorted.bam.bai"),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.trgt5.STRchive.sorted.vcf.gz"),
          path("${meta.id}.${params.genomeVersion}.${params.strTag}.trgt5.STRchive.sorted.vcf.gz.tbi"), emit: trgt_full

    script:
    def karyotype = karyotypeFlag(meta)
    def failReads = data.failBam ? "--fail-reads ${data.failBam}" : ""
    def prefix    = "${meta.id}.${params.genomeVersion}.${params.strTag}.trgt5.STRchive"
    """
    trgt genotype \
    --genome ${params.genomeFasta} \
    --repeats ${params.trDiseaseCatalog} \
    --reads ${data.hifiBam} \
    $failReads \
    $karyotype \
    --output-prefix ${prefix}

    bcftools sort -Oz -o ${prefix}.sorted.vcf.gz ${prefix}.vcf.gz
    bcftools index -t ${prefix}.sorted.vcf.gz

    samtools sort -o ${prefix}.sorted.bam ${prefix}.spanning.bam
    samtools index ${prefix}.sorted.bam
    """
}

process trgt5_diseaseSTRs_plots {
    tag "$meta.id"
    label "low"
    conda "${params.condaEnvs.trgt51}"

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/repeatExpansions/TRGT5/Plots/"},
        mode: 'copy',
        pattern: "*.{pdf,png,svg}")

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("*.{pdf,png,svg}"), emit: plots

    script:
    def geneList = params.puretargetPlotGenes.join(' ')
    def prefix   = "${meta.id}.${params.genomeVersion}.${params.strTag}.trgt5"
    """
    for gene in ${geneList}; do
      trgt plot \
      --genome ${params.genomeFasta} \
      --repeats ${params.trDiseaseCatalog} \
      --vcf ${data.vcf} \
      --spanning-reads ${data.bam} \
      --repeat-id \$gene \
      --squished \
      -o ${prefix}.\$gene.allele.pdf

      trgt plot \
      --genome ${params.genomeFasta} \
      --repeats ${params.trDiseaseCatalog} \
      --vcf ${data.vcf} \
      --spanning-reads ${data.bam} \
      --repeat-id \$gene \
      --plot-type waterfall \
      -o ${prefix}.\$gene.waterfall.pdf
    done
    """
}

process trgt5_diseaseSTRs_plots_meth {
    tag "$meta.id"
    label "medium"
    conda "${params.condaEnvs.trgt51}"

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/repeatExpansions/TRGT5/METHplots/"}, 
        mode: 'copy',
        pattern: "*.{pdf,png,svg}")

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("*.{pdf,png,svg}"), emit: plots

    script:
    def prefix = "${meta.id}.${params.genomeVersion}.${params.strTag}.trgt5"
    """
    trgt plot \
    --genome ${params.genomeFasta} \
    --repeats ${params.trDiseaseCatalog} \
    --vcf ${data.vcf} \
    --spanning-reads ${data.bam} \
    --repeat-id FXS_FMR1 \
    --show meth \
    --squished \
    --max-allele-reads 75 \
    -o FXS_FMR1.${prefix}.METH.alleleSquished.pdf

    trgt plot \
    --genome ${params.genomeFasta} \
    --repeats ${params.trDiseaseCatalog} \
    --vcf ${data.vcf} \
    --spanning-reads ${data.bam} \
    --repeat-id FXS_FMR1 \
    --plot-type waterfall \
    --show meth \
    --max-allele-reads 75 \
    -o FXS_FMR1.${prefix}.METH.waterfall.pdf
    """
}

process str_disease_report {
    // TEST PHASE (--skipStrReport): per-sample report of the TRGT disease STR loci with
    // benign / intermediate / pathogenic classes. Cutoffs: local KG Vejle TSV first, then the
    // pinned STRchive release, else sizes only (lrsCustomTools summaryScripts/strReport/).
    // TRGT 5.1 is primary, TRGT 4 is shown alongside. Plot links are relative to
    // newToolsTest/customReports/, so they work there and not in the lrsStorage copy.
    // Reports only the loci TRGT plots are made for (params.puretargetPlotGenes, lrsShared.config).
    label "low"
    tag "$meta.id"
    conda "${params.condaEnvs.somaticSummaryEnv}"        // python3 only (stdlib)

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/customReports/"},
        mode: 'copy',
        pattern: "*.strReport.html")

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/customReports/json/"},
        mode: 'copy',
        pattern: "*.strReport.json")

    publishDir (
        path: "${params.lrsStorage}/clinicalSummaries/germline/json/",
        mode: 'copy',
        pattern: "*.strReport.json",
        enabled: params.lrsStorageOn)

    publishDir (
        path: "${params.lrsStorage}/clinicalSummaries/germline/html/",
        mode: 'copy',
        pattern: "*.strReport.html",
        enabled: params.lrsStorageOn)

    input:
    tuple val(meta), val(data)      // [trgt5Vcf, trgt4Vcf (or null), plots: [published plot file names]]

    output:
    tuple val(meta), path("*.strReport.json"), emit: json
    tuple val(meta), path("*.strReport.html"), emit: html

    script:
    def prefix   = "${meta.id}.${params.genomeVersion}.${params.tagHifi}.strReport"
    def pipeline = "pacbioGermline ${workflow.revision ?: workflow.commitId ?: 'local'}"
    def trgt4    = data.trgt4Vcf ? "--trgt4-vcf ${data.trgt4Vcf}" : ""
    def plots    = (data.plots ?: []).collect { it.toString() }.sort().join('\n')   // published plot names, one per line
    """
    cat > plots.txt <<'END_PLOTS'
${plots}
END_PLOTS

    python3 ${params.strReportPy} \
        --sample-id   ${meta.id} \
        --case-id     ${meta.rekv} \
        --sex         ${meta.sex} \
        --trgt5-vcf   ${data.trgt5Vcf} \
        ${trgt4} \
        --catalog     ${params.trDiseaseCatalog} \
        --cutoffs     ${params.strCutoffs} \
        --strchive    ${params.strchiveLoci} \
        --loci        ${params.puretargetPlotGenes.join(',')} \
        --plots       plots.txt \
        --plot-link   trgt4=../../repeatExpansions/TRGT/Plots \
        --plot-link   trgt4_meth=../../repeatExpansions/TRGT/METHplots \
        --plot-link   trgt5=../repeatExpansions/TRGT5/Plots \
        --plot-link   trgt5_meth=../repeatExpansions/TRGT5/METHplots \
        --pipeline    '${pipeline}' \
        --template    ${params.strReportHtml} \
        --output      ${prefix}
    """
}

process kivvi_d4z4 {
    tag "$meta.id"
    label "medium"

    publishDir (
        path: {"${params.outBase(meta)}/repeatExpansions/Kivvi_D4Z4_contraction/"},
        mode: 'copy')

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.kivviD4Z4")

    script:
    def prefix = "${meta.id}.${params.genomeVersion}.${params.tagHifi}"
    """
    ${params.kivviDir}/kivvi \
    -r ${params.genomeFasta} \
    --bam ${data.bam} \
    -p ${prefix} \
    -o ${prefix}.kivviD4Z4 \
    d4z4
    """
}

// TEST PHASE: pbCall (default on; --skipPbCall). Unphased HiFi BAM, never the fail BAM.
// Binary from params.pbCallBin (lrsShared); output folder versioned by the build
// (data.pbCallVersion, added in PRE_PHASING from the pbcall-v<x.y.z> install folder).
// Failures are ignored (conf/germline.config section 8): a missing
// newToolsTest/pbCall_v<version>/ folder means pbCall failed for that sample.
// --tr-report / --cnv-report get <prefix>.pbCall.tr / .cnv; the glob below takes
// them whether they come out as files or folders. PNGs are published to plots/,
// everything else at the top of the folder (pbCallSaveAs, lrsFunctions.nf).
process pbCall {
    tag "$meta.id"
    label "veryHigh"

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/pbCall_v${data.pbCallVersion}/"},
        mode: 'copy',
        saveAs: { fn -> pbCallSaveAs(fn, false) })

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.pbCall.*"),
          path("${meta.id}.pbCall.version.txt"), emit: pbcall

    script:
    def prefix = prefixHifi(meta)
    // Fail-closed, same contract as karyotypeFlag: male = chrX/chrY haploid outside the PARs.
    def xy
    if (meta.sex == 'male')        xy = '--haploid-xy'
    else if (meta.sex == 'female') xy = ''
    else throw new IllegalStateException(
        "Sample '${meta.id}': meta.sex='${meta.sex}' — refusing to guess haploid X/Y.")
    def extra = params.pbCallArgs ?: ''
    """
    set -eo pipefail

    ${params.pbCallBin} --version > ${meta.id}.pbCall.version.txt 2>&1

    ${params.pbCallBin} \
    -j ${task.cpus} \
    ${xy} \
    --tr-report ${prefix}.pbCall.tr \
    --cnv-report ${prefix}.pbCall.cnv \
    ${extra} \
    ${params.genomeFasta} \
    ${data.hifiBam} \
    ${prefix}.pbCall.vcf.gz

    if [ ! -s ${prefix}.pbCall.vcf.gz ] || [ ! -s ${prefix}.pbCall.vcf.gz.tbi ]; then
        echo "pbCall: ${prefix}.pbCall.vcf.gz or its .tbi is missing or empty" >&2
        exit 1
    fi
    """
}


// TEST PHASE: Kivvi 1.1.0 next to Kivvi 1.0 (kivvi_d4z4 above, unchanged).
// 1.1 has no -r (it carries its own D4Z4 reference) and phases the flanks in
// up to 2 threads. Outputs: <prefix>.kivvi.d4z4.{json,vcf,svg,bam(+bai)}; a sample
// with no reads in D4Z4 gets the JSON and VCF only.
//////////////////////////////////////////////////////////////////////////////
// ASSEMBLY (TEST PHASE, default on; --skipAssembly): subworkflows/ASSEMBLY.nf
// pblab tools from params.pblabDir/bin (lrsShared); reference indexes next to
// params.genomeFasta (<stem>.pai, <stem>.contig.pai). All output in
// newToolsTest/assembly_pblab<release>_pbCall_v<version>/, never in pbCall_v<version>/.
// Folder layout (top level = what is opened in IGV / VarSeq):
//   ./              <prefix>.asmPbCall.vcf.gz(+tbi) and the other non-TR asmPbCall
//                   files (CNV report), pblab.hap1/hap2.contigs.bam(+bai),
//                   pblab.lifted.bam(+bai) with --addAssemblyLiftedBam
//   plots/          asmPbCall *.png
//   repeat/         asmPbCall TR report (*.tr.vcf.gz(+tbi), *.tr.spanning.bam, ...)
//   documents/      <id>.assembly.versions.txt, *.assemblyQC.json, *.assemblyQC.callable.bed
//   fastaContigs/   pblab.hap1/hap2.contigs.fa.gz(+fai, gzi)
// Copy for the contig background in params.assemblyStore: assembly_store, at the end;
// with --assemblyOnly that copy is the only output (nothing in the sample folders).
// samtools/bgzip come from the pbmm2 env (also used for the KI-001 merge).
//////////////////////////////////////////////////////////////////////////////

process assembly_pbhifiasm {
    tag "$meta.id"
    label "veryHigh"
    conda "${params.condaEnvs.pbmm2}"

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/assembly_pblab${data.pblabRelease}_pbCall_v${data.pbCallVersion}/fastaContigs/"},
        mode: 'copy',
        pattern: "*.contigs.fa.gz{,.fai,.gzi}",
        enabled: !params.assemblyOnly)
    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/assembly_pblab${data.pblabRelease}_pbCall_v${data.pbCallVersion}/documents/"},
        mode: 'copy',
        pattern: "*.assembly.versions.txt",
        enabled: !params.assemblyOnly)

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), val(data),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.pblab.hap1.contigs.fa"),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.pblab.hap2.contigs.fa"),
          path("${meta.id}.assembly.versions.txt"), emit: contigs
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.pblab.hap*.contigs.fa.gz*"),
          path("${meta.id}.assembly.versions.txt"), emit: published
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.pblab.hap*.noseq.gfa.gz"), emit: graph

    script:
    def prefix = prefixHifi(meta)
    def bin    = "${params.pblabDir}/bin"
    """
    set -eo pipefail

    {
        echo "pblab release : ${data.pblabRelease}"
        echo "pbhifiasm     : \$(${bin}/pbhifiasm --version 2>&1 | head -1 || true)"
        echo "pbalign       : \$(${bin}/pbalign --version 2>&1 | head -1 || true)"
        echo "pbCall        : \$(${params.pbCallBin} --version 2>&1 | head -1 || true)"
    } > ${meta.id}.assembly.versions.txt

    ${bin}/pbhifiasm \
    -j ${task.cpus} \
    -o ${prefix}.pblab \
    ${data.hifiFofn}

    for h in hap1 hap2; do
        gfa=${prefix}.pblab.bp.\${h}.p_ctg.gfa
        fa=${prefix}.pblab.\${h}.contigs.fa
        [ -s \$gfa ] || { echo "assembly_pbhifiasm: \$gfa is missing or empty" >&2; exit 1; }
        awk -F'\\t' '\$1 == "S" { print ">"\$2; print \$3 }' \$gfa > \$fa
        [ -s \$fa ] || { echo "assembly_pbhifiasm: no contigs in \$gfa" >&2; exit 1; }
        echo "assembly_pbhifiasm: \$h: \$(grep -c '>' \$fa) contigs" >&2
        bgzip -@ ${task.cpus} -c \$fa > \$fa.gz
        samtools faidx \$fa.gz

        # The graph without its sequence (the contigs are in the FASTA): contig lines with
        # their tags, and the read placements. LN is added where the assembler wrote none.
        awk 'BEGIN { FS = OFS = "\\t" }
             \$1 == "S" {
                 len = length(\$3); \$3 = "*"; ln = 0
                 for (i = 4; i <= NF; i++) if (\$i ~ /^LN:i:/) ln = 1
                 if (!ln) \$0 = \$0 OFS "LN:i:" len
             }
             { print }' \$gfa | bgzip -@ ${task.cpus} -c > ${prefix}.pblab.\${h}.noseq.gfa.gz
    done
    """
}


process assembly_contigs {
    tag "$meta.id"
    label "veryHigh"
    conda "${params.condaEnvs.pbmm2}"

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/assembly_pblab${data.pblabRelease}_pbCall_v${data.pbCallVersion}/"},
        mode: 'copy',
        pattern: "*.contigs.bam*",
        enabled: !params.assemblyOnly)

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), val(data),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.pblab.hap1.contigs.bam"),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.pblab.hap2.contigs.bam"),
          path("contigs.pai"), emit: aligned
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.pblab.hap*.contigs.bam"),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.pblab.hap*.contigs.bam.bai"), emit: published

    script:
    def prefix = prefixHifi(meta)
    def bin    = "${params.pblabDir}/bin"
    """
    set -eo pipefail

    # hap1 + hap2 contigs on the reference
    for h in hap1 hap2; do
        [ "\$h" = hap1 ] && fa=${data.hap1Fa} || fa=${data.hap2Fa}
        bam=${prefix}.pblab.\${h}.contigs.bam

        ${bin}/pbalign align \
        -j ${task.cpus} \
        --preset CONTIG \
        --sort \
        ${pblabIndex(params.genomeFasta, 'contig')} \
        \$fa \
        \$bam

        # BAI as <bam>.bai (index here if pbalign wrote none or named it otherwise)
        [ -s \$bam.bai ] || samtools index -@ ${task.cpus} \$bam
    done

    # index of the sample's own contigs (hap1 + hap2), read by the lift
    cat ${data.hap1Fa} ${data.hap2Fa} > contigs.fa
    ${bin}/pbalign index \
    -j ${task.cpus} \
    contigs.fa \
    contigs.pai

    [ -s contigs.pai ] || { echo "assembly_contigs: contigs.pai is missing or empty" >&2; exit 1; }
    """
}


// Assembly QC (report section 06): contiguity, reference coverage per haplotype,
// diploid callable regions, clinical loci and rearrangement / gap flags, from the
// contigs and their alignments only (lrsCustomTools assemblyQC/assembly_qc.py,
// python3 + pysam: the whatshap env). Minutes per sample; the N gaps are read
// from params.genomeFasta on every run (no cache file next to the genome).
process assembly_qc {
    tag "$meta.id"
    label "low"
    conda "${params.condaEnvs.whatshap}"

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/assembly_pblab${data.pblabRelease}_pbCall_v${data.pbCallVersion}/documents/"},
        mode: 'copy',
        pattern: "*.assemblyQC.{json,callable.bed}",
        enabled: !params.assemblyOnly)

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.assemblyQC.json"), emit: json
    tuple val(meta), path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.assemblyQC.callable.bed"), emit: callable

    script:
    def prefix = prefixHifi(meta)
    """
    python3 ${params.assemblyQcPy} \
    --sample ${meta.id} \
    --hap1-fai ${data.hap1Fa} \
    --hap2-fai ${data.hap2Fa} \
    --hap1-bam ${data.hap1Bam} \
    --hap2-bam ${data.hap2Bam} \
    --reference ${params.genomeFasta} \
    --loci-bed ${params.assemblyQcLoci} \
    --cytobands ${params.assemblyQcCytobands} \
    --segdups ${params.assemblyQcSegdups} \
    --versions ${data.versions} \
    --out ${prefix}
    """
}

// MUC1 coding-VNTR frameshift screen (TEST PHASE, research use; lrsCustomTools muc1VNTR/).
// HiFi (+ fail) hiPhase BAMs and both haplotypes' contigs on the reference; the script reads
// the MUC1 region only. Card + JSON in customReports/, haplotype VNTR FASTA in customReports/muc1VNTR/.
// The JSON is also copied to lrsStorage, next to the STR, Kivvi and summary JSONs.
process muc1_vntr {
    tag "$meta.id"
    label "low"
    conda "${params.condaEnvs.muc1lr}"

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/customReports/"},
        mode: 'copy',
        pattern: "*.muc1VNTR.html")

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/customReports/json/"},
        mode: 'copy',
        pattern: "*.muc1VNTR.json")

    publishDir (
        path: "${params.lrsStorage}/clinicalSummaries/germline/json/",
        mode: 'copy',
        pattern: "*.muc1VNTR.json",
        enabled: params.lrsStorageOn)

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/customReports/muc1VNTR/"},
        mode: 'copy',
        pattern: "*.muc1VNTR.{hap.fa,igv}")

    input:
    tuple val(meta), val(data)      // data: bam, failBam (or null), hap1Bam, hap2Bam (indexed)

    output:
    tuple val(meta), path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.muc1VNTR.json"), emit: json
    path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.muc1VNTR.html"), emit: html
    path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.muc1VNTR.hap.fa"), optional: true, emit: fasta   // none below 4 spanning reads
    path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.muc1VNTR.igv"), optional: true, emit: igv        // IGV bundle (muc1_lr >= 1.1.0)

    script:
    def prefix  = prefixHifi(meta)
    def failArg = data.failBam ? "--fail-reads ${data.failBam}" : ''
    """
    python3 ${params.muc1LrPy} \
    --sample ${meta.id} \
    --reads ${data.bam} \
    ${failArg} \
    --contigs ${data.hap1Bam} ${data.hap2Bam} \
    --region ${params.muc1Region} \
    --units ${params.muc1Units} \
    --json ${prefix}.muc1VNTR.json \
    --hap-fasta ${prefix}.muc1VNTR.hap.fa \
    --igv-dir ${prefix}.muc1VNTR.igv

    python3 ${params.muc1CardPy} \
    --json ${prefix}.muc1VNTR.json \
    --out ${prefix}.muc1VNTR.html
    """
}


process assembly_lift {
    tag "$meta.id"
    label "veryHigh"
    conda "${params.condaEnvs.pbmm2}"

    // Published only with --addAssemblyLiftedBam (~30-45 GB per sample, mirrored too).
    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/assembly_pblab${data.pblabRelease}_pbCall_v${data.pbCallVersion}/"},
        mode: 'copy',
        pattern: "*.pblab.lifted.bam*",
        enabled: params.addAssemblyLiftedBam && !params.assemblyOnly ? true : false)

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), val(data),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.pblab.lifted.bam"), emit: lifted
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.pblab.lifted.bam"),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.pblab.lifted.bam.bai"), emit: published

    script:
    def prefix = prefixHifi(meta)
    def bin    = "${params.pblabDir}/bin"
    """
    set -eo pipefail

    ${bin}/pbalign align \
    -j ${task.cpus} \
    --sort \
    --assembly-index ${data.contigsPai} \
    --assembly-bam ${data.hap1Bam},${data.hap2Bam} \
    ${pblabIndex(params.genomeFasta, 'reads')} \
    ${data.hifiFofn} \
    ${prefix}.pblab.lifted.bam

    # BAI as <bam>.bai (index here if pbalign wrote none or named it otherwise)
    [ -s ${prefix}.pblab.lifted.bam.bai ] || samtools index -@ ${task.cpus} ${prefix}.pblab.lifted.bam
    """
}


process assembly_pbCall {
    tag "$meta.id"
    label "veryHigh"

    // PNGs -> plots/, TR report -> repeat/, VCF + CNV report at the top (pbCallSaveAs).
    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/assembly_pblab${data.pblabRelease}_pbCall_v${data.pbCallVersion}/"},
        mode: 'copy',
        saveAs: { fn -> pbCallSaveAs(fn, true) },
        enabled: !params.assemblyOnly)

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.asmPbCall.*"), emit: pbcall
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.asmPbCall.vcf.gz"),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.asmPbCall.vcf.gz.tbi"), emit: vcf

    script:
    def prefix = prefixHifi(meta)
    // Same options as the reads-only pbCall process (Spec 6) plus --asm-bam.
    def xy
    if (meta.sex == 'male')        xy = '--haploid-xy'
    else if (meta.sex == 'female') xy = ''
    else throw new IllegalStateException(
        "Sample '${meta.id}': meta.sex='${meta.sex}' — refusing to guess haploid X/Y.")
    def extra = params.pbCallArgs ?: ''
    """
    set -eo pipefail

    ${params.pbCallBin} \
    -j ${task.cpus} \
    ${xy} \
    --asm-bam ${data.hap1Bam},${data.hap2Bam} \
    --tr-report ${prefix}.asmPbCall.tr \
    --cnv-report ${prefix}.asmPbCall.cnv \
    ${extra} \
    ${params.genomeFasta} \
    ${data.liftedBam} \
    ${prefix}.asmPbCall.vcf.gz

    if [ ! -s ${prefix}.asmPbCall.vcf.gz ] || [ ! -s ${prefix}.asmPbCall.vcf.gz.tbi ]; then
        echo "assembly_pbCall: ${prefix}.asmPbCall.vcf.gz or its .tbi is missing or empty" >&2
        exit 1
    fi
    """
}


// Assembly store: the only process that writes to it, after the assembly QC and the calls,
// so a sample is stored whole or not at all. The stored files pass through as links
// (scratch off, includeInputs) and are copied by publishDir. An assembly below the quality
// cutoffs (assemblyQuality, lrsFunctions.nf) comes with its QC files only, for failedQC/.
// The JSON lists what must be in the store, with sizes, so a reader can check that every
// copy finished; family and proband are for counting one person per family.
process assembly_store {
    tag "$meta.id"
    label "low"
    scratch false

    publishDir (
        path: {assemblyStoreRoot(data.pblabRelease)},
        mode: 'copy',
        saveAs: { fn -> "${assemblyStoreFolder(fn, data.pbCallVersion, quality.pass)}/${fn}" })

    input:
    tuple val(meta), val(data), val(quality), path(files)   // data: hifiFofn, pblabRelease, pbCallVersion

    output:
    tuple val(meta), val(quality),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.assemblySample.json"), emit: json
    path("${meta.id}.*", includeInputs: true, emit: stored)

    script:
    def json    = { v -> groovy.json.JsonOutput.toJson(v) }
    // samplesheet field 7 (internal reference) groups a family; 'noInfo' = single sample
    def family  = (meta.intRef && meta.intRef.toString() != 'noInfo') ? meta.intRef.toString() : null
    def proband = (meta.proband == 'T') ? true : (meta.proband == 'F') ? false : null
    def listed  = [files].flatten().collect { p ->
        "${assemblyStoreFolder(p.name, data.pbCallVersion, quality.pass)}/${p.name}".toString()
    }.sort()
    """
    set -eo pipefail

    hifiBytes=0
    while read -r f || [ -n "\$f" ]; do
        [ -n "\$f" ] || continue
        hifiBytes=\$(( hifiBytes + \$(stat -L -c %s "\$f") ))
    done < ${data.hifiFofn}

    fileList=''
    for f in ${listed.join(' ')}; do
        bytes=\$(stat -L -c %s "\${f##*/}")
        fileList="\$fileList\${fileList:+,}"\$'\\n'"    {\\"folder\\": \\"\${f%%/*}\\", \\"name\\": \\"\${f##*/}\\", \\"bytes\\": \$bytes}"
    done

    cat > ${prefixHifi(meta)}.assemblySample.json << END_JSON
    {
      "schema": "assemblyStore.sample/1",
      "sample": ${json(meta.id.toString())},
      "sex": ${json(meta.sex)},
      "family_id": ${json(family)},
      "proband": ${json(proband)},
      "genome_version": ${json(params.genomeVersion.toString())},
      "pblab_release": ${json(data.pblabRelease)},
      "pbcall_version": ${json(data.pbCallVersion)},
      "hifi_bam_bytes": \$hifiBytes,
      "passed_qc": ${json(quality.pass)},
      "hap1_n50_bp": ${json(quality.hap1N50)},
      "hap2_n50_bp": ${json(quality.hap2N50)},
      "diploid_callable": ${json(quality.callable)},
      "cutoffs": {"min_n50_mb": ${json(params.assemblyMinN50Mb)}, "min_diploid_callable": ${json(params.assemblyMinCallable)}},
      "failed_because": ${json(quality.reasons)},
      "source": "pipeline",
      "created": "\$(date +%Y-%m-%dT%H:%M:%S%z)",
      "files": [\$fileList
      ]
    }
    END_JSON
    """
}


process kivvi_d4z4_v11 {
    tag "$meta.id"
    label "medium"
    conda "${params.condaEnvs.kivvi11}"

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/repeatExpansions/kivvi_v1.1/"},
        mode: 'copy')

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.kivvi.d4z4.*"), emit: d4z4

    script:
    def prefix = "${meta.id}.${params.genomeVersion}.${params.tagHifi}"
    """
    kivvi --version
    kivvi \
    --bam ${data.bam} \
    --prefix ${prefix} \
    --out . \
    d4z4 \
    --threads 2
    """
}

process paraphase {
    tag "$meta.id"
    label "medium"
    conda "${params.condaEnvs.paraphaseMinimap2}"

    publishDir (
        path: {"${params.outBase(meta)}/specialAnalysis/paraphase3/"}, 
        mode: 'copy')

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.hiphase.paraphase/*")

    script:
    def prefix = "${meta.id}.${params.genomeVersion}.${params.tagHifi}"
    """
    paraphase \
    -b ${data.bam} \
    --reference ${params.genomeFasta} \
    -t ${task.cpus} \
    -o ${prefix}.hiphase.paraphase

    python ${params.pythonScripts}/flatten_paraphaseSMN.py \
    --json ${prefix}.hiphase.paraphase/${meta.id}.paraphase.json \
    --out  ${prefix}.hiphase.paraphase/${prefix}.paraphase.flattened.tsv

    python ${params.pythonScripts}/flatten_paraphaseSMN.py \
    --json ${prefix}.hiphase.paraphase/${meta.id}.paraphase.json \
    --loci SMN1,PMS2,IKBKG \
    --out  ${prefix}.hiphase.paraphase/${prefix}.paraphase.flattened.SMN_PMS2_IKBKG.tsv
    """
}

process paraphase4 {
    tag "$meta.id"
    label "lowCPU"
    conda "${params.condaEnvs.paraphase40}"

    publishDir (
        path: {"${params.outBase(meta)}/specialAnalysis/paraphase4/"},
        mode: 'copy')

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.hiphase.paraphase/*")
    tuple val(meta), path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.paraphase.json"), emit: paraphase_json

    script:
    def prefix = "${meta.id}.${params.genomeVersion}.${params.tagHifi}"
    """
    paraphase \
    -b ${data.bam} \
    --reference ${params.genomeFasta} \
    -t ${task.cpus} \
    -o ${prefix}.hiphase.paraphase

    cp ${prefix}.hiphase.paraphase/${meta.id}.paraphase.json ${prefix}.paraphase.json
    """
}

process starphase {
    tag "$meta.id"
    label "medium"
    conda "${params.condaEnvs.starphase}"

    publishDir (
        path: {"${params.outBase(meta)}/specialAnalysis/starphase/"},
        mode: 'copy')

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.starphase.*")

    script:
    def prefix = "${meta.id}.${params.genomeVersion}.${params.tagHifi}"
    """
    pbstarphase diplotype \
    --database ${params.starphaseDb} \
    --bam ${data.bam} \
    --reference ${params.genomeFasta} \
    --vcf ${data.dv_vcf} \
    --sv-vcf ${data.sawfish_vcf} \
    --pharmcat-tsv ${prefix}.starphase.diplotypes_for_pharmCAT.tsv \
    --output-calls ${prefix}.starphase.json

    java -jar ${params.pharmcatJar} \
    -po ${prefix}.starphase.diplotypes_for_pharmCAT.tsv \
    -vcf ${data.dv_vcf} \
    -bf ${prefix}.starphase.pharmCAT \
    -o .
    """
}


///////////////////////////////////////////////////
/// TRIO: variant prioritization — Exomiser 14.1.0 /
///////////////////////////////////////////////////

process exo14_2508_exome {
    label "medium"
    tag "$meta.caseID"

    publishDir (
        path: {"${params.outBase(meta)}/exomiser14_2508/exomiser/"},
        mode: 'copy')

    publishDir (
        path: {"${params.outBase(meta)}/documents/"},
        mode: 'copy',
        pattern: "*.{hpo.txt,yml,ped}")

    input:
    tuple val(meta), path(vcf), path(idx), path(hpo), path(samplesheet)

    output:
    path("*.{html,tsv,vcf,json,hpo.txt,yml,ped}")

    script:
    """
    python3 ${params.pythonScripts}/make_ped_and_family_v2.py \
    --samplesheet ${samplesheet} \
    --vcf ${vcf} \
    --caseid ${meta.caseID} \
    --hpo ${hpo}

    java -jar ${params.exomiserJar} \
    --sample ${meta.caseID}-family.yml \
    --analysis ${params.exomiserExomeYml} \
    --spring.config.location=${params.exomiserSpringDir}

    mv results/* .
    mv exomiser_tmp.html         ${meta.caseID}.exo14_2508.html
    mv exomiser_tmp.variants.tsv ${meta.caseID}.exo14_2508.Variants.tsv
    mv exomiser_tmp.genes.tsv    ${meta.caseID}.exo14_2508.Genes.tsv
    mv exomiser_tmp.json         ${meta.caseID}.exo14_2508.json
    """
}

process exo14_2508_genome {
    label "medium"
    tag "$meta.caseID"

    publishDir (
        path: {"${params.outBase(meta)}/exomiser14_2508/genomiser/"},
        mode: 'copy')

    input:
    tuple val(meta), path(vcf), path(idx), path(hpo), path(samplesheet)

    output:
    path("*.{html,tsv,vcf,json}")

    script:
    """
    python3 ${params.pythonScripts}/make_ped_and_family_v2.py \
    --samplesheet ${samplesheet} \
    --vcf ${vcf} \
    --caseid ${meta.caseID} \
    --hpo ${hpo}

    java -jar ${params.exomiserJar} \
    --sample ${meta.caseID}-family.yml \
    --analysis ${params.exomiserGenomeYml} \
    --spring.config.location=${params.exomiserSpringDir}

    mv results/* .
    mv exomiser_tmp.html         ${meta.caseID}.genomiser14_2508.html
    mv exomiser_tmp.variants.tsv ${meta.caseID}.genomiser14_2508.Variants.tsv
    mv exomiser_tmp.genes.tsv    ${meta.caseID}.genomiser14_2508.Genes.tsv
    mv exomiser_tmp.json         ${meta.caseID}.genomiser14_2508.json
    """
}

process exo14_2508_SV {
    label "medium"
    tag "$meta.caseID"

    publishDir (
        path: {"${params.outBase(meta)}/exomiser14_2508/exomiserStructuralVariants/"},
        mode: 'copy')

    input:
    tuple val(meta), path(vcf), path(idx), path(hpo), path(samplesheet)

    output:
    path("*.{html,tsv,vcf,json,hpo.txt,yml,ped}")

    script:
    """
    zcat ${vcf} | sed 's/^##fileformat=VCFv4\\.4/##fileformat=VCFv4.2/' | bgzip > ${meta.caseID}.sawfish.forExomiser.vcf.gz

    python3 ${params.pythonScripts}/make_ped_and_family_v2.py \
    --samplesheet ${samplesheet} \
    --vcf ${meta.caseID}.sawfish.forExomiser.vcf.gz \
    --caseid ${meta.caseID} \
    --hpo ${hpo}

    java -jar ${params.exomiserJar} \
    --sample ${meta.caseID}-family.yml \
    --analysis ${params.exomiserExomeYml} \
    --spring.config.location=${params.exomiserSpringDir}

    mv results/* .
    mv exomiser_tmp.html         ${meta.caseID}.SVs.exo14_2508.html
    mv exomiser_tmp.variants.tsv ${meta.caseID}.SVs.exo14_2508.Variants.tsv
    mv exomiser_tmp.genes.tsv    ${meta.caseID}.SVs.exo14_2508.Genes.tsv
    mv exomiser_tmp.json         ${meta.caseID}.SVs.exo14_2508.json
    """
}


///////////////////////////////////////////////////
/////// ------- METHYLATION ------- ///////////////
///////////////////////////////////////////////////

process methBatNEW_pileup {
    tag "$meta.id"
    label "intermediateCPU"
    conda "${params.condaEnvs.methbatV1}"

    publishDir (
        path: {"${params.outBase(meta)}/specialAnalysis/methylationNEW/5mC_pileup/"},
        mode: 'copy',
        pattern: "*.5mC.bed.*")

    publishDir (
        path: {"${params.outBase(meta)}/specialAnalysis/methylationNEW/5mC_bedgraphs/"},
        mode: 'copy',
        pattern: "*.5mC.bedgraph.*")

    publishDir (
        path: "${params.lrsStorage}/methylationNEW/5mC_pileup/",
        mode: 'copy',
        pattern: "*.5mC.bed.*",
        enabled: params.lrsStorageOn)

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("*.met.*"), path("*.5mC.bedgraph.*")
    tuple val(meta), path("*.5mC.bed.gz"),  path("*.5mC.bed.gz.tbi"),  emit: mC5
    tuple val(meta), path("*.5hmC.bed.gz"), path("*.5hmC.bed.gz.tbi"), emit: hmC5
    tuple val(meta), path("*.6mA.bed.gz"),  path("*.6mA.bed.gz.tbi"),  emit: mA6

    script:
    def prefix = "${meta.id}.${params.genomeVersion}.${params.tagHifi}"
    """
    methbat pileup \
    --threads ${task.cpus} \
    --input-bam ${data.bam} \
    --output-prefix ${prefix}.met.pileup

    zgrep "Total" ${prefix}.met.pileup.5mC.bed.gz | \
    cut -f 1-3,7 | \
    bgzip > ${prefix}.5mC.bedgraph.gz

    tabix -p bed ${prefix}.5mC.bedgraph.gz
    """
}

process methBatNEW_profile_single {
    tag "$meta.id"
    label "low"
    conda "${params.condaEnvs.methbatV1}"

    publishDir (
        path: {"${params.outBase(meta)}/specialAnalysis/methylationNEW/"},
        mode: 'copy',
        pattern: "*.met.5mC.*")

    publishDir (
        path: "${params.lrsStorage}/methylationNEW/5mC_CGI_profiles/",
        mode: 'copy',
        pattern: "*.profile.tsv",
        enabled: params.lrsStorageOn)

    input:
    tuple val(meta), path(data), path(tbi)

    output:
    tuple val(meta), 
        path("*.5mC.cpgIslands.profile.tsv"),       emit: cgiProfile
    
    tuple val(meta), 
        path("*.5mC.segments.*"),                   emit: segments
    
    tuple val(meta),
         path("*.met.5mC.imprintingReport.tsv"),    emit: icReport

    script:
    def prefix = "${meta.id}.${params.genomeVersion}.${params.tagHifi}"
    """
    methbat profile \
    --input-regions ${params.methCpGRegions} \
    --input-pileup ${data} \
    --output-region-profile ${prefix}.met.5mC.cpgIslands.profile.tsv

    methbat segment \
    --input-pileup ${data} \
    --output-prefix ${prefix}.met.5mC.segments

    methbat report \
    --input-pileup ${data} \
    --input-regions ${params.methICRegions} \
    --output-report ${prefix}.met.5mC.imprintingReport.tsv
    """
}


// pb-CpG-tools-style IGV tracks (combined / hap1 / hap2 bigWig) from the MethBat 5mC pileup,
// replacing the bigWigs pb-CpG-tools used to write to specialAnalysis/methylation/BigWigBed/.
// One track per pileup `type` (Total -> combined, hap1, hap2), value = mod_score (0-100 %).
// From MethBat 1.1 on, hap rows exist only where one phase set dominates, so the hap tracks have
// gaps at phase-block overlaps; an unphased sample gets the combined track only.
process methBatNEW_bigwig {
    tag "$meta.id"
    label "low"
    conda "${params.condaEnvs.ucscBigWig}"

    publishDir (
        path: {"${params.outBase(meta)}/specialAnalysis/methylationNEW/5mC_bigwig/"},
        mode: 'copy',
        pattern: "*.5mC.{combined,hap1,hap2}.bw")

    input:
    tuple val(meta), path(pileup), path(tbi)

    output:
    tuple val(meta), path("*.5mC.{combined,hap1,hap2}.bw"),    emit: bigwig

    script:
    def prefix = "${meta.id}.${params.genomeVersion}.${params.tagHifi}"
    """
    cut -f1,2 ${params.genomeFasta}.fai > chrom.sizes

    for track in Total hap1 hap2; do
        name=\$track
        if [ "\$track" = "Total" ]; then name=combined; fi
        zcat ${pileup} \\
        | awk -F'\\t' -v OFS='\\t' -v t=\$track '!/^#/ && \$8==t {print \$1,\$2,\$3,\$7}' \\
        | LC_ALL=C sort -k1,1 -k2,2n -S 1G -T . > \$name.bedgraph
        if [ -s \$name.bedgraph ]; then
            bedGraphToBigWig \$name.bedgraph chrom.sizes ${prefix}.5mC.\$name.bw
        fi
        rm -f \$name.bedgraph
    done
    """
}


///////////////////////////////////////////////////
/////// ------- QUALITY CONTROL ------- ///////////
///////////////////////////////////////////////////

process mosdepthROI {
    tag "$meta.id"
    label "low"
    conda "${params.condaEnvs.mosdepth}"

    publishDir (
        path: {"${params.outBase(meta)}/QC/mosdepth/"},
        mode: 'copy')

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), 
        path("${meta.id}.${params.genomeVersion}_roi.*"), emit: mosdepth_roi
    
    tuple val(meta),  path("*.region.dist.txt"),          emit: multiqc
   
    tuple val(meta),
        path("*.region.dist.txt"),
        path("*.mosdepth.summary.txt"),                       emit: summary
    
    script:
    def callable = params.genome == "hg38" ? "--by ${params.callableRoiBed}" : "--by 1000"
    """
    mosdepth \
    -t ${task.cpus} \
    $callable \
    ${meta.id}.${params.genomeVersion}_roi \
    ${data.hifiBam}
    """
}

process whatsHap_stats {
    tag "$meta.id"
    label "low"
    conda "${params.condaEnvs.whatshap}"

    publishDir (
        path: {"${params.outBase(meta)}/QC/whatsHap/"},
        mode: 'copy')

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("${meta.id}.whatshap.stats.tsv"), emit: multiqc

    script:
    """
    whatshap stats \
    ${data.dv_vcf} \
    --tsv=${meta.id}.whatshap.stats.tsv
    """
}

process bcftools_stats {
    tag "$meta.id"
    label "low"

    publishDir (
        path: {"${params.outBase(meta)}/QC/bcftools/"},
        mode: 'copy')

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.bcftools.stats.txt"), emit: multiqc

    tuple val(meta),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.bcftools.stats.txt"),
          path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.filterCounts.tsv"),   emit: forSummary

    script:
    def prefix = "${meta.id}.${params.genomeVersion}.${params.tagHifi}"
    """
    bcftools query -f '%FILTER\\n' ${data.dv_vcf} \
    | sort \
    | uniq -c \
    | sort -k1,1nr \
    | awk 'BEGIN{OFS="\\t"; print "#filter","count"} {print \$2, \$1}' \
    > ${prefix}.filterCounts.tsv

    bcftools stats \
    --threads ${task.cpus} \
    -f PASS \
    -s - \
    -F ${params.genomeFasta} \
    ${data.dv_vcf} \
    > ${prefix}.bcftools.stats.txt
    """
}


process cramino {
    tag "$meta.id"
    label "low"
    conda "${params.condaEnvs.cramino}"

    publishDir (
        path: {"${params.outBase(meta)}/QC/cramino/"},
        mode: 'copy')

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.craminoQC.txt"),emit: multiqc

    script:
    """
    cramino \
    -t ${task.cpus} \
    --karyotype \
    --phased \
    ${data.bam} > ${meta.id}.${params.genomeVersion}.${params.tagHifi}.craminoQC.txt
    """
}

process nanoStat {
    tag "$meta.id"
    label "low"
    conda "${params.condaEnvs.nanostats}"

    publishDir (
        path:{"${params.outBase(meta)}/QC/nanoStat/"},
        mode: 'copy')

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.nanostat.txt"), emit: multiqc

    script:
    """
    NanoStat \
    -t ${task.cpus} \
    -n ${meta.id}.${params.genomeVersion}.${params.tagHifi}.nanostat.txt \
    --bam ${data.hifiBam}
    """
}

process multiQC {
    tag { params.layoutMode in params.caseLayouts ? meta.caseID : meta.id }
    label "low"
    conda "${params.condaEnvs.multiqc}"

    publishDir (
        path: {"${params.outBase(meta)}/QC/"},
        mode: 'copy')

    input:
    tuple val(meta), path(qcfiles)

    output:
    path("*MultiQC*.html")

    script:
    def reportName = (params.layoutMode in params.caseLayouts) ? "${meta.caseID}.MultiQC.DNA.html" : "${meta.id}.MultiQC.DNA.html"
    """
    mkdir -p qc_in
    cp -L ${qcfiles} qc_in/

    multiqc \
    -c ${params.multiqcConfig} \
    -f -q qc_in \
    -n ${reportName}
    """
}

process collect_germline_summary {
    label "low"
    tag "$meta.id"
    conda "${params.condaEnvs.somaticSummaryEnv}"        // needs pyyaml only - its in our somaticSummary conda env

    // customReports/ shows the HTML reports only; JSON and YAML go to json/ and yaml/
    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/customReports/"},
        mode: 'copy',
        pattern: "*.summaryGermline.html")

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/customReports/json/"},
        mode: 'copy',
        pattern: "*.summaryGermline.json")

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/customReports/yaml/"},
        mode: 'copy',
        pattern: "*.summaryGermline.yaml")

    publishDir (
        path: "${params.lrsStorage}/clinicalSummaries/germline/json/",
        mode: 'copy', 
        pattern: "*.summaryGermline.json",
        enabled: params.lrsStorageOn)

    publishDir (
        path: "${params.lrsStorage}/clinicalSummaries/germline/yaml/",
        mode: 'copy',
        pattern: "*.summaryGermline.yaml",
        enabled: params.lrsStorageOn)

    publishDir (
        path: "${params.lrsStorage}/clinicalSummaries/germline/html/",
        mode: 'copy',
        pattern: "*.summaryGermline.html",
        enabled: params.lrsStorageOn)

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), 
    path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.summaryGermline.yaml"), emit: yaml
    tuple val(meta),
    path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.summaryGermline.json"), emit: json
    tuple val(meta),
    path("${meta.id}.${params.genomeVersion}.${params.tagHifi}.summaryGermline.html"), emit: html

    script:
    def prefix = "${meta.id}.${params.genomeVersion}.${params.tagHifi}"
    // Section 06 (assembly QC, TEST PHASE): no flag with --skipAssembly (the report says the
    // route did not run); NO_ASSEMBLY_QC when the route ran but produced no QC for this
    // sample (a step failed and was ignored), which the report shows as missing.
    def asmQc  = params.skipAssembly ? '' : "--assembly-qc ${data.assemblyQc ?: 'NO_ASSEMBLY_QC'}"
    // Section 07 (repeat expansions, TEST PHASE): same pattern for the STR report JSON
    // (needs germline_dna_summary.py >= 261217 for --str-report).
    def strRep = (params.skipSTR || params.skipStrReport) ? '' : "--str-report ${data.strReport ?: 'NO_STR_REPORT'}"
    // Sections 08 (FSHD, Kivvi 1.1 report) and 09 (MUC1 VNTR screen), TEST PHASE: same pattern
    // (needs germline_dna_summary.py >= 261218 for --kivvi-report and --muc1-vntr).
    def kivvi  = params.skipKivvi11 ? '' : "--kivvi-report ${data.kivviReport ?: 'NO_KIVVI_REPORT'}"
    def muc1   = (params.skipAssembly || params.skipMuc1Vntr) ? '' : "--muc1-vntr ${data.muc1Vntr ?: 'NO_MUC1_VNTR'}"
    """
    python3 ${params.germlineSummaryPy} \
        --qc-thresholds       ${params.germlineQcThresholds} \
        --case-id             ${meta.rekv} \
        --npn                 ${meta.id} \
        --gender              ${meta.sex} \
        --testlist            ${meta.testlist} \
        --genome-version      ${params.genomeVersion} \
        --cramino             ${data.cramino} \
        --mosdepth-summary    ${data.mosSummary} \
        --mosdepth-region-dist ${data.mosDist} \
        --bcftools-stats      ${data.bcfStats} \
        --filter-counts       ${data.bcfFilters} \
        --whatshap-stats      ${data.whatshap} \
        --paraphase-json      ${data.paraphase_json} \
        --methbat-imprinting  ${data.icReport} \
        --sawfish-copynum     ${data.sawfishCopynum} \
        --sawfish-vcf         ${data.sawfishVcf} \
        --variant-vcf         ${data.dvVcf} \
        --pws-as-intervals    ${params.germlinePwsAsIntervals} \
        ${asmQc} \
        ${strRep} \
        ${kivvi} \
        ${muc1} \
        --regions             smn1,pms2,rccx \
        --html-template       ${params.germlineSummaryHtml} \
        --output              ${meta.id}.${params.genomeVersion}.${params.tagHifi}.summaryGermline
    """
}

//${meta.id}.${params.genomeVersion}.${params.tagHifi}


process germline_circos {
    label "low"
    tag "$meta.id"
    conda "${params.condaEnvs.circos}"      // lrsCustomTools viz/environment.yml (python3 + playwright/chromium for PNG/SVG)

    // TEST PHASE: HTML next to the germline summary, JSON in json/, PNG/SVG/TSVs in germlineCircos/.
    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/customReports/"},
        mode: 'copy',
        pattern: "*.germlineCircos.html")

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/customReports/json/"},
        mode: 'copy',
        pattern: "*.germlineCircos.json")

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/customReports/germlineCircos/"},
        mode: 'copy',
        pattern: "*.germlineCircos.{png,svg,cnvs.tsv,svs.tsv,depthdev.tsv}")

    input:
    tuple val(meta), val(data)      // data: depthBw, copynum, svdbVcf, dvVcf, summaryJson

    output:
    tuple val(meta), path("*.germlineCircos.html"),     emit: html
    tuple val(meta), path("*.germlineCircos.json"),     emit: json
    tuple val(meta), path("*.germlineCircos.cnvs.tsv"), emit: cnvs
    tuple val(meta), path("*.germlineCircos.svs.tsv"),  emit: svs
    tuple val(meta), path("*.germlineCircos.depthdev.tsv"), emit: depthdev, optional: true   // germline_circos >= 0.4.0
    tuple val(meta), path("*.germlineCircos.png"),      emit: png, optional: true
    tuple val(meta), path("*.germlineCircos.svg"),      emit: svg, optional: true

    script:
    def prefix = "${meta.id}.${params.genomeVersion}.${params.tagHifi}"
    """
    # Chromium for the PNG/SVG is installed inside circosEnv (playwright install chromium)
    export PLAYWRIGHT_BROWSERS_PATH=\${PLAYWRIGHT_BROWSERS_PATH:-\$CONDA_PREFIX/ms-playwright}

    python3 ${params.germlineCircosPy} \\
        --sample   ${meta.id} \\
        --sex      ${meta.sex} \\
        --out      ${prefix}.germlineCircos \\
        --depth-bw ${data.depthBw} \\
        --copynum  ${data.copynum} \\
        --sv-vcf   ${data.svdbVcf} \\
        --dv-vcf   ${data.dvVcf} \\
        --summary-json ${data.summaryJson} \\
        --static   ${params.germlineCircosStatic}
    """
}


// Complex SV report (TEST PHASE, next to SVTopo; lrsCustomTools viz/complex_sv.py): letter segments,
// single reads and, with the assembly, a dot plot of hg38 against the sample's contigs. Starts from the
// SVDB-annotated sawfish calls. Without contigs (--skipAssembly or a failed assembly) the report has no
// dot plots. python3 + pysam: the whatshap env.
process complex_sv {
    label "low"
    tag "$meta.id"
    conda "${params.condaEnvs.whatshap}"

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/customReports/"},
        mode: 'copy',
        pattern: "*.complexSV.html")

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/customReports/json/"},
        mode: 'copy',
        pattern: "*.complexSV.json")

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/customReports/complexSV/"},
        mode: 'copy',
        pattern: "*.complexSV.{events,dropped}.tsv")

    input:
    tuple val(meta), val(data)      // data: bam, svdbVcf, sawfishReads, contigBams + contigFastas (hap1, hap2; null without assembly)

    output:
    tuple val(meta), path("*.complexSV.html"),        emit: html
    tuple val(meta), path("*.complexSV.json"),        emit: json
    tuple val(meta), path("*.complexSV.events.tsv"),  emit: events
    tuple val(meta), path("*.complexSV.dropped.tsv"), emit: dropped

    script:
    def prefix   = prefixHifi(meta)
    def hg38     = params.genome == "hg38" ? "--genes ${params.gencodeV49Gtf} --segdups ${params.assemblyQcSegdups} --exclude-regions ${params.sawfishExcludeRegions}" : ""
    def assembly = data.contigBams ? "--contig-bam ${data.contigBams.join(' ')} --contig-fasta ${data.contigFastas.join(' ')} --reference ${params.genomeFasta}" : ""
    """
    python3 ${params.complexSvPy} \
        --sample ${meta.id} \
        --vcf ${data.svdbVcf} \
        --bam ${data.bam} \
        --supporting-reads ${data.sawfishReads} \
        ${hg38} \
        ${assembly} \
        ${params.complexSvArgs ?: ''} \
        --out ${prefix}.complexSV
    """
}


// TEST PHASE: D4Z4 / FSHD report (JSON + HTML) from the Kivvi 1.1 output.
// lrsCustomTools summaryScripts/kivvi/. Placeholder thresholds until
// params.kivviReportThresholds points at an approved file (the report says so).
process kivvi_report {
    label "low"
    tag "$meta.id"
    conda "${params.condaEnvs.somaticSummaryEnv}"        // python3 only (stdlib)

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/customReports/"},
        mode: 'copy',
        pattern: "*.kivviReport.html")

    publishDir (
        path: {"${params.outBase(meta)}/newToolsTest/customReports/json/"},
        mode: 'copy',
        pattern: "*.kivviReport.json")

    publishDir (
        path: "${params.lrsStorage}/clinicalSummaries/germline/json/",
        mode: 'copy',
        pattern: "*.kivviReport.json",
        enabled: params.lrsStorageOn)

    publishDir (
        path: "${params.lrsStorage}/clinicalSummaries/germline/html/",
        mode: 'copy',
        pattern: "*.kivviReport.html",
        enabled: params.lrsStorageOn)

    input:
    tuple val(meta), path(kivviFiles)       // <prefix>.kivvi.d4z4.* staged together (the VCF header gives the Kivvi version)

    output:
    tuple val(meta), path("*.kivviReport.json"), emit: json
    tuple val(meta), path("*.kivviReport.html"), emit: html

    script:
    def prefix     = "${meta.id}.${params.genomeVersion}.${params.tagHifi}"
    def thresholds = params.kivviReportThresholds ? "--thresholds ${params.kivviReportThresholds}" : ""
    def pipeline   = "pacbioGermline ${workflow.revision ?: workflow.commitId ?: 'local'}"
    """
    python3 ${params.kivviReportPy} \
        --kivvi-json    ${prefix}.kivvi.d4z4.json \
        --sample-id     ${meta.id} \
        --case-id       ${meta.rekv} \
        --pipeline      '${pipeline}' \
        --html-template ${params.kivviReportHtml} \
        ${thresholds} \
        --output        ${prefix}
    """
}
