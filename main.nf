#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

import java.util.Locale

include { pbCallVersion; pblabRelease; pblabIndex; assemblyStoreStatus } from './modules/lrsFunctions.nf'

/*
 * =============================================================================
 * KG Vejle — PacBio HiFi LRS germline pipeline (hg38)
 * =============================================================================
 */

def runDate      = new Date().format('yyMMdd')
def runDateTime  = new Date().format('yyMMdd HH:mm:ss')
def runUser      = System.getenv('USER') ?: 'unknown'
def runID        = "${runDate}.${runUser}"

// pbCall (TEST PHASE, default on): params.pbCallBin is read unless both --skipPbCall
// and --skipAssembly are given.
def runPbCall  = !params.skipPbCall && !params.assemblyOnly
def pbCallText = runPbCall
    ? "on (v${pbCallVersion(params.pbCallBin) ?: '?'})"
    : params.assemblyOnly ? 'off (--assemblyOnly)' : 'off (--skipPbCall)'

// Assembly route (TEST PHASE, default on): params.pblabDir is read unless --skipAssembly is given.
def runAssembly  = !params.skipAssembly
def assemblyText = runAssembly
    ? "on (pblab ${pblabRelease(params.pblabDir) ?: '?'}, pbCall v${pbCallVersion(params.pbCallBin) ?: '?'}" +
      (params.addAssemblyLiftedBam && !params.assemblyOnly ? ', lifted BAM published)' : ')')
    : 'off (--skipAssembly)'
def assemblyStoreText = !runAssembly            ? 'off (--skipAssembly)'
                      : !params.assemblyStoreOn ? "off (${params.latestVersions ? '--latestVersions' : params.skipLrsStorage ? '--skipLrsStorage' : params.pbCallArgs ? '--pbCallArgs' : 'input size gate below the default'})"
                      :                           "${params.assemblyStore} (N50 >= ${params.assemblyMinN50Mb} Mb, " +
                                                  "diploid callable >= ${params.assemblyMinCallable})"

def lrsStorageText = params.lrsStorageOn
    ? params.lrsStorage
    : "off (${params.latestVersions ? '--latestVersions' : '--skipLrsStorage'}), nothing is stored there"

def readModeText = params.assemblyOnly ? 'HiFi only (--assemblyOnly)'
                 : params.failedReads ? 'fail reads only'
                 : params.hifiReads   ? 'HiFi only (TRGT runs without --fail-reads)'
                 : 'HiFi + fail reads, aligned separately'

log.info """\
======================================================
Clinical Genetics Vejle: PacBio LRS v4
======================================================
Run mode      : ${params.assemblyOnly ? 'ASSEMBLY ONLY (output only in the assembly store)' : 'full pipeline'}
Genome        : ${params.genome}
GenomeDir     : ${params.refFilesDir}
Read mode     : ${readModeText}
Read set tag  : ${params.readSet}
STR name tag  : ${params.strTag}
RunID         : ${runID}
Script start  : ${runDateTime}
Genome FASTA  : ${params.genomeFasta}
Archive RAW   : ${params.dataArchive}
OutputDirBase : ${params.outputDirBase}
workDir       : ${workflow.workDir}
layout        : ${params.layoutMode}
project       : ${params.projectName ?: '-'}
lrsStorage    : ${lrsStorageText}
lrsDocuments  : ${params.lrsDocuments}
error mode    : ${params.errorMode}
lrsShared     : ${params.lrsSharedDir}
lrsCustomTools: ${params.lrsCustomToolsBase}
min HiFi GB   : ${params.minHifiGBeff}
pbCall        : ${pbCallText}
Assembly      : ${assemblyText}
Assembly store: ${assemblyStoreText}
"""


///////////////////////////////////////////////////
/////// ------- INPUT VALIDATION ------- //////////
///////////////////////////////////////////////////

if (!params.samplesheet && !params.input && !params.familySS) {
    exit 1, """
    USER INPUT ERROR: provide a samplesheet (--samplesheet) or an input folder
    containing the data to use (--input).
    """.stripIndent()
}

if (!params.samplesheet && params.hpo && !params.familySS) {
    exit 1, """
    USER INPUT ERROR: --hpo requires a samplesheet (--samplesheet) with the
    5 columns caseID, samplename, gender, relation, affection status.
    """.stripIndent()
}

if (params.aligned) {
    exit 1, """
    USER INPUT ERROR: --aligned is no longer supported.
    Run add-on analyses from existing alignments with a standalone script.
    """.stripIndent()
}

// --assemblyOnly: the assembly route alone, stored in params.assemblyStore. Refuse
// combinations that would leave nothing to run or nothing stored.
if (params.assemblyOnly) {
    def refused = [
        [params.latestVersions, "--latestVersions runs store nothing in lrsStorage. The switch does not change " +
                                "the assembly tools, so run without it."],
        [params.skipLrsStorage, "--skipLrsStorage: the assembly store is the only output of --assemblyOnly."],
        [params.pbCallArgs,     "--pbCallArgs can make the calls partial (e.g. --regions), so nothing would be stored."],
        [params.skipAssembly,   "--skipAssembly leaves nothing to run."],
        [params.failedReads,    "--failedReads: the assembly uses HiFi reads."],
        [params.familySS || params.familyDir, "--familySS / --familyDir re-runs have no reads to assemble."],
        [!params.samplesheet,   "a samplesheet (--samplesheet) is required: the assembly calls need the sex."]
    ].findAll { it[0] }.collect { it[1] }
    if (refused) {
        exit 1, "USER INPUT ERROR: --assemblyOnly cannot run like this:\n  - ${refused.join('\n  - ')}"
    }
    if (params.jointCall || params.hpo || params.addAssemblyLiftedBam) {
        log.warn "--jointCall, --hpo and --addAssemblyLiftedBam are ignored with --assemblyOnly."
    }
}
else if (params.assemblyForce) {
    log.warn "--assemblyForce is ignored without --assemblyOnly."
}

// --pbCall and --addAssembly are gone: both run by default.
if (params.pbCall != null) {
    log.warn """
    --pbCall is no longer used and is ignored: pbCall runs by default.
    Use --skipPbCall to switch it off.
    """.stripIndent()
}
if (params.addAssembly != null) {
    log.warn """
    --addAssembly is no longer used and is ignored: the assembly route runs by
    default. Use --skipAssembly to switch it off.
    """.stripIndent()
}

if (runPbCall || runAssembly) {
    def flag = runPbCall ? 'pbCall (default on; --skipPbCall to switch off)'
                         : 'the assembly route (default on; --skipAssembly to switch off)'
    if (!params.pbCallBin) {
        exit 1, """
        CONFIG ERROR: ${flag} needs params.pbCallBin (set in lrsShared).
        """.stripIndent()
    }
    if (!file(params.pbCallBin.toString()).exists()) {
        exit 1, """
        CONFIG ERROR: ${flag}: params.pbCallBin '${params.pbCallBin}' does not exist.
        """.stripIndent()
    }
    if (!pbCallVersion(params.pbCallBin)) {
        exit 1, """
        CONFIG ERROR: ${flag}: no version in params.pbCallBin '${params.pbCallBin}'.
        Expected .../pbcall-v<x.y.z>/bin/pbcall (the version names the output folder).
        """.stripIndent()
    }
}

// Assembly route (TEST PHASE, default on): pblab install + both reference indexes must exist.
if (runAssembly) {
    if (!params.pblabDir) {
        exit 1, """
        CONFIG ERROR: the assembly route needs params.pblabDir (set in lrsShared).
        Use --skipAssembly to run without it.
        """.stripIndent()
    }
    if (!pblabRelease(params.pblabDir)) {
        exit 1, """
        CONFIG ERROR: assembly route: no release in params.pblabDir '${params.pblabDir}'.
        Expected .../pblab-<YYYYMMDD>[...] (the release names the output folder).
        """.stripIndent()
    }
    def pblabNeeded = [
        "${params.pblabDir}/bin/pbhifiasm",
        "${params.pblabDir}/bin/pbalign",
        pblabIndex(params.genomeFasta, 'reads'),
        pblabIndex(params.genomeFasta, 'contig')
    ]
    def pblabMissing = pblabNeeded.findAll { !file(it.toString()).exists() }
    if (pblabMissing) {
        exit 1, """
        CONFIG ERROR: assembly route: missing ${pblabMissing.join(', ')}
        (use --skipAssembly to run without the assembly route)
        Indexes are built by hand next to the genome FASTA, once per pblab release:
          pbalign index <fasta> <stem>.pai
          pbalign index --preset CONTIG <fasta> <stem>.contig.pai
        """.stripIndent()
    }
}

if (params.addAssemblyLiftedBam && !runAssembly) {
    log.warn "--addAssemblyLiftedBam is ignored with --skipAssembly."
}

if (params.allReads) {
    log.warn """
    --allReads is deprecated. HiFi and fail reads are now aligned separately and
    TRGT consumes both via --fail-reads. The flag is ignored; the default
    behaviour is what you want. Use --hifiReads for HiFi-only.
    """.stripIndent()
}


///////////////////////////////////////////////////
/////// ------- SAMPLESHEET PARSING ------- ///////
///////////////////////////////////////////////////

def ssBaseName = params.ssBase

def sexFromGender = { gender, sampleId ->
    switch ((gender ?: '').toString().trim().toLowerCase()) {
        case ['m', 'male']:
            return 'male'
        case ['k', 'f', 'female']:
            return 'female'
        default:
            throw new IllegalArgumentException(
                "Sample ${sampleId}: gender field is '${gender}', expected M or K. " +
                "Fix the samplesheet — the pipeline will not guess a karyotype.")
    }
}


if (params.samplesheet && !params.customSS && !params.jointSS) {

    channel.fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(sep: '\t')
        .map { row ->
            def (rekv, npn, material, testlist, gender, proband, intRef) = row[0].tokenize('_')
            def groupKey = (intRef == 'noInfo') ? 'single' : intRef
            def sex      = sexFromGender(gender, npn)
            def meta = [
                id       : npn,
                testlist : testlist,
                material : material,
                gender   : gender,
                sex      : sex,
                proband  : proband,
                intRef   : intRef,
                rekv     : rekv,
                groupKey : groupKey,
                ssBase   : ssBaseName ]
            // --project: every sample is one case (joint calling, MultiQC)
            if (params.projectName) meta.caseID = params.projectName
            meta
        }
        .set { samplesheet_full }

    samplesheet_full
        .branch { row ->
            singleSample : (row.groupKey == 'single')
            multiSample  : true
        }
        .set { samplesheetBranch }
}

if (params.samplesheet && (params.jointSS || params.familySS || params.customSS)) {

    channel.fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(sep: '\t')
        .map { row ->
            def (rekv, npn, material, testlist, gender, proband, intRef) = row
            def sex = sexFromGender(gender, npn)

            def meta = [
                rekv     : rekv,
                id       : npn,
                material : material,
                testlist : testlist,
                gender   : gender,
                sex      : sex,
                proband  : proband,
                intRef   : intRef,
                ssBase   : ssBaseName,
                groupKey : intRef
            ]
            tuple(intRef, meta)
        }
        .groupTuple()
        .flatMap { intRef, metas ->

            // --project: the project name (samplesheet name) is the caseID of every sample, so the
            // whole project is one case; no proband is needed per intRef then.
            def caseID
            if (params.projectName) {
                caseID = params.projectName
            }
            else {
                def probands = metas.findAll { it.proband == 'T' }
                assert probands && probands.size() >= 1 : "No proband (T) found for intRef=${intRef}"

                def anchor = probands[0]
                caseID = "${anchor.rekv}_${anchor.testlist}_${intRef}"
            }

            metas.collect { m ->
                def relation = (m.proband == 'T') ? 'index'
                             : (m.gender  == 'M') ? 'pater'
                             : (m.gender  == 'K') ? 'mater'
                             : 'unknown_relation'

                m + [ caseID: caseID, relation: relation ]
            }
        }
        .set { samplesheet_full }
}


///////////////////////////////////////////////////
/////// ------- INPUT DISCOVERY ------- ///////////
///////////////////////////////////////////////////

// -------------------------------------------------------------------------
// uBAM discovery
// -------------------------------------------------------------------------
def inputBam
def root = params.input ?: params.dataArchive

if (params.hifiReads) {
    inputBam = params.input ? "${root}/**/*.hifi_reads.*.bam" : "${root}/**/hifi_reads/*.hifi_reads.*.bam"
}
else if (params.failedReads) {
    inputBam = params.input ? "${root}/**/*.fail_reads.*.bam" : "${root}/**/failed_reads/*.fail_reads.*.bam"
}
else {
    inputBam = params.input ? "${root}/**/*.bam" : "${root}/**/*_reads/*.bam"
}

channel.fromPath(inputBam, followLinks: true).set { rawBam }

if (params.samplesheet) {

    rawBam
        .map { bam ->
            def id = bam.baseName
            def (samplenameFull, pacbioID, readset, barcode) = id.tokenize('.')
            def (samplename, material, testlist, gender)     = samplenameFull.tokenize('_')
            tuple([id: samplename], bam)
        }
        .groupTuple(sort: true)
        .map { meta, bams ->
            long   totalBytes = (bams.sum { it.size() } as long)
            double totalGB    = totalBytes / (1024.0 * 1024 * 1024)
            tuple(meta + [nBams: bams.size(), totalsizeGB: totalGB], bams)
        }
        .branch { meta, bam ->
            UNASSIGNED : (meta.id =~ /UNASSIGNED/)
            samples    : true
        }
        .set { ubam_input }

    ubam_input.samples
        .map { meta, bam -> tuple(meta.id, meta, bam) }
        .set { ubam_input_samples }

    if (params.singleOnly) {
        samplesheetBranch.singleSample.map { row -> tuple(row.id, row) }.set { samplesheet_join }
    }
    else if (params.intrefOnly) {
        samplesheetBranch.multiSample.map { row -> tuple(row.id, row) }.set { samplesheet_join }
    }
    else {
        samplesheet_full.map { row -> tuple(row.id, row) }.set { samplesheet_join }
    }

    samplesheet_join
        .join(ubam_input_samples)
        .map { samplename, metaSS, metaData, bam -> tuple(metaSS + metaData, bam) }
        .set { ubam_ss_merged }

    // ---- summary lines -------------------------------------------------
    def summaryLine = { meta ->
        def gb = String.format(Locale.US, "%.2f", (meta.totalsizeGB as double))
        "${meta.id}\t${meta.nBams}\t${params.inputReadSet}\t${gb}\t${meta.testlist}"
    }
    def withHeader = { lines ->
        (["sample\tbamcount\treadSet\ttotal_gb\ttestlist"] + lines).join("\n")
    }

    ubam_ss_merged.map { meta, bams -> summaryLine(meta) }.collect()
        .map(withHeader).set { ubam_size_summary_ch }

    // ---- size gate -----------------------------------------------------
    ubam_ss_merged
        .branch { meta, bams ->
            keep : (meta.totalsizeGB as double) >= params.minHifiGBeff
            drop : true
        }
        .set { ubam_ss_merged_size_split }

    ubam_ss_merged_size_split.drop.map { meta, bams -> summaryLine(meta) }.collect()
        .map(withHeader).set { ubam_size_dropped_ch }

    ubam_ss_merged_size_split.keep.map { meta, bams -> summaryLine(meta) }.collect()
        .map(withHeader).set { ubam_size_keep_ch }

    // meta.sex was validated at parse time; nothing more to do here.
    ubam_ss_merged_size_split.keep.set { finalUbamInput }
}

if (!params.samplesheet) {

    rawBam
        .map { bam ->
            def id = bam.baseName
            def (samplenameFull, pacbioID, readset, barcode) = id.tokenize('.')
            def (instrument, runDateRaw, runTime)            = pacbioID.tokenize('_')
            def (samplename, material, testlist, gender)     = samplenameFull.tokenize('_')
            def meta = [
                id       : samplename,
                caseID   : params.projectName ?: "${runDateRaw}_${testlist}",
                gender   : gender,
                rundate  : runDateRaw,
                testlist : testlist,
                rekv     : 'noRekv',
                groupKey : 'single'
            ]
            tuple(meta, bam)
        }
        .groupTuple(sort: true)
        .map { meta, bams ->
            long   totalBytes = (bams.sum { it.size() } as long)
            double totalGB    = totalBytes / (1024.0 * 1024 * 1024)
            tuple(meta + [nBams: bams.size(), totalsizeGB: totalGB], bams)
        }
        .branch { meta, bam ->
            UNASSIGNED : (meta.id =~ /UNASSIGNED/)
            samples    : true
        }
        .set { ubam_input }

    ubam_input.samples.set { finalUbamInput }
}


///////////////////////////////////////////////////
/////// ------- MODULES / SUBWORKFLOWS ------- ////
///////////////////////////////////////////////////

include {
        write_input_summary;
        write_dropped_samples_summary;
        write_analyzed_samples_summary;
        symlinks_ubam_dropped;
        hiPhaseTwoAln;
        muc1_vntr;
        create_fofn;
        } from './modules/dnaModules.nf'

include { PREPROCESS }            from './subworkflows/PREPROCESS.nf'
include { PRE_PHASING }           from './subworkflows/PRE_PHASING.nf'
include { ASSEMBLY }              from './subworkflows/ASSEMBLY.nf'
include { POST_PHASING }          from './subworkflows/POST_PHASING.nf'
include { FAMILY_ANALYSIS }       from './subworkflows/FAMILY_ANALYSIS.nf'
include { FAMILY_ANALYSIS_ENTRY } from './subworkflows/FAMILY_ANALYSIS.nf'


///////////////////////////////////////////////////
/////// ------- MAIN WORKFLOW ------- /////////////
///////////////////////////////////////////////////

workflow {

    // --assemblyOnly: uBAMs -> ASSEMBLY -> assembly store, then stop. No sample folder, no
    // mirror and no LabWare run summaries. Samples already in the store (same pblab
    // release), or that failed its quality cutoffs with the same input, are left out
    // unless --assemblyForce is given.
    if (params.assemblyOnly) {
        def infoDir = file("${params.outputDirBase}/runInfo/${params.dateStamp}_${params.ssBase}")
        // Lists of an earlier launch today: onComplete must only see this launch.
        file("${infoDir}/assemblyOnly.samples.txt").delete()
        file("${infoDir}/assemblyOnly.stored.txt").delete()
        file("${infoDir}/assemblyOnly.failedQC.txt").delete()

        finalUbamInput
            .map { meta, bams ->
                tuple(meta, bams, assemblyStoreStatus(meta, bams))
            }
            .set { assemblyOnlyInput }

        assemblyOnlyInput
            .map { meta, bams, status -> tuple(meta, status) }
            .mix(ubam_ss_merged_size_split.drop.map { meta, bams -> tuple(meta, 'too_small') })
            .map { meta, status ->
                def gb = String.format(Locale.US, '%.2f', (meta.totalsizeGB as double))
                "${meta.id}\t${meta.nBams}\t${gb}\t${status}"
            }
            .collectFile(name: 'assemblyOnly.samples.txt', newLine: true, sort: true, storeDir: infoDir,
                         seed: "sample\tbamcount\thifi_gb\tstatus")
            .subscribe { f ->
                def rows  = f.readLines().drop(1).collect { it.tokenize('\t') }
                def skip  = rows.findAll { it[3] == 'already_stored' }.collect { it[0] }
                def bad   = rows.findAll { it[3] == 'failed_before' }.collect { it[0] }
                def small = rows.findAll { it[3] == 'too_small' }.collect { "${it[0]} (${it[2]} GB)" }
                log.info "Assembly only: ${rows.count { it[3] == 'run' }} sample(s) to run, ${skip.size()} already in the store" +
                         (skip ? " (left out; --assemblyForce runs them again): ${skip.join(', ')}" : '')
                if (bad) {
                    log.warn "Assembly only: ${bad.size()} sample(s) failed the quality cutoffs before with the same input, not run " +
                             "(--assemblyForce runs them again): ${bad.join(', ')}"
                }
                if (small) {
                    log.warn "Assembly only: ${small.size()} sample(s) below ${params.minHifiGBeff} GB HiFi (--minHifiGB), not run: ${small.join(', ')}"
                }
            }

        create_fofn(assemblyOnlyInput
            .filter { meta, bams, status -> status == 'run' }
            .map    { meta, bams, status -> tuple(meta, bams) })

        ASSEMBLY(create_fofn.out.hifiReads)

        ASSEMBLY.out.stored
            .filter { meta, quality, json -> quality.pass }
            .map    { meta, quality, json -> meta.id }
            .collectFile(name: 'assemblyOnly.stored.txt', newLine: true, sort: true, storeDir: infoDir)
        ASSEMBLY.out.stored
            .filter { meta, quality, json -> !quality.pass }
            .map    { meta, quality, json -> "${meta.id}\t${quality.reasons.join('; ')}" }
            .collectFile(name: 'assemblyOnly.failedQC.txt', newLine: true, sort: true, storeDir: infoDir)
        return
    }

    // Record this run's own sample output folders. onComplete mirrors only
    // these, never the whole tree, so output of other runs (still running, or
    // failed) is not exposed in the shared patient area.
    finalUbamInput
        .map { meta, bams -> params.outBase(meta).toString() }
        .unique()
        .collectFile(name: 'sampleOutputDirs.txt', newLine: true, sort: true,
                     storeDir: "${params.outputDirBase}/runInfo/${params.dateStamp}_${params.ssBase}")

    if (params.samplesheet) {
        write_input_summary(ubam_size_summary_ch)
        write_analyzed_samples_summary(ubam_size_keep_ch)
        write_dropped_samples_summary(ubam_size_dropped_ch)
        symlinks_ubam_dropped(ubam_ss_merged_size_split.drop)
    }

    PREPROCESS(finalUbamInput)

    PRE_PHASING(PREPROCESS.out.alignedFinal)

    // Assembly route (TEST PHASE, default on; --skipAssembly): same HiFi reads, next to
    // PRE_PHASING; output only in newToolsTest/assembly_pblab<release>_pbCall_v<version>/.
    def assemblyQc_ch      = Channel.empty()
    def assemblyContigs_ch = Channel.empty()
    def assemblySeq_ch     = Channel.empty()      // tuple(meta, [hap1/hap2 contigs BAM], [hap1/hap2 contigs FASTA]) for complex_sv
    if (!params.skipAssembly) {
        ASSEMBLY(PREPROCESS.out.hifiFofn)
        assemblyQc_ch      = ASSEMBLY.out.asmQc
        assemblyContigs_ch = ASSEMBLY.out.contigs
        assemblySeq_ch     = ASSEMBLY.out.contigs
            .join(ASSEMBLY.out.contigFasta)
            .map { meta, bams, bais, fastas -> tuple(meta, [bams].flatten().sort(false) { it.name }, fastas) }
    }

    hiPhaseTwoAln(PRE_PHASING.out.hiphaseInput)

    hiPhaseTwoAln.out.hifi_bam
        .join(hiPhaseTwoAln.out.fail_bam, remainder: true)
        .map { meta, bam, bai, failBam, failBai ->
            tuple(meta, [bam: bam, bai: bai, failBam: failBam, failBai: failBai])
        }
        .join(hiPhaseTwoAln.out.dv_vcf)
        .join(hiPhaseTwoAln.out.sawfish_vcf)
        .join(PRE_PHASING.out.sawfish_supporting_reads)
        .map { meta, aln, dv_vcf, dv_idx, sv_vcf, sv_idx, sv_jsonReads ->
            tuple(meta, aln + [
                dv_vcf        : dv_vcf,
                dv_idx        : dv_idx,
                sawfish_vcf   : sv_vcf,
                sawfish_idx   : sv_idx,
                sawfish_reads : sv_jsonReads
            ])
        }
        .set { phasedAll }

    // MUC1 VNTR frameshift screen (TEST PHASE, needs the assembly; --skipMuc1Vntr). Joined on
    // meta.id: a sample whose assembly route failed gets no MUC1 card (inner join).
    def muc1Json_ch = Channel.empty()      // tuple(meta, muc1VNTR.json) for summary section 09
    if (!params.skipAssembly && !params.skipMuc1Vntr) {
        phasedAll
            .map { meta, data -> tuple(meta.id, meta, data) }
            .join(assemblyContigs_ch.map { meta, bams, bais ->
                def b = [bams].flatten().sort(false) { it.name }       // hap1, hap2
                tuple(meta.id, b[0], b[1])
            })
            .map { id, meta, data, hap1Bam, hap2Bam ->
                tuple(meta, [bam: data.bam, failBam: data.failBam, hap1Bam: hap1Bam, hap2Bam: hap2Bam])
            }
            .set { muc1_input_ch }
        muc1_vntr(muc1_input_ch)
        muc1Json_ch = muc1_vntr.out.json
    }

    POST_PHASING(
        phasedAll,
        PRE_PHASING.out.sawfish_supporting_reads,
        PRE_PHASING.out.sawfish_copynum,
        PRE_PHASING.out.sawfish_depth_bw,
        PRE_PHASING.out.mosdepth,
        PRE_PHASING.out.mosdepthSummary,
        PRE_PHASING.out.nanoStat,
        assemblyQc_ch,
        PRE_PHASING.out.strReport,
        muc1Json_ch,
        assemblySeq_ch
    )

    if (params.hpo) {
        channel.fromPath(params.hpo, checkIfExists: true).set { hpo_ch }
    } else {
        Channel.empty().set { hpo_ch }
    }

    if (params.samplesheet) {
        channel.fromPath(params.samplesheet, checkIfExists: true).set { ss_ch }
    } else {
        Channel.empty().set { ss_ch }
    }

    if (params.jointCall || params.jointSS) {

        // Manifests are written to the run's runInfo dir rather than launchDir,
        // so they are recoverable as provenance after the run.
        def manifestDir = file("${params.outputDirBase}/runInfo/${params.dateStamp}_${params.ssBase}/manifests")
        manifestDir.mkdirs()

        PRE_PHASING.out.sawfish_discover_dir      // tuple(meta, discoverDir, hifiBamPath)
            .map { meta, dir, bam ->
                assert meta.caseID : "Joint calling requested but sample ${meta.id} has no caseID. Use --jointSS or --project."
                tuple(meta.caseID, tuple(meta, "${dir.toString()}, ${bam.toString()}"))
            }
            .groupTuple()
            .map { caseID, records ->
                def anchorMeta = records[0][0]
                def content    = records.collect { it[1] }.join('\n') + '\n'
                def mf         = manifestDir.resolve("${caseID}.sawFishJointCall.manifest.csv")
                mf.text        = content
                tuple(anchorMeta, mf)
            }
            .set { sawfish_jointCall_manifest_ch }

        PRE_PHASING.out.dv_gvcf
            .map { meta, gvcf, tbi ->
                assert meta.caseID : "Joint calling requested but sample ${meta.id} has no caseID."
                tuple(meta.caseID, tuple(meta, gvcf.toString()))
            }
            .groupTuple()
            .map { caseID, records ->
                def anchorMeta = records[0][0]
                def content    = records.collect { it[1] }.join('\n') + '\n'
                def mf         = manifestDir.resolve("${caseID}.glnexus.manifest")
                mf.text        = content
                tuple(anchorMeta, mf)
            }
            .set { glnexus_manifest_ch }

        FAMILY_ANALYSIS(
            glnexus_manifest_ch,
            sawfish_jointCall_manifest_ch,
            hpo_ch,
            ss_ch
        )
    }
}


///////////////////////////////////////////////////
/////// ------- COMPLETION ------- ////////////////
///////////////////////////////////////////////////

workflow.onComplete {

    // ---- failure manifest ---------------------------------------------------
    // params.errorMode = 'cohort' lets a bad sample be skipped so a large run
    // can finish. That is only acceptable if the skip is recorded somewhere a
    // human will see it.
    //def failed = (workflow.stats.failedCount ?: 0) + (workflow.stats.ignoredCount ?: 0)
    // Ignored tasks are split by process: test-phase processes
    // (params.testPhaseProcesses, conf/germline.config section 8) are listed in
    // TEST_PHASE_FAILED_TASKS.txt and do not hold back the mirror; any other
    // ignored task (errorMode 'cohort') still writes FAILED_TASKS.txt and stops it.
    // If the per-process counts cannot be read, every ignored task counts as
    // failed (the behavior before this split).
    def failed           = workflow.stats.ignoredCount ?: 0
    def failedByProcess  = [:]
    def testFailedByProc = [:]
    try {
        // --assemblyOnly: the assembly route is the whole run, so its failures count.
        def testPhase = (params.assemblyOnly ? [] : (params.testPhaseProcesses ?: [])) as List
        workflow.stats.processes.findAll { it.ignored > 0 }.each { rec ->
            def simpleName = rec.name.toString().tokenize(':').last()
            if (simpleName in testPhase) testFailedByProc[rec.name] = rec.ignored
            else                         failedByProcess[rec.name]  = rec.ignored
        }
        failed = (failedByProcess.values().sum() ?: 0) as int
    }
    catch (Exception e) {
        log.warn "Could not read per-process task counts (${e.message}); every ignored task counts as failed."
        failedByProcess  = [:]
        testFailedByProc = [:]
    }
    def testFailed = (testFailedByProc.values().sum() ?: 0) as int

    if (testFailed > 0) {
        try {
            def f = file("${params.outputDirBase}/runInfo/${params.dateStamp}_${params.ssBase}/TEST_PHASE_FAILED_TASKS.txt")
            f.parent.mkdirs()
            f.text = """\
                Run          : ${workflow.runName}
                Test-phase tasks that failed and were ignored (output only in newToolsTest/):
                ${testFailedByProc.collect { k, v -> "${k}: ${v}" }.join('\n                ')}

                These do not affect the clinical output and do not stop the mirror.
                Per-task detail is in the trace file under NextflowReports/.
                """.stripIndent()
            log.warn "*** ${testFailed} test-phase task(s) failed and were ignored — see ${f} (mirror not affected) ***"
        }
        catch (Exception e) {
            log.warn "Could not write TEST_PHASE_FAILED_TASKS.txt: ${e.message}"
        }
    }

    if (failed > 0) {
        try {
            def f = file("${params.outputDirBase}/runInfo/${params.dateStamp}_${params.ssBase}/FAILED_TASKS.txt")
            f.parent.mkdirs()
            f.text = """\
                Run          : ${workflow.runName}
                Completed    : ${workflow.complete}
                Succeeded    : ${workflow.stats.succeedCount}
                Failed       : ${workflow.stats.failedCount}
                Ignored      : ${workflow.stats.ignoredCount}
                Error mode   : ${params.errorMode}
                Processes    : ${failedByProcess ? failedByProcess.collect { k, v -> "${k}: ${v}" }.join(', ') : 'not available'}
                Test phase   : ${testFailed} ignored test-phase task(s), see TEST_PHASE_FAILED_TASKS.txt

                Per-task detail is in the trace file under NextflowReports/.
                Output for the affected samples is INCOMPLETE and must not be
                reported without review.
                """.stripIndent()
            log.warn "*** ${failed} task(s) failed or were ignored — see ${f} ***"
        }
        catch (Exception e) {
            log.warn "Could not write FAILED_TASKS.txt: ${e.message}"
        }
    }

    // ---- assembly-only run: no sample folder was written, so nothing to mirror ---
    if (params.assemblyOnly) {
        def ids = { name, keep ->
            def f = file("${params.outputDirBase}/runInfo/${params.dateStamp}_${params.ssBase}/${name}")
            f.exists() ? f.readLines().findAll(keep).collect { it.tokenize('\t')[0] } : []
        }
        def toRun   = ids('assemblyOnly.samples.txt') { it.endsWith('\trun') }
        def stored  = ids('assemblyOnly.stored.txt')  { it.trim() }
        def failedQc = ids('assemblyOnly.failedQC.txt') { it.trim() }
        def missing = toRun - stored - failedQc
        log.info "Assembly only: ${stored.size()} of ${toRun.size()} sample(s) stored in ${params.assemblyStore}"
        if (failedQc) {
            log.warn "Assembly only: ${failedQc.size()} sample(s) below the quality cutoffs, not stored: ${failedQc.join(', ')} (assemblyOnly.failedQC.txt)"
        }
        if (missing) {
            log.warn "*** NOT complete in the assembly store: ${missing.join(', ')} ***"
        }
        return
    }

    // ---- symlink maintenance ------------------------------------------------
    if (!params.createSymlinks) {
        log.info "Symlink maintenance disabled by config."
        return
    }
    if (!workflow.success) {
        log.warn "Workflow failed — skipping symlink maintenance."
        return
    }
    if (failed > 0) {
        log.warn "${failed} task(s) failed and were ignored — skipping symlink maintenance. Review FAILED_TASKS.txt, then mirror by hand."
        return
    }

    def mirrorScript = params.mirrorSampleData
    if (!mirrorScript) {
        log.warn "params.mirrorSampleData not defined in config — skipping."
        return
    }

    // Mirror only this run's own sample folders (list written by the workflow).
    def runDirList = file("${params.outputDirBase}/runInfo/${params.dateStamp}_${params.ssBase}/sampleOutputDirs.txt")
    if (!runDirList.exists() || runDirList.size() == 0) {
        log.info "No sample output list for this run (${runDirList}) — nothing to mirror."
        return
    }

    def cmd = "bash '${mirrorScript}' --list '${runDirList}'"
    log.info "onComplete: running: ${cmd}"
    try {
        def p = ["bash", "-lc", cmd].execute()
        p.waitForProcessOutput(System.out, System.err)
        if (p.exitValue() != 0) {
            log.warn "onComplete: command failed (exit ${p.exitValue()}): ${cmd}"
        } else {
            log.info "onComplete: finished OK: ${cmd}"
        }
    }
    catch (Exception e) {
        log.warn "onComplete: exception while running '${cmd}': ${e.message}"
    }
}