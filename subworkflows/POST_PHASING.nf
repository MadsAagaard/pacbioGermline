#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * POST_PHASING — everything that runs on the phased HiFi alignment.
 */

include {
        kivvi_d4z4;
        kivvi_d4z4_v11;
        kivvi_report;
        paraphase;
        paraphase4;
        starphase;
        methBatNEW_profile_single;
        methBatNEW_pileup;
        methBatNEW_bigwig;
        multiQC;
        cramino;
        nanoStat;
        whatsHap_stats;
        bcftools_stats;
        svTopo;
        svTopo_filtered;
        mitorsaw;
        svdb_SawFish;
        svdb_SawFish_shadow;
        collect_germline_summary;
        germline_circos;
        complex_sv;
        } from "../modules/dnaModules.nf"


workflow POST_PHASING {

    take:
    phasedAll                 // tuple(meta, [bam, bai, failBam, failBai, dv_vcf, dv_idx, sawfish_vcf, sawfish_idx, sawfish_reads])
    sawfish_supporting_reads
    sawfish_copynum           // tuple(meta, copynum.bedgraph) — germline summary section 05 + germline_circos
    sawfish_depth_bw          // tuple(meta, gc_bias_corrected_depth.bw) — germline_circos
    mosdepth
    mosdepthSummary
    nanoStat
    assemblyQc                // tuple(meta, assemblyQC.json); empty with --skipAssembly (summary section 06)
    strReport                 // tuple(meta, strReport.json); empty with --skipSTR / --skipStrReport (summary section 07)
    muc1Vntr                  // tuple(meta, muc1VNTR.json); empty with --skipAssembly / --skipMuc1Vntr (summary section 09)
    assemblySeq               // tuple(meta, [hap1/hap2 contigs BAM], [hap1/hap2 contigs FASTA]); empty with --skipAssembly (complex_sv)

    main:

    methBatNEW_pileup(phasedAll)
    methBatNEW_profile_single(methBatNEW_pileup.out.mC5)
    methBatNEW_bigwig(methBatNEW_pileup.out.mC5)

    cramino(phasedAll)
    mitorsaw(phasedAll)
    whatsHap_stats(phasedAll)
    bcftools_stats(phasedAll)
    paraphase(phasedAll)
    paraphase4(phasedAll)
    kivvi_d4z4(phasedAll)
    starphase(phasedAll)
    svTopo(phasedAll)
    svdb_SawFish(phasedAll)

    // TEST PHASE: svdb_fastquery trial, plain svdb as the shadow arm (--svdbCompare, conf/germline.config
    // section 9). One summary row per sample, collected into one run table.
    if (params.svdbCompare) {
        svdb_SawFish_shadow(svdb_SawFish.out.svdb_vcf)
        svdb_SawFish_shadow.out.summary
            .collectFile(
                name: 'svdbCompare.summary.tsv',
                keepHeader: true,
                sort: true,
                storeDir: "${params.outputDirBase}/runInfo/${params.dateStamp}_${params.ssBase}/svdbCompare/")
    }

    phasedAll
        .join(svdb_SawFish.out.sawfishAF10)
        .join(sawfish_supporting_reads)
        .map { meta, data, sv10_vcf, sv10_idx, sv_jsonReads ->
            tuple(meta, [
                bam           : data.bam,
                bai           : data.bai,
                sawfish10_vcf : sv10_vcf,
                sawfish10_idx : sv10_idx,
                sawfish_reads : sv_jsonReads
            ])
        }
        .set { phasedSawfishAF10 }

    svTopo_filtered(phasedSawfishAF10)

    //------ Kivvi 1.1 D4Z4 + FSHD report (TEST PHASE, next to Kivvi 1.0) -------------------------
    // Failures are ignored (conf/germline.config section 8): a missing *.kivviReport.html
    // in newToolsTest/customReports/ means Kivvi 1.1 or the report failed for that sample.
    // Runs before the clinical summary, which shows the report JSON as section 08.
    def kivviJson_ch = Channel.empty()
    if (!params.skipKivvi11) {
        kivvi_d4z4_v11(phasedAll)
        kivvi_report(kivvi_d4z4_v11.out.d4z4)
        kivviJson_ch = kivvi_report.out.json
    }

    //------ clinical summary (html channel) ------------------------------------------------------

    paraphase4.out.paraphase_json
    .join(methBatNEW_profile_single.out.icReport)
    .join(mosdepthSummary)
    .join(cramino.out.multiqc)
    .join(bcftools_stats.out.forSummary)
    .join(whatsHap_stats.out.multiqc)
    // Section 05 (PWS/AS): sawfish copy number + the phased sawfish SV VCF,
    // SVDB-annotated so every call carries its in-house frequency (OCC / FRQ).
    // No remainder: a sample only reaches POST_PHASING when sawFish2 has run
    // (phasedAll is built from its VCF in main.nf), and svdb_SawFish runs on
    // every sample of phasedAll, so both are always present.
    .join(sawfish_copynum)
    .join(svdb_SawFish.out.svdb_vcf.map { meta, vcf, tbi -> tuple(meta, vcf) })
    // Section 06: the phased DeepVariant VCF, read only when assembly QC lists one-haplotype
    // gaps (heterozygous SNVs per gap mark runs of homozygosity). Same sample set as phasedAll.
    .join(phasedAll.map { meta, data -> tuple(meta, data.dv_vcf) })
    .map { meta, paraphase_json, icReport,mosDist,mosSummary,cramino,bcfStats,bcfFilters,whatshap,sawfishCopynum,sawfishVcf,dvVcf ->
        tuple(meta, [
            sawfishCopynum: sawfishCopynum,
            sawfishVcf: sawfishVcf,
            dvVcf: dvVcf,
            paraphase_json: paraphase_json,
            icReport: icReport,
            mosDist: mosDist,
            mosSummary: mosSummary,
            cramino: cramino,
            bcfStats: bcfStats,
            bcfFilters: bcfFilters,
            whatshap: whatshap
            ])
    }
    .set { clinical_summary_base_ch }

    // Section 06 (assembly QC, TEST PHASE). Joined on meta.id with remainder: a sample whose
    // assembly route failed (test-phase failures are ignored) still gets its summary, with
    // assemblyQc null (the report shows it as missing); right-only items cannot occur but are
    // dropped. A matched sample's summary waits for its own assembly_qc only.
    clinical_summary_base_ch
        .map { meta, data -> tuple(meta.id, meta, data) }
        .join(assemblyQc.map { meta, json -> tuple(meta.id, json) }, remainder: true)
        .filter { row -> row[1] instanceof Map }        // right-only rows are [id, null, json]
        .map { row -> tuple(row[1], row[2] + [assemblyQc: row[3]]) }
        // Section 07 (repeat expansions, TEST PHASE): same remainder join for the STR report
        // JSON; a failed or skipped str_disease_report leaves strReport null.
        .map { meta, data -> tuple(meta.id, meta, data) }
        .join(strReport.map { meta, json -> tuple(meta.id, json) }, remainder: true)
        .filter { row -> row[1] instanceof Map }
        .map { row -> tuple(row[1], row[2] + [strReport: row[3]]) }
        // Section 08 (FSHD, Kivvi 1.1 report, TEST PHASE) and section 09 (MUC1 VNTR screen,
        // TEST PHASE): same remainder joins; a failed or skipped step leaves the key null and
        // the summary shows the section as missing.
        .map { meta, data -> tuple(meta.id, meta, data) }
        .join(kivviJson_ch.map { meta, json -> tuple(meta.id, json) }, remainder: true)
        .filter { row -> row[1] instanceof Map }
        .map { row -> tuple(row[1], row[2] + [kivviReport: row[3]]) }
        .map { meta, data -> tuple(meta.id, meta, data) }
        .join(muc1Vntr.map { meta, json -> tuple(meta.id, json) }, remainder: true)
        .filter { row -> row[1] instanceof Map }
        .map { row -> tuple(row[1], row[2] + [muc1Vntr: row[3]]) }
        .set { clinical_summary_inputs_ch }

    collect_germline_summary(clinical_summary_inputs_ch)

    //------ germline circos (TEST PHASE) ----------------------------------------------------------
    // Same no-remainder reasoning as above: copynum, the depth bigWig and the SVDB VCF exist for
    // every sample of phasedAll. A failed task shows as a missing *.germlineCircos.html.
    // The summary JSON feeds the imprinted-region ring (germline_circos >= 0.3.0): same MethBat rows and
    // thresholds as section 04, so the circos waits for collect_germline_summary (errorMode strict: a
    // failed summary stops the run anyway).
    if (!params.skipGermlineCircos) {
        phasedAll
        .join(sawfish_copynum)
        .join(sawfish_depth_bw)
        .join(svdb_SawFish.out.svdb_vcf.map { meta, vcf, tbi -> tuple(meta, vcf) })
        .join(collect_germline_summary.out.json)
        .map { meta, data, copynum, depthBw, svdbVcf, summaryJson ->
            tuple(meta, [
                depthBw     : depthBw,
                copynum     : copynum,
                svdbVcf     : svdbVcf,
                dvVcf       : data.dv_vcf,
                summaryJson : summaryJson
            ])
        }
        .set { germline_circos_inputs_ch }

        germline_circos(germline_circos_inputs_ch)
    }

    //------ complex SV report (TEST PHASE, next to SVTopo) ----------------------------------------
    // Remainder join on meta.id as for the summary: a sample without contigs (--skipAssembly or a
    // failed assembly) gets the report without dot plots. A failed task is ignored
    // (conf/germline.config section 8) and shows as a missing *.complexSV.html.
    if (!params.skipComplexSv) {
        phasedAll
        .join(svdb_SawFish.out.svdb_vcf.map { meta, vcf, tbi -> tuple(meta, vcf) })
        .map { meta, data, svdbVcf ->
            tuple(meta.id, meta, [bam: data.bam, svdbVcf: svdbVcf, sawfishReads: data.sawfish_reads])
        }
        .join(assemblySeq.map { meta, bams, fastas -> tuple(meta.id, [contigBams: bams, contigFastas: fastas]) }, remainder: true)
        .filter { row -> row[1] instanceof Map }        // right-only rows are [id, null, map]
        .map { row -> tuple(row[1], row[2] + (row[3] ?: [:])) }
        .set { complex_sv_inputs_ch }

        complex_sv(complex_sv_inputs_ch)
    }


    if (!params.skipQC) {
        Channel.empty()
            .mix(mosdepth)
            .mix(nanoStat)
            .mix(whatsHap_stats.out.multiqc)
            .map { meta, qcfile -> tuple(params.multiqcKey(meta), meta, qcfile) }
            .groupTuple(by: 0)
            .map { key, metas, qcfiles ->
                def meta0 = metas.find { it.relation == 'index' } ?: metas[0]
                tuple(meta0, qcfiles)
            }
            .set { multiqc_inputs_ch }

        multiQC(multiqc_inputs_ch)
    }
}
