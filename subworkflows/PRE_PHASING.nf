#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * PRE_PHASING — everything that runs on the unphased alignments.
 */

include {
        sawFish2;
        deepvariant;
        trgt4_diseaseSTRs;
        trgt4_diseaseSTRs_plots;
        trgt4_diseaseSTRs_plots_meth;
        trgt5_all_adotto;
        trgt5_all_TRexplorer;
        trgt5_diseaseSTRs;
        trgt5_diseaseSTRs_plots;
        trgt5_diseaseSTRs_plots_meth;
        str_disease_report;
        mosdepthROI;
        nanoStat;
        pbCall;
        } from "../modules/dnaModules.nf"

include { pbCallVersion } from "../modules/lrsFunctions.nf"


workflow PRE_PHASING {

    take:
    aligned     // tuple(meta, [hifiBam, hifiBai, failBam, failBai])

    main:

    dv_vcf_ch            = Channel.empty()
    dv_gvcf_ch           = Channel.empty()
    sawfish_vcf_ch       = Channel.empty()
    sawfish_discover_ch  = Channel.empty()
    sawfish_reads_ch     = Channel.empty()
    sawfish_copynum_ch   = Channel.empty()
    sawfish_depth_bw_ch  = Channel.empty()
    str4_vcf_ch          = Channel.empty()
    str5_adotto_vcf_ch   = Channel.empty()
    str_report_ch        = Channel.empty()
    mosdepth_ch          = Channel.empty()
    nanostat_ch          = Channel.empty()
    hiphase_input_ch     = Channel.empty()

    // -------------------------------------------------------------------------
    // Small variants
    // -------------------------------------------------------------------------
    if (!params.skipVariants) {

        deepvariant(aligned)

        deepvariant.out.dv_vcf
            .map { meta, vcf, idx -> tuple(meta, [dvVcf: vcf]) }
            .set { dv_vcf_ch }

        dv_gvcf_ch = deepvariant.out.dv_gvcf
    }

    // -------------------------------------------------------------------------
    // Structural variants  (sex-dependent: --expected-cn)
    // -------------------------------------------------------------------------
    if (!params.skipSV) {

        sawFish2(aligned)

        sawFish2.out.sv_vcf
            .map { meta, vcf, idx -> tuple(meta, [sawfishVcf: vcf]) }
            .set { sawfish_vcf_ch }

        sawfish_discover_ch = sawFish2.out.sv_discover_dir2
        sawfish_reads_ch    = sawFish2.out.sv_supporting_reads
        sawfish_copynum_ch  = sawFish2.out.copynum          // tuple(meta, copynum.bedgraph)
        sawfish_depth_bw_ch = sawFish2.out.depth_bw         // tuple(meta, gc_bias_corrected_depth.bw)
    }

    // -------------------------------------------------------------------------
    // Repeat expansions  (sex-dependent: --karyotype)
    // -------------------------------------------------------------------------
    if (!params.skipSTR) {

        // --- TRGT v4, disease loci -------------------------------------------
        trgt4_diseaseSTRs(aligned)

        trgt4_diseaseSTRs.out.str4_vcf
            .map { meta, vcf, idx -> tuple(meta, [str4Vcf: vcf]) }
            .set { str4_vcf_ch }

        trgt4_diseaseSTRs.out.trgt_full
            .map { meta, bam, bai, vcf, tbi -> tuple(meta, [bam: bam, bai: bai, vcf: vcf, tbi: tbi]) }
            .set { trgt4_plot_ch }

        trgt4_diseaseSTRs_plots(trgt4_plot_ch)
        trgt4_diseaseSTRs_plots_meth(trgt4_plot_ch)

        // --- TRGT v5, genome-wide adotto catalog -----------------------------
        trgt5_all_adotto(aligned)

        trgt5_all_adotto.out.adotto_vcf
            .map { meta, vcf, idx -> tuple(meta, [str5AdottoVcf: vcf]) }
            .set { str5_adotto_vcf_ch }

        // --- TRGT v5, genome-wide TRexplorer catalog -----------------------------
        trgt5_all_TRexplorer(aligned)

        // --- TRGT v5, disease loci -------------------------------------------
        trgt5_diseaseSTRs(aligned)

        trgt5_diseaseSTRs.out.trgt_full
            .map { meta, bam, bai, vcf, tbi -> tuple(meta, [bam: bam, bai: bai, vcf: vcf, tbi: tbi]) }
            .set { trgt5_plot_ch }

        trgt5_diseaseSTRs_plots(trgt5_plot_ch)
        trgt5_diseaseSTRs_plots_meth(trgt5_plot_ch)

        // --- Disease STR report (TEST PHASE, --skipStrReport) -----------------
        // TRGT 5.1 primary, TRGT 4 alongside; classes from the local cutoff TSV, then
        // STRchive. Waits for the four plot tasks so it links only plots that exist
        // (the plot processes are not test phase, so under errorMode strict they either
        // finish or stop the run; a plain join cannot drop a sample here).
        if (!params.skipStrReport) {
            trgt5_diseaseSTRs.out.trgt_full
                .map { meta, bam, bai, vcf, tbi -> tuple(meta, vcf) }
                .join(trgt4_diseaseSTRs.out.str4_vcf.map { meta, vcf, tbi -> tuple(meta, vcf) })
                .join(trgt4_diseaseSTRs_plots.out.plots)
                .join(trgt4_diseaseSTRs_plots_meth.out.plots)
                .join(trgt5_diseaseSTRs_plots.out.plots)
                .join(trgt5_diseaseSTRs_plots_meth.out.plots)
                .map { meta, vcf5, vcf4, p4, p4meth, p5, p5meth ->
                    tuple(meta, [
                        trgt5Vcf : vcf5,
                        trgt4Vcf : vcf4,
                        plots    : [p4, p4meth, p5, p5meth].flatten().collect { f -> f.name }
                    ])
                }
                .set { str_report_input_ch }

            str_disease_report(str_report_input_ch)
            str_report_ch = str_disease_report.out.json      // tuple(meta, <prefix>.strReport.json)
        }
    }

    // -------------------------------------------------------------------------
    // pbCall (TEST PHASE, default on; --skipPbCall): same unphased HiFi BAM, runs
    // next to DeepVariant / Sawfish; output only in newToolsTest/, nothing downstream.
    // -------------------------------------------------------------------------
    if (!params.skipPbCall) {
        aligned
            .map { meta, aln -> tuple(meta, aln + [pbCallVersion: pbCallVersion(params.pbCallBin)]) }
            .set { pbcall_input_ch }

        pbCall(pbcall_input_ch)
    }

    // -------------------------------------------------------------------------
    // QC
    // -------------------------------------------------------------------------
    if (!params.skipQC) {
        mosdepthROI(aligned)
        nanoStat(aligned)

        mosdepth_ch = mosdepthROI.out.multiqc
        nanostat_ch = nanoStat.out.multiqc
    }

    // -------------------------------------------------------------------------
    // hiPhase input: HiFi BAM + fail BAM + DeepVariant + Sawfish + both TRGT VCFs
    // -------------------------------------------------------------------------
    if (!params.skipVariants && !params.skipSV && !params.skipSTR) {

        aligned
            .join(dv_vcf_ch)
            .join(sawfish_vcf_ch)
            .join(str4_vcf_ch)
            .join(str5_adotto_vcf_ch)
            .map { meta, aln, dv, sv, str4, str5 ->
                // hifiBam, hifiBai, failBam, failBai, dvVcf, sawfishVcf,
                // str4Vcf, str5AdottoVcf
                tuple(meta, aln + dv + sv + str4 + str5)
            }
            .set { hiphase_input_ch }
    }
    else {
        log.warn "PRE_PHASING: phasing disabled — hiPhase requires DeepVariant, Sawfish and TRGT output."
    }

    emit:
    dv_gvcf                  = dv_gvcf_ch
    sawfish_discover_dir     = sawfish_discover_ch
    sawfish_supporting_reads = sawfish_reads_ch
    sawfish_copynum          = sawfish_copynum_ch
    sawfish_depth_bw         = sawfish_depth_bw_ch
    mosdepth                 = mosdepth_ch
    mosdepthSummary            = mosdepthROI.out.summary
    nanoStat                 = nanostat_ch
    hiphaseInput             = hiphase_input_ch
    strReport                = str_report_ch          // empty with --skipSTR / --skipStrReport
}
