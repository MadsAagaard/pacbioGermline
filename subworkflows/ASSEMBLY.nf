#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * ASSEMBLY (TEST PHASE, default on; --skipAssembly): assembly-based calling.
 *
 *   HiFi uBAMs (hifi_reads.fofn) -> pbhifiasm (hap1 + hap2 contigs)
 *     -> contigs on the reference (pbalign --preset CONTIG)
 *     -> lift: the same reads placed on the reference through the contigs
 *     -> pbCall --asm-bam on the lifted reads
 *   contigs on the reference -> assembly_qc (report section 06 of the germline summary)
 *   contigs on the reference -> emitted for muc1_vntr (main.nf, joined with the hiPhase BAMs)
 *
 * Runs next to PRE_PHASING on the same reads and feeds nothing downstream.
 * Output only in newToolsTest/assembly_pblab<release>_pbCall_v<version>/,
 * never in the reads-only pbCall_v<version>/ folder (separate tests), plus a copy of the
 * contigs, contig alignments, asmPbCall VCF and QC in the assembly store (params.assemblyStore,
 * for a contig background). With --assemblyOnly (main.nf) the store is the only output.
 * Every step is in the conf/germline.config section 8 test-phase list: a failure
 * is ignored and the later steps for that sample do not run.
 */

include {
        assembly_pbhifiasm;
        assembly_contigs;
        assembly_qc;
        assembly_lift;
        assembly_pbCall;
        assembly_sample_info;
        } from "../modules/dnaModules.nf"

include { pbCallVersion; pblabRelease } from "../modules/lrsFunctions.nf"


workflow ASSEMBLY {

    take:
    hifiFofn    // tuple(meta, hifi_reads.fofn)

    main:

    hifiFofn
        .map { meta, fofn ->
            tuple(meta, [
                hifiFofn      : fofn,
                pblabRelease  : pblabRelease(params.pblabDir),
                pbCallVersion : pbCallVersion(params.pbCallBin)
            ])
        }
        .set { assembly_input_ch }

    // 1. Assembly of both haplotypes
    assembly_pbhifiasm(assembly_input_ch)

    assembly_pbhifiasm.out.contigs
        .map { meta, data, hap1Fa, hap2Fa, versions ->
            tuple(meta, data + [hap1Fa: hap1Fa, hap2Fa: hap2Fa, versions: versions])
        }
        .set { contigs_ch }

    // 2. Contigs on the reference + index of hap1 + hap2 (for the lift)
    assembly_contigs(contigs_ch)

    assembly_contigs.out.aligned
        .map { meta, data, hap1Bam, hap2Bam, contigsPai ->
            tuple(meta, data + [hap1Bam: hap1Bam, hap2Bam: hap2Bam, contigsPai: contigsPai])
        }
        .set { lift_input_ch }

    // 2b. Assembly QC on the contigs and their alignments (germline summary section 06)
    assembly_qc(lift_input_ch)

    // 3. Lift: the reads on the reference through their contigs
    assembly_lift(lift_input_ch)

    assembly_lift.out.lifted
        .map { meta, data, liftedBam -> tuple(meta, data + [liftedBam: liftedBam]) }
        .set { pbcall_asm_input_ch }

    // 4. pbCall with the assembly
    assembly_pbCall(pbcall_asm_input_ch)

    // 5. Assembly store: sample info JSON once all stored files exist (inner joins: a
    //    sample with a failed step gets none)
    def sampleInfo_ch = Channel.empty()
    if (params.assemblyStoreOn) {
        assembly_input_ch
            .join(assembly_pbhifiasm.out.published)
            .join(assembly_pbhifiasm.out.graph)
            .join(assembly_contigs.out.published)
            .join(assembly_qc.out.json)
            .join(assembly_qc.out.callable)
            .join(assembly_pbCall.out.vcf)
            .map { meta, data, fasta, versions, graph, bams, bais, qcJson, qcBed, vcf, tbi ->
                tuple(meta, data, fasta, graph, [bams, bais].flatten(), [qcJson, qcBed, versions], [vcf, tbi])
            }
            .set { sample_info_input_ch }

        assembly_sample_info(sample_info_input_ch)
        sampleInfo_ch = assembly_sample_info.out.json
    }

    emit:
    asmPbCall = assembly_pbCall.out.pbcall
    asmQc     = assembly_qc.out.json        // tuple(meta, <prefix>.assemblyQC.json)
    contigs   = assembly_contigs.out.published  // tuple(meta, [hap1/hap2 contigs BAM], [.bai]) for muc1_vntr
    sampleInfo = sampleInfo_ch             // tuple(meta, <prefix>.assemblySample.json); empty when nothing is stored
}
