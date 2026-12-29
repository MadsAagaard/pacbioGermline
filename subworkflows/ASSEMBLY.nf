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
 *   contigs on the reference + contig FASTA -> emitted for complex_sv (POST_PHASING, dot plots)
 *
 * Runs next to PRE_PHASING on the same reads and feeds nothing downstream.
 * Output only in newToolsTest/assembly_pblab<release>_pbCall_v<version>/,
 * never in the reads-only pbCall_v<version>/ folder (separate tests), plus a copy of the
 * contigs, contig alignments, asmPbCall VCF and QC in the assembly store (params.assemblyStore,
 * for a contig background) when the assembly passes the quality cutoffs. With --assemblyOnly
 * (main.nf) the store is the only output, and an assembly that fails stops after its QC.
 * Every step is in the conf/germline.config section 8 test-phase list: a failure
 * is ignored and the later steps for that sample do not run.
 */

include {
        assembly_pbhifiasm;
        assembly_contigs;
        assembly_qc;
        assembly_lift;
        assembly_pbCall;
        assembly_store;
        } from "../modules/dnaModules.nf"

include { pbCallVersion; pblabRelease; assemblyQuality } from "../modules/lrsFunctions.nf"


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

    // 2c. Good enough for the assembly store? [pass, numbers, reasons]
    assembly_qc.out.json
        .map { meta, qcJson -> tuple(meta, assemblyQuality(qcJson)) }
        .set { quality_ch }

    // 3. Lift: the reads on the reference through their contigs. Full runs lift every
    //    sample (the sample folder does not depend on the cutoffs); --assemblyOnly has no
    //    use for the calls of an assembly that is not stored.
    def to_lift_ch = lift_input_ch
    if (params.assemblyOnly) {
        to_lift_ch = lift_input_ch
            .join(quality_ch)
            .filter { meta, data, quality -> quality.pass }
            .map    { meta, data, quality -> tuple(meta, data) }
    }
    assembly_lift(to_lift_ch)

    assembly_lift.out.lifted
        .map { meta, data, liftedBam -> tuple(meta, data + [liftedBam: liftedBam]) }
        .set { pbcall_asm_input_ch }

    // 4. pbCall with the assembly
    assembly_pbCall(pbcall_asm_input_ch)

    // 5. Assembly store: passing samples with all their files, once every one exists (inner
    //    joins: a sample with a failed step is not stored); failing samples with QC only
    def stored_ch = Channel.empty()
    if (params.assemblyStoreOn) {
        assembly_input_ch
            .join(quality_ch)
            .join(assembly_pbhifiasm.out.published)
            .join(assembly_qc.out.json)
            .join(assembly_qc.out.callable)
            .branch { meta, data, quality, fasta, versions, qcJson, qcBed ->
                pass : quality.pass
                fail : true
            }
            .set { judged_ch }

        judged_ch.fail
            .map { meta, data, quality, fasta, versions, qcJson, qcBed ->
                log.warn "Assembly of ${meta.id} is not stored, below the quality cutoffs: ${quality.reasons.join('; ')}"
                tuple(meta, data, quality, [qcJson, qcBed, versions])
            }
            .set { failed_store_ch }

        judged_ch.pass
            .join(assembly_pbhifiasm.out.graph)
            .join(assembly_contigs.out.published)
            .join(assembly_pbCall.out.vcf)
            .map { meta, data, quality, fasta, versions, qcJson, qcBed, graph, bams, bais, vcf, tbi ->
                tuple(meta, data, quality,
                      [fasta, graph, bams, bais, qcJson, qcBed, versions, vcf, tbi].flatten())
            }
            .mix(failed_store_ch)
            .set { store_input_ch }

        assembly_store(store_input_ch)
        stored_ch = assembly_store.out.json
    }

    emit:
    asmPbCall = assembly_pbCall.out.pbcall
    asmQc     = assembly_qc.out.json        // tuple(meta, <prefix>.assemblyQC.json)
    contigs   = assembly_contigs.out.published  // tuple(meta, [hap1/hap2 contigs BAM], [.bai]) for muc1_vntr
    contigFasta = assembly_pbhifiasm.out.published.map { meta, files, versions ->      // tuple(meta, [hap1, hap2 contigs.fa.gz], .fai and .gzi next to them) for complex_sv
        tuple(meta, [files].flatten().findAll { it.name.endsWith('.contigs.fa.gz') }.sort(false) { it.name })
    }
    stored    = stored_ch                   // tuple(meta, quality, <prefix>.assemblySample.json); empty when the store is off
}
