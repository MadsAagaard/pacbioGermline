#!/usr/bin/env nextflow
nextflow.enable.dsl = 2


def sexFromGender(gender, sampleId) {
    def g = "${gender}".trim().toUpperCase()
    if (g == 'M') return 'male'
    if (g == 'K') return 'female'
    throw new IllegalArgumentException(
        "Sample ${sampleId}: gender field is '${gender}', expected M or K. " +
        "Fix the samplesheet — the pipeline will not guess a karyotype.")
}


/**
 * Parse a LabWare metadata line into a meta map.
 *
 * Accepts both layouts, so no preprocessing step is needed:
 *   underscore-joined (as emitted):  0000103212_113624121888_78_SL-NGC-SJAELDNE_K_T_113782522715
 *   tab-exploded (tr '_' '\t'):      same fields, one per column
 *   [0] rekv   [1] npn     [2] material  [3] testlist
 *   [4] gender [5] proband [6] intRef    [7] expectedCount (optional)
 */
def parseMetaLine(line) {

    def cols = line.toString().trim().split('\t') as List
    def f    = (cols.size() == 1) ? cols[0].tokenize('_') : cols

    if (f.size() < 7) {
        throw new IllegalArgumentException(
            "Metadata line '${line}' has ${f.size()} fields, expected 7 or 8 " +
            "(rekv_npn_material_testlist_gender_proband_intRef[_expectedCount]).")
    }

    return [
        rekv          : f[0].toString().trim(),
        id            : f[1].toString().trim(),
        material      : f[2].toString().trim(),
        testlist      : f[3].toString().trim(),
        gender        : f[4].toString().trim(),
        sex           : sexFromGender(f[4], f[1]),
        proband       : f[5].toString().trim(),
        intRef        : f[6].toString().trim(),
        expectedCount : (f.size() > 7) ? f[7].toString().trim() : null,
    ]
}

def parseUbamNpn(bamPath) {
    def base = bamPath.toString().tokenize('/').last().replaceFirst(/\.bam$/, '')
    def dots = base.tokenize('.')

    if (dots.size() < 3) return null

    def npn = dots[0].toString().tokenize('_')[0]

    return npn ? npn.toString() : null
}




def karyotypeFlag(meta) {
    if (meta.sex == 'male')   return '--karyotype XY'
    if (meta.sex == 'female') return '--karyotype XX'
    throw new IllegalStateException(
        "Sample '${meta.id}': meta.sex='${meta.sex}'. Sex should have been validated " +
        "at samplesheet parse time — refusing to guess a karyotype.")
}


/** Sawfish --expected-cn flag. Fail-closed, same contract as karyotypeFlag. */
def expectedCnFlag(meta) {
    if (meta.sex == 'male')   return "--expected-cn ${params.sawfishExpectedCnXY}"
    if (meta.sex == 'female') return "--expected-cn ${params.sawfishExpectedCnXX}"
    throw new IllegalStateException(
        "Sample '${meta.id}': meta.sex='${meta.sex}' — refusing to guess expected copy number.")
}


/*
 * pbCall build version from params.pbCallBin (lrsShared), e.g.
 *   .../pbcall-v1.18.2/bin/pbcall  ->  '1.18.2'
 * Returns null when the path has no pbcall-v<x.y.z> folder; main.nf stops the run
 * at launch in that case, so the output folder can never become pbCall_vnull.
 */
def pbCallVersion(bin) {
    def m = (bin ?: '').toString() =~ /pbcall-v(\d+\.\d+\.\d+)/
    return m.find() ? m.group(1) : null
}


/*
 * pblab release from params.pblabDir (lrsShared), e.g.
 *   /data/shared/programmer/pblab-20261204-linux-x86_64  ->  '20261204'
 *   .../pblab-20261201b                                   ->  '20261201b'
 * Returns null when the path has no pblab-<YYYYMMDD[letter]> folder; main.nf stops
 * the run at launch (unless --skipAssembly) in that case (the release names the output folder).
 */
def pblabRelease(dir) {
    def m = (dir ?: '').toString() =~ /pblab-(\d{8}[a-z]?)/
    return m.find() ? m.group(1) : null
}


/*
 * pbalign reference index next to the genome FASTA, built by hand once per pblab release:
 *   kind 'reads'  -> <stem>.pai          (pbalign index <fasta> <stem>.pai)
 *   kind 'contig' -> <stem>.contig.pai   (pbalign index --preset CONTIG <fasta> <stem>.contig.pai)
 * <stem> = the FASTA path without .fa/.fasta/.fna(.gz).
 */
def pblabIndex(fasta, kind) {
    def stem = (fasta ?: '').toString().replaceFirst(/\.(fa|fasta|fna)(\.gz)?$/, '')
    if (kind == 'reads')  return "${stem}.pai"
    if (kind == 'contig') return "${stem}.contig.pai"
    throw new IllegalArgumentException("pblabIndex: unknown kind '${kind}' (reads|contig)")
}


/*
 * Assembly store (params.assemblyStore, conf/germline.config section 2c): one folder per
 * pblab release, one subfolder per file type. Contigs do not depend on the pbCall
 * version, so only the VCF folder carries it.
 *   contigsFasta/            <prefix>.pblab.hap1/hap2.contigs.fa.gz (+fai, gzi)
 *   contigsBam/              <prefix>.pblab.hap1/hap2.contigs.bam (+bai)
 *   asmPbCall_v<version>/    <prefix>.asmPbCall.vcf.gz (+tbi)
 *   assemblyQC/              <prefix>.assemblyQC.json, .assemblyQC.callable.bed, <id>.assembly.versions.txt
 *   graph/                   <prefix>.pblab.hap1/hap2.noseq.gfa.gz
 *   sampleInfo/              <prefix>.assemblySample.json (made after all the others)
 */
def assemblyStoreDir(data, type) {
    return "${params.assemblyStore}/pblab${data.pblabRelease}/${type}/"
}


/** The sample's sampleInfo JSON in the assembly store: present = the sample was completed. */
def assemblySampleInfo(meta) {
    return "${assemblyStoreDir([pblabRelease: pblabRelease(params.pblabDir)], 'sampleInfo')}${prefixHifi(meta)}.assemblySample.json"
}


/*
 * publishDir saveAs for pbCall / asmPbCall output (newToolsTest/pbCall_v<version>/
 * and newToolsTest/assembly_pblab<release>_pbCall_v<version>/):
 *   *.png                         -> plots/   (the per-chromosome plots)
 *   <prefix>.*.tr and *.tr.*      -> repeat/  (TR VCF + tbi, tr.spanning.bam, ...), with splitTr
 *   anything else                 -> top level (main VCF + tbi, CNV report, version file)
 * fn is the name relative to the task folder: a report written as a folder
 * (e.g. <prefix>.asmPbCall.tr/) is matched by its folder name and moves whole.
 */
def pbCallSaveAs(fn, splitTr) {
    def name = fn.toString()
    if (name.endsWith('.png'))                  return "plots/${name}"
    if (splitTr && (name =~ /\.tr(\.|$)/))     return "repeat/${name}"
    return name
}


/*
 * Filename prefixes. Every published file is named
 *     <sampleOrCase>.<genomeVersion>.<tag>.<...>
 * Pick the variant by which read set produced the file:
 *   prefixHifi      HiFi-derived output              (params.tagHifi)
 *   prefixFail      fail-read-derived output         (params.tagFail)
 *   prefixStr       TRGT output, both read sets      (params.strTag)
 *   prefixBase      no read-set tag (mosdepth ROI, hiphase stats)
 *   prefixCaseHifi  as prefixHifi but keyed on meta.caseID, for joint calls
 *
 *   Example usage:
 *     output: path("${prefixHifi(meta)}.hiphase.paraphase/*")
 *     script: def prefix = prefixHifi(meta)
 */
def prefixBase(meta)     { "${meta.id}.${params.genomeVersion}" }
def prefixHifi(meta)     { "${meta.id}.${params.genomeVersion}.${params.tagHifi}" }
def prefixFail(meta)     { "${meta.id}.${params.genomeVersion}.${params.tagFail}" }
def prefixStr(meta)      { "${meta.id}.${params.genomeVersion}.${params.strTag}" }
def prefixCaseHifi(meta) { "${meta.caseID}.${params.genomeVersion}.${params.tagHifi}" }


/*
 * pbmm2 align script for a fofn of unaligned HiFi/fail BAMs (KI-001).
 *
 * pbbam (inside pbmm2) cannot merge BAM headers whose @HD sort orders differ.
 * Revio ICS 13.3 writes SO:coordinate on unaligned BAMs, ICS 13.5 writes
 * SO:unsorted, so a fofn that mixes runs from both fails with
 *   "Could not open or determine read input type(s)".
 * The inputs are grouped by their @HD line (read with gzip: BAM = BGZF, so no
 * samtools needed for the grouping):
 *   one group      -> the plain pbmm2 call, exactly as before
 *   several groups -> one pbmm2 --sort per group (same --sample), then
 *                     samtools merge -c -p + samtools index to the same output name
 * Group lines are logged to .command.err. Same logic as pacbioSomatic
 * pbmm2_align_mergedData (PR #10).
 *
 *   fofn     staged fofn (path input)
 *   sample   value for pbmm2 --sample (overrides SM in every read group)
 *   outBam   output BAM name; the index is written as <outBam>.bai
 *   cpus     task.cpus
 *   procName task.process, for the log line
 *
 *   Example usage:
 *     script: pbmm2AlignScript(fofn, meta.id, "${prefixHifi(meta)}.pbmm2.merged.bam", task.cpus, task.process)
 */
def pbmm2AlignScript(fofn, sample, outBam, cpus, procName) {
    """
    while read -r f || [ -n "\$f" ]; do
        [ -n "\$f" ] || continue
        hd=\$( { gzip -dc "\$f" 2>/dev/null || true; } | head -c 65536 | tr '\\t' ' ' | grep -ao '@HD[ -~]*' | head -1 || true )
        printf '%s\\t%s\\n' "\${hd:-NO_HD}" "\$f"
    done < ${fofn} > hd_groups.tsv
    cut -f1 hd_groups.tsv | sort -u > hd_list.txt
    ngroups=\$(wc -l < hd_list.txt)

    if [ "\$ngroups" -le 1 ]; then
        pbmm2 align \\
        --preset HIFI \\
        --sort \\
        --num-threads ${cpus} \\
        --bam-index BAI \\
        --sample ${sample} \\
        ${params.genomeMmi} \\
        ${fofn} \\
        ${outBam}
    else
        echo "${procName}: \$ngroups different @HD lines in ${fofn}, aligning per group (KI-001):" >&2
        cat hd_list.txt >&2
        command -v samtools >/dev/null || { echo "${procName}: samtools not on PATH (needed to merge the @HD groups)" >&2; exit 1; }
        parts=()
        i=0
        while read -r hd; do
            i=\$((i + 1))
            awk -F'\\t' -v h="\$hd" '\$1 == h { print \$2 }' hd_groups.tsv > hdgroup\$i.fofn
            echo "${procName}: group \$i: \$(wc -l < hdgroup\$i.fofn) BAM(s), @HD = \$hd" >&2
            pbmm2 align \\
            --preset HIFI \\
            --sort \\
            --num-threads ${cpus} \\
            --sample ${sample} \\
            ${params.genomeMmi} \\
            hdgroup\$i.fofn \\
            hdgroup\$i.pbmm2.bam < /dev/null
            parts+=("hdgroup\$i.pbmm2.bam")
        done < hd_list.txt
        samtools merge -@ ${cpus} -c -p -o ${outBam} "\${parts[@]}"
        samtools index -@ ${cpus} ${outBam}
        rm -f hdgroup*.pbmm2.bam hdgroup*.pbmm2.bam.bai hdgroup*.pbmm2.bam.pbi
    fi
    """
}


/**
 * svdb query of an SV VCF against params.sawfishSvdb, written uncompressed to outVcf.
 * params.svdbQueryCmd is svdb_fastquery.py (default), or 'svdb' with --svdbLatest false (conf/germline.config section 9).
 * Unless --svdbExtraQuery none, a second query (params.svdbExtraCmd = svdb_fastquery.py) on the annotated VCF
 * adds OCC_<tag>/FRQ_<tag> from the extra settings next to OCC/FRQ (same records; svdb's VCF reader ignores
 * the tags already there).
 */
def svdbQueryScript(inVcf, outVcf) {
    def first = "${params.svdbQueryCmd} --query --query_vcf ${inVcf} --sqdb ${params.sawfishSvdb}"
    if (!params.svdbExtraArgs) {
        return "${first} > ${outVcf}"
    }
    return """${first} > ${outVcf}.first.vcf
    ${params.svdbExtraCmd} --query --query_vcf ${outVcf}.first.vcf --sqdb ${params.sawfishSvdb} ${params.svdbExtraArgs} > ${outVcf}
    rm ${outVcf}.first.vcf"""
}
