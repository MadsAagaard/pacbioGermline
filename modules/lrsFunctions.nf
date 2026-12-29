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
 * version, so only the VCF folder carries it. Written by one process (assembly_store).
 *   contigsFasta/            <prefix>.pblab.hap1/hap2.contigs.fa.gz (+fai, gzi)
 *   contigsBam/              <prefix>.pblab.hap1/hap2.contigs.bam (+bai)
 *   asmPbCall_v<version>/    <prefix>.asmPbCall.vcf.gz (+tbi)
 *   assemblyQC/              <prefix>.assemblyQC.json, .assemblyQC.callable.bed, <id>.assembly.versions.txt
 *   graph/                   <prefix>.pblab.hap1/hap2.noseq.gfa.gz
 *   sampleInfo/              <prefix>.assemblySample.json
 *   failedQC/                assemblies below the cutoffs: the assemblyQC files and the JSON only
 */
def assemblyStoreRoot(release) {
    return "${params.assemblyStore}/pblab${release}"
}


/** Store subfolder of a file, from its name. */
def assemblyStoreFolder(name, pbCallVer, pass) {
    def n = name.toString()
    if (!pass)                                                  return 'failedQC'
    if (n.endsWith('.assemblySample.json'))                     return 'sampleInfo'
    if (n.endsWith('.noseq.gfa.gz'))                            return 'graph'
    if (n.contains('.contigs.fa.gz'))                           return 'contigsFasta'
    if (n.contains('.contigs.bam'))                             return 'contigsBam'
    if (n.contains('.asmPbCall.vcf.gz'))                        return "asmPbCall_v${pbCallVer}".toString()
    if (n.contains('.assemblyQC.') || n.endsWith('.assembly.versions.txt')) return 'assemblyQC'
    throw new IllegalArgumentException("assemblyStoreFolder: no folder for '${n}'")
}


/*
 * Is an assembly good enough for the store? Reads <prefix>.assemblyQC.json and returns
 * [pass, hap1N50, hap2N50, callable, reasons]. Both haplotypes need a contig N50 of
 * params.assemblyMinN50Mb, and params.assemblyMinCallable of the autosomes must be covered
 * by exactly one contig per haplotype (the numbers of report section 06). A QC file that
 * cannot be read is a fail, never an error: this also runs inside clinical runs.
 */
def assemblyQuality(qcJson) {
    def minN50 = ((params.assemblyMinN50Mb as double) * 1000000) as long
    def minCal = params.assemblyMinCallable as double
    def res = [pass: false, hap1N50: null, hap2N50: null, callable: null, reasons: []]
    try {
        def qc = new groovy.json.JsonSlurper().parseText(qcJson.text)
        res.hap1N50  = qc.haplotypes.hap1.contiguity.n50_bp as Long
        res.hap2N50  = qc.haplotypes.hap2.contiguity.n50_bp as Long
        def auto     = qc.coverage.groups.autosomes
        res.callable = (auto.callable_bp as double) / (auto.non_n_bp as double)
    }
    catch (Exception e) {
        res.reasons << 'assembly QC could not be read'.toString()
        return res
    }
    def fmt = { String f, v -> String.format(Locale.US, f, v as double) }
    [hap1: res.hap1N50, hap2: res.hap2N50].each { hap, n50 ->
        if (!n50 || n50 < minN50)
            res.reasons << "${hap} N50 ${fmt('%.2f', (n50 ?: 0) / 1000000)} Mb (min ${params.assemblyMinN50Mb})".toString()
    }
    // negated so that NaN (no autosomes) fails
    if (!(res.callable >= minCal))
        res.reasons << "diploid callable ${fmt('%.2f', 100 * res.callable)}% (min ${fmt('%.1f', 100 * minCal)}%)".toString()
    res.pass = res.reasons.isEmpty()
    return res
}


/*
 * --assemblyOnly: what to do with a sample, from the store of the current pblab release.
 *   already_stored   its JSON is there and every file it lists has the listed size
 *   failed_before    it failed the quality cutoffs with exactly this much input, and still would
 *   run              anything else (new, incomplete, topped up after a fail, --assemblyForce)
 */
def assemblyStoreStatus(meta, bams) {
    if (params.assemblyForce) return 'run'
    def root = assemblyStoreRoot(pblabRelease(params.pblabDir))
    def name = prefixHifi(meta)
    try {
        def info = file("${root}/sampleInfo/${name}.assemblySample.json")
        if (info.exists()) {
            def files = new groovy.json.JsonSlurper().parseText(info.text).files
            def whole = files && files.every { f ->
                def p = file("${root}/${f.folder}/${f.name}")
                p.exists() && p.size() == (f.bytes as long)
            }
            if (whole) return 'already_stored'
        }
        def fail = file("${root}/failedQC/${name}.assemblySample.json")
        def qc   = file("${root}/failedQC/${name}.assemblyQC.json")
        if (fail.exists() && qc.exists()) {
            def bytes = new groovy.json.JsonSlurper().parseText(fail.text).hifi_bam_bytes as long
            if (bytes == (bams.sum { it.size() } as long) && !assemblyQuality(qc).pass) return 'failed_before'
        }
    }
    catch (Exception e) {
        log.warn "Assembly store: the record of ${meta.id} could not be read (${e.message}); the sample is run."
    }
    return 'run'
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
 * set -eo pipefail: the slurm profile runs tasks with bash -l, without -e, so a
 * crashed pbmm2 was skipped and the task could end with exit 0. Now the task
 * stops at the first failing command with that command's exit code, which
 * lrsErrorStrategy needs to retry crashes (134, 137, 139, ...). The @HD line is
 * read with "|| true" on purpose: a BAM without a readable @HD goes to group NO_HD.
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
    set -eo pipefail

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
