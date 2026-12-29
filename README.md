# KG Vejle Germline PacBio LRS pipeline

## General info

PacBio LRS germline WGS pipeline used at Clinical Genetics, Vejle.

## Read handling

HiFi reads and fail reads are aligned **separately**:

```
uBAM ─ create_fofn ─┬─ pbmm2_align_hifi       ──► HiFi BAM ──► all analyses
                    └─ pbmm2_align_failedOnly ──► fail BAM ──► TRGT only
```

TRGT receives the fail reads through `--fail-reads`; every other tool uses the
HiFi alignment. HiPhase phases both and publishes both:

- `alignments/<sample>.<genome>.HifiReads.hiphase.bam`
- `alignments/failedReads/<sample>.<genome>.failedReads.hiphase.bam`

There is no merged all-reads alignment and no `extracthifi` step.

## Default analysis steps and tools used

- Alignment (pbmm2)
- Small variants (DeepVariant)
- Structural variants (Sawfish)
- Complex SV visualisation (SVTopo; TEST PHASE: complex SV report with single reads and dot plots against the
  sample's own assembly, lrsCustomTools `viz/complex_sv.py`, in `newToolsTest/customReports/<prefix>.complexSV.html`)
- In-house allele frequency annotation of SVs (SVDB)
- Repeat expansions (TRGT v4 + v5; disease loci and genome-wide adotto catalog)
- Repeat contraction (Kivvi 1.0; TEST PHASE: Kivvi 1.1 + D4Z4 / FSHD report in `newToolsTest/`, also section 08 of the germline DNA summary)
- MUC1 coding-VNTR frameshift screen (TEST PHASE, research use: card in `newToolsTest/customReports/`, also section 09 of the germline DNA summary)
- Disease STR report (TEST PHASE): TRGT 5.1 + TRGT 4 disease loci with benign / intermediate / pathogenic
  classes (local KG Vejle cutoffs first, then STRchive v2.28.0) in `newToolsTest/customReports/<prefix>.strReport.html`;
  section 07 of the germline DNA summary links to it. Cutoff files: `params.strCutoffs`, `params.strchiveLoci`
- Phasing (HiPhase)
- Pseudogenes (Paraphase)
- Pharmacogenomics (Starphase + PharmCAT)
- Mitochondrial variants (Mitorsaw)
- Methylation profiles (MethBat pileup, imprinting report, CpG-island profiles)
- QC (NanoStat, mosdepth, cramino, WhatsHap, MultiQC)

## Optional analysis steps (trios and related samples)

- Joint genotyping of small variants (GLNexus)
- Joint genotyping of structural variants (Sawfish)
- HPO-based gene and variant prioritisation (Exomiser / Genomiser)

---

# Usage

## Default samplesheet format (LabWare metadata output)

Single column, one sample per row, 7 underscore-separated fields:

1. rekvisition
2. NPN / sampleID
3. Bio. material
4. Analysis testlist
5. Gender (M=male, K=female)
6. Proband (T=true, F=false)
7. Internal reference (absent / single sample: `noInfo`)

```
0000012345_123456789012_11_SL-LWG-CNV_K_F_noInfo
```

**Gender must be M or K.** Anything else aborts the run at samplesheet parse
time rather than silently genotyping the sample as XX. 

## Custom samplesheet, unrelated samples

At least 3 tab-separated columns, in this order:

```
CASE_GROUP    NPN             GENDER
WGS_CNV       123456789012    female
WGS_CNV       234567890123    male
Pseudogene    345678901234    male
```

`CASE_GROUP` is the NPN for unrelated samples, or a group ID for samples that
should be analysed together. With `--jointSS`, output is grouped by this column.

## Custom samplesheet, trios / families

Two additional columns:

```
CASEID    NPN             GENDER    RELATION    AFFECTED_STATUS
trioID    113648565123    female    mater       normal
trioID    345678965123    female    index       affected
trioID    123456789123    male      pater       normal
```

`GENDER` must be `male`/`female`, `RELATION` one of `mater`/`index`/`pater`, and
`AFFECTED_STATUS` one of `normal`/`affected`/`unknown`. With `--hpo`, a pedigree
is generated and Exomiser runs for the family.

---

## Options and parameters

```
--help                  Show this help menu

--samplesheet   [path]: Path to samplesheet. Required (unless --input is used
                        without a samplesheet, or --familySS for family re-runs)

--input         [path]: Folder to use as input.
                            Default: search the KG Vejle archive across all runs

--jointSS       [bool]: Joint genotyping, output grouped per case
                            (use for trio and family analysis)

--customSS      [bool]: Custom samplesheet format (tab separated)

--jointCall     [bool]: Joint genotyping based on the first samplesheet column

--hpo           [path]: File with HPO terms (trios / family analyses)

--project             : Project run (switch, no value; see "Project runs"
                        below). The samplesheet name is the project name; all
                        samples share one output folder and one caseID.


### Read set selection
Default (no flag): HiFi + fail reads, aligned separately. TRGT uses both.

--hifiReads     [bool]: HiFi only. No fail alignment; TRGT runs without
                        --fail-reads.
--failedReads   [bool]: Fail reads only (debug / QC use).
--allReads      [bool]: DEPRECATED. Ignored with a warning — the default is now
                        what this used to mean.


### Sample filtering
--singleOnly    [bool]: Only samples with "noInfo" internal reference
--intrefOnly    [bool]: Only samples WITH an internal reference

--minHifiGB     [int]:  Minimum combined HiFi uBAM size per sample, in GB.
                            Default: 34
--minFailGB     [int]:  Minimum combined fail uBAM size per sample, in GB.
                            Default: 4
--minGB         [int]:  Legacy alias; overrides --minHifiGB if given.


### Skips
--skipQC        [bool]: Skip the QC module
--skipVariants  [bool]: Skip DeepVariant
--skipSV        [bool]: Skip Sawfish
--skipSTR       [bool]: Skip TRGT and Kivvi
--skipKivvi11   [bool]: Skip Kivvi 1.1 and the D4Z4 / FSHD report (TEST PHASE)
--skipStrReport [bool]: Skip the disease STR report (TEST PHASE; TRGT still runs)

### Test runs
--skipLrsStorage [bool]: Write nothing to lrsStorage (VCF stores, sawfish depth
                        files, TRGT, methylation, summaries, assembly store),
                        e.g. for a test run on low-input samples. The sample
                        folder, its mirror and the run summaries (lrsDocuments,
                        LabWare export) are written as usual. Default: false.
                        Cannot be combined with --assemblyOnly.

### pbCall (TEST PHASE, default on)
Every run also runs pbCall on the HiFi BAM. Output:
newToolsTest/pbCall_v<version>/ (PNG plots in plots/). Needs params.pbCallBin
(lrsShared).
--skipPbCall    [bool]: Do not run pbCall on the HiFi BAM. --pbCall is no longer
                        used (ignored with a warning).
--pbCallArgs    [str]:  Extra pbCall arguments, e.g. "--regions chr20"
                        (used by the assembly route too)

### Assembly route (TEST PHASE, default on)
Every run assembles the HiFi reads (pbhifiasm), places the contigs and the reads
on the reference through the contigs (pbalign), then runs pbCall --asm-bam.
--skipAssembly  [bool]: Do not run the assembly route. Output otherwise:
                        newToolsTest/assembly_pblab<release>_pbCall_v<version>/
                          ./            asmPbCall VCF (+ CNV report), contigs on
                                        the reference (hap1/hap2 BAM), lifted BAM
                          plots/        asmPbCall PNG plots
                          repeat/       asmPbCall TR report (tr.vcf.gz, tr.spanning.bam)
                          documents/    assembly versions, assemblyQC JSON + callable BED
                          fastaContigs/ contig FASTA per haplotype (+ fai, gzi)
                        Needs params.pblabDir and
                        params.pbCallBin (lrsShared) and <stem>.pai +
                        <stem>.contig.pai next to the genome FASTA. A failure does
                        not stop the run. Independent of --skipPbCall.
                        --addAssembly is no longer used (ignored with a warning).
                        Assembly QC (assembly_qc, lrsCustomTools assemblyQC/):
                        <prefix>.assemblyQC.json + .assemblyQC.callable.bed in
                        documents/, shown as section 06 of the germline
                        summary (missing there when the route failed).
                        The summary also gets the phased DeepVariant VCF to tell
                        runs of homozygosity from deletions in one-haplotype gaps.
--addAssemblyLiftedBam [bool]: Also publish the lifted read BAM (~30-45 GB).
--assemblyOnly  [bool]: Run the assembly route and nothing else; see
                        "Assembly store and assembly-only runs" below.
--assemblyForce [bool]: With --assemblyOnly, also run samples that are already in
                        the assembly store or failed its quality cutoffs.
--assemblyMinN50Mb [num]: Assembly store: lowest contig N50 in Mb, both haplotypes.
                            Default: 5
--assemblyMinCallable [num]: Assembly store: lowest diploid callable fraction of the
                        autosomes. Default: 0.93
--skipMuc1Vntr  [bool]: Do not run the MUC1 VNTR frameshift screen (muc1_vntr,
                        lrsCustomTools muc1VNTR/; TEST PHASE, research use).
                        Runs with the assembly route on the HiFi + fail hiPhase
                        BAMs and both haplotypes' contigs. Output in
                        newToolsTest/customReports/: <prefix>.muc1VNTR.html
                        (card), json/<prefix>.muc1VNTR.json and
                        muc1VNTR/<prefix>.muc1VNTR.hap.fa, plus the IGV bundle
                        muc1VNTR/<prefix>.muc1VNTR.igv/ (open session.xml in IGV
                        desktop; the same view is in summary section 09; needs
                        muc1_lr >= 1.1.0). The JSON is also copied to lrsStorage
                        (clinicalSummaries/germline/json/). Needs the conda env
                        params.condaEnvs.muc1lr. A failure does not stop the run.

### Complex SV report (TEST PHASE, default on)
Next to SVTopo. Draws complex SVs as letter segments from the SVDB-annotated sawfish calls,
with the reads that show the order and, when the assembly route ran, a dot plot of hg38
against the sample's contigs. Output in newToolsTest/customReports/:
<prefix>.complexSV.html, json/<prefix>.complexSV.json and complexSV/ (events.tsv = the
events, dropped.tsv = every call that was not used, with the reason). A failure does not
stop the run.
--skipComplexSv [bool]: Do not make the complex SV report
--complexSvArgs [str]:  Extra complex_sv.py arguments, e.g. "--max-frq 0.01" or
                        "--region chr2:81290000-81372000" (draw it whatever the rules say)

### Tool versions (TEST PHASE)
--latestVersions [bool]: Newer tool versions where a test env exists; output
                        folders get the _latestToolVersions suffix; nothing is
                        copied to lrsStorage (VCF stores, TRGT, methylation,
                        summaries), so test runs never overwrite production files.

### SV frequency annotation (svdb)
svdb 2.12.2 on the 1,143-sample in-house DB through svdb_fastquery (lrsCustomTools
svdb/) in every run.
--svdbLatest    [bool]: false = roll back to svdb 2.8.3 on the 184-sample DB
--svdbCompare   [bool]: Also query each sample with plain svdb (shadow arm,
                        ~15 h per sample) and compare every site
                        (structuralVariants/svdbCompare/)
--svdbExtraQuery [str]: A second, fast svdb query with stricter matching runs by
                        default (overlap=0.9,bnd_distance=1000), added as
                        OCC_STRICT/FRQ_STRICT next to OCC/FRQ. Give other settings
                        (comma-separated, no dashes, e.g. overlap=0.8) or none to
                        switch it off
--svdbExtraTag  [str]: Tag name of the extra query (default STRICT)

### SLURM execution
-profile slurm:         Run on the KG Vejle SLURM cluster
                            Default: run locally on the launching node
--slurmA        [bool]: Use nfs_fast_a for the work directory instead of
                            nfs_fast_b
```

**Note:** if any of `--skipVariants`, `--skipSV` or `--skipSTR` is set, phasing
is disabled — HiPhase needs DeepVariant, Sawfish and TRGT output. 

### Assembly store and assembly-only runs (`--assemblyOnly`)

Every run with the assembly route also copies each good assembly to one shared place on
lrsStorage, as raw material for a contig background:

```
<lrsStorage root>/<genome>/assembly/pblab<release>/
    contigsFasta/            hap1/hap2 contigs.fa.gz (+ fai, gzi)
    contigsBam/              hap1/hap2 contigs on the reference (+ bai)
    asmPbCall_v<version>/    asmPbCall.vcf.gz (+ tbi)
    assemblyQC/              assemblyQC.json, assemblyQC.callable.bed, assembly.versions.txt
    graph/                   hap1/hap2 noseq.gfa.gz: the assembly graph without its sequence
    sampleInfo/              <prefix>.assemblySample.json
    failedQC/                assemblies below the cutoffs: QC files and assemblySample.json only
```

An assembly is stored when both haplotypes have a contig N50 of at least 5 Mb and at least
93% of the autosomes are covered by exactly one contig per haplotype (diploid callable).
The cutoffs are provisional: in 16 samples, all 12 at 19.6x or more passed and all 4 at
11-15x failed. Change them with `--assemblyMinN50Mb` and `--assemblyMinCallable`. They
decide only what is stored: in a full run the sample folder gets its files either way.

- `sampleInfo` holds sample, sex, family (samplesheet field 7, null for `noInfo`),
  proband, HiFi uBAM size, tool versions, the QC numbers with the cutoffs used, and every
  stored file with its size. A sample is stored only when all its steps completed.
- Use the samples listed in `sampleInfo`. A `failedQC` record can stay behind when the same
  sample passes later.
- `--project` runs write to `assembly/projects/<name>/pblab<release>/`.
- Nothing is stored with `--latestVersions` or `--skipLrsStorage` (test runs), with `--pbCallArgs` (the calls
  could be partial), or by a full run with the input size gate below its default
  (validation runs).

`--assemblyOnly` runs only this route (no alignment, variant calling, phasing, MUC1
screen, summary or joint calling) and writes only to the assembly store: nothing in the
sample folders, no mirror, no LabWare run summaries.

- Needs `--samplesheet`. Reads HiFi uBAMs only, so samples without fail reads run too.
- The size gate (`--minHifiGB`) applies with its normal default and counts the HiFi uBAMs
  only, whereas a full run counts HiFi + fail. Samples below it are listed, not run.
- An assembly below the cutoffs stops after its QC: no lift and no variant calling.
- Samples already in the store for the same pblab release are left out; use
  `--assemblyForce` to run them again (e.g. after a top-up). Samples that failed the
  cutoffs are left out too, until their input or the cutoffs change.
- A failed sample does not stop the others. `runInfo/<date>_<sheet>/` gets
  `assemblyOnly.samples.txt` (what was run, left out or too small), `assemblyOnly.stored.txt`,
  `assemblyOnly.failedQC.txt` (with the reason) and, after failures, `FAILED_TASKS.txt`.
- Refused at launch with `--latestVersions`, `--skipLrsStorage`, `--pbCallArgs`, `--skipAssembly`,
  `--failedReads`, `--familySS` / `--familyDir`.

### Project runs (`--project`)

For research / project samples that should be collected in one place, apart
from clinical samples. Works with the default samplesheet and with `--jointSS`
sheets. `--project` is a switch; the project name `<name>` is the samplesheet
file name without `.txt` (letters, digits, `.`, `_`, `-`).

- Output: one folder for all samples (`alignments/`, `SNV_and_INDELs/`,
  `structuralVariants/`, ...):
  `/lnx01_data3/pacBioAnalyzedSamples/<genome>/projectData/<name>_<readSet>/`.
  `--outdir <dir>` replaces the projectData folder: `<dir>/<name>_<readSet>/`.
  Clinical runs are unchanged (`<genome>/<year>/...`, or `<outdir>_<readSet>`).
- Every sample gets caseID = `<name>`: one MultiQC report
  (`QC/<name>.MultiQC.DNA.html`), and `--jointCall` / `--jointSS` joint-call
  the whole project (GLnexus, Sawfish, SVDB) into `jointCalls/`.
- Shared locations: lrsStorage and lrsDocuments output (VCF stores, TRGT,
  methylation, clinical summaries, run summaries, LabWare run summaries) goes
  to a `projects/<name>/` subfolder of each, with the usual structure below it.
- `--singleOnly` / `--intrefOnly` still select samples; the layout stays
  `project`.
- Refused (the run stops at launch): a value after `--project`, no
  `--samplesheet`, `--hpo` (Exomiser would treat the whole project as one
  family), `--outputLayout`, `--familySS` / `--familyDir`, `--rnaSS` (germline
  RNA is not covered).

---

## Usage examples

Analyse all samples in the default samplesheet, all default steps:

```
nextflow run MadsAagaard/pacbioGermline -r main --samplesheet /path/to/samplesheet.txt
```

Same, on SLURM:

```
nextflow run MadsAagaard/pacbioGermline -r main --samplesheet /path/to/samplesheet.txt -profile slurm
```

Skip QC and SV calling:

```
nextflow run MadsAagaard/pacbioGermline -r main --samplesheet /path/to/samplesheet.txt -profile slurm --skipQC --skipSV
```

Trio analysis with Exomiser:

```
nextflow run MadsAagaard/pacbioGermline -r main --samplesheet /path/to/samplesheet.txt -profile slurm --hpo /path/to/hpo.txt --jointSS
```

Assemblies only, stored on lrsStorage:

```
nextflow run MadsAagaard/pacbioGermline -r main --samplesheet /path/to/samplesheet.txt -profile slurm --assemblyOnly
```

Project run, all samples in one folder, joint-called as one project:

```
nextflow run MadsAagaard/pacbioGermline -r main --samplesheet /path/to/PROJECT-NAME.txt -profile slurm --project --jointCall
```

---

# Output

Depending on the options and samplesheet used, output is stored per sample
(tools as subfolders per sample) or grouped by case. See KG Vejle infonet for
details.
