# Overview of the steps

Modules run per sample-sheet row, always in this order (whatever order `-m` lists them in):

`qc → contam → prep → split → human → nonhuman → mirna_origin → assembly → novel → fragments → bins → crispr` (optional: `chimera`), and per sample
afterwards `--compare`.

```mermaid
flowchart TD
  raw[(raw FASTQ)] --> qc
  qc[qc: FastQC, cutadapt, FastQC] --> trimmed[(trimmed reads<br/>18–MAXLEN nt)]
  trimmed --> contam[contam: library QC]
  asm[(contigs + GFF)] --> prep[prep: stage contigs, GFF → BED]
  trimmed --> split{split: human?}
  prep --> split
  split -->|human| H[(human reads)]
  split -->|non-human| N[(non-human reads)]
  H --> human[human: miRNA → tRNA → rRNA → other]
  N --> nonhuman[nonhuman: RiboDetector, Kraken2/Bracken,<br/>tRNA → miRNA-like → Rfam]
  nonhuman --> mirna_origin["mirna_origin: miRNA-like reads vs<br/>human genome / own contigs"]
  mirna_origin -.->|clearly human miRNAs| H
  N --> assembly["assembly: bowtie on contigs → BAM (NH),<br/>feature / function counts"]
  assembly -->|BAM| novel[novel: clusters, ARAGORN, cmscan, RNAfold]
  assembly -->|BAM| fragments[fragments: tRNA / rRNA fragment classes]
  assembly -->|BAM| bins[bins: contig / feature / bin / taxon counts]
  assembly -->|BAM| crispr[crispr: crRNAs per array / spacer]
  bins --> compare["--compare: Ext vs Int vs metaT vs metaG"]
  compare --> report["--report: per-sample PDF / HTML"]
  report --> cohort["--cohort: all samples + metadata"]
```

A finished module writes `log_cluster_jobs/<type>/.<module>.done` and is skipped on re-runs unless `-f`
is given. Tool logs go to `log_cluster_jobs/<type>/<module>/`.

---

## 1. qc — trimming and FastQC

| step | tool | parameters (config) |
| --- | --- | --- |
| stage raw reads | `cp` / `ln -s` | `STAGE_MODE` |
| FastQC on raw reads | FastQC | `-t THREADS` |
| adapter + quality + length trimming | cutadapt | `-a ADAPTER_3P [-a ADAPTER_3P[ADAPTER_3P_TRUNC:]] -q TRIM_QUALITY -m MINLEN -M MAXLEN CUTADAPT_EXTRA` |
| FastQC on trimmed reads | FastQC | |

Defaults: `ADAPTER_3P=AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC`, `TRIM_QUALITY=15`, `MINLEN=18`, `MAXLEN=50`
(use the read length, e.g. 100 for 52-nt reads, to keep reads without adapter), `CUTADAPT_EXTRA` e.g.
`--poly-a --trim-n`.

The second adapter is the 3′ adapter without its first `ADAPTER_3P_TRUNC` (10) bases. A regular 3′
adapter is only recognised from its first base, so dimers whose read starts *inside* the adapter
(observed: `GGAAGAGCACACG…` + index + P7, the NEBNext index primer, 0.38 % of one library) passed
trimming unchanged. With the suffix adapter they are cut to ≤ 10 nt and removed by `-m`; normal reads
still match the full adapter (cutadapt keeps the match with most matching bases). The QC
`adapter_dimers_raw` metric counts both forms.

## 2. contam — library QC (`srna_pipeline.sh`)

Writes `Stats/<type>/<sample>.<type>.qc_summary.tsv` with

* adapter dimers in the raw reads (read starts with the first 12 nt of the adapter),
* the cutadapt outcome (with adapter, too short, too long, passing),
* library complexity: distinct and singleton sequences, share of the 10 most frequent sequences,
* one line per contaminant FASTA in `CONTAM_FA` (bowtie `-v CONTAM_MISMATCHES -k 1`),

plus the `QC_TOP_SEQS` most frequent sequences (`*.overrepresented.tsv`) and per-target contaminant hits.

## 3. prep — contigs and annotation

Copies the contigs to `Assembly/<sample>.mgmt.assembly.merged.fa.gz`, the GFF to
`Analysis/annotation/<sample>.gff` (strand `?` → `.`) and converts it to `<sample>.bed` (`gff2bed`).
Shared by all types of a sample and protected by a lock.

## 4. split — human vs non-human

The trimmed reads are split into **human** and **non-human** reads. The exact rule is given in
[Read definitions](definitions.md#human-read); in short:

1. reads shorter than `HOST_MIN_LEN` (20 nt) are not tested here (too many random hits); the clearly human
   miRNAs among them are recovered later by module `mirna_origin`;
2. bowtie 1 end-to-end against the human genome, `-k 1 --best`, `-v HOST_SHORT_MISMATCHES` (0) for reads
   < `HOST_SHORT_LEN` (22 nt), `-v HOST_MISMATCHES` (default 0, i.e. exact matches at every length) for
   longer reads;
3. genome-unmapped reads are mapped the same way against the human transcriptome (exon junctions);
4. **assembly check**: every human hit is mapped to the sample's own contigs; a read that matches a contig
   with no more mismatches than the human reference is moved back to non-human;
5. human reads are de-duplicated by name (`seqkit rmdup`) → `*.human.rmDup.fastq.gz`.

Outputs: `Preprocessing/<type>/<sample>.human.fastq.gz`, `.human.rmDup.fastq.gz`, `.nonhuman.fastq.gz`,
`Stats/<type>/<sample>.<type>.read_stats.tsv`, `.human_length_dist.tsv`, `.seqkit.txt`.

## 5. human — human small-RNA classes

Sequential bowtie 1 search (`-v 1 -a --best`) of the human reads; reads not matched at one level go to the
next (details in [Classification](classification.md#human-reads)):

`miRNA → tRNA → rRNA → other ncRNA → unknown`

Counts per sequence feature are fractional (`sam_fractional_counts.py`: a read with n best hits adds 1/n
to each). `summarize_human_subtree.py` writes the summary table per class.

## 6. nonhuman — microbial small-RNA classes

1. **rRNA filter**: RiboDetector (`--len` = mean read length) splits rRNA / non-rRNA reads. Short rRNA fragments
   are often missed and end up in the Rfam class screen (step 7) as rRNA; their sequences are written to
   `rfam/<s>.rfam_rRNA.seqs.gz` and excluded, together with the RiboDetector reads, from the antisense counts
   and the novel loci.
2. **rRNA taxonomy**: Kraken2 (`--confidence KRAKEN_CONF`, `--minimum-hit-groups KRAKEN_MINHITGROUPS`,
   `--report-minimizer-data`, `--memory-mapping`) on the rRNA reads; report filtered to taxa with
   ≥ `KRAKEN_REPORT_MINREADS` clade reads and (species) ≥ `KRAKEN_MIN_DISTINCT_MINIMIZERS` distinct minimizers; Bracken (`-r 50 -t BRACKEN_MIN_READS`) on the filtered report
   at the ranks `K P C O F G S`.
3. non-rRNA reads are **collapsed** to unique sequences with counts.
4. **tRNA**: bowtie `-v 1 -a --best --strata --fullref` against microbial tRNAs; a sequence with n equally good hits
   counts 1/n for each (`NONHUMAN_TIES=fractional`; `first` = bowtie `-k 1`, one arbitrary hit) → counts per tRNA,
   phylum/class, species, amino acid, anticodon. The tRNA and Rfam indices hold each distinct sequence once
   ([collapsed references](installation.md#collapsed-trna-and-rfam-references), built on first use).
5. tRNA-unmatched sequences of 18–26 nt (`MIRNA_LIKE_*`) → **miRNA-like**: exact match (`-v 0`) to
   eukaryotic miRNAs.
6. everything left (miRNA-unmatched 18–26 nt + all > 26 nt) → **Rfam classes**: bowtie `-v 1 -a --best --strata --fullref`, equally good hits shared as for tRNAs (the full reference header, with spaces, is needed to parse class, family and taxon);
   counts per class, taxon, family and accession.
7. remaining sequences = **unknown** (`nonhuman/unknown/<sample>.unknown.fa`).

## 6b. mirna_origin — where do the miRNA-like reads come from?

`srna_mirna_like.py` maps every distinct miRNA-like sequence (bowtie 1, exact by default,
`MIRNA_ORIGIN_MISMATCHES=0`) against all miRBase mature miRNAs, the human mature miRNAs, the human genome and the
sample's own contigs, and calls an origin per sequence: `contig_only` (microbial support), `human_only`, `both`,
`neither` (diet / other eukaryotes / isomiRs). Sequences that are **clearly human** — identical to a human mature
miRNA, exact in the human genome and not on the contigs — are written as human rescue tables
(`MIRNA_HUMAN_RESCUE=1`); report, QC and cohort then count them as human (see
[definitions](definitions.md#human-mirnas-recovered-from-the-mirna-like-class)). Takes seconds per library; needs the
human genome and assembly bowtie indices (already built by `split`).

## 7. assembly — mapping on the sample's contigs

The **one** mapping of the non-human reads to the contigs; its BAM is used by `novel`, `fragments`,
`bins` and `--compare`.

1. uncollapsed non-human reads → bowtie `-v ASSEMBLY_MISMATCHES --best --strata` and at most
   `ASSEMBLY_MAX_HITS` (50) equally good hits (`-k`; 0 = all hits, `-a`) on the contigs (bowtie index of the
   contigs, built once and shared with the host-split rescue);
2. the number of hits of each read is added as `NH:i:<n>`; sorted, indexed BAM
   `Analysis/<type>/assembly/<sample>.bam` (unmapped reads included);
3. `srna_bins.py`: every alignment counts 1/NH and is assigned to the feature it overlaps best on the
   **same strand** (sense); if there is none, to a feature on the opposite strand (`antisense_<type>`);
   otherwise `intergenic`. Outputs: feature counts (with gene and product), categories, contigs, functional
   terms of the CDS (`functions.tsv`: COG, KEGG KO/pathway/module/BRITE, EC, GO, Pfam, TIGRFAM, eggNOG;
   every term of a gene gets the gene's reads), read lengths of mapped and unmapped reads;
4. `mapping_summary.tsv`: input, mapped, unmapped reads, alignments.

## 8. novel — novel ncRNA loci

Reads that RiboDetector classified as rRNA (module nonhuman), and reads with an Rfam rRNA hit
(by sequence, `RRNA_EXCLUDE_RFAM=1`; RiboDetector misses many short fragments), are left out before clustering
(`NOVEL_EXCLUDE_RRNA=1`): otherwise they form candidate loci on unannotated or partial rRNA genes at contig
ends — about a third of all candidates in a test library — which cost cmscan time and are not novel.
tRNA / tmRNA loci are already excluded by the annotation and ARAGORN.

**rRNA rescue** (`RRNA_RESCUE=1`, first step of the module, needs cmscan). Read-based filters do not catch all
rRNA reads: in BXXX1 one unannotated 23S gene behind a 16S–tRNA-Ala–tRNA-Ile operon fragment carried 59 % of all
remaining CDS-antisense reads, on a "hypothetical protein" predicted on the other strand. The module therefore takes
the CDS with ≥ `RRNA_RESCUE_MIN_ANTISENSE` (20) antisense reads and sense ≤ `RRNA_RESCUE_MAX_SENSE_RATIO` (0.1) ×
antisense from `assembly/<s>.feature_counts.tsv`, searches their contigs with cmscan against the Rfam rRNA models only
(5S, 5.8S, SSU, LSU; extracted once from `RFAM_CM` into `RRNA_RESCUE_CM`, default `<outdir>/.shared/Rfam.rRNA.cm`),
writes the hits that do not overlap an annotated rRNA to `assembly/<s>.rRNA_rescue.bed` (type `rRNA`, product with
the Rfam family, score and E-value) and **recounts the assembly mapping** with them (`feature_counts`,
`category_counts`, `functions`, … are rewritten; the log shows antisense_CDS before → after). The rescued genes are
used by all later steps of the type — novel-loci annotation, `fragments` (rRNA fragments and integrity), `bins`,
and re-runs of `assembly`. CDS on the opposite strand of a rescued gene (overlap ≥ 50 % of the shorter one) are
**flagged** (`flag = opposite_rescued_rRNA` in `feature_counts.tsv`): they are left out of `functions.tsv`, the
top-gene tables of the report and the feature comparisons with metaT / metaG (their metaT reads are most likely
residual rRNA as well). The original GFF is **not** changed; `Analysis/annotation/<s>.rRNA_rescued.gff` is the GFF3
with the rescued genes of all types (source `cmscan`) and `note=opposite_rescued_rRNA` on the flagged CDS — for
genome browsers or to feed back upstream. For older runs: `-m novel,fragments,bins -f` and `--compare --report`
(no remapping).

1. alignments from the assembly BAM (weight 1/NH);
2. reads merged per strand into clusters (`bedtools merge -d NOVEL_MERGEDIST`);
3. clusters kept with length `NOVEL_MINLEN`–`NOVEL_MAXLEN` (18–250 nt) and ≥ `NOVEL_MINREADS` (10) reads.
   Read support is weighted: each alignment of a read with *n* equally good hits counts 1/*n*, so
   repeated loci (rRNA operons, multi-copy tRNAs) are not inflated. Candidate BEDs: column 7 = weighted
   reads, column 8 = alignments;
4. annotation = GFF features + ARAGORN tRNA/tmRNA (+ tRNAscan-SE if `RUN_TRNASCAN=1`);
5. candidates (reads are stranded): only clusters with **no feature on their own strand**; of these
   **intergenic** = no feature on either strand, **antisense to CDS** = opposite a CDS;
6. candidates with an Rfam hit (`cmscan CMSCAN_OPTS`, default `--rfam --cut_ga --toponly`: only the RNA strand of the candidate; truncated hits are allowed since candidates are fragments of longer RNAs) are separated; the rest are folded (`RNAfold`).
7. **locus features** (`scripts/srna_loci.py`, `NOVEL_LOCUS_FEATURES=1`): what tells a regulatory sRNA from a
   degradation fragment (Papenfort, *Nat. Rev. Microbiol.* 2027), per candidate in `<s>.loci.tsv`:
   * **context**, in transcript direction, relative to the genes of the locus' own strand: `utr3` (starts within
     `NOVEL_UTR3` = 150 nt after the end of a gene: 3′ UTR-derived sRNAs, often cut off by RNase E), `utr5` (ends
     within `NOVEL_UTR5` = 150 nt before a gene start: leaders, riboswitches, 5′ UTR-derived sRNAs), `between` (both:
     the gap of two genes of an operon), `standalone` (no gene of its strand nearby: own promoter);
     antisense loci are `antisense_RBS` when they cover the translation start (start codon ± 30 nt) of the opposite
     CDS — the window most cis-antisense and trans sRNAs act on — else `antisense_CDS`;
   * **intrinsic terminator**: a stem-loop followed by a U-tract (≥ 4 U in its first 8 nt) whose U-tract starts
     within 30 nt of the locus' 3′ end; the site with the lowest stem energy minus 1 kcal/mol per U (as
     TransTermHP weighs hairpin and tail) is taken, and it counts as terminator at ≤ `NOVEL_TERM_MAX_DG` (−8
     kcal/mol). The energy comes from a scan of perfect stems (4–15 pairs ending 0–3 nt before the tract, G-U allowed,
     loop 3–12) with Turner 2004 stacking, loop-initiation and terminal AU penalties; the *E. coli* trp terminator
     scores −9.7 kcal/mol. Calibration on BHC01 sRNA-Int, against the same 2,033 loci shifted by 300 nt: 12.4 % vs
     3.0 % terminators at −8 (4.1×), 10.9 % vs 2.3 % at −10. RNAfold's MFE of the 40 nt before the tract separates
     far less (42 % vs 32 % at −8: almost any 40 nt fold), so it is only reported (`term_mfe_rnafold`);
   * **U-tail**: consecutive U after the stem (`u_run`) and `tail_class` long (≥ 6 U, the tails Hfq prefers),
     short (3–5 U, enough for ProQ) or none;
   * **RNA chaperones of the locus' bin**: Hfq (Pfam PF17209 or gene *hfq*), ProQ/FinO (PF04352, *proQ*), CsrA/RsmA
     (PF02599, *csrA*, product "carbon storage regulator"; not the gene name *rsmA*, which Bakta gives the universal
     16S rRNA methyltransferase KsgA) among the bin's CDS (`<s>.bin_chaperones.tsv` lists them per bin). Many gut Bacteroidota
     have no Hfq: Hfq-dependent trans-acting sRNAs are not expected there;
   * the best Rfam hit of the locus.

   Validation on BHC01 and the regulator panel: [Regulatory sRNA features](regulatory.md).

## 9. fragments — tRNA / rRNA fragment analysis (`srna_pipeline.sh`)

Every alignment of the novel BAM overlapping a tRNA, rRNA or tmRNA (`FRAG_TYPES`) on the same strand by
≥ `FRAG_MIN_OVERLAP` of its length is classified by its position on the parent RNA (multi-mappers 1/n);
see [Classification](classification.md#trna-and-rrna-fragments). Features with ≥ `FRAG_MIN_READS` reads
get per-position 5′-end, 3′-end and coverage profiles (cleavage sites).

**RNA integrity** (`scripts/srna_integrity.py`, run at the end of the module). A RIN-like 5′→3′ coverage skew
does not apply to size-selected sRNA libraries, so integrity is read from how *defined* the fragment ends are.
Processed RNAs (mature tRNAs, tRNA halves, crRNAs) have sharp ends; random chemical or nuclease degradation gives
diffuse ends and an even spread of fragments along long RNAs. Indicators in `<s>.integrity.tsv`:

| indicator | meaning |
|---|---|
| `reads_le20nt_fraction`, `reads_ge30nt_fraction`, `median_read_length` | read length profile of all reads entering the assembly mapping |
| `tRNA_mature_end_fraction` / `tRNA_internal_fraction` | tRNA reads with ≥ 1 end at the mature 5′/3′ end vs. internal fragments (i-tRFs; ↑ degraded) |
| `tRNA_3p_CCA_fraction` | 3′-anchored tRNA reads carrying the terminal CCA (↑ intact) |
| `tRNA_halves_fraction` | anticodon cleavage — a stress response, **not** a degradation measure |
| `tRNA/rRNA_5p_end_entropy`, `*_top3_share` | normalised entropy of end positions per feature (≥ 50 tRNA / ≥ 200 rRNA reads) and share of the three main end positions (needs `fragments.ends.tsv`) |
| `rRNA_bin_evenness` | evenness (0–1) of fragment midpoints over 10 bins along complete 16S/23S genes (↑ random cuts) |
| `rRNA_16S/23S_5p_3p_log2ratio` | reads in the 5′ vs. the 3′ 30 % of complete genes |

`<s>.integrity.profile.tsv` has the 10-bin profiles, `<s>.integrity.features.tsv` the per-feature end statistics.
The indicators are relative: compare samples **within one fraction** (cell-free sRNA-Ext is expected to differ
from sRNA-Int for biological reasons) and, where available, against RIN/DV200 of the same extractions.

## 10. bins — counts per contig, feature, bin and taxon (`srna_pipeline.sh`)

Each alignment is assigned to the feature it overlaps best (≥ `BINS_MIN_OVERLAP`): same strand →
`<type>`, opposite strand only → `antisense_<type>`, nothing → `intergenic`. Counts are summed per contig,
feature, category, bin (from `contig2bin`, with GTDB-Tk taxonomy, completeness, contamination and
quality class HQ/MQ/LQ) and GTDB rank. In `--compare`, the bin tables carry the same columns and the
summary adds a correlation over HQ + MQ bins only.

## 10b. crispr — small RNAs on CRISPR arrays (`srna_pipeline.sh`)

CRISPR arrays (Bakta `CRISPR` with `crispr-repeat` / `crispr-spacer` units; arrays carry no strand) are
transcribed into a pre-crRNA that is processed into mature **crRNAs** (spacer + part of a repeat). Highly
expressed arrays therefore show up as sRNA peaks on single spacers, as in metatranscriptomic examples.
`scripts/srna_crispr.py` reads the assembly BAM (weight 1/NH) and for every array

* counts all reads on the array (≥ 50 % of the read inside), reads per kb, and infers the **transcribed
  strand** from the read strands (`strand_fraction` = share of the majority strand);
* assigns each read on the transcribed strand to the **spacer** it overlaps by ≥ 10 nt (largest overlap),
  otherwise to the repeat it overlaps most; units are listed in transcription order;
* records the 5′ and 3′ read ends relative to the spacer (`crispr_ends.tsv`): e.g. type II crRNAs start
  inside the spacer and end ~20 nt into the following repeat;
* finds Cas genes within 10 kb on the same contig and assigns the **CRISPR-Cas type** (cas9/csn2 → II,
  cas3 → I, cas10/csm/cmr → III, cas12 → V, cas13 → VI; only cas1/cas2 → "adaptation only"), with the reads
  on the cas genes from the assembly feature counts;
* adds bin and GTDB taxonomy (`contig2bin`, `gtdbtk` columns of the sample sheet).
* **tracrRNA candidates** (type II and V arrays; needs the contigs): type II systems need a trans-activating
  crRNA (tracrRNA) that pairs with the repeat part of each crRNA and is usually encoded next to cas9. Read clusters
  in the CRISPR-Cas locus (array and Cas genes ± 1.5 kb, outside the array; ≥ 10 weighted reads, 30–300 nt) are
  aligned locally with the reverse complement of the crRNA repeat (Smith-Waterman, G·U pairs allowed), including
  30 nt upstream of the reads (RNase III cuts inside the repeat:anti-repeat duplex, so the mature tracrRNA often
  starts within the anti-repeat; `antirepeat_nt_before_reads`). A cluster is
  a candidate if ≥ 15 nt align with ≥ 75 % base pairs and the score beats ≥ 99 % of 500 shuffled versions of the
  cluster sequence (`p_shuffle` ≤ 0.01). `<s>.crispr_tracr.tsv` lists every cluster with position relative to
  cas9, main 5′ / 3′ ends, the alignment and the verdict; candidates are drawn green in the CRISPR locus plots.

Outputs (`Analysis/<type>/crispr/`): `<s>.crispr_arrays.tsv`, `<s>.crispr_units.tsv` (spacer sequences
included, e.g. to search protospacers), `<s>.crispr_ends.tsv`, `<s>.crispr_lengths.tsv`, `<s>.crispr_genes.tsv` (Cas genes) and
`<s>.crispr_coverage.tsv` (per-base + / − coverage of the 5 arrays with most reads, with their Cas genes and
500 nt flanks; run-length encoded) for the locus plots of the report.

## 10c. chimera — chimeric reads, candidate RNA–RNA interactions (optional, experimental, `-m chimera`)

> **Experimental.** In a pilot (one sample, sRNA-Int, sRNA-Ext and metaT) the arms of sRNA-library chimeras paired
> better than shuffled and re-paired arms in all classes of pairs alike (rRNA, tRNA, mRNA, sRNA-like), i.e. a general
> preference for partially paired fragments during library preparation or RNA decay, not a specific sRNA–target
> signal; metaT chimeras showed no complementarity and no same-organism enrichment. Without crosslinking and
> proximity ligation (CLASH, RIL-seq), treat pairs as hypotheses only.

Exploratory module, not part of the default module list. Methods such as CLASH (Kudla et al. 2011) and RIL-seq
crosslink RNA duplexes and ligate the partners before sequencing, so one read contains both RNAs. Standard sRNA
libraries skip these steps: chimeric reads are mostly library artefacts (template switching, ligation of abundant
RNAs). The module therefore pairs every chimera with a test that real duplexes pass and random joins do not.

`scripts/srna_chimera.py`:

* **candidates**: reads not mapped end-to-end on the contigs (unmapped records of the assembly BAM),
  ≥ 2 × `CHIMERA_MIN_ARM` nt, not low-complexity; identical sequences collapsed
* **arms**: the first and last `CHIMERA_MIN_ARM` nt are mapped exactly with bowtie (≤ `CHIMERA_MAX_HITS` hits),
  then extended along the contig (≤ `CHIMERA_ARM_MISMATCHES`); the two arms must cover the read
  (≤ `CHIMERA_MAX_GAP` nt in between; overlapping arms = ambiguous junction)
* **class**: `inter` (different contigs), `intra` (same contig, not colinear), `colinear` (same strand, 3′ arm
  ≤ `CHIMERA_COLINEAR_MAX` nt downstream: deletions / local template switches; reported, not used further).
  If any placement of the arms is colinear, the read is counted as colinear.
  Two further artefact classes are reported and not used: `contig_edge` (the junction sits at the end of one contig
  and the start of another: assembly break) and `divergent` (the whole read is ≥ 85 % identical to the contig of
  one arm: a strain variant or redundant contig, not two RNAs).
* **annotation** of each arm: rRNA (incl. cmscan-rescued), tRNA, ncRNA, CRISPR, CDS, 5′ UTR
  (`CHIMERA_UTR5` nt upstream of a CDS start), 3′ UTR, novel sRNA locus (module novel), intergenic; `_as` = antisense
* **pairs of features**: reads, unique sequences and enrichment over the arms' overall chimera frequency
  (one-sided hypergeometric test as in RIL-seq, BH-FDR)
* **organism**: bin and GTDB taxon of each arm; for inter-contig chimeras the share with both arms in the same bin,
  against the share expected from the arms' bin frequencies (`chimera_bins.tsv`): real sRNA–target pairs are mostly
  within one organism, random joins of abundant RNAs mostly between organisms
* **complementarity**: duplex free energy (ViennaRNA `RNAduplex`) of both arms ± `CHIMERA_FLANK` nt against two
  nulls with `CHIMERA_NULL` draws each: the 3′ arm **dinucleotide-shuffled** (same composition, so GC content and
  organism do not count as pairing; main test, `p_complementarity`, `p_observed_lower_than_null`) and the 3′ arms of
  other chimeras (re-paired). Mann–Whitney per group of pairs (rRNA–rRNA, rRNA–other, tRNA–other, sRNA-like–mRNA,
  mRNA–mRNA, other). Only reads that contain both arms are tested (metaT discordant pairs are not: the mates are
  not the pairing regions).

Interpretation: the rRNA–rRNA and colinear groups are the background. A group whose arms pair better than
re-paired arms (low `p_observed_lower_than_null` in `chimera_energy.tsv`), above all sRNA-like–mRNA (ncRNA, novel
sRNA or intergenic arm with a 5′ UTR / CDS arm), points to real RNA–RNA duplexes; pairs are candidates for
validation, not a measured interactome. With 50-nt reads the arms are 18–32 nt, so most targets are seen only
through a short stretch.

**metaT chimeras** (`scripts/srna_chimera_mt.py`, same module, once per sample; `CHIMERA_MT=1`): the IMP3 metaT
BAM (`<IMP>/Assembly/mt.reads.sorted.bam`, bwa-mem2 `-M`) gives longer partners: **split reads** (primary +
supplementary / secondary alignment, each part ≥ `CHIMERA_MT_MIN_ARM` nt, together covering the read; junctions
at the ends of two contigs = assembly break, class `contig_edge`, not used) and **discordant pairs** (R1 and R2
on different contigs, MAPQ ≥ `CHIMERA_MT_MIN_MAPQ`; mates pointing to a contig end < `CHIMERA_MT_EDGE` nt away
are assembly breaks). The RNA strand follows the library strandedness (`CHIMERA_MT_STRAND=auto`: R1 sense or
antisense to CDS). IMP3 removes rRNA reads before mapping, so rRNA chimeras are largely missing in metaT.
Outputs in `Analysis/metaT/chimera/` (same tables).

Outputs (`Analysis/<type>/chimera/`): `<s>.chimera_summary.tsv`, `<s>.chimera_reads.tsv.gz`,
`<s>.chimera_pairs.tsv` (with bin / taxon of both arms), `<s>.chimera_typepairs.tsv`, `<s>.chimera_energy.tsv`,
`<s>.chimera_bins.tsv`.

## 11. --compare — sRNA-Ext vs sRNA-Int vs metaT vs metaG (`srna_pipeline.sh`)

Per sample, every available pair of sources is compared **on its own**, in its own folder
`Analysis/comparison/<A>_vs_<B>/`. Pair names have a fixed order — `sRNA-Ext`, `sRNA-Int`, other sRNA
types, `metaT`, `metaG` last — so a log2 ratio always means *first / second*:

| pair | question |
| --- | --- |
| `sRNA-Ext_vs_sRNA-Int` | which small RNAs are released / exported rather than kept in the cells |
| `sRNA-Int_vs_metaT` | small RNAs relative to the transcription of the same gene (processing or degradation products vs. specifically enriched sRNAs) |
| `sRNA-Ext_vs_metaT` | the same for the cell-free fraction |
| `sRNA-Int_vs_metaG`, `sRNA-Ext_vs_metaG` | sRNA signal relative to gene/contig copy number (abundance-corrected) |
| `metaT_vs_metaG` | classical expression per copy, as a reference for the sRNA ratios |

For each pair and level (feature, contig, bin):

* entries with ≥ `COMPARE_MIN_COUNT` raw reads in at least one of the **two** sources are kept;
* counts are normalised to CPM within each source, ratio `log2((CPM_a + pc) / (CPM_b + pc))` with
  `COMPARE_PSEUDOCOUNT`;
* **features** additionally get CPM *within their feature type* (CDS, tRNA, rRNA, …) and the matching
  log2 ratio. sRNA reads (mostly tRNA/rRNA fragments) and metaT reads (mostly mRNA) are distributed very
  differently over the feature classes, so for pairs with metaT or metaG only the within-type ratio is meaningful;
* the summary lists totals, shared entries (≥ min count in both) and Spearman correlations, for features
  also per feature type.

**Bin count bases** (`COMPARE_BIN_BASIS`, all three by default):

| basis | sRNA sources | metaT / metaG |
| --- | --- | --- |
| `contig` | all reads per contig, summed per bin | IMP `contig_read_count` (all reads) |
| `cds` | as `contig` | CDS feature counts only — mRNA (metaT) / gene copies (metaG), no rRNA/tRNA reads |
| `no_rrna` | contigs with an rRNA feature left out | the same |

`cds` is skipped for sRNA-only pairs (identical to `contig`). Comparing the bases shows whether a bin-level
result is driven by residual rRNA in metaT or by rRNA-carrying contigs.

`<sample>.all_sources.*.tsv` puts the counts and CPM of all sources side by side as an overview. Feature
types come from the annotation (`Analysis/annotation/<sample>.bed`); metaT/metaG feature IDs must be the GFF `ID`
(`featureCounts -g ID`).

**metaT strand of antisense sRNA loci** (`COMPARE_MT_STRAND`, default `auto`; `scripts/srna_mt_strand.py`). The
IMP metaT feature tables count only the gene strand, so an antisense small RNA on a CDS without metaT reads may
still sit on a transcribed locus — on the other strand. When the metaT BAM is available (`COMPARE_MT_BAM`, else
`CHIMERA_MT_BAM`, else `<IMP dir of metaT_features>/Assembly/mt.reads.sorted.bam`), the alignments over the features
with antisense sRNA reads and over 2,000 random CDS are fetched with their mates from the indexed BAM
(`samtools view -M -P -L`; without a `.bai`/`.csi` index the whole BAM is read, which takes much longer) and
featureCounts counts them twice, `-s 1` and `-s 2` (paired and unpaired reads, overlapping and multi-mapping reads
as fractions). The gene strand is the one that holds most reads of the random CDS (median share per CDS with
≥ `COMPARE_MT_MIN_READS` reads; `reverse` for dUTP / TruSeq Stranded; set `reverse` or `forward` to fix it); with a
median gene-strand share below 0.75 the library is reported as unstranded and no classes are given. Features with ≥ `COMPARE_MT_MIN_ANTISENSE` antisense sRNA reads are classed with
≥ `COMPARE_MT_MIN_READS` metaT reads per strand:

| class | metaT reads on | reading |
| --- | --- | --- |
| `sRNA strand only` | the strand of the antisense sRNA | the locus is transcribed in the direction of the sRNA, not of the gene; often a short "hypothetical protein" ORF predicted over an unannotated transcript |
| `both strands` | both | antisense to an expressed gene (sense/antisense pair) |
| `gene strand only` | the gene strand | metaT sees only the mRNA |
| `low metaT` | fewer than the minimum on both | — |

Outputs in `Analysis/comparison/metaT_strand/` (see outputs); the summary gives the share of antisense reads
whose strand metaT supports (`sRNA strand only` + `both strands`). Needs `featureCounts` (subread) in
`ENV_COMPARE`; samples without a metaT BAM are skipped silently.
