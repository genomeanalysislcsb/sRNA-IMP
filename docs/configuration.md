# Configuration parameters

All parameters are defined in `srna_pipeline.config.sh`, which is sourced by the pipeline. Variables written as `${VAR:-default}` can also be overridden from the environment.

### Setting parameters for a single run

Instead of editing the config, put one or more `NAME=value` pairs **in front of the command, separated by
spaces** (no semicolons). They apply to this run only:

```bash
ASSEMBLY_RECOUNT_ONLY=1 RRNA_EXCLUDE_RFAM=1 ./srna_pipeline.sh -s samples.tsv -o out -S BXXX1 -m assembly,novel -f
```

- `A=1; B=2; ./srna_pipeline.sh …` does **not** work: with semicolons the values are plain shell variables
  that the pipeline does not see.
- `export A=1 B=2` on a separate line works too, but the values stay set for every later run in that shell
  (`unset A B` afterwards).
- For SLURM, the variables are passed on to the jobs when set in front of `submit_srna_pipeline.sh` or
  exported before it (`sbatch` exports the environment by default).
- This works for all variables written as `${VAR-default}` / `${VAR:-default}` in the config; a value set
  without a default (`VAR=value`) in the config always wins.

## General

| parameter | default | meaning |
| --- | --- | --- |
| `SCRIPTS_DIR` | `/scratch/users/pmay/sRNAs/scripts` | Python helper scripts |
| `TMP_ROOT` | `$SLURM_TMPDIR` / `$TMPDIR` / `/tmp` | temporary files |
| `STAGE_MODE` | `copy` | `copy` or `symlink` raw reads |
| `SAMPLE_TYPE` | `stool` | sample material named in the report explanations and the automated Methods |
| `ASSEMBLY_SOURCE` | `same_sample` | where the contigs come from: `same_sample` = an assembly of the sample's own metagenome and/or metatranscriptome; `reference` = annotated reference genomes ([Inputs](inputs.md#reference-genomes-instead-of-an-assembly)). Changes only the wording of reports and Methods |
| `MINLEN` | 18 | minimum read length after trimming |
| `MIN_LIBRARY_READS` | 10000 | libraries with fewer trimmed reads (failed libraries) are not analysed beyond `split`: later modules are skipped and marked done; the QC rules mark them FAIL |
| `MAXLEN` | 50 | maximum read length after trimming (use the read length, e.g. 100) |
| `ASSEMBLY_SUBDIR` | `assembly` | sub-folder of the assembly results (`""` = `Analysis/<type>/`) |
| `KEEP_INTERMEDIATE` | 0 | 1 = keep SAMs, hit tables etc. |

## Environments

| parameter | default |
| --- | --- |
| `ENV_DEFAULT` | `…/envs/gut_srna_pipeline` |
| `ENV_QC`, `ENV_CONTAM`, `ENV_PREP`, `ENV_SPLIT`, `ENV_HUMAN`, `ENV_NONHUMAN`, `ENV_ASSEMBLY`, `ENV_COMPARE`, `ENV_REPORT` | `ENV_DEFAULT` |
| `ENV_NOVEL`, `ENV_FRAGMENTS`, `ENV_BINS` | `…/envs/ncrna_discovery` |
| `RIBO_DETECTOR_CPU` | full path of `ribodetector_cpu` (own env, `envs/ribodetector.yml`) |
| `ENV_MODULES`, `MAMBA_BIN`, `CONDA_SH` | empty — how to find micromamba/conda |

## qc

| parameter | default | meaning |
| --- | --- | --- |
| `ADAPTER_3P` | `AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC` | 3′ adapter (Illumina TruSeq/NEBNext read 1) |
| `ADAPTER_3P_TRUNC` | 10 | also trim adapter copies missing up to N leading nt (`-a ${ADAPTER_3P:N}`); catches adapter/index-primer dimers that start inside the adapter. 0 = off |
| `TRIM_QUALITY` | 15 | cutadapt `-q` |
| `CUTADAPT_EXTRA` | `""` | extra options, e.g. `--poly-a --trim-n` |

## split (human vs non-human)

| parameter | default | meaning |
| --- | --- | --- |
| `HOST_GENOME_FA` | T2T-CHM13v2 genome | human genome |
| `HOST_TX_FA` | T2T-CHM13v2.0 transcripts | human transcriptome (`''` = skip) |
| `HOST_GENOME_IDX`, `HOST_TX_IDX` | `""` | existing bowtie index prefixes |
| `HOST_INDEX_TMPDIR` | `<outdir>/tmp/host_index` | where indices are built if the FASTA directory is read-only |
| `HOST_MIN_LEN` | 20 | shorter reads are not tested against human (clearly human miRNAs among them are recovered by `mirna_origin`) |
| `HOST_SHORT_LEN` | 22 | reads shorter must match … |
| `HOST_SHORT_MISMATCHES` | 0 | … with this many mismatches |
| `HOST_MISMATCHES` | 0 | mismatches for reads ≥ `HOST_SHORT_LEN` (1 = more tolerant, more chance hits) |
| `HOST_ASSEMBLY_RESCUE` | 1 | human hits matching the contigs as well → non-human |
| `HOST_MIRNA`, `HOST_MIRNA_MINLEN`, `HOST_MIRNA_TAIL` | 1, 17, 2 | reads still non-host of ≤ 30 nt that are a mature host miRNA (exact, after trimming 0–2 3′ nt, match ≥ 17 nt; with `MINLEN` 18 a 17-nt match is an 18–19 nt read with a 3′ addition) go to the host: short mature miRNAs and 3′ isomiRs with non-templated additions; the contig rescue still applies |
| `HOST_TRNA_CCA` | 1 | also map to mature host tRNAs with the 3′ CCA (from `IDX_HSA_TRNA`, built once in `HOST_INDEX_TMPDIR`), so that 3′ tRNA fragments and halves are recognised as host |
| `HOST_NAME` | `human` | host word used in reports and the automated Methods |
| `HOST_MIRNA_PREFIX` | `hsa` | miRBase species prefix of the host miRNAs (`mmu` for mouse) |

### Other hosts and sample types

The pipeline is developed and validated on human stool. For another host (e.g. mouse), point `HOST_GENOME_FA`,
`HOST_TX_FA` and the `IDX_HSA_*` indices (next section) at that species' genome, transcripts, mature miRNAs, tRNAs,
rRNAs and other ncRNAs, and set `HOST_NAME=mouse` and `HOST_MIRNA_PREFIX=mmu`. Reports and Methods then name the
host instead of "human" (module and metric names stay `human`). The miRNA origin markers
(`scripts/mirna_origin_markers.tsv`) are human sets and are switched off for a non-human host unless
`REPORT_MIRNA_MARKERS` names a marker file for that species. Update the host entries of
`scripts/methods_resources.tsv` so that the Methods cite the right references.

Other body sites (oral, nasal, skin) can in principle be run the same way with `SAMPLE_TYPE` set accordingly, but
they are not validated: host fractions are much higher, biomass is low, kit contaminants weigh more, and the
assembly-based modules depend on a usable metagenome assembly. Check the QC rules for such data.

## human

| parameter | meaning |
| --- | --- |
| `IDX_HSA_MIRNA`, `IDX_HSA_TRNA`, `IDX_HSA_RRNA`, `IDX_HSA_NCRNA_OTHER` | bowtie indices of the human classes |
| `HUMAN_MIRNA_STRATA` (1) | miRNAs: only the best bowtie stratum, so an exact hit is not shared with 1-mismatch family members |
| `HUMAN_MIRNA_TAIL` (2) | 3′ isomiRs: reads left after the miRNA step are trimmed by 1…N 3′ nt and aligned exactly to the mature miRNAs; 0 = off |

## nonhuman

| parameter | default | meaning |
| --- | --- | --- |
| `RIBO_DETECTOR_CPU`, `RIBO_CHUNK_SIZE` | path, 256 | RiboDetector |
| `IDX_TRNA_ALL`, `IDX_MIRNA_EUK`, `IDX_RFAM_CLASSES`, `RFAMSEQ_TXT` | | class references (DNA alphabet: indexes without T are reported by the check) |
| `RFAM_FAMILY_TXT` | `…/rfam/family.txt.gz` | Rfam `family.txt` of the same release; adds `rfam_type.counts.tsv` (rRNA, sRNA, snoRNA, riboswitch, …) and rfam_id/description/type to the family table; `""` = off |
| `NONHUMAN_TIES` | fractional | tRNA, miRNA-like and Rfam screens: `fractional` = all equally good hits of a read share it (1/n), reproducible; `first` = one hit per read (bowtie `-k 1`), arbitrary among identical references, so species and family counts can differ between runs |
| `TRNA_MEMBERS`, `RFAM_MEMBERS` | "" (built once on first use) | members tables of collapsed tRNA / Rfam references (`scripts/srna_collapse_refs.py`, see [Installation](installation.md#collapsed-trna-and-rfam-references)); `IDX_TRNA_ALL` / `IDX_RFAM_CLASSES` then point to the collapsed indexes. Same counts as the full references, but each distinct sequence is reported once instead of once per genome |
| `MIRNA_LIKE_MINLEN`, `MIRNA_LIKE_MAXLEN` | 18, 26 | length window of the miRNA-like search |
| `MIRNA_ORIGIN_MISMATCHES` | 0 | module mirna_origin: mismatches for the human genome / contig matching of the miRNA-like sequences |
| `MIRNA_HUMAN_RESCUE` | 1 | module mirna_origin: clearly human miRNA-like reads count as human in report, QC and cohort (0 = tables not written) |
| `KRAKEN_DB`, `BRACKEN_DB` | GTDB genome reps 2025-06-09 | rRNA taxonomy |
| `KRAKEN_CONF` | 0.5 | `--confidence` |
| `KRAKEN_MINHITGROUPS` | 3 | `--minimum-hit-groups` |
| `KRAKEN_MINIMIZER_DATA`, `KRAKEN_MEMORY_MAPPING` | 1, 1 | report minimizer columns; memory-map the DB |
| `KRAKEN_REPORT_MINREADS` | 10 | report lines with fewer clade reads are dropped before Bracken |
| `KRAKEN_MIN_DISTINCT_MINIMIZERS` | 30 | species with fewer distinct minimizers are dropped too (needs `KRAKEN_MINIMIZER_DATA=1`); removes hits that rest on one short conserved stretch; 0 = off |
| `KRAKEN_SOFT_FAIL` | 0 | 0 = a failed kraken2 run (e.g. out of memory) fails the nonhuman module, which is then not marked done; 1 = warn and continue without rRNA taxonomy |
| `BRACKEN_READ_LENGTH` | 50 | Bracken `-r` (needs `database50mers.kmer_distrib`) |
| `BRACKEN_LEVELS` | `D P C O F G S` | ranks (D = domain; `K` is mapped to `D`, Kraken2 has no kingdom rank for prokaryotes) |
| `BRACKEN_MIN_READS` | 10 | Bracken `-t` |

## assembly

| parameter | default | meaning |
| --- | --- | --- |
| `ASSEMBLY_MISMATCHES` | 1 | bowtie `-v` for the mapping on the contigs |
| `ASSEMBLY_MAX_HITS` | 50 | at most N equally good hits per read (`-k N --best --strata`); 0 = all hits (`-a`) |
| `ASSEMBLY_RECOUNT_ONLY` | 0 | 1 = keep the existing BAM (and `bowtie.log`) and only recount, e.g. after a counting update: `ASSEMBLY_RECOUNT_ONLY=1 … -m assembly,novel -f` |
| `RRNA_EXCLUDE_RFAM` | 1 | leave reads with an Rfam rRNA hit (by sequence, `rfam/<s>.rfam_rRNA.seqs.gz`) out of the `*_non_rRNA` counts and the novel loci, in addition to the RiboDetector rRNA reads |
| `DB_NORC` | 1 | stranded reads: match only the forward strand of the RNA databases (`bowtie --norc`; human miRNA/tRNA/rRNA/other, microbial tRNA, miRNA, Rfam); `""` = both strands |

## novel

| parameter | default | meaning |
| --- | --- | --- |
| `NOVEL_EXCLUDE_RRNA` | 1 | leave rRNA reads (RiboDetector, and Rfam rRNA hits if `RRNA_EXCLUDE_RFAM=1`) out of the clustering |
| `RRNA_RESCUE` | 1 | cmscan with the Rfam rRNA models on contigs whose CDS have only antisense reads; hits become rRNA genes (`assembly/<s>.rRNA_rescue.bed`) and the assembly counts are redone |
| `RRNA_RESCUE_MIN_ANTISENSE`, `RRNA_RESCUE_MAX_SENSE_RATIO` | 20, 0.1 | which CDS are suspicious |
| `RRNA_RESCUE_CM` | `""` | rRNA subset of `RFAM_CM`, built once; `""` = `<outdir>/.shared/Rfam.rRNA.cm` |
| `NOVEL_MERGEDIST` | 10 | max. gap within a cluster |
| `NOVEL_MINLEN`, `NOVEL_MAXLEN` | 18, 250 | cluster length window |
| `NOVEL_MINREADS` | 10 | min. supporting reads (multi-mappers weighted 1/hits) |
| `NOVEL_LOCUS_FEATURES` | 1 | locus features (`<s>.loci.tsv`, `<s>.bin_chaperones.tsv`): context, terminator, chaperones of the bin ([Regulatory sRNA features](regulatory.md)) |
| `NOVEL_UTR3`, `NOVEL_UTR5` | 150, 150 | distance (nt) to the end / start of a gene of the own strand for `utr3` / `utr5` |
| `NOVEL_TERM_MAX_DG` | −8 | stem-loop energy (kcal/mol) before a U-tract that counts as terminator |
| `NOVEL_EXCLUDE_ANNOTATED_TYPES` | `tRNA,rRNA,tmRNA` | GFF feature types used by `NOVEL_EXCLUDE_ANNOTATED_MULTI`; adding `ncRNA` removes more spurious loci but also hidden ncRNAs with annotated paralogs |
| `NOVEL_EXCLUDE_ANNOTATED_MULTI` | 1 | 1 = reads with any alignment on an annotated tRNA / rRNA / tmRNA / ncRNA (same strand) do not support novel loci, so that their multi-mapping alignments on unannotated or partial copies of the same RNA do not become candidates |
| `CMSCAN_OPTS` | `--rfam --cut_ga` | cmscan options for the candidates |
| `RUN_ARAGORN`, `RUN_TRNASCAN`, `RUN_CMSCAN`, `RUN_RNAFOLD` | 1, 0, 1, 1 | optional tools |
| `RFAM_CM` | `Rfam.cm` | Rfam covariance models |

## contam, fragments, bins, compare

| parameter | default | meaning |
| --- | --- | --- |
| `CONTAM_FA` | empty | contaminant FASTAs (space-separated) |
| `CONTAM_MISMATCHES` | 1 | bowtie `-v` |
| `QC_TOP_SEQS`, `QC_SORT_MEM` | 50, 2G | overrepresented sequences; sort buffer |
| `FRAG_TYPES` | `tRNA,rRNA,tmRNA` | analysed feature types |
| `FRAG_TOL` | 3 | nt tolerance at the ends |
| `FRAG_AC_FROM`, `FRAG_AC_TO` | 0.40, 0.55 | anticodon region (fraction of tRNA length) |
| `FRAG_MIN_OVERLAP` | 0.9 | fraction of the read inside the feature |
| `FRAG_MIN_READS` | 10 | features with per-position profiles |
| `BINS_MIN_OVERLAP` | 0.5 | fraction of the read overlapping a feature |
| `COMPARE_PSEUDOCOUNT` | 1 | added to CPM before log2 ratios |
| `COMPARE_MIN_COUNT` | 5 | min. raw count in at least one of the two sources of a pair |
| `COMPARE_MT_STRAND` | `auto` | metaT reads per feature on the gene and the opposite strand for the features with antisense sRNA reads (`featureCounts -s 1 / -s 2` on the metaT BAM; `auto` takes the gene strand from the CDS reads); `reverse` (dUTP / TruSeq Stranded), `forward`, `off`. Unstranded metaT is detected and reported |
| `COMPARE_MT_BAM` | `""` | metaT BAM (`<ID>`/`<id>` placeholders; quote the value, e.g. `COMPARE_MT_BAM='/imp/<id>/Assembly/mt.reads.sorted.bam'`, or bash reads `<id>` as a redirection); `""` = `CHIMERA_MT_BAM`, else `<IMP dir>/Assembly/mt.reads.sorted.bam` |
| `COMPARE_MT_MIN_ANTISENSE`, `COMPARE_MT_MIN_READS` | 10, 10 | antisense sRNA reads per feature to classify it; metaT reads to call a strand transcribed |
| `FEATURECOUNTS` | `featureCounts` | subread featureCounts (in `ENV_COMPARE`) |
| `REPORT_HTML` | 1 | `--report` also writes `<sample>.report.html`; `""` = PDF only |
| `METHODS_STYLE` | `nature,star` | automated Methods written by `--report` and `--cohort`: `nature`, `star` (STAR Protocols) or both; `none` = off |
| `METHODS_REPORT_STYLE` | `star` | Methods added as the last pages of the sample and cohort reports (PDF; real text in the HTML): `star`, `nature` or `none` |
| `METHODS_RESOURCES` | `""` | databases and upstream tools (name, version, identifier, references) for the Methods; `""` = `scripts/methods_resources.tsv` |
| `METHODS_DOCX` | `""` | `1` = also `.docx` (needs pandoc) |
| `REPORT_MIRNA_MARKERS` | `""` | TSV of human miRNA origin marker sets with references; `""` = `scripts/mirna_origin_markers.tsv` |
| `RNA_QC` | `""` | wet-lab RNA QC table (columns `sample`, `sample_id`, `type` = sRNA-Int / sRNA-Ext, then any QC columns such as `lRNA_RIN`, DV200, Qubit, A260/280); shown on the RNA integrity page and in the MultiQC tables |
| `QC_RULES` | `""` | QC rules TSV (PASS / WARN / FAIL per library); `""` = `scripts/qc_rules.tsv` |
| `QC_EXCLUDE` | `""` | manual QC decisions (sample, type or `*`, level, reason) |
| `COHORT_BLOCK` / `COHORT_REFERENCE` | `""` | block column: `site` (nested, Expobiome) or `family` (crossed, T1D) — pooled + within-block comparisons, poolability check, block-aware models (old name `COHORT_MATCH_COL`); reference group |
| `COHORT_OUTLIER_Z` | `4` | outlier flag (WARN) for libraries with \|robust z\| above this in key metrics; `0` = off |
| `COHORT_QC_DROP` | `FAIL` | libraries left out of the cohort statistics: `FAIL`, `WARN` (WARN + FAIL) or `none` |
| `MULTIQC` | `multiqc` | MultiQC command run by `--cohort`; `""` = skip |
| `COHORT_METADATA` | `""` | metadata table for `--cohort` (TSV/CSV/XLSX, one row per sample) |
| `COHORT_ID_COL` / `COHORT_GROUP_COL` | `""` / `group` | ID column (default first) and group column |
| `COHORT_GROUP_ORDER` | `""` | group order, e.g. `HC,PD,RA` or `HC,T1D` |
| `COHORT_COVARIATES` | `""` | covariate columns (default: all other columns) |
| `COHORT_PERMUTATIONS` | `999` | PERMANOVA permutations |
| `COMPARE_BIN_BASIS` | `contig,cds,no_rrna` | how reads are summed per bin; the first is the main bin level (`bins.tsv`), the others add `bins_<basis>.tsv` and summary rows `bin_<basis>` (see workflow §11) |

## chimera (optional, experimental module, `-m chimera`)

| variable | default | meaning |
|---|---|---|
| `CHIMERA_MIN_ARM` | 18 | minimum arm = exact seed length; reads ≥ 2 × this are tested |
| `CHIMERA_MAX_HITS` | 5 | seeds with more exact hits on the assembly are not used |
| `CHIMERA_ARM_MISMATCHES` | 1 | mismatches allowed while extending an arm |
| `CHIMERA_MAX_GAP` | 2 | read nt covered by neither arm |
| `CHIMERA_COLINEAR_MAX` | 1000 | same contig and strand, 3′ arm ≤ N nt downstream → colinear (not an interaction) |
| `CHIMERA_UTR5` / `CHIMERA_UTR3` | 150 / 100 | UTR windows around CDS |
| `CHIMERA_FLANK` | 20 | contig nt added on both sides of an arm for the duplex energy |
| `CHIMERA_NULL` | 20 | random re-pairings per pair |
| `CHIMERA_MAX_PAIRS` | 5000 | feature pairs tested for complementarity |
| `RNADUPLEX` | – | RNAduplex executable; default: PATH, then `$ENV_NOVEL/bin/RNAduplex` |
| `CHIMERA_MT` | 1 | also analyse the IMP3 metaT BAM (once per sample, `Analysis/metaT/chimera/`) |
| `CHIMERA_MT_BAM` | – | metaT BAM (`<ID>`/`<id>` placeholders); default from the `metaT_features` IMP directory |
| `CHIMERA_MT_STRAND` | auto | `R1-sense`, `R1-antisense` (dUTP), `unstranded` |
| `CHIMERA_MT_MIN_ARM` / `_MIN_MAPQ` / `_EDGE` | 25 / 20 / 500 | split-read part length, MAPQ, contig-end distance of discordant mates |
| `ENV_CHIMERA` | `ENV_DEFAULT` | environment (bowtie, samtools) |

Run after `assembly` (and `novel`, for novel sRNA loci): `./srna_pipeline.sh -s samples.tsv -o out -S BXXX1 -m chimera`.

