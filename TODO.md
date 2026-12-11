# sRNA-IMP: to do

Open points that are known but not scheduled. Remove an item when it is done (the commit says so).

## Configuration

- **Config designer for IMP3, imp-explorer and sRNA-IMP.** A small tool (command-line questions or a web form) that
  writes the configuration files of a study for all three, with two kinds of settings kept apart:
  - method parameters (what is computed: filter method, thresholds, assembler, Kraken2 database name, binners,
    sRNA module settings, cohort groups / blocks / models): per study, versioned and stored with the results, defaults
    visible, the same on every site;
  - inputs, outputs and site settings (where: sample sheet and read paths, output and temporary folders, database and
    environment paths, Slurm / container settings): per project and site, from one site profile that all three tools
    read (e.g. ULHPC: /work/projects/imp/db, /work/projects/imp/envs, scratch).
  It checks the values (IMP3 schemas, sRNA-IMP --check, imp-explorer cohort settings), shows which ones differ from
  the defaults, and both parts go into the provenance of a run. Today both kinds are mixed in one file (IMP3 config
  template, sRNA-IMP srna_pipeline.config.sh, which needed a site override file for Expobiome; imp-explorer
  cohort --config).

## Regulatory sRNAs (branch regulatory-srna; Papenfort, Nat Rev Microbiol 25:24-37, 2027, doi:10.1038/s41579-026-01353-4)

Done on the branch: locus context, terminator / U-tail, chaperones per bin (srna_loci.py), regulator panel
(srna_regulators.py). Open:

- **Target prediction**: IntaRNA for novel loci against the mRNAs of the same bin (start codon -150..+100 and CDS);
  test predicted pairs for negative sRNA-target correlation across samples with the metaT layer.
- **6S RNA product RNAs** (pRNAs, 14-20 nt, transcribed on 6S RNA when cells leave stationary phase): reads antisense
  to 6S RNA genes as a growth-state signal; needs a 14-16 nt minimum length for that step (6S is the most abundant
  panel family in Tarallo: all 69 samples, median ~3,900 reads).
- **Protospacer search**: spacers of the crispr module against the sample's virus and plasmid contigs (geNomad, once
  IMP3 runs it) and its own chromosome (self-targeting = endogenous regulation).
- **Contig origin** of each locus (chromosome / plasmid / virus) from IMP3's geNomad output (phage-encoded sRNAs).
- **sRNA sponges**: fragments (tRNA 3' ETS, mRNA pieces) complementary to novel sRNAs (IntaRNA sRNA-sRNA). Low priority.
- Panel caveats: Rfam is biased to Enterobacteria / Firmicutes; cross-clade hits (e.g. the cyanobacterial IsrR in
  63 of 69 Tarallo samples) should be flagged by the taxon of the hit's bin; add gut-commensal sRNA sets (B.
  thetaiotaomicron atlas, Ryan et al. 2024; Segatella copri sRNA, El Mouali et al. 2024).
- Report and cohort: show loci.tsv (context x terminator x chaperone) and the regulator categories.

## smORFs

- Overlap classes of novel sRNAs with the smORFs of IMP3 (imp3 smorf): sRNA, possible_smorf, small_protein_mRNA / possible
  dual-function, antisense_to_smorf (decided 27 Nov 2026), from the smORF table without rerunning the mapping.
