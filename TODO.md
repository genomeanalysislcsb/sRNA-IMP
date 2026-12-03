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

## smORFs

- Overlap classes of novel sRNAs with the smORFs of IMP3 (imp3 smorf): sRNA, possible_smorf, small_protein_mRNA / possible
  dual-function, antisense_to_smorf (decided 27 Nov 2026), from the smORF table without rerunning the mapping.
