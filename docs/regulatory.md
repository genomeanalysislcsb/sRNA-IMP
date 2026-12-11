# Regulatory sRNA features

Most bacterial regulatory sRNAs are 40–300 nt, act together with an RNA chaperone (Hfq, ProQ or CsrA) and come from
characteristic places in the genome: their own promoter in an intergenic region, or the 5′ or 3′ UTR of an mRNA, often
cut off by RNase E; their 3′ end is usually an intrinsic terminator with a poly(U) tail (review: Papenfort 2027 [^1];
chaperones: Holmqvist & Vogel 2018 [^2]). sRNA-IMP adds these features to the novel loci and summarises the known regulatory RNA
families of each cohort, so that likely regulators can be told from fragments of longer RNAs.

Small RNA-seq libraries (reads of 18–100 nt here) mostly capture **fragments** of such RNAs: a locus is a cluster of
reads, not a full transcript. The features below are evidence, not proof, and they apply to the fragment's position.

## Locus features (module novel)

`scripts/srna_loci.py`, last step of module novel (`NOVEL_LOCUS_FEATURES=1`), writes `novel/<s>.loci.tsv`, one row per
candidate locus, and `novel/<s>.bin_chaperones.tsv`, one row per bin.

| column | meaning |
|---|---|
| `context` | position relative to the genes of the locus' own strand, in transcript direction: `utr3` (starts within `NOVEL_UTR3` = 150 nt after the end of a gene: 3′ UTR-derived), `utr5` (ends within `NOVEL_UTR5` = 150 nt before a gene start: leaders, riboswitches, 5′ UTR-derived), `between` (both: the gap between two genes, e.g. in an operon), `standalone` (no gene of its strand nearby); antisense loci: `antisense_RBS` (covers the start codon ± 30 nt of the opposite CDS, where most cis- and trans-acting sRNAs act), `antisense_CDS` (elsewhere opposite a CDS) |
| `neighbours`, `distances` | upstream and downstream gene of the own strand and the distances (`upstream|downstream`) |
| `terminator`, `term_dG`, `term_stem`, `term_loop`, `term_offset`, `hairpin` | intrinsic terminator: a stem-loop ending 0–3 nt before a U-tract (≥ 4 U in its first 8 nt) that starts within 30 nt of the locus' 3′ end; the site with the lowest stem energy minus 1 kcal/mol per U (stem and tail weighed together, as in TransTermHP) is reported, and it is a terminator at ≤ `NOVEL_TERM_MAX_DG` (−8 kcal/mol) [^4] |
| `term_mfe_rnafold` | RNAfold's MFE of the same 40 nt (only reported, see the validation) |
| `u_run`, `u8`, `tail_class` | consecutive U after the stem, U in the first 8 nt; `long` (≥ 6 U: the poly(U) tails Hfq prefers), `short` (3–5 U: enough for ProQ), `none` |
| `bin`, `bin_hfq`, `bin_proq`, `bin_csra` | the locus' bin and whether the bin encodes Hfq (Pfam PF17209, gene *hfq*, product), ProQ/FinO (PF04352, *proQ*, product), CsrA (PF02599, *csrA*, product "carbon storage regulator") |
| `rfam` | best Rfam hit of the locus (module novel's cmscan) |

**Stem-loop energy.** Perfect stems of 4–15 pairs (G-U allowed) with a hairpin loop of 3–12 nt, scored with the
Turner 2004 stacking energies [^3], hairpin-loop initiation and terminal AU / GU penalties; stems that contain a run of
≥ 4 U are skipped (they pair the U-tract itself). The *E. coli* trp terminator scores −9.7 kcal/mol (RNAfold about −11),
random sequence about 0. The scan needs no external tool, so the calls are the same with or without RNAfold.

**Chaperones.** The gene name *rsmA* is **not** used for CsrA: in Bakta / RefSeq annotations it is the universal 16S
rRNA methyltransferase (KsgA), present in every bacterium. CsrA homologues called RsmA / RsmE (Pseudomonas) are found by
their Pfam domain or product name.

## Validation on BHC01 (sRNA-Int)

2,033 candidate loci of BHC01 (IMP3 3.0.2 co-assembly), against the same loci shifted by 300 nt along their contig as a
background (shifted windows also land on real gene terminators, so the background is conservative). Run time ~12 s.

**Context.** Real loci sit at gene ends far more often than chance:

| context | loci | shifted loci |
|---|---|---|
| standalone | 1,293 | 1,758 |
| utr5 | 337 | 68 |
| utr3 | 215 | 88 |
| between | 88 | 19 |
| antisense_CDS | 82 | 90 |
| antisense_RBS | 18 | 10 |

**Terminators.** Share of loci with a terminator at each energy cut-off (loci with a U-tract candidate):

| cut-off (kcal/mol) | scan: loci | scan: shifted | RNAfold: loci | RNAfold: shifted |
|---|---|---|---|---|
| ≤ −6 | 14.5 % | 4.5 % | 56 % | 49 % |
| ≤ −8 | 12.4 % | 3.0 % | 42 % | 32 % |
| ≤ −10 | 10.9 % | 2.3 % | 31 % | 21 % |
| ≤ −12 | 8.9 % | 1.8 % | 21 % | 13 % |

The stem-loop scan separates real from shifted loci 4–5-fold from −8 kcal/mol on (about three quarters of its calls
beyond background); RNAfold's MFE of the whole window hardly does (almost any 40 nt fold), so the default is the scan at
−8 and RNAfold is only reported.

By context (scan, −8): `between` 27 %, `utr3` 18 %, `antisense_RBS` 17 %, `utr5` 14 %, `standalone` and `antisense_CDS`
6 % — loci tied to gene ends carry the terminator signature; many standalone loci are fragments of longer RNAs. Short
U-tails (3–5 U) are 2–3 times more frequent than long ones in every class; Rfam hits 14 % of standalone and utr5 loci,
0–5 % of the others. A `utr3` locus with a terminator can be a 3′ UTR-derived sRNA or the 3′ end of the mRNA itself;
metaT coverage across the gap tells them apart (planned with the IMP3 metaT non-coding module).

**Chaperones** (bins of BHC01, share of bins with the gene):

| phylum | bins | Hfq | ProQ |
|---|---|---|---|
| Bacillota_A | 72 | 25 % | 0 % |
| Bacteroidota | 14 | 0 % | 0 % |
| Actinomycetota | 6 | 0 % | 0 % |
| Bacillota_I | 5 | 20 % | 0 % |
| Pseudomonadota | 4 | 100 % | 0 % |

As expected, Bacteroidota and Actinomycetota have no Hfq: Hfq-dependent trans-acting sRNAs are not expected there. (CsrA
first appeared in all Bacteroidota bins through the gene name *rsmA*; fixed, see above.)

## Known regulatory RNA families (cohort)

`scripts/srna_regulators.py`, run after the cohort summary, groups the Rfam families of the reads by function with the
panel `scripts/regulatory_srna_families.tsv`: iron (RyhB, PrrF, NrrF, …), envelope stress (MicA, RybB, MicL, …), carbon
(Spot 42, SgrS, GlmY / GlmZ, CrcZ, …), CsrA sponges (CsrB / CsrC, RsmX / Y / Z), 6S RNA, stress (OxyS, GcvB, ArcZ,
DsrA, RprA), quorum sensing & virulence (Qrr, VqmR, RNAIII, …), toxin–antitoxin, housekeeping (tmRNA, RNase P, SRP)
and CRISPR. Outputs `Cohort/tables/cohort.sRNA.regulators.{families,categories}.tsv`. With `RFAM_FAMILY_TXT` the panel
names are checked against the Rfam release.

Tarallo et al. 2019 (69 libraries): 86 panel families with reads. 6S RNA is in every library (median ~3,900 reads),
CsrB / CsrC in nearly all; enterobacterial regulators (RyhB, Spot 42, SgrS, the σE sRNAs) in about a third to two
thirds, as expected from the abundance of Enterobacteriaceae.

**Caveats.** Rfam is biased to Enterobacteria, Firmicutes and model organisms; sRNAs of gut Bacteroidota are mostly
missing (exceptions: 6S-Flavo, Bacteroidales SRP). Hits of families from clades unlikely in the sample are probably
cross-hits — e.g. the cyanobacterial antisense RNA IsrR in 63 of 69 Tarallo libraries — and should be read with the
taxon of the hit's bin.

## Planned

- Target prediction (IntaRNA) for novel loci against the mRNAs of the same bin, tested by negative sRNA–target
  correlation across samples with the metaT layer.
- 6S RNA product RNAs (14–20 nt reads antisense to 6S RNA genes) as a growth-state signal.
- Contig origin of each locus (chromosome / plasmid / virus) and a protospacer search for the crRNAs, from IMP3's
  geNomad output (planned in IMP3).
- Flags for cross-clade Rfam hits; gut-commensal sRNA sets (*B. thetaiotaomicron* atlas [^5]; *Segatella copri*
  [^6]).

## References

[^1]: Papenfort, K. Bacterial small regulatory RNAs. *Nat. Rev. Microbiol.* **25**, 24–37 (2027).
    [doi:10.1038/s41579-026-01353-4](https://doi.org/10.1038/s41579-026-01353-4)
[^2]: Holmqvist, E. & Vogel, J. RNA-binding proteins in bacteria. *Nat. Rev. Microbiol.* **16**, 601–615 (2018).
[^3]: Mathews, D. H. et al. Incorporating chemical modification constraints into a dynamic programming algorithm for
    prediction of RNA secondary structure. *Proc. Natl Acad. Sci. USA* **101**, 7287–7292 (2004).
[^4]: Kingsford, C. L., Ayanbule, K. & Salzberg, S. L. Rapid, accurate, computational discovery of Rho-independent
    transcription terminators illuminates their relationship to DNA uptake. *Genome Biol.* **8**, R22 (2007).
[^5]: Ryan, D. et al. An expanded transcriptome atlas for *Bacteroides thetaiotaomicron* reveals a small RNA that
    modulates tetracycline sensitivity. *Nat. Microbiol.* **9**, 1130–1144 (2024).
[^6]: El Mouali, Y. et al. The RNA landscape of the human commensal *Segatella copri* reveals a small RNA essential for
    gut colonization. *Cell Host Microbe* **32**, 1910–1926.e6 (2024).
