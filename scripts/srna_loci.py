#!/usr/bin/env python3
"""
srna_loci.py — features of the novel sRNA loci (module novel, last step)

For every candidate locus (intergenic and antisense-to-CDS BEDs of module novel) it adds what the regulatory-sRNA
literature uses to tell a likely sRNA from a degradation fragment (Papenfort, Bacterial small regulatory RNAs, Nat Rev
Microbiol 25:24-37, 2027, doi:10.1038/s41579-026-01353-4):

  context      where the locus lies relative to the genes on its own strand, in transcript direction:
               utr3        within --utr3 nt downstream of the end of a gene (3' UTR-derived sRNA, often cut off by
                           RNase E), and not close to the start of the next gene
               utr5        within --utr5 nt upstream of the start of a gene (5' UTR / leader: riboswitches,
                           attenuators, 5' UTR-derived sRNAs)
               between     both: the gap between two genes of the same strand (operon intergenic region)
               standalone  no gene of its own strand within these distances (sRNA with its own promoter)
               antisense_RBS       opposite the translation start (start codon -30..+30 nt) of a CDS (cis-antisense
                                   RNA at the ribosome-binding site)
               antisense_CDS       opposite the rest of a CDS
  terminator   intrinsic (Rho-independent) terminator at the 3' end: a stem-loop followed by a U-tract within
               --term-window nt of the locus' 3' end, called from a stem-loop scan of the sequence before the
               tract (perfect stems of 4-15 pairs ending 0-3 nt before it, G-U allowed, loop 3-12; Turner 2004
               stacking, hairpin-loop initiation, terminal AU/GU penalties) at <= --max-dg (-8 kcal/mol).
               Calibrated on BHC01 sRNA-Int (2,033 loci vs the same loci shifted 300 nt): 12.4 % vs 3.0 % at -8
               (4.1x), 10.9 % vs 2.3 % at -10. RNAfold's MFE of the same window (column term_mfe_rnafold, if
               RNAfold is found) separates far less (42 % vs 32 % at -8: any 40 nt fold) and is only reported.
  u_tail       consecutive U after the stem (u_run) and U in the first 8 nt (u8). tail_class: long (>= 6 U: the
               poly(U) tails Hfq prefers), short (3-5 U: enough for ProQ), none
  chaperones   RNA chaperones encoded by the locus' bin (MAG): Hfq (Pfam PF17209, gene hfq or product), ProQ/FinO
               (PF04352, gene proQ or product), CsrA/RsmA (PF02599, gene csrA or product "carbon storage regulator";
               not the gene name rsmA, which is the universal 16S rRNA methyltransferase KsgA). Many gut Bacteroidota have no Hfq: trans-acting
               Hfq-dependent sRNAs are not expected there.
  rfam         best Rfam hit of the locus (module novel's cmscan), if any

Outputs: <prefix>.loci.tsv (one row per locus) and <prefix>.bin_chaperones.tsv (one row per bin: genes found).
"""
import argparse
import collections
import gzip
import os
import re
import shutil
import subprocess
import sys
import tempfile

CHAPERONES = {"Hfq": (("PF17209",), ("hfq",)),
              "ProQ": (("PF04352",), ("proq",)),
              "CsrA": (("PF02599",), ("csra",))}
# not the gene name rsmA: in Bakta / RefSeq it is the universal 16S rRNA dimethyltransferase (KsgA), present in every
# bacterium; CsrA homologues named RsmA / RsmE (Pseudomonas) are found by Pfam PF02599 or their product name
PRODUCT = {"Hfq": ("rna chaperone hfq", "rna-binding protein hfq"),
           "ProQ": ("rna chaperone proq", "proq/fino"),
           "CsrA": ("carbon storage regulator", "translational regulator csra")}

# Turner 2004 Watson-Crick stacks, key (pair1, pair2) for 5'-a1 a2-3' / 3'-b1 b2-5' (pair = a + b), kcal/mol at
# 37 C; the reverse stack (b2a2, b1a1) has the same energy. Stacks with a G-U pair are approximated (GU_STACK).
STACK = {("AU", "AU"): -0.93, ("AU", "UA"): -1.10, ("UA", "AU"): -1.33, ("CG", "UA"): -2.08, ("CG", "AU"): -2.11,
         ("GC", "UA"): -2.24, ("GC", "AU"): -2.35, ("CG", "GC"): -2.36, ("GC", "GC"): -3.26, ("GC", "CG"): -3.42}
GU_STACK = -0.9
LOOP_INIT = {3: 5.4, 4: 5.6, 5: 5.7, 6: 5.4, 7: 6.0, 8: 6.1, 9: 6.2, 10: 6.3, 11: 6.4, 12: 6.5}
AU_END = 0.45
PAIRS = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G"), ("G", "U"), ("U", "G")}


def stack(p1, p2):
    """stacking energy of pair p1 followed by pair p2 (each 'ab': a on the 5' strand, b its partner)"""
    return STACK.get((p1, p2), STACK.get((p2[::-1], p1[::-1]), GU_STACK))


def open_in(p):
    """plain or gzip / bgzip text, recognised by content, not by the name"""
    with open(p, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    return gzip.open(p, "rt") if gz else open(p)


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGTUNacgtun", "TGCAANtgcaan"))


def read_bed(path, cls):
    out = []
    if not path or not os.path.exists(path):
        return out
    with open_in(path) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) < 6 or ln.startswith("#"):
                continue
            out.append({"contig": f[0], "start": int(f[1]), "end": int(f[2]), "name": f[3], "strand": f[5],
                        "reads": float(f[6]) if len(f) > 6 and f[6] not in ("", ".") else float("nan"),
                        "class": cls})
    return out


def read_annot(path):
    """6+ column BED (contig, start, end, type, ., strand[, ..., attributes in column 10]) -> per contig and
    strand: sorted features (start, end, type, id)"""
    by = collections.defaultdict(list)
    with open_in(path) as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            ty = f[7] if len(f) > 7 and f[3] not in ("CDS", "tRNA", "rRNA", "tmRNA", "ncRNA") else f[3]
            if ty in ("region", "source", "gene", "exon", "CRISPR", "crispr-repeat", "crispr-spacer",
                      "repeat_region"):
                continue
            fid = f[3] if len(f) > 7 and f[3] not in ("", ".") and f[3] != ty else "%s:%s-%s" % (f[0], f[1], f[2])
            by[(f[0], f[5])].append((int(f[1]), int(f[2]), ty, fid))
    for k in by:
        by[k].sort()
    return by


def context(loc, annot, utr3, utr5):
    """context class and the neighbouring genes of an intergenic locus (own strand) or the CDS of an antisense one"""
    c, s, e, st = loc["contig"], loc["start"], loc["end"], loc["strand"]
    if loc["class"] == "antisense_CDS":
        opp = "-" if st == "+" else "+"
        best = ("antisense_CDS", "", float("nan"))
        for fs, fe, ty, fid in annot.get((c, opp), []):
            if ty != "CDS" or fe <= s or fs >= e:
                continue
            tss = fs if opp == "+" else fe                    # start codon of the CDS
            if s < tss + 30 and e > tss - 30:
                return "antisense_RBS", fid, 0
            best = ("antisense_CDS", fid, 0)
        return best
    feats = annot.get((c, st), [])
    # in transcript direction: upstream gene ends before the locus' 5' end, downstream gene starts after its 3' end
    if st == "+":
        up = [(s - fe, fid, ty) for fs, fe, ty, fid in feats if fe <= s]
        down = [(fs - e, fid, ty) for fs, fe, ty, fid in feats if fs >= e]
    else:
        up = [(fs - e, fid, ty) for fs, fe, ty, fid in feats if fs >= e]
        down = [(s - fe, fid, ty) for fs, fe, ty, fid in feats if fe <= s]
    u = min(up) if up else None
    d = min(down) if down else None
    near3 = u is not None and u[0] <= utr3
    near5 = d is not None and d[0] <= utr5
    ctx = "between" if near3 and near5 else "utr3" if near3 else "utr5" if near5 else "standalone"
    return ctx, "%s|%s" % (u[1] if u else "", d[1] if d else ""), \
        "%s|%s" % (u[0] if u else "", d[0] if d else "")


def stem_loop(seq):
    """best stem-loop ending at the 3' end of seq (RNA, 5'->3'): (dG, stem length, loop length). Perfect stems of
    4-15 pairs (G-U allowed), hairpin loop 3-12 nt; dG = stacking + loop initiation + terminal AU/GU penalty"""
    best = (0.0, 0, 0)
    n = len(seq)
    for trail in range(0, 4):                              # 0-3 nt between the stem and the U-tract
        j0 = n - 1 - trail
        for loop in range(3, 13):
            for k in range(4, 16):
                i0 = j0 - 2 * k - loop + 1
                if i0 < 0:
                    break
                ok, g = True, LOOP_INIT[loop]
                for t in range(k):
                    a, b = seq[i0 + t], seq[j0 - t]
                    if (a, b) not in PAIRS:
                        ok = False
                        break
                    if t:
                        g += stack(seq[i0 + t - 1] + seq[j0 - t + 1], a + b)
                if not ok or "UUUU" in seq[j0 - k + 1:j0 + 1]:
                    continue                               # a stem that swallows a U-tract is no terminator stem
                for a, b in ((seq[i0], seq[j0]), (seq[i0 + k - 1], seq[j0 - k + 1])):
                    if "U" in (a, b):                      # terminal A-U or G-U pair
                        g += AU_END
                if g < best[0]:
                    best = (round(g, 2), k, loop)
    return best


def rnafold_batch(seqs, exe):
    """{id: MFE} with RNAfold --noPS"""
    if not seqs:
        return {}
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as fh:
        for i, s in seqs.items():
            fh.write(">%s\n%s\n" % (i, s))
        fa = fh.name
    try:
        out = subprocess.run([exe, "--noPS", "-i", fa], capture_output=True, text=True, check=True).stdout
    finally:
        os.unlink(fa)
    res, cur = {}, None
    for ln in out.splitlines():
        if ln.startswith(">"):
            cur = ln[1:].split()[0]
        else:
            m = re.search(r"\(\s*(-?\d+(?:\.\d+)?)\)\s*$", ln)
            if m and cur:
                res[cur] = float(m.group(1))
    return res


def u_tract(seq, p):
    run = 0
    while p + run < len(seq) and seq[p + run] == "U":
        run += 1
    return run, seq[p:p + 8].count("U")


def terminator(sense, end_pos, window, hairpin_len, min_u8, max_dg, rnafold_mfe=None, key=None):
    """sense: transcript-sense RNA around the locus, end_pos: index of the locus' 3' end in it. Finds the U-tract
    start p within +-window of the 3' end with the best stem-loop and tail: lowest stem energy minus 1 kcal/mol per
    U in the first 8 nt of the tract -> dict"""
    best = None
    for p in range(max(hairpin_len, end_pos - window), min(len(sense) - 3, end_pos + window) + 1):
        if sense[p] != "U":
            continue
        run, u8 = u_tract(sense, p)
        if u8 < min_u8 or (p > 0 and sense[p - 1] == "U"):
            continue                                       # take the first U of a tract
        g, k, loop = stem_loop(sense[p - hairpin_len:p])
        cand = (g, p, run, u8, k, loop)
        if best is None or g - u8 < best[0] - best[3]:       # stem energy and tail together (TransTermHP-like)
            best = cand
    if best is None:
        return {"terminator": "no", "term_dG": "", "term_stem": "", "term_loop": "", "u_run": 0, "u8": 0,
                "term_offset": "", "hairpin": ""}
    g, p, run, u8, k, loop = best
    hp = sense[p - hairpin_len:p]
    return {"terminator": "yes" if g <= max_dg else "no", "term_dG": g, "term_stem": k, "term_loop": loop,
            "u_run": run, "u8": u8, "term_offset": p - end_pos, "hairpin": hp}


def tail_class(run):
    return "long" if run >= 6 else "short" if run >= 3 else "none"


def load_fasta(path, want):
    seqs, cur, buf = {}, None, []
    with open(path, "rb") as raw:
        head = raw.read(2)
    if head == b"\x1f\x8b":
        with gzip.open(path, "rb") as g:
            head = g.read(1)
    if not head.startswith(b">"):
        sys.exit("srna_loci.py: %s is not a FASTA file (plain or gzip); check --fasta" % path)
    with open_in(path) as fh:
        for ln in fh:
            if ln.startswith(">"):
                if cur in want:
                    seqs[cur] = "".join(buf).upper()
                cur, buf = ln[1:].split()[0], []
            elif cur in want:
                buf.append(ln.strip())
    if cur in want:
        seqs[cur] = "".join(buf).upper()
    return seqs


def read_contig2bin(path):
    m = {}
    if path and os.path.exists(path):
        with open_in(path) as fh:
            for ln in fh:
                f = ln.rstrip("\n").split("\t")
                if len(f) >= 2 and not ln.startswith("#"):
                    m[f[0]] = f[1]
    return m


def chaperones(gbed, c2b):
    """bin -> {chaperone: [gene ids]} from the CDS of the annotation BED (Pfam accessions or gene names)"""
    out = collections.defaultdict(lambda: collections.defaultdict(list))
    with open_in(gbed) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) < 10 or (f[7] if len(f) > 7 else "") != "CDS":
                continue
            attr = f[9]
            low = attr.lower()
            gene = (re.search(r"(?:^|;)gene=([^;]+)", attr) or [None, ""])[1].lower()
            for name, (pfams, genes) in CHAPERONES.items():
                if any(re.search(r"\b%s(\.\d+)?\b" % pf, attr) for pf in pfams) or gene in genes or \
                        any(t in low for t in PRODUCT[name]):
                    out[c2b.get(f[0], "unbinned")][name].append(f[3] if f[3] not in ("", ".") else
                                                                 "%s:%s-%s" % (f[0], f[1], f[2]))
    return out


def best_rfam(tbl):
    """locus name (bedtools getfasta id 'contig:s-e(st)') -> 'family (accession)' of its best hit"""
    best = {}
    if not tbl or not os.path.exists(tbl):
        return {}
    with open_in(tbl) as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip():
                continue
            f = ln.split()
            if len(f) < 15:
                continue
            q, sc = f[2], float(f[14])
            if q not in best or sc > best[q][0]:
                best[q] = (sc, "%s (%s)" % (f[0], f[1]))
    return {k: v[1] for k, v in best.items()}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--intergenic", required=True, help="candidates.intergenic.bed")
    ap.add_argument("--antisense", default="", help="candidates.antisense_to_CDS.bed")
    ap.add_argument("--annot", required=True, help="annotation BED of module novel (incl. ARAGORN, rescued rRNA)")
    ap.add_argument("--gbed", default="", help="annotation BED with GFF attributes (column 10), for the chaperones")
    ap.add_argument("--fasta", default="", help="assembly FASTA (terminators)")
    ap.add_argument("--contig2bin", default="")
    ap.add_argument("--rfam-tbl", default="")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--utr3", type=int, default=150, help="max. distance to the end of the upstream gene  [150]")
    ap.add_argument("--utr5", type=int, default=150, help="max. distance to the start of the downstream gene  [150]")
    ap.add_argument("--term-window", type=int, default=30, help="U-tract start within this distance of the 3' "
                    "end  [30]")
    ap.add_argument("--hairpin-len", type=int, default=40, help="sequence before the U-tract folded  [40]")
    ap.add_argument("--min-u8", type=int, default=4, help="U in the first 8 nt of the tract  [4]")
    ap.add_argument("--max-dg", type=float, default=-8.0, help="stem-loop energy of a terminator (scan), kcal/mol  "
                    "[-8]")
    ap.add_argument("--rnafold", default="RNAfold", help="RNAfold executable for the extra column term_mfe_rnafold; "
                    "'' = none")
    a = ap.parse_args(argv)

    loci = read_bed(a.intergenic, "intergenic") + read_bed(a.antisense, "antisense_CDS")
    annot = read_annot(a.annot)
    c2b = read_contig2bin(a.contig2bin)
    rf = best_rfam(a.rfam_tbl)
    chap = chaperones(a.gbed, c2b) if a.gbed and os.path.exists(a.gbed) else {}

    seqs = load_fasta(a.fasta, {l["contig"] for l in loci}) if a.fasta and os.path.exists(a.fasta) else {}
    exe = shutil.which(a.rnafold) if a.rnafold else None
    flank = a.term_window + a.hairpin_len + 10
    rows, hp = [], {}
    for i, l in enumerate(loci):
        ctx, nb, dist = context(l, annot, a.utr3, a.utr5)
        r = dict(l)
        r.update({"locus": "%s:%d-%d(%s)" % (l["contig"], l["start"], l["end"], l["strand"]),
                  "length": l["end"] - l["start"], "context": ctx, "neighbours": nb, "distances": dist,
                  "bin": c2b.get(l["contig"], "unbinned")})
        r["rfam"] = rf.get(r["locus"], "")
        seq = seqs.get(l["contig"])
        if seq:
            lo, hi = max(0, l["start"] - flank), min(len(seq), l["end"] + flank)
            region = seq[lo:hi].replace("T", "U")
            if l["strand"] == "+":
                sense, endp = region, l["end"] - lo
            else:
                sense, endp = revcomp(region).replace("T", "U"), hi - l["start"]
            t = terminator(sense, endp, a.term_window, a.hairpin_len, a.min_u8, a.max_dg)
            t["term_method"] = "stem-loop scan"
            if exe and t["hairpin"]:
                hp[str(i)] = t["hairpin"]
        else:
            t = {"terminator": "", "term_dG": "", "term_stem": "", "term_loop": "", "u_run": "", "u8": "",
                 "term_offset": "", "hairpin": "", "term_method": "no sequence"}
        r.update(t)
        r["tail_class"] = tail_class(t["u_run"]) if t["u_run"] != "" else ""
        b = chap.get(r["bin"], {})
        for name in CHAPERONES:
            r["bin_" + name.lower()] = "yes" if b.get(name) else ("no" if chap else "")
        rows.append(r)
    if hp:                                                  # RNAfold MFE of the window: reported, not used
        mfe = rnafold_batch(hp, exe)
        for k, g in mfe.items():
            rows[int(k)]["term_mfe_rnafold"] = g

    cols = ["locus", "contig", "start", "end", "strand", "length", "reads", "class", "context", "neighbours",
            "distances", "rfam", "terminator", "term_dG", "term_method", "term_mfe_rnafold", "term_offset", "u_run", "u8",
            "tail_class",
            "hairpin", "bin", "bin_hfq", "bin_proq", "bin_csra"]
    with open(a.out_prefix + ".loci.tsv", "w") as out:
        out.write("\t".join(cols) + "\n")
        for r in rows:
            out.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    with open(a.out_prefix + ".bin_chaperones.tsv", "w") as out:
        out.write("bin\thfq\tproq\tcsra\thfq_genes\tproq_genes\tcsra_genes\n")
        for b in sorted(set(c2b.values()) | set(chap)):
            g = chap.get(b, {})
            out.write("\t".join([b] + [str(len(g.get(n, []))) for n in CHAPERONES] +
                                [",".join(g.get(n, [])) for n in CHAPERONES]) + "\n")
    n = collections.Counter(r["context"] for r in rows)
    sys.stderr.write("[loci] %d loci: %s; terminators %d; RNAfold MFE column %s\n" % (
        len(rows), ", ".join("%s %d" % kv for kv in sorted(n.items())),
        sum(r["terminator"] == "yes" for r in rows), "yes" if exe else "no"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
