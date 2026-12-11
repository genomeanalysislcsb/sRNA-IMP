#!/usr/bin/env python3
"""
srna_regulators.py — known bacterial regulatory RNA families, grouped by function

Reads an Rfam family count table (feature column = Rfam family name, one column per sample; e.g. the cohort's
cohort.sRNA.rfam_family.counts.tsv, or a sample's rfam_family counts) and the panel
regulatory_srna_families.tsv (family or re:regex, category, note), and writes

  <prefix>.regulators.families.tsv   the panel families found: family, category, note, samples with reads, total
                                     and median reads, then one column per sample
  <prefix>.regulators.categories.tsv category x sample: summed reads of the panel families of each category
                                     (iron, envelope, carbon, CsrA sponge, 6S RNA, stress, quorum sensing &
                                     virulence, toxin-antitoxin, housekeeping, CRISPR)

--family-txt (Rfam family.txt) checks the panel: names that are not Rfam families are reported, so a new Rfam
release does not silently drop a family.
"""
import argparse
import collections
import csv
import gzip
import os
import re
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def open_in(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def read_panel(path):
    rows = []
    with open_in(path) as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip() or ln.startswith("family\t"):
                continue
            f = ln.rstrip("\n").split("\t")
            rows.append((f[0], f[1], f[2] if len(f) > 2 else ""))
    return rows


def match(panel, name):
    for fam, cat, note in panel:
        if (fam.startswith("re:") and re.search(fam[3:], name)) or fam == name:
            return cat, note, fam
    return None


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts", required=True, help="Rfam family counts: feature, then one column per sample")
    ap.add_argument("--panel", default=os.path.join(HERE, "regulatory_srna_families.tsv"))
    ap.add_argument("--family-txt", default="", help="Rfam family.txt(.gz): check the panel's names")
    ap.add_argument("--out-prefix", required=True)
    a = ap.parse_args(argv)
    panel = read_panel(a.panel)
    if a.family_txt and os.path.exists(a.family_txt):
        names = set()
        with open_in(a.family_txt) as fh:
            for ln in fh:
                f = ln.split("\t")
                if len(f) > 1:
                    names.add(f[1])
        miss = [f for f, _, _ in panel if not f.startswith("re:") and f not in names]
        if miss:
            sys.stderr.write("[regulators] warning: not Rfam family names in %s: %s\n" % (a.family_txt,
                                                                                            ", ".join(miss)))
    with open_in(a.counts) as fh:
        rd = csv.reader(fh, delimiter="\t")
        head = next(rd)
        samples = head[1:]
        found = []
        for f in rd:
            m = match(panel, f[0])
            if m:
                v = [float(x) if x not in ("", "NA", "nan") else 0.0 for x in f[1:]]
                found.append((f[0], m[0], m[1], v))
    cats = collections.OrderedDict((c, [0.0] * len(samples)) for _, c, _ in panel)
    with open(a.out_prefix + ".regulators.families.tsv", "w") as out:
        out.write("\t".join(["family", "category", "note", "samples", "total", "median"] + samples) + "\n")
        for fam, cat, note, v in sorted(found, key=lambda x: (list(cats).index(x[1]), -sum(x[3]))):
            out.write("\t".join([fam, cat, note, str(sum(x > 0 for x in v)), "%.6g" % sum(v),
                                 "%.6g" % statistics.median(v)] + ["%.6g" % x for x in v]) + "\n")
            cats[cat] = [a_ + b for a_, b in zip(cats[cat], v)]
    with open(a.out_prefix + ".regulators.categories.tsv", "w") as out:
        out.write("\t".join(["category"] + samples) + "\n")
        for c, v in cats.items():
            out.write("\t".join([c] + ["%.6g" % x for x in v]) + "\n")
    sys.stderr.write("[regulators] %d panel families with reads in %d samples\n" % (len(found), len(samples)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
