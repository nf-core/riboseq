#!/usr/bin/env python3
"""Per-transcript carriage weights f_t for each catalogue ORF.

For every ORF and every same-strand transcript of a gene whose exons
overlap an ORF block, f_t is the longest run of ORF nucleotides that are
consecutive in the transcript's spliced sequence, divided by the ORF length.
A run continues across an ORF block boundary only where that boundary is
also an exon boundary and the next block starts the next exon.

Inputs (via the Nextflow template):
  ${catalogue_bed12}  ORF catalogue BED12; the name column is the orf_id.
  ${gtf}              GTF whose transcripts Salmon quantified.

Output:
  ${prefix}.tsv  orf_id, gene_id, transcript_id, orf_length, longest_run, f_t.
                 Rows with f_t = 0 are omitted.
"""
import bisect
import platform
import sys
from collections import Counter, defaultdict

import pandas as pd
import yaml

HEADER = ["orf_id", "gene_id", "transcript_id", "orf_length", "longest_run", "f_t"]


def coalesce(intervals):
    """Sort half-open intervals and merge those that abut or overlap."""
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [tuple(iv) for iv in merged]


def longest_run(blocks, exons):
    """Longest run of ORF nt contiguous in the spliced transcript.

    Both arguments are coalesced, sorted half-open genomic intervals.
    """
    pieces = []
    j0 = 0
    for i, (bs, be) in enumerate(blocks):
        while j0 < len(exons) and exons[j0][1] <= bs:
            j0 += 1
        j = j0
        while j < len(exons) and exons[j][0] < be:
            s, e = max(bs, exons[j][0]), min(be, exons[j][1])
            if s < e:
                pieces.append((i, j, s, e))
            j += 1
    best = 0
    run = 0
    prev = None
    for piece in pieces:
        i, j, s, e = piece
        chained = (
            prev is not None
            and i == prev[0] + 1
            and j == prev[1] + 1
            and prev[3] == blocks[prev[0]][1] == exons[prev[1]][1]
            and s == blocks[i][0] == exons[j][0]
        )
        run = run + (e - s) if chained else (e - s)
        best = max(best, run)
        prev = piece
    return best


def read_bed12(path):
    orfs = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\\n").split("\\t")
            if len(f) < 12:
                raise SystemExit(f"{path}: expected 12 BED columns, got {len(f)}: {line.strip()}")
            chrom, start, name, strand = f[0], int(f[1]), f[3], f[5]
            sizes = [int(x) for x in f[10].rstrip(",").split(",")]
            starts = [int(x) for x in f[11].rstrip(",").split(",")]
            if len(sizes) != int(f[9]) or len(starts) != int(f[9]):
                raise SystemExit(f"{path}: blockCount does not match block lists for {name}")
            blocks = coalesce((start + s, start + s + z) for s, z in zip(starts, sizes))
            orfs.append((name, chrom, strand, blocks))
    dup = sorted(n for n, k in Counter(o[0] for o in orfs).items() if k > 1)
    if dup:
        raise SystemExit(f"{path}: duplicate ORF names: {', '.join(dup[:5])}")
    return orfs


def read_gtf_exons(path):
    try:
        df = pd.read_csv(
            path,
            sep="\\t",
            comment="#",
            header=None,
            usecols=[0, 2, 3, 4, 6, 8],
            names=["chrom", "feature", "start", "end", "strand", "attr"],
            dtype={"chrom": str, "feature": str, "strand": str, "attr": str},
        )
    except pd.errors.EmptyDataError:
        raise SystemExit(f"{path}: no exon lines")
    df = df[df["feature"] == "exon"]
    if df.empty:
        raise SystemExit(f"{path}: no exon lines")
    df = df.assign(
        gene_id=df["attr"].str.extract(r'gene_id "([^"]+)"', expand=False),
        transcript_id=df["attr"].str.extract(r'transcript_id "([^"]+)"', expand=False),
    )
    missing = df["gene_id"].isna() | df["transcript_id"].isna()
    if missing.any():
        raise SystemExit(f"{path}: {int(missing.sum())} exon line(s) lack gene_id or transcript_id")
    loci = df.groupby("transcript_id")[["chrom", "strand"]].nunique()
    multi = loci[(loci["chrom"] > 1) | (loci["strand"] > 1)].index.tolist()
    if multi:
        raise SystemExit(f"{path}: transcript(s) on more than one chrom/strand: {', '.join(multi[:5])}")
    return df


def build_index(exons):
    """Per (chrom, strand): sorted exon starts, exon rows, max exon length."""
    tx_exons = defaultdict(list)
    tx_gene = {}
    gene_tx = defaultdict(set)
    for chrom, strand, start, end, gene, tx in zip(
        exons["chrom"], exons["strand"], exons["start"], exons["end"], exons["gene_id"], exons["transcript_id"]
    ):
        tx_exons[tx].append((int(start) - 1, int(end)))
        tx_gene[tx] = gene
        gene_tx[(chrom, strand, gene)].add(tx)
    rows = defaultdict(list)
    for (chrom, strand, gene), txs in gene_tx.items():
        for tx in txs:
            for s, e in tx_exons[tx]:
                rows[(chrom, strand)].append((s, e, gene))
    index = {}
    for key, ivs in rows.items():
        ivs.sort()
        index[key] = ([iv[0] for iv in ivs], ivs, max(e - s for s, e, _ in ivs))
    tx_exons = {tx: coalesce(ivs) for tx, ivs in tx_exons.items()}
    return index, tx_exons, gene_tx


def overlapping_genes(index, chrom, strand, blocks):
    if (chrom, strand) not in index:
        return set()
    starts, ivs, max_len = index[(chrom, strand)]
    genes = set()
    for bs, be in blocks:
        lo = bisect.bisect_left(starts, bs - max_len)
        hi = bisect.bisect_left(starts, be)
        for s, e, gene in ivs[lo:hi]:
            if e > bs:
                genes.add(gene)
    return genes


def write_versions():
    with open("versions.yml", "w") as fh:
        yaml.safe_dump(
            {"${task.process}": {"python": platform.python_version(), "pandas": pd.__version__}},
            fh,
            default_flow_style=False,
            sort_keys=False,
        )


def main():
    orfs = read_bed12("${catalogue_bed12}")
    index, tx_exons, gene_tx = build_index(read_gtf_exons("${gtf}"))

    out = []
    for orf_id, chrom, strand, blocks in orfs:
        orf_length = sum(e - s for s, e in blocks)
        for gene in sorted(overlapping_genes(index, chrom, strand, blocks)):
            for tx in sorted(gene_tx[(chrom, strand, gene)]):
                run = longest_run(blocks, tx_exons[tx])
                if run > 0:
                    out.append((orf_id, gene, tx, orf_length, run, f"{run / orf_length:.6f}"))

    if orfs and not out:
        raise SystemExit(
            "No ORF overlaps an exon on its strand; check that the catalogue and GTF share chromosome names and annotation."
        )

    out.sort(key=lambda r: (r[0], r[1], r[2]))
    with open("${prefix}.tsv", "w") as fh:
        fh.write("\\t".join(HEADER) + "\\n")
        for row in out:
            fh.write("\\t".join(str(x) for x in row) + "\\n")

    sys.stderr.write(
        f"ORFs: {len(orfs)}; with at least one carrier: {len({r[0] for r in out})}; rows: {len(out)}.\\n"
    )
    write_versions()
    return 0


sys.exit(main())
