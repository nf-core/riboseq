#!/usr/bin/env python3
"""Combine two count matrices into one feature-level matrix for joint analysis.

The primary matrix is already at the desired feature resolution (rows
indexed by `--primary-id-col`, columns are samples). The secondary
matrix is at a coarser resolution (rows indexed by `--secondary-id-col`,
columns are a different set of samples). A mapping table relates each
primary id to one secondary id.

For every primary row, the secondary row of its mapped id is
column-bound onto the primary row. The result is a single matrix with
one row per primary id and columns = primary samples + secondary
samples. Primary rows whose mapped secondary id is absent from the
secondary matrix are dropped. Primary rows with no mapping in the
mapping table are also dropped.

Primary's column set is authoritative for the primary role. If any
column in secondary overlaps with primary, the secondary copy is
dropped (it almost always represents the same sample quantified in a
different role, e.g. a Salmon all-sample matrix carrying its Ribo-seq
columns alongside the wanted RNA-seq ones). The output column order
is `primary then surviving-secondary`.

When the secondary matrix is expanded by replication (multiple primary
ids share one secondary id), the secondary columns of those rows are
perfectly correlated. Downstream models that assume row independence
across the secondary block will be over-confident; that caveat lives
with the caller of this module.

Inputs (positional, via the Nextflow template):
  ${primary_counts}    TSV: primary id col + per-sample integer columns.
  ${secondary_counts}  TSV: secondary id col + per-sample columns. May
                       carry an extra label column (e.g. `gene_name`)
                       which is auto-dropped if listed in
                       `--secondary-drop-cols`.
  ${mapping}           TSV with at least the primary and secondary id
                       columns. When a primary id maps to several secondary
                       ids, the one whose secondary-matrix row has the highest
                       total count is used.
  ${weights_path}      Optional ORF_TRANSCRIPT_WEIGHTS table. When given, the
                       secondary matrix is a Salmon transcript matrix
                       (`tx`, gene id, samples) and each ORF's RNA is
                       sum(f_t x count) over the transcripts of the resolved
                       gene, preferring genes that overlap the ORF; an ORF with
                       no overlapping gene gets the plain gene sum.

`ext.args` (parsed below via argparse):
  --primary-id-col STR        Default: `orf_id`.
  --secondary-id-col STR      Default: `gene_id`.
  --secondary-drop-cols STR   Comma-separated columns to drop from the
                              secondary matrix before joining
                              (e.g. `gene_name`). Default: `gene_name`.
  --integer / --no-integer    Cast all count columns to integer.
                              Default: enabled (DESeq2 requires this).

Output:
  `${prefix}.tsv`            TSV with `<primary-id-col>` then
                              primary-sample columns then
                              secondary-sample columns.
  `${prefix}.denominator_qc.tsv`
                              Weighted mode only: per-ORF resolved gene,
                              carrier counts, fallback and drop reasons.
"""
import argparse
import platform
import sys

import pandas as pd
import yaml


def load_matrix(path, id_col, drop_cols=None):
    df = pd.read_csv(path, sep="\\t")
    if id_col not in df.columns:
        raise SystemExit(f"{path}: expected `{id_col}` header, got {list(df.columns)}")
    if drop_cols:
        df = df.drop(columns=[c for c in drop_cols if c in df.columns])
    df = df.set_index(id_col)
    return df


def load_mapping(path, primary_col, secondary_col):
    """Return {primary_id: [candidate secondary_ids]}, first-seen order preserved."""
    df = pd.read_csv(path, sep="\\t")
    for col in (primary_col, secondary_col):
        if col not in df.columns:
            raise SystemExit(f"{path}: expected `{col}` header")
    df = df[[primary_col, secondary_col]].dropna()
    df = df[(df[primary_col] != "") & (df[secondary_col] != "")]
    candidates = {}
    for primary_id, secondary_id in zip(df[primary_col], df[secondary_col]):
        genes = candidates.setdefault(primary_id, [])
        if secondary_id not in genes:
            genes.append(secondary_id)
    return candidates


QC_HEADER = [
    "orf_id",
    "resolved_gene",
    "gene_mode_gene",
    "n_transcripts",
    "n_full_carriers",
    "max_f_t",
    "host_f_t",
    "fallback_reason",
    "dropped_reason",
    "n_samples_zero_denominator",
]


def load_hosts(path, primary_col, secondary_col):
    """Return {(primary_id, secondary_id): {host transcript ids}}."""
    df = pd.read_csv(path, sep="\\t", dtype=str)
    if "transcript_id" not in df.columns:
        return {}
    hosts = {}
    for orf, gene, tx in zip(df[primary_col], df[secondary_col], df["transcript_id"]):
        if isinstance(tx, str) and tx:
            hosts.setdefault((orf, gene), set()).add(tx)
    return hosts


def run_weighted(opts, primary, candidates, drop_cols):
    """RNA denominator per ORF = sum of f_t x NumReads over the resolved gene's transcripts."""
    tm = pd.read_csv("${secondary_counts}", sep="\\t")
    for col in ("tx", opts.secondary_id_col):
        if col not in tm.columns:
            raise SystemExit(
                f"${secondary_counts}: weighted mode needs a transcript matrix with `tx` and "
                f"`{opts.secondary_id_col}` columns, got {list(tm.columns)}"
            )
    tm = tm.drop(columns=[c for c in drop_cols if c in tm.columns]).set_index("tx")
    tx2gene = tm.pop(opts.secondary_id_col)

    overlap = sorted(set(primary.columns) & set(tm.columns))
    if overlap:
        print(
            "Dropping {0} primary-role sample column(s) from secondary: {1}".format(len(overlap), ", ".join(overlap)),
            file=sys.stderr,
        )
        tm = tm.drop(columns=overlap)
    if tm.shape[1] == 0:
        raise SystemExit("Transcript matrix has no RNA-seq sample columns left after dropping primary-role overlaps.")
    samples = list(tm.columns)

    gene_sums = tm.groupby(tx2gene).sum()
    gene_totals = gene_sums.sum(axis=1)
    n_tx_per_gene = tx2gene.value_counts()

    weights = pd.read_csv("${weights_path}", sep="\\t", dtype={"orf_id": str, "gene_id": str, "transcript_id": str})
    need = {"orf_id", "gene_id", "transcript_id", "orf_length", "longest_run"}
    if not need <= set(weights.columns):
        raise SystemExit(f"${weights_path}: expected columns {sorted(need)}, got {list(weights.columns)}")
    weights = weights.assign(f=weights["longest_run"] / weights["orf_length"])
    orf_genes = weights.groupby("orf_id")["gene_id"].agg(set).to_dict()

    hosts = load_hosts("${mapping}", opts.primary_id_col, opts.secondary_id_col)

    qc = {}
    resolved = {}
    for orf in primary.index:
        row = dict.fromkeys(QC_HEADER, "NA")
        row.update(orf_id=orf, fallback_reason="none", dropped_reason="none")
        if orf not in candidates:
            row["dropped_reason"] = "no_mapping"
        else:
            present = [g for g in candidates[orf] if g in gene_totals.index]
            if not present:
                row["dropped_reason"] = "no_candidate"
            else:
                row["gene_mode_gene"] = max(present, key=lambda g: gene_totals[g])
                overlapping = [g for g in present if g in orf_genes.get(orf, set())]
                if overlapping:
                    resolved[orf] = (max(overlapping, key=lambda g: gene_totals[g]), False)
                else:
                    resolved[orf] = (row["gene_mode_gene"], True)
                    row["fallback_reason"] = "no_overlap"
                row["resolved_gene"] = resolved[orf][0]
        qc[orf] = row

    pairs = pd.DataFrame(
        [(orf, gene) for orf, (gene, fallback) in resolved.items() if not fallback],
        columns=["orf_id", "gene_id"],
    )
    sel = weights.merge(pairs, on=["orf_id", "gene_id"], how="inner")
    missing = sorted(set(sel["transcript_id"]) - set(tm.index))
    if missing:
        raise SystemExit(
            f"{len(missing)} transcript(s) with f_t > 0 in ${weights_path} are absent from "
            f"${secondary_counts}: {', '.join(missing[:5])}. The weights GTF and the Salmon matrix must match."
        )

    weighted = tm.loc[sel["transcript_id"], samples].mul(sel["f"].to_numpy(), axis=0)
    weighted.index = sel["orf_id"].to_numpy()
    weighted = weighted.groupby(level=0).sum()

    fallback_orfs = [orf for orf, (gene, fallback) in resolved.items() if fallback]
    fallback = gene_sums.loc[[resolved[orf][0] for orf in fallback_orfs], samples]
    fallback.index = fallback_orfs

    keep = [orf for orf in primary.index if orf in resolved]
    rna = pd.concat([weighted, fallback]).reindex(keep)
    if rna.isna().any().any():
        raise SystemExit("NaN in the weighted RNA denominator; check the weights and transcript matrix.")

    combined = pd.concat([primary.loc[keep], rna], axis=1)
    if opts.integer:
        combined = combined.round().astype(int)

    for orf, grp in sel.groupby("orf_id"):
        row = qc[orf]
        row["n_transcripts"] = len(grp)
        row["n_full_carriers"] = int((grp["longest_run"] == grp["orf_length"]).sum())
        row["max_f_t"] = f"{grp['f'].max():.6f}"
        f_by_tx = dict(zip(grp["transcript_id"], grp["f"]))
        host_f = [f_by_tx.get(tx, 0.0) for tx in hosts.get((orf, row["resolved_gene"]), set()) if tx in tm.index]
        if host_f:
            row["host_f_t"] = f"{max(host_f):.6f}"
    for orf in fallback_orfs:
        qc[orf]["n_transcripts"] = int(n_tx_per_gene[resolved[orf][0]])
    for orf in keep:
        qc[orf]["n_samples_zero_denominator"] = int((combined.loc[orf, samples] == 0).sum())

    pd.DataFrame([qc[orf] for orf in primary.index], columns=QC_HEADER).to_csv(
        "${prefix}.denominator_qc.tsv", sep="\\t", index=False
    )

    n = {r: sum(q["dropped_reason"] == r for q in qc.values()) for r in ("no_mapping", "no_candidate")}
    sys.stderr.write(
        f"Primary rows: {len(primary.index)}; dropped {n['no_mapping']} with no mapping, "
        f"{n['no_candidate']} with no candidate gene in the transcript matrix; "
        f"weighted {len(weighted)}, gene-sum fallback {len(fallback_orfs)}; kept {len(keep)}.\\n"
    )
    return combined


def write_versions():
    with open("versions.yml", "w") as fh:
        yaml.safe_dump(
            {
                "${task.process}": {
                    "python": platform.python_version(),
                    "pandas": pd.__version__,
                }
            },
            fh,
            default_flow_style=False,
            sort_keys=False,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--primary-id-col", default="orf_id")
    parser.add_argument("--secondary-id-col", default="gene_id")
    parser.add_argument(
        "--secondary-drop-cols",
        default="gene_name",
        help="Comma-separated columns to drop from secondary matrix.",
    )
    parser.add_argument("--integer", dest="integer", action="store_true", default=True)
    parser.add_argument("--no-integer", dest="integer", action="store_false")
    raw_args = "${args}".split() if "${args}".strip() else []
    opts = parser.parse_args(raw_args)

    drop_cols = [c.strip() for c in opts.secondary_drop_cols.split(",") if c.strip()]

    primary = load_matrix("${primary_counts}", opts.primary_id_col)
    candidates = load_mapping("${mapping}", opts.primary_id_col, opts.secondary_id_col)

    if "${weights_path}":
        combined = run_weighted(opts, primary, candidates, drop_cols)
        combined.index.name = opts.primary_id_col
        combined.reset_index().to_csv("${prefix}.tsv", sep="\\t", index=False)
        write_versions()
        return 0

    with open("${secondary_counts}") as fh:
        if "tx" in fh.readline().rstrip("\\n").split("\\t"):
            raise SystemExit("${secondary_counts}: transcript matrix staged without weights; expected a gene matrix.")
    secondary = load_matrix("${secondary_counts}", opts.secondary_id_col, drop_cols=drop_cols)

    # Sample IDs may overlap when the secondary matrix is wider than the
    # secondary role demands (e.g. a Salmon gene matrix quantified across the
    # whole sample sheet feeds the RNA-seq role, but its columns still include
    # the Ribo-seq samples). Primary's columns are authoritative for the
    # primary role, so drop those columns from secondary rather than failing.
    overlap = sorted(set(primary.columns) & set(secondary.columns))
    if overlap:
        print(
            "Dropping {0} primary-role sample column(s) from secondary: {1}".format(
                len(overlap), ", ".join(overlap)
            ),
            file=sys.stderr,
        )
        secondary = secondary.drop(columns=overlap)
        if secondary.shape[1] == 0:
            raise SystemExit(
                "Secondary matrix has no sample columns left after dropping primary-role "
                "overlaps. Check that the secondary matrix includes the role-specific samples "
                "(e.g. RNA-seq samples for the RNA-seq denominator)."
            )

    # When a (collapsed) ORF maps to several genes, use the host gene present in
    # the secondary matrix with the highest total count as the denominator: it
    # is the gene most likely to drive the ORF's expression, so the better
    # baseline. This uses the raw total (gene length is unavailable here) and is
    # therefore mildly biased towards longer genes, but beats an arbitrary pick.
    gene_totals = secondary.sum(axis=1)
    resolved = {}
    for orf, genes in candidates.items():
        present = [g for g in genes if g in secondary.index]
        if present:
            resolved[orf] = max(present, key=lambda g: gene_totals[g])

    mapping = pd.Series(resolved, name=opts.secondary_id_col)
    keep_primary = primary.index[primary.index.isin(mapping.index)]
    mapped_secondary = mapping.loc[keep_primary]

    primary_kept = primary.loc[keep_primary]
    secondary_expanded = secondary.loc[mapped_secondary.values]
    secondary_expanded.index = keep_primary

    combined = pd.concat([primary_kept, secondary_expanded], axis=1)

    if opts.integer:
        combined = combined.round().astype(int)

    combined.index.name = opts.primary_id_col
    combined.reset_index().to_csv("${prefix}.tsv", sep="\\t", index=False)

    n_no_map = sum(orf not in candidates for orf in primary.index)
    n_no_secondary = sum(
        orf in candidates and orf not in resolved for orf in primary.index
    )
    sys.stderr.write(
        f"Primary rows: {len(primary.index)}; "
        f"dropped {n_no_map} with no mapping, "
        f"{n_no_secondary} mapped but no host gene in secondary; "
        f"kept {len(keep_primary)}.\\n"
    )

    write_versions()
    return 0


sys.exit(main())
