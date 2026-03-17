#!/usr/bin/env python3
"""
score_svs.py
────────────
Parse a SURVIVOR-merged VCF (two-sample merge of default vs. permissive SV
call-sets) and compute congruency metrics.

SURVIVOR encodes overlap information in two INFO fields:
  SUPP      – integer: number of call-sets that support this variant
  SUPP_VEC  – string:  bit-vector where position 0 = default, position 1 = permissive
                       e.g.  "11" → both,  "10" → default only,  "01" → permissive only

Metrics computed
────────────────
  concordant          : SVs called by both methods
  default_only        : SVs called only by the default method
  permissive_only     : SVs called only by the permissive method
  total_default       : concordant + default_only
  total_permissive    : concordant + permissive_only

  jaccard_index       : concordant / (concordant + default_only + permissive_only)
  sensitivity         : concordant / total_default
                        (fraction of default calls recovered by permissive)
  precision           : concordant / total_permissive
                        (fraction of permissive calls that match a default call)
  f1_score            : harmonic mean of sensitivity and precision

All metrics are computed globally and per SV type (DEL, DUP, INV, INS, BND, …).

Usage
─────
  score_svs.py --vcf sample.survivor_merged.vcf \\
               --sample SAMPLE_ID \\
               --tsv    sample.sv_congruency.tsv \\
               --json   sample.sv_congruency.json
"""

import argparse
import json
import math
import sys
from collections import defaultdict


# ─── VCF parsing ─────────────────────────────────────────────────────────────

def parse_info(info_str: str) -> dict:
    """Return a dict of INFO key→value pairs from a VCF INFO field string."""
    result = {}
    for token in info_str.split(";"):
        if "=" in token:
            k, v = token.split("=", 1)
            result[k] = v
        else:
            result[token] = True
    return result


def classify_record(info: dict) -> str:
    """
    Return one of: 'both', 'default_only', 'permissive_only', or 'unknown'
    based on the SUPP_VEC field inserted by SURVIVOR.

    SUPP_VEC position 0 = default, position 1 = permissive.
    """
    supp_vec = info.get("SUPP_VEC", "")
    if len(supp_vec) >= 2:
        default_flag    = supp_vec[0] == "1"
        permissive_flag = supp_vec[1] == "1"
        if default_flag and permissive_flag:
            return "both"
        if default_flag:
            return "default_only"
        if permissive_flag:
            return "permissive_only"
    # Fall back to SUPP count when SUPP_VEC is not available or malformed
    supp = int(info.get("SUPP", 0))
    if supp >= 2:
        return "both"
    return "unknown"


def parse_survivor_vcf(vcf_path: str) -> dict:
    """
    Read a SURVIVOR-merged VCF and tally support categories per SV type.

    Returns a nested dict:
        counts[svtype][category] = int
    where category ∈ {'both', 'default_only', 'permissive_only', 'unknown'}
    """
    counts: dict = defaultdict(lambda: defaultdict(int))

    with open(vcf_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue

            info    = parse_info(fields[7])
            svtype  = info.get("SVTYPE", "OTHER")
            category = classify_record(info)
            counts[svtype][category] += 1

    return dict(counts)


# ─── Metric calculation ───────────────────────────────────────────────────────

def safe_div(numerator: int, denominator: int) -> float:
    """Return numerator / denominator, or 0.0 when denominator is zero."""
    return numerator / denominator if denominator else 0.0


def calc_metrics(concordant: int, default_only: int, permissive_only: int) -> dict:
    """Compute all congruency metrics from raw counts."""
    total_default    = concordant + default_only
    total_permissive = concordant + permissive_only
    union            = concordant + default_only + permissive_only

    jaccard     = safe_div(concordant, union)
    sensitivity = safe_div(concordant, total_default)
    precision   = safe_div(concordant, total_permissive)

    if sensitivity + precision > 0:
        f1 = 2 * sensitivity * precision / (sensitivity + precision)
    else:
        f1 = 0.0

    return {
        "total_default":    total_default,
        "total_permissive": total_permissive,
        "concordant":       concordant,
        "default_only":     default_only,
        "permissive_only":  permissive_only,
        "jaccard_index":    round(jaccard,     4),
        "sensitivity":      round(sensitivity, 4),
        "precision":        round(precision,   4),
        "f1_score":         round(f1,          4),
    }


def aggregate_metrics(counts_by_type: dict) -> dict:
    """
    Build a flat summary dict:
      'ALL'          → metrics over all SV types combined
      per SV type   → metrics for that type only
    """
    total_concordant    = 0
    total_default_only  = 0
    total_permissive_only = 0

    per_type = {}
    for svtype, cats in counts_by_type.items():
        c  = cats.get("both",           0)
        d  = cats.get("default_only",   0)
        p  = cats.get("permissive_only", 0)
        total_concordant     += c
        total_default_only   += d
        total_permissive_only += p
        per_type[svtype] = calc_metrics(c, d, p)

    result = {"ALL": calc_metrics(total_concordant,
                                   total_default_only,
                                   total_permissive_only)}
    result.update(per_type)
    return result


# ─── Output formatting ────────────────────────────────────────────────────────

COLUMNS = [
    "sample",
    "sv_type",
    "total_default",
    "total_permissive",
    "concordant",
    "default_only",
    "permissive_only",
    "jaccard_index",
    "sensitivity",
    "precision",
    "f1_score",
]


def write_tsv(metrics: dict, sample: str, path: str) -> None:
    with open(path, "w") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for svtype in sorted(metrics.keys(), key=lambda x: (x != "ALL", x)):
            m = metrics[svtype]
            row = [
                sample,
                svtype,
                str(m["total_default"]),
                str(m["total_permissive"]),
                str(m["concordant"]),
                str(m["default_only"]),
                str(m["permissive_only"]),
                str(m["jaccard_index"]),
                str(m["sensitivity"]),
                str(m["precision"]),
                str(m["f1_score"]),
            ]
            fh.write("\t".join(row) + "\n")


def write_json(metrics: dict, sample: str, path: str) -> None:
    output = {"sample": sample, "metrics": metrics}
    with open(path, "w") as fh:
        json.dump(output, fh, indent=2)


def print_summary(metrics: dict, sample: str) -> None:
    """Print a human-readable summary to stdout."""
    overall = metrics.get("ALL", {})
    print(f"\n{'═' * 60}")
    print(f"  SV Congruency Report  –  sample: {sample}")
    print(f"{'═' * 60}")
    print(f"  Default call-set   : {overall.get('total_default', 0):>6} SVs")
    print(f"  Permissive call-set: {overall.get('total_permissive', 0):>6} SVs")
    print(f"  Concordant (both)  : {overall.get('concordant', 0):>6} SVs")
    print(f"  Default-only       : {overall.get('default_only', 0):>6} SVs")
    print(f"  Permissive-only    : {overall.get('permissive_only', 0):>6} SVs")
    print(f"{'─' * 60}")
    print(f"  Jaccard index      : {overall.get('jaccard_index', 0):.4f}")
    print(f"  Sensitivity        : {overall.get('sensitivity', 0):.4f}  "
          "(permissive recall of default calls)")
    print(f"  Precision          : {overall.get('precision', 0):.4f}  "
          "(permissive calls confirmed by default)")
    print(f"  F1 score           : {overall.get('f1_score', 0):.4f}")
    print(f"{'─' * 60}")
    print("  Per SV type:")
    header = f"    {'Type':<10} {'Default':>8} {'Permissive':>10} {'Concordant':>10}"
    header += f" {'Jaccard':>8} {'Sens.':>7} {'Prec.':>7} {'F1':>7}"
    print(header)
    print("    " + "─" * (len(header) - 4))
    for svtype in sorted(metrics.keys(), key=lambda x: (x == "ALL", x)):
        if svtype == "ALL":
            continue
        m = metrics[svtype]
        print(
            f"    {svtype:<10} {m['total_default']:>8} {m['total_permissive']:>10}"
            f" {m['concordant']:>10} {m['jaccard_index']:>8.4f}"
            f" {m['sensitivity']:>7.4f} {m['precision']:>7.4f} {m['f1_score']:>7.4f}"
        )
    print(f"{'═' * 60}\n")


# ─── Entry point ─────────────────────────────────────────────────────────────

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Score SV congruency between default and permissive call-sets "
                    "using a SURVIVOR-merged VCF."
    )
    parser.add_argument("--vcf",    required=True, help="SURVIVOR merged VCF")
    parser.add_argument("--sample", required=True, help="Sample ID (used in output)")
    parser.add_argument("--tsv",    required=True, help="Output TSV file path")
    parser.add_argument("--json",   required=True, help="Output JSON file path")
    args = parser.parse_args()

    counts  = parse_survivor_vcf(args.vcf)
    metrics = aggregate_metrics(counts)

    write_tsv( metrics, args.sample, args.tsv)
    write_json(metrics, args.sample, args.json)
    print_summary(metrics, args.sample)

    print(f"[score_svs] TSV  → {args.tsv}")
    print(f"[score_svs] JSON → {args.json}")


if __name__ == "__main__":
    main()
