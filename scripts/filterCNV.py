#! /usr/bin/env python
"""Per-sample CNV refilter on duphold fold-change metrics (standalone CLI).

Decoupled from the Snakemake workflow so different species / experiments can be
refiltered reproducibly with different thresholds before cross-sample merging
(see mergeCNVPopulation.py).

Input BEDs are the per-sample, already hard-filtered calls in `res/filtered/`
(toolNum >= min-tools, dupholdScore > 0, depth-only >= min-length). The annotated
(`res/annotated/`) and final (`res/final/`) BEDs share the same leading columns
and also work as input.

Relevant columns (0-based):
    4  cnv          "duplication" | "deletion"
    7  dhfc         duphold fold-change vs whole chromosome
    8  dhbfc        duphold fold-change vs GC-matched bins
    9  dhffc        duphold fold-change vs flanking regions

Keep rule (per metric, only applied when a threshold is given):
    DUP keeps a call when its metric is ABOVE the DUP threshold.
    DEL keeps a call when its metric is BELOW the DEL threshold.
With --mode all (default) every supplied threshold must pass; with --mode any a
single passing threshold is enough. If no threshold is supplied for a type, all
calls of that type pass through unchanged.

Exclude mask (optional):
    --exclude-bed BED (repeatable) removes a call when at least
    --exclude-min-overlap (default 0.5) of its length overlaps the union of the
    supplied BED interval(s). The mask is applied AFTER the duphold thresholds,
    to both DEL and DUP, and coordinates are 0-based half-open (the same
    convention as the per-sample BEDs). Typical use: centromere / rDNA / tRNA
    array masks before building population matrices.

Examples
--------
# Tier-1 duphold-strict (DUP all three > 1.3, DEL all three < 0.7):
python scripts/filterCNV.py --in-dir res/filtered --out-dir res/refilt_tier1 \\
    --preset tier1

# Tier-1 + centromere mask (drop calls with >=50% length in the mask):
python scripts/filterCNV.py --in-dir res/filtered --out-dir res/refilt_tier1_masked \\
    --preset tier1 --exclude-bed masks/S_pombe.centromeric.bed

# Multiple masks are unioned; require >=80% of the call inside the mask:
python scripts/filterCNV.py --in-dir res/filtered --out-dir res/refilt \\
    --preset tier1 --exclude-bed masks/centromere.bed \\
    --exclude-bed masks/rDNA.bed --exclude-min-overlap 0.8

# Only constrain the GC-corrected metric, DUP only:
python scripts/filterCNV.py --in-dir res/filtered --out-dir res/refilt_dhbfc \\
    --types dup --dup-dhbfc 1.5
"""
import argparse
import json
import sys
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path

# cnv type and the three duphold fold-change columns (0-based)
COL_CNV = 4
COL_DHFC = 7
COL_DHBFC = 8
COL_DHFFC = 9

PRESETS = {
    # name -> (dup thresholds, del thresholds) for (dhfc, dhbfc, dhffc)
    "tier1": dict(dup_dhfc=1.3, dup_dhbfc=1.3, dup_dhffc=1.3,
                  del_dhfc=0.7, del_dhbfc=0.7, del_dhffc=0.7),
}


def read_bed_intervals(path):
    """Yield (chrom, start, end) from a BED file (0-based, half-open)."""
    with open(path) as fh:
        for lineno, line in enumerate(fh, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith("track") or line.startswith("browser"):
                continue
            fields = line.split("\t")
            if len(fields) < 3:
                fields = line.split()
            if len(fields) < 3:
                raise ValueError(f"{path}:{lineno}: expected at least 3 columns")
            chrom = fields[0]
            if chrom.lower() in ("chrom", "chromosome"):
                continue
            if chrom.startswith("track") or chrom.startswith("browser"):
                continue
            try:
                start, end = int(fields[1]), int(fields[2])
            except ValueError:
                raise ValueError(
                    f"{path}:{lineno}: non-integer start/end in BED line")
            if end < start:
                raise ValueError(f"{path}:{lineno}: BED end < start")
            yield chrom, start, end


def merge_intervals(intervals):
    """Merge overlapping/adjacent intervals; input is an iterable of (start, end)."""
    merged = []
    for start, end in sorted(intervals):
        if end <= start:
            continue
        if merged and start <= merged[-1][1]:
            if end > merged[-1][1]:
                merged[-1] = (merged[-1][0], end)
        else:
            merged.append((start, end))
    return merged


class ExcludeMask:
    """Union of one or more BED files; query the overlap fraction of a call."""

    def __init__(self, bed_paths):
        raw = defaultdict(list)
        for path in bed_paths:
            for chrom, start, end in read_bed_intervals(path):
                raw[chrom].append((start, end))
        self._starts = {}
        self._ends = {}
        for chrom, intervals in raw.items():
            merged = merge_intervals(intervals)
            if not merged:
                continue
            self._starts[chrom] = [start for start, _ in merged]
            self._ends[chrom] = [end for _, end in merged]
        self.n_intervals = sum(len(v) for v in self._starts.values())
        self.n_chroms = len(self._starts)

    def overlap_fraction(self, chrom, start, end):
        """Fraction of [start, end) covered by the mask on `chrom`."""
        if end <= start:
            return 0.0
        starts = self._starts.get(chrom)
        if not starts:
            return 0.0
        ends = self._ends[chrom]
        i = bisect_right(ends, start)
        overlap = 0
        while i < len(starts) and starts[i] < end:
            overlap += min(end, ends[i]) - max(start, starts[i])
            i += 1
        return overlap / (end - start)


def build_thresholds(args):
    """Resolve preset first, then let explicit flags override."""
    thr = dict(dup_dhfc=None, dup_dhbfc=None, dup_dhffc=None,
               del_dhfc=None, del_dhbfc=None, del_dhffc=None)
    if args.preset:
        thr.update(PRESETS[args.preset])
    for k in thr:
        v = getattr(args, k)
        if v is not None:
            thr[k] = v
    return thr


def passes(cnv_type, dhfc, dhbfc, dhffc, thr, mode):
    """Return True if a call should be kept under the given thresholds."""
    checks = []
    if cnv_type == "duplication":
        if thr["dup_dhfc"] is not None:
            checks.append(dhfc > thr["dup_dhfc"])
        if thr["dup_dhbfc"] is not None:
            checks.append(dhbfc > thr["dup_dhbfc"])
        if thr["dup_dhffc"] is not None:
            checks.append(dhffc > thr["dup_dhffc"])
    elif cnv_type == "deletion":
        if thr["del_dhfc"] is not None:
            checks.append(dhfc < thr["del_dhfc"])
        if thr["del_dhbfc"] is not None:
            checks.append(dhbfc < thr["del_dhbfc"])
        if thr["del_dhffc"] is not None:
            checks.append(dhffc < thr["del_dhffc"])
    else:
        return False  # unknown type
    if not checks:
        return True  # no constraint for this type -> pass through
    return all(checks) if mode == "all" else any(checks)


def filter_one_bed(in_path, out_path, thr, mode, keep_types,
                   exclude_mask=None, exclude_min_overlap=0.5):
    """Filter one BED.

    Returns (n_in, n_kept_dup, n_kept_del, n_bad, n_masked_dup, n_masked_del).
    Masked counts only include calls that passed the duphold thresholds.
    """
    n_in = n_dup = n_del = n_bad = n_mask_dup = n_mask_del = 0
    with open(in_path) as fi, open(out_path, "w") as fo:
        header = fi.readline()
        fo.write(header)
        for line in fi:
            if not line.strip():
                continue
            n_in += 1
            x = line.rstrip("\n").split("\t")
            cnv_type = x[COL_CNV]
            if cnv_type == "duplication" and "dup" not in keep_types:
                continue
            if cnv_type == "deletion" and "del" not in keep_types:
                continue
            try:
                dhfc = float(x[COL_DHFC])
                dhbfc = float(x[COL_DHBFC])
                dhffc = float(x[COL_DHFFC])
            except (ValueError, IndexError):
                n_bad += 1
                continue
            if not passes(cnv_type, dhfc, dhbfc, dhffc, thr, mode):
                continue
            if exclude_mask is not None:
                try:
                    chrom = x[0]
                    start, end = int(x[1]), int(x[2])
                except (ValueError, IndexError):
                    n_bad += 1
                    continue
                if exclude_mask.overlap_fraction(chrom, start, end) >= exclude_min_overlap:
                    if cnv_type == "duplication":
                        n_mask_dup += 1
                    else:
                        n_mask_del += 1
                    continue
            fo.write(line)
            if cnv_type == "duplication":
                n_dup += 1
            else:
                n_del += 1
    return n_in, n_dup, n_del, n_bad, n_mask_dup, n_mask_del


def main():
    ap = argparse.ArgumentParser(
        description="Refilter per-sample CNV BEDs on duphold fold-change metrics.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--in-dir", default="res/filtered",
                    help="Directory of per-sample input BEDs")
    ap.add_argument("--out-dir", required=True,
                    help="Directory for filtered per-sample BEDs")
    ap.add_argument("--samples", nargs="*",
                    help="Sample names (without .bed); default: all *.bed in in-dir")
    ap.add_argument("--types", nargs="+", choices=["dup", "del"],
                    default=["dup", "del"],
                    help="CNV types to keep")
    ap.add_argument("--mode", choices=["all", "any"], default="all",
                    help="Combine multiple thresholds with AND (all) or OR (any)")
    ap.add_argument("--preset", choices=sorted(PRESETS),
                    help="Threshold preset; explicit flags override it")
    # DUP: keep when metric > threshold
    ap.add_argument("--dup-dhfc", type=float, dest="dup_dhfc",
                    help="DUP keep iff dhfc > this")
    ap.add_argument("--dup-dhbfc", type=float, dest="dup_dhbfc",
                    help="DUP keep iff dhbfc > this")
    ap.add_argument("--dup-dhffc", type=float, dest="dup_dhffc",
                    help="DUP keep iff dhffc > this")
    # DEL: keep when metric < threshold
    ap.add_argument("--del-dhfc", type=float, dest="del_dhfc",
                    help="DEL keep iff dhfc < this")
    ap.add_argument("--del-dhbfc", type=float, dest="del_dhbfc",
                    help="DEL keep iff dhbfc < this")
    ap.add_argument("--del-dhffc", type=float, dest="del_dhffc",
                    help="DEL keep iff dhffc < this")
    # Region-level exclude mask
    ap.add_argument("--exclude-bed", dest="exclude_bed", action="append",
                    metavar="BED",
                    help="BED of regions to exclude (0-based, half-open); "
                         "repeat to supply multiple BEDs (union is used)")
    ap.add_argument("--exclude-min-overlap", dest="exclude_min_overlap",
                    type=float, default=0.5,
                    help="Drop a call when at least this fraction of its length "
                         "overlaps the exclude BED(s)")
    args = ap.parse_args()

    in_dir = Path(args.in_dir)
    out_dir = Path(args.out_dir)
    if not in_dir.is_dir():
        ap.error(f"--in-dir not found: {in_dir}")
    out_dir.mkdir(parents=True, exist_ok=True)

    if not (0.0 < args.exclude_min_overlap <= 1.0):
        ap.error("--exclude-min-overlap must be > 0 and <= 1")

    exclude_mask = None
    if args.exclude_bed:
        for bed in args.exclude_bed:
            if not Path(bed).is_file():
                ap.error(f"--exclude-bed not found: {bed}")
        exclude_mask = ExcludeMask(args.exclude_bed)

    thr = build_thresholds(args)
    keep_types = set(args.types)

    if args.samples:
        sample_names = args.samples
    else:
        sample_names = sorted(p.stem for p in in_dir.glob("*.bed"))
    if not sample_names:
        ap.error(f"no input BEDs found in {in_dir}")

    print(f"[info] thresholds: {thr}", flush=True)
    print(f"[info] mode={args.mode} keep_types={sorted(keep_types)} "
          f"samples={len(sample_names)}", flush=True)
    if exclude_mask is not None:
        print(f"[info] exclude_beds={args.exclude_bed} "
              f"exclude_min_overlap={args.exclude_min_overlap} "
              f"mask_intervals={exclude_mask.n_intervals} "
              f"mask_chroms={exclude_mask.n_chroms}", flush=True)
    else:
        print("[info] no exclude bed supplied; mask step skipped", flush=True)

    log_rows = []
    tot_in = tot_dup = tot_del = tot_bad = 0
    tot_mask_dup = tot_mask_del = 0
    for i, s in enumerate(sample_names, 1):
        ip = in_dir / f"{s}.bed"
        if not ip.exists():
            print(f"[warn] missing {ip}", flush=True)
            continue
        op = out_dir / f"{s}.bed"
        n_in, n_dup, n_del, n_bad, n_mask_dup, n_mask_del = filter_one_bed(
            ip, op, thr, args.mode, keep_types,
            exclude_mask=exclude_mask,
            exclude_min_overlap=args.exclude_min_overlap)
        tot_in += n_in; tot_dup += n_dup; tot_del += n_del; tot_bad += n_bad
        tot_mask_dup += n_mask_dup; tot_mask_del += n_mask_del
        log_rows.append((s, n_in, n_dup, n_del, n_dup + n_del, n_bad,
                         n_mask_dup, n_mask_del, n_mask_dup + n_mask_del))
        if i % 100 == 0 or i == len(sample_names):
            print(f"[info] filtered {i}/{len(sample_names)}", flush=True)

    # Reproducibility log: parameters + per-sample counts
    log_path = out_dir / "filter_log.tsv"
    with open(log_path, "w") as f:
        f.write("# filterCNV.py parameters: "
                + json.dumps({"in_dir": str(in_dir), "mode": args.mode,
                              "preset": args.preset, "types": sorted(keep_types),
                              "thresholds": thr,
                              "exclude_beds": args.exclude_bed or [],
                              "exclude_min_overlap": args.exclude_min_overlap})
                + "\n")
        f.write("sample\tn_in\tn_kept_dup\tn_kept_del\tn_kept_total\t"
                "n_dropped_unparsed\tn_masked_dup\tn_masked_del\tn_masked_total\n")
        for r in log_rows:
            f.write("\t".join(str(v) for v in r) + "\n")
        f.write("\t".join(["TOTAL", str(tot_in), str(tot_dup), str(tot_del),
                           str(tot_dup + tot_del), str(tot_bad),
                           str(tot_mask_dup), str(tot_mask_del),
                           str(tot_mask_dup + tot_mask_del)]) + "\n")

    print(f"[done] in={tot_in} kept_dup={tot_dup} kept_del={tot_del} "
          f"kept_total={tot_dup + tot_del} masked_dup={tot_mask_dup} "
          f"masked_del={tot_mask_del} masked_total={tot_mask_dup + tot_mask_del} "
          f"dropped_unparsed={tot_bad}", flush=True)
    print(f"[done] per-sample log -> {log_path}", flush=True)


if __name__ == "__main__":
    main()
