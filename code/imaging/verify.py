"""Compare saved FSL C12 group outputs with public designs and maps.

Standard output contains one aggregate JSON object. Optional location diagnostics
go to standard error only. No files are changed. No FSL programs are invoked.
"""

import argparse
import collections
from decimal import Decimal
import gzip
import io
import json
import os
from pathlib import Path, PurePosixPath
import re
import sys

from archives import scan_archive
from clusters import compare, extract_rows, stored_probability
from design import check_design
from images import parse, digest, valid

ROOT = Path(__file__).resolve().parents[2]
MODELS = ("dlPFC", "OFC", "dmPFC")
REF = json.loads((ROOT / "results/imaging_reference.json").read_text())
MAX_BYTES = 8 * 1024**2
DESIGN = set(
    "design.mat design.con design.fsf design.grp sublist_L3.txt sublist.txt subject_list.txt".split()
)
SUBDIRS = {"stats", "log", "logs", "report", "reports", "cluster", "clusters"}
SKIP = {
    ".git",
    ".cache",
    "__pycache__",
    "node_modules",
    "site-packages",
    "anaconda3",
    "miniconda3",
    ".venv",
}
ARCHIVE = re.compile(r"(?i)\.(zip|tar|tgz|tbz2|txz|tar\.(gz|bz2|xz))$")
IMAGE = re.compile(
    r"(?i)(zstat[_-]?0?3(?!\d)|alphadiff.*c12|dlpfc|dmpfc|seed.amygdala.*ofc).*\.nii(?:\.gz)?$"
)
REPORT = re.compile(
    r"(?i)(?:clust|zstat0?3|pval|probab|flame1|alphadiff|dlpfc|poststat|report|feat.post|slurm).*\.(?:txt|html?|tsv|csv|out|log|o\d+)(?:\.gz)?$"
)
CANONICAL = re.compile(r"cluster_zstat3(?:_std)?\.txt(?:\.gz)?$", re.I)
# Discovery is opt-in and relative to supplied parent directories only.
STUDY = re.compile(
    r"(?i)(rf1[-_. ]?norms|emoreg|emo.reg|ultimatum|(?:^|[_ .-])ugr(?:$|[_ .-])|alphadiff|(?:^|[_ .-])L3[-_].*(?:n138|act.act|ppi.amygdala))"
)
CONTAINER = re.compile(
    r"(?i)(proj|derivativ|research|data|copy|bak|backup|snapshot|archive|old|historic|scratch|share|storage|work|hpc|nas|lab|fsl|[12]\d{3}|analysis|analyses|github|\.zfs)"
)
PAIR_FULL = re.compile(r"(?:stats/)?zstat3\.nii(?:\.gz)?$", re.I)
PAIR_CLUSTER = re.compile(r"thresh_zstat3\.nii(?:\.gz)?$", re.I)


def classify(name):
    filename = PurePosixPath(name).name
    if filename.startswith("._") or "__MACOSX/" in name:
        return None
    if filename in DESIGN:
        return "design"
    if IMAGE.search(filename):
        return "probability" if re.search("pval|logp|prob", filename, re.I) else "image"
    if filename.startswith("compiled_clusters_"):
        return None
    if REPORT.search(filename) or re.search(
        r"(?i)(?:^|/)logs?/.*(?:post|cluster|flame|feat)", name
    ):
        return "report"
    return None


def owner(name):
    parent = PurePosixPath(name).parent
    if parent.name.lower() in SUBDIRS:
        parent = parent.parent
    return str(parent) if str(parent) != "." else ""


def read_regular(base, name):
    """Allow a paired parent-level design only inside the enclosing group fit."""
    if name.startswith("../"):
        if not (
            base.parent.name.endswith(".gfeat")
            and re.fullmatch(r"cope\d+\.feat", base.name)
            and name[3:] in DESIGN
        ):
            return None
        base, name = base.parent, name[3:]
    target = base
    for component in PurePosixPath(name).parts:
        if component in ("/", ".."):
            raise ValueError("invalid path")
        target = target / component
        if target.is_symlink():
            raise ValueError("symlink")
    if not target.is_file():
        return None
    with target.open("rb") as f:
        return limited(f)


def limited(f):
    b = f.read(MAX_BYTES + 1)
    if len(b) > MAX_BYTES:
        raise ValueError("size limit")
    return b


def discover(parent, depth=6):
    """Find project trees below common storage and historical directory names."""
    if depth < 0:
        return
    try:
        entries = list(parent.iterdir())
    except OSError:
        issue("directory")
        return
    for p in entries:
        if p.name in SKIP or p.is_symlink():
            continue
        if STUDY.search(p.name) and (p.is_dir() or ARCHIVE.search(p.name)):
            yield p
        elif (
            depth
            and p.is_dir()
            and (CONTAINER.search(p.name) or parent.name in (".snapshot", "snapshot", ".snapshots"))
        ):
            yield from discover(p, depth - 1)


class Evidence:
    """Allow only fixed labels, booleans and matched group statistics in the result."""

    def __init__(self):
        self.full = self.cluster = self.design = self.pair = self.fit = False
        self.incomplete = False
        self.conflict = False
        self.rows = set()

    def add(self, design, images, tables, ref):
        self.full |= any(x == "full" for x in images.values())
        self.cluster |= any(x == "threshold" for x in images.values())
        self.design |= design["status"] == "match"
        pair = any(PAIR_FULL.fullmatch(k) and v == "full" for k, v in images.items()) and any(
            PAIR_CLUSTER.fullmatch(k) and v == "threshold" for k, v in images.items()
        )
        self.pair |= pair
        if not (pair and design["status"] == "match"):
            return
        self.fit = True
        if not tables:
            self.incomplete = True
        for rows in tables:
            if not rows:
                self.incomplete = True
            for row in rows:
                if compare(row, ref) != "match" or not 0 < float(row["p"]) <= 0.05:
                    self.conflict = True
                else:
                    self.rows.add(Decimal(row["p"]))

    def summary(self, model):
        if self.conflict or len(self.rows) > 1:
            status = "conflicting evidence"
        elif self.incomplete:
            status = "incomplete cluster reports"
        elif self.fit and len(self.rows) == 1:
            status = "consistent at reported precision"
        elif self.pair:
            status = "map pair without confirmed design"
        else:
            status = "no confirmed fitted pair"
        p = next(iter(self.rows)) if status == "consistent at reported precision" else None
        return dict(
            full_map_match=self.full,
            thresholded_map_match=self.cluster,
            design_match=self.design,
            paired_fit_match=self.fit,
            report_status=status,
            printed_cluster_p=float(p) if p is not None else None,
            bonferroni_from_printed_p=float(p * 4) if p is not None and model != "OFC" else None,
        )


def note(**info):
    if args.details:
        print(json.dumps(info, allow_nan=False), file=sys.stderr, flush=True)


def issue(reason):
    problems[reason] += 1


def inspect(folder, files, read):
    """Associate each table only with its own output directory."""
    images = {m: {} for m in MODELS}
    canonical = []
    reports = {}
    prob = []
    leads = []
    bad_report = False
    for name in files:
        kind = classify(name)
        if kind == "probability":
            prob.append(name)
            continue
        if kind not in ("image", "report"):
            continue
        try:
            raw = read(name)
            if not raw:
                raise ValueError("missing file")
            if kind == "image":
                parsed = parse(raw)
                if not parsed:
                    continue
                values, grid = parsed
                key = digest(values)
                for m in MODELS:
                    ref = REF[m]
                    for typ in ("full", "threshold"):
                        if key == ref[typ]:
                            images[m][name] = (
                                typ if valid(grid, ref["grid"]) else "geometry differs"
                            )
                continue
            if raw[:2] == b"\x1f\x8b":
                raw = limited(gzip.GzipFile(fileobj=io.BytesIO(raw)))
            if CANONICAL.fullmatch(name) or re.search(rb"z-max", raw, re.I):
                rows = extract_rows(raw)
                if CANONICAL.fullmatch(name):
                    canonical.append(rows)
                if rows or CANONICAL.fullmatch(name):
                    reports[name] = rows
            if re.search(
                rb"(?i)(cluster.{0,60}zstat3|zstat3.{0,60}cluster|(?:pval|probability|p\s*=).{0,20}[0-9.]+e-\d+)",
                raw,
            ):
                leads.append(name)
        except Exception as exc:
            issue(type(exc).__name__)
            if CANONICAL.fullmatch(name):
                bad_report = True
    if bad_report:
        canonical.append([])
    if leads:
        note(directory=folder, log_candidates=leads[:20])
    has_matrix = "design.mat" in files
    if has_matrix:
        try:
            has_matrix = bool(re.search(rb"/NumPoints\s+138\b", read("design.mat") or b""))
        except Exception as exc:
            issue(type(exc).__name__)
            has_matrix = False
    for model in MODELS:
        ref = REF[model]
        related = {
            name: [
                r for r in vals if r["k"] == ref["nonzero"] and abs(r["z"] - ref["maximum"]) < 0.12
            ]
            for name, vals in reports.items()
        }
        stored = {}
        if args.details:
            for name in prob:
                try:
                    result = stored_probability(
                        read(name), ref, [r for rs in canonical for r in rs]
                    )
                    if result:
                        stored[name] = result
                except Exception as exc:
                    issue(type(exc).__name__)
        if not (images[model] or has_matrix or any(related.values()) or stored):
            continue
        try:
            design = check_design(read, model)
        except Exception as exc:
            issue(type(exc).__name__)
            design = {"status": "incomplete"}
        evidence[model].add(design, images[model], canonical, ref)
        if images[model] or design.get("matrix") == "match" or any(related.values()) or stored:
            note(
                directory=folder,
                model=model,
                design=design,
                images=images[model],
                reports={n: rs[:12] for n, rs in reports.items()},
                stored_values=stored,
            )


def archive(path):
    if not args.archives:
        return
    try:
        if args.max_archive_gib and path.stat().st_size > args.max_archive_gib * 1024**3:
            issue("archive size limit")
            return
        scan_archive(path, classify, owner, inspect, issue)
    except Exception as exc:
        issue(type(exc).__name__)
        note(unreadable_archive=str(path))


def walk(root):
    if root.is_file() and ARCHIVE.search(root.name):
        archive(root)
        return
    if not root.is_dir():
        issue("missing root")
        return
    for folder, dirs, files in os.walk(
        root, followlinks=False, onerror=lambda exc: issue("directory")
    ):
        base = Path(folder)
        try:
            st = base.stat()
            key = (st.st_dev, st.st_ino)
            if key in seen:
                dirs[:] = []
                continue
            seen.add(key)
        except OSError:
            issue("directory")
            dirs[:] = []
            continue
        dirs[:] = [d for d in dirs if d not in SKIP and not (base / d).is_symlink()]
        if base == root or base.name.lower() not in SUBDIRS:
            names = [name for name in files if classify(name)]
            for sub in dirs:
                if sub.lower() not in SUBDIRS:
                    continue
                try:
                    names.extend(
                        sub + "/" + f for f in os.listdir(base / sub) if classify(sub + "/" + f)
                    )
                except OSError:
                    issue("directory")
            if names and ("design.mat" in names or any(n not in DESIGN for n in names)):
                inspect(folder, names, lambda name: read_regular(base, name))
        for f in files:
            if ARCHIVE.search(f) and not (base / f).is_symlink():
                archive(base / f)


def main():
    global args, problems, evidence, seen
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "roots", nargs="*", type=Path, help="Study directories or specific archive files"
    )
    ap.add_argument(
        "--under",
        action="append",
        type=Path,
        default=[],
        help="Discover study folders beneath this parent",
    )
    ap.add_argument("--archives", action="store_true", help="Read ZIP and TAR archives in memory")
    ap.add_argument(
        "--max-archive-gib",
        type=float,
        default=16,
        help="Compressed size limit per archive. Zero removes this limit.",
    )
    ap.add_argument(
        "--details",
        action="store_true",
        help="Private diagnostics on stderr, including paths. Keep outside Git.",
    )
    args = ap.parse_args()
    if args.max_archive_gib < 0:
        ap.error("Negative archive limit")
    problems = collections.Counter()
    evidence = {m: Evidence() for m in MODELS}
    seen = set()
    roots = set(args.roots)
    for parent in args.under:
        if parent.is_dir():
            roots.update(discover(parent.resolve()))
    roots = {p.resolve() for p in roots if p.resolve() != ROOT}
    if not roots:
        ap.error("No project directories found. Pass one or more explicit roots.")
    for p in sorted(roots, key=lambda p: (len(p.parts), str(p))):
        note(root=str(p))
        walk(p)
    note(directories=len(seen), issues=dict(problems))
    if not seen and not any(p.is_file() and ARCHIVE.search(p.name) for p in roots):
        ap.error("No readable roots")
    # No location, person, identifier, filename, free text or log value can enter this object.
    result = {
        "schema": 1,
        "read_or_limit_warnings": bool(problems),
        "models": {m: evidence[m].summary(m) for m in MODELS},
    }
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
