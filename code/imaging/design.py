"""Read-only checks for the 138-input model-3 C12 group designs.

check_design(read, model) expects read(name) -> bytes or None, anchored to a
candidate cope1.feat directory. Allow ../ reads only inside its containing
.gfeat. A complete local design.mat and design.con take precedence. If both
are absent, a complete pair at the .gfeat level can be checked against that
level's populated design.fsf. The result states the source of the pair.
A match establishes agreement with the reference design. The images, logs
and cluster reports need separate checks to establish the origin of a result.

All reference hashes come from the three public FSL templates under:
https://github.com/DVS-Lab/rf1-norms/tree/1859745f1dd65a6450a62b3c4c7ff2a49425753c/templates/hpc_templates

For a byte-for-byte copy of that directory, the following Python snippet
checks the Git blob IDs and recomputes the ordered SHA-256 digests:

    for model, (filename, _) in PUBLIC_TEMPLATES.items():
        with open(filename, "rb") as source:
            assert verify_public_template(model, source.read())

Digest inputs are UTF-8, one entry per row in feat_files order, separated
by LF without a trailing LF. Input paths use the subject number, a vertical
bar and the suffix below the subject directory after C12 substitutions.
Each EV is normalized separately to integer millionths. Numeric variants
allow the precision of FSL scientific-notation output. Only aggregate
digests and field names are retained. This module does not execute Tcl,
open external files or contact any service.
"""

import hashlib
import math
import re
import struct

# Values are (public source filename, Git blob ID) at the pinned commit above.
PUBLIC_TEMPLATES = {
    "dlPFC": (
        "L3_task-ugr_model-3_type-act_group-AlphaDiff-ExtBet-Int-wCovars_n138_flame1.fsf",
        "f6137bc07cd47ec88a4849b052d5ec4579abe435",
    ),
    "OFC": (
        "L3_task-ugr_model-3_type-ppi_group-AlphaDiff-wCovars_n138_flame1.fsf",
        "9f315989daa0322a746007d2b8976eed73d3064d",
    ),
    "dmPFC": (
        "L3_task-ugr_model-3_type-ppi_group-AlphaDiff-ExtWor-Int-wCovars_n138_flame1.fsf",
        "6ec3c65eb6ad44ca18e1bed924ec9bdebd718e75",
    ),
}

_ORDER = "e9f5804f49e0cb8d39a641db99defb7d1138a625e9701b864495cad3a811051c"
_INPUTS = {
    "act": "4889d2dabd7f2f86a89ae457fc59ff047c087f60d9d86df2f6dd2395a0e3cb81",
    "ppi": "8619a303fefc19389fca0c74a1be70852c8afb559539f88202c3924f709d3502",
}
# Per EV: signed integer millionths (six decimal digits in original FSFs).
# First digest = original. Additional digests allow printing the original
# column as %.6e in double or single precision in the fitted VEST file.
_COLUMNS = {
    "Ones": ["6bfe438cf0f170f6039e0b8d3a1a8fda375d1987a6302ce964170c9c9da91c51"],
    "Age": [
        "0520c2aa71773b2cdc6406d253f2fd5ae761e246609443f7bf83f655a8c7c6df",
        "3500df47de3d5fde8b2e7116c1d99841f0807d4ad420b5b814b3cf11ae62221c",
    ],
    "Female": ["adada4f5ce5bef6ccfd7256dccfc57e799c31086d52c632599b2102e69b5934b"],
    "Male": ["6c30105a843e523e03428f1f791f7bd00920f9e1097c2805bc2ad142732733db"],
    "Fd_mean": ["9fa209f7ffe49708534907f42b7df002e22b4d63d46cd6ff266b89e39103862c"],
    "Tsnr": [
        "2b38cc8dee2372b624f25ede0fdbcea1e51030ae0bb6b4533353668798b66b48",
        "161edab5856f24101f873a23a41a488a6ec779bd9bf39fcc3b5b20108a75e787",
        "faaed30cb0798231dbc2a686509ecfddc73ab8325478122dcb16c6b21e55c192",
    ],
    "Alpha_Diff": [
        "8708c6732ccb7213ae2683f1759b4ff2b82b80d4d90f7b4e9e01fd420644df39",
        "0746b1f9c4edfbb5d5a2f431e593a6e8fc5c96ad4a4b19e24a10e7b1e5356d44",
        "2c79b172253b88f1cd7f75c730a2b063c1173fae1dc64acd9d9dc836a88d86a2",
    ],
    "ExtBet": ["a5e54b7c8eda59eb8b88b480117637e2e15ecd5320a98816847cf131075b499a"],
    "AlphaDiff*ExtBet": [
        "4ff967ffba2e74f5e0e1566c855da04e05779a9b9a7edf0fe50e0e2bf40cf808",
        "4a60a7947a72840e3696407532780a83058b3acffd22bab5813d3e4895a3930b",
        "1f97826543d6a263a3e8a4e07334d810a8323373f7ef2a8188f65321a6bbf42f",
    ],
    "ExtWor": ["ddfac5899589df2a205d80e6e362605f1040126d3427a8d40e5072a4aa0997d3"],
    "AlphaDiff*ExtWor": [
        "b1db52059c47c43099ed56cce088883019b9dc12a20c442ec57784198f6c9209",
        "dab10f4eb5c6bd58301948ee374fa580e6c5b4a630bf0c4f4cc7bd8059128561",
    ],
}
_BASE = ("Ones", "Age", "Female", "Male", "Fd_mean", "Tsnr", "Alpha_Diff")
_MODELS = {
    "dlPFC": _BASE + ("ExtBet", "AlphaDiff*ExtBet"),
    "dmPFC": _BASE + ("ExtWor", "AlphaDiff*ExtWor"),
    "OFC": _BASE,
}
_N = 138


def _digest(items):
    return hashlib.sha256("\n".join(items).encode("utf-8")).hexdigest()


def _number(x):
    f = float(x)
    if not math.isfinite(f) or abs(f) > 1e8:
        raise ValueError
    return f


def _vest(text, width, nrows, contrast=False):
    """Parse FSL VEST headers and matrix, rejecting inconsistent dimensions."""
    header = {}
    data = []
    in_matrix = False
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if not in_matrix:
            if line == "/Matrix":
                in_matrix = True
                continue
            pair = line.split(None, 1)
            if not line.startswith("/") or pair[0] in header:
                raise ValueError
            header[pair[0]] = pair[1] if len(pair) == 2 else ""
        else:
            fields = line.split()
            if len(fields) != width or len(data) >= nrows:
                raise ValueError
            data.append(tuple(_number(x) for x in fields))
    rows_key = "/NumContrasts" if contrast else "/NumPoints"
    if len(data) != nrows or int(header[rows_key]) != nrows or int(header["/NumWaves"]) != width:
        raise ValueError
    return data, header


def _expected_contrast(width):
    return [
        tuple(sign if k == position else 0 for k in range(width))
        for position in (0, width - 1)
        for sign in (1, -1)
    ]


def _column_digest(col):
    return _digest(str(round(1e6 * x)) for x in col)


def _compare_evs(data, names, fsf=False):
    if len(data) != _N or any(len(r) != len(names) for r in data):
        raise ValueError
    wrong = []
    rounded = False
    for name, col in zip(names, zip(*data)):
        key = _column_digest(col)
        accepted = _COLUMNS[name]
        if key != accepted[0]:
            if fsf or key not in accepted:
                wrong.append(name)
            else:
                rounded = True
    return wrong, rounded


def _parse_fsf(text):
    """Read literal assignments only. Never run an FSF."""
    values = {}
    inputs = {}
    for line in text.splitlines():
        m = re.match(r"^\s*set\s+(fmri|feat_files)\(([^)]+)\)\s+(.+?)\s*$", line)
        if not m:
            continue
        which, key, val = m.groups()
        target = values if which == "fmri" else inputs
        if target is inputs:
            key = int(key)
        if val.startswith('"') and val.endswith('"'):
            val = val[1:-1]
        if key in target and target[key] != val:
            raise ValueError
        target[key] = val
    return values, inputs


def _canon(value):
    return re.sub("[^a-z0-9]", "", value.lower())


def _match_paths(entries, kind):
    """Ignore site-specific prefixes, preserve order, run, model, seed and cope."""
    if set(entries) != set(range(1, _N + 1)):
        return False, False
    ids, paths = [], []
    for i in range(1, _N + 1):
        path = entries[i]
        m = re.search(r"(?:^|/)sub-([0-9]+)/([^\r\n]+)$", path)
        if not m:
            return False, False
        sub, suffix = m.groups()
        if suffix.endswith(".nii"):
            suffix += ".gz"
        elif re.search(r"/stats/cope[0-9]+$", suffix):
            suffix += ".nii.gz"
        ids.append(sub)
        paths.append(sub + "|" + suffix)
    return _digest(ids) == _ORDER, _digest(paths) == _INPUTS[kind]


def verify_public_template(model, raw_bytes):
    """Verify pinned bytes and all reference hashes used for a model, offline."""
    if model not in PUBLIC_TEMPLATES or not isinstance(raw_bytes, bytes):
        return False
    header = ("blob %d" % len(raw_bytes)).encode("ascii") + bytes([0])
    git_blob = hashlib.sha1(header + raw_bytes, usedforsecurity=False).hexdigest()
    if git_blob != PUBLIC_TEMPLATES[model][1]:
        return False

    # Template placeholders are expanded only here. Unfilled templates are
    # never accepted as evidence of a fitted design by check_design.
    fields, inputs = _parse_fsf(raw_bytes.decode("utf-8-sig"))
    kind = "act" if model == "dlPFC" else "ppi"
    paths = {
        i: p.replace("REPLACEME", kind).replace("ROI", "amygdala").replace("COPENUM", "12")
        for i, p in inputs.items()
    }
    if not all(_match_paths(paths, kind)):
        return False

    def f32(x):
        return struct.unpack("<f", struct.pack("<f", x))[0]

    names = _MODELS[model]
    for j, name in enumerate(names, 1):
        if fields["evtitle%d" % j] != name:
            return False
        col = [_number(fields["evg%d.%d" % (i, j)]) for i in range(1, _N + 1)]
        variants = [
            _column_digest(col),
            _column_digest(float(format(x, ".6e")) for x in col),
            _column_digest(float(format(f32(x), ".6e")) for x in col),
        ]
        if list(dict.fromkeys(variants)) != _COLUMNS[name]:
            return False
    contrasts = [
        tuple(_number(fields["con_real%d.%d" % (i, j)]) for j in range(1, len(names) + 1))
        for i in range(1, 5)
    ]
    return contrasts == _expected_contrast(len(names))


def _subject_list(text):
    ids = []
    for line in text.splitlines():
        line = line.split("#", 1)[0].strip()
        if not line or _canon(line) in ("subid", "participantid", "subjectid"):
            continue
        for token in re.split(r"[,\s]+", line):
            m = re.fullmatch(r"(?:sub-)?([0-9]+)", token)
            if not m:
                raise ValueError
            ids.append(m.group(1))
    return _digest(ids) == _ORDER


def check_design(read, model):
    """Return aggregate validation findings. Only status == 'match' passes."""
    if model not in _MODELS:
        raise ValueError("Unknown model")
    names = _MODELS[model]
    kind = "act" if model == "dlPFC" else "ppi"
    width = len(names)
    expected_con = _expected_contrast(width)
    target = _canon(names[-1] + "_pos")
    states = {}
    issues = []
    incomplete = []
    parsed_fsf = []
    rounded = False

    def mark(key, ok, message):
        if not ok:
            states[key] = "mismatch"
            issues.append(message)
        else:
            states.setdefault(key, "match")

    def get(path):
        try:
            blob = read(path)
            if blob is None:
                return None
            if not isinstance(blob, bytes) or len(blob) > 2_000_000:
                raise ValueError
            return blob.decode("utf-8-sig")
        except (OSError, UnicodeError, ValueError, TypeError, KeyError):
            incomplete.append(path + " unreadable")
            return None

    # Never combine a matrix at one level with contrasts from another.
    # Retain readable partial evidence even if it cannot pass the check.
    vest_names = ("design.mat", "design.con", "design.grp")
    local = [get(name) for name in vest_names]
    parent_fsf = get("../design.fsf")
    fsfs = [("design.fsf", get("design.fsf")), ("../design.fsf", parent_fsf)]
    prefix = ""
    selected = local
    if local[0] is None and local[1] is None and parent_fsf is not None:
        parent = [get("../" + name) for name in vest_names]
        if parent[0] is not None or parent[1] is not None:
            prefix = "../"
            selected = parent
    source = (
        ("parent" if prefix else "local")
        if any(text is not None for text in selected[:2])
        else "absent"
    )
    checks = [
        (prefix + "design.mat", "matrix", width, _N, selected[0]),
        (prefix + "design.con", "contrast", width, 4, selected[1]),
        (prefix + "design.grp", "group", 1, _N, selected[2]),
    ]
    if prefix and local[2] is not None:
        checks.append(("design.grp", "group", 1, _N, local[2]))
    for path, key, w, nr, text in checks:
        if text is None:
            if key != "group":
                incomplete.append(path + " missing")
            continue
        try:
            matrix, header = _vest(text, w, nr, key == "contrast")
            if key == "matrix":
                wrong, rounded = _compare_evs(matrix, names)
                mark(key, not wrong, path + " EV differences: " + ", ".join(wrong))
            elif key == "contrast":
                mark(
                    key, matrix == expected_con, path + " differs from the four reference contrasts"
                )
                label = header.get("/ContrastName3", "")
                if label:
                    mark(key, _canon(label) == target, path + " contrast 3 name differs")
            else:
                mark(key, all(r == (1,) for r in matrix), path + " variance group differs")
        except (ValueError, KeyError, OverflowError):
            mark(key, False, path + " malformed or wrong dimensions")

    for path, text in fsfs:
        if text is None:
            continue
        try:
            start_issues = len(issues)
            fields, inputs = _parse_fsf(text)
            if not fields:
                raise ValueError
            ids_ok, paths_ok = _match_paths(inputs, kind)
            mark("subjects", ids_ok, path + " subject count or order differs")
            mark("inputs", paths_ok, path + " ordered C12 inputs differ from template")
            fixed = {
                "level": 2,
                "multiple": _N,
                "npts": _N,
                "inputtype": 2,
                "evs_real": width,
                "ncon_real": 4,
                "mixed_yn": 2,
                "robust_yn": 1,
                "level2orth": 0,
                "thresh": 3,
                "prob_thresh": 0.05,
                "z_thresh": 3.1,
            }
            different = [
                k for k, exp in fixed.items() if k not in fields or _number(fields[k]) != exp
            ]
            if any(
                _number(v) != 0
                for k, v in fields.items()
                if re.fullmatch(r"ortho[0-9]+[.][0-9]+", k)
            ):
                different.append("orthogonalization")
            mark(
                "settings",
                not different,
                path + " settings differ or absent: " + ", ".join(different),
            )
            mark(
                "group",
                all(_number(fields["groupmem.%d" % i]) == 1 for i in range(1, _N + 1)),
                path + " variance groups differ",
            )
            titles = [_canon(fields["evtitle%d" % j]) for j in range(1, width + 1)]
            mark("fsf", titles == [_canon(n) for n in names], path + " EV titles differ")
            fsf_ev = [
                [_number(fields["evg%d.%d" % (i, j)]) for j in range(1, width + 1)]
                for i in range(1, _N + 1)
            ]
            wrong, _ = _compare_evs(fsf_ev, names, fsf=True)
            mark("fsf", not wrong, path + " EV differences: " + ", ".join(wrong))
            fsf_con = [
                tuple(_number(fields["con_real%d.%d" % (i, j)]) for j in range(1, width + 1))
                for i in range(1, 5)
            ]
            mark(
                "fsf",
                fsf_con == expected_con and _canon(fields["conname_real.3"]) == target,
                path + " contrast definitions differ",
            )
            if len(issues) != start_issues:
                states["fsf"] = "mismatch"
            parsed_fsf.append(path)
        except (ValueError, KeyError, OverflowError):
            mark("fsf", False, path + " incomplete or malformed")
    if not parsed_fsf and "fsf" not in states:
        incomplete.append("No design.fsf with model settings and ordered inputs")
    for prefix in ("", "../"):
        for name in ("sublist_L3.txt", "sublist.txt", "subject_list.txt"):
            path = prefix + name
            text = get(path)
            if text is None:
                continue
            try:
                mark("sublist", _subject_list(text), path + " ordered list differs")
            except ValueError:
                mark("sublist", False, path + " malformed")

    status = "mismatch" if issues else ("incomplete" if incomplete else "match")
    answer = {
        "status": status,
        "issues": issues + incomplete,
        "vest_source": source,
        "fsf_files": parsed_fsf,
        "contrast3_target": names[-1] + " positive",
    }
    for key in ("matrix", "contrast", "fsf", "subjects", "inputs", "settings", "group", "sublist"):
        answer[key] = states.get(key, "absent")
    if states.get("matrix") == "match":
        answer["matrix_precision"] = "VEST rounded" if rounded else "template 6 decimals"
    return answer
