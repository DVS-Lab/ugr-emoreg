"""Read existing FSL output. No cluster probabilities are estimated from Z."""

from decimal import Decimal, InvalidOperation
import html
import math
import re

from images import mm, parse, valid


def extract_rows(data):
    """Return numeric rows from standard FSL cluster text or HTML."""
    text = data.decode("utf-8", "replace")
    if "<" in text:
        text = re.sub("(?i)</tr>|<br\\s*/?>", "\n", text)
        text = html.unescape(re.sub("<[^>]{1,250}>", " ", text))
    unit = None
    rows = []
    for line in text.splitlines():
        if len(line) > 8192:
            continue
        if re.search(r"(?i)Voxels\s+P\s+[-−]log10\(P\)\s+Z-MAX\b", line):
            unit = "mm" if "(mm)" in line else "voxels" if "(vox" in line else "unspecified"
            continue
        fields = line.split()
        if not unit or len(fields) < 8:
            continue
        try:
            index, k = map(int, fields[:2])
            p = Decimal(fields[2])
            logp, z, x, y, w = map(float, fields[3:8])
            if (
                not p.is_finite()
                or not 0 < p <= 1
                or not all(math.isfinite(v) for v in (logp, z, x, y, w))
            ):
                continue
            if index <= 0 or k <= 0 or len(fields[2]) > 32 or abs(p.as_tuple().exponent) > 100:
                continue
        except (InvalidOperation, ValueError):
            continue
        rows.append(dict(k=k, p=str(p), neglogp=logp, z=z, position=[x, y, w], unit=unit))
    return rows


def compare(row, ref):
    """Use both the reported extent and the reported local maximum."""
    if row["unit"] == "unspecified":
        return "unknown units"
    pos = row["position"]
    if row["unit"] == "voxels":
        pos = mm(ref["grid"]["affine"], pos)
    if row["k"] != ref["nonzero"]:
        return "extent differs"
    if (
        max(abs(a - b) for a, b in zip(pos, ref["MNI"])) > 0.11
        or abs(row["z"] - ref["maximum"]) > 0.011
    ):
        return "peak differs"
    return "match"


def stored_probability(data, ref, rows):
    """Local diagnostic only. Return a uniform stored statistic and possible scales."""
    decoded = parse(data)
    if not decoded:
        return None
    values, grid = decoded
    if not valid(grid, ref["grid"]):
        return None
    vals = [values[i] for i in ref["support"]]
    if not all(math.isfinite(t) for t in vals) or max(vals) - min(vals) > 1e-7 or vals[0] == 0:
        return None
    value = vals[0]
    possible = {"P": value}
    if -40 < value < 40:
        possible.update({"log10(P)": 10**value, "-log10(P)": 10 ** (-value)})
    printed = [Decimal(r["p"]) for r in rows]
    options = {
        key: p
        for key, p in possible.items()
        if 0 < p <= 1
        and any(abs(p - float(q)) <= 0.51 * 10 ** q.as_tuple().exponent for q in printed)
    }
    return {"stored": value, "interpretations_consistent_with_display": options}
