"""Small read-only NIfTI-1 reader for the 3D FEAT outputs in this study.
No FSL commands, resampling, statistical tests, or participant data required.
"""

import gzip, io, hashlib, math, struct, array, sys


def sha(b):
    return hashlib.sha256(b).hexdigest()


def parse(data):
    if data[:2] == b"\x1f\x8b":
        data = gzip.GzipFile(fileobj=io.BytesIO(data)).read(8 * 1024 * 1024 + 1)
    if len(data) < 352 or data[344:347] != b"n+1":
        raise ValueError("not NIfTI-1")
    order = "<" if struct.unpack_from("<i", data)[0] == 348 else ">"

    def get(fmt, pos):
        return struct.unpack_from(order + fmt, data, pos)

    dim = get("8h", 40)
    if (
        get("i", 0)[0] != 348
        or dim[0] < 3
        or dim[0] > 7
        or any(k != 1 for k in dim[4 : dim[0] + 1])
    ):
        return None
    nx, ny, nz = dim[1:4]
    if (nx, ny, nz) != (57, 70, 54):
        return None
    dt = get("h", 70)[0]
    typ = {2: "B", 4: "h", 8: "i", 16: "f", 64: "d", 256: "b", 512: "H", 768: "I"}[dt]
    vox = int(get("f", 108)[0])
    if vox < 352:
        raise ValueError("offset")
    sc, inter = get("2f", 112)
    if not sc or not math.isfinite(sc):
        sc, inter = 1, 0
    v = array.array(typ)
    v.frombytes(data[vox : vox + nx * ny * nz * v.itemsize])
    if len(v) != nx * ny * nz:
        raise ValueError("short data")
    if (sys.byteorder == "little") != (order == "<"):
        v.byteswap()
    if sc != 1 or inter:
        v = array.array("d", (x * sc + inter for x in v))
    q, s = get("hh", 252)
    a = list(get("12f", 280)) if s > 0 else None
    qa = None
    if q > 0:
        fac, dx, dy, dz = get("4f", 76)
        if fac < 0:
            dz = -dz
        b, c, d, x, y, z = get("6f", 256)
        norm = b * b + c * c + d * d
        t = math.sqrt(max(0, 1 - norm))
        if 1 - norm < 1e-7:
            b, c, d = (k / math.sqrt(norm) for k in (b, c, d))
            t = 0
        qa = [
            (t * t + b * b - c * c - d * d) * dx,
            2 * (b * c - t * d) * dy,
            2 * (b * d + t * c) * dz,
            x,
            2 * (b * c + t * d) * dx,
            (t * t + c * c - b * b - d * d) * dy,
            2 * (c * d - t * b) * dz,
            y,
            2 * (b * d - t * c) * dx,
            2 * (c * d + t * b) * dy,
            (t * t + d * d - c * c - b * b) * dz,
            z,
        ]
    aff = a or qa
    if aff is None or not all(math.isfinite(x) for x in aff):
        raise ValueError("no affine")
    return (
        v,
        {
            "shape": [nx, ny, nz],
            "affine": aff,
            "units": data[123] & 7,
            "qform": q,
            "sform": s,
            "max_qs_diff": max(abs(x - y) for x, y in zip(qa, a)) if qa and a else None,
        },
    )


def digest(v):
    # Native NIfTI storage order, normalized signed zero, physical values as doubles.
    f = array.array("d", (x or 0.0 for x in v))
    if sys.byteorder != "little":
        f.byteswap()
    return sha(f.tobytes())


def xyz(i):
    return [i % 57, (i // 57) % 70, i // 3990]


def mm(a, ix):
    return [round(sum(a[k + j] * ix[j] for j in range(3)) + a[k + 3], 5) for k in [0, 4, 8]]


def delta(g, r):
    return max(abs(x - y) for x, y in zip(g["affine"], r["affine"]))


def valid(g, r):
    return delta(g, r) <= 1e-4 and g["units"] == r["units"] and (g["max_qs_diff"] or 0) <= 1e-4


def describe(v, g):
    peak = max(range(len(v)), key=v.__getitem__)
    return dict(
        nonzero=sum(bool(x) for x in v),
        maximum=v[peak],
        ijk=xyz(peak),
        MNI=mm(g["affine"], xyz(peak)),
    )


def reference(directory, ofc):
    """Rebuild the aggregate fingerprints using only the public maps."""

    def image(number):
        matches = list((directory / str(number)).glob("*.nii.gz"))
        flat = directory / (str(number) + ".nii.gz")
        if flat.is_file():
            matches.append(flat)
        if len(matches) != 1:
            raise ValueError("Expected one image for NeuroVault " + str(number))
        return matches[0].read_bytes()

    result = {}
    for model, number, k in [("dlPFC", 1028049, 38), ("OFC", 1028051, 16), ("dmPFC", 1028053, 26)]:
        full = image(number)
        deposited = image(number + 1)
        threshold = ofc.read_bytes() if model == "OFC" else deposited
        a, g = parse(full)
        b, t = parse(threshold)
        mask, m = parse(deposited)
        support = [i for i, x in enumerate(b) if x]
        if not (
            g["units"] == 2
            and valid(g, g)
            and valid(m, g)
            and valid(t, g)
            and len(support) == k
            and all(a[i] == b[i] for i in support)
            and all(bool(x) == bool(y) for x, y in zip(mask, b))
        ):
            raise ValueError("Grid, support or Z values disagree for " + model)
        if model == "OFC" and set(mask) != {0, 1}:
            raise ValueError("Expected binary OFC mask")
        result[model] = dict(
            full_NV=number,
            cluster_NV=number + 1,
            threshold_source="rf1-norms (see documentation)" if model == "OFC" else "NeuroVault",
            full=digest(a),
            threshold=digest(b),
            full_sha256=sha(full),
            threshold_sha256=sha(threshold),
            cluster_NV_sha256=sha(deposited),
            grid=g,
            support=support,
            **describe(b, t),
        )
    return result


if __name__ == "__main__":
    from argparse import ArgumentParser
    from pathlib import Path
    import json

    args = ArgumentParser(description="Verify the six public images and the OFC thresholded Z map.")
    args.add_argument("directory", type=Path)
    args.add_argument("ofc", type=Path)
    a = args.parse_args()
    print(json.dumps(reference(a.directory, a.ofc), allow_nan=False, indent=2))
