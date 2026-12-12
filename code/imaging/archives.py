"""Read existing FEAT groups from local ZIP and TAR archives without extraction.

For trusted project archives. Memory scales with relevant header counts and
the ZIP central directory. Read each payload on demand, up to 8 MiB. Seeking
backwards in compressed TAR files may require decompression again.
"""

import os
import posixpath
import re
import stat
import tarfile
import zipfile
from collections import defaultdict
from contextlib import ExitStack

_LIMIT = 8 * 1024 * 1024
_PARENT = frozenset(
    (
        "design.mat",
        "design.con",
        "design.grp",
        "design.fsf",
        "sublist_L3.txt",
        "sublist.txt",
        "subject_list.txt",
    )
)


def _open_regular(path, flags):
    """Refuse archive symlinks and non-regular files, including FIFOs."""
    if not stat.S_ISREG(os.lstat(path).st_mode):
        raise OSError
    fd = os.open(path, flags | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0))
    if not stat.S_ISREG(os.fstat(fd).st_mode):
        os.close(fd)
        raise OSError
    return fd


def _entries(archive):
    """Yield name, metadata, uncompressed size and eligibility of each file."""
    if isinstance(archive, zipfile.ZipFile):
        for item in archive.infolist():
            # Use the original name. ZipInfo truncates filename at a NUL.
            if item.orig_filename.endswith("/"):
                continue
            mode = stat.S_IFMT(item.external_attr >> 16)
            # Skip links, special files, encryption and patched data.
            ok = (
                mode in (0, stat.S_IFREG)
                and not item.flag_bits & 0x61
                and item.compress_type
                in (zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED, zipfile.ZIP_BZIP2, zipfile.ZIP_LZMA)
            )
            yield item.orig_filename, item, item.file_size, ok
    else:
        while True:
            item = archive.next()
            if item is None:
                break
            # TarFile caches every header by default. We use TarInfo directly
            # and never need its name lookup or link resolution.
            archive.members.clear()
            if not item.isdir():
                ok = item.type in (tarfile.REGTYPE, tarfile.AREGTYPE) and not item.issparse()
                yield item.name, item, item.size, ok


def _index(archive, classify, issue):
    entries = {}
    for raw, item, size, ok in _entries(archive):
        if (
            raw.startswith("/")
            or ".." in raw.split("/")
            or re.search(r"[\\\x00-\x1f]|(?:^|/)[a-zA-Z]:", raw)
        ):
            issue("unsafe_member")
            continue
        name = posixpath.normpath(raw)
        if name == "." or not classify(name):
            continue
        # Exclude every copy of a repeated name, including ./ aliases. A
        # second entry must never silently replace or validate the first.
        if name in entries:
            issue("duplicate_member")
        elif not ok or size < 0:
            issue("unsupported_member")
        elif size > _LIMIT:
            issue("large_member")
        else:
            entries[name] = (item, size)
            continue
        entries[name] = None
    return entries


def scan_archive(path, classify, owner, inspect, issue):
    """Call inspect(group, relative_names, read) while the archive is open.

    read returns bytes or None. It permits only named group members and
    immediate parent design files for a .gfeat/copeN.feat group. Diagnostics
    passed to issue are counters without member names or exception messages.
    """
    with ExitStack() as stack:
        try:
            source = stack.enter_context(open(path, "rb", opener=_open_regular))
            if path.suffix.lower() == ".zip":
                archive = stack.enter_context(zipfile.ZipFile(source))
                fetch = archive.open
            else:
                archive = stack.enter_context(tarfile.open(fileobj=source, mode="r:*"))
                fetch = archive.extractfile
            entries = _index(archive, classify, issue)
        except Exception:
            issue("archive_read_error")
            return

        groups = defaultdict(dict)
        for name, record in entries.items():
            if record is not None:
                base = owner(name)
                groups[base][posixpath.relpath(name, base or ".")] = name

        for base, local in groups.items():
            parent, leaf = posixpath.split(base)
            allowed = local.copy()
            if parent.lower().endswith(".gfeat") and re.fullmatch(r"cope\d+\.feat", leaf, re.I):
                allowed.update(("../" + k, posixpath.join(parent, k)) for k in _PARENT)

            def read(relative_name, lookup=allowed):
                name = lookup.get(relative_name)
                record = entries.get(name)
                if record is None:
                    return None
                item, size = record
                try:
                    with fetch(item) as stream:
                        data = stream.read(size + 1)
                    if len(data) == size:
                        return data
                except Exception:
                    pass
                entries[name] = None
                issue("member_read_error")
                return None

            inspect(str(path) + "!/" + base, list(local), read)
