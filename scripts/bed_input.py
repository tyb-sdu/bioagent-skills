"""Bounded reads of genomic BED coordinates and their gzip containers."""

from contextlib import closing, nullcontext
import gzip
from io import BytesIO
import re
from zlib import error as ZlibError


MAX_LINE_BYTES = 128 * 1024
CONTIG = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,127}")
COORDINATE = re.compile(r"[0-9]{1,9}")
GZIP_MAGIC = b"\x1f\x8b"


def decoded_lines(raw, label, limit, *, error):
    source = BytesIO(raw)
    stream = gzip.GzipFile(fileobj=source, mode="rb") if raw.startswith(GZIP_MAGIC) else nullcontext(source)
    try:
        consumed = 0
        with source, stream as reader:
            lineno = 0
            while line := reader.readline(MAX_LINE_BYTES + 1):
                lineno += 1
                consumed += len(line)
                if consumed > limit or len(line) > MAX_LINE_BYTES:
                    raise error(f"{label}展开后超过大小限制，或单行超过 128 KiB。")
                encoding = "utf-8-sig" if lineno == 1 else "utf-8"
                yield lineno, line.decode(encoding).rstrip("\r\n")
    except (gzip.BadGzipFile, EOFError, ZlibError, UnicodeError) as exc:
        raise error(f"{label}须为 UTF-8 文本或有效的 gzip 压缩文件。") from exc


def bed_records(raw, label, expanded_limit, *, error):
    with closing(decoded_lines(raw, label, expanded_limit, error=error)) as lines:
        for lineno, line in lines:
            clean = line.strip()
            if not clean or clean.startswith("#") or clean.split(maxsplit=1)[0] in ("track", "browser"):
                continue
            fields = line.split("\t", 4) if "\t" in line else clean.split(maxsplit=4)
            if (len(fields) < 3 or not CONTIG.fullmatch(fields[0])
                    or any(not COORDINATE.fullmatch(field) for field in fields[1:3])):
                raise error(f"{label}第 {lineno} 行须提供染色体、非负起点和终点（坐标最多 9 位）。")
            start, end = map(int, fields[1:3])
            name = fields[3].strip() if len(fields) > 3 else ""
            yield lineno, fields[0], start, end, name
