"""Read bounded plain or gzip-compressed text and delimited tables."""

from contextlib import nullcontext
import csv
import gzip
from io import BytesIO, StringIO
from zlib import error as ZlibError


MAX_LINE_BYTES = 128 * 1024
GZIP_MAGIC = b"\x1f\x8b"


def decoded_lines(raw, label, limit, *, error):
    """Yield bounded UTF-8 lines from plain text or gzip, with physical line numbers."""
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


def delimited_rows(raw, limit, *, error):
    if not isinstance(raw, bytes) or not 0 < len(raw) <= limit:
        raise error(f"输入表须非空且不超过 {limit:,} 字节。")
    try:
        stream = StringIO(raw.decode("utf-8-sig"), newline="")
        delimiter = "\t" if "\t" in stream.readline() else ","
        stream.seek(0)
        yield from csv.reader(stream, delimiter=delimiter, strict=True)
    except (UnicodeError, csv.Error) as exc:
        raise error("请使用结构有效的 UTF-8 CSV 或 TSV。") from exc
