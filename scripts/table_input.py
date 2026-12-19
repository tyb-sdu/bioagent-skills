"""Read bounded plain or gzip-compressed text and delimited tables."""

from contextlib import closing, contextmanager, nullcontext
import csv
import gzip
from io import BytesIO, StringIO
from itertools import chain
from zlib import error as ZlibError


MAX_LINE_BYTES = 128 * 1024
GZIP_MAGIC = b"\x1f\x8b"


def decoded_lines(raw, label, limit, *, error):
    """Yield bounded UTF-8 lines from plain text or gzip, with physical line numbers."""
    with BytesIO(raw) as source:
        yield from decoded_stream_lines(source, label, limit, error=error)


def decoded_stream_lines(source, label, limit, *, error):
    """Yield bounded decoded lines from an open, seekable binary stream."""
    signature = source.read(2)
    source.seek(0)
    stream = gzip.GzipFile(fileobj=source, mode="rb") if signature == GZIP_MAGIC else nullcontext(source)
    try:
        consumed = 0
        with stream as reader:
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


@contextmanager
def streamed_table(raw, label, upload_limit, expanded_limit, *, error):
    """Read a UTF-8 header and expose a bounded CSV/TSV reader through its lifetime."""
    if not isinstance(raw, bytes) or not 0 < len(raw) <= upload_limit:
        raise error(f"{label}须非空且不超过 {upload_limit / (1024 * 1024):g} MiB。")
    with closing(decoded_lines(raw, label, expanded_limit, error=error)) as lines:
        first = next(((number, line) for number, line in lines if line.strip() and not line.startswith("##")), None)
        if first is None:
            raise error(f"{label}没有表头。")
        first_line, header_line = first
        delimiter = "\t" if "\t" in header_line else ","
        reader = csv.reader(chain((header_line,), (line + "\n" for _, line in lines)), delimiter=delimiter, strict=True)
        try:
            header = [cell.strip().lower().removeprefix("#") for cell in next(reader)]
            yield header, reader, first_line
        except csv.Error as exc:
            raise error("请使用结构有效的 UTF-8 CSV 或 TSV。") from exc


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
