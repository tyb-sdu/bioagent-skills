"""Read the CSV and TSV inputs shared by table workflows."""

import csv
from io import StringIO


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
