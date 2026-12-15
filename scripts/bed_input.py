"""Bounded reads of genomic BED coordinates and their gzip containers."""

from contextlib import closing
import re

if __package__:
    from .table_input import decoded_lines
else:
    from table_input import decoded_lines


CONTIG = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,127}")
COORDINATE = re.compile(r"[0-9]{1,9}")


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
