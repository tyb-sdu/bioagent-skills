"""Bounded reads from the fixed sources used by public-data workflows."""

import json
from http.client import HTTPException
import time
from urllib.error import HTTPError, URLError
from urllib.request import HTTPRedirectHandler, Request, build_opener


class SourceError(ValueError):
    pass


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


def download(url, limit):
    deadline = time.monotonic() + 140
    request = Request(url, headers={"User-Agent": "BioAgent-Skills/0.25 (public reference data)"})
    try:
        with build_opener(NoRedirect()).open(request, timeout=25) as response:
            header = response.headers.get("Content-Length", "")
            size = int(header) if len(header) < 16 and header.isascii() and header.isdecimal() else None
            if size is not None and size > limit:
                raise SourceError("公开来源文件超过当前工作流的大小限制。")
            data = bytearray()
            while len(data) <= limit:
                if time.monotonic() > deadline:
                    raise SourceError("公开来源下载超时，请另建任务重试。")
                block = response.read1(min(65536, limit + 1 - len(data)))
                if not block:
                    if size is not None and len(data) != size:
                        raise SourceError("公开来源下载不完整，请另建任务重试。")
                    return bytes(data)
                data.extend(block)
    except HTTPError as error:
        if error.code == 404:
            raise SourceError("公开文件不存在。请核对数据编号、平台或来源版本。") from error
        raise SourceError(f"公开来源返回 HTTP {error.code}。") from error
    except (URLError, OSError, HTTPException) as error:
        raise SourceError("暂时无法读取公开来源，请另建任务重试。") from error
    raise SourceError("公开来源文件超过当前工作流的大小限制。")


def write_record(directory, record):
    (directory / "run.json").write_text(json.dumps(record, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
