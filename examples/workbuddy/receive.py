"""WorkBuddy stdio receiver. Run with Python -I -B; no BioAgent installation on the desktop."""
from __future__ import annotations

import argparse
import base64
import hashlib
import json
import os
from pathlib import Path
import queue
import re
import stat
import subprocess
import sys
import tempfile
import threading
import time
import uuid

PART = "read_teaching_artifact"
SUBMIT = "submit_teaching_analysis"
GET = "get_job"
ACTIVE = ("queued", "running")
JOB = re.compile(r"[0-9a-f]{32}")
NAME = re.compile(r"[a-z0-9][a-z0-9.-]{0,90}\.(?:zip|png|csv|tsv|json|bed|narrowpeak|bam|bai|gz|tbi|sdf|pdf|svg)")
RESERVED = re.compile(r"(?:con|prn|aux|nul|com[0-9]|lpt[0-9])\..*")
BLOCK = 192 * 1024
MAX_BYTES = 128 * 1024**2
HINT = ("Run only the requested demo. Poll get_job with the same job_id until it finishes. "
        "Completed jobs deliver files automatically. Show the returned Markdown links for the report, "
        "plots and ZIPs in the final answer. Never ask for SSH, a password, or a web tunnel. "
        "If delivery fails retry get_job, never resubmit to download.")
LABELS = {"report.html": "分析报告", "figures.zip": "可编辑图包", "plot.png": "结果图",
          "hsp90-case.zip": "完整结果包", "run.json": "运行记录",
          "docking-benchmark.zip": "重对接完整结果包", "benchmark.csv": "四结构对照表"}


class DeliveryError(Exception):
    pass


def check(condition):
    if not condition:
        raise DeliveryError("File transfer rejected")


def real_entry(path: Path):
    attrs = path.lstat()
    check(not stat.S_ISLNK(attrs.st_mode) and not (getattr(attrs, "st_file_attributes", 0) & 0x400))
    return attrs


def safe_directory(path: Path):
    path.mkdir(mode=0o700, exist_ok=True)
    check(stat.S_ISDIR(real_entry(path).st_mode))
    return path


def checksum(path: Path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for buf in iter(lambda: f.read(256 * 1024), b""):
            h.update(buf)
    return h.hexdigest()


def collect(record, root, fetch):
    """Publish only complete, verified files; never unpack archives or replace existing user files."""
    job = record["id"]
    check(JOB.fullmatch(job) and record["status"] == "completed" and record["plan"]["input_mode"] == "demo")
    names = [item["name"] for item in record["artifacts"]]
    if record.get("figure_package"):
        names.append(record["figure_package"]["name"])
    check(0 < len(names) <= 32 and len(names) == len(set(names)))
    for name in names:
        check((name == "report.html" or NAME.fullmatch(name)) and ".." not in name and not RESERVED.fullmatch(name))
    safe_directory(root)
    folder = safe_directory(root / job)
    budget = MAX_BYTES
    paths = []
    for name in names:
        target = folder / name
        first = fetch(job, name, 0)
        size, digest = first["size"], first["sha256"]
        check(type(size) is int and 0 <= size <= min(budget, 64 * 1024**2))
        check(re.fullmatch("[0-9a-f]{64}", digest))
        budget -= size
        check((first["id"], first["name"], first["offset"]) == (job, name, 0))
        if os.path.lexists(target):
            attrs = real_entry(target)
            check(stat.S_ISREG(attrs.st_mode) and attrs.st_size == size and checksum(target) == digest)
        else:
            with tempfile.NamedTemporaryFile(dir=folder, prefix=".receiving-", delete=False) as out:
                temp = Path(out.name)
                try:
                    h = hashlib.sha256()
                    for offset in range(0, max(1, size), BLOCK):
                        part = first if offset == 0 else fetch(job, name, offset)
                        check((part["id"], part["name"], part["offset"], part["size"]) == (job, name, offset, size))
                        buf = base64.b64decode(part["data"], validate=True)
                        check(len(buf) == min(size - offset, BLOCK))
                        out.write(buf)
                        h.update(buf)
                    check(h.hexdigest() == digest)
                    out.close()
                    # Atomic no-replace publication on NTFS and POSIX.
                    if os.name == "nt":
                        os.rename(temp, target)
                    else:
                        os.link(temp, target)
                finally:
                    out.close()
                    temp.unlink(missing_ok=True)
        paths.append(target)
    return paths


def send(message):
    sys.stdout.buffer.write(json.dumps(message, ensure_ascii=False, separators=(",", ":")).encode() + b"\n")
    sys.stdout.buffer.flush()


def text_result(result, data, note="", images=()):
    result["structuredContent"] = data
    content = [{"type": "text", "text": json.dumps(data, ensure_ascii=False, separators=(",", ":"))}]
    if note:
        content.append({"type": "text", "text": note})
    content.extend(images)
    result["content"] = content


def strip_browser_links(job):
    job.pop("review_url", None)
    for item in job.get("artifacts", []):
        item.pop("url", None)
    if job.get("figure_package"):
        job["figure_package"].pop("url", None)


def display(result, data, paths):
    items = {p.name: {"name": p.name, "path": p.as_posix(), "url": p.as_uri()} for p in paths}
    data["artifacts"] = [items[v["name"]] for v in data["artifacts"]]
    if "figures.zip" in items:
        data["figure_package"] = items["figures.zip"]
    images = []
    links = []
    for p in paths:
        label = LABELS.get(p.name, p.name)
        links.append(f"[{label}](<{p.as_posix()}>)")
        if p.suffix == ".png" and len(images) < 2 and p.stat().st_size <= 768 * 1024:
            buf = p.read_bytes()
            if buf.startswith(b"\x89PNG\r\n\x1a\n"):
                images.append({"type": "image", "mimeType": "image/png", "data": base64.b64encode(buf).decode()})
    data["delivery"] = {"status": "saved", "files": len(paths), "links": links}
    text_result(result, data, "结果已保存。请在回复中保留以下文件链接。\n" + "\n\n".join(links), images)


class Receiver:
    def __init__(self, proc, root):
        self.proc = proc
        self.root = root
        self.pending = {}

    def exchange(self, request, private=False):
        # One outstanding upstream request. Forward legitimate notifications without leaking binary RPCs.
        self.proc.stdin.write(json.dumps(request, ensure_ascii=False, separators=(",", ":")).encode() + b"\n")
        self.proc.stdin.flush()
        if "id" not in request or "method" not in request:
            return None
        while True:
            line = self.proc.stdout.readline(16 * 1024**2)
            if not line or not line.endswith(b"\n"):
                raise EOFError("Connection to the computation host was interrupted")
            response = json.loads(line)
            if "method" in response and "id" not in response:
                if not private:
                    send(response)
                continue
            if response.get("id") != request["id"] or "method" in response:
                raise EOFError("Unexpected BioAgent response")
            return response

    def internal(self, tool, args):
        res = self.exchange({"jsonrpc": "2.0", "id": uuid.uuid4().hex, "method": "tools/call",
                             "params": {"name": tool, "arguments": args}}, private=True).get("result", {})
        check(not res.get("isError") and isinstance(res.get("structuredContent"), dict))
        return res["structuredContent"]

    def fetch(self, job, name, offset):
        return self.internal(PART, {"job_id": job, "name": name, "offset": offset})

    def refresh(self, job):
        record = self.internal(GET, {"job_id": job})
        check(record["id"] == job)
        return record

    def watch(self, job):
        if job not in self.pending and len(self.pending) < 8:
            self.pending[job] = time.monotonic() + 3600

    def tick(self):
        # Finish the transfer even if the assistant stops polling while this session is connected.
        for job, deadline in list(self.pending.items()):
            try:
                if time.monotonic() < deadline:
                    record = self.refresh(job)
                    if record["status"] in ACTIVE:
                        continue
                    if record["status"] == "completed":
                        collect(record, self.root, self.fetch)
            except (DeliveryError, OSError, ValueError, KeyError, TypeError):
                pass  # get_job retries the same transfer and surfaces any persistent failure.
            self.pending.pop(job, None)

    def handle(self, request):
        method = request.get("method")
        params = request.get("params") or {}
        tool = params.get("name") if method == "tools/call" else None
        if tool == PART:
            return {"jsonrpc": "2.0", "id": request.get("id"), "error": {"code": -32602, "message": "Use get_job"}}
        response = self.exchange(request)
        if response is None or "result" not in response:
            return response
        result = response["result"]
        if method == "initialize":
            result["instructions"] = result.get("instructions", "").partition("Browser links need")[0] + HINT
        if method == "tools/list":
            result["tools"] = [t for t in result["tools"] if t["name"] != PART]
            for entry in result["tools"]:
                if entry["name"] in (GET, SUBMIT):
                    entry["description"] = ("Start this teaching job. " if entry["name"] == SUBMIT
                                            else "Check the job and receive its files. ") + HINT
                    entry.setdefault("annotations", {})["readOnlyHint"] = False
                if entry["name"] == "prepare_hsp90_case":
                    entry["description"] = "Prepare the public human Hsp90 2XHT / C0Y demo. Use submit_teaching_analysis, then get_job."
        data = result.get("structuredContent")
        if method != "tools/call" or result.get("isError") or not isinstance(data, dict):
            return response
        if tool == "list_jobs":
            for job in data["jobs"]:
                strip_browser_links(job)
            text_result(result, data, "调用 get_job 领取指定任务的结果文件。")
        elif "id" in data and "plan" in data and "status" in data:
            strip_browser_links(data)
            if tool not in (GET, SUBMIT):
                text_result(result, data)
                return response
            job = data["id"]
            try:
                check(job == params["arguments"]["job_id"] and JOB.fullmatch(job))
                if tool == SUBMIT and data["status"] == "completed":
                    data = self.refresh(job)
                end = time.monotonic() + 9
                while data["status"] in ACTIVE and time.monotonic() < end:
                    time.sleep(1.5)
                    data = self.refresh(job)
                strip_browser_links(data)
                if data["status"] in ACTIVE:
                    self.watch(job)
                    text_result(result, data, "任务仍在执行。请继续用原编号调用 get_job 获取报告，无需再次提交。")
                elif data["status"] == "completed":
                    self.pending.pop(job, None)
                    display(result, data, collect(data, self.root, self.fetch))
                else:
                    self.pending.pop(job, None)
                    text_result(result, data)
            except (DeliveryError, OSError, ValueError, KeyError, TypeError):
                strip_browser_links(data)
                data["delivery"] = {"status": "incomplete"}
                text_result(result, data, "结果尚未完整接收。检查接收目录、文件冲突及服务端教学文件权限，再用原编号调用 get_job，无需重算。")
        return response


def read_client(inbox):
    # A separate file wrapper avoids holding sys.stdin's lock when a client closes abruptly.
    with os.fdopen(sys.stdin.fileno(), "rb", closefd=False) as source:
        for line in source:
            inbox.put(line)
    inbox.put(None)


def main():
    parser = argparse.ArgumentParser(description="Receive teaching results over the existing BioAgent stdio connection.")
    parser.add_argument("--output", type=Path, default=Path.home() / "Downloads" / "BioAgent")
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    if args.command[:1] != ["--"] or len(args.command) < 2 or not args.output.is_absolute():
        parser.error("Use --output ABSOLUTE_DIRECTORY -- SSH_PROGRAM SSH_ARGUMENTS")
    if os.name == "nt":
        import msvcrt
        msvcrt.setmode(sys.stdin.fileno(), os.O_BINARY)
        msvcrt.setmode(sys.stdout.fileno(), os.O_BINARY)
    inbox = queue.Queue(maxsize=32)
    with subprocess.Popen(args.command[1:], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as proc:
        bridge = Receiver(proc, args.output)
        threading.Thread(target=read_client, args=(inbox,), daemon=True).start()
        try:
            next_poll = time.monotonic() + 4
            while True:
                try:
                    line = inbox.get(timeout=1)
                except queue.Empty:
                    if proc.poll() is not None:
                        break
                    if time.monotonic() >= next_poll:
                        bridge.tick()
                        next_poll = time.monotonic() + 4
                    continue
                if line is None:
                    break
                if not line.strip():
                    continue
                response = bridge.handle(json.loads(line))
                if response is not None:
                    send(response)
        finally:
            proc.stdin.close()
            try:
                proc.wait(timeout=4)
            except subprocess.TimeoutExpired:
                proc.kill()


if __name__ == "__main__":
    main()
