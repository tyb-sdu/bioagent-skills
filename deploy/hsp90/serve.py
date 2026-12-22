"""Initialize a private workbench token and launch the container service."""

import base64
import os
from pathlib import Path
import secrets
import sys
from urllib.request import Request, urlopen


TOKEN = Path("/data/web-token")


def main():
    if sys.argv[1:] == ["--check"]:
        from bioagent_skills.webapp import read_access_token

        credentials = base64.b64encode(f"bioagent:{read_access_token(TOKEN)}".encode("ascii")).decode("ascii")
        request = Request("http://127.0.0.1:8765/api/jobs", headers={"Authorization": f"Basic {credentials}"})
        with urlopen(request, timeout=2) as response:
            return 0 if response.status == 200 else 1
    if sys.argv[1:]:
        raise SystemExit("Unexpected launcher arguments")
    os.umask(0o077)
    try:
        with TOKEN.open("x", encoding="ascii") as token:
            token.write(secrets.token_urlsafe(36) + "\n")
    except FileExistsError:
        pass
    os.execvp("bioagent-web", ["bioagent-web", "--compute-host", "--no-browser", "--access-token-file", str(TOKEN)])


if __name__ == "__main__":
    sys.exit(main())
