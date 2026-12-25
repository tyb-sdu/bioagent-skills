"""Resolve only the pinned cBioPortal tables, including from the official study archive."""

from hashlib import sha256
from io import BytesIO
from pathlib import PurePosixPath
from tarfile import open as open_tar
from urllib.error import HTTPError

from bioagent_skills.public_source import SourceError, download


def read_tables(source, tables):
    study = source.rsplit("/", 1)[-1]
    files = {}
    for name, (limit, digest) in tables.items():
        try:
            raw = download(f"{source}/{name}", limit)
        except SourceError as exc:
            if not isinstance(exc.__cause__, HTTPError) or exc.__cause__.code != 404:
                raise
            print(f"Using cBioPortal study archive for {study} after GitHub HTTP 404")
            archive = download(f"https://cbioportal-datahub.s3.amazonaws.com/{study}.tar.gz", 160 * 1024 * 1024)
            with open_tar(fileobj=BytesIO(archive), mode="r:gz") as tar:
                for item in tar:
                    entry = PurePosixPath(item.name).name
                    if entry not in tables or not item.isfile():
                        continue
                    assert item.size <= tables[entry][0] and entry not in files
                    files[entry] = tar.extractfile(item).read()
            break
        files[name] = raw
    assert files.keys() == tables.keys()
    for name, (_, digest) in tables.items():
        assert sha256(files[name]).hexdigest() == digest, f"Reference content changed: {name}"
    return files
