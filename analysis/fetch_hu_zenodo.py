"""Fetch the pinned Chen et al. study tables and verify the published MD5s."""
import argparse
import csv
import hashlib
import shutil
from pathlib import Path
from time import sleep
from urllib.parse import urlparse
from urllib.request import Request, urlopen


CHUNK_SIZE = 20_000_000
RECORD_PREFIX = "/api/records/22179887/files/"


def checksum(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "md5").hexdigest()


def fetch_row(row, destination):
    url = row["url"]
    parsed = urlparse(url)
    if (parsed.scheme != "https" or parsed.netloc != "zenodo.org"
            or not parsed.path.startswith(RECORD_PREFIX)
            or parsed.path != f"{RECORD_PREFIX}{row['key']}/content"
            or Path(row["key"]).name != row["key"]):
        raise ValueError("Manifest entry is outside the pinned Zenodo record.")
    target = destination / row["key"]
    size = int(row["size"])
    expected = row["checksum"].removeprefix("md5:")
    if target.exists() and target.stat().st_size == size and checksum(target) == expected:
        print(f"Verified {target.name}")
        return
    partial = target.with_name(target.name + ".download")
    if partial.exists() and partial.stat().st_size > size:
        raise ValueError(f"Partial file is larger than its deposit entry: {target.name}")
    start = partial.stat().st_size if partial.exists() else 0
    while start < size:
        end = min(start + CHUNK_SIZE, size) - 1
        ranged = size > CHUNK_SIZE
        request = Request(url, headers={"Range": f"bytes={start}-{end}"} if ranged else {})
        for attempt in range(3):
            try:
                with urlopen(request, timeout=80) as response:
                    if ranged and response.headers.get("Content-Range") != f"bytes {start}-{end}/{size}":
                        raise IOError("Zenodo returned an unexpected byte range.")
                    with partial.open("ab" if ranged else "wb") as handle:
                        shutil.copyfileobj(response, handle)
                if partial.stat().st_size != end + 1:
                    raise IOError("Truncated download.")
                break
            except OSError:
                if partial.exists():
                    with partial.open("r+b") as handle:
                        handle.truncate(start if ranged else 0)
                if attempt == 2:
                    raise
                sleep(2 ** attempt)
        start = end + 1
    if checksum(partial) != expected:
        raise IOError(f"The downloaded file failed its deposit checksum: {target.name}")
    partial.replace(target)
    print(f"Fetched and verified {target.name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    args.destination.mkdir(parents=True, exist_ok=True)
    with args.manifest.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            fetch_row(row, args.destination)


if __name__ == "__main__":
    main()
