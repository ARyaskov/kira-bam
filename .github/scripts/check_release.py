"""Validate a release tag and check the public crates.io sparse index."""

import json
import os
from pathlib import Path
import subprocess
import tomllib


def release_version(package, tag):
    if package["name"] != "kira-bam":
        raise ValueError("Expected the kira-bam package")
    version = package["version"]
    if tag not in (version, f"v{version}"):
        raise ValueError(f"Expected release tag v{version} or {version}")
    return version


def is_available(index, version):
    # Yanked versions also remain reserved. Never treat an invalid response
    # or a registry outage as permission to upload.
    entries = [json.loads(line) for line in index.splitlines()]
    if not entries or any(
        not isinstance(entry, dict)
        or entry.get("name") != "kira-bam"
        or not isinstance(entry.get("vers"), str)
        or not entry["vers"]
        for entry in entries
    ):
        raise ValueError("Invalid crates.io index for kira-bam")
    return all(entry["vers"] != version for entry in entries)


def main():
    with Path("Cargo.toml").open("rb") as manifest:
        package = tomllib.load(manifest)["package"]
    version = release_version(package, os.environ["GITHUB_REF_NAME"])
    index = subprocess.check_output([
        "curl", "--fail", "--silent", "--show-error", "--retry", "3",
        "--max-time", "30", "https://index.crates.io/ki/ra/kira-bam",
    ])
    available = is_available(index, version)
    if not available:
        print(f"kira-bam {version} already exists on crates.io. Skipping publication.")
    with Path(os.environ["GITHUB_OUTPUT"]).open("a", encoding="utf-8") as output:
        print(f"version={version}", file=output)
        print(f"available={str(available).lower()}", file=output)


if __name__ == "__main__":
    main()
