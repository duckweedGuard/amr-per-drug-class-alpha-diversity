"""Download the public input tables and verify their checksums.

Sources
-------
* Zenodo record 6919377 (Martiny et al. 2022): Zenodo publishes an MD5 checksum
  for every file; we verify it and additionally record SHA-256 in
  ``data/raw/CHECKSUMS.sha256`` and ``data/raw/provenance.json``.
* curatedMetagenomicData sample metadata, pinned to a git commit; verified
  against a SHA-256 recorded in ``src/config.py``.

Usage::

    python -m src.download              # core tables (~0.5 GB)
    python -m src.download --with-rrna  # + rRNA.tsv (6.4 GB; enables Chao1)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import requests

from .config import (CMD_CURATION_COMMIT, CMD_METADATA_FILE, CMD_METADATA_SHA256,
                     CMD_METADATA_URL, ZENODO_API_URL, ZENODO_CORE_FILES, ZENODO_DOI,
                     ZENODO_RRNA_FILE, Config)

CHUNK_BYTES = 1 << 23


def compute_hash(path: Path, algo: str = "sha256") -> str:
    """Return the hex digest of ``path`` using hashlib algorithm ``algo``."""
    h = hashlib.new(algo)
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 24), b""):
            h.update(block)
    return h.hexdigest()


def fetch_zenodo_manifest(api_url: str = ZENODO_API_URL, timeout: int = 60) -> dict[str, dict]:
    """Query the Zenodo REST API and return ``{filename: {url, size, algo, checksum}}``."""
    r = requests.get(api_url, timeout=timeout)
    r.raise_for_status()
    manifest: dict[str, dict] = {}
    for f in r.json()["files"]:
        algo, digest = f["checksum"].split(":", 1)
        manifest[f["key"]] = {"url": f["links"]["self"], "size": int(f["size"]),
                              "algo": algo, "checksum": digest}
    return manifest


def _fmt(n: float) -> str:
    for unit in ("B", "KB", "MB", "GB"):
        if n < 1024:
            return f"{n:.1f} {unit}"
        n /= 1024
    return f"{n:.1f} TB"


def download_file(url: str, dest: Path, expected_size: int | None = None,
                  max_retries: int = 8, timeout: int = 120) -> Path:
    """Stream ``url`` to ``dest`` with HTTP-Range resume and retries.

    A partially downloaded ``<dest>.part`` file is resumed on the next attempt,
    so interrupted multi-GB downloads do not restart from zero.
    """
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and (expected_size is None or dest.stat().st_size == expected_size):
        print(f"[skip] {dest.name} already present ({_fmt(dest.stat().st_size)})")
        return dest
    part = dest.with_name(dest.name + ".part")
    for attempt in range(1, max_retries + 1):
        pos = part.stat().st_size if part.exists() else 0
        if expected_size is not None and pos == expected_size:
            break
        headers = {"Range": f"bytes={pos}-"} if pos > 0 else {}
        try:
            print(f"[get ] {dest.name} (attempt {attempt}, offset {_fmt(pos)})")
            with requests.get(url, headers=headers, stream=True, timeout=timeout) as r:
                if r.status_code == 416:      # range not satisfiable -> already complete
                    break
                r.raise_for_status()
                resume = pos > 0 and r.status_code == 206
                written = pos if resume else 0
                last = time.time()
                with open(part, "ab" if resume else "wb") as fh:
                    for chunk in r.iter_content(chunk_size=CHUNK_BYTES):
                        if not chunk:
                            continue
                        fh.write(chunk)
                        written += len(chunk)
                        if time.time() - last > 15:
                            tot = f" / {_fmt(expected_size)}" if expected_size else ""
                            print(f"       {_fmt(written)}{tot}")
                            last = time.time()
            if expected_size is None or part.stat().st_size == expected_size:
                break
            print(f"       incomplete ({part.stat().st_size} of {expected_size} bytes); retrying")
        except requests.RequestException as exc:
            wait = min(60, 2 ** attempt)
            print(f"       network error: {exc}; retry in {wait}s")
            time.sleep(wait)
    else:
        raise RuntimeError(f"Failed to download {url} after {max_retries} attempts")
    part.replace(dest)
    return dest


def print_manual_instructions(filename: str, url: str, dest: Path) -> None:
    """Explain how to obtain a file manually when automatic download fails."""
    print("\n" + "=" * 78)
    print(f"MANUAL DOWNLOAD REQUIRED for {filename}")
    print(f"  1. Open:  {url}")
    print(f"     (record page: https://doi.org/{ZENODO_DOI})")
    print(f"  2. Save the file as: {dest}")
    print("  3. Re-run:  python -m src.download   (checksums will be verified)")
    print("=" * 78 + "\n")


def download_all(cfg: Config, include_rrna: bool = False) -> dict:
    """Download and verify every input file; write CHECKSUMS.sha256 + provenance.json.

    Exits with status 1 (after printing manual instructions) on any failure,
    so that no downstream step runs on incomplete or corrupted data.
    """
    cfg.ensure_dirs()
    try:
        manifest = fetch_zenodo_manifest()
    except Exception as exc:  # noqa: BLE001
        print(f"Could not reach the Zenodo API ({exc}).")
        for key in ZENODO_CORE_FILES:
            print_manual_instructions(key, f"https://zenodo.org/records/6919377/files/{key}",
                                      cfg.raw_dir / key)
        sys.exit(1)

    wanted = list(ZENODO_CORE_FILES) + ([ZENODO_RRNA_FILE] if include_rrna else [])
    prov: dict = {"retrieved_utc": datetime.now(timezone.utc).isoformat(),
                  "zenodo_doi": ZENODO_DOI, "files": {}}
    for key in wanted:
        if key not in manifest:
            print(f"ERROR: {key} not listed in Zenodo record; aborting.")
            sys.exit(1)
        meta = manifest[key]
        dest = cfg.raw_dir / key
        try:
            download_file(meta["url"], dest, meta["size"])
        except RuntimeError as exc:
            print(exc)
            print_manual_instructions(key, meta["url"], dest)
            sys.exit(1)
        print(f"[hash] verifying {key} ({meta['algo']})")
        got = compute_hash(dest, meta["algo"])
        if got != meta["checksum"]:
            print(f"ERROR: checksum mismatch for {key}: expected {meta['checksum']}, got {got}")
            dest.unlink()
            print_manual_instructions(key, meta["url"], dest)
            sys.exit(1)
        prov["files"][key] = {"url": meta["url"], "size": meta["size"],
                              f"{meta['algo']}_zenodo": meta["checksum"],
                              "sha256": compute_hash(dest, "sha256")}
        print(f"[ ok ] {key}")

    dest = cfg.raw_dir / CMD_METADATA_FILE
    try:
        download_file(CMD_METADATA_URL, dest)
    except RuntimeError as exc:
        print(exc)
        print_manual_instructions(CMD_METADATA_FILE, CMD_METADATA_URL, dest)
        sys.exit(1)
    sha = compute_hash(dest, "sha256")
    if sha != CMD_METADATA_SHA256:
        print(f"ERROR: SHA-256 mismatch for {CMD_METADATA_FILE} (got {sha}).")
        dest.unlink()
        sys.exit(1)
    prov["files"][CMD_METADATA_FILE] = {"url": CMD_METADATA_URL, "git_commit": CMD_CURATION_COMMIT,
                                        "sha256": sha}
    print(f"[ ok ] {CMD_METADATA_FILE}")

    with open(cfg.raw_dir / "CHECKSUMS.sha256", "w") as fh:
        for k, v in prov["files"].items():
            fh.write(f"{v['sha256']}  {k}\n")
    with open(cfg.raw_dir / "provenance.json", "w") as fh:
        json.dump(prov, fh, indent=2)
    return prov


def main(argv: list[str] | None = None) -> None:
    """CLI entry point."""
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--with-rrna", action="store_true", help="also download rRNA.tsv (6.4 GB)")
    args = p.parse_args(argv)
    download_all(Config(), include_rrna=args.with_rrna)


if __name__ == "__main__":
    main()
