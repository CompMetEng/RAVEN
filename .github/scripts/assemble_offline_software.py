#!/usr/bin/env python
"""Fill a RAVEN folder with the binaries and data of every platform.

Reads the toolbox-assets manifest (release ``manifest-v6``), downloads the
per-platform ZIPs of the binaries listed below, checks their SHA-256 sums against
the manifest and unpacks them into ``<raven>/src/external/<folder>``, where
``downloadRavenBinaries`` puts them. The files of the platforms do not overwrite
each other: MEX files carry the extension of their platform (``.mexa64``,
``.mexmaca64``, ``.mexmaci64``, ``.mexw64``), and the command-line tools follow
RAVEN's scheme (bare name = Linux, ``.mac`` = macOS, ``.exe`` = Windows). The
``.mac`` files are universal binaries of the Apple silicon and Intel builds. The
whole folder can then be zipped into one package that runs on every platform
without a download (see the release-packages workflow).

With ``--data`` the KEGG data (core tables and HMM libraries of the version in
``src/reconstruction/kegg/KEGG_VERSION.md``) goes to ``src/reconstruction/kegg``.

Run from the RAVEN root, or pass ``--raven <dir>``. Needs network access to
https://github.com/CompMetEng/toolbox-assets .
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import struct
import urllib.request
import zipfile
from pathlib import Path

MANIFEST_URL = "https://github.com/CompMetEng/toolbox-assets/releases/download/manifest-v6/manifest.json"

# manifest bundle -> folder in src/external. The executables of the command-line
# tools are listed because the macOS bundles hold bare names that RAVEN calls with
# the suffix .mac.
BUNDLES = {
    "highsmex": ("highs", set()),
    "glpkmex": ("GLPKmex", set()),
    "scipmex": ("scip", set()),
    "libsbmlmex": ("libSBML", set()),
    "polytopesampler": ("PolytopeSampler/resources/bin/serial", set()),
    "polytopesampler-openmp": ("PolytopeSampler/resources/bin/openmp", set()),
    "blast": ("blast+", {"blastp", "makeblastdb"}),
    "diamond": ("diamond", {"diamond"}),
    "hmmer": ("hmmer", {"hmmsearch"}),
}


def _fetch(url: str) -> bytes:
    with urllib.request.urlopen(url, timeout=300) as resp:  # noqa: S310 (toolbox-assets URLs)
        return resp.read()


def _fetch_checked(url: str, sha256: str, size: int) -> bytes:
    data = _fetch(url)
    if len(data) != size or hashlib.sha256(data).hexdigest() != sha256:
        raise SystemExit(f"checksum or size of {url} differs from the manifest")
    return data


def _extract(zip_bytes: bytes, dest: Path, rename: dict[str, str]) -> None:
    """Write each file member of the ZIP into ``dest``, applying ``rename`` and the modes."""
    with zipfile.ZipFile(io.BytesIO(zip_bytes)) as zf:
        for info in zf.infolist():
            if info.is_dir():
                continue
            target = dest / rename.get(info.filename, info.filename)
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(zf.read(info))
            mode = (info.external_attr >> 16) & 0o777
            if mode:
                target.chmod(mode)


def _universal(builds: list[bytes]) -> bytes:
    """Return one executable for Apple silicon and Intel: a build that is universal already, or
    the single-architecture builds joined as ``lipo -create`` does."""
    for build in builds:
        if struct.unpack(">II", build[:8]) == (0xCAFEBABE, 2):
            return build
    align = 14  # 2**14 bytes, the page size of Apple silicon
    header = struct.pack(">II", 0xCAFEBABE, len(builds))
    body, architectures = b"", set()
    start = 1 << align
    for build in builds:
        magic, cpu, subtype = struct.unpack("<III", build[:12])
        if magic != 0xFEEDFACF or cpu in architectures:
            raise SystemExit("the macOS executables are not one 64-bit Mach-O file per architecture")
        architectures.add(cpu)
        header += struct.pack(">IIIII", cpu, subtype, start + len(body), len(build), align)
        body += build + bytes(-len(build) % (1 << align))
    return header.ljust(start, b"\0") + body


def assemble(raven: Path, data: bool) -> None:
    manifest = json.loads(_fetch(MANIFEST_URL))
    external = raven / "src" / "external"
    for name, (folder, exes) in BUNDLES.items():
        entry = manifest["binaries"][name]
        mac_builds: dict[Path, list[bytes]] = {external / folder / f"{e}.mac": [] for e in exes}
        for plat, asset in entry["platforms"].items():
            print(f"  {folder}: {asset['url'].rsplit('/', 1)[1]}")
            rename = {e: e + ".mac" for e in exes} if plat.startswith("macos") else {}
            _extract(_fetch_checked(asset["url"], asset["sha256"], asset["bytes"]), external / folder, rename)
            if plat.startswith("macos"):
                for path, builds in mac_builds.items():
                    builds.append(path.read_bytes())
        for path, builds in mac_builds.items():
            path.write_bytes(_universal(builds))
    if data:
        kegg_dir = raven / "src" / "reconstruction" / "kegg"
        kver = (kegg_dir / "KEGG_VERSION.md").read_text().splitlines()[0].strip()
        kegg = manifest["data"]["kegg"]
        if kegg["version"] != kver:
            raise SystemExit(f"the manifest has KEGG {kegg['version']}, RAVEN uses {kver}")
        kegg_dir.mkdir(parents=True, exist_ok=True)
        for fname in (f"{kver}_core.tar.gz", f"{kver}_eukaryotes.hmm.gz", f"{kver}_prokaryotes.hmm.gz"):
            f = kegg["files"][fname]
            print(f"  kegg: {fname}")
            (kegg_dir / fname).write_bytes(_fetch_checked(f["url"], f["sha256"], f["bytes"]))


def main(argv: list[str] | None = None) -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--raven", type=Path, default=Path.cwd(), help="RAVEN root (default: cwd)")
    p.add_argument("--data", action="store_true", help="also fetch the KEGG data")
    args = p.parse_args(argv)
    assemble(args.raven, args.data)
    print("Done.")


if __name__ == "__main__":
    main()
