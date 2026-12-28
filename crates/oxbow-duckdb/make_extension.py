"""Build the DuckDB extension: `cargo build`, then the metadata footer that
DuckDB checks when it loads an extension, written to
`build/oxbow.duckdb_extension`.

The footer follows `append_extension_metadata.py` in duckdb/extension-ci-tools:
a WebAssembly custom section header, eight 32-byte fields in reverse order,
and 256 bytes left for a signature. The ABI is `C_STRUCT_UNSTABLE`, since the
extension uses the unstable part of the C API, so it loads only in the DuckDB
version named here.

    python make_extension.py [--debug] [--platform osx_arm64]
"""

import argparse
import platform
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
NAME = "oxbow"
DUCKDB_VERSION = "v2.0.1"
ABI = "C_STRUCT_UNSTABLE"


def default_platform() -> str:
    system = {"Darwin": "osx", "Linux": "linux"}.get(platform.system())
    machine = {"arm64": "arm64", "aarch64": "arm64", "x86_64": "amd64", "AMD64": "amd64"}.get(platform.machine())
    if system is None or machine is None:
        sys.exit(f"unknown platform {platform.system()} {platform.machine()}; pass --platform")
    return f"{system}_{machine}"


def library(profile: str) -> Path:
    suffix = {"Darwin": "dylib", "Windows": "dll"}.get(platform.system(), "so")
    prefix = "" if platform.system() == "Windows" else "lib"
    return HERE / "target" / profile / f"{prefix}oxbow_duckdb.{suffix}"


def field(text: str) -> bytes:
    data = text.encode("ascii")
    if len(data) > 32:
        raise ValueError(f"{text!r} is longer than 32 bytes")
    return data + b"\x00" * (32 - len(data))


def footer(platform_name: str, extension_version: str) -> bytes:
    # A WebAssembly custom section named "duckdb_signature", 531 bytes long,
    # so that a Wasm build stays valid.
    start = bytes([0, 147, 4, 16]) + b"duckdb_signature" + bytes([128, 4])
    fields = ["", "", "", ABI, extension_version, DUCKDB_VERSION, platform_name, "4"]
    return start + b"".join(field(f) for f in fields) + b"\x00" * 256


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--debug", action="store_true")
    parser.add_argument("--platform", default=None)
    args = parser.parse_args()
    profile = "debug" if args.debug else "release"
    command = ["cargo", "build"] + ([] if args.debug else ["--release"])
    subprocess.run(command, cwd=HERE, check=True)
    version = next(line.split('"')[1] for line in (HERE / "Cargo.toml").read_text().splitlines() if line.startswith("version"))
    out = HERE / "build" / f"{NAME}.duckdb_extension"
    out.parent.mkdir(exist_ok=True)
    shutil.copyfile(library(profile), out)
    with out.open("ab") as f:
        f.write(footer(args.platform or default_platform(), version))
    print(out)


if __name__ == "__main__":
    main()
