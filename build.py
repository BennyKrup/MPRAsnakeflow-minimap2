"""Build the versioned MPRA minimap2 from a locally staged, verified source archive."""
import argparse
import hashlib
import os
from pathlib import Path
import platform
import shutil
import subprocess
import tarfile
import tempfile


ARCHIVE = "4e5cd621be2b2685c5c88d9b9b169c7e036ab9fff2f3afe1a1d4091ae3176380"
PATCH = "9018f559328ff8463ba2ce0e84782ec037d9ad7228b2913f9326693c0f8dbe98"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--jobs", type=int, default=2)
    args = parser.parse_args()
    patch = Path(__file__).resolve().with_name("minimap2-v2.30-mpra.patch")
    for path, expected in ((args.archive, ARCHIVE), (patch, PATCH)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            parser.error(f"SHA-256 mismatch for {path}")
    arch = platform.machine().lower()
    if arch not in {"x86_64", "amd64", "aarch64", "arm64"} or args.jobs < 1:
        parser.error("expected a positive job count and an x86-64 or ARM64 platform")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as work:
        root = Path(work) / "minimap2-2.30"
        with tarfile.open(args.archive) as source:
            source.extractall(work)  # only the exact, SHA-256-pinned archive reaches this point
        with patch.open("rb") as diff:
            subprocess.run(["patch", "-p1"], cwd=root, stdin=diff, check=True)
        options = ["aarch64=1"] if arch in {"aarch64", "arm64"} else []
        subprocess.run(["make", "-j", str(args.jobs), *options, "minimap2"], cwd=root, check=True)
        binary = root / "minimap2"
        if subprocess.check_output([binary, "--version"]).strip() != b"2.30-r1287-mpra-day3":
            raise RuntimeError("unexpected mapper version")
        with tempfile.NamedTemporaryFile(dir=args.output.parent, delete=False) as stage:
            staged = Path(stage.name)
        try:
            shutil.copyfile(binary, staged)
            staged.chmod(0o755)
            os.replace(staged, args.output)
        finally:
            if staged.exists():
                staged.unlink()


if __name__ == "__main__":
    main()
