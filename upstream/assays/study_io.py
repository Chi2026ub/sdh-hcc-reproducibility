"""Input and output conventions for local assay reanalysis."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path


def checksum(path):
    h = sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def setup(description, keys):
    parser = ArgumentParser(description=description)
    parser.add_argument("--output", type=Path, required=True, help="New local result directory")
    for key in keys:
        parser.add_argument(
            "--" + key.lower().replace("_", "-"), dest=key, required=True, type=Path
        )
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with assertions enabled. Remove -O or PYTHONOPTIMIZE.")
    if args.output.exists():
        parser.error("Choose a new output directory to prevent mixing runs.")
    sources = {}
    for key in keys:
        path = getattr(args, key)
        if not path.is_file():
            parser.error(f"Missing input for {key}")
        sources[key] = {"path": str(path), "sha256": checksum(path)}
    args.output.mkdir(parents=True)
    hashes = {key: entry["sha256"] for key, entry in sources.items()}
    (args.output / "input_sha256.json").write_text(
        json.dumps(hashes, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return args.output, {"sources": sources}


def check_sources(params):
    for key, entry in params["sources"].items():
        if checksum(entry["path"]) != entry["sha256"]:
            raise ValueError(f"Input changed during computation for {key}")
