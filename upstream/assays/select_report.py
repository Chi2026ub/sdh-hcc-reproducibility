"""Select SDH report rows for the paired precursor audit and verify the complete member."""

import json
from pathlib import Path
import zlib
from study_io import setup, check_sources, checksum

TARGETS = {b"SDHA", b"SDHB", b"SDHC", b"SDHD"}


def extract(source, destination):
    crc = size = kept = nrows = 0
    with source.open("rb") as fh, destination.open("xb") as out:
        header = fh.readline()
        size += len(header)
        crc = zlib.crc32(header, crc)
        fields = header.decode("utf-8-sig").rstrip("\r\n").split("\t")
        gene_col = fields.index("Genes")
        out.write(header)
        for line in fh:
            nrows += 1
            size += len(line)
            crc = zlib.crc32(line, crc)
            parts = line.rstrip(b"\r\n").split(b"\t")
            if len(parts) != len(fields):
                raise ValueError(f"Malformed record {nrows}")
            if TARGETS.intersection(parts[gene_col].split(b";")):
                out.write(line)
                kept += 1
    if (size, crc, nrows) != (6060999035, 0xB2EF2404, 8966800):
        raise ValueError("Report does not match the study archive member. Discard this run.")
    return {
        "uncompressed_bytes": size,
        "crc32": f"{crc:08x}",
        "total_rows": nrows,
        "selected_rows": kept,
        "selected_sha256": checksum(destination),
    }


if __name__ == "__main__":
    folder, params = setup(__doc__, ["full_report"])
    source = Path(params["sources"]["full_report"]["path"])
    pending = folder / "sdh_report.part"
    receipt = extract(source, pending)
    check_sources(params)
    pending.rename(folder / "sdh_report.tsv")
    (folder / "report_check.json").write_text(
        json.dumps(receipt, indent=2) + "\n", encoding="utf-8"
    )
