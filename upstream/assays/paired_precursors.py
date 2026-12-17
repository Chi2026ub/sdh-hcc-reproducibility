"""Build the stage-specific final-pass paired SDH precursor ledger used by S7."""

import collections, csv, math, pathlib, re
from study_io import check_sources, setup

CANON = {"SDHA": "P31040", "SDHB": "P21912", "SDHC": "Q99643", "SDHD": "O14521"}
GENES = list(CANON)


def tsv(name, rows, fields=None):
    rows = list(rows)
    if fields is None:
        fields = list(rows[0])
    with (OUT / name).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: "" if r.get(k) is None else r.get(k, "") for k in fields})


def table(path):
    with pathlib.Path(path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def geneset(token):
    return frozenset(s.strip() for s in token.split(";") if s.strip())


def parse(token):
    if token.strip() == "":
        return None, "blank"
    try:
        v = float(token)
    except ValueError:
        return None, "nonnumeric"
    if not math.isfinite(v):
        return None, "nonfinite"
    if v <= 0:
        return None, "nonpositive"
    return v, "positive_finite"


def alias(header):
    m = re.search(r"_HCC_([^/\\]+)\.raw$", header)
    if not m:
        raise ValueError("Unrecognized sample header " + header)
    return m.group(1)


def paired_final(params):
    members = table(params["sources"]["membership"]["path"])
    bridge = table(params["sources"]["identity_bridge"]["path"])
    assert len(members) == 46 and len({r["rna_patient_id"] for r in members}) == 46
    bridgeby = {r["rna_patient_id"]: r for r in bridge}
    for r in members:
        b = bridgeby[r["rna_patient_id"]]
        assert (
            r["DIA_tumour_raw"] == b["DIA_tumour_raw"]
            and r["DIA_NAT_raw"] == b["DIA_NAT_raw"]
            and b["exact_key_pass"] == "True"
        )
    cohorts = {
        "platform44": [r["rna_patient_id"] for r in members if r["in_platform_44"] == "True"],
        "processing41": [
            r["rna_patient_id"] for r in members if r["in_common_processing_41"] == "True"
        ],
    }
    assert len(cohorts["platform44"]) == 44 and len(cohorts["processing41"]) == 41
    seqgenes = collections.defaultdict(set)
    seen = set()
    candidate = []
    with pathlib.Path(params["sources"]["final_pr"]["path"]).open(
        encoding="utf-8-sig", newline=""
    ) as f:
        reader = csv.DictReader(f, delimiter="\t")
        headers = reader.fieldnames
        sample_headers = headers[10:]
        amap = {alias(h): h for h in sample_headers}
        assert len(amap) == 124
        for r in reader:
            pid = r["Precursor.Id"]
            assert pid and pid not in seen, ("duplicate precursor", pid)
            seen.add(pid)
            gs = geneset(r["Genes"])
            seqgenes[r["Stripped.Sequence"]].update(gs)
            if gs.intersection(GENES) or r["Protein.Group"] in CANON.values():
                candidate.append(r)
    eligible = collections.defaultdict(dict)
    for r in candidate:
        gs = geneset(r["Genes"])
        seq = r["Stripped.Sequence"]
        pid = r["Precursor.Id"]
        target = next(iter(gs)) if len(gs) == 1 and next(iter(gs)) in GENES else ""
        reasons = []
        if not target:
            reasons.append("Genes_not_exactly_one_target")
        if r["Proteotypic"] != "1":
            reasons.append("Proteotypic_not_exact_1")
        if target and seqgenes[seq] != {target}:
            reasons.append("same_stage_stripped_sequence_gene_conflict")
        if not seq:
            reasons.append("empty_stripped_sequence")
        keep = not reasons
        if keep:
            eligible[target][pid] = r

    rows = []
    for member in members:
        if member["in_platform_44"] != "True":
            continue
        for gene in GENES:
            for prec, r in sorted(eligible[gene].items()):
                tv, _ = parse(r[amap[member["DIA_tumour_raw"]]])
                nv, _ = parse(r[amap[member["DIA_NAT_raw"]]])
                if tv is None or nv is None:
                    continue
                rows.append(
                    {
                        "rna_patient_id": member["rna_patient_id"],
                        "stage": "final",
                        "branch": "stage_specific",
                        "gene": gene,
                        "in_platform_44": member["in_platform_44"],
                        "in_common_processing_41": member["in_common_processing_41"],
                        "Precursor.Id": prec,
                        "Stripped.Sequence": r["Stripped.Sequence"],
                        "T": tv,
                        "N": nv,
                        "log2_T_over_N": math.log2(tv / nv),
                    }
                )
    return rows


if __name__ == "__main__":
    OUT, params = setup(__doc__, ["membership", "identity_bridge", "final_pr"])
    tsv("paired_final.tsv", paired_final(params))
    check_sources(params)
