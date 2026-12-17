"""Post-finding diagnostics: anchored source gaps, confounding, peptide response."""

import collections, csv, gzip, hashlib, itertools, json, math, pathlib, re, statistics
from study_io import check_sources, setup

G = ["SDHA", "SDHB", "SDHC", "SDHD"]
C = [
    ("SDHC", "SDHA"),
    ("SDHC", "SDHB"),
    ("SDHC", "SDHD"),
    ("SDHA", "SDHB"),
    ("SDHA", "SDHD"),
    ("SDHB", "SDHD"),
]


def read(p):
    op = gzip.open if str(p).endswith(".gz") else open
    with op(p, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha(p):
    h = hashlib.sha256()
    with pathlib.Path(p).open("rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            h.update(b)
    return h.hexdigest()


def js(n, z):
    p = R / n
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(
        json.dumps(z, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


def tsv(n, z, fields=None):
    z = list(z)
    p = R / n
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields or list(z[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows({k: "" if r.get(k) is None else r.get(k, "") for k in w.fieldnames} for r in z)


def num(x):
    try:
        z = float(x)
    except (ValueError, TypeError):
        return None
    return z if math.isfinite(z) else None


def sg(x):
    return (x > 1e-12) - (x < -1e-12)


def med(x):
    return statistics.median(x) if x else None


def mean(x):
    return statistics.mean(x) if x else None


def q(x, p):
    if not x:
        return None
    s = sorted(x)
    i = (len(s) - 1) * p
    lo = int(i)
    return s[lo] + (s[math.ceil(i)] - s[lo]) * (i - lo)


def select(p):
    feat = {r["gene"]: r for r in read(p["sources"]["features"]["path"])}
    mt = {r["gene"]: r["status"] == "qualified" for r in read(p["sources"]["mitomap"]["path"])}
    base = {
        r["gene"]: r
        for r in read(p["sources"]["gene_summary"]["path"])
        if r["mode"] == "native" and r["tau"] == "0" and r["eligible"] == "True"
    }
    assert len(base) == 3745
    sig = [float(feat[g]["NAT_median_log2_PG"]) for g in base]
    cuts = [q(sig, x / 5) for x in range(1, 5)]
    rows = []
    matches = []
    for g, b in sorted(base.items()):
        f = feat[g]
        nseq = float(f["NAT_median_sequences"])
        signal = float(f["NAT_median_log2_PG"])
        rows.append(
            dict(
                gene=g,
                sequence_bin="<=2" if nseq <= 2 else "(2,5]" if nseq <= 5 else ">5",
                signal=signal,
                signal_quintile=1 + sum(signal > c for c in cuts),
                length=int(f["length"]),
                TM_category=f["TM_category"],
                mitochondrial=mt[g],
                NAT_coverage=int(f["NAT_positive_PG"]),
                paired_coverage=int(b["n"]),
            )
        )
    counts = collections.Counter(
        (r["signal_quintile"], r["TM_category"], r["sequence_bin"]) for r in rows
    )
    good = {
        str((r["signal_quintile"], r["TM_category"]))
        for r in rows
        if all(
            counts[(r["signal_quintile"], r["TM_category"], b)] >= 5 for b in ["<=2", "(2,5]", ">5"]
        )
    }
    for r in rows:
        r["stratum"] = str((r["signal_quintile"], r["TM_category"]))
        r["stratum_retained"] = r["stratum"] in good
    low = [r for r in rows if r["sequence_bin"] == "<=2"]
    high = [r for r in rows if r["sequence_bin"] == ">5"]
    flow = []
    for a in low:
        eligible = []
        for b in high:
            ds = b["signal"] - a["signal"]
            lr = b["length"] / a["length"]
            dn = b["NAT_coverage"] - a["NAT_coverage"]
            dp = b["paired_coverage"] - a["paired_coverage"]
            if (
                a["TM_category"] != b["TM_category"]
                or a["mitochondrial"] != b["mitochondrial"]
                or abs(ds) > 0.5
                or not 0.5 <= lr <= 2
                or abs(dn) > 2
                or abs(dp) > 2
            ):
                continue
            dist = math.sqrt((ds / 0.5) ** 2 + math.log2(lr) ** 2 + (dn / 2) ** 2 + (dp / 2) ** 2)
            eligible.append((dist, b["gene"], b))
        eligible.sort(key=lambda z: (z[0], z[1]))
        flow.append(
            dict(low_gene=a["gene"], n_eligible=len(eligible), n_selected=min(5, len(eligible)))
        )
        for rank, (dist, g, b) in enumerate(eligible[:5], 1):
            matches.append(
                dict(
                    low_gene=a["gene"],
                    control=g,
                    rank=rank,
                    distance=dist,
                    signal_difference=b["signal"] - a["signal"],
                    log2_length_ratio=math.log2(b["length"] / a["length"]),
                    NAT_coverage_difference=b["NAT_coverage"] - a["NAT_coverage"],
                    paired_coverage_difference=b["paired_coverage"] - a["paired_coverage"],
                    TM_category=a["TM_category"],
                    mitochondrial=a["mitochondrial"],
                )
            )
    tsv("inputs/locked_feature_strata.tsv", rows)
    tsv("inputs/locked_low_high_matches.tsv", matches)
    tsv("inputs/matching_coverage.tsv", flow)
    js(
        "selection_seal.json",
        {
            "inputs_sha256": sha(R / "input_sha256.json"),
            "signal_quintile_cuts": cuts,
            "strata_sha256": sha(R / "inputs/locked_feature_strata.tsv"),
            "matches_sha256": sha(R / "inputs/locked_low_high_matches.tsv"),
            "before_conditional_effects": True,
            "low_count": len(low),
            "high_count": len(high),
            "matched_low": sum(r["n_selected"] > 0 for r in flow),
            "retained_strata": len(good),
        },
    )
    print("SELECTION_LOCKED", len(rows), len(matches), len(good))


def conditional(p):
    seal = json.loads((R / "selection_seal.json").read_text())
    assert (
        sha(R / "inputs/locked_feature_strata.tsv") == seal["strata_sha256"]
        and sha(R / "inputs/locked_low_high_matches.tsv") == seal["matches_sha256"]
    )
    f = read(R / "inputs/locked_feature_strata.tsv")
    mat = read(R / "inputs/locked_low_high_matches.tsv")
    by = collections.defaultdict(list)
    for r in mat:
        by[r["low_gene"]].append(r["control"])
    effects = {
        (r["gene"], r["mode"], float(r["tau"])): r
        for r in read(p["sources"]["gene_summary"]["path"])
    }
    ret = [r for r in f if r["stratum_retained"] == "True"]
    cellcounts = collections.Counter(r["stratum"] for r in ret)
    weights = {k: n / len(ret) for k, n in cellcounts.items()}
    strata = []
    standard = []
    match = []
    patients = []
    for mode in ["native", "centered"]:
        for tau in [0.0, 0.1, 0.2]:
            for b in ["<=2", "(2,5]", ">5"]:
                allgroup = [r for r in f if r["sequence_bin"] == b]
                keep = [r for r in ret if r["sequence_bin"] == b]
                avg = 0
                for st, w in weights.items():
                    group = [r for r in keep if r["stratum"] == st]
                    vs = [float(effects[(r["gene"], mode, tau)]["fraction"]) for r in group]
                    v = mean(vs)
                    avg += w * v
                    strata.append(
                        dict(
                            mode=mode,
                            tau=tau,
                            sequence_bin=b,
                            stratum=st,
                            n=len(vs),
                            weight=w,
                            mean_gene_fraction=v,
                        )
                    )
                standard.append(
                    dict(
                        mode=mode,
                        tau=tau,
                        sequence_bin=b,
                        full_genes=len(allgroup),
                        retained_genes=len(keep),
                        retained_strata=len(weights),
                        unadjusted_mean_gene_fraction=mean(
                            [float(effects[(r["gene"], mode, tau)]["fraction"]) for r in allgroup]
                        ),
                        retained_unstandardized_fraction=mean(
                            [float(effects[(r["gene"], mode, tau)]["fraction"]) for r in keep]
                        ),
                        standardized_fraction=avg,
                    )
                )
            rr = []
            for low, controls in by.items():
                a = float(effects[(low, mode, tau)]["fraction"])
                b = mean([float(effects[(g, mode, tau)]["fraction"]) for g in controls])
                r = dict(
                    mode=mode,
                    tau=tau,
                    low_gene=low,
                    n_controls=len(controls),
                    low_fraction=a,
                    control_mean_fraction=b,
                    difference=a - b,
                )
                patients.append(r)
                rr.append(r)
            match.append(
                dict(
                    mode=mode,
                    tau=tau,
                    matched_low=len(rr),
                    distinct_controls=len({g for gs in by.values() for g in gs}),
                    low_mean=mean([r["low_fraction"] for r in rr]),
                    control_mean=mean([r["control_mean_fraction"] for r in rr]),
                    mean_difference=mean([r["difference"] for r in rr]),
                    median_difference=med([r["difference"] for r in rr]),
                    low_greater=sum(r["difference"] > 1e-12 for r in rr),
                    low_less=sum(r["difference"] < -1e-12 for r in rr),
                )
            )
    tsv("results/stratum_effects.tsv", strata)
    tsv("results/direct_standardization.tsv", standard)
    tsv("results/matched_low_gene_effects.tsv", patients)
    tsv("results/matched_low_high_summary.tsv", match)
    reuse = collections.Counter(g for gs in by.values() for g in gs)
    balance = []
    fb = {r["gene"]: r for r in f}
    for name, transform in [
        ("signal", float),
        ("length", lambda z: math.log2(float(z))),
        ("NAT_coverage", float),
        ("paired_coverage", float),
    ]:
        lows = [transform(fb[g][name]) for g in by]
        highs = [mean([transform(fb[g][name]) for g in gs]) for gs in by.values()]
        balance.append(
            dict(
                feature=name,
                matched_low_mean=mean(lows),
                matched_control_weighted_mean=mean(highs),
                mean_difference=mean([a - b for a, b in zip(lows, highs)]),
                median_abs_pair_mean_difference=med([abs(a - b) for a, b in zip(lows, highs)]),
            )
        )
    tsv("results/matched_feature_balance.tsv", balance)
    js(
        "conditional_receipt.json",
        {
            "standardization": standard,
            "matching": match,
            "unique_controls": len(reuse),
            "max_control_reuse": max(reuse.values()),
            "balance": balance,
        },
    )
    print(
        json.dumps(
            {
                "standardization": standard,
                "matching": match,
                "max_control_reuse": max(reuse.values()),
            }
        ),
        flush=True,
    )


def anchor(p):
    rows = [r for r in read(p["sources"]["gene_cells"]["path"]) if r["gene"] in G]
    by = {(r["patient"], r["gene"]): r for r in rows}
    pids = sorted({r["patient"] for r in rows})
    assert len(pids) == 44
    out = []
    summary = []
    order = []
    for mode in ["native", "centered"]:
        for g in G:
            v = [
                float(by[(pid, g)]["source_gap" if mode == "native" else "centered_gap"])
                for pid in pids
            ]
            summary.append(
                dict(
                    mode=mode,
                    gene=g,
                    n=44,
                    mean_source_gap=mean(v),
                    median_source_gap=med(v),
                    q25=q(v, 0.25),
                    q75=q(v, 0.75),
                    n_negative=sum(sg(z) < 0 for z in v),
                )
            )
    for pid in pids:
        gap = {g: float(by[(pid, g)]["source_gap"]) for g in G}
        for a, b in C:
            x = float(by[(pid, a)]["DIA"]) - float(by[(pid, b)]["DIA"])
            y = float(by[(pid, a)]["CDAP"]) - float(by[(pid, b)]["CDAP"])
            assert abs((gap[a] - gap[b]) - (x - y)) < 1e-12
            out.append(
                dict(
                    patient=pid,
                    contrast=a + "-" + b,
                    DIA=x,
                    CDAP=y,
                    source_pair_gap=gap[a] - gap[b],
                )
            )
        rest = ["SDHA", "SDHB", "SDHC"]
        rn = {}
        rc = {}
        for pl in ["DIA", "CDAP"]:
            rn[pl] = float(by[(pid, "SDHD")][pl]) - med([float(by[(pid, g)][pl]) for g in rest])
        order.append(
            dict(
                patient=pid,
                D_is_min_gap=gap["SDHD"] < min(gap[g] for g in rest),
                D_gap_less_A=gap["SDHD"] < gap["SDHA"],
                D_gap_less_B=gap["SDHD"] < gap["SDHB"],
                D_gap_less_C=gap["SDHD"] < gap["SDHC"],
                DIA_D_minus_other3=rn["DIA"],
                CDAP_D_minus_other3=rn["CDAP"],
                anchored_source_gap=rn["DIA"] - rn["CDAP"],
            )
        )
    tsv("results/four_gene_gap_summary.tsv", summary)
    tsv("results/six_pair_gap_values.tsv", out)
    tsv("results/SDHD_anchor_patient_values.tsv", order)
    res = {
        "four_gene": summary,
        "D_min_gap": sum(r["D_is_min_gap"] for r in order),
        "D_less_each": {g: sum(r["D_gap_less_" + g[-1]] for r in order) for g in rest},
        "anchored_gap_median": med([r["anchored_source_gap"] for r in order]),
        "anchored_gap_negative": sum(r["anchored_source_gap"] < -1e-12 for r in order),
        "note": "Anchored ordering is offset invariant; signed gene contributions under different centering are not causal fractions.",
    }
    js("anchor_receipt.json", res)
    print(json.dumps(res), flush=True)


def peptide(p):
    mem = {
        r["rna_patient_id"]: r
        for r in read(p["sources"]["membership"]["path"])
        if r["in_platform_44"] == "True"
    }
    records = {}
    needed = set()
    pp = [
        r
        for r in read(p["sources"]["paired_precursors"]["path"])
        if r["stage"] == "final"
        and r["branch"] == "stage_specific"
        and r["in_platform_44"] == "True"
    ]
    for r in pp:
        m = mem[r["rna_patient_id"]]
        for k in ["DIA_tumour_raw", "DIA_NAT_raw"]:
            needed.add((m[k], r["Precursor.Id"]))
    for r in read(p["sources"]["report"]["path"]):
        if r["Genes"] not in G:
            continue
        a = re.search(r"_HCC_([^/\\]+?)(?:\.raw)?$", r["File.Name"]).group(1)
        key = (a, r["Precursor.Id"])
        if key in needed:
            assert key not in records
            records[key] = r
    assert records.keys() == needed
    seq = collections.defaultdict(list)
    charge2 = collections.defaultdict(list)
    prec = []
    for r in pp:
        pid, g, precid, s = (
            r["rna_patient_id"],
            r["gene"],
            r["Precursor.Id"],
            r["Stripped.Sequence"],
        )
        m = mem[pid]
        t = records[(m["DIA_tumour_raw"], precid)]
        n = records[(m["DIA_NAT_raw"], precid)]
        assert (
            t["Genes"] == n["Genes"] == g
            and t["Proteotypic"] == n["Proteotypic"] == "1"
            and t["Stripped.Sequence"] == n["Stripped.Sequence"] == s
        )
        assert float(t["Precursor.Normalised"]) == float(r["T"]) and float(
            n["Precursor.Normalised"]
        ) == float(r["N"])
        for field, label in [
            ("Precursor.Quantity", "raw_field"),
            ("Precursor.Normalised", "normalised_field"),
        ]:
            a, b = float(t[field]), float(n[field])
            assert a > 0 and b > 0
            d = math.log2(a / b)
            seq[(pid, g, s, label)].append(d)
            if t["Precursor.Charge"] == "2" and n["Precursor.Charge"] == "2":
                charge2[(pid, g, s, label)].append(d)
            prec.append(
                dict(patient=pid, gene=g, sequence=s, precursor=precid, field=label, delta=d)
            )
    vals = [
        dict(patient=pid, gene=g, sequence=s, field=label, n_precursors=len(v), delta=med(v))
        for (pid, g, s, label), v in sorted(seq.items())
    ]
    tsv("results/paired_precursor_fields.tsv", prec)
    tsv("results/sequence_field_values.tsv", vals)
    pairs = []
    sums = []
    for branch, data in [("all_paired_precursors", seq), ("charge2_only", charge2)]:
        for g in G:
            peptides = sorted({s for pid, gg, s, label in data if gg == g})
            if branch == "charge2_only" and g != "SDHD":
                continue
            for a, b in itertools.combinations(peptides, 2):
                for field in ["raw_field", "normalised_field"]:
                    vv = []
                    for pid in mem:
                        x, y = data.get((pid, g, a, field)), data.get((pid, g, b, field))
                        if x and y:
                            u, v = med(x), med(y)
                            r = dict(
                                branch=branch,
                                gene=g,
                                sequence1=a,
                                sequence2=b,
                                field=field,
                                patient=pid,
                                sequence1_delta=u,
                                sequence2_delta=v,
                                residual=u - v,
                            )
                            pairs.append(r)
                            vv.append(r)
                    rs = [r["residual"] for r in vv]
                    sums.append(
                        dict(
                            branch=branch,
                            gene=g,
                            sequence1=a,
                            sequence2=b,
                            field=field,
                            n=len(vv),
                            negative=sum(sg(x) < 0 for x in rs),
                            positive=sum(sg(x) > 0 for x in rs),
                            median_residual=med(rs),
                            q25=q(rs, 0.25),
                            q75=q(rs, 0.75),
                        )
                    )
    tsv("results/all_sequence_pair_values.tsv", pairs)
    tsv("results/all_sequence_pair_summary.tsv", sums)
    cm = {}
    bygene = collections.defaultdict(list)
    for r in vals:
        bygene[(r["patient"], r["gene"], r["field"])].append(r["delta"])
    for k, v in bygene.items():
        cm[k] = med(v)
    endpoints = []
    es = []
    gene_seq = {(r["patient"], r["gene"], r["sequence"], r["field"]): r["delta"] for r in vals}
    for field in ["raw_field", "normalised_field"]:
        rr = []
        for pid in mem:
            aa = gene_seq.get((pid, "SDHD", "AASLHWTSER", field))
            bb = gene_seq.get((pid, "SDHD", "AVAMLWK", field))
            cc = cm.get((pid, "SDHC", field))
            if aa is None or bb is None or cc is None:
                continue
            x, y = cc - aa, cc - bb
            r = dict(
                field=field,
                patient=pid,
                C_minus_D_AAS=x,
                C_minus_D_AVA=y,
                both_positive=sg(x) > 0 and sg(y) > 0,
                both_negative=sg(x) < 0 and sg(y) < 0,
                mixed=sg(x) * sg(y) < 0,
            )
            rr.append(r)
            endpoints.append(r)
        es.append(
            dict(
                field=field,
                n=len(rr),
                both_positive=sum(r["both_positive"] for r in rr),
                both_negative=sum(r["both_negative"] for r in rr),
                mixed=sum(r["mixed"] for r in rr),
                AAS_positive=sum(sg(r["C_minus_D_AAS"]) > 0 for r in rr),
                AVA_positive=sum(sg(r["C_minus_D_AVA"]) > 0 for r in rr),
            )
        )
    tsv("results/CD_sequence_anchored_values.tsv", endpoints)
    tsv("results/CD_sequence_anchored_summary.tsv", es)
    focal = [r for r in sums if r["gene"] == "SDHD"]
    js(
        "peptide_receipt.json",
        {
            "SDHD": focal,
            "CD_sequence_anchor": es,
            "n_paired_precursor_records": len(pp),
            "all_sequence_pair_rows": len(pairs),
            "n_sequence_pairs": len(sums),
            "same_PR_source_mask": True,
        },
    )
    print(
        json.dumps({"SDHD": focal, "CD_sequence_anchor": es, "pair_rows": len(pairs)}), flush=True
    )


if __name__ == "__main__":
    keys = [
        "features",
        "mitomap",
        "gene_summary",
        "gene_cells",
        "membership",
        "paired_precursors",
        "report",
    ]
    R, params = setup(__doc__, keys)
    select(params)
    conditional(params)
    anchor(params)
    peptide(params)
    check_sources(params)
