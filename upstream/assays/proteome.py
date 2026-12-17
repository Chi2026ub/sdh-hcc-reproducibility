"""Calculate CDAP and DIA changes in the common gene universe and stage comparisons."""

import csv, gzip, json, math, pathlib, re, statistics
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


def js(p, v):
    p = R / p
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(
        json.dumps(v, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


def tsv(p, rows, fields=None):
    p = R / p
    p.parent.mkdir(parents=True, exist_ok=True)
    rows = list(rows)
    fields = fields or list(rows[0])
    op = gzip.open if str(p).endswith(".gz") else open
    with op(p, "wt", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows({k: "" if r.get(k) is None else r.get(k, "") for k in fields} for r in rows)


def num(v, pos=False):
    try:
        x = float(v)
    except (ValueError, TypeError):
        return None
    return x if math.isfinite(x) and (not pos or x > 0) else None


def sg(x):
    return 1 if x > 1e-12 else -1 if x < -1e-12 else 0


def med(x):
    return statistics.median(x) if x else None


def quant(x, p):
    if not x:
        return None
    z = sorted(x)
    i = (len(z) - 1) * p
    lo = int(i)
    return z[lo] + (z[math.ceil(i)] - z[lo]) * (i - lo)


def rho(a, b):
    def rank(z):
        s = sorted(enumerate(z), key=lambda t: t[1])
        o = [0.0] * len(z)
        i = 0
        while i < len(s):
            j = i + 1
            while j < len(s) and s[j][1] == s[i][1]:
                j += 1
            for k in range(i, j):
                o[s[k][0]] = (i + j + 1) / 2
            i = j
        return o

    if len(a) < 3:
        return None
    x, y = rank(a), rank(b)
    mx = statistics.mean(x)
    my = statistics.mean(y)
    den = math.sqrt(sum((v - mx) ** 2 for v in x) * sum((v - my) ** 2 for v in y))
    return sum((v - mx) * (w - my) for v, w in zip(x, y)) / den if den else None


def getdata(p):
    feat = read(p["sources"]["features"]["path"])
    by = {r["gene"]: r for r in feat}
    mem = [r for r in read(p["sources"]["membership"]["path"]) if r["in_platform_44"] == "True"]
    assert len(mem) == 44
    data = {}
    ids = {}
    counts = {}
    for plat, key in [("CDAP", "CDAP_full_all"), ("final", "final_pg"), ("first", "first_pg")]:
        source = p["sources"][key]["path"]
        op = gzip.open if source.endswith(".gz") else open
        found = set()
        dups = []
        with op(source, "rt", encoding="utf-8-sig", newline="") as f:
            rd = csv.DictReader(f, delimiter="\t")
            first = rd.fieldnames[0]
            hm = (
                {
                    re.search(r"_HCC_([^/\\]+)\.raw$", h).group(1): h
                    for h in rd.fieldnames
                    if h.endswith(".raw")
                }
                if plat != "CDAP"
                else {h.rsplit(":", 1)[-1]: h for h in rd.fieldnames[1:]}
            )
            assert len(hm) == (330 if plat == "CDAP" else 124)
            for r in rd:
                g = r[first] if plat == "CDAP" else r["Genes"]
                if g not in by or (plat != "CDAP" and r["Protein.Group"] != by[g]["accession"]):
                    continue
                assert g not in found, (plat, g)
                found.add(g)
                for m in mem:
                    t = num(r[hm[m["DIA_tumour_raw"]]], plat != "CDAP")
                    n = num(r[hm[m["DIA_NAT_raw"]]], plat != "CDAP")
                    d = (
                        (t - n if plat == "CDAP" else math.log2(t) - math.log2(n))
                        if t is not None and n is not None
                        else None
                    )
                    data[(plat, g, m["rna_patient_id"])] = d
                    ids[(plat, g, m["rna_patient_id"])] = (t, n)
        counts[plat] = len(found)
    return feat, mem, data, ids, counts


def analyze(p):
    feat, mem, d, ids, counts = getdata(p)
    mc = {r["gene"]: r for r in read(p["sources"]["mitomap"]["path"])}
    pp = [r["rna_patient_id"] for r in mem]
    common = [r["rna_patient_id"] for r in mem if r["in_common_processing_41"] == "True"]
    assert len(common) == 41
    centers = {}
    centerrows = []
    for pid in pp:
        gs = [
            f["gene"]
            for f in feat
            if f["gene"] not in G
            and all(d.get((pl, f["gene"], pid)) is not None for pl in ["final", "CDAP"])
        ]
        for pl in ["final", "CDAP"]:
            centers[(pl, pid)] = med([d[(pl, g, pid)] for g in gs])
            centerrows.append(
                dict(
                    patient=pid,
                    source=pl,
                    n_reference_genes=len(gs),
                    median_delta=centers[(pl, pid)],
                )
            )
    tsv("results/patient_source_centers.tsv", centerrows)
    cells = []
    sums = []
    stages = []
    for f in feat:
        g = f["gene"]
        base = []
        proc = []
        for pid in pp:
            a, b = d.get(("final", g, pid)), d.get(("CDAP", g, pid))
            if a is None or b is None:
                continue
            ca, cb = a - centers[("final", pid)], b - centers[("CDAP", pid)]
            row = dict(
                gene=g,
                patient=pid,
                DIA=a,
                CDAP=b,
                DIA_centered=ca,
                CDAP_centered=cb,
                source_gap=a - b,
                centered_gap=ca - cb,
            )
            base.append(row)
            cells.append(row)
            z = d.get(("first", g, pid))
            if pid in common and z is not None:
                proc.append((pid, z, a, b))
        for mode in ["native", "centered"]:
            x = [r["DIA" if mode == "native" else "DIA_centered"] for r in base]
            y = [r["CDAP" if mode == "native" else "CDAP_centered"] for r in base]
            n = len(x)
            for tau in p["margins"]:
                opp = sum(sg(a) * sg(b) < 0 and abs(a) > tau and abs(b) > tau for a, b in zip(x, y))
                far = sum(
                    abs(a) > max(tau, 1e-12) and abs(b) > max(tau, 1e-12) for a, b in zip(x, y)
                )
                sums.append(
                    dict(
                        gene=g,
                        accession=f["accession"],
                        mode=mode,
                        tau=tau,
                        n=n,
                        eligible=n >= 36,
                        n_far=far,
                        opposite=opp,
                        fraction=opp / n if n else None,
                        median_DIA=med(x),
                        median_CDAP=med(y),
                        median_gap=med([a - b for a, b in zip(x, y)]),
                        rho=rho(x, y),
                        NAT_sequence_bin=(
                            "<=2"
                            if float(f["NAT_median_sequences"]) <= 2
                            else "(2,5]" if float(f["NAT_median_sequences"]) <= 5 else ">5"
                        ),
                        TM_category=f["TM_category"],
                        mitochondrial=mc[g]["status"] == "qualified",
                    )
                )
        n = len(proc)
        stages.append(
            dict(
                gene=g,
                n=n,
                eligible=n >= 36,
                first_final_opposite=sum(sg(x) * sg(y) < 0 for pid, x, y, z in proc),
                final_CDAP_opposite=sum(sg(y) * sg(z) < 0 for pid, x, y, z in proc),
                median_abs_first_final=med([abs(y - x) for pid, x, y, z in proc]),
                median_abs_final_CDAP=med([abs(y - z) for pid, x, y, z in proc]),
                rho_first_final=rho([x for pid, x, y, z in proc], [y for pid, x, y, z in proc]),
                rho_final_CDAP=rho([y for pid, x, y, z in proc], [z for pid, x, y, z in proc]),
            )
        )
    tsv("results/gene_patient_values.tsv.gz", cells)
    tsv("results/proteome_gene_summary.tsv", sums)
    tsv("results/processing_gene_summary.tsv", stages)
    strat = []
    for mode in ["native", "centered"]:
        for tau in p["margins"]:
            selected = [r for r in sums if r["eligible"] and r["mode"] == mode and r["tau"] == tau]
            for kind, key, levels in [
                ("all", None, [None]),
                ("NAT_sequences", "NAT_sequence_bin", ["<=2", "(2,5]", ">5"]),
                ("TM", "TM_category", ["0", "1", "2plus"]),
                ("mitochondrial", "mitochondrial", [False, True]),
            ]:
                for level in levels:
                    z = [r for r in selected if key is None or r[key] == level]
                    strat.append(
                        dict(
                            mode=mode,
                            tau=tau,
                            stratum=kind,
                            level="all" if key is None else level,
                            n_genes=len(z),
                            n_gene_patient=sum(r["n"] for r in z),
                            n_opposite=sum(r["opposite"] for r in z),
                            pooled_fraction=(
                                sum(r["opposite"] for r in z) / sum(r["n"] for r in z)
                                if z
                                else None
                            ),
                            median_gene_fraction=med([r["fraction"] for r in z]),
                            genes_fraction_ge_half=sum(r["fraction"] >= 0.5 for r in z),
                            median_rho=med([r["rho"] for r in z if r["rho"] is not None]),
                        )
                    )
    tsv("results/proteome_stratified_summary.tsv", strat)
    focal = []
    fs = []
    for a, b in C:
        rr = []
        for pid in common:
            x = d[("first", a, pid)] - d[("first", b, pid)]
            y = d[("final", a, pid)] - d[("final", b, pid)]
            z = d[("CDAP", a, pid)] - d[("CDAP", b, pid)]
            e = y - z
            w = y - x
            u = x - z
            assert abs(e - w - u) < 1e-12
            r = dict(
                contrast=a + "-" + b,
                patient=pid,
                first=x,
                final=y,
                CDAP=z,
                final_minus_CDAP=e,
                final_minus_first=w,
                first_minus_CDAP=u,
                first_final_opposite=sg(x) * sg(y) < 0,
                first_CDAP_opposite=sg(x) * sg(z) < 0,
                final_CDAP_opposite=sg(y) * sg(z) < 0,
            )
            focal.append(r)
            rr.append(r)
        fs.append(
            dict(
                contrast=a + "-" + b,
                n=len(rr),
                first_positive=sum(sg(r["first"]) > 0 for r in rr),
                final_positive=sum(sg(r["final"]) > 0 for r in rr),
                CDAP_positive=sum(sg(r["CDAP"]) > 0 for r in rr),
                first_final_opposite=sum(r["first_final_opposite"] for r in rr),
                first_CDAP_opposite=sum(r["first_CDAP_opposite"] for r in rr),
                final_CDAP_opposite=sum(r["final_CDAP_opposite"] for r in rr),
                median_abs_processing_shift=med([abs(r["final_minus_first"]) for r in rr]),
                median_abs_source_gap=med([abs(r["final_minus_CDAP"]) for r in rr]),
            )
        )
    tsv("results/focal_stage_patient_values.tsv", focal)
    tsv("results/focal_stage_summary.tsv", fs)
    pairs = []
    pairsummary = []
    for module in ["I", "III", "IV", "V"]:
        patt = "OXPHOS>Complex" + module + ">"
        genes = sorted(
            [
                f["gene"]
                for f in feat
                if mc[f["gene"]]["status"] == "qualified"
                and patt in re.sub(r"\s+", "", mc[f["gene"]]["MitoPathways"])
            ]
        )
        for i, a in enumerate(genes):
            for b in genes[i + 1 :]:
                xy = []
                for pid in pp:
                    v = [d.get((pl, g, pid)) for pl in ["final", "CDAP"] for g in [a, b]]
                    if all(z is not None for z in v):
                        xy.append((v[0] - v[1], v[2] - v[3]))
                n = len(xy)
                for tau in p["margins"]:
                    o = sum(sg(x) * sg(y) < 0 and abs(x) > tau and abs(y) > tau for x, y in xy)
                    pairs.append(
                        dict(
                            module=module,
                            gene1=a,
                            gene2=b,
                            n=n,
                            eligible=n >= 36,
                            tau=tau,
                            opposite=o,
                            fraction=o / n if n else None,
                        )
                    )
        for tau in p["margins"]:
            z = [r for r in pairs if r["module"] == module and r["tau"] == tau and r["eligible"]]
            pairsummary.append(
                dict(
                    module=module,
                    n_mapped_genes=len(genes),
                    tau=tau,
                    n_eligible_pairs=len(z),
                    median_fraction=med([r["fraction"] for r in z]),
                    max_fraction=max([r["fraction"] for r in z]) if z else None,
                    n_pairs_fraction_ge_half=sum(r["fraction"] >= 0.5 for r in z),
                )
            )
    tsv("results/annotated_OXPHOS_pair_summary.tsv", pairs)
    tsv("results/annotated_OXPHOS_module_summary.tsv", pairsummary)
    eligible = [r for r in stages if r["eligible"]]
    out = {
        "sources_gene_rows": counts,
        "feature_universe": len(feat),
        "available_gene_patient_cells": len(cells),
        "gene_eligible": sum(
            r["eligible"] for r in sums if r["mode"] == "native" and r["tau"] == 0
        ),
        "processing_eligible_genes": len(eligible),
        "processing_median_gene_opposition": med(
            [r["first_final_opposite"] / r["n"] for r in eligible]
        ),
        "same_cells_source_median_gene_opposition": med(
            [r["final_CDAP_opposite"] / r["n"] for r in eligible]
        ),
        "processing_median_abs_gene_change": med([r["median_abs_first_final"] for r in eligible]),
        "source_median_abs_gene_gap": med([r["median_abs_final_CDAP"] for r in eligible]),
        "focal": fs,
        "global": [r for r in strat if r["stratum"] == "all"],
        "modules": pairsummary,
    }
    js("analysis_receipt.json", out)
    print(json.dumps(out, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    keys = ["features", "membership", "mitomap", "CDAP_full_all", "final_pg", "first_pg"]
    R, params = setup(__doc__, keys)
    params["margins"] = [0, 0.1, 0.2]
    analyze(params)
    check_sources(params)
