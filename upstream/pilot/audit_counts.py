"""Audit technical count reconciliation using precomputed two-file search exports."""

from pathlib import Path
import pandas as pd, numpy as np, xml.etree.ElementTree as E, json, re, argparse, collections
from xml.etree import ElementTree as ET
from protein_support import protein_counts


def native_xml(root, tissue):
    paths = [f for f in (root / "inputs" / tissue).iterdir() if f.suffix.lower() == ".pepxml"]
    if len(paths) != 1:
        raise ValueError("Expected one native pepXML file per tissue")
    return paths[0]


def tsv(p):
    return pd.read_csv(p, sep="\t", keep_default_na=False)


def xmlrows(path, stage, tissue):
    for _, el in E.iterparse(path, events=("end",)):
        if el.tag.split("}")[-1] != "spectrum_query":
            continue
        hit = el.find(".//{*}search_hit")
        if hit is not None:
            seq = hit.attrib["peptide"]
            prots = [hit.attrib["protein"]] + [
                x.attrib["protein"] for x in hit.findall("{*}alternative_protein")
            ]
            scores = {x.attrib["name"]: x.attrib["value"] for x in hit.findall("{*}search_score")}
            pr = hit.find(".//{*}peptideprophet_result")
            yield {
                "tissue": tissue,
                "stage": stage,
                "scan": int(el.attrib["start_scan"]),
                "spectrum": el.attrib["spectrum"],
                "charge": int(el.attrib["assumed_charge"]),
                "peptide": seq,
                "protein": prots[0],
                "mapped_proteins": ",".join(prots[1:]),
                "expect": scores.get("expect", ""),
                "hyperscore": scores.get("hyperscore", ""),
                "PP_probability": pr.attrib["probability"] if pr is not None else "",
            }
        el.clear()


def scanspectrum(s):
    m = re.search(r"[.](\d+)[.](\d+)[.](\d+)$", str(s))
    if not m:
        raise ValueError("Unparsed spectrum " + str(s))
    assert m[1] == m[2]
    return int(m[1])


def proteinlist(rep, alts):
    return [str(rep)] + [x.strip() for x in str(alts).split(",") if x.strip()]


def gene(protein):
    z = str(protein)
    if z.startswith("rev_") or z.startswith("Cont"):
        return ""
    parts = z.split("|")
    return parts[2].split()[0] if len(parts) >= 3 else ""


def focalgenes(rep, alts):
    return sorted({gene(p) for p in proteinlist(rep, alts)} & {"SDHA", "SDHB", "SDHC", "SDHD"})


def reconcile(R, OUT):
    checks = {}
    summaries = []
    pep_audit = []
    prot_audit = []
    unit_audit = []
    focal = []

    def write(name, rows, columns=None):
        pd.DataFrame(rows, columns=columns).to_csv(OUT / name, sep="\t", index=False)

    for tissue in ["N", "T"]:
        inventory = tsv(R / "results" / f"{tissue}_scan_inventory.tsv")
        assert inventory["scan_number"].is_unique
        assert len(inventory) == int(
            inventory["scan_number"].max() - inventory["scan_number"].min() + 1
        )
        ms2 = inventory[inventory["MS_order"] == 2].copy()
        assert (pd.to_numeric(ms2["raw_MS2_peak_count"]) >= 0).all()
        orig = list(xmlrows(native_xml(R, tissue), "MSFragger_retained_top1", tissue))
        pp = list(
            xmlrows(
                R / "postprocess" / tissue / "pp" / "interact.pep.xml",
                "PeptideProphet_export",
                tissue,
            )
        )
        allxml = orig + pp
        xmlpd = pd.DataFrame(allxml)
        xmlpd.to_csv(OUT / f"{tissue}_retained_PSM_chain.tsv", sep="\t", index=False)
        native_scans = {x["scan"] for x in orig}
        pp_scans = {x["scan"] for x in pp}
        assert native_scans <= set(ms2["scan_number"])
        assert pp_scans <= native_scans
        reconciliation = ms2.copy()
        reconciliation["native_retained_candidate"] = reconciliation["scan_number"].isin(
            native_scans
        )
        reconciliation["PP_exported"] = reconciliation["scan_number"].isin(pp_scans)
        reconciliation["native_observation_state"] = np.where(
            reconciliation["native_retained_candidate"],
            "candidate_exported",
            "no_exported_candidate_under_preprocessing_top1_expectation_limits",
        )
        for x in allxml:
            for g in focalgenes(x["protein"], x["mapped_proteins"]):
                focal.append(x | {"gene": g})
        summaries.extend(
            [
                {"tissue": tissue, "stage": "all_RAW_scans", "n": len(inventory)},
                {"tissue": tissue, "stage": "RAW_MS2_scans", "n": len(ms2)},
                {"tissue": tissue, "stage": "native_PSM_rows", "n": len(orig)},
                {"tissue": tissue, "stage": "native_unique_scan_with_hit", "n": len(native_scans)},
                {"tissue": tissue, "stage": "PP_export_rows", "n": len(pp)},
            ]
        )
        for branch in ["protein", "sepep_in"]:
            folder = R / "postprocess" / tissue / branch
            ps = tsv(folder / "psm.tsv")
            pe = tsv(folder / "peptide.tsv")
            ps["scan"] = ps["Spectrum"].map(scanspectrum)
            assert set(ps["scan"]) <= pp_scans
            reconciliation[branch + "_PSM_present"] = reconciliation["scan_number"].isin(ps["scan"])
            summaries.extend(
                [
                    {"tissue": tissue, "stage": branch + "_PSM_rows", "n": len(ps)},
                    {"tissue": tissue, "stage": branch + "_peptide_rows", "n": len(pe)},
                    {
                        "tissue": tissue,
                        "stage": branch + "_decoy_PSMs",
                        "n": ps["Protein"].str.startswith("rev_").sum(),
                    },
                ]
            )
            expected_all = ps.groupby("Peptide")["Spectrum"].nunique()
            expected = (
                ps[~ps["Protein"].str.startswith("rev_")].groupby("Peptide")["Spectrum"].nunique()
            )
            for _, row in pe.iterrows():
                observed = float(row["Spectral Count"])
                pred = int(expected.get(row["Peptide"], 0))
                pep_audit.append(
                    {
                        "tissue": tissue,
                        "branch": branch,
                        "peptide": row["Peptide"],
                        "reported_Spectral_Count": observed,
                        "PSM_unique_spectrum_count_nondecoy_policy": pred,
                        "PSM_unique_spectrum_count_including_decoys": int(
                            expected_all.get(row["Peptide"], 0)
                        ),
                        "decoy_row": str(row["Protein"]).startswith("rev_"),
                        "match": abs(observed - pred) < 1e-9,
                    }
                )
            for _, x in ps.iterrows():
                for g in focalgenes(x["Protein"], x["Mapped Proteins"]):
                    focal.append(
                        {
                            "tissue": tissue,
                            "stage": branch + "_filtered_PSM",
                            "gene": g,
                            "scan": x["scan"],
                            "spectrum": x["Spectrum"],
                            "charge": x["Charge"],
                            "peptide": x["Peptide"],
                            "protein": x["Protein"],
                            "mapped_proteins": x["Mapped Proteins"],
                            "expect": x.get("Expectation", ""),
                            "PP_probability": x.get("PeptideProphet Probability", ""),
                        }
                    )
            if branch == "protein":
                # The post-sync PSM count is a diagnostic. The protein report uses earlier support.

                pr = tsv(folder / "protein.tsv")
                counter = collections.Counter()
                for _, row in ps.iterrows():
                    for prot in proteinlist(row["Protein"], row["Mapped Proteins"]):
                        counter[prot] += 1
                for _, row in pr.iterrows():
                    obs = float(row["Total Spectral Count"])
                    pred = counter[row["Protein"]]
                    prot_audit.append(
                        {
                            "tissue": tissue,
                            "protein": row["Protein"],
                            "gene": row["Gene"],
                            "reported_Total_Spectral_Count": obs,
                            "PSM_candidate_protein_occurrences": pred,
                            "match": abs(obs - pred) < 1e-9,
                        }
                    )
                summaries.append({"tissue": tissue, "stage": "protein_report_rows", "n": len(pr)})
        reconciliation.to_csv(
            OUT / f"{tissue}_scan_to_stage_reconciliation.tsv", sep="\t", index=False
        )
        # SEPEP counts are reconstructed from the actual processed peptide membership.
        processed = pd.read_csv(
            R / "sepep_inputs" / tissue / "processed-protein-group.txt",
            sep="\t",
            index_col=0,
            keep_default_na=False,
        )
        units = tsv(R / "sepep_inputs" / tissue / "identify-sepep-and-quantified-by-sum.txt")
        exp = processed.groupby("sorted_protein_list")["Spectral Count"].sum()
        for _, row in units.iterrows():
            obs = float(row["SEPEP_Spectral_Count"])
            pred = float(exp.loc[row["sorted_protein_list"]])
            unit_audit.append(
                {
                    "tissue": tissue,
                    "protein_set": row["sorted_protein_list"],
                    "reported_SEPEP_count": obs,
                    "sum_processed_peptide_count": pred,
                    "match": abs(obs - pred) < 1e-9,
                }
            )
        # Preserve all focal filtered peptide→SEPEP memberships, with no forced gene split.
        classified = tsv(R / "sepep_inputs" / tissue / "sepepe-with-class.txt")
        for _, row in classified.iterrows():
            genes = {x.strip() for x in str(row["sorted_gene_list"]).split(",")}
            for g in sorted(genes & {"SDHA", "SDHB", "SDHC", "SDHD"}):
                members = processed[processed["sorted_protein_list"] == row["sorted_protein_list"]]
                assert len(members) > 0
                for seq, member in members.iterrows():
                    focal.append(
                        {
                            "tissue": tissue,
                            "stage": "SEPEP_after_release_FDR",
                            "gene": g,
                            "peptide": seq,
                            "protein": member["Protein"],
                            "mapped_proteins": row["sorted_protein_list"],
                            "SEPEP_label": row["SEPEP_label"],
                            "SEPEP_Spectral_Count": row["SEPEP_Spectral_Count"],
                            "peptide_Spectral_Count": member["Spectral Count"],
                            "PP_probability": member["Probability"],
                            "unit_probability_max": row["Probability"],
                        }
                    )
    mapping = tsv(R / "sepep_output/sepep_mapping_table.txt")
    matrix = tsv(R / "sepep_output/sepep_quant_matrix.txt")
    checks["mapping_labels_unique"] = bool(mapping["SEPEP_label"].is_unique)
    checks["matrix_labels_unique"] = bool(matrix["idx"].is_unique)
    roll = []
    unassigned = []
    for tissue in ["N", "T"]:
        cl = tsv(R / "sepep_inputs" / tissue / "sepepe-with-class.txt")
        q = matrix.set_index("idx")[tissue + "_SEPEP_Spectral_Count"]
        unassigned.extend(
            cl[cl["SEPEP_label"].isin(["NA", ""])].assign(tissue=tissue).to_dict("records")
        )
        expected = (
            cl[~cl["SEPEP_label"].isin(["NA", ""])]
            .groupby("SEPEP_label")["SEPEP_Spectral_Count"]
            .sum()
        )
        assert set(expected.index) <= set(q.index)
        for label, value in q.items():
            if label in expected.index:
                obs = float(value)
                pred = float(expected.loc[label])
                match = abs(obs - pred) < 1e-9
            else:
                obs = value
                pred = "NA"
                match = str(value) == "NA"
            roll.append(
                {
                    "tissue": tissue,
                    "SEPEP_label": label,
                    "matrix_count": obs,
                    "sample_filtered_count": pred,
                    "match": match,
                }
            )
    write("SEPEP_unassigned_excluded.tsv", unassigned)
    checks["unassigned_SEPEP_rows_excluded_by_release"] = len(unassigned)
    write("stage_counts.tsv", summaries)
    write("peptide_spectral_count_reconciliation.tsv", pep_audit)
    write("protein_spectral_count_reconciliation.tsv", prot_audit)
    write("SEPEP_preFDR_count_reconciliation.tsv", unit_audit)
    write("SEPEP_matrix_reconciliation.tsv", roll)
    write("SDH_evidence_ledger.tsv", focal)
    checks |= {
        "peptide_count_rows": len(pep_audit),
        "peptide_count_mismatches": sum(not x["match"] for x in pep_audit),
        "protein_count_rows": len(prot_audit),
        "naive_protein_count_mismatches": sum(not x["match"] for x in prot_audit),
        "SEPEP_preFDR_rows": len(unit_audit),
        "SEPEP_preFDR_mismatches": sum(not x["match"] for x in unit_audit),
        "SEPEP_matrix_rows": len(roll),
        "SEPEP_matrix_mismatches": sum(not x["match"] for x in roll),
        "clinical_effects_computed": False,
        "FDR_calibration_established": False,
    }
    (OUT / "reconciliation_checks.json").write_text(json.dumps(checks, indent=2), encoding="utf-8")
    if not checks["matrix_labels_unique"] or any(
        checks[k]
        for k in ("peptide_count_mismatches", "SEPEP_preFDR_mismatches", "SEPEP_matrix_mismatches")
    ):
        raise ValueError("Count mismatch. Inspect reconciliation tables before proceeding.")
    return checks


def details(R, OUT):
    rows = []
    for tissue in ["N", "T"]:
        accepted = {}
        for branch in ["protein", "sepep_in"]:
            ps = pd.read_csv(
                R / f"postprocess/{tissue}/{branch}/psm.tsv", sep="\t", keep_default_na=False
            )
            accepted[branch] = {
                (int(str(p["Spectrum"]).rsplit(".", 3)[1]), int(p["Charge"]), p["Peptide"])
                for _, p in ps.iterrows()
            }
        sources = {
            "MSFragger_native": native_xml(R, tissue),
            "PeptideProphet": R / f"postprocess/{tissue}/pp/interact.pep.xml",
        }
        for stage, path in sources.items():
            for _, el in ET.iterparse(path, events=("end",)):
                if el.tag.split("}")[-1] != "spectrum_query":
                    continue
                hit = el.find(".//{*}search_hit")
                if hit is not None:
                    proteins = [hit.attrib["protein"]] + [
                        a.attrib["protein"] for a in hit.findall("{*}alternative_protein")
                    ]
                    genes = sorted(
                        {
                            a.split("|")[2].split()[0]
                            for a in proteins
                            if not a.startswith(("rev_", "Cont")) and len(a.split("|")) >= 3
                        }
                        & {"SDHA", "SDHB", "SDHC", "SDHD"}
                    )
                    if genes:
                        scores = {
                            a.attrib["name"]: a.attrib["value"]
                            for a in hit.findall("{*}search_score")
                        }
                        prob = hit.find(".//{*}peptideprophet_result")
                        mods = hit.find("{*}modification_info")
                        key = (
                            int(el.attrib["start_scan"]),
                            int(el.attrib["assumed_charge"]),
                            hit.attrib["peptide"],
                        )
                        rows.append(
                            {
                                "tissue": tissue,
                                "stage": stage,
                                "source_pepxml": tissue + "/" + stage,
                                "genes": ",".join(genes),
                                "scan": key[0],
                                "charge": key[1],
                                "sequence": key[2],
                                "spectrum": el.attrib["spectrum"],
                                "hit_rank": hit.attrib.get("hit_rank", ""),
                                "matched_ions": hit.attrib.get("num_matched_ions", ""),
                                "total_ions": hit.attrib.get("tot_num_ions", ""),
                                "mass_difference_Da_as_exported": hit.attrib.get("massdiff", ""),
                                "precursor_neutral_mass": el.attrib.get(
                                    "precursor_neutral_mass", ""
                                ),
                                "calculated_neutral_peptide_mass": hit.attrib.get(
                                    "calc_neutral_pep_mass", ""
                                ),
                                "retention_time_sec": el.attrib.get("retention_time_sec", ""),
                                "expectation": scores.get("expect", ""),
                                "hyperscore": scores.get("hyperscore", ""),
                                "nextscore": scores.get("nextscore", ""),
                                "all_search_scores_json": json.dumps(scores, sort_keys=True),
                                "PeptideProphet_probability": (
                                    prob.attrib.get("probability", "") if prob is not None else ""
                                ),
                                "modifications_xml": (
                                    ET.tostring(mods, encoding="unicode")
                                    if mods is not None
                                    else ""
                                ),
                                "proteins": ",".join(proteins),
                                "retained_protein_branch_PSM": key in accepted["protein"],
                                "retained_SEPEP_input_PSM": key in accepted["sepep_in"],
                            }
                        )
                el.clear()
    pd.DataFrame(rows).to_csv(OUT / "SDH_spectral_details.tsv", sep="\t", index=False)


def summarize(R, OUT):
    def table(name):
        return pd.read_csv(R / name, sep="\t", keep_default_na=False)

    def genes(row):
        proteins = str(row.get("Protein", "")) + "," + str(row.get("Mapped Proteins", ""))
        return {
            s.split("|")[2].split()[0]
            for s in proteins.split(",")
            if not s.strip().startswith(("rev_", "Cont")) and len(s.split("|")) >= 3
        }

    focal = []
    for tissue in ["N", "T"]:
        ps = table(f"postprocess/{tissue}/sepep_in/psm.tsv")
        pe = table(f"postprocess/{tissue}/sepep_in/peptide.tsv")
        cl = table(f"sepep_inputs/{tissue}/sepepe-with-class.txt")
        cl = cl[~cl.SEPEP_label.isin(["NA", ""])]
        for g in ["SDHA", "SDHB", "SDHC", "SDHD"]:
            psm = ps[ps.apply(lambda x: g in genes(x), axis=1)]
            pep = pe[pe.apply(lambda x: g in genes(x), axis=1)]
            units = cl[cl.sorted_gene_list.map(lambda x: g in {a.strip() for a in x.split(",")})]
            focal.append(
                {
                    "tissue": tissue,
                    "gene": g,
                    "PSMs_in_peptide_only_branch": len(psm),
                    "peptide_report_sequences": pep.Peptide.nunique(),
                    "assigned_SEPEP_labels": units.SEPEP_label.nunique(),
                    "SEPEP_Spectral_Count": int(units.SEPEP_Spectral_Count.sum()),
                }
            )
    fd = pd.DataFrame(focal)
    fd.to_csv(OUT / "SDH_fraction1_technical_summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions by removing -O and PYTHONOPTIMIZE.")
    args.output.mkdir(parents=True, exist_ok=False)
    checks = reconcile(args.inputs, args.output)
    checks["pre_pruning_protein_support"] = protein_counts(args.inputs, args.output)
    details(args.inputs, args.output)
    summarize(args.inputs, args.output)
    (args.output / "audit_summary.json").write_text(json.dumps(checks, indent=2), encoding="utf-8")
    print(json.dumps(checks, indent=2))
