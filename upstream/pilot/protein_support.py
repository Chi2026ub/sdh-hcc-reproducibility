"""Verify reported protein totals from pre-pruning support and mapping coefficients."""

import collections
import json
import re
from xml.etree import ElementTree as ET
import pandas as pd
from msgpack.fallback import Unpacker, TYPE_RAW


def freeze(x):
    if isinstance(x, dict):
        return tuple(sorted((freeze(k), freeze(v)) for k, v in x.items()))
    if isinstance(x, (list, tuple)):
        return tuple(map(freeze, x))
    return x


class GoInterned(Unpacker):
    def __init__(self, stream):
        self.dictionary = []
        super().__init__(
            stream,
            raw=False,
            use_list=False,
            strict_map_key=False,
            ext_hook=self.ext,
            object_pairs_hook=lambda pairs: {freeze(k): v for k, v in pairs},
        )

    def _read_header(self):
        typ, n, obj = super()._read_header()
        if typ == TYPE_RAW and len(obj) >= 3 and len(self.dictionary) < 65535:
            self.dictionary.append(obj.decode("utf-8"))
        return typ, n, obj

    def ext(self, code, data):
        assert code == -128
        return self.dictionary[int.from_bytes(data, "big")]


def protein_counts(R, OUT):
    rows = []
    multiplicities = []
    summaries = []
    for tissue in ["N", "T"]:
        pp = {}
        for _, el in ET.iterparse(R / f"postprocess/{tissue}/pp/interact.pep.xml", events=("end",)):
            if el.tag.split("}")[-1] != "spectrum_query":
                continue
            hit = el.find(".//{*}search_hit")
            if hit is not None:
                counter = collections.Counter([hit.attrib["protein"]])
                counter.update({x.attrib["protein"] for x in hit.findall("{*}alternative_protein")})
                pp[el.attrib["spectrum"]] = {
                    "scan": int(el.attrib["start_scan"]),
                    "peptide": hit.attrib["peptide"],
                    "counter": counter,
                }
            el.clear()
        with (R / f"postprocess/{tissue}/protein/.meta/pro.bin").open("rb") as stream:
            proteins = GoInterned(stream).unpack()
        inventory = pd.read_csv(R / f"results/{tissue}_scan_inventory.tsv", sep="\t")
        ms2 = set(inventory.loc[inventory["MS_order"] == 2, "scan_number"])
        final = pd.read_csv(
            R / f"postprocess/{tissue}/protein/psm.tsv", sep="\t", keep_default_na=False
        )
        ratios = collections.defaultdict(set)
        for protein in proteins:
            for key, weight in protein["SupportingSpectra"].items():
                spec = dict(key)["Spectrum"]
                coef = pp[spec]["counter"][protein["PartHeader"]]
                assert coef > 0 and weight % coef == 0
                ratios[spec].add(weight // coef)
        assert all(len(x) == 1 and next(iter(x)) >= 1 for x in ratios.values())
        assert set(final.Spectrum) <= set(ratios)
        assert all(pp[spec]["scan"] in ms2 for spec in ratios)
        expected = collections.Counter()
        for spec, values in ratios.items():
            mult = next(iter(values))
            expected.update({p: n * mult for p, n in pp[spec]["counter"].items()})
            if mult > 1:
                multiplicities.append(
                    {
                        "tissue": tissue,
                        "spectrum": spec,
                        "scan": pp[spec]["scan"],
                        "peptide": pp[spec]["peptide"],
                        "support_metadata_spectrum_multiplicity": mult,
                    }
                )
        report = pd.read_csv(
            R / f"postprocess/{tissue}/protein/protein.tsv", sep="\t", keep_default_na=False
        )
        assert {p["PartHeader"] for p in proteins} == set(report.Protein)
        for _, p in report.iterrows():
            observed = int(p["Total Spectral Count"])
            pred = expected[p["Protein"]]
            rows.append(
                {
                    "tissue": tissue,
                    "protein": p["Protein"],
                    "gene": p["Gene"],
                    "reported_Total_Spectral_Count": observed,
                    "reconstructed_PP_mapping_occurrences_times_metadata_spectrum_multiplicity": pred,
                    "match": observed == pred,
                }
            )
        log = re.sub(
            r"\x1b\[[0-9;]*m",
            "",
            (R / f"logs/{tissue}_protein_filter.log").read_text(encoding="utf-8"),
        )
        line = next(x for x in log.splitlines() if "Applying sequential FDR estimation" in x)
        original_psms = int(re.search(r"psms=(\d+)", line)[1])
        weighted = sum(next(iter(v)) for v in ratios.values())
        print(
            json.dumps(
                {
                    "tissue": tissue,
                    "weighted_spectra": weighted,
                    "sequential_log_PSMs": original_psms,
                }
            ),
            flush=True,
        )
        # Sequential FDR can further filter this logged pre-FDR population; report both stages.
        summaries.append(
            {
                "tissue": tissue,
                "unique_presync_spectra": len(ratios),
                "presync_PSM_occurrences": weighted,
                "sequential_filter_log_PSMs_before_its_FDR": original_psms,
                "extra_metadata_spectrum_occurrences": weighted - len(ratios),
                "weighted_total_equals_sequential_preFDR_log": weighted == original_psms,
            }
        )
    pd.DataFrame(rows).to_csv(
        OUT / "protein_complete_occurrence_reconciliation.tsv", sep="\t", index=False
    )
    pd.DataFrame(multiplicities).to_csv(
        OUT / "protein_support_spectrum_multiplicities.tsv", sep="\t", index=False
    )

    info = {
        "protein_rows": len(rows),
        "unexplained_count_mismatches": sum(not r["match"] for r in rows),
        "multiplicity_checks": summaries,
    }
    (OUT / "protein_complete_reconciliation.json").write_text(
        json.dumps(info, indent=2), encoding="utf-8"
    )
    if info["unexplained_count_mismatches"]:
        raise ValueError("Unexplained protein count differences")
    return info
