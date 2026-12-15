#!/usr/bin/env python3

import csv
import json
from pathlib import Path

genes = ["PPP2R1A", "BRCA1"]
results = []

for gene in genes:
    path = Path("results") / gene / "summary.json"

    if not path.exists():
        raise SystemExit(f"Missing summary: {path}")

    summary = json.loads(path.read_text())

    if summary["gene"] != gene:
        raise SystemExit(f"Gene mismatch in {path}")

    if summary["assembly"] != "GRCh37":
        raise SystemExit(
            f"Unexpected reference assembly in {path}"
        )

    if (
        summary["BRCA_carrier_cases"]
        > summary["mapped_carrier_cases"]
    ):
        raise SystemExit(
            f"Inconsistent case counts for {gene}"
        )

    if (
        summary["BRCA_distinct_alleles"]
        > summary["distinct_sequence_alleles_with_carriers"]
    ):
        raise SystemExit(
            f"Inconsistent allele counts for {gene}"
        )

    if summary["unmapped_carrier_sample_ids"]:
        print(
            f"WARNING: {gene} has unmapped carrier samples; "
            "breast-cancer counts may be incomplete."
        )

    results.append(summary)

columns = [
    "gene",
    "assembly",
    "region",
    "vcf_records_after_multiallelic_splitting",
    "distinct_sequence_alleles_with_carriers",
    "sample_allele_calls",
    "mapped_carrier_cases",
    "BRCA_distinct_alleles",
    "BRCA_case_allele_calls",
    "BRCA_carrier_cases",
]

output = Path("results/gene_comparison.tsv")
output.parent.mkdir(parents=True, exist_ok=True)

with output.open("w", newline="") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=columns,
        delimiter="\t",
        extrasaction="ignore",
    )
    writer.writeheader()
    writer.writerows(results)

for summary in results:
    print(
        f"{summary['gene']}: "
        f"{summary['distinct_sequence_alleles_with_carriers']} "
        "distinct cohort alleles; "
        f"{summary['BRCA_distinct_alleles']} "
        "breast-cancer alleles; "
        f"{summary['BRCA_carrier_cases']} "
        "breast-cancer carrier cases"
    )

brca1 = next(
    summary
    for summary in results
    if summary["gene"] == "BRCA1"
)

if brca1["distinct_sequence_alleles_with_carriers"] == 0:
    print(
        "WARNING: No BRCA1 carrier alleles were found. "
        "Check the extracted VCF, reference interval, "
        "genotype parsing, and filters before interpreting "
        "PPP2R1A results."
    )
elif brca1["BRCA_carrier_cases"] == 0:
    print(
        "WARNING: BRCA1 calls exist, but none mapped to "
        "TCGA-BRCA. Check sample-to-case mapping and "
        "project metadata."
    )
else:
    print(
        "BRCA1 calls and breast-cancer carriers were detected. "
        "This supports—but does not independently validate—"
        "the workflow."
    )

print(f"Comparison saved to {output}")
