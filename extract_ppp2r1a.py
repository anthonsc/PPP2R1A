#!/usr/bin/env python3

import argparse
import csv
import json
import re
import subprocess
import threading
from collections import defaultdict
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import requests

GDC = "https://api.gdc.cancer.gov"
VCF_UUID = "0fbc9ce6-aed8-4bc6-a24f-9cf8229654a1"
INDEX_UUID = "672b862d-da2b-4d51-94e3-a2c7a52ac3fb"
VCF_NAME = "PCA.r1.TCGAbarcode.merge.tnSwapCorrected.10389.vcf.gz"


def get_json(url, **kwargs):
    response = requests.get(
        url,
        timeout=120,
        allow_redirects=False,
        **kwargs,
    )
    if response.status_code != 200:
        raise RuntimeError(
            f"Request failed: HTTP {response.status_code} for {url}"
        )
    return response.json()


def write_tsv(path, columns, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(columns)
        writer.writerows(rows)


def case_from_sample(sample):
    normalized = sample.replace(".", "-")
    match = re.match(
        r"^(TCGA-[A-Za-z0-9]{2}-[A-Za-z0-9]{4})(?:-|$)",
        normalized,
    )
    return match.group(1).upper() if match else None


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Extract PPP2R1A or BRCA1 from the controlled-access "
            "PanCanAtlas germline VCF and count TCGA-BRCA carriers."
        )
    )
    parser.add_argument(
        "--gene",
        default="PPP2R1A",
        choices=["PPP2R1A", "BRCA1"],
        help="Gene to extract and count",
    )
    parser.add_argument("--token-file", required=True)
    parser.add_argument(
        "--out",
        help="Output directory; default: results/<gene>",
    )
    parser.add_argument(
        "--sample-case-map",
        help="Optional TSV with columns sample and case_id",
    )
    args = parser.parse_args()
    gene_symbol = args.gene

    out = Path(args.out or f"results/{gene_symbol}").resolve()
    out.mkdir(parents=True, exist_ok=True)

    token = Path(args.token_file).read_text().strip()
    if not token or "\n" in token or "\r" in token:
        raise RuntimeError(
            "Token file is empty or has an unexpected format."
        )

    auth = {"X-Auth-Token": token}

    # Source VCF coordinates are GRCh37.
    gene = get_json(
        (
            "https://grch37.rest.ensembl.org/lookup/symbol/"
            f"homo_sapiens/{gene_symbol}"
        ),
        headers={"Accept": "application/json"},
    )
    if gene.get("assembly_name") != "GRCh37":
        raise RuntimeError("Gene lookup did not return GRCh37.")

    chromosome = str(gene["seq_region_name"])
    start = int(gene["start"])
    end = int(gene["end"])

    (out / f"{gene_symbol}_GRCh37.json").write_text(
        json.dumps(gene, indent=2)
    )

    # Download the companion tabix index, not the entire VCF.
    index_path = out / f"{VCF_NAME}.tbi"
    if not index_path.exists():
        with requests.get(
            f"{GDC}/data/{INDEX_UUID}",
            headers=auth,
            stream=True,
            timeout=120,
            allow_redirects=False,
        ) as response:
            if response.status_code != 200:
                raise RuntimeError(
                    "Index download failed: "
                    f"HTTP {response.status_code}"
                )

            temporary = index_path.with_suffix(".download")
            with open(temporary, "wb") as handle:
                for chunk in response.iter_content(1024 * 1024):
                    if chunk:
                        handle.write(chunk)
            temporary.replace(index_path)

    # Loopback-only bridge for authenticated HTTP range requests.
    # The token is sent only to the fixed GDC endpoint.
    class Bridge(BaseHTTPRequestHandler):
        def log_message(self, *_):
            pass

        def do_GET(self):
            if self.path != f"/{VCF_NAME}":
                self.send_error(404)
                return

            requested_range = self.headers.get("Range")
            headers = {
                **auth,
                "Accept-Encoding": "identity",
                "Range": requested_range or "bytes=0-",
            }

            try:
                with requests.get(
                    f"{GDC}/data/{VCF_UUID}",
                    headers=headers,
                    stream=True,
                    timeout=(30, 120),
                    allow_redirects=False,
                ) as response:
                    if response.status_code != 206:
                        self.send_error(
                            502,
                            "GDC did not return HTTP 206 for the "
                            "range request "
                            f"(returned {response.status_code}).",
                        )
                        return

                    self.send_response(
                        206 if requested_range else 200
                    )
                    for key in ("Content-Length", "Content-Type"):
                        if key in response.headers:
                            self.send_header(
                                key, response.headers[key]
                            )

                    if (
                        requested_range
                        and "Content-Range" in response.headers
                    ):
                        self.send_header(
                            "Content-Range",
                            response.headers["Content-Range"],
                        )

                    self.send_header("Accept-Ranges", "bytes")
                    self.end_headers()

                    try:
                        for chunk in response.iter_content(
                            64 * 1024
                        ):
                            if chunk:
                                self.wfile.write(chunk)
                    except (
                        BrokenPipeError,
                        ConnectionResetError,
                    ):
                        pass

            except requests.RequestException:
                self.close_connection = True

    server = ThreadingHTTPServer(("127.0.0.1", 0), Bridge)
    server.daemon_threads = True
    threading.Thread(
        target=server.serve_forever,
        daemon=True,
    ).start()

    port = server.server_address[1]
    remote = f"http://127.0.0.1:{port}/{VCF_NAME}"

    # HTSlib notation: remote VCF with a local index.
    indexed_remote = f"{remote}##idx##{index_path}"
    region_vcf = out / f"{gene_symbol}.GRCh37.vcf.gz"

    try:
        result = subprocess.run(
            ["bcftools", "index", "-s", indexed_remote],
            check=True,
            capture_output=True,
            text=True,
        )
        contigs = {
            line.split("\t")[0]
            for line in result.stdout.splitlines()
            if line
        }

        if chromosome in contigs:
            contig = chromosome
        elif f"chr{chromosome}" in contigs:
            contig = f"chr{chromosome}"
        else:
            raise RuntimeError(
                f"Chromosome {chromosome} not found "
                "in the VCF index."
            )

        region = f"{contig}:{start}-{end}"
        print(
            f"Extracting {gene_symbol}, GRCh37 gene span: "
            f"{region}"
        )

        subprocess.run(
            [
                "bcftools", "view",
                "-r", region,
                "--regions-overlap", "1",
                "-Oz",
                "-o", str(region_vcf),
                indexed_remote,
            ],
            check=True,
        )
    finally:
        server.shutdown()
        server.server_close()

    subprocess.run(
        ["bcftools", "index", "-f", "-t", str(region_vcf)],
        check=True,
    )

    # Split multiallelic records for allele-specific counting.
    # This does not perform reference-based left-normalization.
    split_vcf = out / f"{gene_symbol}.GRCh37.split.vcf.gz"
    subprocess.run(
        [
            "bcftools", "norm",
            "-m", "-any",
            "-Oz",
            "-o", str(split_vcf),
            str(region_vcf),
        ],
        check=True,
    )
    subprocess.run(
        ["bcftools", "index", "-f", "-t", str(split_vcf)],
        check=True,
    )

    # Obtain public TCGA-BRCA case metadata.
    filters = {
        "op": "=",
        "content": {
            "field": "project.project_id",
            "value": "TCGA-BRCA",
        },
    }
    payload = get_json(
        f"{GDC}/cases",
        params={
            "filters": json.dumps(filters),
            "fields": (
                "case_id,submitter_id,project.project_id"
            ),
            "size": 10000,
            "format": "JSON",
        },
    )

    data = payload["data"]
    if data["pagination"]["total"] > len(data["hits"]):
        raise RuntimeError(
            "BRCA metadata response was truncated."
        )

    brca_cases = {
        hit["submitter_id"].upper()
        for hit in data["hits"]
    }
    (out / "brca_case_metadata.json").write_text(
        json.dumps(payload, indent=2)
    )

    sample_map = {}
    if args.sample_case_map:
        with open(args.sample_case_map) as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if not {"sample", "case_id"}.issubset(
                set(reader.fieldnames or [])
            ):
                raise RuntimeError(
                    "Sample mapping must contain columns "
                    "'sample' and 'case_id'."
                )
            for row in reader:
                sample_map[row["sample"]] = (
                    row["case_id"].upper()
                )

    carriers = defaultdict(set)
    event_rows = set()
    unmapped = set()

    process = subprocess.Popen(
        ["bcftools", "view", "-Ov", str(split_vcf)],
        stdout=subprocess.PIPE,
        text=True,
    )

    samples = []
    records = 0

    for line in process.stdout:
        if line.startswith("##"):
            continue

        if line.startswith("#CHROM"):
            samples = line.rstrip("\n").split("\t")[9:]
            continue

        if line.startswith("#"):
            continue

        records += 1
        fields = line.rstrip("\n").split("\t")
        chrom, pos, _, ref, alt, _, site_filter = fields[:7]

        # Include PASS/unfiltered sequence alleles only.
        # Exclude symbolic SV/CNV and spanning deletion records.
        if (
            site_filter not in {"PASS", "."}
            or alt in {".", "*"}
            or any(char in alt for char in "<>[]")
        ):
            continue

        format_keys = fields[8].split(":")
        if "GT" not in format_keys:
            continue
        gt_index = format_keys.index("GT")
        key = (chrom, pos, ref, alt)

        for sample, values in zip(samples, fields[9:]):
            components = values.split(":")
            if gt_index >= len(components):
                continue

            genotype = components[gt_index]
            alleles = re.split(r"[/|]", genotype)

            # Ignore missing and partially missing genotypes.
            if "." in alleles or "1" not in alleles:
                continue

            carriers[key].add(sample)
            case = (
                sample_map.get(sample)
                or case_from_sample(sample)
            )

            if not case:
                unmapped.add(sample)

            event_rows.add(
                (
                    sample,
                    case or "",
                    chrom,
                    pos,
                    ref,
                    alt,
                    genotype,
                    site_filter,
                    "yes" if case in brca_cases else "no",
                )
            )

    if process.wait() != 0:
        raise RuntimeError(
            "bcftools failed while reading the extracted VCF."
        )

    rows = sorted(event_rows)
    brca_rows = [row for row in rows if row[-1] == "yes"]

    columns = [
        "sample",
        "case_id",
        "chrom",
        "pos",
        "ref",
        "alt",
        "GT",
        "FILTER",
        "TCGA_BRCA",
    ]
    write_tsv(
        out / "all_carrier_calls.tsv", columns, rows
    )
    write_tsv(
        out / "brca_carrier_calls.tsv", columns, brca_rows
    )
    write_tsv(
        out / "variant_counts.tsv",
        ["chrom", "pos", "ref", "alt", "carrier_samples"],
        [
            (*key, len(value))
            for key, value in sorted(carriers.items())
        ],
    )

    breast_cases = sorted({row[1] for row in brca_rows})
    (out / "brca_carrier_cases.txt").write_text(
        "".join(f"{case}\n" for case in breast_cases)
    )

    brca_samples = sorted({row[0] for row in brca_rows})
    sample_file = out / "brca_carrier_samples.txt"
    sample_file.write_text(
        "".join(f"{sample}\n" for sample in brca_samples)
    )

    brca_vcf = (
        out / f"{gene_symbol}.BRCA.carriers.vcf.gz"
    )

    if brca_samples:
        # Match the sequence-allele and site-filter rules used
        # above. TSV files remain the authoritative counts.
        expression = (
            '(FILTER="PASS" || FILTER=".")'
            ' && GT="alt"'
            ' && ALT!="*"'
            ' && ALT!="."'
            ' && ALT!~"[<>\\[\\]]"'
        )
        subprocess.run(
            [
                "bcftools", "view",
                "-S", str(sample_file),
                "-i", expression,
                "-Oz",
                "-o", str(brca_vcf),
                str(split_vcf),
            ],
            check=True,
        )
        subprocess.run(
            [
                "bcftools", "index",
                "-f", "-t", str(brca_vcf),
            ],
            check=True,
        )
    else:
        # Avoid leaving an old carrier VCF after a rerun
        # that now finds no qualifying breast-cancer carriers.
        for stale in (
            brca_vcf,
            Path(str(brca_vcf) + ".tbi"),
            Path(str(brca_vcf) + ".csi"),
        ):
            if stale.exists():
                stale.unlink()

    summary = {
        "gene": gene_symbol,
        "assembly": "GRCh37",
        "region": region,
        "vcf_records_after_multiallelic_splitting": records,
        "distinct_sequence_alleles_with_carriers": len(
            carriers
        ),
        "sample_allele_calls": len({
            (r[0], r[2], r[3], r[4], r[5])
            for r in rows
        }),
        "carrier_samples": len({r[0] for r in rows}),
        "mapped_carrier_cases": len({
            r[1] for r in rows if r[1]
        }),
        "BRCA_case_allele_calls": len({
            (r[1], r[2], r[3], r[4], r[5])
            for r in brca_rows
        }),
        "BRCA_carrier_cases": len(breast_cases),
        "BRCA_distinct_alleles": len({
            (r[2], r[3], r[4], r[5])
            for r in brca_rows
        }),
        "unmapped_carrier_sample_ids": sorted(unmapped),
        "filters": (
            "PASS or unfiltered '.'; fully called alternate "
            "GT; sequence alleles only; no additional "
            "genotype-quality filter"
        ),
    }

    (out / "summary.json").write_text(
        json.dumps(summary, indent=2)
    )
    print(json.dumps(summary, indent=2))

    if unmapped:
        print(
            "\nWARNING: Some carrier sample IDs could not "
            "be mapped to TCGA cases. BRCA counts may be "
            "incomplete. Supply --sample-case-map and rerun."
        )


if __name__ == "__main__":
    main()
