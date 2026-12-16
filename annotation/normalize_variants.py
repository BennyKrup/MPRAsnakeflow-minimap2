"""Normalize variant identifiers and within-insert positions in design and variant files."""
import argparse
import csv
import gzip
import io
import json
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from Bio import bgzf


def read_rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_rows(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("wb") as raw:
        with gzip.GzipFile(fileobj=raw, filename="", mode="wb", mtime=0) as zipped:
            with io.TextIOWrapper(zipped, newline="") as text:
                writer = csv.DictWriter(text, fields, delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)


def alleles(row):
    if row["SPDI"] == "NA":
        return []
    ids = json.loads(row["SPDI"])
    calls = json.loads(row["allele"])
    positions = json.loads(row["variant_pos"])
    if len(ids) != len(calls) or len(ids) != len(positions) or set(calls) - {"ref", "alt"}:
        raise ValueError(f"Inconsistent allele annotations for {row['name']}")
    return list(zip(ids, calls))


def forward(row):
    seq = row["sequence"]
    if row["strand"] == "+":
        return seq
    if row["strand"] != "-":
        raise ValueError(f"Unknown strand for {row['name']}")
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def assay_offset(row, offset, allele):
    if row["strand"] == "+":
        return offset
    return len(row["sequence"]) - offset - len(allele)


def prepare(design_path, variant_tsv, variant_bed, crosswalk, correction_path, output):
    design = read_rows(design_path)
    if not design:
        raise ValueError("Empty design file")
    lookup = {}
    for row in read_rows(crosswalk):
        key = row["assayed_SPDI"]
        canonical = row["NCBI_canonical_SPDI"]
        if row["canonical_HTTP"] != "200" or row["contextual_HTTP"] != "200":
            raise ValueError(f"Unverified SPDI for {key}")
        if canonical != row["NCBI_contextual_SPDI"] or canonical != row["local_GRCh38_contextual_SPDI"]:
            raise ValueError(f"Conflicting SPDI values for {key}")
        if key in lookup:
            raise ValueError(f"Duplicate crosswalk entry for {key}")
        lookup[key] = canonical
    if not lookup or len(lookup) != len(set(lookup.values())):
        raise ValueError("Expected a nonempty one-to-one SPDI crosswalk")
    refs = defaultdict(list)
    for row in design:
        for key, allele in alleles(row):
            if key in lookup and allele == "ref":
                refs[key].append(row)
    offsets = defaultdict(set)
    for row in design:
        entries = alleles(row)
        if not any(key in lookup for key, _ in entries):
            continue
        ids = json.loads(row["SPDI"])
        positions = json.loads(row["variant_pos"])
        for i, (key, allele) in enumerate(entries):
            if key not in lookup:
                continue
            normalized = lookup[key]
            accession, start, deleted, inserted = normalized.split(":")
            if key.split(":")[0] != accession:
                raise ValueError(f"Reference accession changed for {key}")
            candidates = set()
            for parent in refs[key]:
                if parent["chr"] != row["chr"] or parent["start"] != row["start"] or parent["end"] != row["end"]:
                    continue
                rf = forward(parent)
                offset = int(start) - int(parent["start"])
                if offset < 0 or rf[offset:offset + len(deleted)] != deleted:
                    raise ValueError(f"Reference allele mismatch for {key}")
                allele_bases = deleted if allele == "ref" else inserted
                left = rf[max(0, offset - 24):offset]
                right = rf[offset + len(deleted):offset + len(deleted) + 24]
                if len(left) != 24 or len(right) != 24:
                    raise ValueError(f"Expected 24 flanking bases on each side of {key}")
                sequence = forward(row)
                anchor = left + allele_bases + right
                index = sequence.find(anchor)
                if index >= 0 and sequence.find(anchor, index + 1) == -1:
                    candidates.add(assay_offset(row, index + len(left), allele_bases))
            if len(candidates) != 1:
                raise ValueError(f"Expected one position for {key} in {row['name']}, found {len(candidates)}")
            positions[i] = candidates.pop()
            ids[i] = normalized
            if allele == "ref":
                offsets[key].add(positions[i])
        row["variant_pos"] = json.dumps(positions, separators=(",", ":"))
        row["SPDI"] = json.dumps(ids, separators=(",", ":"))
    if offsets.keys() != lookup.keys() or any(len(s) != 1 for s in offsets.values()):
        raise ValueError("Every crosswalk entry must have one reference position in the design")
    write_rows(output / "canonical.sequence_designs.tsv.gz", design, list(design[0]))
    corrections = {}
    for entry in read_rows(correction_path):
        key = (entry["file"], entry["key"])
        if entry["field"] != "variantPos" or key in corrections:
            raise ValueError(f"Invalid or duplicate position correction for {key}")
        corrections[key] = entry
    variant_ids = []
    for source, bed in ((variant_tsv, False), (variant_bed, True)):
        with gzip.open(source, "rt") as text:
            reader = csv.reader(text, delimiter="\t")
            header = None if bed else next(reader)
            rows = list(reader)
        k = 3 if bed else header.index("variant_id")
        p = 16 if bed else header.index("variantPos")
        seen = set()
        for row in rows:
            key = row[k]
            correction = corrections.pop((source.name, key), None)
            if correction is not None:
                if row[p] != correction["workflow_value"]:
                    raise ValueError(f"Unexpected position for {key} in {source.name}")
                row[p] = correction["assay_verified_value"]
            if key not in lookup:
                continue
            seen.add(key)
            normalized = lookup[key]
            _, start, deleted, inserted = normalized.split(":")
            row[k] = normalized
            row[p] = str(next(iter(offsets[key])))
            row[-2:] = [deleted or "0", inserted or "0"]
            if bed:
                # Match MPRAlib v0.10.6's one-base display interval for an empty REF.
                row[1:3] = [start, str(int(start) + max(len(deleted), 1))]
        if seen != lookup.keys():
            raise ValueError(f"Missing crosswalk variants in {source.name}")
        ids = {r[k] for r in rows}
        if len(ids) != len(rows):
            raise ValueError(f"Duplicate normalized variant in {source.name}")
        variant_ids.append(ids)
        if bed:
            rows.sort(key=lambda r: (r[0], int(r[1]), int(r[2]), r[3]))
            with bgzf.BgzfWriter(str(output / source.name), "wb") as handle:
                for row in rows:
                    handle.write(("\t".join(row) + "\n").encode())
        else:
            write_rows(output / source.name, [dict(zip(header, r)) for r in rows], header)
    if corrections:
        raise ValueError(f"Unmatched position corrections, first entry {next(iter(corrections))}")
    if variant_ids[0] != variant_ids[1]:
        raise ValueError("The TSV and BED contain different variant identifiers")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog=(
            "Design columns include name, sequence, chr, start, end, strand, SPDI, allele and variant_pos. "
            "Provide paired reporter TSV and BED files with the same variants, REF and ALT in the last two "
            "columns, and BED variant ID and position in columns 4 and 17. "
            "The crosswalk requires assayed_SPDI, NCBI_canonical_SPDI, NCBI_contextual_SPDI, "
            "local_GRCh38_contextual_SPDI, canonical_HTTP and contextual_HTTP. "
            "The corrections table requires file (input basename), key, field (variantPos), "
            "workflow_value and assay_verified_value."
        ),
    )
    parser.add_argument("--design", required=True, type=Path, help="Input sequence design TSV")
    parser.add_argument("--variants", required=True, type=Path, help="Input reporter variant TSV.gz")
    parser.add_argument("--bed", required=True, type=Path, help="Input reporter genomic variant BED.gz")
    parser.add_argument("--crosswalk", required=True, type=Path, help="Verified SPDI crosswalk TSV")
    parser.add_argument("--corrections", required=True, type=Path, help="Within-insert position corrections TSV")
    parser.add_argument("--output", required=True, type=Path, help="Directory for the canonical design and variant files")
    args = parser.parse_args()
    inputs = {path.resolve() for path in (args.design, args.variants, args.bed, args.crosswalk, args.corrections)}
    outputs = {(args.output / name).resolve() for name in ("canonical.sequence_designs.tsv.gz", args.variants.name, args.bed.name)}
    if len(outputs) != 3 or inputs & outputs:
        parser.error("Provide distinct paths for the three output files and the inputs.")
    args.output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output) as work:
        stage = Path(work)
        prepare(args.design, args.variants, args.bed, args.crosswalk, args.corrections, stage)
        for result in stage.iterdir():
            result.replace(args.output / result.name)
