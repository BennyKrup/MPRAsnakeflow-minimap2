"""Update within-insert positions in a decompressed variant TSV or BED.

Pipe the native file through this script, passing the correction manifest and
the native file basename. Compress the resulting TSV with gzip or BED with bgzip.
"""
import argparse
import csv
import sys

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("corrections")
parser.add_argument("filename", help="Original compressed filename from the manifest")
args = parser.parse_args()
with open(args.corrections, newline="") as handle:
    corrections = {
        row["key"]: (row["workflow_value"], row["assay_verified_value"])
        for row in csv.DictReader(handle, delimiter="\t")
        if row["file"] == args.filename and row["field"] == "variantPos"
    }
bed = args.filename.endswith(".bed.gz")
reader = csv.reader(sys.stdin, delimiter="\t")
writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
if bed:
    id_col, position_col = 3, 16
else:
    columns = next(reader)
    id_col, position_col = columns.index("variant_id"), columns.index("variantPos")
    writer.writerow(columns)
seen = set()
for values in reader:
    identifier = values[id_col]
    if identifier in corrections:
        old, new = corrections[identifier]
        if identifier in seen or values[position_col] != old:
            raise ValueError(f"Unexpected native value or duplicate for {identifier}")
        values[position_col] = new
        seen.add(identifier)
    writer.writerow(values)
if seen != corrections.keys():
    raise ValueError("Some corrections did not match an input row")
