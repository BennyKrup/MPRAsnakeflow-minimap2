# Minimap2 assignment for MPRAsnakeflow

This extension adds a short-read barcode mapper to MPRAsnakeflow v0.7.2. It checks for unique full-length matches in either orientation, then uses a patched minimap2 v2.30 for the remaining reads. An edit-distance check can resolve uncertain or clipped alignments. MPRAsnakeflow pools the evidence across read splits for its standard barcode consensus and QC steps.

## Install

Use a C and C++11 compiler, make, patch, zlib development headers, and Python 3.8 or later. Build the mapper on the architecture used for assignment jobs. Run in this repository:

```sh
release_dir=$(pwd)
curl -fL https://codeload.github.com/lh3/minimap2/tar.gz/refs/tags/v2.30 -o minimap2-2.30.tar.gz
python3 build.py minimap2-2.30.tar.gz "$release_dir/bin/mpra-minimap2"
git clone --branch v0.7.2 --depth 1 https://github.com/kircherlab/MPRAsnakeflow.git
git -C MPRAsnakeflow apply "$release_dir/MPRAsnakeflow-v0.7.2-assignment.patch"
```

The builder verifies SHA-256 digests for minimap2 and its patch. The workflow patch targets MPRAsnakeflow commit `72daedcf15a0aeb28a07c2a1e02625279cb16c09`.

## Run

Under `assignments.library`, set the mapper path and the design check window. This example uses a 170-base insert starting at the first base. Adjust the window to match your design.

```yaml
design_check:
  sequence_start: 1
  sequence_length: 170
alignment_tool:
  tool: minimap2-design
  configs:
    binary: /absolute/path/to/bin/mpra-minimap2
```

The mapper accepts reference oligos up to 512 bases and fixed barcodes of 1–16 bases (A, C, G, T). Use the usual assignment input, preprocessing, support, and fraction settings. With Snakemake 8.30.0 and Conda available, run from the analysis directory:

```sh
snakemake results/assignment/library/assignment_barcodes.default.tsv.gz \
  --snakefile "$release_dir/MPRAsnakeflow/workflow/Snakefile" \
  --configfile config.yaml --cores 4 --software-deployment-method conda
```

Replace `library` and `default` with the assignment and filter names in the configuration. The accepted file contains the barcode and assigned oligo. The companion `assignment_barcodes_with_ambiguous.default.tsv.gz` retains ambiguous and unassigned calls for QC.

## Variant annotation

The [annotation scripts](annotation/) normalize SPDI identifiers and correct variant positions within assayed sequences. For input requirements, install Biopython and run `python3 annotation/normalize_variants.py --help`.

## Sources

- [MPRAsnakeflow v0.7.2](https://github.com/kircherlab/MPRAsnakeflow/tree/v0.7.2)
- [minimap2 v2.30](https://github.com/lh3/minimap2/tree/v2.30)

The upstream license notices are included alongside the patches.
