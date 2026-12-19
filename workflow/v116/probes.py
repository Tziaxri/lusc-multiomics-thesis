"""Build the tested CpG universe from the HM450 manifest and the Zhou general mask.

The hg38 manifest is used for probe exclusion. Annotation in the downstream
context and cis analysis comes from Illumina's hg19 release, linked by probe ID.
The array background is supplied as a selection diagnostic, never as the
background for testing differentially methylated positions.
"""
import argparse
from collections import Counter
import csv
import gzip
from pathlib import Path
import re
import pandas as pd


def read_mask(path):
    with gzip.open(path, "rt") as fp:
        return {r["Probe_ID"] for r in csv.DictReader(fp, delimiter="\t")
                if r["M_general"].upper() == "TRUE"}


def classify(probe, chrom, masked):
    """First exclusion in a mutually exclusive flow diagram."""
    if not re.fullmatch(r"cg[0-9]+", probe):
        return "non-CpG"
    if chrom in {"chrX", "chrY"}:
        return "sex chromosome"
    if not re.fullmatch(r"chr([1-9]|1[0-9]|2[0-2])", chrom):
        return "unmapped"
    return "masked" if masked else "test"


def build(matrix, reference):
    with matrix.open() as fp:
        next(fp)
        panel = [line.split(maxsplit=1)[0].strip('"') for line in fp]
    wanted = set(panel)
    if len(wanted) != len(panel):
        raise ValueError("Duplicated probe in molecular data")
    mask = read_mask(reference / "HM450.hg38.mask.tsv.gz")
    array = Counter()
    found = {}
    manifest = reference / "HM450.hg38.manifest.gencode.v36.tsv.gz"
    with gzip.open(manifest, "rt") as fp:
        for record in csv.DictReader(fp, delimiter="\t"):
            pid, chrom = record["probeID"], record["CpG_chrm"]
            context = re.sub("^[NS]_", "", record["CGIposition"])
            if context in {"NA", ""}:
                context = "OpenSea"
            reason = classify(pid, chrom, pid in mask)
            if reason == "test":
                array[context] += 1
            if pid in wanted:
                if pid in found:
                    raise ValueError(f"Duplicated probe in manifest {pid}")
                found[pid] = dict(cpg=pid, chr38=chrom, mask_general=pid in mask,
                                  context38=context, decision=reason)
    if set(found) != wanted:
        raise ValueError("Some panel IDs are absent from this version of the manifest")
    audit = pd.DataFrame([found[p] for p in panel])
    selected = audit.loc[audit.decision == "test", "context38"].value_counts()
    reference_counts = pd.DataFrame({"array": pd.Series(array), "tested": selected}).fillna(0).astype(int)
    reference_counts.index.name = "context38"
    return audit, reference_counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("lung", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    audit, counts = build(args.lung / "methy", args.reference)
    audit.to_csv(args.out / "probe_qc.tsv", sep="\t", index=False)
    counts.to_csv(args.out / "panel_vs_array.tsv", sep="\t")
    print(audit.decision.value_counts().to_dict(), counts.to_dict())


if __name__ == "__main__":
    main()
