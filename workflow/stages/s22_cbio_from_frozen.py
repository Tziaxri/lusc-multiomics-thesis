"""Stage 22 (code v7) - build the two cBioPortal inputs of s23 and s35 offline from the frozen snapshot.

Thesis v11.x originally fetched these from the public cBioPortal API (study lusc_tcga_pan_can_atlas_2018).
Code v7 rebuilds them from the frozen snapshot committed in Tziaxri/msc_thesis@4066a3f
(data/frozen/msc_thesis_4066a3f/thesis_v3_analysis/data/cbioportal: GISTIC2 discrete calls for 487 samples,
MC3 mutations, sample lists). No network access is needed, so the labels cannot drift with later portal releases.
Outputs (same schema as the API fetch):
  <ws>/ext/cbio_nrf2_axis.json : NFE2L2, KEAP1, CUL3 (s23)
  <ws>/ext/cbio_landscape.json : SOX2, TP63, PIK3CA, CDKN2A, PTEN, TP53 (s35)
Usage: python s22_cbio_from_frozen.py <cbioportal_snapshot_dir> <ws>
"""
import sys, os, json

SNAP, W = sys.argv[1:3]
S = "lusc_tcga_pan_can_atlas_2018"
gistic = json.load(open(os.path.join(SNAP, "gistic_panel.json")))
muts = json.load(open(os.path.join(SNAP, "mutations_panel.json")))
lists = json.load(open(os.path.join(SNAP, "genes_and_lists.json")))
sequenced = lists["lists"][f"{S}_sequenced"]
cna_samples = lists["lists"][f"{S}_cna"]


def subset(genes):
    ids = set(genes.values())
    cna = [{"sampleId": r["sampleId"], "patientId": r["patientId"], "entrezGeneId": r["entrezGeneId"],
            "value": r["alteration"]} for r in gistic if r["entrezGeneId"] in ids]
    mut = [{k: v for k, v in r.items() if not k.startswith("unique")} for r in muts if r["entrezGeneId"] in ids]
    missing = ids - {r["entrezGeneId"] for r in cna}
    if missing:
        raise ValueError(f"GISTIC snapshot lacks genes {missing}")
    return {"cna": cna, "mut": mut, "sequenced": sequenced, "cna_samples": cna_samples, "genes": genes,
            "source": f"frozen cBioPortal snapshot of {S} (Tziaxri/msc_thesis@4066a3f)"}


os.makedirs(os.path.join(W, "ext"), exist_ok=True)
axis = subset({"NFE2L2": 4780, "KEAP1": 9817, "CUL3": 8452})
land = subset({"SOX2": 6657, "TP63": 8626, "PIK3CA": 5290, "CDKN2A": 1029, "PTEN": 5728, "TP53": 7157})
json.dump(axis, open(os.path.join(W, "ext", "cbio_nrf2_axis.json"), "w"))
json.dump(land, open(os.path.join(W, "ext", "cbio_landscape.json"), "w"))
for name, d in (("nrf2_axis", axis), ("landscape", land)):
    print(name, {k: len(v) for k, v in d.items() if isinstance(v, list)})
