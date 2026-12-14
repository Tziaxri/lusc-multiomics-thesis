"""Stage 39 (code v7) - per-assay aliquot barcodes for the batch audit (s40), from the NCI GDC API.

Network stage: run once (or with REFRESH=1 in run_v12.sh) to (re)create data/frozen/gdc/gdc_aliquots.tsv; the pipeline
otherwise uses the frozen copy, so results do not depend on later GDC releases.
For each assay the GDC file records of TCGA-LUSC are queried and their associated aliquot submitter IDs kept:
  RNA         : Gene Expression Quantification, workflow 'STAR - Counts'
  methylation : Methylation Beta Value, platform 'Illumina Human Methylation 450'
  miRNA       : miRNA Expression Quantification
Barcode fields (TCGA convention): sample type = chars 14-15, analyte = char 20, plate = chars 22-25, centre = chars 27-28.
Usage: python s39_fetch_gdc_aliquots.py <out_tsv>
"""
import sys, json, datetime
import pandas as pd, requests

OUT = sys.argv[1]
API = "https://api.gdc.cancer.gov/files"


def aliquots(assay, data_type, extra=None):
    flt = {"op": "and", "content": [{"op": "=", "content": {"field": "cases.project.project_id", "value": "TCGA-LUSC"}},
                                    {"op": "=", "content": {"field": "data_type", "value": data_type}}]}
    if extra:
        flt["content"].append(extra)
    params = {"filters": json.dumps(flt), "format": "JSON", "size": "5000",
              "fields": "file_id,associated_entities.entity_submitter_id,platform,analysis.workflow_type"}
    r = requests.get(API, params=params, timeout=120); r.raise_for_status()
    rows = [{"assay": assay, "aliquot": e["entity_submitter_id"], "file_id": h["file_id"], "platform": h.get("platform"),
             "workflow": (h.get("analysis") or {}).get("workflow_type")}
            for h in r.json()["data"]["hits"] for e in h.get("associated_entities", [])]
    return pd.DataFrame(rows)


A = pd.concat([
    aliquots("rna", "Gene Expression Quantification", {"op": "=", "content": {"field": "analysis.workflow_type", "value": "STAR - Counts"}}),
    aliquots("methylation", "Methylation Beta Value", {"op": "=", "content": {"field": "platform", "value": "Illumina Human Methylation 450"}}),
    aliquots("mirna", "miRNA Expression Quantification")], ignore_index=True)
A["patient"] = A.aliquot.str[:12]; A["sample_type"] = A.aliquot.str[13:15]
A["analyte"] = A.aliquot.str[19]; A["plate"] = A.aliquot.str[21:25]; A["centre"] = A.aliquot.str[26:28]
A["retrieved"] = datetime.date.today().isoformat()
A.sort_values(["assay", "aliquot", "file_id"]).to_csv(OUT, sep="\t", index=False)
print(A.groupby("assay").agg(files=("file_id", "nunique"), aliquots=("aliquot", "nunique"), plates=("plate", "nunique")))
