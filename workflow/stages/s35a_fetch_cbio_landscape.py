"""Fetch GISTIC2 calls (SOX2, TP63, PIK3CA, CDKN2A, PTEN, TP53) and MC3 mutations (TP53, CDKN2A, PTEN) for the TCGA PanCancer Atlas
LUSC study from the public cBioPortal REST API (thesis v11.3). Writes <ws>/ext/cbio_landscape.json, the input of stage s35.
Usage: python s35a_fetch_cbio_landscape.py <ws>"""
import sys, os, json, urllib.request
W = sys.argv[1]; API = "https://www.cbioportal.org/api"; S = "lusc_tcga_pan_can_atlas_2018"
def call(path, body=None, params=""):
    req = urllib.request.Request(API + path + params, data=None if body is None else json.dumps(body).encode(),
                                 headers={"Content-Type": "application/json", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as f: return json.load(f)
genes = {"SOX2": 6657, "TP63": 8626, "PIK3CA": 5290, "CDKN2A": 1029, "PTEN": 5728, "TP53": 7157}
out = {"cna": call(f"/molecular-profiles/{S}_gistic/discrete-copy-number/fetch", {"sampleListId": f"{S}_cna", "entrezGeneIds": list(genes.values())},
                   "?discreteCopyNumberEventType=ALL&projection=SUMMARY"),
       "mut": call(f"/molecular-profiles/{S}_mutations/mutations/fetch", {"sampleListId": f"{S}_sequenced", "entrezGeneIds": [7157, 1029, 5728]}, "?projection=SUMMARY"),
       "sequenced": call(f"/sample-lists/{S}_sequenced/sample-ids"), "cna_samples": call(f"/sample-lists/{S}_cna/sample-ids"), "genes": genes,
       "source": f"cBioPortal API {S}"}
os.makedirs(os.path.join(W, "ext"), exist_ok=True); json.dump(out, open(os.path.join(W, "ext", "cbio_landscape.json"), "w"))
print({k: len(v) for k, v in out.items() if isinstance(v, list)})
