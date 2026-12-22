import json
import urllib.request
import urllib.parse
import pandas as pd
import os

AUDIT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(AUDIT_ROOT, "results")

QUERIES = [
    ("STRING v12 database", "Szklarczyk STRING database 2023 protein-protein interaction"),
    ("IntAct molecular interaction database", "Orchard IntAct molecular interaction database Nucleic Acids Research"),
    ("UniProtKB database", "UniProt Consortium Nucleic Acids Research 2023"),
    ("Open Targets Platform", "Ochoa Open Targets Platform Nucleic Acids Research"),
    ("Benjamini-Hochberg FDR 1995", "Benjamini Hochberg Controlling the false discovery rate 1995"),
    ("Nadeau-Bengio 2003", "Nadeau Bengio Inference for the generalization error Machine Learning 2003"),
    ("Breiman Random Forests 2001", "Breiman Random Forests Machine Learning 2001"),
    ("Elkan Noto 2008 PU learning", "Elkan Noto Learning classifiers from only positive and unlabeled data 2008"),
    ("Barabasi Network Medicine 2011", "Barabasi Gulbahce Loscalzo Network medicine a network-based approach to human disease 2011"),
    ("Gordon 2020 SARS-CoV-2 interactome", "Gordon Jang Bouhaddou SARS-CoV-2 protein interaction map Nature 2020"),
    ("Readhead 2018 herpesvirus AD", "Readhead Haure-Mirande Multiscale analysis of independent Alzheimer's cohorts Neuron 2018"),
    ("Itzhaki 2018 HSV-1 Alzheimer", "Itzhaki Corroboration of a major role for herpes simplex virus type 1 in Alzheimer's disease 2018"),
    ("Bjornevik 2022 EBV", "Bjornevik Cortese Longitudinal analysis reveals high prevalence of Epstein-Barr virus Science 2022"),
    ("Zika neurotropism Tang 2016", "Tang Hammack Zika virus infects human cortical neural progenitors Cell Stem Cell 2016"),
    ("Degree bias PPI Schaefer 2015", "Schaefer Serrano Andrade-Navarro Correcting for ascertainment bias protein interaction networks"),
    ("GSK3B tau Alzheimer Hooper 2008", "Hooper Killick Lovestone The GSK3 hypothesis of Alzheimer's disease Journal of Neurochemistry 2008"),
    ("RIPK1 necroptosis neurodegeneration Yuan 2019", "Yuan Amin Ofengeim Necroptosis and RIPK1-mediated neuroinflammation Nature Reviews Neuroscience 2019"),
    ("LRRK2 Parkinson Alessi 2018", "Alessi Sammler LRRK2 kinase in Parkinson's disease Science 2018"),
    ("FUS ALS Vance 2009", "Vance Rogelj Mutations in FUS an RNA processing protein cause familial amyotrophic lateral sclerosis Science 2009"),
    ("APP Alzheimer Selkoe 2016", "Selkoe Hardy The amyloid hypothesis of Alzheimer's disease at 25 years EMBO Molecular Medicine 2016"),
    ("Mitochondrial Complex I Parkinson Schapira", "Schapira Mitochondrial complex I deficiency in Parkinson's disease"),
    ("CDK1 cell cycle Alzheimer", "Vincent Jicha Rosado Mitotic mechanisms in Alzheimer's disease"),
    ("COPI vesicle trafficking neurodegeneration", "COPI vesicle trafficking neurodegeneration Golgi"),
    ("COVID-19 neurological Douaud 2022", "Douaud Lee SARS-CoV-2 is associated with changes in brain structure in UK Biobank Nature 2022"),
    ("Saito PR-AUC vs ROC-AUC 2015", "Saito Rehmsmeier The precision-recall plot is more informative than the ROC plot PLOS ONE 2015"),
    ("Brier score 1950", "Brier Verification of forecasts expressed in terms of probability Monthly Weather Review 1950"),
    ("StratifiedGroupKFold / homology bias Park 2012", "Park Marcotte Flaws in evaluation schemes for pair-input computational predictions Nature Methods 2012"),
    ("Vidal interactome networks 2011", "Vidal Cusick Barabasi Interactome networks and human disease Cell 2011"),
]

def query_crossref(q):
    url = "https://api.crossref.org/works?rows=1&query.bibliographic=" + urllib.parse.quote(q)
    req = urllib.request.Request(url, headers={"User-Agent": "NeuroViroAudit/1.0 (mailto:research@example.org)"})
    with urllib.request.urlopen(req, timeout=15) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    items = data.get("message", {}).get("items", [])
    if not items:
        return None
    it = items[0]
    authors = it.get("author", [])
    if not authors:
        return None
    auth_strs = []
    for a in authors[:3]:
        fam = a.get("family", "")
        giv = a.get("given", "")
        init = " ".join([p[0] + "." for p in giv.split() if p])
        if fam:
            auth_strs.append(f"{fam}, {init}".strip())
    if len(authors) > 3:
        auth_line = ", ".join(auth_strs) + ", et al."
    elif len(auth_strs) > 1:
        auth_line = ", ".join(auth_strs[:-1]) + ", & " + auth_strs[-1]
    else:
        auth_line = auth_strs[0]

    year = None
    for key in ["published-print", "published-online", "issued"]:
        dp = it.get(key, {}).get("date-parts", [])
        if dp and dp[0]:
            year = dp[0][0]
            break
    title = (it.get("title") or [""])[0].replace("\n", " ").strip()
    journal = (it.get("container-title") or [""])[0].replace("\n", " ").strip()
    vol = it.get("volume", "")
    page = it.get("page", "")
    doi = it.get("DOI", "")
    if not (year and title and journal and doi):
        return None
    return {
        "auth_line": auth_line,
        "year": year,
        "title": title,
        "journal": journal,
        "volume": vol,
        "page": page,
        "doi": doi
    }

def main():
    rows = []
    seen_dois = set()
    for tag, q in QUERIES:
        try:
            res = query_crossref(q)
            if res and res["doi"].lower() not in seen_dois:
                seen_dois.add(res["doi"].lower())
                vol_page = ""
                if res["volume"] and res["page"]:
                    vol_page = f", {res['volume']}, {res['page']}"
                elif res["volume"]:
                    vol_page = f", {res['volume']}"
                apa = f"{res['auth_line']} ({res['year']}). {res['title']}. *{res['journal']}*{vol_page}. https://doi.org/{res['doi']}"
                rows.append({"Tag": tag, "DOI": res["doi"], "APA": apa})
                print(f"OK [{tag}]: {res['doi']}")
            else:
                print(f"SKIP [{tag}]")
        except Exception as e:
            print(f"ERR [{tag}]: {e}")
    pd.DataFrame(rows).to_csv(os.path.join(RES, "verified_extra_refs.csv"), index=False)
    print(f"Saved {len(rows)} verified extra refs.")

if __name__ == "__main__":
    main()
