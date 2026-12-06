"""Offline stand-ins for ClinicalTrials.gov, PubMed and the Claude API (made-up NCT ids)."""
import copy
import gzip

import numpy as np
import requests
from types import SimpleNamespace


def study(nct, title, conditions, interventions, summary, status="RECRUITING", phases=("PHASE3",),
          update="2026-11-20", study_type="INTERVENTIONAL", eligibility="", has_results=False, arms=None):
    s = _study(nct, title, conditions, interventions, summary, status, phases, update, study_type, eligibility, has_results)
    if arms:
        s["protocolSection"]["armsInterventionsModule"]["armGroups"] = [
            {"label": f"Arm {i}", "interventionNames": names} for i, names in enumerate(arms)]
    return s


def _study(nct, title, conditions, interventions, summary, status, phases, update, study_type, eligibility, has_results):
    return {
        "protocolSection": {
            "identificationModule": {"nctId": nct, "briefTitle": title, "officialTitle": title + " (official)"},
            "statusModule": {"overallStatus": status, "startDateStruct": {"date": "2025-03"},
                             "primaryCompletionDateStruct": {"date": "2027-06"},
                             "lastUpdatePostDateStruct": {"date": update}},
            "sponsorCollaboratorsModule": {"leadSponsor": {"name": "Test University", "class": "OTHER"}},
            "conditionsModule": {"conditions": conditions},
            "designModule": {"studyType": study_type, "phases": list(phases), "enrollmentInfo": {"count": 120}},
            "armsInterventionsModule": {"interventions": [{"type": "DRUG", "name": n} for n in interventions]},
            "outcomesModule": {"primaryOutcomes": [{"measure": "Complete clearance", "timeFrame": "Week 8"}]},
            "eligibilityModule": {"eligibilityCriteria": eligibility},
            "contactsLocationsModule": {"locations": [{"country": "United States"}, {"country": "Australia"}]},
            "descriptionModule": {"briefSummary": summary},
        },
        "hasResults": has_results,
    }


STUDIES = [
    study("NCT90000001", "Tirbanibulin 1% on a 100 cm2 field of actinic keratosis",
          ["Actinic Keratosis"], ["Tirbanibulin ointment 1%"],
          "Field treatment of Olsen grade I-II actinic keratoses on the face or scalp of sun-damaged skin."),
    study("NCT90000002", "Neoadjuvant cemiplimab before surgery for resectable cutaneous squamous cell carcinoma",
          ["Cutaneous Squamous Cell Carcinoma"], ["Cemiplimab"],
          "Patients with stage II-IV resectable cSCC receive cemiplimab before surgery.", phases=("PHASE2",),
          arms=[["Drug: Cemiplimab", "Procedure: Surgery"]]),
    study("NCT90000003", "Nicotinamide for skin cancer chemoprevention in kidney transplant recipients",
          ["Keratinocyte Carcinoma", "Actinic Keratosis"], ["Nicotinamide 500 mg"],
          "Oral nicotinamide twice daily to prevent new keratinocyte cancers.",
          eligibility="Kidney transplant recipients on immunosuppression."),
    study("NCT90000004", "Gene expression in sun-protected versus sun-damaged skin and actinic keratosis",
          ["Actinic Keratosis", "Photoaging"], [],
          "Biopsies of buttock skin (sun-protected), forearm skin (photodamaged) and AK lesions are compared.",
          study_type="OBSERVATIONAL", phases=(), status="COMPLETED", has_results=True),
    study("NCT90000005", "Calcipotriene plus 5-fluorouracil for field cancerization",
          ["Actinic Keratosis"], ["Calcipotriene 0.005% + fluorouracil 5% cream"],
          "Four-day field therapy to the scalp and face; follow-up for cSCC development.",
          status="ACTIVE_NOT_RECRUITING",
          arms=[["Drug: Calcipotriene 0.005% + fluorouracil 5% cream"], ["Drug: Vaseline + fluorouracil 5% cream"],
                ["Drug: Calcipotriene", "Drug: Fluorouracil", "Drug: Placebo"]]),
]

PUBMED_XML = """<?xml version="1.0"?>
<PubmedArticleSet>
 <PubmedArticle><MedlineCitation><PMID>99000001</PMID><Article>
  <Journal><JournalIssue><PubDate><Year>2026</Year><Month>Mar</Month></PubDate></JournalIssue><Title>Test Journal of Dermatology</Title></Journal>
  <ArticleTitle>Neoadjuvant cemiplimab in resectable cutaneous squamous cell carcinoma</ArticleTitle>
  <Abstract><AbstractText Label="BACKGROUND">Cutaneous SCC.</AbstractText><AbstractText Label="RESULTS">Pathologic complete response in half of patients.</AbstractText></Abstract>
  <PublicationTypeList><PublicationType>Clinical Trial, Phase II</PublicationType></PublicationTypeList>
  <DataBankList><DataBank><DataBankName>ClinicalTrials.gov</DataBankName><AccessionNumberList><AccessionNumber>NCT90000002</AccessionNumber></AccessionNumberList></DataBank></DataBankList>
 </Article><MeshHeadingList><MeshHeading><DescriptorName>Carcinoma, Squamous Cell</DescriptorName></MeshHeading></MeshHeadingList></MedlineCitation>
 <PubmedData><ArticleIdList><ArticleId IdType="doi">10.0000/test.1</ArticleId></ArticleIdList></PubmedData></PubmedArticle>
 <PubmedArticle><MedlineCitation><PMID>99000002</PMID><Article>
  <Journal><JournalIssue><PubDate><MedlineDate>2025 Nov-Dec</MedlineDate></PubDate></JournalIssue><Title>Photodermatology Test</Title></Journal>
  <ArticleTitle>Daylight photodynamic therapy versus cryotherapy for actinic keratosis on photodamaged skin</ArticleTitle>
  <Abstract><AbstractText>Randomised split-face trial (NCT90000001 cohort comparison) of daylight PDT and cryotherapy.</AbstractText></Abstract>
  <PublicationTypeList><PublicationType>Randomized Controlled Trial</PublicationType></PublicationTypeList>
 </Article></MedlineCitation><PubmedData><ArticleIdList/></PubmedData></PubmedArticle>
</PubmedArticleSet>"""


# ---------------------------------------------------------------- GEO
def _soft(samples):
    out = []
    for gsm, title, source, chars in samples:
        out += [f"^SAMPLE = {gsm}", f"!Sample_title = {title}", f"!Sample_source_name_ch1 = {source}",
                "!Sample_organism_ch1 = Homo sapiens", "!Sample_library_strategy = RNA-Seq"]
        out += [f"!Sample_characteristics_ch1 = {c}" for c in chars]
    return "\n".join(out) + "\n"


GEO_SAMPLES = {
    # matched SP / SE / AK / cSCC from 3 patients, encoded only in titles
    "GSE90001": [(f"GSM9{p}{i}", f"P{p}_{t}", "skin biopsy", [])
                 for p in (1, 2, 3) for i, t in enumerate(["SP", "SE", "AK", "SCC"])],
    # labels in characteristics, patient ids with leading zeros, plus a cell line
    "GSE90002": [
        ("GSM8001", "biopsy 1", "skin", ["tissue: sun-protected skin (buttock)", "patient id: 01"]),
        ("GSM8002", "biopsy 2", "skin", ["tissue: actinic keratosis", "patient id: 1"]),
        ("GSM8003", "biopsy 3", "skin", ["tissue: sun-protected skin (buttock)", "patient id: 02"]),
        ("GSM8004", "biopsy 4", "skin", ["tissue: actinic keratosis", "patient id: 2"]),
        ("GSM8005", "HaCaT control", "HaCaT cell line", ["cell type: keratinocyte"]),
    ],
    # unclear labels -> needs Claude
    "GSE90004": [
        ("GSM7001", "N-a", "skin", []), ("GSM7002", "L-a", "skin", []),
        ("GSM7003", "N-b", "skin", []), ("GSM7004", "L-b", "skin", []),
    ],
}
GEO_SAMPLES["GSE90003"] = GEO_SAMPLES["GSE90002"] + [("GSM8006", "biopsy 6", "skin", ["tissue: actinic keratosis", "patient id: 3"])]

GEO_SUMMARY = {
    "uids": ["200090001", "200090002", "200090003", "200090004"],
    "200090001": {"accession": "GSE90001", "entrytype": "GSE", "title": "Progression from SP skin to cSCC",
                  "summary": "Matched biopsies.", "gdstype": "Expression profiling by high throughput sequencing",
                  "gpl": "24676", "n_samples": 12, "taxon": "Homo sapiens", "pdat": "2025/02/01",
                  "pubmedids": ["99000001"], "ftplink": "ftp://example/GSE90001"},
    "200090002": {"accession": "GSE90002", "entrytype": "GSE", "title": "SP skin vs AK",
                  "summary": "Paired.", "gdstype": "Expression profiling by array", "gpl": "17586",
                  "n_samples": 5, "taxon": "Homo sapiens", "pdat": "2024/05/01", "pubmedids": []},
    "200090003": {"accession": "GSE90003", "entrytype": "GSE", "title": "SuperSeries", "summary": "",
                  "gdstype": "Expression profiling by array", "gpl": "17586", "n_samples": 6,
                  "taxon": "Homo sapiens", "pdat": "2024/05/01", "pubmedids": []},
    "200090004": {"accession": "GSE90004", "entrytype": "GSE", "title": "Lesional vs non-lesional",
                  "summary": "N = non-lesional sun-exposed skin, L = actinic keratosis; a and b are two donors.",
                  "gdstype": "Expression profiling by array", "gpl": "570", "n_samples": 4,
                  "taxon": "Homo sapiens", "pdat": "2023/01/01", "pubmedids": []},
}


# ---------------------------------------------------------------- expression fixtures
FILLER = [f"GENE{i}" for i in range(1200)]
STAGE_LEVEL = {"SP": 0.0, "SE": 1.0, "AK": 2.0, "SCC": 3.5}
_rng = np.random.default_rng(1)


def _gz(text):
    return gzip.compress(text.encode())


def _rnaseq_tpm():
    """GSE90001: KRT17 rises SP < SE < AK < SCC in every patient (TPM, linear scale)."""
    cols = [g[0] for g in GEO_SAMPLES["GSE90001"]]
    titles = [g[1] for g in GEO_SAMPLES["GSE90001"]]
    lines = ["GeneID\t" + "\t".join(cols)]
    krt = [2 ** (4 + STAGE_LEVEL[t.split("_")[1]] + _rng.normal(0, .2)) - 1 for t in titles]
    lines.append("3872\t" + "\t".join(f"{v:.2f}" for v in krt))
    lines.append("7157\t" + "\t".join(f"{2 ** (5 + _rng.normal(0, .3)):.2f}" for _ in cols))
    for i in range(20):
        lines.append(f"{100000 + i}\t" + "\t".join(f"{_rng.uniform(1, 50):.2f}" for _ in cols))
    return "\n".join(lines) + "\n"


HUMAN_ANNOT = ("GeneID\tSymbol\tDescription\tSynonyms\n3872\tKRT17\tkeratin 17\tPC2|PCHC1\n"
               "7157\tTP53\ttumor protein p53\tP53|LFS1\n" +
               "100000\tGENE0\tfiller\tTP53\n" +   # an alias that is another gene's official symbol: must be ignored
               "".join(f"{100000 + i}\tGENE{i}\tfiller\t\n" for i in range(1, 20)))


def _series_matrix(gse, gpl, probes, values):
    cols = [g[0] for g in GEO_SAMPLES[gse]]
    out = [f'!Series_geo_accession\t"{gse}"', f'!Series_platform_id\t"{gpl}"', "!series_matrix_table_begin",
           '"ID_REF"\t' + "\t".join(f'"{c}"' for c in cols)]
    for pr, row in zip(probes, values):
        out.append(f'"{pr}"\t' + "\t".join(f"{v:.4f}" for v in row))
    out.append("!series_matrix_table_end")
    return "\n".join(out) + "\n"


def _gse90002_matrix():
    """HuGene ST array (log2 already). States: SP, AK, SP, AK, cell line."""
    lvl = [6.0, 8.0, 6.2, 8.4, 9.0]
    probes = ["16000001"] + [str(17000000 + i) for i in range(1200)]
    vals = [lvl] + [list(_rng.normal(7, 1, 5)) for _ in range(1200)]
    return _series_matrix("GSE90002", "GPL17586", probes, vals)


GPL17586_SOFT = ("^PLATFORM = GPL17586\n!platform_table_begin\nID\tprobeset_id\tgene_assignment\n"
                 "16000001\t16000001\tNM_000422 // KRT17 // keratin 17 // 17q21.2 // 3872\n" +
                 "".join(f"{17000000 + i}\t{17000000 + i}\tNM_{i} // GENE{i} // filler // 1p // {i}\n"
                         for i in range(1200)) + "!platform_table_end\n")


def _gse90004_matrix():
    """U133 Plus 2 array, NOT logged (MAS5-like). Two KRT17 probes: the brighter one must win."""
    lin = [200, 900, 220, 1000]                 # N-a, L-a, N-b, L-b
    probes = ["205157_s_at", "212236_x_at"] + [f"{i}_at" for i in range(1200)]
    vals = [lin, [5, 6, 5, 6]] + [list(_rng.uniform(20, 3000, 4)) for _ in range(1200)]
    return _series_matrix("GSE90004", "GPL570", probes, vals)


GPL570_ANNOT = ("^Annotation\n!Annotation_platform = GPL570\n!platform_table_begin\n"
                "ID\tGene title\tGene symbol\tGene ID\n205157_s_at\tkeratin 17\tKRT17\t3872\n"
                "212236_x_at\tkeratin 17\tKRT17\t3872\n" +
                "".join(f"{i}_at\tfiller\tGENE{i}\t{i}\n" for i in range(1200)) + "!platform_table_end\n")


FDA_LABELS = [
    {"indications_and_usage": ["KLISYRI is a microtubule inhibitor indicated for the topical treatment of actinic "
                               "keratosis of the face or scalp."],
     "openfda": {"application_number": ["NDA213189"], "brand_name": ["Klisyri"], "generic_name": ["TIRBANIBULIN"],
                 "route": ["TOPICAL"], "pharm_class_epc": ["Microtubule Inhibitor [EPC]"]}},
    {"indications_and_usage": ["LIBTAYO is a programmed death receptor-1 (PD-1) blocking antibody indicated for the "
                               "treatment of patients with metastatic or locally advanced cutaneous squamous cell "
                               "carcinoma (CSCC) who are not candidates for curative surgery. It is also indicated for "
                               "non-small cell lung cancer."],
     "openfda": {"application_number": ["BLA761097"], "brand_name": ["Libtayo"], "generic_name": ["CEMIPLIMAB-RWLC"],
                 "route": ["INTRAVENOUS"], "pharm_class_epc": ["Programmed Death Receptor-1 Blocking Antibody [EPC]"]}},
    {"indications_and_usage": ["Imiquimod cream is indicated for the topical treatment of clinically typical, "
                               "nonhyperkeratotic, nonhypertrophic actinic keratoses on the face or scalp."],
     "openfda": {"application_number": ["ANDA078548"], "brand_name": ["Imiquimod"], "generic_name": ["IMIQUIMOD"],
                 "route": ["TOPICAL"], "pharm_class_epc": []}},
]
FDA_APPS = {
    "NDA213189": {"sponsor_name": "ALMIRALL", "products": [{"marketing_status": "Prescription"}],
                  "submissions": [{"submission_type": "ORIG", "submission_status": "AP", "submission_status_date": "20201214"},
                                  {"submission_type": "SUPPL", "submission_status": "AP", "submission_status_date": "20240607"}]},
    "BLA761097": {"sponsor_name": "REGENERON", "products": [{"marketing_status": "Prescription"}],
                  "submissions": [{"submission_type": "ORIG", "submission_status": "AP", "submission_status_date": "20180928"}]},
}


def ema_report() -> bytes:
    import io
    from openpyxl import Workbook
    wb = Workbook()
    ws = wb.active
    ws.append(["Medicines output: medicines report"])
    ws.append([])
    ws.append(["Category", "Name of medicine", "EMA product number", "Medicine status",
               "International non-proprietary name (INN) / common name", "Therapeutic area (MeSH)",
               "Therapeutic indication", "Marketing authorisation holder/company name", "Marketing authorisation date",
               "Medicine URL"])
    ws.append(["Human", "Libtayo", "EMEA/H/C/004844", "Authorised", "cemiplimab", "Carcinoma, Squamous Cell",
               "Libtayo as monotherapy is indicated for the treatment of adult patients with metastatic or locally "
               "advanced cutaneous squamous cell carcinoma (mCSCC or laCSCC) who are not candidates for curative surgery.",
               "Regeneron Ireland", "2019-06-28", "https://www.ema.europa.eu/en/medicines/human/EPAR/libtayo"])
    ws.append(["Human", "Ameluz", "EMEA/H/C/002204", "Authorised", "5-aminolevulinic acid", "Keratosis, Actinic",
               "Treatment of actinic keratosis of mild to moderate severity on the face and scalp.", "Biofrontera",
               "2011-12-14", "https://www.ema.europa.eu/en/medicines/human/EPAR/ameluz"])
    ws.append(["Human", "Otherdrug", "EMEA/H/C/000001", "Authorised", "otherumab", "Psoriasis", "Plaque psoriasis.",
               "X", "2015-01-01", "https://www.ema.europa.eu/x"])
    buf = io.BytesIO()
    wb.save(buf)
    return buf.getvalue()


class FakeResponse:
    def __init__(self, json_data=None, text="", content=None, status=200):
        self._json, self.text, self.status_code = json_data, text, status
        self.content = content if content is not None else text.encode()

    def json(self):
        return self._json

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(response=self)


CTIS_RECORDS = [
    {"ctNumber": "2024-512345-11-00", "ctTitle": "Photodynamic therapy with methyl aminolevulinate versus imiquimod "
     "for actinic keratosis in organ transplant recipients", "ctStatus": "Ongoing, recruiting",
     "conditions": "Actinic keratosis", "product": "Metvix, Aldara", "trialPhase": "Phase III (Therapeutic confirmatory)",
     "sponsor": "University Hospital Copenhagen", "sponsorType": "Non-commercial", "trialCountries": ["Denmark:Authorised",
     "Sweden:Authorised"], "totalNumberEnrolled": 120, "startDateEU": "15/03/2024", "decisionDate": "02/02/2024",
     "lastUpdated": "20/11/2026"},
    # same study as NCT90000002 on ClinicalTrials.gov -> skipped as a duplicate
    {"ctNumber": "2023-509999-22-00", "ctTitle": "Neoadjuvant cemiplimab before surgery for resectable cutaneous squamous "
     "cell carcinoma", "ctStatus": "Ongoing", "conditions": "cSCC", "product": "Libtayo", "trialPhase": "Phase II",
     "sponsor": "Regeneron", "sponsorType": "Commercial", "trialCountries": ["Germany:Authorised"]},
]


class FakeSession:
    """Routes requests by URL. `studies` can be swapped between runs."""

    def __init__(self):
        self.studies = copy.deepcopy(STUDIES)
        self.calls = []
        self.ctis = copy.deepcopy(CTIS_RECORDS)

    def post(self, url, json=None, headers=None, timeout=None):
        self.calls.append((url, json))
        if "euclinicaltrials.eu" in url:
            term = (json or {}).get("searchCriteria", {}).get("containAll", "").lower()
            hits = [r for r in self.ctis if all(w in (r["ctTitle"] + " " + r["conditions"]).lower()
                                                for w in term.replace("'s", "").split())]
            return FakeResponse({"data": hits, "pagination": {"page": 1, "size": 100, "totalPages": 1,
                                                               "nextPage": False}})
        return FakeResponse(status=404)

    def get(self, url, params=None, timeout=None):
        params = dict(params or {})
        self.calls.append((url, params))
        if "api.fda.gov/drug/label" in url:
            term = params["search"].split('"')[1].lower()
            hits = [l for l in FDA_LABELS if term in " ".join(l["indications_and_usage"]).lower()]
            return FakeResponse({"results": hits}) if hits else FakeResponse(status=404)
        if "api.fda.gov/drug/drugsfda" in url:
            app = params["search"].split('"')[1]
            return FakeResponse({"results": [FDA_APPS[app]]}) if app in FDA_APPS else FakeResponse(status=404)
        if "ema.europa.eu" in url:
            return FakeResponse(content=ema_report())
        if "clinicaltrials.gov" in url:
            items = self.studies
            if "filter.advanced" in params:  # incremental: only records updated on/after date
                since = params["filter.advanced"].split("[")[2].split(",")[0]
                items = [s for s in items
                         if s["protocolSection"]["statusModule"]["lastUpdatePostDateStruct"]["date"] >= since]
            start = int(params.get("pageToken", 0))
            size = 3
            page = items[start:start + size]
            data = {"studies": page, "totalCount": len(items)}
            if start + size < len(items):
                data["nextPageToken"] = str(start + size)
            return FakeResponse(data)
        if url.endswith("esearch.fcgi") and params.get("db") == "gene":
            sym = params["term"].split("[")[0]
            ids = {"KRT17": ["3872"], "TP53": ["7157"]}.get(sym, [])
            return FakeResponse({"esearchresult": {"idlist": ids, "count": str(len(ids))}})
        if url.endswith("esummary.fcgi") and params.get("db") == "gene":
            res = {"uids": params["id"].split(","),
                   "3872": {"name": "KRT17", "description": "keratin 17", "summary": "This gene encodes the type I intermediate filament chain keratin 17, expressed in nail bed, hair follicle and sebaceous glands. Mutations cause pachyonychia congenita. [provided by RefSeq, Jul 2008]"},
                   "7157": {"name": "TP53", "description": "tumor protein p53", "summary": "This gene encodes a tumor suppressor protein containing transcriptional activation, DNA binding, and oligomerization domains. More text."}}
            return FakeResponse({"result": res})
        if url.endswith("esearch.fcgi") and params.get("db") == "gds":
            return FakeResponse({"esearchresult": {"idlist": GEO_SUMMARY["uids"], "count": "4"}})
        if url.endswith("esummary.fcgi"):
            return FakeResponse({"result": GEO_SUMMARY})
        if url.endswith("acc.cgi") and params.get("targ") == "self":
            return FakeResponse(text=GPL17586_SOFT) if params["acc"] == "GPL17586" else FakeResponse(status=404)
        if url.endswith("acc.cgi"):
            return FakeResponse(text=_soft(GEO_SAMPLES[params["acc"]]))
        if "ftp.ncbi.nlm.nih.gov/geo/series" in url:
            gse = url.split("/")[6]
            if url.endswith("/matrix/"):
                files = {"GSE90002": "GSE90002_series_matrix.txt.gz", "GSE90004": "GSE90004_series_matrix.txt.gz"}
                return FakeResponse(text=f'<a href="{files[gse]}">x</a>') if gse in files else FakeResponse(status=404)
            return FakeResponse(content=_gz(_gse90002_matrix() if gse == "GSE90002" else _gse90004_matrix()))
        if "ftp.ncbi.nlm.nih.gov/geo/platforms" in url:
            return FakeResponse(content=_gz(GPL570_ANNOT)) if "GPL570" in url else FakeResponse(status=404)
        if url.endswith("/geo/download/"):
            f = params.get("file", "")
            if f.startswith("Human."):
                return FakeResponse(content=_gz(HUMAN_ANNOT))
            if f.startswith("GSE90001_"):
                return FakeResponse(content=_gz(_rnaseq_tpm()))
            return FakeResponse(status=404)
        if url.endswith("esearch.fcgi"):
            ids = ["99000001", "99000002"] if params.get("retstart", 0) == 0 else []
            return FakeResponse({"esearchresult": {"idlist": ids, "count": "2"}})
        if url.endswith("efetch.fcgi"):
            return FakeResponse(text=PUBMED_XML)
        raise AssertionError(f"unexpected URL {url}")


# ---------------------------------------------------------------- fake Claude API
def tool_use(name, inp, id_="tu_1"):
    return SimpleNamespace(type="tool_use", name=name, input=inp, id=id_)


def text(t):
    return SimpleNamespace(type="text", text=t)


class FakeClaude:
    """Returns scripted responses in order; records every request."""

    def __init__(self, responses):
        self.responses = list(responses)
        self.requests = []
        self.messages = self

    def create(self, **kw):
        self.requests.append(copy.deepcopy({k: v for k, v in kw.items() if k != "tools"}))
        return SimpleNamespace(content=self.responses.pop(0))
