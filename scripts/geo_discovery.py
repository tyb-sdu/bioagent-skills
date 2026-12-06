"""Find public human expression studies through NCBI Entrez GEO DataSets."""

import json
import re
from urllib.parse import urlencode

if __package__:
    from .geo_import import GSE
    from .public_source import SourceError, download
else:
    from geo_import import GSE
    from public_source import SourceError, download


BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TOPICS = {
    "breast-cancer": ("breast cancer", "breast carcinoma"),
    "colorectal-cancer": ("colorectal cancer", "colon cancer", "rectal cancer"),
    "aging": ("aging", "ageing", "healthy aging"),
    "exercise": ("exercise", "exercise training", "physical activity"),
    "obesity": ("obesity", "obese"),
    "osteoarthritis": ("osteoarthritis", "osteoarthritic"),
}
DATA_TYPES = {"rna-seq": "expression profiling by high throughput sequencing", "array": "expression profiling by array"}
RESULT_LIMIT = 12
SCAN_LIMIT = 30


class QueryError(ValueError):
    pass


def _query(options):
    if not isinstance(options, dict) or options.keys() != {"topic", "assay", "min_samples", "max_samples"}:
        raise QueryError("请选择研究主题、数据类型和样本数范围。")
    topic, assay = options["topic"], options["assay"]
    minimum, maximum = options["min_samples"], options["max_samples"]
    if not isinstance(topic, str) or topic not in TOPICS or not isinstance(assay, str) or assay not in (*DATA_TYPES, "any"):
        raise QueryError("请选择列表中的研究主题与数据类型。")
    if type(minimum) is not int or type(maximum) is not int or not 2 <= minimum <= maximum <= 512:
        raise QueryError("样本数范围须为 2 至 512 的整数，最小值不得超过最大值。")
    topics = " OR ".join(f'"{phrase}"[Title]' for phrase in TOPICS[topic])
    methods = DATA_TYPES.values() if assay == "any" else (DATA_TYPES[assay],)
    assays = " OR ".join(f'"{method}"[DataSet Type]' for method in methods)
    return (f'"Homo sapiens"[Organism] AND gse[Entry Type] AND ({topics}) AND ({assays}) '
            f'AND {minimum}:{maximum}[Number of Samples]')


def _entrez(endpoint, **params):
    query = urlencode({"db": "gds", "retmode": "json", "tool": "BioAgentSkills", **params})
    try:
        results = json.loads(download(f"{BASE}/{endpoint}.fcgi?{query}", 2 * 1024 * 1024))
    except (UnicodeError, json.JSONDecodeError) as error:
        raise SourceError("NCBI GEO 检索响应无法读取。") from error
    if not isinstance(results, dict) or results.get("error"):
        raise SourceError("NCBI GEO 未返回可用的检索响应。")
    return results


def _numeric(value):
    string = str(value)
    return int(string) if re.fullmatch(r"[0-9]{1,10}", string) else 0


def _platforms(value):
    if isinstance(value, list):
        value = ",".join(map(str, value))
    entries = re.split(r"[\s,;]+", str(value).upper())
    ids = [entry[3:] if entry.startswith("GPL") else entry for entry in entries]
    return list(dict.fromkeys(f"GPL{entry}" for entry in ids if re.fullmatch(r"[1-9][0-9]{0,8}", entry)))[:16]


def search_studies(options):
    term = _query(options)
    search = _entrez("esearch", term=term, retmax=SCAN_LIMIT).get("esearchresult")
    if not isinstance(search, dict) or not isinstance(search.get("idlist"), list):
        raise SourceError("NCBI GEO 未返回研究编号列表。")
    ids = list(dict.fromkeys(uid for uid in search["idlist"] if isinstance(uid, str) and _numeric(uid)))[:SCAN_LIMIT]
    count = _numeric(search.get("count"))
    result = {"ncbi_matches": count, "checked": len(ids), "studies": []}
    if not ids:
        return result
    details = _entrez("esummary", id=",".join(ids)).get("result")
    if not isinstance(details, dict):
        raise SourceError("NCBI GEO 未返回研究详情。")
    seen = set()
    for uid in ids:
        entry = details.get(uid)
        if not isinstance(entry, dict):
            continue
        accession = entry.get("accession", "")
        taxon = entry.get("taxon", "")
        sample_count = _numeric(entry.get("n_samples"))
        if (not isinstance(accession, str) or not GSE.fullmatch(accession) or accession in seen
                or (taxon and taxon != "Homo sapiens")
                or not options["min_samples"] <= sample_count <= options["max_samples"]):
            continue
        seen.add(accession)
        publications = entry.get("pubmedids")
        publication_ids = list(dict.fromkeys(str(item) for item in publications if _numeric(item)))[:4] if isinstance(publications, list) else []
        result["studies"].append({
            "accession": accession, "samples": sample_count, "platforms": _platforms(entry.get("gpl", "")),
            "title": " ".join(str(entry.get("title") or accession).split())[:280],
            "assay": " ".join(str(entry.get("gdstype") or "").split())[:150],
            "pubmed_ids": publication_ids,
            "url": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={accession}",
        })
        if len(result["studies"]) == RESULT_LIMIT:
            break
    return result
