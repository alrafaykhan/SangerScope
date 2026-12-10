"""Identify the organism a Sanger read comes from.

Bacteria, archaea and fungi are searched on this computer (see localsearch).
For viruses and other organisms the trimmed base calls of the trace are sent
to NCBI's public BLAST service and the best-matching sequences are reported with their percent identity and
query coverage. NCBI asks automated clients to wait for the estimated search
time before the first check and then to check at most once a minute, so a
search takes from about one to several minutes. Only the sequence is sent.

Interpretation of 16S rRNA results follows the commonly used thresholds of
CLSI MM18: at least 99% identity for a species-level match, at least 97% for
genus level. A single read cannot separate species whose sequences are
identical in the region sequenced, and rarely separates strains.
"""

from __future__ import annotations

import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field

BLAST_URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
TOOL = "sangerscope"
POLL_INTERVAL = 60  # seconds; NCBI: check a search at most once a minute
MAX_WAIT = 20 * 60
#: other species within this many percentage points of the best identity cannot be told apart (read errors alone
#: can account for about 1% on a single Sanger read)
CLOSE_IDENTITY = 1.0

#: NCBI's own estimate above which a search is not waited for (its queue can be hours long for automated searches)
MAX_ESTIMATE = 10 * 60
LOCAL = "local"
# name shown -> (BLAST database, Entrez query limiting it, or ""); LOCAL databases are searched on this computer
DATABASES = {
    "Bacteria and archaea: 16S rRNA, type strains": (LOCAL, "16s"),
    "Fungi: ITS region (RefSeq)": (LOCAL, "its"),
    "Viruses: all virus sequences in GenBank (NCBI BLAST)": ("core_nt", "txid10239[Organism:exp]"),
    "Any organism: core nucleotide database (NCBI BLAST)": ("core_nt", ""),
}


def is_local(database_name: str) -> bool:
    return DATABASES[database_name][0] == LOCAL


def web_search_url(sequence: str, database_name: str) -> str:
    """The NCBI BLAST web page with the sequence and database filled in, for searching in the browser."""
    database, entrez = DATABASES[database_name]
    if database == LOCAL:
        database = {"16s": "rRNA_typestrains/16S_ribosomal_RNA", "its": "ITS_RefSeq_Fungi"}[entrez]
        entrez = ""
    params = {"PROGRAM": "blastn", "PAGE_TYPE": "BlastSearch", "MEGABLAST": "on", "DATABASE": database,
              "QUERY": sequence}
    if entrez:
        params["ENTREZ_QUERY"] = entrez
    return f"{BLAST_URL}?{urllib.parse.urlencode(params)}"


class BlastError(Exception):
    """The search could not be done; the message is meant for the user."""


@dataclass
class Hit:
    species: str
    title: str
    accession: str
    identity: float  # percent
    coverage: float  # percent of the query covered by the alignments
    evalue: float
    bit_score: float
    aligned: int
    taxid: int = 0

    @property
    def url(self) -> str:
        return f"https://www.ncbi.nlm.nih.gov/nuccore/{self.accession}"


@dataclass
class Identification:
    rid: str
    database: str
    query_length: int
    hits: list[Hit] = field(default_factory=list)
    summary: str = ""
    level: str = ""  # "species", "genus", "low", "none"
    close: list[str] = field(default_factory=list)

    @property
    def url(self) -> str:
        """The result at NCBI; empty for a search done on this computer."""
        return f"{BLAST_URL}?CMD=Get&RID={self.rid}" if self.rid else ""


def _request(params: dict, timeout: int = 120) -> str:
    params = dict(params, TOOL=TOOL)
    data = urllib.parse.urlencode(params).encode()
    request = urllib.request.Request(BLAST_URL, data=data, headers={"User-Agent": TOOL})
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            return response.read().decode("utf-8", errors="replace")
    except (urllib.error.URLError, TimeoutError, OSError) as ex:
        raise BlastError("NCBI BLAST could not be reached. Check the internet connection.") from ex


def read_sequence(trace, trim: tuple[int, int]) -> str:
    """The sequencer's own base calls between the trim positions."""
    first, last = trace.kept_bases(*trim)
    if first == 0:
        first, last = 1, trace.sequence_length
    return re.sub(r"[^ACGTRYKMSWBDHVN]", "N", trace.sequence[first - 1 : last].upper())


def submit(sequence: str, database_name: str) -> tuple[str, int]:
    """Start a search; returns the request id and NCBI's estimate of the search time in seconds."""
    if len(sequence) < 50:
        raise BlastError("The sequence is too short to identify (fewer than 50 bases after trimming).")
    database, entrez = DATABASES[database_name]
    params = {"CMD": "Put", "PROGRAM": "blastn", "MEGABLAST": "on", "DATABASE": database,
              "QUERY": sequence, "HITLIST_SIZE": "50" if entrez else "25"}
    if entrez:
        params["ENTREZ_QUERY"] = entrez
    page = _request(params)
    rid = re.search(r"RID = (\S+)", page)
    rtoe = re.search(r"RTOE = (\d+)", page)
    if not rid:
        message = re.search(r'<p class="error">(.*?)</p>', page, re.S)
        raise BlastError("NCBI BLAST did not accept the search" + (f": {message.group(1).strip()}" if message else "."))
    return rid.group(1), int(rtoe.group(1)) if rtoe else 30


def status(rid: str) -> str:
    """"WAITING", "READY", "FAILED" or "UNKNOWN"."""
    page = _request({"CMD": "Get", "FORMAT_OBJECT": "SearchInfo", "RID": rid})
    found = re.search(r"Status=(\w+)", page)
    if not found:
        return "UNKNOWN"
    if found.group(1) == "READY" and "ThereAreHits=no" in page:
        return "READY_NO_HITS"
    return found.group(1)


def fetch(rid: str, database_name: str) -> Identification:
    text = _request({"CMD": "Get", "FORMAT_TYPE": "JSON2_S", "RID": rid}, timeout=180)
    try:
        search = json.loads(text)["BlastOutput2"][0]["report"]["results"]["search"]
    except (ValueError, KeyError, IndexError) as ex:
        raise BlastError("NCBI BLAST returned results that could not be read.") from ex
    query_length = int(search.get("query_len") or 0)
    hits = []
    for hit in search.get("hits", []):
        description = (hit.get("description") or [{}])[0]
        hsps = hit.get("hsps") or []
        if not hsps or not query_length:
            continue
        best = max(hsps, key=lambda h: h.get("bit_score", 0))
        covered = set()
        for h in hsps:
            covered.update(range(min(h["query_from"], h["query_to"]), max(h["query_from"], h["query_to"]) + 1))
        title = description.get("title", "")
        species = description.get("sciname") or " ".join(title.split()[:2])
        hits.append(Hit(
            species=species, title=title, accession=description.get("accession", ""),
            identity=100.0 * best["identity"] / best["align_len"], coverage=100.0 * len(covered) / query_length,
            evalue=float(best["evalue"]), bit_score=float(best["bit_score"]), aligned=int(best["align_len"]),
            taxid=int(description.get("taxid") or 0),
        ))
    if "txid10239" in DATABASES.get(database_name, ("", ""))[1]:
        hits = only_viruses(hits)
    result = Identification(rid, database_name, query_length, hits)
    interpret(result)
    return result


def only_viruses(hits: list[Hit]) -> list[Hit]:
    """Drop the non-viral records that NCBI's virus filter lets through (bacterial genomes annotated with a
    prophage, for example), using the NCBI Taxonomy division of each hit. Kept unchanged if Taxonomy cannot be
    reached."""
    taxids = sorted({h.taxid for h in hits if h.taxid})
    if not taxids:
        return hits
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=taxonomy&retmode=json&tool=sangerscope&id="
           + ",".join(map(str, taxids)))
    try:
        with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": TOOL}), timeout=60) as response:
            summary = json.loads(response.read())["result"]
    except (urllib.error.URLError, TimeoutError, OSError, ValueError, KeyError):
        return hits
    viral = {int(t) for t in summary.get("uids", []) if summary.get(t, {}).get("division") in ("viruses", "phages")}
    return [h for h in hits if h.taxid in viral]


def interpret(result: Identification) -> None:
    """Plain-language summary of the best matches."""
    hits = [h for h in result.hits if h.coverage >= 50]
    if not hits:
        result.level = "none"
        result.summary = "No sequence in the database matches most of the read."
        return
    top = max(hits, key=lambda h: (h.identity * h.coverage, h.bit_score))
    near = []
    for h in sorted(hits, key=lambda h: -h.bit_score):
        if h.identity >= top.identity - CLOSE_IDENTITY and h.coverage >= top.coverage - 5 and h.species != top.species \
                and h.species not in near:
            near.append(h.species)
    result.close = near[:6]
    is_16s = result.database.startswith("Bacteria")
    if is_16s:
        if top.identity >= 99:
            result.level = "species"
        elif top.identity >= 97:
            result.level = "genus"
        else:
            result.level = "low"
    else:
        result.level = "species" if top.identity >= 99 else ("genus" if top.identity >= 95 else "low")
    match = f"{top.species} ({top.identity:.1f}% identity over {top.coverage:.0f}% of the read)"
    if result.level == "species":
        result.summary = f"Best match: {match}."
        if near:
            result.summary += (" These match nearly as well (within 1% identity), so the read cannot tell them apart: "
                               + ", ".join(near[:6]) + ".")
    elif result.level == "genus":
        genus = top.species.split()[0]
        result.summary = f"Probably the genus {genus}: best match {match}, below the identity usually needed for species."
    else:
        result.summary = (f"No close match: the best is {match}. The organism may be missing from this "
                          "database, the read may be of poor quality, or the sample may be mixed.")


def identify(sequence: str, database_name: str, progress=None) -> Identification:
    """Search on this computer, or submit to NCBI BLAST, wait (following NCBI's polling rules) and return the result."""
    if is_local(database_name):
        from .localsearch import search

        return search(sequence, DATABASES[database_name][1], database_name)
    rid, estimate = submit(sequence, database_name)
    started = time.time()
    if estimate > MAX_ESTIMATE:
        hours = estimate / 3600
        wait = f"about {hours:.0f} hours" if hours >= 1.5 else f"about {estimate // 60} minutes"
        raise BlastError(f"NCBI BLAST is very busy: it estimates {wait} for this search. The search stays queued "
                         f"at NCBI and can be opened later: {BLAST_URL}?CMD=Get&RID={rid}")
    if progress:
        progress(rid, 0, estimate)
    time.sleep(max(15, min(estimate, 60)))
    while True:
        state = status(rid)
        if state == "READY":
            return fetch(rid, database_name)
        if state == "READY_NO_HITS":
            result = Identification(rid, database_name, len(sequence))
            interpret(result)
            return result
        if state in ("FAILED", "UNKNOWN"):
            raise BlastError(f"The NCBI BLAST search failed (status {state}). Try again later.")
        if time.time() - started > MAX_WAIT:
            raise BlastError(f"NCBI BLAST is taking very long. The search can still be opened later: {BLAST_URL}?CMD=Get&RID={rid}")
        if progress:
            progress(rid, int(time.time() - started), estimate)
        time.sleep(POLL_INTERVAL)
