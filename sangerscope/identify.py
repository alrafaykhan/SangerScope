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
    "Fungi and yeasts: 28S rRNA, D1/D2 region (RefSeq)": (LOCAL, "lsu"),
    "Viruses: RefSeq viral genomes": (LOCAL, "viral"),
    "Viruses: all virus sequences in GenBank (NCBI BLAST)": ("core_nt", "txid10239[Organism:exp]"),
    "Any organism: core nucleotide database (NCBI BLAST)": ("core_nt", ""),
}


def is_local(database_name: str) -> bool:
    return DATABASES[database_name][0] == LOCAL


def web_search_url(sequence: str, database_name: str) -> str:
    """The NCBI BLAST web page with the sequence and database filled in, for searching in the browser."""
    database, entrez = DATABASES[database_name]
    if database == LOCAL:
        database = {"16s": "rRNA_typestrains/16S_ribosomal_RNA", "its": "ITS_RefSeq_Fungi",
                    "lsu": "28S_fungal_sequences", "viral": "ref_viruses_rep_genomes"}[entrez]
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
    segment: str = ""  # the part of the reference aligned with the read (searches on this computer)

    @property
    def url(self) -> str:
        return f"https://www.ncbi.nlm.nih.gov/nuccore/{self.accession}"


MEANINGFUL_COVER = 50  # % of the read; below this an identity value says nothing about the organism


def identity_text(hit) -> str:
    """Identity for display: '—' when the match covers too little of the read to mean anything."""
    return f"{hit.identity:.1f}%" if hit.coverage >= MEANINGFUL_COVER else "—"


def aligned_bases(hit, query_length: int) -> str:
    """'15 of 203': the part of the read in the alignment, in bases."""
    if not query_length:
        return ""
    return f"{round(hit.coverage * query_length / 100)} of {query_length}"


@dataclass
class Identification:
    rid: str
    database: str
    query_length: int
    hits: list[Hit] = field(default_factory=list)
    summary: str = ""
    level: str = ""  # "species", "genus", "low", "none"
    close: list[str] = field(default_factory=list)
    genus_summary: str = ""   # e.g. "All the best matches are in the genus Escherichia."
    group: str = ""           # a known group of species that the gene sequenced cannot separate
    group_advice: str = ""
    database_info: str = ""   # source and download date of the reference sequences (local searches)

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


# ----------------------------------------------------------------------------- reads and the sequence searched

MIXED_CHECK, MIXED_POOR = 0.05, 0.15  # fraction of bases with a second peak of at least a third of the first
SECOND_PEAK = 0.33
MIN_OVERLAP = 30


@dataclass
class Read:
    """The kept part of one trace."""
    label: str              # "Forward" / "Reverse"
    file: str
    sequence: str
    quality: list[int]
    mixed: float            # fraction of bases with a clear second peak
    mean_quality: float | None


def read_trace(trace, trim: tuple[int, int], label: str = "Forward", file: str = "") -> Read:
    """Base calls, base qualities and the double-peak fraction between the trim positions."""
    first, last = trace.kept_bases(*trim)
    if first == 0:
        first, last = 1, trace.sequence_length
    sequence = re.sub(r"[^ACGTRYKMSWBDHVN]", "N", trace.sequence[first - 1 : last].upper())
    quality = list(trace.q_calls[first - 1 : last]) if trace.q_calls else [0] * len(sequence)
    quality += [0] * (len(sequence) - len(quality))
    doubles = 0
    for index in range(first - 1, last):
        try:
            peaks = trace.two_peaks(index, SECOND_PEAK)
        except IndexError:
            continue
        doubles += peaks.second_peak_exists or trace.sequence[index] not in "ACGT"
    mixed = doubles / max(1, last - first + 1)
    mean = sum(quality) / len(quality) if any(quality) else None
    return Read(label, file, sequence, quality, mixed, mean)


@dataclass
class Query:
    """What is searched, and what the reader should know about it."""
    sequence: str
    description: str        # "forward and reverse reads combined: 1,312 bases (overlap 286 bases)"
    reads: list[Read]
    notes: list[str] = field(default_factory=list)
    overlap: int = 0
    disagreements: int = 0

    @property
    def possibly_mixed(self) -> bool:
        """Many double peaks in a read: the sample may contain more than one organism."""
        return any(r.mixed >= MIXED_POOR for r in self.reads)


_COMPLEMENT = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")


def _columns(alignment, a: str, b: str):
    """(index in a or None, index in b or None) for every column of a pairwise alignment."""
    i = j = 0
    for (a0, a1), (b0, b1) in zip(*alignment.aligned):
        for x in range(i, a0):
            yield x, None
        for y in range(j, b0):
            yield None, y
        for x, y in zip(range(a0, a1), range(b0, b1)):
            yield x, y
        i, j = a1, b1
    for x in range(i, len(a)):
        yield x, None
    for y in range(j, len(b)):
        yield None, y


def assemble(forward: Read, reverse: Read) -> tuple[str, int, int] | None:
    """Join a forward read and a reverse read into one sequence: (sequence, overlap, disagreements).

    The reverse read is turned around, the two are aligned with free end gaps, and where they disagree in the
    overlap the base with the higher quality value is kept (N when both are equally good). None when the reads do
    not overlap convincingly."""
    from Bio.Align import PairwiseAligner

    rev = reverse.sequence.translate(_COMPLEMENT)[::-1]
    rev_q = reverse.quality[::-1]
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score, aligner.mismatch_score = 2, -3
    aligner.open_gap_score, aligner.extend_gap_score = -5, -2
    if hasattr(type(aligner), "end_insertion_score"):  # Biopython 1.86 and later
        aligner.end_insertion_score = aligner.end_deletion_score = 0
    else:
        aligner.target_end_gap_score = aligner.query_end_gap_score = 0
    alignment = aligner.align(forward.sequence, rev)[0]
    columns = list(_columns(alignment, forward.sequence, rev))
    paired = [k for k, (x, y) in enumerate(columns) if x is not None and y is not None]
    if len(paired) < MIN_OVERLAP:
        return None
    first, last = paired[0], paired[-1]
    same = sum(forward.sequence[columns[k][0]] == rev[columns[k][1]] for k in paired)
    if same / len(paired) < 0.9:
        return None
    out, disagreements = [], 0
    for k, (x, y) in enumerate(columns):
        inside = first <= k <= last
        if x is not None and y is not None:
            a, b = forward.sequence[x], rev[y]
            if a == b:
                out.append(a)
                continue
            disagreements += 1
            qa, qb = forward.quality[x], rev_q[y]
            out.append(a if qa > qb else b if qb > qa else "N")
        elif x is not None:
            if inside:
                disagreements += 1
                if forward.quality[x] < 20:
                    continue
            out.append(forward.sequence[x])
        else:
            if inside:
                disagreements += 1
                if rev_q[y] < 20:
                    continue
            out.append(rev[y])
    return "".join(out), last - first + 1, disagreements


def build_query(reads: list[Read]) -> Query:
    """The sequence to search: forward and reverse reads joined when both are given, plus warnings."""
    reads = [r for r in reads if r.sequence]
    if not reads:
        raise BlastError("No bases are left after trimming.")
    notes = []
    for read in reads:
        name = f"{read.label} read" + (f" ({read.file})" if read.file else "")
        if read.mixed >= MIXED_POOR:
            notes.append(f"{name}: {read.mixed:.0%} of the bases show a clear second peak. The sample may contain "
                         "more than one organism (mixed culture or contamination), or the read is noisy. Check the "
                         "trace; if needed, re-streak for a pure culture and sequence again.")
        elif read.mixed >= MIXED_CHECK:
            notes.append(f"{name}: {read.mixed:.0%} of the bases show a second peak. A few double peaks are normal "
                         "(sequence differences between the gene copies of one organism), many suggest a mixed sample.")
        if read.mean_quality is not None and read.mean_quality < 20:
            notes.append(f"{name}: the average base quality is low (Q{read.mean_quality:.0f}); identity values will "
                         "be lower than the true match.")
    if len(reads) == 2:
        joined = assemble(reads[0], reads[1])
        if joined:
            sequence, overlap, disagreements = joined
            description = (f"forward and reverse reads combined: {len(sequence):,} bases "
                           f"(overlap {overlap:,} bases, {disagreements} disagreement{'s' if disagreements != 1 else ''}"
                           " resolved by base quality)")
            return Query(sequence, description, reads, notes, overlap, disagreements)
        longer = max(reads, key=lambda r: len(r.sequence))
        notes.append("The forward and reverse reads do not overlap, so they cannot be combined; the longer read "
                     f"({longer.label.lower()}) is searched alone.")
        reads_used = [longer]
    else:
        reads_used = reads
    read = reads_used[0]
    sequence = read.sequence
    return Query(sequence, f"{read.label.lower()} read: {len(sequence):,} bases", reads, notes)


# ----------------------------------------------------------------------------- species that one gene cannot separate

#: (group, species or genera in it, what to do). Names are matched at the start of the organism name.
LOOKALIKE_GROUPS = [
    ("Escherichia coli / Shigella", ["Escherichia coli", "Escherichia fergusonii", "Escherichia marmotae", "Shigella"],
     "16S rRNA does not separate E. coli from Shigella. Use biochemical tests (lactose, lysine decarboxylase, "
     "motility), MALDI-TOF with a Shigella-capable library, or serotyping / ipaH PCR."),
    ("Bacillus cereus group", ["Bacillus cereus", "Bacillus anthracis", "Bacillus thuringiensis", "Bacillus mycoides",
                               "Bacillus pseudomycoides", "Bacillus weihenstephanensis", "Bacillus cytotoxicus",
                               "Bacillus wiedmannii", "Bacillus toyonensis", "Bacillus paranthracis",
                               "Bacillus pacificus", "Bacillus tropicus", "Bacillus albus", "Bacillus mobilis",
                               "Bacillus luti", "Bacillus proteolyticus", "Bacillus nitratireducens"],
     "Members of the B. cereus group share nearly identical 16S sequences. Use gyrB or panC sequencing, or MALDI-TOF. "
     "If B. anthracis is possible (non-motile, non-haemolytic), send the isolate to a reference laboratory."),
    ("Bacillus subtilis group", ["Bacillus subtilis", "Bacillus amyloliquefaciens", "Bacillus velezensis",
                                 "Bacillus siamensis", "Bacillus licheniformis", "Bacillus paralicheniformis",
                                 "Bacillus atrophaeus", "Bacillus vallismortis", "Bacillus mojavensis",
                                 "Bacillus tequilensis", "Bacillus inaquosorum", "Bacillus spizizenii"],
     "16S rRNA rarely separates the B. subtilis group; gyrB or rpoB sequencing does."),
    ("Streptococcus mitis group", ["Streptococcus mitis", "Streptococcus oralis", "Streptococcus pneumoniae",
                                   "Streptococcus pseudopneumoniae", "Streptococcus infantis", "Streptococcus peroris",
                                   "Streptococcus australis", "Streptococcus sinensis", "Streptococcus cristatus",
                                   "Streptococcus tigurinus", "Streptococcus dentisani", "Streptococcus parasanguinis"],
     "S. pneumoniae cannot be told from S. mitis / S. oralis by 16S. Use optochin and bile solubility, lytA PCR, "
     "or MALDI-TOF with a recent library."),
    ("Burkholderia cepacia complex", ["Burkholderia cepacia", "Burkholderia cenocepacia", "Burkholderia multivorans",
                                      "Burkholderia vietnamiensis", "Burkholderia ambifaria", "Burkholderia dolosa",
                                      "Burkholderia contaminans", "Burkholderia stabilis", "Burkholderia anthina",
                                      "Burkholderia pyrrocinia", "Burkholderia lata", "Burkholderia arboris",
                                      "Burkholderia metallica", "Burkholderia seminalis", "Burkholderia ubonensis",
                                      "Burkholderia latens", "Burkholderia diffusa", "Burkholderia puraquae"],
     "Species of the B. cepacia complex are not separated by 16S; recA sequencing or MLST is used."),
    ("Burkholderia pseudomallei group", ["Burkholderia pseudomallei", "Burkholderia mallei",
                                         "Burkholderia thailandensis", "Burkholderia humptydooensis"],
     "B. pseudomallei and B. mallei are hazardous pathogens: do not rely on 16S alone; send the isolate to a "
     "reference laboratory."),
    ("Enterobacter cloacae complex", ["Enterobacter cloacae", "Enterobacter hormaechei", "Enterobacter asburiae",
                                      "Enterobacter kobei", "Enterobacter ludwigii", "Enterobacter roggenkampii",
                                      "Enterobacter mori", "Enterobacter bugandensis", "Enterobacter chengduensis",
                                      "Enterobacter quasihormaechei", "Enterobacter sichuanensis"],
     "Members of the E. cloacae complex are not separated by 16S; hsp60 sequencing or MALDI-TOF is used."),
    ("Klebsiella pneumoniae complex", ["Klebsiella pneumoniae", "Klebsiella quasipneumoniae", "Klebsiella variicola",
                                       "Klebsiella africana", "Klebsiella quasivariicola"],
     "The K. pneumoniae complex is not separated by 16S; rpoB sequencing or MALDI-TOF is used."),
    ("Acinetobacter baumannii-calcoaceticus complex", ["Acinetobacter baumannii", "Acinetobacter calcoaceticus",
                                                       "Acinetobacter pittii", "Acinetobacter nosocomialis",
                                                       "Acinetobacter seifertii", "Acinetobacter dijkshoorniae",
                                                       "Acinetobacter lactucae"],
     "Species of the A. baumannii-calcoaceticus complex are not separated by 16S; rpoB sequencing or MALDI-TOF is used."),
    ("Mycobacterium tuberculosis complex", ["Mycobacterium tuberculosis", "Mycobacterium bovis", "Mycobacterium africanum",
                                            "Mycobacterium microti", "Mycobacterium canettii", "Mycobacterium caprae",
                                            "Mycobacterium pinnipedii", "Mycobacterium orygis", "Mycobacterium mungi"],
     "16S identifies the M. tuberculosis complex, not the species within it. Handle the isolate under biosafety level 3 "
     "and confirm with an approved molecular test."),
    ("Mycobacterium abscessus / chelonae group", ["Mycobacteroides abscessus", "Mycobacterium abscessus",
                                                   "Mycobacteroides chelonae", "Mycobacterium chelonae",
                                                   "Mycobacteroides immunogenum", "Mycobacterium immunogenum",
                                                   "Mycobacteroides saopaulense", "Mycobacterium saopaulense"],
     "16S does not separate M. abscessus from M. chelonae; rpoB or hsp65 sequencing is used."),
    ("Brucella", ["Brucella", "Ochrobactrum"],
     "Brucella species share almost identical 16S sequences, and Brucella is a laboratory hazard: handle the isolate "
     "under biosafety level 3 and send it to a reference laboratory."),
    ("Yersinia pestis / pseudotuberculosis", ["Yersinia pestis", "Yersinia pseudotuberculosis",
                                              "Yersinia similis", "Yersinia wautersii"],
     "16S does not separate Y. pestis from Y. pseudotuberculosis. If Y. pestis is possible, send the isolate to a "
     "reference laboratory."),
    ("Aspergillus section Fumigati", ["Aspergillus fumigatus", "Aspergillus lentulus", "Aspergillus fischeri",
                                      "Aspergillus udagawae", "Aspergillus thermomutatus", "Aspergillus felis",
                                      "Neosartorya"],
     "ITS does not separate species of Aspergillus section Fumigati, which differ in antifungal susceptibility; "
     "beta-tubulin or calmodulin sequencing is used."),
    ("Aspergillus section Nigri", ["Aspergillus niger", "Aspergillus foetidus", "Aspergillus tubingensis",
                                   "Aspergillus welwitschiae", "Aspergillus awamori", "Aspergillus brasiliensis",
                                   "Aspergillus vadensis", "Aspergillus luchuensis", "Aspergillus neoniger",
                                   "Aspergillus costaricaensis", "Aspergillus piperis", "Aspergillus eucalypticola"],
     "ITS does not separate the black aspergilli (section Nigri); calmodulin or beta-tubulin sequencing is used."),
    ("Candida parapsilosis complex", ["Candida parapsilosis", "Candida orthopsilosis", "Candida metapsilosis"],
     "If the ITS matches are this close, confirm the species with MALDI-TOF or a species-specific PCR."),
    ("Fusarium species complexes", ["Fusarium", "Neocosmospora"],
     "ITS rarely identifies Fusarium to species; TEF1 (translation elongation factor 1-alpha) sequencing is used."),
]


def _in_group(species: str, members: list[str]) -> bool:
    return any(species == m or species.startswith(m + " ") for m in members) or \
        any(" " not in m and species.split(" ")[0] == m for m in members)


def _genus(species: str) -> str:
    words = species.split()
    if not words:
        return ""
    return words[1] if words[0] in ("Candidatus", "uncultured", "unclassified") and len(words) > 1 else words[0]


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
    hits = [h for h in result.hits if h.coverage >= MEANINGFUL_COVER]
    if not hits:
        result.level = "none"
        result.summary = "No sequence in the database matches most of the read."
        best = max(result.hits, key=lambda h: h.coverage, default=None)
        if best is not None and result.query_length:
            bases = round(best.coverage * result.query_length / 100)
            result.summary += (f" The best partial matches cover only {best.coverage:.0f}% of it (about {bases} of "
                               f"{result.query_length} bases); such short matches occur by chance and do not identify "
                               "the organism, so no identity is given for them. The read may not come from this gene or group of "
                               "organisms: check the primer and the database chosen, or search “Any organism” at NCBI "
                               "BLAST.")
        return
    top = max(hits, key=lambda h: (h.identity * h.coverage, h.bit_score))
    near = []
    for h in sorted(hits, key=lambda h: -h.bit_score):
        if h.identity >= top.identity - CLOSE_IDENTITY and h.coverage >= top.coverage - 5 and h.species != top.species \
                and h.species not in near:
            near.append(h.species)
    result.close = near[:6]
    if near:
        genera = list(dict.fromkeys(_genus(n) for n in [top.species] + near))
        if len(genera) == 1:
            result.genus_summary = f"All the best matches are in the genus {genera[0]}."
        else:
            result.genus_summary = ("The best matches belong to the genera " + ", ".join(genera[:-1])
                                    + f" and {genera[-1]}.")
    if top.identity >= 97:
        for name, members, advice in LOOKALIKE_GROUPS:
            if _in_group(top.species, members):
                result.group, result.group_advice = name, advice
                break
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


def identify(sequence: str, database_name: str, progress=None, download_progress=None) -> Identification:
    """Search on this computer, or submit to NCBI BLAST, wait (following NCBI's polling rules) and return the result.

    `progress(rid, waited, estimate)` reports an NCBI search, `download_progress(fraction)` the first download of
    reference sequences for a search on this computer."""
    if is_local(database_name):
        from .localsearch import search

        return search(sequence, DATABASES[database_name][1], database_name, download_progress)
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
