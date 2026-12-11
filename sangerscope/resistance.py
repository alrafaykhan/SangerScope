"""Known drug-resistance mutations in genes of bacteria, looked up for the variants found.

The catalogue is a short, conservative selection of well-established
mutations: for Mycobacterium tuberculosis from the WHO catalogue of mutations
(2nd edition, 2023; grading "associated with resistance"), for quinolone
resistance in other bacteria from the quinolone-resistance determining
regions (QRDR) of gyrA and parC described in the literature. A mutation is
reported only when the reference is the gene of a matching organism and the
reference amino acid at that codon is the expected one, so that a different
numbering is not misread. Absence of a listed mutation does not mean the
organism is susceptible: resistance can have other causes, and phenotypic
testing remains the reference.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

WHO_TB = "WHO catalogue of mutations in Mycobacterium tuberculosis complex, 2nd edition (2023)"
QRDR = "quinolone-resistance determining region (Hooper & Jacoby 2015; Redgrave et al. 2014)"

MTBC = ["Mycobacterium tuberculosis", "Mycobacterium bovis", "Mycobacterium africanum", "Mycobacterium canettii",
        "Mycobacterium caprae", "Mycobacterium microti", "Mycobacterium orygis", "Mycobacterium pinnipedii"]
ENTEROBACTERALES = ["Escherichia", "Shigella", "Klebsiella", "Salmonella", "Enterobacter", "Citrobacter",
                    "Proteus", "Serratia", "Morganella"]

# (gene, organisms, rule, drug, level, note, source)
#   rule: ("codon", ref_aa, codon, alt_aas or None)  any listed (or any) amino acid change at the codon
#         ("region", first codon, last codon)        any non-synonymous change or in-frame indel in the region
#         ("lof",)                                   nonsense, frameshift or start-loss anywhere in the gene
#         ("nt", "c.-15C>T")                         one nucleotide change
CATALOGUE = [
    ("rpoB", MTBC, ("region", 426, 452), "Rifampicin", "associated with resistance",
     "Change in the rifampicin resistance-determining region (RRDR, codons 426-452). A few RRDR mutations "
     "(for example L430P, D435Y, H445L/N, L452P) give low-level resistance that phenotypic tests can miss.", WHO_TB),
    ("rpoB", MTBC, ("codon", "Ile", 491, ["Phe"]), "Rifampicin", "associated with resistance",
     "I491F lies outside the RRDR and is missed by many rapid tests.", WHO_TB),
    ("rpoB", MTBC, ("codon", "Val", 170, ["Phe"]), "Rifampicin", "associated with resistance",
     "V170F lies outside the RRDR.", WHO_TB),
    ("katG", MTBC, ("codon", "Ser", 315, None), "Isoniazid", "associated with resistance (high level)",
     "katG S315 mutations are the most common cause of isoniazid resistance.", WHO_TB),
    ("katG", MTBC, ("lof",), "Isoniazid", "associated with resistance",
     "Loss of function of katG (nonsense or frameshift).", WHO_TB),
    ("fabG1", MTBC, ("nt", "c.-15C>T"), "Isoniazid (low level), ethionamide", "associated with resistance",
     "fabG1-inhA promoter mutation c.-15C>T (also written inhA c.-777C>T or -15C>T).", WHO_TB),
    ("fabG1", MTBC, ("nt", "c.-8T>C"), "Isoniazid (low level), ethionamide", "associated with resistance",
     "fabG1-inhA promoter mutation.", WHO_TB),
    ("fabG1", MTBC, ("nt", "c.-8T>A"), "Isoniazid (low level), ethionamide", "associated with resistance",
     "fabG1-inhA promoter mutation.", WHO_TB),
    ("fabG1", MTBC, ("nt", "c.-17G>T"), "Isoniazid (low level), ethionamide", "associated with resistance",
     "fabG1-inhA promoter mutation.", WHO_TB),
    ("inhA", MTBC, ("codon", "Ser", 94, ["Ala"]), "Isoniazid, ethionamide", "associated with resistance",
     "inhA S94A.", WHO_TB),
    ("embB", MTBC, ("codon", "Met", 306, ["Val", "Ile", "Leu"]), "Ethambutol", "associated with resistance",
     "embB M306 mutations.", WHO_TB),
    ("embB", MTBC, ("codon", "Gly", 406, ["Ala", "Asp", "Ser", "Cys"]), "Ethambutol", "associated with resistance",
     "embB G406 mutations.", WHO_TB),
    ("embB", MTBC, ("codon", "Gln", 497, ["Arg", "Lys"]), "Ethambutol", "associated with resistance",
     "embB Q497 mutations.", WHO_TB),
    ("pncA", MTBC, ("region", 1, 187), "Pyrazinamide", "probably associated with resistance",
     "Most amino acid changes, insertions and deletions in pncA cause pyrazinamide resistance; a few are "
     "neutral. Confirm with the WHO catalogue or phenotypic testing.", WHO_TB),
    ("pncA", MTBC, ("lof",), "Pyrazinamide", "associated with resistance",
     "Loss of function of pncA (nonsense or frameshift).", WHO_TB),
    ("gyrA", MTBC, ("codon", "Ala", 90, ["Val"]), "Fluoroquinolones (levofloxacin, moxifloxacin)",
     "associated with resistance", "gyrA A90V.", WHO_TB),
    ("gyrA", MTBC, ("codon", "Ser", 91, ["Pro"]), "Fluoroquinolones (levofloxacin, moxifloxacin)",
     "associated with resistance", "gyrA S91P.", WHO_TB),
    ("gyrA", MTBC, ("codon", "Asp", 94, ["Gly", "Asn", "Tyr", "Ala", "His"]),
     "Fluoroquinolones (levofloxacin, moxifloxacin)", "associated with resistance",
     "gyrA D94 mutations, the most common cause of fluoroquinolone resistance.", WHO_TB),
    ("gyrA", MTBC, ("codon", "Gly", 88, ["Cys", "Ala"]), "Fluoroquinolones", "associated with resistance",
     "gyrA G88 mutations.", WHO_TB),
    ("gyrB", MTBC, ("codon", "Glu", 501, ["Asp"]), "Moxifloxacin", "associated with resistance", "gyrB E501D.", WHO_TB),
    ("rpsL", MTBC, ("codon", "Lys", 43, ["Arg"]), "Streptomycin", "associated with resistance", "rpsL K43R.", WHO_TB),
    ("rpsL", MTBC, ("codon", "Lys", 88, ["Arg", "Gln"]), "Streptomycin", "associated with resistance",
     "rpsL K88 mutations.", WHO_TB),
    ("ethA", MTBC, ("lof",), "Ethionamide", "associated with resistance", "Loss of function of ethA.", WHO_TB),
    ("atpE", MTBC, ("codon", "Ala", 63, ["Pro"]), "Bedaquiline", "associated with resistance", "atpE A63P.", WHO_TB),
    ("Rv0678", MTBC, ("lof",), "Bedaquiline, clofazimine", "associated with resistance",
     "Loss of function of Rv0678 (mmpR5).", WHO_TB),
    ("mmpR5", MTBC, ("lof",), "Bedaquiline, clofazimine", "associated with resistance",
     "Loss of function of mmpR5 (Rv0678).", WHO_TB),
    ("rplC", MTBC, ("codon", "Cys", 154, ["Arg"]), "Linezolid", "associated with resistance", "rplC C154R.", WHO_TB),
    # quinolone resistance in Enterobacterales (E. coli numbering)
    ("gyrA", ENTEROBACTERALES, ("codon", "Ser", 83, ["Leu", "Phe", "Tyr", "Ile"]), "Fluoroquinolones",
     "associated with resistance", "gyrA S83 (QRDR); high-level resistance usually needs a second mutation.", QRDR),
    ("gyrA", ENTEROBACTERALES, ("codon", "Asp", 87, ["Asn", "Gly", "Tyr", "His", "Val"]), "Fluoroquinolones",
     "associated with resistance", "gyrA D87 (QRDR).", QRDR),
    ("parC", ENTEROBACTERALES, ("codon", "Ser", 80, ["Ile", "Arg"]), "Fluoroquinolones",
     "associated with resistance (with gyrA mutations)", "parC S80 (QRDR).", QRDR),
    ("parC", ENTEROBACTERALES, ("codon", "Glu", 84, ["Lys", "Val", "Gly", "Ala"]), "Fluoroquinolones",
     "associated with resistance (with gyrA mutations)", "parC E84 (QRDR).", QRDR),
    # Pseudomonas aeruginosa
    ("gyrA", ["Pseudomonas aeruginosa"], ("codon", "Thr", 83, ["Ile"]), "Fluoroquinolones",
     "associated with resistance", "gyrA T83I (QRDR).", QRDR),
    ("gyrA", ["Pseudomonas aeruginosa"], ("codon", "Asp", 87, ["Asn", "Gly", "Tyr"]), "Fluoroquinolones",
     "associated with resistance", "gyrA D87 (QRDR).", QRDR),
    ("parC", ["Pseudomonas aeruginosa"], ("codon", "Ser", 87, ["Leu", "Trp"]), "Fluoroquinolones",
     "associated with resistance (with gyrA mutations)", "parC S87 (QRDR).", QRDR),
    # Staphylococcus aureus
    ("gyrA", ["Staphylococcus aureus"], ("codon", "Ser", 84, ["Leu", "Ala"]), "Fluoroquinolones",
     "associated with resistance", "gyrA S84 (QRDR).", QRDR),
    ("grlA", ["Staphylococcus aureus"], ("codon", "Ser", 80, ["Phe", "Tyr"]), "Fluoroquinolones",
     "associated with resistance", "grlA (parC) S80 (QRDR).", QRDR),
    ("parC", ["Staphylococcus aureus"], ("codon", "Ser", 80, ["Phe", "Tyr"]), "Fluoroquinolones",
     "associated with resistance", "parC (grlA) S80 (QRDR).", QRDR),
    ("rpoB", ["Staphylococcus aureus"], ("codon", "His", 481, ["Tyr", "Asn", "Asp"]), "Rifampicin",
     "associated with resistance", "rpoB H481.", "Aubry-Damon et al. 1998; Guérillot et al. 2018"),
    # Neisseria gonorrhoeae
    ("gyrA", ["Neisseria gonorrhoeae"], ("codon", "Ser", 91, ["Phe"]), "Ciprofloxacin", "associated with resistance",
     "gyrA S91F, which predicts ciprofloxacin resistance with high accuracy.", "Hemarajata et al. 2016"),
    ("gyrA", ["Neisseria gonorrhoeae"], ("codon", "Asp", 95, ["Asn", "Gly", "Ala"]), "Ciprofloxacin",
     "associated with resistance", "gyrA D95 (QRDR).", QRDR),
    # Helicobacter pylori
    ("gyrA", ["Helicobacter pylori"], ("codon", "Asn", 87, ["Lys", "Ile", "Thr"]), "Levofloxacin",
     "associated with resistance", "gyrA N87.", "Miftahussurur et al. 2016"),
    ("gyrA", ["Helicobacter pylori"], ("codon", "Asp", 91, ["Asn", "Gly", "Tyr"]), "Levofloxacin",
     "associated with resistance", "gyrA D91.", "Miftahussurur et al. 2016"),
]

_PROTEIN = re.compile(r"^p\.\(?([A-Z][a-z]{2})(\d+)(?:_([A-Z][a-z]{2})(\d+))?([A-Z][a-z]{2}|\*|=|Ter|del|ins|dup|delins|fs)?")
LOF_TYPES = ("nonsense", "frameshift", "start lost")
CHANGE_TYPES = ("missense", "nonsense", "frameshift", "in-frame deletion", "in-frame insertion",
                "in-frame duplication", "in-frame delins", "start lost", "stop lost")


@dataclass
class ResistanceHit:
    variant: str
    protein: str
    gene: str
    drug: str
    level: str
    note: str
    source: str


def gene_and_organism(reference) -> tuple[str, str]:
    """('rpoB', 'Mycobacterium tuberculosis H37Rv') from a reference downloaded from NCBI (or named like it)."""
    gene = ""
    match = re.search(r"\(([^)]+)\)", reference.name)
    if match:
        gene = match.group(1)
    else:
        stem = re.sub(r"\.(fasta|fa|fna|gb|gbk|genbank)$", "", reference.name, flags=re.IGNORECASE)
        gene = re.split(r"[_\s|]+", stem)[-1] if stem else ""
    organism = (reference.description or "").split(" | ")[0].strip()
    return gene, organism


def _organism_matches(organism: str, names: list[str]) -> bool:
    return any(organism == n or organism.startswith(n + " ") or organism.split(" ")[0] == n for n in names)


def rules_for(reference) -> list[tuple]:
    gene, organism = gene_and_organism(reference)
    if not gene or not organism:
        return []
    return [r for r in CATALOGUE if r[0].lower() == gene.lower() and _organism_matches(organism, r[1])]


def annotate(result) -> list[ResistanceHit]:
    """Resistance associations of the variants of a result (empty when the gene is not in the catalogue)."""
    rules = rules_for(result.reference)
    hits = []
    for v in result.variants:
        protein = v.protein or ""
        match = _PROTEIN.match(protein)
        consequence = (v.consequence or "").lower()
        ref_aa, codon = (match.group(1), int(match.group(2))) if match else ("", 0)
        last_codon = int(match.group(4)) if match and match.group(4) else codon
        alt = match.group(5) if match else ""
        for gene, _, rule, drug, level, note, source in rules:
            kind = rule[0]
            found = False
            if kind == "nt":
                found = v.hgvs == rule[1]
            elif kind == "lof":
                found = any(t in consequence for t in LOF_TYPES)
            elif kind == "region" and match and any(t in consequence for t in CHANGE_TYPES):
                found = rule[1] <= codon <= rule[2] or rule[1] <= last_codon <= rule[2]
            elif kind == "codon" and match and consequence.startswith("missense"):
                found = codon == rule[2] and ref_aa == rule[1] and (rule[3] is None or alt in rule[3])
            if found:
                hits.append(ResistanceHit(v.hgvs, protein, gene, drug, level, note, source))
                break
    return hits


def catalogue_note(reference) -> str:
    """One line on what is checked for this reference, or '' when the gene is not in the catalogue."""
    rules = rules_for(reference)
    if not rules:
        return ""
    gene, organism = gene_and_organism(reference)
    drugs = sorted({r[3] for r in rules})
    return (f"Known resistance mutations of {gene} ({organism}) are checked: {', '.join(drugs)}. Absence of a listed "
            "mutation does not prove susceptibility.")
