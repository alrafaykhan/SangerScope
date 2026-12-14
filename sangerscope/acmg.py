"""Automated ACMG/AMP classification of human variants.

The classification comes from GeneBe (genebe.net), which applies the ACMG/AMP
criteria with population, prediction, ClinVar and gene-specific data. GeneBe
states that it is intended only for research purposes. When GeneBe cannot be
reached, SangerScope falls back to its own partial scoring described below.

Partial scoring used as the fallback:

Only the criteria a program can assess from the variant itself and public data
are scored; everything that needs family, phenotype, functional or literature
evidence is left to the reviewer. The result is therefore a starting point,
never a final classification.

Scored criteria
- PVS1 (null variant: nonsense, frameshift, canonical splice site, start lost),
  with reduced strength where nonsense-mediated decay may not occur
  (Abou Tayoun et al. 2018). Assumes loss of function is a disease mechanism
  of the gene.
- PM4 (in-frame deletion/insertion outside a repeat, stop lost).
- PP3 / BP4 for missense variants from REVEL, with the calibrated thresholds of
  Pejaver et al. 2022 (Table 2); BP4 capped at moderate as recommended there.
- PM2_Supporting (absent from gnomAD), BS1 and BA1 from gnomAD v4 allele
  frequencies, with generic thresholds (gene-specific ones are better).

Points and classes follow Tavtigian et al. 2020: supporting 1, moderate 2,
strong 4, very strong 8 (negative for benign); >=10 pathogenic, 6 to 9 likely
pathogenic, 0 to 5 uncertain significance, -1 to -6 likely benign, <=-7 benign.
BA1 alone classifies a variant as benign.

Data: gnomAD (gnomad.broadinstitute.org API) and MyVariant.info (REVEL from
dbNSFP, ClinVar). Only genome positions of the variants are sent.
"""

from __future__ import annotations

import json
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from dataclasses import dataclass, field

GNOMAD_API = "https://gnomad.broadinstitute.org/api"
MYVARIANT_API = "https://myvariant.info/v1/variant"
GENEBE_API = "https://api.genebe.net/cloud/api-public/v1/variants"
GENEBE_VARIANT_PAGE = "https://genebe.net/variant/hg38/"

BA1_AF = 0.05
BS1_AF = 0.01
# REVEL, Pejaver et al. 2022 Table 2 (BP4 capped at moderate)
PP3_STRONG, PP3_MODERATE, PP3_SUPPORTING = 0.932, 0.773, 0.644
BP4_SUPPORTING, BP4_MODERATE = 0.290, 0.183

NOT_ASSESSED = (
    "PS1, PS2, PS3, PS4, PM1, PM3, PM5, PM6, PP1, PP2, PP4, BS2, BS3, BS4, BP1, BP2, BP3, BP5, BP7: "
    "these need family, phenotype, functional, literature or gene-specific evidence and were not scored"
)


class AcmgError(Exception):
    """The public data could not be reached; the message is meant for the user."""


@dataclass
class Criterion:
    code: str
    points: int
    reason: str


@dataclass
class AcmgResult:
    classification: str = "Uncertain significance"
    points: int = 0
    criteria: list[Criterion] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    gnomad_af: float | None = None
    revel: float | None = None
    clinvar: str = ""
    source: str = "SangerScope (partial)"
    url: str = ""

    @property
    def label(self) -> str:
        return f"{self.classification} ({self.points})"

    @property
    def codes(self) -> str:
        return ", ".join(c.code for c in self.criteria)


def classify(points: int, stand_alone_benign: bool = False) -> str:
    if stand_alone_benign:
        return "Benign"
    if points >= 10:
        return "Pathogenic"
    if points >= 6:
        return "Likely pathogenic"
    if points >= 0:
        return "Uncertain significance"
    if points >= -6:
        return "Likely benign"
    return "Benign"


# ----------------------------------------------------------------------------- public data


def _post(url: str, data: bytes, content_type: str, timeout: int = 40) -> dict | list:
    request = urllib.request.Request(url, data=data, headers={"Content-Type": content_type, "User-Agent": "sangerscope"})
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            return json.load(response)
    except (urllib.error.URLError, TimeoutError, OSError, ValueError) as ex:
        raise AcmgError(f"{urllib.parse.urlparse(url).netloc} could not be reached") from ex


def gnomad_frequencies(variant_ids: list[str]) -> dict[str, float | None]:
    """Allele frequency (exomes and genomes of gnomAD v4 combined) per "17-7674220-C-T" id; 0.0 when absent."""
    if not variant_ids:
        return {}
    parts = [
        f'v{i}: variant(variantId: "{vid}", dataset: gnomad_r4) {{ exome {{ ac an }} genome {{ ac an }} }}'
        for i, vid in enumerate(variant_ids)
    ]
    answer = _post(GNOMAD_API, json.dumps({"query": "{ " + " ".join(parts) + " }"}).encode(), "application/json")
    data = answer.get("data") or {}
    other_errors = [e for e in answer.get("errors", []) if "not found" not in str(e.get("message", "")).lower()]
    out: dict[str, float | None] = {}
    for i, vid in enumerate(variant_ids):
        row = data.get(f"v{i}") if isinstance(data, dict) else None
        if row is None:
            out[vid] = None if other_errors else 0.0  # "Variant not found": absent from gnomAD
            continue
        ac, an = _gnomad_counts(row)
        out[vid] = ac / an if an else 0.0
    return out


def _gnomad_counts(row) -> tuple[int, int]:
    """Allele count and number of an answer of gnomAD, which can be one variant or a list of them."""
    rows = row if isinstance(row, list) else [row]
    ac = an = 0
    for item in rows:
        if not isinstance(item, dict):
            continue
        for part in ("exome", "genome"):
            values = item.get(part)
            for value in values if isinstance(values, list) else [values]:
                if isinstance(value, dict):
                    ac += value.get("ac") or 0
                    an += value.get("an") or 0
    return ac, an


def myvariant_annotations(hgvs_ids: list[str]) -> dict[str, dict]:
    """REVEL score and ClinVar significances per hg38 id such as chr17:g.7674220C>T."""
    if not hgvs_ids:
        return {}
    body = urllib.parse.urlencode({"ids": ",".join(hgvs_ids), "fields": "dbnsfp.revel.score,clinvar.rcv.clinical_significance"})
    rows = _post(MYVARIANT_API + "?assembly=hg38", body.encode(), "application/x-www-form-urlencoded")
    out: dict[str, dict] = {}
    for row in rows if isinstance(rows, list) else []:
        if row.get("notfound"):
            continue
        revel = ((row.get("dbnsfp") or {}).get("revel") or {}).get("score")
        if isinstance(revel, list):
            revel = max((x for x in revel if isinstance(x, (int, float))), default=None)
        rcv = (row.get("clinvar") or {}).get("rcv") or []
        if isinstance(rcv, dict):
            rcv = [rcv]
        out[row["query"]] = {
            "revel": revel if isinstance(revel, (int, float)) else None,
            "clinvar": [r.get("clinical_significance") for r in rcv if r.get("clinical_significance")],
        }
    return out


def genebe_classifications(variants: list[tuple[str, int, str, str]]) -> dict[tuple, dict]:
    """GeneBe's answer per (chromosome, position, ref, alt) on hg38, in batches of up to 1000."""
    out: dict[tuple, dict] = {}
    for start in range(0, len(variants), 1000):
        batch = variants[start : start + 1000]
        body = json.dumps([{"chr": c, "pos": p, "ref": r, "alt": a} for c, p, r, a in batch]).encode()
        answer = _post(GENEBE_API + "?genome=hg38", body, "application/json", timeout=90)
        rows = answer.get("variants", []) if isinstance(answer, dict) else []
        for sent, row in zip(batch, rows):
            # GeneBe silently corrects a wrong reference base; such answers are not about our variant
            if row and str(row.get("ref", "")).upper() == sent[2].upper() and str(row.get("alt", "")).upper() == sent[3].upper():
                out[sent] = row
    return out


def from_genebe(row: dict, transcript: str, gene: str, position: tuple) -> AcmgResult | None:
    """AcmgResult from a GeneBe answer, using the entry for our transcript or gene when there is one."""
    entries = row.get("acmg_by_gene") or []
    base = transcript.split(".")[0]
    chosen = next((e for e in entries if str(e.get("transcript", "")).split(".")[0] == base), None)
    chosen = chosen or next((e for e in entries if e.get("gene_symbol") == gene), None)
    if chosen:
        score, verdict, codes = chosen.get("score"), chosen.get("verdict"), chosen.get("criteria") or []
    else:
        score, verdict = row.get("acmg_score"), row.get("acmg_classification")
        codes = [c for c in str(row.get("acmg_criteria") or "").split(",") if c]
    if score is None or not verdict:
        return None
    if isinstance(codes, str):
        codes = [c for c in codes.split(",") if c]
    result = AcmgResult(
        classification=str(verdict).replace("_", " ").capitalize(),
        points=int(score),
        criteria=[Criterion(code, 0, "") for code in codes],
        source="GeneBe",
        url=GENEBE_VARIANT_PAGE + "-".join(str(x) for x in position),
    )
    clinvar = str(row.get("clinvar_classification") or "").replace("_", " ")
    result.clinvar = clinvar[:1].upper() + clinvar[1:] if clinvar else ""
    result.notes.append("Classification by GeneBe (genebe.net), which states that it is intended only for research "
                        "purposes. Criteria based on ClinVar (PP5/BP6) are no longer recommended by ClinGen.")
    return result


def summarise_clinvar(significances: list[str]) -> str:
    if not significances:
        return ""
    counts = Counter(significances)
    top, n = counts.most_common(1)[0]
    groups = {s.lower().replace("/", " ") for s in counts}
    pathogenic = any("pathogenic" in g and "conflicting" not in g for g in groups)
    benign = any("benign" in g and "conflicting" not in g for g in groups)
    if pathogenic and benign:
        return f"Conflicting ({len(significances)} records)"
    return f"{top} ({len(significances)} record{'s' if len(significances) != 1 else ''})"


# ----------------------------------------------------------------------------- evidence


def _null_variant(variant, reference) -> Criterion | None:
    """PVS1 at the strength the variant type allows (simplified ClinGen PVS1 decision tree)."""
    consequence = variant.consequence or ""
    mechanism = "assumes loss of function causes disease in this gene"
    if consequence.startswith("start lost"):
        return Criterion("PVS1_Moderate", 2, f"start codon lost; {mechanism}")
    if consequence.startswith("splice site"):
        return Criterion("PVS1", 8, f"canonical splice site (±1 or ±2); {mechanism}; the effect on the reading frame "
                                    "is not assessed and may lower the strength")
    if consequence.startswith(("nonsense", "frameshift")):
        starts, ends = reference.cdna_start or [], reference.cdna_end or []
        g = variant.g_index
        escape = False
        if len(starts) <= 1:
            escape = True  # no exon junction after the stop
        elif g >= starts[-1]:
            escape = True  # last exon
        elif starts[-2] <= g <= ends[-2] and ends[-2] - g < 50:
            escape = True  # last 50 bases of the penultimate exon
        kind = "premature stop" if consequence.startswith("nonsense") else "frameshift"
        if escape:
            return Criterion("PVS1_Moderate", 2, f"{kind} that may escape nonsense-mediated decay (last exon or last "
                                                 f"50 bases of the penultimate exon); {mechanism}")
        return Criterion("PVS1", 8, f"{kind} expected to cause nonsense-mediated decay; {mechanism}")
    return None


def evaluate(variant, reference, af: float | None, revel: float | None, clinvar: list[str]) -> AcmgResult:
    from .variants import Indel

    result = AcmgResult(gnomad_af=af, revel=revel, clinvar=summarise_clinvar(clinvar))
    consequence = variant.consequence or ""

    null = _null_variant(variant, reference)
    if null:
        result.criteria.append(null)
    elif consequence.startswith(("in-frame", "stop lost")):
        repeat = isinstance(variant, Indel) and len(variant.equiv_expressions) > 1
        if consequence.startswith("stop lost") or not repeat:
            what = "stop codon lost" if consequence.startswith("stop lost") else "in-frame change outside a repeat"
            result.criteria.append(Criterion("PM4", 2, f"protein length changed: {what}"))
        else:
            result.notes.append("PM4 not applied: the in-frame change lies in a repeat")

    if consequence.startswith("missense"):
        if revel is None:
            result.notes.append("PP3/BP4 not assessed: no REVEL score available")
        elif revel >= PP3_STRONG:
            result.criteria.append(Criterion("PP3_Strong", 4, f"REVEL {revel:.3f} ≥ {PP3_STRONG}"))
        elif revel >= PP3_MODERATE:
            result.criteria.append(Criterion("PP3_Moderate", 2, f"REVEL {revel:.3f} ≥ {PP3_MODERATE}"))
        elif revel >= PP3_SUPPORTING:
            result.criteria.append(Criterion("PP3", 1, f"REVEL {revel:.3f} ≥ {PP3_SUPPORTING}"))
        elif revel <= BP4_MODERATE:
            result.criteria.append(Criterion("BP4_Moderate", -2, f"REVEL {revel:.3f} ≤ {BP4_MODERATE}"))
        elif revel <= BP4_SUPPORTING:
            result.criteria.append(Criterion("BP4", -1, f"REVEL {revel:.3f} ≤ {BP4_SUPPORTING}"))
        else:
            result.notes.append(f"PP3/BP4 not met: REVEL {revel:.3f} is between the thresholds")
    elif consequence.startswith("synonymous"):
        result.notes.append("BP7 not assessed: needs a splicing prediction")

    stand_alone = False
    if af is None:
        result.notes.append("population frequency not assessed: gnomAD could not be read")
    elif af > BA1_AF:
        stand_alone = True
        result.criteria.append(Criterion("BA1", -8, f"gnomAD allele frequency {af:.2%} > {BA1_AF:.0%}"))
    elif af > BS1_AF:
        result.criteria.append(Criterion("BS1", -4, f"gnomAD allele frequency {af:.2%} > {BS1_AF:.0%} "
                                                    "(generic threshold; use the gene's own if known)"))
    elif af == 0:
        result.criteria.append(Criterion("PM2_Supporting", 1, "absent from gnomAD v4"))

    result.points = sum(c.points for c in result.criteria)
    result.classification = classify(result.points, stand_alone)
    result.notes.append(NOT_ASSESSED)
    return result


KINDS = {-1: "deletion", 0: "delins", 1: "insertion", 2: "duplication"}  # Indel.type -> kind


def variant_spec(variant) -> tuple[str, int, int, str]:
    """(kind, g1, g2, sequence) used to place a variant on the genome."""
    from .variants import Indel

    if isinstance(variant, Indel):
        return KINDS[variant.type], variant.g_index, variant.g_index2, variant.indel_seq
    return "snv", variant.g_index, variant.g_index, variant.alt_char


def gather(reference, transcript: str, specs: dict) -> dict:
    """Public data per key: {"position": (chr, pos, ref, alt), "af": ..., "revel": ..., "clinvar": [...]}."""
    from concurrent.futures import ThreadPoolExecutor

    from .links import LinkError, hg38_positions

    try:
        positions = hg38_positions(reference, transcript, specs)
    except LinkError as ex:
        raise AcmgError(f"the variants could not be placed on the genome ({ex})") from ex
    gnomad_ids = {k: f"{c}-{p}-{r}-{a}" for k, (c, p, r, a) in positions.items()}
    hgvs_ids = {k: f"chr{c}:g.{p}{r}>{a}" for k, (c, p, r, a) in positions.items() if len(r) == 1 and len(a) == 1}
    def safely(function, *args):
        # an online lookup that fails, or answers in an unexpected form, only leaves its information out
        try:
            return function(*args)
        except Exception:
            return None

    with ThreadPoolExecutor(max_workers=3) as pool:
        genebe = pool.submit(safely, genebe_classifications, sorted(set(positions.values())))
        frequencies = pool.submit(safely, gnomad_frequencies, sorted(set(gnomad_ids.values())))
        annotations = pool.submit(safely, myvariant_annotations, sorted(set(hgvs_ids.values())))
        genebe, frequencies, annotations = genebe.result() or {}, frequencies.result(), annotations.result() or {}
    if not genebe and frequencies is None:
        raise AcmgError("neither GeneBe nor gnomAD could be reached")
    frequencies = frequencies or {}
    out = {}
    for key, position in positions.items():
        note = annotations.get(hgvs_ids.get(key, ""), {})
        out[key] = {"position": position, "af": frequencies.get(gnomad_ids[key]),
                    "revel": note.get("revel"), "clinvar": note.get("clinvar", []), "genebe": genebe.get(position)}
    return out


def apply(variants: list, reference, data: dict) -> None:
    """Attach the classification to each variant as variant.acmg: GeneBe's, else the partial fallback."""
    import re

    transcript = human_transcript(reference)
    gene_match = re.search(r"\(([^)]+)\)", reference.name)
    gene = gene_match.group(1) if gene_match else ""
    for i, v in enumerate(variants):
        row = data.get(i)
        if not row:
            v.acmg = None
            continue
        result = from_genebe(row["genebe"], transcript, gene, row["position"]) if row.get("genebe") else None
        if result is None:
            result = evaluate(v, reference, row["af"], row["revel"], row["clinvar"])
            result.notes.insert(0, "GeneBe had no answer for this variant, so only SangerScope's partial scoring is shown")
        else:
            result.gnomad_af, result.revel = row["af"], row["revel"]
        v.acmg = result


def human_transcript(reference) -> str:
    """The RefSeq transcript accession of a built-in human reference, or "" for other references."""
    import re

    match = re.match(r"^(N[MR]_\d+\.\d+)\(", reference.name)
    return match.group(1) if match else ""


def assess_result(result) -> str:
    """Score all variants of a result; returns "" or a message saying why it could not be done."""
    transcript = human_transcript(result.reference)
    for v in result.variants:
        v.acmg = None
    if not transcript or not result.variants:
        return "" if transcript else "ACMG evidence is scored for the built-in human transcripts only"
    specs = {i: variant_spec(v) for i, v in enumerate(result.variants)}
    try:
        data = gather(result.reference, transcript, specs)
    except AcmgError as ex:
        return f"ACMG evidence could not be scored: {ex}"
    apply(result.variants, result.reference, data)
    missing = sum(1 for v in result.variants if v.acmg is None)
    return f"{missing} variant(s) could not be placed on the genome and have no ACMG evidence" if missing else ""
