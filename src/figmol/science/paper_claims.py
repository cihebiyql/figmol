"""Reading claimed distances out of paper text, in three isolated steps.

1. ``segment_pages``       page text  -> ``Sentence``       (where sentences start and end, which section they are in)
2. ``classify_sentence``   Sentence   -> ``Classification`` (claim / definition / negation / other, and why)
3. ``extract_quantities``  claim text -> ``Extraction``     (measured distances, and everything that was not one)

Default direction: whatever is not positively understood ends up "not checked", never "confirmed". Step 3 therefore
accounts for *every* number in the sentence. A number is either recognised as something harmless (residue, figure
reference, resolution, ...), accepted as a measured distance because its number format, its unit and the words on both
sides of it are all known, or listed in ``Extraction.unread``. One unread number is enough to block a verdict.

Nothing in this module looks at a structure; comparing with the model is the caller's job.
"""

from __future__ import annotations

import re
import unicodedata
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field

# A longer "distance" is probably a misread number. Only raises an extraction warning, decides nothing.
MAX_PLAUSIBLE_DISTANCE = 200.0
# Shorter than any covalent bond between heavy atoms: an error term, a coordinate or a truncated number.
MIN_PLAUSIBLE_DISTANCE = 1.0
MAX_SENTENCE_CHARS = 700  # longer "sentences" are several sentences the splitter could not separate

# ======================================================================================================================
# Step 1: sentences
# ======================================================================================================================


@dataclass(frozen=True)
class Sentence:
    text: str  # whitespace collapsed, words hyphenated across lines rejoined
    page: int  # 1-based
    start: int  # offsets into the raw page text
    end: int
    section: str  # one of SECTIONS
    complete: bool  # False when the beginning or the end was visibly cut off
    hyphenated_text: str  # same, but keeping the hyphen of words split across lines ("cut-\noff" -> "cut-off")


SECTIONS = (
    "abstract", "introduction", "results", "results_and_discussion", "discussion", "conclusion", "methods",
    "figure_caption", "supplementary", "references", "back_matter", "unknown",
)

# Headings are compared by their letters only, so numbering, spacing and glued words do not matter.
_HEADINGS: dict[str, str] = {
    **dict.fromkeys(("abstract", "summary"), "abstract"),
    **dict.fromkeys(("introduction", "background"), "introduction"),
    **dict.fromkeys(("results", "result"), "results"),
    **dict.fromkeys(("resultsanddiscussion", "resultsanddiscussions", "resultanddiscussion"), "results_and_discussion"),
    **dict.fromkeys(("discussion", "discussions", "discussionandconclusion", "discussionandconclusions"), "discussion"),
    **dict.fromkeys(("conclusion", "conclusions", "concludingremarks"), "conclusion"),
    **dict.fromkeys(
        (
            "methods", "method", "materialsandmethods", "materialandmethods", "materialandmethod", "materialsandmethod",
            "materialsmethods", "methodsandmaterials", "methodssummary", "onlinemethods", "starmethods", "methoddetails",
            "supplementarymethods", "supplementalmethods", "supportingmethods", "extendedmethods", "experimentalmethods",
            "experimentalprocedures", "experimentalprocedure", "experimentalsection", "experimental", "computationalmethods",
            "computationaldetails", "quantificationandstatisticalanalysis",
            # Sub-headings that only occur inside Methods, for papers whose main heading was lost in extraction
            "crystallization", "crystallizationanddatacollection", "datacollectionandrefinement", "datacollectionandprocessing",
            "structuredetermination", "structuredeterminationandrefinement", "moleculardynamicssimulations", "statisticalanalysis",
            "moleculardynamicssimulation", "proteinexpressionandpurification", "modelbuildingandrefinement",
        ),
        "methods",
    ),
    **dict.fromkeys(
        ("supplementaryinformation", "supplementarymaterial", "supplementarymaterials", "supportinginformation",
         "supplementarydata", "supplementaryresults", "supplementaryfigures", "supplementarytables", "extendeddata", "appendix"),
        "supplementary",
    ),
    **dict.fromkeys(("references", "reference", "bibliography", "literaturecited", "referencesandnotes"), "references"),
    **dict.fromkeys(
        ("acknowledgements", "acknowledgments", "acknowledgement", "acknowledgment", "authorcontributions", "dataavailability",
         "dataavailabilitystatement", "codeavailability", "competinginterests", "conflictofinterest", "conflictsofinterest",
         "declarationofinterests", "funding", "additionalinformation", "keyresourcestable"),
        "back_matter",
    ),
    **dict.fromkeys(("figurelegends", "figurelegend", "figurecaptions"), "figure_caption"),
}
_RUN_IN_HEADING_RE = re.compile(r"\s*([A-Z][A-Za-z ]{4,40}?)\s*[.:]\s+(?=[A-Z])")
_CAPTION_RE = re.compile(
    r"\s*(?:(?:Supplementary|Supplemental|Extended\s+Data)\s+)?(?:Fig(?:ure)?\.?|FIG(?:URE)?\.?|Table|TABLE|Scheme|SCHEME)\s*S?\d+[A-Za-z]?\s*(?:[.:|]|(?=\s[A-Z][a-z]))"
)

_ABBREVIATIONS = {
    "fig", "figs", "eq", "eqs", "ref", "refs", "tab", "al", "ca", "approx", "vs", "e.g", "i.e", "eg", "ie", "dr", "prof", "no", "nos", "cf", "resp", "suppl", "supp", "vol", "ed", "eds",
    "mr", "mrs", "ms", "st", "max", "min", "r.m.s.d", "r.m.s", "viz", "sec", "chap", "mol", "int", "est", "temp", "conc", "aka", "a.k.a", "incl",
}
_TERMINAL_RE = re.compile(r"[.!?。！？]+[)\]\"'”’»]*")
_CONTINUES_AFTER_RE = re.compile(
    r"(?:[,(\[/=~<>≤≥±\-\u2010-\u2015\u2212]|\b(?:a|an|the|of|to|at|in|on|by|for|from|with|and|or|nor|but|that|than|as|is|are|was|were|be|no|not|between"
    r"|via|its|their|which|where|when|while|whereas|if|about|approximately|both|does|do|did|has|have|had|cannot|can|could|may|might|evidence))\s*$",
    re.IGNORECASE,
)
_CJK_RE = re.compile(r"[\u3040-\u30ff\u3400-\u9fff\uac00-\ud7af]")
_LIGATURES = str.maketrans({"ﬁ": "fi", "ﬂ": "fl", "ﬀ": "ff", "ﬃ": "ffi", "ﬄ": "ffl", "\u00ad": "", "\u200b": "", "\ufeff": ""})
_LINE_HYPHEN_RE = re.compile(r"(?<=[A-Za-z])[-\u2010\u2011][ \t]*\r?\n\s*(?=[a-z])")
_PAREN_GRACE = 600  # an unclosed "(" stops holding a sentence open after this many characters


def _normalise(raw: str, hyphen: str) -> str:
    text = unicodedata.normalize("NFC", raw.translate(_LIGATURES))  # also maps U+212B and A + ring to U+00C5
    return " ".join(_LINE_HYPHEN_RE.sub(hyphen, text).split())


def _heading_section(line: str) -> str | None:
    s = re.sub(r"^\s*(?:[IVX]+[.)]\s+)?[\d.\s|■•]*", "", line).strip()
    if not s or len(s) > 60 or not s[0].isupper() or re.search(r"[,;]", s):
        return None
    return _HEADINGS.get(re.sub(r"[^a-z]", "", s.lower().replace("&", "and")))


def _is_sentence_end(text: str, piece_start: int, m: re.Match[str]) -> bool:
    """Whether terminal punctuation really ends the sentence. In doubt it does not: a merged sentence is only ever less checkable."""
    nxt = m.end()
    if nxt >= len(text):
        return True
    if text[m.start()] in "。！？":
        return True
    if not text[nxt].isspace():
        return False
    rest = text[nxt:].lstrip()
    lead = rest.lstrip("\"'“‘([")[:1]
    if lead and not (lead.isupper() or _CJK_RE.match(lead)):
        return False  # lower case, digit or symbol: "cf. 5.9 Å", "2.\n7 Å", "et al. (2020)"
    if text[m.start()] == ".":
        word = re.search(r"([A-Za-z][A-Za-z.]*)$", text[piece_start : m.start()])
        if word and (word[1].lower() in _ABBREVIATIONS or word[1].lower().split(".")[-1] in {"al", "fig", "figs"}):
            return False
        if word and re.fullmatch(r"[A-Z]", word[1]) and not re.search(r"\d\s*[˚°]?\s*A$", text[piece_start : m.start()]):
            return False  # initials, "E. coli", "chain A."
    piece = text[piece_start : m.end()]
    if _CAPTION_RE.fullmatch(piece):
        return False  # "Figure 1. Overview": the label belongs to the title
    return not (piece.count("(") > piece.count(")") and len(piece) < _PAREN_GRACE)


def _split_block(text: str) -> list[tuple[int, int, bool]]:
    """(start, end, ends properly) of the sentences in one block of running text."""
    out: list[tuple[int, int, bool]] = []
    start = 0
    events = sorted(
        [(m.start(), 1, m) for m in _TERMINAL_RE.finditer(text)] + [(m.start(), 0, m) for m in re.finditer(r"\n[ \t\r]*\n\s*", text)],
        key=lambda e: e[:2],
    )
    for pos, is_punct, m in events:
        if pos < start:
            continue
        if is_punct:
            if _is_sentence_end(text, start, m):
                out.append((start, m.end(), True))
                start = m.end()
        elif text[start:pos].strip():
            # A blank line ends the sentence unless one side shows that it goes on
            rest = text[m.end() : m.end() + 1]
            if rest and not (rest.islower() or rest.isdigit() or rest in "([Å°˚±~=<>≤≥),;.") and not _CONTINUES_AFTER_RE.search(text[start:pos]):
                out.append((start, pos, False))
                start = m.end()
    if text[start:].strip():
        out.append((start, len(text), False))
    return out


def segment_pages(pages: Sequence[str]) -> list[Sentence]:
    """Split page texts into sentences with their section. The section carries over page breaks; before any heading it is "unknown"."""
    sentences: list[Sentence] = []
    section = "unknown"
    cut_at_page_end = last_ends = False
    for page_no, page in enumerate(pages, start=1):
        # (start, end, section, section after the first sentence)
        blocks: list[tuple[int, int, str, str]] = []
        block_start = 0
        caption = False
        pos = 0

        def _close(end: int, open_caption: bool = False) -> None:
            if page[block_start:end].strip():  # noqa: B023
                if not caption:  # noqa: B023
                    blocks.append((block_start, end, section, section))  # noqa: B023
                else:
                    # Without a blank line we cannot see where the caption ends, so only its first sentence is labelled as one.
                    # Methods stays Methods: dropping it would turn criteria into claims.
                    after = "figure_caption" if not open_caption else section if section in ("methods", "references") else "unknown"  # noqa: B023
                    blocks.append((block_start, end, "figure_caption", after))  # noqa: B023

        for line in page.splitlines(keepends=True):
            line_start, pos = pos, pos + len(line)
            new_section = _heading_section(line)
            run_in = _RUN_IN_HEADING_RE.match(line) if new_section is None else None
            run_in_section = _heading_section(run_in[1]) if run_in else None
            if new_section or run_in_section:
                _close(line_start, open_caption=True)
                section, caption = new_section or run_in_section or section, False
                block_start = pos if new_section else line_start + (run_in.end() if run_in else 0)
            elif _CAPTION_RE.match(line):
                _close(line_start, open_caption=True)
                caption, block_start = True, line_start
            elif caption and not line.strip():
                _close(line_start)
                caption, block_start = False, pos
        _close(len(page), open_caption=True)

        first = True
        for b_start, b_end, b_section, b_after in blocks:
            for i, (s, e, ends) in enumerate(_split_block(page[b_start:b_end])):
                raw = page[b_start + s : b_start + e]
                text = _normalise(raw, "")
                if not text:
                    continue
                sentences.append(
                    Sentence(
                        text=text,
                        page=page_no,
                        start=b_start + s + len(raw) - len(raw.lstrip()),
                        end=b_start + s + len(raw.rstrip()),
                        section=b_section if i == 0 else b_after,
                        # Sentences are never split before a lower-case word, so one that starts with it lost its beginning
                        complete=ends and not (first and cut_at_page_end) and not (sentences and text[0].islower()),
                        hyphenated_text=_normalise(raw, "-"),
                    )
                )
                first = False
                last_ends = ends
        if not first:
            cut_at_page_end = not last_ends
    if sentences and not last_ends and not (len(sentences) > 1 and sentences[-1].text[0].islower()) and not _CONTINUES_AFTER_RE.search(sentences[-1].text):
        # Nothing follows the last sentence of the document, so a missing full stop is not a sign of a cut
        last = sentences[-1]
        only_on_page = len(sentences) == 1 or sentences[-2].page == last.page
        if only_on_page:
            sentences[-1] = Sentence(last.text, last.page, last.start, last.end, last.section, True, last.hyphenated_text)
    return sentences


# ======================================================================================================================
# Step 2: what kind of sentence is it
# ======================================================================================================================


@dataclass(frozen=True)
class Entity:
    """A residue, mutation or modified residue named in the sentence."""

    start: int
    end: int
    key: str
    is_mutation: bool = False


@dataclass(frozen=True)
class Classification:
    kind: str  # claim | definition | negation | other
    evidence: tuple[str, ...]  # "rule: matched text", never empty
    asides: tuple[tuple[int, int], ...] = ()  # parentheses about a mutant, e.g. "(disrupted by K417N)"


def _rules(*items: tuple[str, str]) -> list[tuple[str, re.Pattern[str]]]:
    return [(name, re.compile(pat, re.IGNORECASE)) for name, pat in items]


_NUMBER_WORD = r"(?:one|two|three|four|five|six|seven|eight|nine|ten|twelve|fifteen|twenty)"
_DEFINITION_RULES = _rules(
    ("defined as", r"\b(?:re)?defin(?:e|es|ed|ing|ition|itions)\b"),
    ("considered", r"\b(?:is|are|was|were|be|been|being|we)\s+(?:\w+\s+){0,2}(?:considered|regarded|classified|counted|deemed|treated)\b|\bconsidered\s+(?:as|to)\b|\bwe\s+consider\b"),
    ("cutoff", r"\bcut\s?-?\s?offs?\b"),
    ("criterion", r"\bcriteri(?:on|a|ons)\b"),
    ("threshold", r"\bthresholds?\b"),
    ("within X of", rf"\bwithin\s*(?:(?:a|an|the|about|approximately|around|ca\.?|roughly|circa|only|distances?|radius|shell|of|less|than|up|to)\s+)*[~≈<≤]?\s*(?:\d|{_NUMBER_WORD}\b)"),
    ("assigned when", r"\bassigned\s+(?:when|if|as|to|based|using|by|where)\b"),
    ("we used", r"\bwe\s+(?:used|applied|chose|selected|set|required|employed|allowed)\b|\b(?:was|were)\s+(?:used|applied|chosen|set|required|imposed|employed)\b|\busing\s+an?\s+[\d.]"),
    ("if the distance", r"\b(?:if|when|whenever|where|provided|only\s+if)\b[^.;]{0,40}\bdistances?\b|\bdistances?\b[^.;]{0,30}\b(?:must|should|had\s+to|has\s+to)\b"),
    ("computed with", r"\b(?:was|were)\s+(?:calculated|computed|identified|analy[sz]ed|generated)\s+(?:using|with|by|in|from)\b"),
    ("restraint", r"\brestrain(?:t|ts|ed)\b|\bconstrain(?:t|ts|ed)\b"),
)
_NEGATION_RULES = _rules(
    ("not", r"\bnot\b|\bcannot\b|\b(?:do|does|did|is|are|was|were|ca|can|could|would|has|have|had|wo)\s?n\s?['’´`]\s?t\b"),
    ("no", r"\bno\b(?!\.?\s*\d)|\bnone\b|\bneither\b|\bnor\b|\bnever\b|\bno\s?longer\b|\bnothing\b"),
    ("failed to", r"\bfail(?:s|ed|ing|ure)?\b|\bunable\b|\binability\b|\bincapable\b"),
    ("absent", r"\babsen(?:t|ce)\b|\bmissing\b|\bdevoid\b|\bwithout\b|\bnon-?\s?(?:existent|interacting|contacting|bonded|bonding|productive)\b"),
    ("lacks", r"\black(?:s|ed|ing)?\b"),
    ("lost", r"\blos(?:t|s|es|ing|e)\b|\babolish\w*|\babrogat\w*|\bdisrupt\w*|\beliminat\w*|\bprevent\w*|\bpreclud\w*|\bremov(?:e|es|ed|al|ing)\b|\bbroken\b|\bbreaks?\b|\bbreaking\b|\bprohibit\w*|\bimpair\w*|\bimpossible\b"),
    ("too far", r"\btoo\s+(?:far|long|distant|large)\b|\bout\s+of\s+(?:reach|range)\b|\bbeyond\s+(?:the\s+)?(?:reach|range|hydrogen|contact)\w*"),
    ("rather than", r"\brather\s+than\b|\binstead\b|\bhardly\b|\bbarely\b|\brarely\b|\bseldom\b|\bunlikely\b|\bexclud\w*|\bin\s+lieu\b"),
)
_OTHER_RULES = _rules(
    ("hedged or hypothetical", r"\b(?:may|might|could|would|should|can|must|if|unless|presumably|possibl[ey]|potential(?:ly)?|probabl[ey]|likely|perhaps|putative(?:ly)?|hypothe\w+|expect\w*|suggest\w*|propos\w+|speculat\w+|appears?|seems?)\b"),
    ("predicted or simulated", r"\b(?:predict\w*|simulat\w*|docked|docking|modell?ed|homology\s+model\w*|trajector\w+|MD|in\s+silico|AlphaFold\w*|on\s+average|averaged?|mean)\b"),
    ("another structure or state", r"\b(?:mutants?|apo|homolog\w*|ortholog\w*|paralog\w*|previous(?:ly)?|earlier|reported|unlike|contrast|analogous|equivalent|corresponding|counterparts?|other\s+(?:structures?|complex(?:es)?))\b"),
    ("comparison", r"\b(?:compar(?:e|ed|ing|ison|able)|versus|vs|relative\s+to|than|respectively)\b"),
)
# PDF text layers split and glue words ("th reshold", "doesnotform"): look for unmistakable letter runs as well.
_GLUED_DEFINITION = ("cutoff", "threshold", "criterion", "criteria", "definedas", "wereconsidered", "wasconsidered", "assignedwhen", "ifthedistance")
_GLUED_NEGATION = (
    "doesnot", "donot", "didnot", "isnot", "arenot", "wasnot", "werenot", "cannot", "hasnot", "havenot", "nocontact", "nohydrogenbond", "nosaltbridge",
    "nointeraction", "nodirect", "failedto", "failsto", "failto", "absenceof", "isabsent", "areabsent", "wereabsent", "wasabsent", "lackof", "lacksa", "nolonger",
)
# Before a cue is trusted the sentence must say what the residues do; a list of names is not a claim.
_CONTACT_WORD = (
    r"(?:hydrogen[- ]?bond\w*|h-?bond\w*|salt[- ]?bridge\w*|ion\s+pairs?|ionic|electrostatic|water[- ](?:mediated|bridge\w*)|stack\w*|hydrophobic|van\s+der\s+waals"
    r"|vdw|coordinat\w*|covalent\w*|disulfide|thioether|lactam|contacts?|contacting|interact\w*|bonds?|bonded|bridges?|bridging|distances?|separat\w*|apart|away|packs?|packing|engag\w*)"
)
_CONTACT_RE = re.compile(rf"\b{_CONTACT_WORD}\b", re.IGNORECASE)
_LENGTH_SIGN_RE = re.compile(r"Å|[˚°º∘]\s?A\b|\bA\s?[˚°º∘]|[Aa]ngstr|Ã…|Ã\x85|â„«|\d\s*(?:A|nm|pm)\b")


def _hits(rules: list[tuple[str, re.Pattern[str]]], *texts: str) -> list[str]:
    out = []
    for name, pat in rules:
        m = next((m for t in texts if (m := pat.search(t))), None)
        if m:
            out.append(f"{name}: '{m[0].strip()}'")
    return out


def has_length_sign(text: str) -> bool:
    return bool(_LENGTH_SIGN_RE.search(text))


def mentions_contact(text: str) -> bool:
    return bool(_CONTACT_RE.search(text))


def classify_sentence(sentence: Sentence, entities: Sequence[Entity]) -> Classification:
    """Assign one class and say which words decided it. Order matters: only what no other rule catches can be a claim."""
    if sentence.section == "methods":
        return Classification("definition", ("section: methods",))
    if sentence.section in ("references", "back_matter"):
        return Classification("other", (f"section: {sentence.section}",))

    # "(disrupted by K417N)" talks about the mutant; the caller must make sure that the mutant is not what is loaded
    asides = tuple(
        (m.start(), m.end())
        for m in re.finditer(r"\([^()]*\)", sentence.text)
        if any(e.is_mutation and m.start() <= e.start < m.end() for e in entities) and not has_length_sign(m[0])
    )
    # Residue names are blanked so that they cannot be part of a match
    texts = []
    blanked = sentence.text
    for a, b in asides:
        blanked = blanked[:a] + " " * (b - a) + blanked[b:]
    for e in entities:
        blanked = blanked[: e.start] + "#" * (e.end - e.start) + blanked[e.end :]
    texts.append(blanked)
    if sentence.hyphenated_text != sentence.text and not asides:
        texts.append(sentence.hyphenated_text)
    glued = re.sub(r"[^a-z]", "", blanked.lower())

    found = _hits(_DEFINITION_RULES, *texts) or [f"glued words: '{w}'" for w in _GLUED_DEFINITION if w in glued]
    if found:
        return Classification("definition", tuple(found), asides)
    found = _hits(_NEGATION_RULES, *texts) or [f"glued words: '{w}'" for w in _GLUED_NEGATION if w in glued]
    if found:
        return Classification("negation", tuple(found), asides)
    if not sentence.complete:
        return Classification("other", ("fragment: the sentence is cut off",), asides)
    if len(sentence.text) > MAX_SENTENCE_CHARS:
        return Classification("other", (f"unreadable: {len(sentence.text)} characters without a sentence end",), asides)
    if _CJK_RE.search(sentence.text):
        return Classification("other", ("language: only English sentences are read",), asides)
    if sentence.text.rstrip("\"'”’)").endswith("?"):
        return Classification("other", ("question",), asides)
    found = _hits(_OTHER_RULES, *texts)
    if found:
        return Classification("other", tuple(found), asides)
    if not entities:
        return Classification("other", ("no residue is named",), asides)
    m = _CONTACT_RE.search(blanked)
    if m is None:
        return Classification("other", ("no contact or distance is stated",), asides)
    return Classification("claim", (f"contact wording: '{m[0]}'", *(["length unit present"] if has_length_sign(blanked) else [])), asides)


# ======================================================================================================================
# Step 3: numbers
# ======================================================================================================================


@dataclass(frozen=True)
class Measurement:
    value_a: float  # in Å
    uncertainty_a: float | None  # claimed ± in Å
    raw: str
    unit: str  # as written
    start: int
    end: int


@dataclass(frozen=True)
class Quantity:
    raw: str
    reason: str
    start: int


@dataclass
class Extraction:
    measurements: list[Measurement] = field(default_factory=list)
    ranges: list[Quantity] = field(default_factory=list)  # read, but an interval is not one measured distance
    other: list[Quantity] = field(default_factory=list)  # positively recognised as something else
    unread: list[Quantity] = field(default_factory=list)  # everything else; blocks any verdict
    warnings: list[str] = field(default_factory=list)


_NUM_RE = re.compile(r"\d+(?:[.,·]\d+)*|(?<!\d)[.·]\d+")
_PLAIN_NUM_RE = re.compile(r"\d{1,4}(?:\.\d{1,3})?")
_THOUSANDS_RE = re.compile(r"\d{1,3}(?:,\d{3})+(?:\.\d+)?")

# The only spellings accepted as a unit of length; anything else leaves its number unread.
_ANGSTROM = r"(?:[ÅåA]ngstr[öo]e?ms?\b|angstr[öo]e?ms?\b|ANGSTR[ÖO]MS?\b|Å(?![A-Za-zÀ-ÿ])|Â?[˚°º∘]\s?A(?![A-Za-z])|A\s?[˚°º∘](?![A-Za-z])|Ã…|Ã\x85|â„«)"
_UNIT_RE = re.compile(
    rf"\s*[-\u2010\u2011]?\s*(?P<sq>(?:square|sq\.?|cubic)\s+)?(?:(?P<ang>{_ANGSTROM})|(?P<nm>nm(?![A-Za-z]))|(?P<bare>A(?![A-Za-z\d˚°º∘]|[-\u2010\u2011:]\w)|A(?=2(?!\d)|\^)))"
    r"(?P<pow>\s*(?:[²³⁻⁰¹]|\^\s?[-\u2212]?\d?)|[23](?!\d)|\s+[23](?!\d|[.,]\d)(?!\s*[A-Za-z]*\s*[Å˚°])|\s+(?:squared|cubed)\b|\s*[-\u2212]\s?1(?![\d.])|\s*/\s*[A-Za-zµμ]+)?"
)
_APPROX = r"(?:~|∼|≈|≃|\b(?:about|approximately|around|roughly|nearly|circa|only|just|some)\b|\b(?:approx|ca)\b\.?)"
_ERROR_GAP_RE = re.compile(r"\s*\(?\s*(?:±|\+\s*/\s*[-\u2010-\u2015\u2212])\s*")
_RANGE_GAP_RE = re.compile(rf"\s*(?:[-\u2010-\u2015\u2212~∼]|\b(?:to|through)\b)\s*{_APPROX}?\s*", re.IGNORECASE)
_LIST_GAP_RE = re.compile(rf"\s*(?:,\s*(?:and|or)\b|,|&|\b(?:and|or)\b)\s*{_APPROX}?\s*", re.IGNORECASE)
_BETWEEN_RE = re.compile(rf"\bbetween\s*{_APPROX}?\s*$", re.IGNORECASE)

# Numbers that are recognised by what surrounds them. No pattern may swallow a number that carries a decimal or a unit.
_INT = r"\d{1,4}(?![\d]|[.,·]\d|\s*[-\u2010]?\s*(?:Å|[˚°º∘]\s?A|[Aa]ngstr|nm\b|pm\b|Ã|â))"
_REFERENCE_RES = [
    (
        "figure or table reference",
        re.compile(
            rf"\b(?:Supplementary\s+|Extended\s+Data\s+)?(?:Figs?|Figures?|Tables?|Schemes?|Movies?|Videos?|Eqs?|Equations?|Refs?|References?|Sections?|Panels?|Notes?)\b\.?\s*"
            rf"S?{_INT}\s?[A-Za-z]?\b(?:\s*(?:,|and|&|[-\u2010-\u2015])\s*(?:S?{_INT}[A-Za-z]?|[A-Za-z])(?![A-Za-z]))*",
            re.IGNORECASE,
        ),
    ),
    ("citation", re.compile(rf"\[\s*{_INT}(?:\s*[,;\-\u2010-\u2015]\s*{_INT})*\s*\]")),
    (
        "numbered part",
        re.compile(
            r"\b(?:residues?|positions?|chains?|heli(?:x|ces)|strands?|loops?|domains?|subunits?|protomers?|sites?|subsites?|motifs?|exons?|CDR|TM|type|class|group|peptide)"
            rf"[\s-]?{_INT}(?:\s*(?:,|and|&|[-\u2010-\u2015])\s*{_INT})*(?![A-Za-z])",
            re.IGNORECASE,
        ),
    ),
    (
        "count",
        re.compile(
            rf"\b{_INT}\s+(?:(?:direct|additional|intermolecular|polar|ordered|bound|conserved|N-methylated|\w+-mediated)\s+)*"
            r"(?:hydrogen\s+bonds?|H-?bonds?|salt\s+bridges?|contacts|interactions|residues|water\s+molecules|waters|amino\s+acids|amides|molecules)\b(?!\s+away)",
            re.IGNORECASE,
        ),
    ),
    ("pH", re.compile(r"\bpH\s*(?:of\s+|=\s*)?\d{1,2}(?:\.\d+)?(?!\d|\.\d|\s*(?:Å|[˚°º∘]))")),
    ("year", re.compile(r"(?<=[(\s])(?:19|20)\d\d[a-z]?(?=\s*[);,.])(?!\.\d)")),
    ("ordinal or dimension", re.compile(r"\b\d{1,3}(?:D|st|nd|rd|th)\b|\b\d{1,2}-(?:fold|membered|residue|mer|turn|stranded)\b")),
    (
        "other unit",
        re.compile(r"\b\d+(?:\.\d+)?\s*(?:%|K(?![A-Za-z\d])|°\s?C\b|k?Da\b|kcal\b|kJ\b|mg\b|mL\b|ml\b|(?:ns|ps|ms|min|Hz|MHz)\b)"),
    ),
]
# A label belongs to one number: in "at 5.9 Å RMSD of 1.2 Å" it has its own, and "(2.6 Å resolution) at 5.9 Å" has closed
_LABEL_TAKEN = rf"(?!\.?\)?\s*(?:[=:(]|\b(?:of|is|was|at|to|from)\b)\s*{_APPROX}?\s*\d)"
_LABEL_CLOSED = r"(?:\)(?=\s*(?:[=:]|of\b|is\b|was\b)))?"
_RESOLUTION_AFTER_RE = re.compile(r"(?:\s*-?\s*(?:(?:crystallographic|crystal|cryo-?\s?EM|X-?ray|nominal|global|overall)\s+)*(?:resolution\b|(?:crystal|cryo-?\s?EM|X-?ray)\s+(?:structure|map|data|model)|structure\b|electron\s+density))" + _LABEL_TAKEN, re.IGNORECASE)
_LINK = rf"(?:\s*(?:[=:(]|{_APPROX}|\b(?:of|is|was|to|at|limit|range|from)\b))*\s*$"
_RESOLUTION_BEFORE_RE = re.compile(rf"resolution{_LABEL_CLOSED}{_LINK}", re.IGNORECASE)
_RMSD_AFTER_RE = re.compile(r"(?:\s*(?:Cα\s+)?r\.?\s?m\.?\s?s\.?\s?[df]\b|\s*\(\s*r\.?\s?m\.?\s?s\.?\s?[df]\.?\s*\))" + _LABEL_TAKEN, re.IGNORECASE)
_RMSD_BEFORE_RE = re.compile(rf"(?:r\.?\s?m\.?\s?s\.?\s?[df]?\.?|root[- ]mean[- ]squared?(?:\s+deviations?)?){_LABEL_CLOSED}{_LINK}", re.IGNORECASE)
_AREA_WORD_RE = re.compile(r"\b(?:bury|buries|buried|burying|surface|sasa|bsa|asa|interface\s+area|areas?|accessible)\b|SASA|BSA", re.IGNORECASE)
_AREA_BEFORE_RE = re.compile(rf"(?:\b(?:bury|buries|burying|area|surface)|SASA|BSA){_LABEL_CLOSED}(?:\s*(?:[=:(,]|{_APPROX}|\b(?:of|is|was|near)\b))*\s*$", re.IGNORECASE)

# Words that make any length in the sentence something other than a distance between the named residues
_OTHER_LENGTH_RE = re.compile(
    r"\b(?:shift\w*|mov(?:e|es|ed|ing|ement|ements)|displac\w*|translat\w*|translocat\w*|retract\w*|swing\w*|radi(?:us|i)|diameters?|errors?|uncertaint\w*|deviat\w*|fluctuat\w*"
    r"|volumes?|wavelengths?|thickness|width|wide|deep|depth|pixels?|increas\w*|decreas\w*|lengthen\w*|shorten\w*|elongat\w*|longer|shorter|closer|farther|further|greater|larger|smaller|less"
    r"|chang(?:e|es|ed|ing)|differ(?:s|ed|ence|ences)?|grid|box|probe|B-?factors?|limits?|tolerances?|maximum|maximal|at\s+least|at\s+most|up\s+to|exceed\w*)\b",
    re.IGNORECASE,
)
_CONTACT_NOUN = r"(?:distances?|lengths?|separations?|bonds?|bridges?|contacts?|interactions?)"
# What may stand directly before a measured distance. Everything else ("under", ">", "map at", ...) leaves it unread.
_BEFORE_OK_RE = re.compile(
    rf"(?:[(\[=:,]|(?<=[A-Za-z0-9)\]#])\s*[-\u2010-\u2015\u2212](?:>|\s)?|\b(?:is|are|was|were|be|being|lies?|lying|sits?|located|positioned|separated\s+by|measur(?:es?|ed|ing)(?:\s+(?:at|to\s+be))?)"
    rf"|\b{_CONTACT_NOUN}\s*(?:of|,)?|(?P<at>\bat)|(?P<article>\b(?:an?|the)))\s*{_APPROX}?\s*$",
    re.IGNORECASE,
)
_BAD_AT_RE = re.compile(r"\b(?:solved|resolved|refined|determined|collected|recorded|diffract\w*|maps?|structures?|models?|reconstructions?|density|contoured|resolution|crystals?)\s+(?:\w+\s+)?at\s*$", re.IGNORECASE)
_AFTER_NOUN_RE = re.compile(
    r"\s*-?\s*(?:(?:long|short|strong|direct|tight|weak)\s+)?(?:hydrogen|H-?bond|salt|ionic|electrostatic|water|contact|interaction|distance|bond|separation|polar|hydrophobic|covalent|thioether|disulfide|π|pi\b|stack|cation)",
    re.IGNORECASE,
)
_AFTER_OK_RE = re.compile(r"\s*(?:$|[),.;:\[\]]|\((?!\s*[±+])|\b(?:from|between|away|apart|long|and|or|to|in|for|with|while|whereas|as|on|across|near|via|through|but)\b)", re.IGNORECASE)
_AFTER_BAD_RE = re.compile(r"[\s,;(]*\b(?:and|or)\s+(?:less|lower|closer|below|under|above|over|beyond|more|further|greater|larger|longer|shorter|smaller|higher)\b", re.IGNORECASE)


@dataclass
class _Num:
    start: int
    end: int
    raw: str
    value: float | None
    unit: str = ""
    factor: float = 0.0
    unit_end: int = 0
    power: bool = False


def _covered(pos: int, spans: Iterable[tuple[int, int]]) -> bool:
    return any(a <= pos < b for a, b in spans)


def _read_unit(text: str, n: _Num, pos: int) -> None:
    m = _UNIT_RE.match(text, pos)
    if m is None or (m["bare"] and not m["pow"] and "." not in n.raw):
        return  # "4 A" is a figure panel, a chain or a distance: we cannot tell
    n.unit = (m["ang"] or m["nm"] or m["bare"]).strip()
    n.factor = 10.0 if m["nm"] else 1.0
    n.unit_end = m.end()
    n.power = bool(m["sq"] or m["pow"])


def _identifier_reason(text: str, start: int, end: int, raw: str, active_structure: str) -> str | None:
    """Names that contain digits: N1, ACE2, PD-1, and the PDB code of the loaded structure."""
    tok_start, tok_end = start, end
    while tok_start and text[tok_start - 1].isalnum():
        tok_start -= 1
    while tok_end < len(text) and text[tok_end].isalnum():
        tok_end += 1
    token = text[tok_start:tok_end]
    if not raw.isdigit():
        return None
    if active_structure and token.upper() == active_structure.upper():
        return "loaded structure"
    if tok_start < start and text[tok_start].isalpha() and not re.match(r"[.,·]\d", text[tok_end : tok_end + 2]) and not _UNIT_RE.match(text, end):
        return "name"
    if tok_start == start and tok_end == end and re.search(r"[A-Z][A-Za-z0-9]*[-\u2010\u2011]$", text[:start]) and not re.match(r"[.,·]\d", text[end : end + 2]):
        return "name" if not _UNIT_RE.match(text, end) else None
    return None


def extract_quantities(text: str, entities: Sequence[Entity], active_structure: str = "", asides: Sequence[tuple[int, int]] = ()) -> Extraction:
    """Account for every number in a claim sentence. ``active_structure`` is the PDB code whose mention is harmless."""
    out = Extraction()
    taken: list[tuple[int, int]] = [(e.start, e.end) for e in entities]
    for reason, pat in _REFERENCE_RES:
        for m in pat.finditer(text):
            if any(m.start() < b and a < m.end() for a, b in taken):
                continue
            taken.append((m.start(), m.end()))
            out.other.append(Quantity(m[0], reason, m.start()))
    taken.extend(asides)

    nums: list[_Num] = []
    for m in _NUM_RE.finditer(text):
        if _covered(m.start(), taken) or (nums and m.start() < nums[-1].unit_end):  # the latter: the "2" of "Å2"
            continue
        raw = m[0]
        identifier = _identifier_reason(text, m.start(), m.end(), raw, active_structure)
        if identifier:
            out.other.append(Quantity(raw, identifier, m.start()))
            continue
        value = float(raw) if _PLAIN_NUM_RE.fullmatch(raw) else float(raw.replace(",", "")) if _THOUSANDS_RE.fullmatch(raw) else None
        if m.start() and text[m.start() - 1].isalpha():
            value = None  # glued to a word: "at5.9"
        n = _Num(m.start(), m.end(), raw, value)
        _read_unit(text, n, m.end())
        nums.append(n)

    # Runs: numbers joined by "±", a range dash or a list word up to and including the one that carries the unit
    runs: list[tuple[list[_Num], list[str]]] = []
    i = 0
    while i < len(nums):
        run, links = [nums[i]], []
        while i + 1 < len(nums):
            cur, nxt = run[-1], nums[i + 1]
            gap = text[cur.unit_end if cur.unit else cur.end : nxt.start]
            if _ERROR_GAP_RE.fullmatch(gap):
                link = "±"
                if not nxt.unit and text[nxt.end : nxt.end + 1] == ")":
                    _read_unit(text, nxt, nxt.end + 1)  # 2.7 (± 0.2) Å
            elif _RANGE_GAP_RE.fullmatch(gap) or (len(run) == 1 and re.fullmatch(r"\s*and\s*", gap) and _BETWEEN_RE.search(text[: cur.start])):
                link = "-"
            elif _LIST_GAP_RE.fullmatch(gap) and not cur.unit:
                link = ","
            else:
                break
            run.append(nxt)
            links.append(link)
            i += 1
        i += 1
        runs.append((run, links))

    other_length = _OTHER_LENGTH_RE.search(text)
    spans_read: list[tuple[int, int]] = []
    prev_measured_end = -1
    for run, links in runs:
        start = run[0].start
        last = run[-1]
        end = last.unit_end if last.unit else last.end
        if text[start:end].count("(") > text[start:end].count(")") and text[end : end + 1] == ")":
            end += 1  # 2.7 Å (± 0.2 Å)
        raw = text[start:end]
        spans_read.append((start, end))
        with_unit = [n for n in run if n.unit]

        def unread(reason: str) -> None:
            out.unread.append(Quantity(raw, reason, start))  # noqa: B023

        if not with_unit:
            unread("number without a recognised unit")
            continue
        unit_num = with_unit[-1]
        if any(n.value is None for n in run):
            unread("number format not recognised")
            continue
        if len({n.factor for n in with_unit}) > 1 or (not last.unit and links[-1:] != ["±"]):
            unread("units not understood")
            continue
        values = [(n.value or 0.0) * unit_num.factor for n in run]
        before, after = text[:start], text[end:]
        if any(n.power for n in run):
            if min(values) >= 20 or _AREA_WORD_RE.search(text):
                out.other.append(Quantity(raw, "area or other power of a length", start))
            else:
                unread("unit is a power of a length, but the number has the size of a distance")
            continue
        if _RESOLUTION_AFTER_RE.match(after) or _RESOLUTION_BEFORE_RE.search(before):
            out.other.append(Quantity(raw, "resolution", start))
            continue
        if _RMSD_AFTER_RE.match(after) or _RMSD_BEFORE_RE.search(before):
            out.other.append(Quantity(raw, "RMSD", start))
            continue
        if min(values) >= 20 and _AREA_BEFORE_RE.search(before):
            out.other.append(Quantity(raw, "area (superscript lost)", start))
            continue
        if other_length:
            unread(f"the sentence speaks of '{other_length[0]}', the number may not be a distance")
            continue
        m_before = _BEFORE_OK_RE.search(before)
        continues_list = prev_measured_end >= 0 and _LIST_GAP_RE.fullmatch(text[prev_measured_end:start])
        if "-" in links:
            if len(run) == 2 and values[0] < values[1]:
                out.ranges.append(Quantity(raw, "interval, not one measured distance", start))
            else:
                unread("not a range of distances")
            continue
        if not (m_before or continues_list or not before.strip()) or (m_before and m_before["at"] and _BAD_AT_RE.search(before[: m_before.end("at")])):
            unread(f"wording before the number not understood: '{before[-24:].strip()}'")
            continue
        if _AFTER_BAD_RE.match(after) or not (_AFTER_NOUN_RE.match(after) or (_AFTER_OK_RE.match(after) and not (m_before and m_before["article"]))):
            unread(f"wording after the number not understood: '{after[:24].strip()}'")
            continue
        items: list[tuple[float, float | None]] = []
        for k, value in enumerate(values):
            if k and links[k - 1] == "±":
                if items[-1][1] is not None:
                    items = []
                    break
                items[-1] = (items[-1][0], round(value, 3))
            else:
                items.append((round(value, 3), None))
        if not items:
            unread("more than one error term")
            continue
        if min(v for v, _ in items) < MIN_PLAUSIBLE_DISTANCE:
            unread("shorter than any distance between two atoms")
            continue
        for value, err in items:
            out.measurements.append(Measurement(value, err, raw, unit_num.unit, start, end))
            if value > MAX_PLAUSIBLE_DISTANCE:
                out.warnings.append(f"{raw}: longer than {MAX_PLAUSIBLE_DISTANCE:g} Å, probably misread")
        prev_measured_end = end

    # A unit without a number we have read, e.g. "five Å" or a digit lost in extraction
    for m in re.finditer(r"Å|[Aa]ngstr[öo]m", text):
        if not _covered(m.start(), spans_read) and not _covered(m.start(), taken):
            out.unread.append(Quantity(text[max(0, m.start() - 12) : m.end()].strip(), "unit without a readable number", m.start()))
    return out


# ======================================================================================================================
# Assertions: which part of the sentence does a distance belong to
# ======================================================================================================================

_ASSERTION_BREAK_RE = re.compile(r";|,?\s+(?:while|whereas|but)\s+", re.IGNORECASE)


def split_assertions(text: str, extraction: Extraction) -> list[tuple[int, int]]:
    """Cut a claim sentence at ";", "while", "whereas", "but", and after a distance quoted in parentheses."""
    cuts: list[int] = []
    for m in _ASSERTION_BREAK_RE.finditer(text):
        if text[: m.start()].count("(") <= text[: m.start()].count(")"):
            cuts.append(m.end())
    for q in extraction.measurements:
        opened = text.rfind("(", 0, q.start + 1)
        closed = text.find(")", opened) if opened >= 0 else -1
        if opened >= 0 and closed >= q.end - 1:
            m2 = re.match(r"\s*(?:,\s*(?:and\s+)?|and\s+)", text[closed + 1 :])
            if m2:
                cuts.append(closed + 1 + m2.end())
    bounds = [0, *sorted(set(cuts)), len(text)]
    return [(a, b) for a, b in zip(bounds, bounds[1:], strict=False) if text[a:b].strip()]
