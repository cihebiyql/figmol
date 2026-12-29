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
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from functools import lru_cache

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
_AUX = r"(?:do|does|did|is|are|was|were|has|have|had|can|could|would|should|might|must|need|will|shall)"
# In a PDF the gaps around and inside "not" can disappear independently. The auxiliary
# anchors the left edge, so the verb after "doesnot..." need not be in a dictionary.
_AUX_NOT = rf"{_AUX}\s?n\s?[oο]\s?t(?!\s?only\b|(?:able|ably|eworthy|ice\w*|ed|es?|ing|ion\w*)\b)"
_CONTRACTION = rf"(?:{_AUX}|ca|wo|sha)\s?n\s?['’‘ʼ´`′＇]\s?t"
_HYPHEN = r"(?:\s?[-\u2010-\u2015\u2212]\s?|\s?)"
# A single token gap may disappear at any font switch, including next to a ligature.
# Bound the noun phrase instead of collapsing all whitespace in the sentence.
_EVIDENCE_NOUN = r"(?:evidence|support|density|signs?|indications?|traces?|proof|basis)"
_REPORT_VERB = r"(?:found|finds?|observ\w{1,3}|detect\w{0,3}|report(?:s|ed|ing)?|show(?:s|ed|n)?|saw|see|seen|provid\w{1,3}|reveal\w{0,3}|offer\w{0,3}|is|was|were|are)"
_ADVERBS = r"(?:\s+(?:\w+ly|quite|very|rather|too|far|well|still)){0,3}"
_INQUIRY = rf"(?:search|look|test|probe|screen|check)(?:ed|es|ing|s)?{_ADVERBS}\s+for"
_FINDING_VERB = r"(?:found|observed|confirmed|detected|identified|established)\b"
_FINDING = rf"(?:,\s*|\s+)and{_ADVERBS}\s+{_FINDING_VERB}"
_ASSESSMENT = rf"(?:is|are|was|were|remain\w*|prove\w*|been){_ADVERBS}(?:\s+(?:judged|deemed|found|considered|shown)(?:\s+to\s+be)?{_ADVERBS})?"


def _pdf_word(word: str) -> str:
    """Match a fixed cue across glyph spacing errors without joining unrelated words."""
    return r"\s?".join(word)


_YET_TO = rf"{_pdf_word('yet')}\s?{_pdf_word('to')}"
_VALIDATION = "(?:" + "|".join(_pdf_word(stem) for stem in (
    "confirm", "establish", "verif", "validat", "demonstrat", "prov", "show", "detect", "observ", "substantiat", "corroborat",
)) + ")"
# Before a cue is trusted the sentence must say what the residues do; a list of names is not a claim.
_WATER_BRIDGE_WORD = r"(?:water[-\u2010-\u2015\u2212 ]?(?:mediated|bridge\w*)|bridging\s?water\w*)"
_CONTACT_WORD = (
    rf"(?:hydrogen[-\u2010-\u2015\u2212 ]?bond\w*|h[-\u2010-\u2015\u2212]?bond\w*|salt[-\u2010-\u2015\u2212 ]?bridge\w*|ion\s+pairs?|ionic|electrostatic"
    rf"|{_WATER_BRIDGE_WORD}|stack\w*|hydrophobic|van\s+der\s+waals"
    r"|vdw|coordinat\w*|covalent\w*|disulfide|thioether|lactam|contacts?|contacting|interact\w*|bonds?|bonded|bridges?|bridging|distances?|separat\w*|apart|away|packs?|packing|engag\w*)"
)
_CONTACT_VERBS = (
    "form", "make", "establish", "interact", "show", "exhibit", "display", "mediate",
    "maintain", "contact", "bind", "donate", "accept", "retain", "share",
    "preserve", "sustain", "keep",
)
_CONTACT_VERB = "(?:" + "|".join(_CONTACT_VERBS) + ")"
_IRREGULAR_PAST = {"make": "made", "bind": "bound", "keep": "kept"}


def _bond_action_pattern(*, plural: bool = False) -> str:
    """Inflect only known contact verbs. The object determines who shares the bond."""
    forms = ["shown"]  # past participle in addition to "showed"
    for verb in _CONTACT_VERBS:
        singular = verb + ("es" if verb.endswith("sh") else "s")
        past = _IRREGULAR_PAST.get(verb, verb.removesuffix("e") + "ed")
        forms.extend((verb, past) if plural else (verb, singular, past))
    # Longest first so glued checks never stop on a base-verb prefix (e.g. "form" inside "formed").
    return "(?:" + "|".join(sorted(dict.fromkeys(forms), key=len, reverse=True)) + ")"


_BOND_ACTION = _bond_action_pattern()
_BOND_PROGRESSIVE = "(?:" + "|".join(sorted((verb.removesuffix("e") + "ing" for verb in _CONTACT_VERBS), key=len, reverse=True)) + ")"
_PAST_PARTICIPLE = (
    "(?:"
    + "|".join(
        sorted(
            dict.fromkeys(
                [
                    "shown",
                    *(_IRREGULAR_PAST.get(verb, verb.removesuffix("e") + "ed") for verb in _CONTACT_VERBS),
                    "engaged",
                    "participated",
                ]
            ),
            key=len,
            reverse=True,
        )
    )
    + ")"
)
_PASSIVE_PARTICIPLE = (
    r"(?:formed|made|donated|accepted|established|retained|maintained|preserved|sustained|kept|mediated|shared)"
)
_SUBJECT_ADV = r"(?:(?:\w+ly|also|still|now|directly)\s+){0,2}"
_SUBJECT_SIMPLE_VERB = rf"(?:{_BOND_ACTION}|engages?|engaged|participates?|participated)"
_SUBJECT_PROGRESSIVE = rf"(?:{_BOND_PROGRESSIVE}|engaging|participating)"
_SUBJECT_BASE_VERB = rf"(?:{_CONTACT_VERB}|engage|participate)"
_SUBJECT_HBOND_VERB = r"(?:(?:is|are|was|were)\s+(?:directly\s+)?)?(?:hydrogen[-\u2010-\u2015\u2212 ]?|h[-\u2010-\u2015\u2212]?)bond\w*"
# Shared active contact predicate for subject-first assertions (residue-first or ligand-first).
# Keep passive "is/was + past participle" out so "the ligand is retained in the pocket" never
# turns an unrelated residue into its contact partner.
CONTACT_SUBJECT_VERB = (
    rf"(?:(?:has|have|had)\s?{_SUBJECT_ADV}{_PAST_PARTICIPLE}"
    rf"|(?:is|are|was|were|(?:has|have|had)\s?been)\s?{_SUBJECT_ADV}{_SUBJECT_PROGRESSIVE}"
    rf"|(?:does|did)\s?{_SUBJECT_ADV}{_SUBJECT_BASE_VERB}"
    rf"|{_SUBJECT_SIMPLE_VERB}|{_SUBJECT_PROGRESSIVE}|{_SUBJECT_HBOND_VERB})"
    r"(?:\b|(?=(?:an?|the)(?:\b|water|hydrogen|h[-\u2010-\u2015\u2212]?bond|salt|bridging)|water|hydrogen|h[-\u2010-\u2015\u2212]?bond|salt|bridging))"
)
# Verbs/auxiliaries that may glue directly onto a preceding residue or ligand in PDF text.
# Exclude bare "bound" and "binding" so modifiers like "ligandbinding site" stay intact.
_GLUED_TAIL_ACTION = "(?:" + "|".join(
    sorted(
        dict.fromkeys(
            form
            for verb in _CONTACT_VERBS
            for form in (
                verb,
                verb + ("es" if verb.endswith("sh") else "s"),
                _IRREGULAR_PAST.get(verb, verb.removesuffix("e") + "ed"),
                verb.removesuffix("e") + "ing",
            )
            if form not in {"bound", "binding"}
        ),
        key=len,
        reverse=True,
    )
) + ")"
_GLUED_ENDPOINT_TAIL = (
    rf"(?:{_GLUED_TAIL_ACTION}|engages?|engaged|participates?|participated"
    r"|and|was|were|is|are|has|have|had|did|does|do|failed|fails|failing"
    r"|cannot|can|could|would|should|might|must|will|shall|never|not|lacks|lacked|lost|each|both|also|still|directly)"
)
_GLUED_TAIL_FOLLOW = (
    rf"(?:\b|(?=(?:an?|the|its|this|that|their|no|not|to|with|from|by|in|at)\b"
    rf"|(?:an?|the|its|this|that|their)?(?:water|hydrogen|h[-\u2010-\u2015\u2212]?bond|salt|bridging|contact|interaction|bond|bridge)"
    rf"|not|never|nowater|no|to|been|absent|lost|previously|earlier|reported|{_GLUED_TAIL_ACTION}|(?-i:[A-Z][a-z]{{2}}[-‐‑ ]?\d)))"
)

_VALIDATION_NOUN = r"(?:confirmation|verification|validation|proof|evidence)"
_VALIDATION_MODIFIER = r"(?:independent|further|additional|more|experimental|structural|direct)"
_VALIDATION_PHRASE = rf"(?:{_VALIDATION_MODIFIER}\s?){{0,2}}{_VALIDATION_NOUN}"
_VALIDATION_LINK = r"(?:of|for|that)"
_VALIDATION_INTRO = rf"{_VALIDATION_NOUN}\s?{_VALIDATION_LINK}"
# The displayed token cannot distinguish "NO NMR" from "NONMR". Keep
# the source split separate from the conservative reading of pasted caps.
_METHOD_EVIDENCE_RE = re.compile(rf"\b(?P<token>NO[A-Z][A-Za-z0-9]{{1,9}}?)(?:-[a-z]+)?\s?(?i:{_VALIDATION_INTRO})")
# The scanner can recover a residue immediately after the link. The evidence
# rules must also see the noun when just the gap *before* the link is missing.
_VALIDATION_END = rf"(?=\b|{_VALIDATION_LINK})"
_EVIDENCE = (
    rf"(?:(?:{_VALIDATION_MODIFIER}|convincing|clear|strong|reliable|positive|definitive|electron)\s?){{0,2}}"
    rf"(?:{_EVIDENCE_NOUN}|{_VALIDATION_NOUN})"
)
_INADEQUATE = r"(?:insufficient|inadequate|inconclusive|unconvincing|unreliable|unsubstantiated)"
_REPORT_SUBJECT = r"(?:we|they|there|authors|team)"
_EVIDENCE_REPORT = rf"(?:{_REPORT_SUBJECT}?(?:{_REPORT_VERB}|ha(?:ve|s|d)|obtained)\s?)?"
# With a free verb stem and a free modifier, require a boundary on at
# least one side of "no". Otherwise even "confirmation of" can supply it.
_REPORT_SLOT = rf"{_REPORT_SUBJECT}\s+(?:[a-z]{{2,16}}ly\s+)?[a-z]{{3,24}}"
_REPORT_FRAME = rf"(?:{_REPORT_SLOT}(?=\s|no\b)|[a-z]{{2,22}}(?:ed|s))"
# A consonant onset such as "cr..." favours non- over the implausible
# "ncr...", provided the stem contains a vowel rather than consonant
# initials (e.g. NONMRD). For vowel-initial bases require both a
# productive onset (e.g. en-, ex-, in-, iso-, un-) and an adjective
# ending. A suffix alone would misread "no numerical" as non- plus
# "umerical".
_NON_MODIFIER = (
    r"non(?:[bcdfghjklmnpqrstvwxz](?=[a-z]*[aeiouy])[a-z-]{2,32}"
    r"|(?:[aeiou][nlrx]|i[mos]|a[cq]|op)[a-z-]{1,25}(?:ic|al|ive|ous|able|ant|ent|form|ory|ary|ing|ed))"
)
_ORDINARY_NO_WORD = (
    r"(?:not(?:e[ds]?|ing|abl[ey]|eworthy|ice[ds]?|icing|iceabl[ey]|ions?)|novel(?:ty)?|normal(?:ly)?|noisy"
    rf"|{_NON_MODIFIER})"
    rf"(?=\b|{_VALIDATION_NOUN}|{_CONTACT_WORD})"
)
_NO_QUALIFIER = (
    rf"(?:no\s+|(?!{_ORDINARY_NO_WORD}|non-)(?-i:[Nn]o))"
    r"(?:[a-z][a-z-]{1,23}\s)?[a-z][a-z-]{1,39}\s?"
)
# Preserve the case transition in noNMR without splitting affirmative NOESY.
_NO_METHOD = r"(?-i:[Nn]o[A-Z][A-Z0-9]{1,9})(?:[- ]?[a-z]{2,20})?\s?"
_QUALIFIED_EVIDENCE = rf"\b(?:{_EVIDENCE_REPORT}|{_REPORT_FRAME}\s?)(?:{_NO_QUALIFIER}|{_NO_METHOD}){_VALIDATION_INTRO}"
# Read the object of a joined reporting verb regardless of the subject or
# intervening adverbs. Do not turn a determiner in "have notechnical evidence"
# into a second verb. An actual following "no" remains in the object.
_JOINED_NOTE_RE = re.compile(
    rf"\bnot(?:ic)?(?:ed|es|ing|e(?={_EVIDENCE}|[aeiou]|[a-z][lr]?[aeiouy]|(?-i:[A-Z]{{2}})))"
    rf"(?=[a-z](?:[a-z-]{{1,32}}\s?){{0,2}}{_VALIDATION_INTRO}|{_VALIDATION_INTRO})",
    re.IGNORECASE,
)
_NEED = rf"(?:(?:we|they|authors|team)\s?)?(?:still\s?)?(?:{_pdf_word('need')}(?:s|ed)?|require[sd]?|necessary)"
_NEEDED = r"(?:is|are|was|were|remains?)\s?(?:still\s?)?(?:needed|required|necessary)\b"
_REPORT_THAT_INTRO = (
    rf"(?:{_REPORT_SUBJECT})?(?:report(?:s|ed|ing)?|observ(?:e[ds]?|ing)|show(?:s|ed|n)?|confirm(?:s|ed|ing)?|found|demonstrat(?:e[ds]?|ing))\s?that"
)
_VALIDATION_EDGES_RE = re.compile(
    rf"(?P<intro>{_VALIDATION_INTRO})"
    rf"(?:(?P<argument>[^.;!?]{{0,{MAX_SENTENCE_CHARS}}}?\d)(?P<predicate>{_NEEDED})|(?=[a-z]{{3}}[-‐‑ ]?\d))"
    rf"|(?P<report_intro>\b{_REPORT_THAT_INTRO})(?=(?-i:[A-Z][a-z]{{2}}[-‐‑ ]?\d))"
    rf"|(?P<link_intro>(?:with|to|from|by|between|and|of|involving))(?=(?-i:(?:[A-Z]:)?[A-Z][a-z]{{2}}[-‐‑ ]?\d))",
    re.IGNORECASE,
)
_RESIDUE_RIGHT_GLUE_RE = re.compile(
    rf"(?P<res>(?:[A-Z]:)?[A-Z][a-z]{{2}}[-‐‑ ]?\d{{1,4}}[A-Z]?)(?P<tail>(?:{_GLUED_ENDPOINT_TAIL}{_GLUED_TAIL_FOLLOW}|and(?=[a-z])))",
)


def validation_mention_text(text: str) -> str:
    """Expose residues in 'confirmation thatMet769 … Asp30is needed' without moving offsets."""
    # Only the residue scanner uses this view. Classification needs the original cues.
    view = _VALIDATION_EDGES_RE.sub(
        lambda m: " " * len(m["intro"] or m["report_intro"] or m["link_intro"]) + (m["argument"] or "") + " " * len(m["predicate"] or ""),
        text,
    )
    return _RESIDUE_RIGHT_GLUE_RE.sub(lambda m: m["res"] + " " * len(m["tail"]), view)


_PENDING_CONFIRMATION = r"remains?\s?to\s?be\s?confirmed"
_FINDING_ADVERB = (
    r"(?:explicitly|directly|independently|experimentally|crystallographically|clearly|conclusively|"
    r"consistently|repeatedly|successfully|definitively|unequivocally|unambiguously|firmly|correctly|"
    r"positively|strongly|reliably|convincingly|separately)"
)
_FINDING_MODIFIER = rf"(?:{_FINDING_ADVERB}|also|already|again|now|still)"
# Only explicit assessments weaken a confirmation. Degree ("fully"), timing
# ("subsequently") and method adverbs do not by themselves qualify the evidence.
_LIMITING_ADVERB = (
    r"(?:falsely|incorrectly|erroneously|mistakenly|wrongly|wrongfully|spuriously|misleadingly|"
    r"improperly|fraudulently|unjustifiably|inaccurately|unreliably|unsuccessfully|dubiously|doubtfully|questionably|"
    r"allegedly|supposedly|purportedly|ostensibly|apparently|seemingly|putatively|presumably|"
    r"prematurely|preliminarily|tentatively|provisionally|"
    r"conditionally|speculatively|possibly|partly|partially|incompletely|weakly|barely|ambiguously|"
    r"insufficiently|inadequately|inconclusively|unconvincingly)"
)
_CONFIRMATION_BE = r"(?:is|are|was|were)"
_CONFIRMATION_HAVE = r"(?:has|have|had)"
_CONFIRMATION_LEAD = rf"(?:we|they|{_CONFIRMATION_BE}|{_CONFIRMATION_HAVE}|been)"
# A PDF can join neighbouring modifiers to either end of the limiting
# adverb. Require the whole phrase at the confirmation verb, never just a
# limiting substring (e.g. "ambiguously" inside "unambiguously").
_CONFIRMATION_MODIFIER = (
    r"(?:[a-z]{2,32}ly|also|already|again|now|still|then|later|just|even|"
    r"very|quite|rather|somewhat|almost|too|far|well|more|less|much|so)"
)
_CONFIRMATION_MODIFIERS = rf"(?:{_CONFIRMATION_MODIFIER}\s?){{0,3}}"
_CONFIRMATION_PERFECT = rf"(?P<have>{_CONFIRMATION_HAVE})\s?{_CONFIRMATION_MODIFIERS}been"
_CONFIRMATION_WORD = rf"(?:{_CONFIRMATION_MODIFIER}|been)"
_QUALIFIED_CONFIRMATION = (
    rf"{_CONFIRMATION_LEAD}?(?:{_CONFIRMATION_WORD}){{0,2}}"
    rf"(?:{_LIMITING_ADVERB}"
    rf"(?:\s?{_CONFIRMATION_WORD}){{0,2}}\s?confirm(?:s|ed|ing)?"
    rf"|confirmed\s?(?:{_CONFIRMATION_MODIFIER}\s?)?{_LIMITING_ADVERB}{_CONFIRMATION_MODIFIER}?)"
)
# Check the passive without consuming its modifiers. In "has only partially
# been confirmed" the limitation occurs inside the auxiliary phrase.
_QUALIFIED_PASSIVE = (
    rf"(?=(?:{_CONFIRMATION_BE}|{_CONFIRMATION_PERFECT})\s?{_CONFIRMATION_MODIFIERS}confirmed)"
    rf"{_CONFIRMATION_LEAD}\s?(?:{_CONFIRMATION_WORD}\s?){{0,3}}{_QUALIFIED_CONFIRMATION}"
)
_UNESTABLISHED_RULES = _rules(
    (
        "not yet established",
        rf"\b(?:(?:(?:we|they|it|authors|team)?(?:ha(?:s|ve|d)|is|are|was|were)\s?)?{_YET_TO}(?!day\b|gether\b|wards?\b)"
        r"|(?:remains?|still)\s+to\s+be\b|pending\b|await(?:s|ed|ing)?\b|(?:premature|too\s+early)\s+to\b"
        # Match the entire requirement. A PDF can lose the gaps on both sides
        # of the intervening contact independently.
        rf"|{_NEED}\s?{_pdf_word('to')}\s?(?:be\s?)?{_VALIDATION}"
        rf"|{_NEED}(?:\s+\w+){{0,2}}\s?{_VALIDATION_PHRASE}{_VALIDATION_END}"
        rf"|{_VALIDATION_PHRASE}(?:\s?{_VALIDATION_LINK}[^;!?]{{0,{MAX_SENTENCE_CHARS}}}?)?\s?{_NEEDED})"
        # Require the full cue and at least one outer boundary. A PDF can join
        # "It ... that" on both sides, or attach the cue to a ligand name.
        rf"|\b(?:it)?{_PENDING_CONFIRMATION}|{_PENDING_CONFIRMATION}(?:{_FINDING_ADVERB})?\b",
    ),
    # When the subject also touches the auxiliary, require a full passive
    # ending at a word boundary before allowing the usual subject checks.
    ("qualified confirmation", rf"(?:\b{_QUALIFIED_CONFIRMATION}|\B{_QUALIFIED_PASSIVE})\b"),
    (
        "negative assessment",
        rf"\b(?:{_ASSESSMENT}|found\s+(?:it|them)(?:\s+to\s+be)?{_ADVERBS})\s+"
        rf"(?:{_INADEQUATE}|false|untrue|incorrect|unfounded|unproven|(?:an?\s+)?(?:\w+\s+)?art[ie]fact)\b",
    ),
    (
        "evidence falls short",
        # At the edges of a glued phrase require a known subject or validation verb.
        rf"\b(?:maps?|data|evidence|density|results?)?(?:falls?|fell|falling){_ADVERBS}\s?"
        rf"(?:{_pdf_word('well')}\s?)?{_pdf_word('short')}\s?of(?:\b|(?={_VALIDATION}))"
        r"|\b(?:far\s+from\s+(?:convincing|conclusive|adequate|sufficient)|too\s+(?:weak|poor|diffuse|faint|limited|ambiguous|sparse|low)\s+to"
        r"|misassign\w*|falsely|wrongly|incorrectly|mistakenly|erroneously)\b",
    ),
)
_TEMP_UNIT = r"(?:[°º˚]\s?[CF]|[℃℉]|K|kelvin|(?:degrees?\s+)?(?:celsius|fahrenheit))"
_TEMPERATURE_RE = re.compile(rf"\d\s*{_TEMP_UNIT}(?!\w)", re.IGNORECASE)
_CONDITION = (
    rf"\b(?:at|above|below|from|to|between)\s+[~≈<>≤≥]?\s*[-+]?\d+(?:\.\d+)?\s*{_TEMP_UNIT}(?!\w)"
    r"|\b(?:only|solely|exclusively|strictly)\s+(?:on|in|if|when|once|as|for|with|by|via|through|upon|following|after|before|during|under|above|below|near)\b"
    r"|\b(?:on|upon|after|following|before|during|prior\s+to)\s+(?:[\w-]+\s+){0,2}(?:cooling|warming|heating|freezing|treatment|exposure)\b"
    r"|\b(?:upon|after|following|before|prior\s+to)\s+(?:[\w-]+\s+){0,2}\w+ation\b"
)
# These expressions refer to the subject or reinforce a statement. Do not remove a
# separate denial in the same sentence, e.g. "there is no doubt that X does not ...".
_AFFIRMATIVE_IDIOM_RE = re.compile(
    # The audience of "it is notable to ... that" is not the agent of "not able to".
    r"\b(?:it\s+(?:is|was)\s?notable(?=\s+to\s+(?:[\w-]+\s+){1,6}that\b)"
    r"|(?:inhibitor|ligand|compound|drug|residue|molecule|structure|protein|complex|site|receptor|enzyme|peptide|substrate)\s+in\s+question"
    r"|(?:beyond|without)\s+(?:any\s+)?(?:reasonable\s+)?doubt|no\s+doubt(?=\s+that\b)"
    r"|(?:absence|lack)\s+of\s+(?:a\s+)?steric\s+clash(?:es)?(?=\s+(?:allows?|permits?|enables?)\b))\b",
    re.IGNORECASE,
)
_AFFINITY_ASIDE_RE = re.compile(r",?\s+(?:without\s+(?:any\s+)?|with\s+no\s+)change\s+in\s+affinity(?=\.?$)", re.IGNORECASE)
# Anchor both sides of the missing gaps. In "amino hydrogen bond" the last
# two letters of the modifier cannot supply a negated contact predicate.
_DENIED_OBJECT = rf"(?:no\s?|{_NO_QUALIFIER}){_CONTACT_WORD}\b"
_NEGATED_CONTACT = rf"(?:{_BOND_ACTION}|has|have|had)\s?{_DENIED_OBJECT}"
_NEGATED_REPORT = (
    rf"\b(?:{_REPORT_FRAME}\s?{_DENIED_OBJECT}|{_REPORT_SLOT}no{_CONTACT_WORD}\b)"
    r"(?=\s+(?:between|with|from|to|involving)\b)"
)
_NAMED_WATER_ID = r"(?:(?-i:(?:W(?:AT)?|Wat|HOH|H2O|OW))[- ]?\d+|(?-i:(?:WAT|Wat|HOH))[- ]?(?-i:[A-Z]))"
_GLUED_ABSENT_LEAD = (
    r"(?:(?:and|with|while|whereas|although|though|despite)\s?)?"
    r"(?:(?:the|an?|any|its|this|that)\s?)?"
)
_GLUED_ABSENT_MOD = (
    r"(?:(?:well[-\u2010-\u2015\u2212 ]?ordered|ordered|conserved|crystallographic|structural|bound"
    r"|bridging|interfacial|resolved|visible|detectable|bulk|free|discrete|additional"
    r"|nearby|adjacent|neighbou?ring|local|direct|polar|hinge|backbone|water[-\u2010-\u2015\u2212 ]?mediated)\s?){0,2}"
)
_GLUED_ABSENT_SUBJ = (
    rf"(?:water|solvent|{_NAMED_WATER_ID}"
    r"|(?:hydrogen|h|salt|water)[-\u2010-\u2015\u2212 ]?(?:bond|bridge)"
    r"|bond|bridge|contact|interaction)s?(?:\s?molecules?)?"
)
_GLUED_ABSENT_AUX = r"(?:is|are|was|were|been|being|remains?|remained|remaining)"
_GLUED_ABSENT_FOLLOW = (
    r"(?:\b|(?=(?:from|in|within|inside|between|at|near|of)\b"
    r"|(?:from|in|within|inside|between)(?:the|an?|its|this|that|binding|active|adjacent|neighbou?ring|nearby)))"
)
_GLUED_NO_WATER_NEXT = (
    r"(?:is|are|was|were|being|in|within|inside|between"
    r"|present|observed|detected|resolved|seen|found|located)"
    r"(?:\b|(?=(?:the|an?|its|this|that|in|within|inside|from|at|binding|active|adjacent|neighbou?ring|nearby)))"
)
_GLUED_CAVITY_SUBJ = (
    r"(?:(?:binding|active|catalytic|allosteric|adjacent|neighbou?ring|nearby|hydrophobic|polar|solvent|back|side)\s?){0,2}"
    r"(?:cavit(?:y|ies)|(?:sub[-\u2010-\u2015\u2212 ]?)?pockets?|sites?|channels?|regions?|clefts?|grooves?|chambers?|interfaces?)"
)
_NEGATION_RULES = _rules(
    # "have no technical evidence" is more specific than a PDF reading of "have not".
    ("no supporting evidence", _QUALIFIED_EVIDENCE),
    ("not", rf"\b(?:(?:also|still|yet)?n[oο]t\b(?!\s+only\b)|(?:{_REPORT_SUBJECT}|it)?{_AUX_NOT}|{_CONTRACTION})"),
    # A PDF can turn "is not able to" into "is notable to". Ordinary "notable" is positive.
    ("unable to", rf"\b(?:{_AUX}\s?)?(?:unable(?:\b|to)|not\s?able\s?to\b)"),
    # Any of the spaces in "found no evidence for" can be missing. Keep both outer
    # boundaries, so "amino ...", for example, cannot supply a negation.
    ("no evidence", rf"\b{_EVIDENCE_REPORT}n\s?o\s?{_EVIDENCE}(?:to|supporting)?{_VALIDATION_END}"),
    ("no contact", rf"\b{_NEGATED_CONTACT}"),
    ("no contact reported", _NEGATED_REPORT),
    (
        "lack of evidence",
        rf"\b{_REPORT_SUBJECT}?(?:lack(?:s|ed|ing)?|(?:{_AUX_NOT}|fail(?:s|ed)?\s?to)\s?(?:obtain(?:ed)?|find|detect(?:ed)?))"
        rf"\s?{_EVIDENCE}{_VALIDATION_END}",
    ),
    ("no finding", rf"\b{_REPORT_SUBJECT}?{_REPORT_VERB}no(?:\b|(?=hydrogen|h[- ]?bond|salt|polar|water|direct|contact|interaction))"),
    ("no", rf"\bno\b(?!\.?\s*\d)|\bnone\b|\bneither\b|\bnor\b|\b(?:{_REPORT_SUBJECT}|it|{_AUX}|(?:has|have|had)\s?been)?never\b|\bno\s?longer\b|\bnothing\b"),
    ("failed to", r"\bfail(?:s|ed|ing|ure)?\b|\bunable\b|\binability\b|\bincapable\b"),
    ("absent", r"\babsen(?:t|ce)\b|\bmissing\b|\bdevoid\b|\bwith\s?out\b|\b(?:remain(?:s|ed|ing)?|is|are|was|were|(?:(?:has|have|had)\s?)?been)?un(?:observed|detected|reported)\b"),
    (
        "non-contact",
        rf"\bnon{_HYPHEN}(?:existent|interacting|contacting|bonded|bonding|productive|"
        rf"(?:hydrogen|h|salt|water|halogen|pi|π){_HYPHEN}(?:bond\w*|bridg\w*|mediat\w*|interact\w*|stack\w*))\b",
    ),
    ("ruled out", r"\b(?:rul(?:e|es|ed|ing)\s*out|refut(?:e|es|ed|ing)|disprov(?:e|es|ed|ing))\b"),
    # PDF text can lose a space. Match a token prefix and its continuation, never join arbitrary
    # words: "is noteworthy", "amino hydrogen bond" and "knot observed" are affirmative.
    (
        "glued words",
        r"\b(?:(?:also|still|yet)?not(?:form|mak|establish|participat|engag|interact|show|exhibit|display|mediat|maintain|retain|preserv|sustain|keep|kept|shar|donat|accept|bind|bound|contact|involved|observed|detected|present|seen|report(?:s|ed|ing)?)"
        rf"|{_GLUED_ABSENT_LEAD}(?:there(?:is|are|was|were)\s?)?no(?:contact|hydrogen|h{_HYPHEN}bond|salt|interaction|polar|direct|longer|(?:{_GLUED_ABSENT_MOD})?(?:waters?(?:\s?molecules?)?|solvent(?:\s?molecules?)?)(?:{_HYPHEN}?(?:bridge|mediated)|\b|(?={_GLUED_NO_WATER_NEXT}))|bridging\s?water|interfacial\s?water)|without\w+|(?:{_REPORT_SUBJECT}|it|{_AUX}|(?:has|have|had)\s?been)?never(?!theless)\w+"
        rf"|fail(?:s|ed|ing)?to|unableto|{_GLUED_ABSENT_LEAD}absenceof|{_GLUED_ABSENT_AUX}(?:absent|missing){_GLUED_ABSENT_FOLLOW}"
        rf"|{_GLUED_ABSENT_LEAD}{_GLUED_ABSENT_MOD}{_GLUED_ABSENT_SUBJ}(?:{_GLUED_ABSENT_AUX}\s?|\s?{_GLUED_ABSENT_AUX})?(?:absent|missing){_GLUED_ABSENT_FOLLOW}"
        rf"|(?:absent|missing)(?:from|in|within|inside|between)(?:\b|(?=(?:the|an?|its|this|that|binding|active|adjacent|neighbou?ring|nearby)))"
        rf"|{_GLUED_ABSENT_LEAD}lackof|lacksa|{_GLUED_ABSENT_LEAD}(?:{_GLUED_CAVITY_SUBJ}\s?)?(?:{_GLUED_ABSENT_AUX}\s?)?devoidof|{_GLUED_ABSENT_LEAD}{_GLUED_CAVITY_SUBJ}lack(?:s|ed|ing)?(?:any\s?)?(?:{_GLUED_ABSENT_MOD})?(?:waters?(?:\s?molecules?)?|solvent(?:\s?molecules?)?)|lossof"
        rf"|lost(?:the|an?|its|this|that|all|water|hydrogen|h{_HYPHEN}bond|salt|contact|interaction)|(?:is|are|was|were|been)lost)",
    ),
    ("lacks", r"\black(?:s|ed|ing)?\b"),
    ("lost", r"\blos(?:t|s|es|ing|e)\b|\babolish\w*|\babrogat\w*|\bdisrupt\w*|\beliminat\w*|\bprevent\w*|\bpreclud\w*|\bremov(?:e|es|ed|al|ing)\b|\bbroken\b|\bbreaks?\b|\bbreaking\b|\bprohibit\w*|\bimpair\w*|\bimpossible\b"),
    ("too far", r"\btoo\s+(?:far|long|distant|large)\b|\bout\s+of\s+(?:reach|range)\b|\bbeyond\s+(?:the\s+)?(?:reach|range|hydrogen|contact)\w*"),
    ("rather than", r"\brather\s+than\b|\binstead\b|\bhardly\b|\bbarely\b|\brarely\b|\bseldom\b|\bunlikely\b|\bexclud\w*|\bin\s+lieu\b"),
)
# Exempt only an explicit note that plain, non-bridging water is absent from an
# adjacent/neighboring cavity; never exempt water-bridge claims, contact negations,
# or bridging/interfacial water absence. Length-preserving so offsets never shift.
_WATER_PATH_BLOCKED = (
    r"(?:and|or|but|yet|with|without|from|to|at|in|on|by|for|between|among"
    r"|while|whereas|although|though|despite|that|which|who|where|when|if|unless"
    r"|is|are|was|were|be|been|being|has|have|had|do|does|did"
    r"|absent|missing|devoid|no|not|never|lacks?|lost)\b"
)
_WATER_PATH_MOD = (
    r"(?:(?:network|chain|cluster|pair|string|array|shell|layer)s?\s?of\s?"
    r"|(?:an?|the|one|single|two|three|\d+|ordered|well[-\u2010-\u2015\u2212 ]?ordered|conserved|bound"
    r"|structural|crystallographic|bridging|nearby|intervening|adjacent|neighbou?ring"
    r"|interfacial|local|discrete|resolved|shared|buried|catalytic|trapped|tightly)\s?"
    rf"|(?!{_WATER_PATH_BLOCKED})[A-Za-z0-9]+(?:[-\u2010-\u2015\u2212][A-Za-z0-9]+)*\s+)"
)
_WATER_MEDIATED_SENTENCE_RE = re.compile(
    rf"{_WATER_BRIDGE_WORD}"
    r"|\b(?:water|solvent)(?:[-\u2010-\u2015\u2212 ]?molecules?)?[-\u2010-\u2015\u2212 ]?(?:mediat\w*|bridg(?:e[ds]?|ing))"
    r"|(?:\b|(?:is|are|was|were|been|being))(?:mediated|bridged)\s?by\s?"
    rf"(?:{_WATER_PATH_MOD}){{0,5}}(?:waters?(?:\s?molecules?)?|solvent(?:\s?molecules?)?|{_NAMED_WATER_ID})\b"
    rf"|\b(?:through|via|by\s?way\s?of)\s?(?:{_WATER_PATH_MOD}){{0,5}}"
    rf"(?:waters?(?:\s?molecules?)?|solvent(?:\s?molecules?)?|{_NAMED_WATER_ID})\b",
    re.IGNORECASE,
)
_ADJ_WATER_MOD = (
    r"(?:well[-\u2010-\u2015\u2212 ]?ordered|ordered|crystallographic|resolved|visible|detectable"
    r"|bulk|free|discrete|additional|nearby|adjacent|neighbou?ring|local|any)"
)
_ADJ_WATER_NP = (
    rf"(?:(?:the|an?|any)\s?)?(?:{_ADJ_WATER_MOD}\s?){{0,2}}"
    r"(?:waters?(?:\s?molecules?)?|solvent(?:\s?molecules?)?)"
)
_ADJ_PROX = r"(?:adjacent|neighbou?ring|nearby|adjoining|flanking|proximal)"
_ADJ_CAVITY_MOD = (
    r"(?:hydrophobic|apolar|polar|solvent|water|back|side|lateral|allosteric"
    r"|shallow|empty|vacant|secondary|subsidiary)"
)
_ADJ_CAVITY_NOUN = (
    r"(?:cavit(?:y|ies)|(?:sub[-\u2010-\u2015\u2212 ]?)?pockets?|channels?|regions?"
    r"|clefts?|grooves?|chambers?|crevices?|niches?|voids?)"
)
_ADJ_CAVITY_NP = (
    rf"(?:(?:the|an?|its|this|that)\s?)?{_ADJ_PROX}\s?"
    rf"(?:{_ADJ_CAVITY_MOD}\s?)?{_ADJ_CAVITY_NOUN}\b"
)
_ADJ_LOC = rf"(?:from|in|within|inside)\s?{_ADJ_CAVITY_NP}"
_ADJ_IN_LOC = rf"(?:in|within|inside)\s?{_ADJ_CAVITY_NP}"
_ADJ_ADV = r"(?:also|still|completely|entirely|largely)"
_ADJ_NONFINITE_ABSENT = (
    rf"(?:{_ADJ_WATER_NP}\s?(?:being\s?)?(?:{_ADJ_ADV}\s?)?(?:absent|missing)\s?{_ADJ_LOC}"
    rf"|(?:the\s?)?absence\s?of\s?{_ADJ_WATER_NP}\s?{_ADJ_LOC}"
    rf"|no\s?{_ADJ_WATER_NP}(?:\s?(?:being\s?)?(?:present|observed|detected|resolved|seen|found|located))?\s?{_ADJ_IN_LOC}"
    rf"|{_ADJ_CAVITY_NP}\s?(?:being\s?)?devoid\s?of\s?{_ADJ_WATER_NP})"
)
_ADJ_FINITE_ABSENT = (
    rf"(?:{_ADJ_WATER_NP}\s?(?:(?:is|are|was|were|remains?|remained|remaining|(?:has|have|had)\s?been|being)\s?)?"
    rf"(?:{_ADJ_ADV}\s?)?(?:absent|missing)\s?{_ADJ_LOC}"
    rf"|(?:there\s?(?:is|are|was|were)\s?)?no\s?{_ADJ_WATER_NP}"
    rf"(?:\s?(?:(?:is|are|was|were|being)\s?)?(?:present|observed|detected|resolved|seen|found|located))?\s?{_ADJ_IN_LOC}"
    rf"|{_ADJ_CAVITY_NP}\s?(?:(?:is|are|was|were|being|remains?)\s?devoid\s?of|devoid\s?of|lack(?:s|ed|ing)?)\s?{_ADJ_WATER_NP}"
    rf"|(?:the\s?)?absence\s?of\s?{_ADJ_WATER_NP}\s?{_ADJ_LOC})"
)
_ADJ_BOUNDARY_END = (
    r"(?=\s*(?:$|[.,;:)\]]|\b(?:and|but|yet|while|whereas|although|though|with|despite|in|at|on|for)\b))"
)
_ADJACENT_WATER_ABSENT_RE = re.compile(
    rf"\(\s*(?:(?:with|despite)\s?{_ADJ_NONFINITE_ABSENT}|(?:while|whereas|although|though)\s?{_ADJ_FINITE_ABSENT}"
    rf"|with\s?out\s?{_ADJ_WATER_NP}\s?{_ADJ_IN_LOC}|{_ADJ_FINITE_ABSENT})\s*\)"
    rf"|(?:(?:,\s*|;\s*|\b)(?:while|whereas|although|though)\s?{_ADJ_FINITE_ABSENT}){_ADJ_BOUNDARY_END}"
    rf"|(?:(?:,\s*|;\s*|\b)(?:with|despite)\s?{_ADJ_NONFINITE_ABSENT}){_ADJ_BOUNDARY_END}"
    rf"|(?:(?:,\s*|;\s*|\b)with\s?out\s?{_ADJ_WATER_NP}\s?{_ADJ_IN_LOC}){_ADJ_BOUNDARY_END}"
    rf"|(?:,\s*{_ADJ_NONFINITE_ABSENT}){_ADJ_BOUNDARY_END}"
    rf"|(?:;\s*{_ADJ_FINITE_ABSENT}){_ADJ_BOUNDARY_END}"
    rf"|(?P<coord>,\s*and\s+{_ADJ_FINITE_ABSENT}){_ADJ_BOUNDARY_END}"
    rf"|(?:\A{_ADJ_FINITE_ABSENT})(?=\s*(?:;|,\s*and\b))",
    re.IGNORECASE,
)
_CLAUSE_SPLIT_RE = re.compile(r";|(?<!\d)\.(?!\d)")
_LEFT_CLAUSE_FINITE_VERB_RE = re.compile(
    r"\b(?:(?P<strict>is|are|was|were|has|have|had|does|did|do|remains?"
    r"|makes?|establish(?:es)?|interacts?|exhibits?|maintains?|binds?"
    r"|donates?|accepts?|retains?|preserves?|sustains?|keeps?|engages?|participates?|lies?|sits?|exists?"
    r"|interacted|showed|exhibited|displayed|contacted|engaged|participated|packed|stacked|coordinated"
    r"|(?:formed|made|established|maintained|bound|donated|accepted|retained|shared|preserved|sustained|kept)"
    r"(?!\s+(?:by|between|with|to|from|involving|linking|connecting)\b))"
    r"|(?P<ambig>forms?|contacts?|shows?|displays?|shares?|packs?|stacks?|coordinates?)"
    r"(?!\s+(?:of|between|linking|connecting|involving|formed|made|observed|detected)\b))\b",
    re.IGNORECASE,
)
_PRE_NOMINAL_MOD_RE = re.compile(
    r"(?:\b(?:the|an?|this|that|its|their|our|direct|polar|hydrophobic|apolar|aromatic"
    r"|close|short|strong|weak|intermolecular|noncovalent|vdw|waals|active|inactive"
    r"|bound|open|closed|structure|crystal|atomic)\s+|[-\u2010-\u2015\u2212])$",
    re.IGNORECASE,
)


_RELATIVE_CLAUSE_RE = re.compile(r"\b(?:that|which)\b", re.IGNORECASE)


def _has_finite_left_clause(clause_prefix: str) -> bool:
    # A relative clause ("The bond that X forms ...") modifies the subject noun phrase
    # and does not supply a main-clause finite predicate for the left half.
    rel = _RELATIVE_CLAUSE_RE.search(clause_prefix)
    head = clause_prefix[:rel.start()] if rel else clause_prefix
    for m in _LEFT_CLAUSE_FINITE_VERB_RE.finditer(head):
        if m["strict"] or not _PRE_NOMINAL_MOD_RE.search(head, 0, m.start()):
            return True
    return False
_OPEN_BETWEEN_RE = re.compile(
    r"\b(?:between|linking|connecting|involving)\b"
    r"(?!(?:[^;.]|\d\.\d)*\b(?:is|are|was|were|has|have|had|does|did|do|remains?"
    r"|forms?|makes?|establish(?:es)?|interacts?|shows?|exhibits?|displays?"
    r"|maintains?|contacts?|binds?|donates?|accepts?|retains?|shares?"
    r"|preserves?|sustains?|keeps?|engages?|participates?)\b)"
    r"(?:[^;.]|\d\.\d)*$",
    re.IGNORECASE,
)
_SINGULAR_WATER_PLURAL_VERB_RE = re.compile(
    rf"\b(?:(?:the|an?|any)\s?)?(?:{_ADJ_WATER_MOD}\s?){{0,2}}"
    r"(?:water|solvent)(?:\s?molecule)?\s?(?:are|were|remain|have\s?been)\b",
    re.IGNORECASE,
)


def mask_adjacent_water_absence(text: str) -> str:
    """Replace only adjacent-cavity plain-water absence asides with spaces of equal length."""
    if _WATER_MEDIATED_SENTENCE_RE.search(text):
        return text

    def _replace(m: re.Match[str]) -> str:
        # Reject singular water/solvent paired with a plural verb (compound-subject negation).
        if _SINGULAR_WATER_PLURAL_VERB_RE.search(m[0]):
            return m[0]
        # Never detach ", and water is/are absent ..." unless the left clause has its own finite predicate.
        if m["coord"]:
            clause_prefix = _CLAUSE_SPLIT_RE.split(text[:m.start()])[-1]
            if _OPEN_BETWEEN_RE.search(clause_prefix) or not _has_finite_left_clause(clause_prefix):
                return m[0]
        return " " * len(m[0])

    return _ADJACENT_WATER_ABSENT_RE.sub(_replace, text)
# Prior-study, external-attribution and other-structure cues must work identically
# in ordinary text and PDF text with lost word gaps (e.g. "previouslyreported"),
# without excluding affirmative present-study reporting ("We reported ...",
# "Herein reported ...", "The reported structure shows ...").
_PRIOR_LEAD = r"(?:as|was|were|is|are|been|the|an?|our|their|its|in|of|to|for|by|and|or|we|they|had|has|have|also|not)"
_PRIOR_TARGET = (
    r"(?:reported|observed|described|noted|shown|published|determined|solved|identified|found|established|characterized|known|studied"
    r"|stud(?:y|ies)|works?|reports?|structures?|complex(?:es)?|papers?|publications?|models?|data|results?|findings?|analyses?|literature)"
)
_STRUCT_MOD = (
    r"(?:(?:crystal|cryo-?\s?em|x-?\s?ray|nmr|high-?\s?resolution|low-?\s?resolution|published|related|co-?\s?crystal"
    r"|bound|unbound|unliganded|apo|mutant|wild-?\s?type|active|inactive|open|closed|alternative|alternate|homologous)\s?){0,2}"
)
_PRIOR_OR_OTHER_WORK = (
    rf"(?:(?:in\s?)?(?:an?\s?|the\s?|our\s?|their\s?|its\s?)?(?:prior|previous|earlier|other|another|separate|different|independent|related|published|distinct|former|preceding|recent)\s?"
    rf"{_STRUCT_MOD}(?:stud(?:y|ies)|works?|reports?|structures?|complex(?:es)?|papers?|publications?|models?|crystals?|articles?|entries)"
    rf"|(?:{_PRIOR_LEAD})?prior\s?{_STRUCT_MOD}(?:stud(?:y|ies)|works?|reports?|structures?|complex(?:es)?|papers?|publications?|models?|literature|analyses?|investigations?|observations?|findings?|experiments?))"
)
_INTERNAL_STRUCT_MOD = r"(?:(?:crystal|cryo-?\s?em|x-?\s?ray|nmr|co-?\s?crystal|refined|new(?:ly)?)\s?){0,2}"
_INTERNAL_REPORT_SCOPE = (
    r"(?:here(?:in)?|above|below"
    rf"|(?:in|for)\s?(?:(?:this|our|(?:the\s?)?(?:present|current))\s?{_INTERNAL_STRUCT_MOD}"
    r"(?:study|work|paper|manuscript|article|report|structure|complex|model)\b"
    r"|(?:the\s?)?results\b"
    r"|(?:(?:supplementary|extended\s?data)\s?)?(?:fig(?:ure)?s?|tables?|schemes?|sections?)\b))"
)
_CITE_YEAR = r"(?:19|20)\d\d[a-z]?"
_HEARSAY_ADV = r"(?:also|long|often|well|still|even|just|now|then|[a-z]{2,16}ly)"
_REPORT_AUX_ADV = rf"(?:(?:has|have|had)\s?)?(?:{_HEARSAY_ADV}\s?){{0,2}}"
_PASSIVE_REPORT_AUX = rf"(?:is|are|was|were|(?:has|have|had)\s?(?:{_HEARSAY_ADV}\s?){{0,2}}been)"
_PAREN_CITATION = (
    rf"\(\s?(?:(?:see\s?)?ref(?:erence)?s?\.?\s?\d[^()]{{0,30}}"
    rf"|\d{{1,3}}(?:\s?[,;\-\u2010-\u2015]\s?\d{{1,3}})*"
    rf"|(?=[^()]*[A-Za-z\u00c0-\u024f])[^()]{{1,65}}{_CITE_YEAR})\s?\)"
)
_AUTHOR_INLINE_CITATION = (
    rf"(?:[A-Za-z\u00c0-\u024f'’\-]+(?:\s+(?:(?:and|&)\s+)?[A-Za-z\u00c0-\u024f'’\-]+){{0,3}}"
    rf"(?:\s+et\s?al\.?)?\s?(?:\(\s?{_CITE_YEAR}\s?\)|\[\s?\d[^\]]*\]))"
)
_OTHER_REPORT_TARGET = (
    r"(?:ref(?:erence)?s?\.?\s?\d|\[\s?\d|pdb\s?(?:code\s?|entry\s?|id\s?)?[1-9][a-z0-9]{3}\b"
    rf"|{_CITE_YEAR}\b|[1-9](?!\d{{3}}\b)[a-z0-9]{{3}}\b"
    rf"|{_PAREN_CITATION}|{_AUTHOR_INLINE_CITATION}"
    rf"|{_PRIOR_OR_OTHER_WORK}"
    r"|(?:the\s?)?literature\b"
    r"|(?:the\s?|an?\s?)?(?:apo|unliganded|unbound|mutant|variant|homolog\w*|ortholog\w*|paralog\w*)\b)"
)
_EXTERNAL_REPORT = (
    rf"(?:{_PRIOR_LEAD})?(?:formerly|originally|initially|historically|already|first|recently|elsewhere)\s?reported(?:\b|(?=(?:to|by|in|for|before|elsewhere)\b))"
    r"|(?:the|an?)?literature\s?[-\u2010-\u2015]?\s?reported\b"
    rf"|(?:{_PRIOR_LEAD})?reported\s?(?:before|elsewhere|to\s?date|so\s?far|in\s?the\s?literature)\b"
    rf"|(?:{_PRIOR_LEAD})?reported\s?by(?:\b|(?=[a-z0-9\[]))"
    rf"|et\s?al\.?(?:\s*\[\s?\d[^\]]*\]|\s*\(\s?{_CITE_YEAR}\s?\)){{0,2}}\s?{_REPORT_AUX_ADV}report(?:s|ed)?(?:\b|(?=[a-z]))"
    rf"|ref(?:erence)?s?\.?\s?\d{{1,3}}(?:\s?[,;\-\u2010-\u2015]\s?\d{{1,3}})*\s?{_REPORT_AUX_ADV}report(?:s|ed)?(?:\b|(?=[a-z]))"
    rf"|as\s?reported(?!\s?{_INTERNAL_REPORT_SCOPE})(?:\b|(?=\s?[\[\(,.;:]|by|in|for|from|to|elsewhere|before|previously|earlier))"
    rf"|(?:{_PRIOR_LEAD})?reported\s?(?:in|for)\s?{_OTHER_REPORT_TARGET}"
    rf"|(?:{_PRIOR_LEAD})?reported\s?(?:\[\s?\d|{_PAREN_CITATION})"
    rf"|{_PASSIVE_REPORT_AUX}\s?(?:{_HEARSAY_ADV}\s?){{0,2}}reported\s?(?:to(?:\b|(?=[a-z]))|as\s?[a-z]{{3,24}}ing\b)"
    r"|reportedto(?:\b|(?=[a-z]))"
)
_OTHER_RULES = _rules(
    ("condition not assigned to the loaded structure", _CONDITION),
    # The object of an inquiry is not a finding. These cues and the assessments
    # below apply to the entire sentence, even when a contact precedes them.
    (
        "investigation of a possible contact",
        rf"\b(?:(?:{_INQUIRY}|seek\w*|sought)(?!{_FINDING})"
        r"|attempt\w*|(?:tried|aim\w*|intend\w*|plan\w*)\s+to"
        r"|(?:aim|goal|objective|purpose)\s+(?:is|was)\s+to"
        r"|(?:investigat|examin|evaluat|assess|test|check|explor)\w*\s+(?:the\s+)?(?:presence|existence|formation|likelihood)\s+of)\b",
    ),
    (
        "contrary or inadequate evidence",
        rf"\b(?:(?:argu(?:e|es|ed|ing)|militat\w+|weigh\w*|speak\w*|{_EVIDENCE_NOUN})(?:\s?[a-z]{{1,24}}ly)?{_ADVERBS}\s?against"
        rf"|at\s+odds\s+with|s[ck]eptical"
        rf"|{_EVIDENCE_NOUN}\b[^;!?]*?\b(?:falls?\s+short|{_ASSESSMENT}\s+(?:weak|equivocal|poor|lacking|tenuous|limited)))\b"
        rf"|\b{_EVIDENCE_REPORT}(?:{_INADEQUATE}|limited|little|scant|weak|zero)\s?(?:[\w-]+\s+){{0,2}}{_EVIDENCE}{_VALIDATION_END}",
    ),
    (
        "unresolved or disputed contact",
        r"\b(?:whether|uncertain|unclear|unknown|unconfirmed|unverified|unresolved|unsupported|inconclusive|possibilit(?:y|ies)"
        r"|den(?:y|ies|ied|ying|ial)|disfavou?r\w*|(?<!electron[-‐‑ ])withdraw\w*|withdrew|retract\w*"
        r"|question\w*|doubt\w*|reject\w*|dismiss\w*|contradict\w*|disput\w*|incompatible\s+with|inconsistent\s+with)\b",
    ),
    ("hedged or hypothetical", r"\b(?:may|might|could|would|should|can|must|if|unless|presumably|possibl[ey]|potential(?:ly)?|probabl[ey]|likely|perhaps|putative(?:ly)?|reportedly|hypothe\w+|expect\w*|suggest\w*|propos\w+|speculat\w+|appears?|seems?)\b"),
    ("predicted or simulated", r"\b(?:predict\w*|simulat\w*|docked|docking|modell?ed|homology\s+model\w*|trajector\w+|MD|in\s+silico|AlphaFold\w*|on\s+average|averaged?|mean)\b"),
    (
        "another structure or state",
        rf"\b(?:(?:(?:(?:in|for|of|from|with|by)\s?)?(?:the|an?)?(?:[A-Z]\d{{1,4}}[A-Z])?)?mutants?(?:\b|(?=(?:form|state|structure|complex|enzyme|protein|crystal)))"
        rf"|(?:(?:in|for|of|from|with|by)\s?)?(?:the|an?)?apo(?:\b|(?=(?:form|state|structure|complex|enzyme|protein|crystal)))"
        rf"|(?:(?:in|for|of|from|with|by)\s?)?(?:the|an?)?(?:unliganded|unbound)(?:\b|(?=(?:form|state|structure|complex|enzyme|protein|crystal)))"
        rf"|(?:homolog\w*|ortholog\w*|paralog\w*)\b"
        rf"|(?:{_PRIOR_LEAD})?previous(?:ly)?(?:\b|(?=[-\u2010-\u2015])|(?={_PRIOR_TARGET}))"
        rf"|(?:{_PRIOR_LEAD})?earlier(?:\b|(?=[-\u2010-\u2015])|(?={_PRIOR_TARGET}))"
        rf"|{_PRIOR_OR_OTHER_WORK}\b"
        rf"|{_EXTERNAL_REPORT}"
        r"|(?:unlike|contrast|analogous|equivalent|corresponding|counterparts?)\b)"
        rf"|(?:\(\s?{_CITE_YEAR}\s?\)|\[\s?\d{{1,3}}(?:\s?[,;\-\u2010-\u2015]\s?\d{{1,3}})*\s?\])\s?{_REPORT_AUX_ADV}report(?:s|ed)?(?:\b|(?=[a-z]))",
    ),
    ("comparison", r"\b(?:compar(?:e|ed|ing|ison|able)|versus|vs|relative\s+to|than|respectively)\b"),
)
# A split definition cue such as "th reshold" excludes the sentence before any contact is considered.
_GLUED_DEFINITION = ("cutoff", "threshold", "criterion", "criteria", "definedas", "wereconsidered", "wasconsidered", "assignedwhen", "ifthedistance")
_CONTACT_RE = re.compile(
    rf"(?:\b(?:{_CONTACT_WORD}\b|{_NEGATED_CONTACT})|{_WATER_BRIDGE_WORD}(?:\b|(?=(?:with|to|from|by|between|in|at|hydrogen|h[-\u2010-\u2015\u2212]?bond))))",
    re.IGNORECASE,
)
# A contact can name the diagram or the object of a study. Ignore only that
# wording, so a separate finding before or after it can still supply the claim.
_DIAGRAM = r"(?:diagram|schematic|map)s?"
_CONTACT_DIAGRAM_RE = re.compile(
    rf"\b(?:{_CONTACT_WORD}(?:\s+(?:interaction|network))?{_HYPHEN}{_DIAGRAM}"
    rf"|{_DIAGRAM}\s?of\s?(?:the\s?)?{_CONTACT_WORD})\b", re.IGNORECASE,
)
_DIAGRAM_ASIDE_RE = re.compile(
    rf"(?:,\s*|\s+)as\s+(?:shown|illustrated|depicted)\s?in\s+(?:the\s+)?{_DIAGRAM}"
    r"(?:\s+(?:above|below|in\s+Fig(?:ure)?\.?\s+S?\d+[a-z]?))?\.?$", re.IGNORECASE,
)
_REVIEW_VERB = r"(?:(?:analy[sz]|examin|investigat|evaluat)(?:e[ds]?|ing)|(?:assess|check|review|test)(?:ed|es|ing|s)?)"
_REVIEW_EVIDENCE = rf"(?:(?:available|existing|(?-i:[A-Z]{{2,10}}))\s?)?{_EVIDENCE}\s?{_VALIDATION_LINK}"
# Stop the object of "examined" before a coordinated finding. The conjunction
# between two endpoints ("between X and Y") still belongs to the object.
_REVIEW_JOIN = r"(?:,\s*|\s+)(?:and|but|yet)(?:\s+then)?"
# Consume the whole modifier list up to one finite verb. If the boundary
# matched only the last adverb, search could restart at an internal "and".
_REVIEW_MODIFIER = r"(?:[a-z]+ly|also|then|again|later|still|perhaps|maybe|quite|very|rather|too|far|well)"
_MODIFIER_JOIN = r"(?:,\s*|\s+)(?:and\s+)?"
_REVIEW_MODIFIERS = rf"(?:\s+{_REVIEW_MODIFIER}(?:{_MODIFIER_JOIN}{_REVIEW_MODIFIER})*)?"
_REVIEW_PREDICATE = (
    rf"{_REVIEW_JOIN}(?:\s?(?:we|they|the\s+(?:authors|data|results)))?"
    rf"(?:\s+(?:have|has|had))?{_REVIEW_MODIFIERS}"
)
_REVIEW_FINDING = (
    rf"(?:{_REVIEW_PREDICATE}"
    # With an unrecognised subject, still start at the first modifier in a list.
    rf"|\s+{_REVIEW_MODIFIER}(?:{_MODIFIER_JOIN}{_REVIEW_MODIFIER})+)\s?{_FINDING_VERB}"
)
# Only a separate review of structural data can end the finding here.
# Keep pronouns, contact assessments and any further quantities in scope.
_FOLLOWUP_REVIEW_RE = re.compile(
    rf"{_REVIEW_PREDICATE}\s+{_REVIEW_VERB}\s+(?:the|our)\s+"
    r"(?:(?:experimental|electron|density)\s+)?(?:data|maps?|density|coordinates|images?|spectra)\.?$",
    re.IGNORECASE,
)
# The same noun phrase can be a topic, a reported object or a passive
# subject. A singular count describes the contact, never its distance.
_REVIEW_CONTACT = (
    r"(?:(?:the\s?)?(?:presence|existence|formation)\s?of\s?)?"
    r"(?:(?:an?|the|this|that|(?:(?:exactly|precisely)\s+)?(?:one|1))\s?)?"
    rf"(?:(?:same|direct|stable|strong|clear|single|short)\s?){{0,2}}{_CONTACT_WORD}\b"
)
_PAIR_REFERENCE = r"(?:them|(?:the|these|those|the\s+same)\s+(?:two(?:\s+(?:partners|residues))?|partners|residues))\b"
_LINK_WORD = r"(?:between|linking|connecting)"
_REVIEW_LINK = rf"{_LINK_WORD}\s+(?:{_PAIR_REFERENCE}|#+\s+and\s+#+)"
_REVIEW_REFERENCE_RE = re.compile(rf"\b{_LINK_WORD}\s+{_PAIR_REFERENCE}", re.IGNORECASE)
_REVIEW_PASSIVE_VERB = r"(?:was|is)\s+(?:formed|observed|detected|confirmed)\b"
# Stop at the subject. Validate the whole predicate, including any link on
# either side, instead of treating an unrecognised link as a separate claim.
_NAMED_PASSIVE_SUBJECT = rf"{_REVIEW_JOIN}\s+{_REVIEW_CONTACT}(?=\s+(?:was|is|{_LINK_WORD})\b)"
# Only modifiers of a definite observation may move across the verb or link.
# In particular, an arbitrary -ly word could be "only" or "tentatively".
_REVIEW_MANNER = (
    r"(?:directly|experimentally|independently|explicitly|separately|specifically|successfully"
    r"|subsequently|ultimately|finally|additionally|also|again|then|later"
    r"|clearly|unambiguously|unequivocally|readily|distinctly|conclusively|definitively"
    r"|consistently|repeatedly|reproducibly|reliably|unexpectedly|surprisingly)"
)
_REVIEW_MANNERS = rf"{_REVIEW_MANNER}(?:{_MODIFIER_JOIN}{_REVIEW_MANNER})*"
_UNSUPPORTED_MANNER_RE = re.compile(rf"\b(?!{_REVIEW_MANNER}\b){_REVIEW_MODIFIER}\b", re.IGNORECASE)
_PASSIVE_PART_RE = re.compile(
    rf"(?P<verb>(?:was|is)(?:\s+{_REVIEW_MANNERS})?\s?"
    rf"(?:{_FINDING_VERB}(?:\s+to\s+be\s+(?:present|intact)\b)?|(?:formed|seen|present|intact)\b))"
    rf"|(?P<link>{_REVIEW_LINK})"
    rf"|(?P<manner>{_REVIEW_MANNERS})\b",
    re.IGNORECASE,
)
_PASSIVE_CONTEXT = (
    r"(?:in\s+total|after\s+refinement|by\s+the\s+structure"
    r"|in\s+the\s+(?:(?:refined|final)\s+)?(?:structure|model))"
)
_REVIEW_END = rf"(?:{_REVIEW_FINDING}|{_NAMED_PASSIVE_SUBJECT})"
_REVIEWED_CONTACT_RE = re.compile(
    # "analyzed [X and Y] for hydrogen bonding" or "examined the evidence that X forms ...".
    # The entire proposition is under review up to a separate finding.
    rf"\b(?:(?:we|they|is|are|was|were)\s?)?{_REVIEW_VERB}{_ADVERBS}"
    # Keep a comma-separated list of named subjects intact for the pair check.
    rf"(?:(?:(?!{_REVIEW_END})(?:\s+|,\s*(?=(?:and\s+)?#))[\w#-]+){{0,5}}\s?for)?\s?(?:(?:the|any|all|an?)\s?)?"
    rf"(?:{_REVIEW_EVIDENCE}(?:(?!{_REVIEW_END})[^,;!?])*{_CONTACT_WORD}\b|{_REVIEW_CONTACT})"
    r"(?:\s+(?:interactions?|contacts?)\b)?"
    # The contact or evidence itself must be the subject of "was examined".
    rf"|(?:^|[,;]\s*|{_REVIEW_JOIN}\s+)(?:(?:the|an?)\s?)?(?:{_REVIEW_EVIDENCE}|{_REVIEW_CONTACT})"
    rf"(?:(?!\b(?:is|are|was|were|when|while|after)\b)[^,;!?])*?"
    rf"(?P<passive>(?:is|are|was|were){_ADVERBS}\s?{_REVIEW_VERB})\b",
    re.IGNORECASE,
)
_REVIEW_RESULT_RE = re.compile(
    rf"(?P<active>{_REVIEW_FINDING})|(?P<named>{_NAMED_PASSIVE_SUBJECT})"
    rf"|{_REVIEW_JOIN}\s+it\s+was{_REVIEW_MODIFIERS}\s?{_FINDING_VERB}", re.IGNORECASE,
)
_PASSIVE_FINDING_RE = re.compile(
    rf"{_REVIEW_JOIN}(?:\s+(?:was|were|is|are))?{_REVIEW_MODIFIERS}\s?{_FINDING_VERB}", re.IGNORECASE,
)
# A repeated contact can be the object of an assessment ("found the bond
# unconvincing"). Require a complete finding after the object, just as for "it".
_REVIEW_OBJECT_RE = re.compile(
    r"(?:it(?:\s+does)?|its\s+presence)\b"
    rf"|(?:(?:{_EVIDENCE}\s+(?:of|for)|there\s+(?:was|is))\s+)?{_REVIEW_CONTACT}"
    rf"(?:\s+{_REVIEW_PASSIVE_VERB})?(?:\s+(?:{_REVIEW_MANNERS}\s+)?{_REVIEW_LINK}|\s+(?:with|to|from)\s+#)?",
    re.IGNORECASE,
)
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
    # Retain even an unmeasured "non‑hydrogen‑bonding" statement for display as not checked.
    return bool(_CONTACT_RE.search(re.sub(r"[\u2010-\u2015\u2212]", "-", text)) or re.search(r"\bbind\b", text, re.IGNORECASE))


def _negations(*texts: str) -> list[str]:
    return _hits(_NEGATION_RULES, *texts)


_SITE_NOUN = r"(?:pocket|site|cleft|interface|hinge|region|groove|cavity|channel)"
_SITE_GAP = r"(?:\s*[-\u2010-\u2015\u2212]\s*|\s+)"
_SITE_AFTER = re.compile(rf"(?:{_SITE_GAP}(?:binding{_SITE_GAP}?)?|binding{_SITE_GAP}?){_SITE_NOUN}s?\b", re.IGNORECASE)
_MODIFIES_ENDPOINT_RE = re.compile(
    # Hyphenated compounds have an explicit modifier boundary. Without the
    # hyphen, require an attachment and another head noun, not a finite verb.
    r"\s*[-\u2010-\u2015\u2212]\s*(?:bound|[a-z]+(?:ed|ing))\b"
    r"|\s+(?:bound|associated|coordinated|linked|stabili[sz]ed|complexed)\s+"
    r"(?:(?!(?:to|in|by|near|with|at|on|the|an?|its)\b)[\w-]+\s+){0,2}"
    rf"(?:water|solvent|protein|peptide|cofactor|residue|ion|atom|oxygen|nitrogen|molecule|side\s+chain"
    rf"|state|complex(?:es)?|form|conformation|structure|enzyme|kinase|receptor|domain|{_SITE_NOUN})s?\b",
    re.IGNORECASE,
)
_SITE_BEFORE = re.compile(
    rf"\b(?:{_SITE_NOUN}s?\s+(?:for|of)|near|beside|alongside|(?:adjacent|next|close|proximal)\s+to"
    r"|(?:occupied|populated|surrounded|bordered|flanked)\s+by|(?:presence|vicinity|proximity)\s+of)"
    r"\s+(?:(?:the|a|an|bound|nearby)\s+)*$", re.IGNORECASE,
)
_EXCLUSIVE_WITH = re.compile(r"\b(?:only|solely|exclusively|strictly)\s+with\b", re.IGNORECASE)
# The preposition alone is not sufficient. Require the argument slot of the
# contact itself, so "with water next to X" cannot turn X into its endpoint.
_CONTACT_ARGUMENT = rf"(?:\b{_CONTACT_WORD}|{_WATER_BRIDGE_WORD}|hydrogen[-\u2010-\u2015\u2212 ]?bond\w*|h[-\u2010-\u2015\u2212]?bond\w*)(?:\s+{_PASSIVE_PARTICIPLE})?(?:\s*\([^()]*\))?\s*"
_WATER_NOUN = r"(?:(?:the|an?|one|bound|ordered|structural|conserved|bridging|crystallographic)\s*){0,3}waters?\b(?![-\u2010-\u2015\u2212 ]?(?:bridge|mediated))"
_WATER_OBJECT_RE = re.compile(rf"(?:{_CONTACT_ARGUMENT}(?:with|to|from|between)|\bby)\s*{_WATER_NOUN}", re.IGNORECASE)
_CHEMICAL_PART = r"(?:group|atom|substituent|nitrogen|oxygen|carbonyl|amide)\s+of"
_LIGAND_OBJECT_RE = re.compile(
    rf"(?:{_CONTACT_ARGUMENT}(?:(?:only|solely|exclusively|strictly)\s+)?(?:with|to|from|of|by)"
    rf"|\b(?:between|involving|contacts?|contacting|binds?|{_CHEMICAL_PART}))"
    r"\s*(?:(?:the|an?|bound|its)\s+)*(?:(?:the|an?)\s?)?$", re.IGNORECASE,
)
_EXPLICIT_OBJECT = re.compile(
    rf"(?P<head>{_CONTACT_ARGUMENT}){_EXCLUSIVE_WITH.pattern}\s+(?:the\s+)?#+(?=\s*(?:$|[.,;(]|\b(?:at|in|near|inside|within|and|but|yet|while|whereas)\b))",
    re.IGNORECASE,
)
_COMPLETED_INQUIRY_RE = re.compile(rf"\b(?P<query>{_INQUIRY})\s+[^,;!?]{{1,300}}{_FINDING}\s+it\b", re.IGNORECASE)
# Unlike a site modifier used to identify a ligand, this phrase can establish a
# finding. Do not admit arbitrary qualifiers such as "in the control pocket".
_FINDING_LOCATION_RE = re.compile(
    rf"\b(?:in|at|within|inside)\s+(?:(?:the|an?)\s+)?(?:crystal\s+structure|"
    rf"(?:(?:active|catalytic|(?:(?:ATP|ligand){_SITE_GAP})?binding){_SITE_GAP})?{_SITE_NOUN})\b",
    re.IGNORECASE,
)


def _complete_finding(tail: str) -> bool:
    """Require a complete result, allowing an explicit location on either side of a distance."""
    tail = tail.strip().removesuffix(".").strip()
    tail = re.sub(r"^(?:to\s+be\s+)?(?:present|intact)\b", "", tail, flags=re.IGNORECASE).strip()
    location = _FINDING_LOCATION_RE.search(tail)
    if location and (location.start() == 0 or location.end() == len(tail)):
        tail = (tail[:location.start()] + tail[location.end():]).strip()
    if not tail:
        return True
    if tail.startswith("(") and tail.endswith(")"):
        tail = tail[1:-1].strip()
    else:
        tail = re.sub(r"^at\s+", "", tail, flags=re.IGNORECASE)
    number = _LENGTH_START_RE.match(tail)
    return bool(number and _UNIT_RE.fullmatch(tail, number.end()))


def is_endpoint_modifier(text: str, start: int, end: int) -> bool:
    """Check both sides of a name before treating it as the head of a contact argument."""
    return bool(_SITE_AFTER.match(text, end) or _SITE_BEFORE.search(text, 0, start) or _MODIFIES_ENDPOINT_RE.match(text, end))


@lru_cache(maxsize=32)
def _ligand_edge_regexes(pattern_str: str) -> tuple[re.Pattern[str], re.Pattern[str]] | None:
    if not (pattern_str.startswith(r"\b") and pattern_str.endswith(r"\b")):
        return None
    body = pattern_str[2:-2]
    glued_pre = (
        rf"(?:bridge\w*|bond\w*|mediated|contacts?|interactions?|{_PASSIVE_PARTICIPLE}|[A-Z][a-z]{{2}}[-‐‑ ]?\d{{1,4}})"
    )
    left_re = re.compile(
        rf"(?P<left>(?:\b(?:(?:with|to|from|by|between|and|of|involving)\s?(?:the)?|that\s?(?:the)?|the|an?)"
        rf"|(?P<host>{glued_pre})(?:with|to|from|by|between|and|involving)\s?(?:the)?))"
        rf"(?={body}(?:\b|(?-i:{_GLUED_ENDPOINT_TAIL}{_GLUED_TAIL_FOLLOW})))",
        re.IGNORECASE,
    )
    right_re = re.compile(
        rf"(?P<lig>\b{body})(?P<right>(?-i:{_GLUED_ENDPOINT_TAIL}{_GLUED_TAIL_FOLLOW}))",
        re.IGNORECASE,
    )
    return left_re, right_re


def _ligand_mention_view(text: str, pattern: re.Pattern[str]) -> str:
    """Expose ligands glued to closed-class prepositions or verbs without moving offsets."""
    pair = _ligand_edge_regexes(pattern.pattern)
    if pair is None:
        return text
    left_re, right_re = pair
    view = left_re.sub(
        lambda m: (m["host"] or "") + " " * (len(m["left"]) - len(m["host"] or "")),
        text,
    )
    return right_re.sub(lambda m: m["lig"] + " " * len(m["right"]), view)


def _unstick_ligand_tail_for_scope(text: str, pattern: re.Pattern[str] | None) -> str:
    """Insert boundaries around glued ligand mentions for negation/other classification only."""
    if pattern is None:
        return text
    pair = _ligand_edge_regexes(pattern.pattern)
    if pair is None:
        return text
    left_re, right_re = pair
    unstuck = left_re.sub(r"\g<left> ", text)
    return right_re.sub(r"\g<lig> \g<right>", unstuck)


def ligand_mentions(text: str, pattern: re.Pattern[str]) -> list[re.Match[str]]:
    """Ignore site labels in either order, for names, generic terms and ligand codes alike."""
    view = _ligand_mention_view(text, pattern)
    return [m for m in pattern.finditer(view) if not is_endpoint_modifier(text, m.start(), m.end())]


def is_contact_object(text: str, start: int) -> bool:
    return bool(_LIGAND_OBJECT_RE.search(text, 0, start))


_SUBJECT_POSITION_RE = re.compile(
    rf"(?:^|[,;:]|\b(?:while|whereas|yet|but|only|also|{_CHEMICAL_PART})\s+"
    rf"|\b(?:{_REPORT_SUBJECT})?(?:show\w*|report\w*|observ\w*|demonstrat\w*|confirm\w*|found|notable|noteworthy|doubt)\s?that\s?)"
    r"\s*(?:(?:the|an?|bound|site-bound|active|inhibitor|drug|ligand)\s+)*(?:(?:the|an?)\s?)?$",
    re.IGNORECASE,
)
_NAMED_REFERENT_RE = re.compile(r"\b(?:is|was|found|[a-z]{3,}(?:s|ed))\s+(?:the\s+)?$", re.IGNORECASE)
_PAIR_INTRO_RE = re.compile(
    rf"(?:(?:\b|(?<=bridge)|(?<=bridges)|(?<=bond)|(?<=bonds)|(?<=mediated)|(?<=contact)|(?<=contacts)|(?<=interaction)|(?<=interactions))(?:between|involving)"
    rf"|{_CONTACT_ARGUMENT}(?P<link>with|to|from|by))\s*(?:(?:the|an?|bound)\s+)*(?:(?:the|an?)\s?)?$",
    re.IGNORECASE,
)


def can_head_contact(text: str, start: int, end: int) -> bool:
    """Use the entire subject, including the words before a potential ligand."""
    if _SUBJECT_POSITION_RE.search(text, 0, start):
        return True
    if _WATER_CLAUSE_RE.search(text, 0, start) and re.match(_BOND_VERB, text[end:], re.IGNORECASE):
        return True
    return bool(_NAMED_REFERENT_RE.search(text, 0, start) and re.match(r",?\s+(?:which|that)\s+", text[end:], re.IGNORECASE))


_WATER_ACTION = rf"(?:{_BOND_ACTION}|bridges?|bridged)"
_WATER_PROGRESSIVE = rf"(?:{_BOND_PROGRESSIVE}|bridging)"
_GLUED_WATER_VERB_END = (
    r"(?:\b|(?=(?:an?|the)\b|(?:an?|the)?(?:hydrogen|h[-\u2010-\u2015\u2212]?bond|salt|water|polar|direct|single"
    r"|separate|strong|short|intermolecular|hinge|backbone|contact|interaction|bond|bridge)))"
)
_WATER_NAME = (
    rf"\b(?:(?:water|solvent)\s*(?:molecules?|oxygen)(?:\b|(?={_WATER_ACTION}|{_WATER_PROGRESSIVE}))"
    rf"|waters?(?![-\u2010-\u2015\u2212 ]?(?:bridge|mediated))(?:\b|(?={_WATER_ACTION}|{_WATER_PROGRESSIVE})))"
)
# A site ID modifies the water noun on either side of a bond.
# Require the complete ID so a quoted length in parentheses stays a measurement.
_WATER_SITE = r"(?:(?:W(?:AT)?|HOH|H2O|OW?)[- ]?\d+|(?:WAT|HOH)[- ]?[A-Z])"
_WATER_ID = rf"(?:\s*\(\s*{_WATER_SITE}\s*\)|\s*\[\s*{_WATER_SITE}\s*\]|\s+{_WATER_SITE}(?=\s*,(?!\d)))"
_WATER_HEAD = rf"{_WATER_NAME}(?:{_WATER_ID})?"
_OTHER_HEAD_RE = re.compile(rf"{_WATER_HEAD}[^,;]*$", re.IGNORECASE)
_WATER_CONTEXT_RE = re.compile(r"\b(?:in|within|around|with|to|by|of)\s+(?:(?:the|an?|bound|ordered|conserved)\s+)*$", re.IGNORECASE)
_BOND_VERB = (
    rf"(?:{_ADVERBS}\s+|\s?)(?:{_WATER_ACTION}"
    rf"|(?:(?:is|are|was|were)\s+)?(?:hydrogen[-\u2010-\u2015\u2212 ]?|h[-\u2010-\u2015\u2212]?)bond\w*){_GLUED_WATER_VERB_END}"
)
_WATER_ASIDE_RE = re.compile(rf"({_WATER_HEAD})\s*,[^,;]+,(?=[^,;]*$)", re.IGNORECASE)
_WATER_CLAUSE_RE = re.compile(rf"{_WATER_HEAD}\s+(?:is|are|was|were)\s+[^,;]+\band\s+(?:the\s+)?$", re.IGNORECASE)
# Keep modifiers inside the water noun phrase, without crossing a new argument.
_WATER_PHRASE = (
    rf"(?:(?!(?:and|or|with|by|in|of|to|from|near)\b)"
    rf"(?:(?:the|an?|same|this|that|nearby|ordered|conserved|bound|bridging|single)\s*|[\w-]+\s+)){{0,4}}?{_WATER_HEAD}"
)
# A pair can be "sharing" a contact or have "formed and maintained" it.
# Only join verbs with the same subject, never cross another argument.
_WATER_PREDICATE = (
    rf"{_WATER_HEAD}(?:\s*{_WATER_SITE})?,?(?:(?:\s*(?:has|have|had))?{_BOND_VERB}"
    rf"|\s*(?:is|are|was|were|(?:has|have|had)\s*been){_ADVERBS}\s*{_WATER_PROGRESSIVE}{_GLUED_WATER_VERB_END})"
)
_PAIR_ACTION = rf"(?:{_WATER_ACTION}|{_WATER_PROGRESSIVE})"
_PAIR_PREDICATE = rf"(?:(?:observed|found|shown|continue[ds]?)\s+to\s+(?:{_CONTACT_VERB}|bridge)|{_PAIR_ACTION}(?:\s+and\s+(?:then\s+)?{_PAIR_ACTION})?|linked\s+by)"
_BOND_MODIFIERS = r"(?:(?!(?:and|or|but|with|by|in|of|to|from|between)\b)[\w\u2010-\u2015-]+\s+)*?"
_WATER_AUX = (
    rf"(?:(?:is|are|was|were|has|have|had|been|each|both|also|still|now)"
    rf"(?:\s+|(?={_PASSIVE_PARTICIPLE}|bridged|{_PAIR_ACTION}))|\w+ly\s+)*"
)
_WATER_AFTER_LINK_GLUED = (
    r"(?:(?:the|an?|same|this|that|nearby|ordered|conserved|bound|bridging|single|crystallographic)\s?){0,4}"
    rf"(?:(?:water|solvent)\s?(?:molecules?|oxygen)(?:\b|(?={_WATER_ACTION}|{_WATER_PROGRESSIVE}|being|absent|missing|nearby|present))"
    rf"|waters?(?![-\u2010-\u2015\u2212 ]?(?:bridge|mediated))(?:\b|(?={_WATER_ACTION}|{_WATER_PROGRESSIVE}|being|absent|missing|nearby|present)))"
    rf"(?:{_WATER_ID})?"
)
_WATER_AFTER_PAIR_RE = re.compile(
    rf"\s*(?:,(?:[^,;]+,)?\s*)?(?:(?:(?:the|an?|ordered|conserved)\s+)*{_WATER_PREDICATE}"
    rf"|(?P<aux>{_WATER_AUX})"
    rf"(?:(?:{_PASSIVE_PARTICIPLE}|bridged)\s*by\s*{_WATER_PHRASE}|(?:{_PAIR_PREDICATE}{_GLUED_WATER_VERB_END}\s*(?P<modifiers>{_BOND_MODIFIERS}))?"
    rf"(?P<contact>{_CONTACT_ARGUMENT})(?P<link>with(?!out\b|in\b)|to|from)"
    rf"(?:\s+{_WATER_PHRASE}|\s?{_WATER_AFTER_LINK_GLUED})))",
    re.IGNORECASE,
)
# A water object may itself have modifiers. Only a separate state or
# location can make "with water ..." background to the named bond.
_WATER_STATE_RE = re.compile(
    rf"\s*(?:,[^,;\d]+,\s*)?{_BOND_MODIFIERS}"
    rf"(?:(?P<presence>nearby|present)|(?P<adjacent_absence>(?:being\s?)?(?:{_ADJ_ADV}\s?)?(?:absent|missing)\s?{_ADJ_LOC})|visible|retained|observed|detected|resolved|seen|close\s+(?:by|at\s+hand)"
    rf"|(?:in|inside|within|near|at|occupying|surrounding)\s+{_BOND_MODIFIERS}"
    rf"(?:{_SITE_NOUN}|vicinity|complex|structure|periphery|place|solution))\b",
    re.IGNORECASE,
)


def has_water_head(text: str, start: int) -> bool:
    """The residue, too, may be embedded in a modifier of the water subject."""
    return bool(_OTHER_HEAD_RE.search(text, 0, start) or _WATER_ASIDE_RE.search(text, 0, start))


def _water_object_ends_here(tail: str) -> bool:
    """A measurement can follow the object. A further predicate belongs to the water."""
    return bool(re.match(r"\s*(?:$|[.,;:(]|\d|at\b|and\b|or\b)", tail, re.IGNORECASE))


def shares_object_with_water(text: str, start: int, end: int) -> bool:
    """A single length following 'bonds with X and water' has no unique owner."""
    water = re.match(rf"\s+and\s+{_WATER_PHRASE}", text[end:], re.IGNORECASE)
    return bool(water and _water_object_ends_here(text[end + water.end():]) and _PAIR_INTRO_RE.search(text, 0, start))


def modifies_bond_with_water(text: str, subject_end: int, name_start: int) -> bool:
    """The 'ligand' in 'protein–ligand hydrogen bond' cannot supply another subject."""
    match = _WATER_AFTER_PAIR_RE.match(text, subject_end)
    return bool(match and match.start("modifiers") <= name_start < match.end("modifiers"))


_PAIR_NOUN_RE = re.compile(
    r"\b(?:both(?:\s+of)?\s+)?(?:the\s+)?(?:two\s+)?(?:residues?|side\s+chains?\s+of)\s+$"
    r"|\bboth(?:\s+of)?\s+$", re.IGNORECASE,
)
_PAIR_VERB_RE = re.compile(
    rf"(?:(?:both|also|have|had|are|were|been|still|together|then|now|later|soon(?:\s+after)?|shortly\s+after|next|first|already|again|often|sometimes|always|thereafter|afterwards?|thereupon|meanwhile|nonetheless|nevertheless|in\s+turn|\w+ly)\s+)*"
    rf"(?P<action>{_bond_action_pattern(plural=True)}|{_BOND_PROGRESSIVE}|(?:hydrogen[- ]?|h-?)bond(?:ed|ing)?)\b",
    re.IGNORECASE,
)
_MUTUAL = r"\b(?:each\s+other|one\s+another)\b"
_MUTUAL_OBJECT_RE = re.compile(
    rf"({_CONTACT_ARGUMENT})(?:directly\s+)?(?:(?:with|to|from)\s+)?{_MUTUAL}",
    re.IGNORECASE,
)
_WATER_PATH_RE = re.compile(
    rf"\b(?:through|via|by\s+way\s+of|(?:mediated|bridged)\s+by)\s+"
    rf"(?:{_WATER_PHRASE}|{_WATER_SITE}\b|it\b|its\s+(?:oxygen\s+)?(?:atoms?|oxygens?)\b|(?:this|that)\s+molecule\b)",
    re.IGNORECASE,
)
_RESIDUE_PATH_PRE = (
    r"(?:(?:polar|charged|acidic|basic|aromatic|aliphatic|hydrophilic|hydrophobic|functional|conserved"
    r"|opposing|facing|adjacent|neighbour?ing|terminal|flexible|extended|respective|own|peptide|polypeptide|protein)\s+){0,2}"
)
_RESIDUE_PATH_ATTR = (
    r"(?:polar|charged|acidic|basic|heavy|functional|terminal|donor|acceptor|carbonyl|amide|hydroxyl"
    r"|carboxyl(?:ate)?|phenol(?:ic)?|guanidinium|imidazole|amin[eo]|thiol|sulfhydryl|oxygen|nitrogen|sulph?ur"
    r"|aromatic|aliphatic|hydrophilic|hydrophobic)"
)
_RESIDUE_PATH_HEAD = (
    r"(?:(?:hetero)?atoms?|groups?|moiet(?:y|ies)|oxygens?|nitrogens?|sulph?urs?|hydroxyls?|amides?"
    r"|carbonyls?|carboxyl(?:ate)?s?|amines?|guanidiniums?|imidazoles?|phenols?|thiols?|donors?|acceptors?|rings?)"
)
_RESIDUE_PATH_RE = re.compile(
    rf"\s+(?:through|via)\s+(?:(?:(?:their|the|both)\s+)*{_RESIDUE_PATH_PRE}"
    rf"(?:(?:side|main){_SITE_GAP}chains?|backbones?)"
    rf"(?:\s+(?:{_RESIDUE_PATH_ATTR}\s+){{0,2}}{_RESIDUE_PATH_HEAD})?"
    rf"|their\s+(?:{_RESIDUE_PATH_ATTR}\s+){{0,2}}{_RESIDUE_PATH_HEAD})(?=\s+with\b)",
    re.IGNORECASE,
)


def names_mutual_contact(text: str) -> bool:
    return bool(re.search(_MUTUAL, text, re.IGNORECASE))


def _pair_has_own_contact(tail: str) -> bool:
    """Read the residues' relative clause separately from the water's location."""
    relative = re.match(r"\s*,?\s*(?:which|that)\s+([^,;]+)", tail, re.IGNORECASE)
    if not relative:
        return False
    # In "face each other and form bonds with water", the first predicate
    # says nothing about the partners of the second. Require one contact.
    contacts = [p for p in re.split(r"\s+and\s+", relative[1], flags=re.IGNORECASE) if mentions_contact(p)]
    if len(contacts) != 1:
        return False
    # Read the entire quantity before stripping a length that precedes
    # another argument, e.g. "with a measured length of 3 Å with water ...".
    clause = _PRE_ARGUMENT_LENGTH_RE.sub("", _PAIR_LENGTH_RE.sub("", contacts[0]))
    clause, mutual = _MUTUAL_OBJECT_RE.subn(r"\1", clause)
    verb = _PAIR_VERB_RE.match(clause)
    if not mutual and not (verb and re.search(r"\bdirect(?:ly)?\b", clause, re.IGNORECASE)):
        return False
    # Even a reciprocal bond can run through a third party. A water
    # explicitly present beside a direct bond remains background.
    if _WATER_PATH_RE.search(clause):
        return False
    # A path through the residues' own atoms doesn't supply a third partner.
    # Keep the following "with" phrase for the usual water object/state check.
    action = clause[verb.start("action"):] if verb else clause
    if (partner := _water_after_pair(_RESIDUE_PATH_RE.sub("", action))) is not None:
        return not partner
    return not re.search(r"\b(?:each|with|to|from|involving)\b", clause, re.IGNORECASE)


def _water_after_pair(tail: str) -> bool | None:
    """Return whether a following water is a partner, or None if no water phrase follows."""
    if obj := _WATER_AFTER_PAIR_RE.match(tail):
        # A direct bond followed by "with water also present" is complete
        # before "with". Compare this with "bonds with a nearby water".
        rest = tail[obj.end():]
        if not obj["link"] or obj["link"].lower() != "with":
            return True
        if re.search(r"\beach\b", obj["aux"], re.IGNORECASE) or re.search(
            r"(?:bonds|bridges|contacts|interactions)\b", obj["contact"], re.IGNORECASE
        ):
            return True
        # "Water that was present" still names an object. In "with water
        # also present", water is the subject of a separate state.
        state = _WATER_STATE_RE.match(rest)
        if not state or re.match(r"\s+bound\b", rest, re.IGNORECASE):
            return True
        if mentions_contact(state[0]) or re.search(r"\b(?:that|which|as|donor|acceptor)\b", state[0], re.IGNORECASE):
            return True
        if state["presence"] or state["adjacent_absence"]:
            return False
        # "Direct" can qualify the whole modified bond noun, never the
        # verb, a subsequent clause, or the water noun itself.
        modifiers = (obj["modifiers"] or "").lower().split()
        return not ("direct" in modifiers and re.match(r"(?:hydrogen[- ]?|h-?)bond\b", obj["contact"], re.IGNORECASE))
    return None


def water_takes_pair(text: str, start: int, end: int) -> bool:
    """X and Y can locate a water molecule or share it as their bond partner."""
    # Read through "a 2.7 Å bond" and "a bond at 2.7 Å with ...". Only
    # the local matching view changes, never the quote or its offsets.
    tail = _PRE_ARGUMENT_LENGTH_RE.sub("", text[end:])
    if tail.lstrip().startswith(","):
        tail = _WATER_ASIDE_RE.sub(r"\1", tail)
    if (partner := _water_after_pair(tail)) is not None:
        return partner
    # "a bond at 2.8 Å with both X and Y" has the same two objects as
    # "a bond with X and Y". Keep offsets in the original sentence.
    prefix = _WATER_ASIDE_RE.sub(r"\1", _PRE_ARGUMENT_LENGTH_RE.sub("", text[:start]))
    prefix = _PAIR_NOUN_RE.sub("", prefix)
    intro = _PAIR_INTRO_RE.search(prefix)
    if not intro:
        return False
    water = _OTHER_HEAD_RE.search(prefix, 0, intro.start())
    # In "water, located between X and Y, forms ...", the position
    # straddles both names. The closing comma must resume the predicate.
    if not water and not intro["link"] and tail.lstrip().startswith(",") and mentions_contact(tail):
        water = re.search(rf"{_WATER_HEAD}\s*,[^,;]*$", prefix[:intro.start()], re.IGNORECASE)
    if not water:
        return False
    # "formed and maintained" shares a subject. A new clause after
    # "formed a network and ..." can instead name its own direct bond.
    predicates_removed = re.sub(rf"\b{_PAIR_PREDICATE}\b", "", water[0], flags=re.IGNORECASE)
    if re.search(r"\band\b", predicates_removed, re.IGNORECASE):
        return False
    # "The water between X and Y" locates the water. A preceding contact
    # noun can instead own "between", as in "the complex in water shows a
    # bond between X and Y".
    if not intro["link"] and not mentions_contact(water[0]):
        return not _pair_has_own_contact(text[end:])
    if _SITE_BEFORE.search(prefix, 0, water.start()) or _WATER_CONTEXT_RE.search(prefix, 0, water.start()):
        return False
    # "Water ... bonds with X and Y" gives water two objects. In "a bond
    # formed by X and Y" the names are the agents of the bond itself.
    if intro["link"]:
        return intro["link"].lower() != "by"
    return bool(re.match(_WATER_PREDICATE, water[0], re.IGNORECASE))


def paired_contact_arguments(text: str, start: int, gap: str, coordinated: bool) -> bool:
    """An embedded object needs a direct link to the second endpoint, not another predicate."""
    if not _PAIR_INTRO_RE.search(text, 0, start):
        return False
    if coordinated:
        return True
    # "a bond with X at 2.8 Å with Y" has just a measurement between the two arguments.
    at = re.match(r"\s+at\b", gap, re.IGNORECASE)
    if at and (number := _LENGTH_START_RE.match(gap, at.end())) and (unit := _UNIT_RE.match(gap, number.end())):
        gap = gap[unit.end():]
    return bool(re.fullmatch(r"\s+(?:with|from|to|by)\s+(?:the\s+)?", gap, re.IGNORECASE))


def names_water_partner(text: str) -> bool:
    """A water molecule can be an endpoint or a bridge, with different contact partners."""
    return bool(_WATER_OBJECT_RE.search(text))


def _mark_ligands(text: str, pattern: re.Pattern[str] | None) -> str:
    if pattern:
        for m in reversed(ligand_mentions(text, pattern)):
            text = text[:m.start()] + "#" + text[m.end():]
    return re.sub(r"#\s+in\s+question\b", "#", text, flags=re.IGNORECASE)


_LIGAND_ROLES = frozenset({"ligand", "inhibitor", "drug", "compound", "substrate", "cofactor"})


def _review_references(text: str, pattern: re.Pattern[str] | None) -> tuple[str, set[str] | None]:
    """Mask each ligand noun phrase once, retaining its name for the pair check."""
    refs: list[tuple[int, int, str]] = []
    for m in ligand_mentions(text, pattern) if pattern else ():
        start, end = m.span()
        name = m[0].casefold()
        # A class immediately modifying a recognised name denotes the same
        # participant. Never cross a comma, a conjunction or a second name.
        if refs and name not in _LIGAND_ROLES:
            left, right, role = refs[-1]
            if role in _LIGAND_ROLES and text[right:start].isspace():
                refs.pop()
                start = left
        refs.append((start, end, name))
    for start, end, _ in reversed(refs):
        text = text[:start] + "#" + text[end:]
    # Keep the list parseable, but never resolve "another ligand" to the
    # loaded molecule, even if both mentions use the same generic term.
    text = re.sub(r"\b(?:the|an?)\s+(?=#)", "", text, flags=re.IGNORECASE)
    text, other = re.subn(r"\b(?:another|other|different|second)\s+(?=#)", "", text, flags=re.IGNORECASE)
    names = None if other else {name for _, _, name in refs}
    return re.sub(r"#\s+in\s+question\b", "#", text, flags=re.IGNORECASE), names


def _review_pair_is_clear(result: re.Match[str], entities: Sequence[Entity], ligands: set[str] | None) -> bool:
    """Use distinct names, not the number of highlights, to resolve a reference to the pair."""
    if ligands is None:
        return False
    residues = {e.key for e in entities if not e.is_mutation}
    count = len(residues) + len(ligands)
    if count > 2:
        return False
    ref = _REVIEW_REFERENCE_RE.search(result.string, result.start())
    if not ref and result.lastgroup != "named":
        return True
    if ref and ref[0].lower().endswith("residues") and len(residues) != 2:
        return False
    return count == 2


def _review_result(review: re.Match[str]) -> re.Match[str] | None:
    """A later observation can establish what an earlier tentative identification could not."""
    text = review.string
    result = _PASSIVE_FINDING_RE.match(text, review.end()) if review["passive"] else None
    result = result or _REVIEW_RESULT_RE.search(text, review.end())
    while result:
        start = result.end()
        if result.lastgroup == "named":
            # A named passive match stops at its subject, before the modifiers.
            verb = re.search(rf"\b{_FINDING_VERB}", text[start:], re.IGNORECASE)
            if not verb:
                break
            start += verb.end()
        # Two passive verbs can share the same named subject and auxiliary.
        following = _PASSIVE_FINDING_RE.match(text, start) if result.lastgroup != "active" else None
        following = following or _REVIEW_RESULT_RE.search(text, start)
        # A qualifier can precede or follow the verb, including in a passive.
        # Never transfer an earlier distance to the next predicate.
        if not following or has_length_sign(text[:following.start()]):
            break
        if not _UNSUPPORTED_MANNER_RE.search(text, result.start(), following.start()):
            break
        result = following
    return result


def _review_finding(text: str, result: re.Match[str], ligand_pattern: re.Pattern[str] | None) -> bool:
    """Check what the authors found before allowing the inquiry's quantities to be read."""
    if result.lastgroup != "named" and _UNSUPPORTED_MANNER_RE.search(result[0]):
        return False
    tail = _DIAGRAM_ASIDE_RE.sub("", text[result.end():]).strip()
    if result.lastgroup == "named":
        # "between them" can precede the verb or follow a manner adverb.
        # Repeated relations and unknown complements cannot license a finding.
        parts: set[str] = set()
        while part := _PASSIVE_PART_RE.match(tail):
            if not part.lastgroup or part.lastgroup in parts:
                return False
            parts.add(part.lastgroup)
            tail = tail[part.end():].strip()
        if "verb" not in parts:
            return False
        tail = re.sub(rf"^{_PASSIVE_CONTEXT}\b|\s+{_PASSIVE_CONTEXT}\.?$", "", tail, flags=re.IGNORECASE)
    elif result.lastgroup == "active":
        tail = re.sub(r"#+", "#", _mark_ligands(tail, ligand_pattern))
        # "confirmed that X forms ..." and "were found to form ..." both
        # introduce a direct finding. The contact object must still be present.
        tail = re.sub(rf"^(?:{_EVIDENCE}\s+)?that\s+", "", tail, flags=re.IGNORECASE)
        if head := _AFFIRMATIVE_CLAUSE_RE.match(tail) or re.match(rf"^(?:#\s+)?to\s+{_BASE_VERB}\b", tail, re.IGNORECASE):
            tail = tail[head.end():].strip()
            if _CONTACT_RE.search(head[0]) and _complete_finding(tail):
                return True
        obj = _REVIEW_OBJECT_RE.match(tail)
        if not obj:
            return False
        tail = tail[obj.end():].strip()
        tail = re.sub(rf"^(?:{_REVIEW_PASSIVE_VERB}|(?:is|was)\s+(?=present\b|intact\b))", "", tail, flags=re.IGNORECASE)
    tail = re.sub(rf"^(?:{_REVIEW_MANNERS}|in\s+the\s+structure)\b", "", tail, flags=re.IGNORECASE)
    return _complete_finding(tail)


def _scope_text(text: str, pattern: re.Pattern[str] | None, entities: Sequence[Entity] = ()) -> str:
    """Use the same scope cues before splitting and when reading each resulting clause."""
    # Keep the inquiry barrier for incomplete or unknown complements.
    inquiry = _COMPLETED_INQUIRY_RE.search(text)
    if inquiry and _complete_finding(text[inquiry.end():]):
        text = text[:inquiry.start()] + " " * len(inquiry["query"]) + text[inquiry.end("query"):]
    if _EXCLUSIVE_WITH.search(text):
        # A contact with a named object is checkable. A condition such as "only with
        # added calcium" is not. This reading never changes the displayed wording.
        for e in reversed(entities):
            if not is_endpoint_modifier(text, e.start, e.end):
                text = text[:e.start] + "#" + text[e.end:]
        text = _EXPLICIT_OBJECT.sub(r"\g<head>only #", _mark_ligands(text, pattern))
    text = _unstick_ligand_tail_for_scope(text, pattern)
    text = _JOINED_NOTE_RE.sub(r"\g<0> ", text)
    return _AFFIRMATIVE_IDIOM_RE.sub(" ", _AFFINITY_ASIDE_RE.sub("", text))


def method_at_gap(page: str, offset: int) -> str | None:
    """Read a local NO + method phrase at a recorded PDF word gap."""
    match = _METHOD_EVIDENCE_RE.match(page, offset - 2)
    return match["token"] if match else None


def _method_evidence(text: str, split_methods: frozenset[str]) -> str | None:
    """A split NO and a method, or ambiguous pasted capitals, cannot support a finding."""
    for match in _METHOD_EVIDENCE_RE.finditer(text):
        token = match["token"]
        if token in {"NOE", "NOESY"}:
            continue
        if token in split_methods or (token.isupper() and not re.fullmatch(_ORDINARY_NO_WORD, token, re.IGNORECASE)):
            return token
    return None


def classify_sentence(
    sentence: Sentence, entities: Sequence[Entity], ligand_pattern: re.Pattern[str] | None = None,
    *, split_methods: frozenset[str] = frozenset(),
) -> Classification:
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
    if token := _method_evidence(sentence.text, split_methods):
        return Classification("other", (f"method qualifier '{token}' does not establish affirmative evidence",), asides)
    # "Was deemed insufficient" assesses the evidence. It neither defines a
    # contact nor permits recovery of a shorter affirmative clause.
    found = _hits(_UNESTABLISHED_RULES, sentence.text, sentence.hyphenated_text)
    if found:
        if (
            not sentence.complete or len(sentence.text) > MAX_SENTENCE_CHARS or sentence.text != sentence.hyphenated_text
            or "#" in sentence.text or any(e.is_mutation for e in entities)
        ):
            return Classification("other", tuple(found), asides)
        claim = _contact_beside_pending_subject(blanked, ligand_pattern)
        if not claim:
            return Classification("other", tuple(found), asides)
        # Cite the assessment of this contact, not the unrelated pending item.
        if local := _hits(_UNESTABLISHED_RULES, claim):
            return Classification("other", tuple(local), asides)
        if not _complete_contact_finding(claim, ligand_pattern):
            return Classification("other", tuple(found), asides)
        # Classify the entire local statement, including the reporting clause.
        # The displayed sentence, residue spans and measurements keep their original offsets.
        blanked = claim
        texts = [claim]
    glued = re.sub(r"[^a-z]", "", blanked.lower())
    found = _hits(_DEFINITION_RULES, *texts) or [f"glued words: '{w}'" for w in _GLUED_DEFINITION if w in glued]
    if found:
        return Classification("definition", tuple(found), asides)
    texts = [_scope_text(t, ligand_pattern) for t in texts]
    found = _negations(*(mask_adjacent_water_absence(t) for t in texts))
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
    # Retain the diagram noun so that only a complete figure aside can be
    # detached from the result. Keep qualifiers and adverse assessments.
    wording = _CONTACT_DIAGRAM_RE.sub("diagram", blanked)
    if wording != blanked:
        wording = re.sub(r"\bseparate\s+labels?\b", "labels", wording, flags=re.IGNORECASE)
    # In a passive finding the named pair can precede the result verb.
    marked, ligands = _review_references(wording, ligand_pattern)
    if review := _REVIEWED_CONTACT_RE.search(marked):
        wording = review.string
        result = _review_result(review)
        if result and not _review_pair_is_clear(result, entities, ligands):
            return Classification("other", ("review does not identify a unique contact pair",), asides)
        # Apply the same boundary to the result and its contact noun. In a
        # review of "the coordinates", coordinates is not a contact verb.
        if result and (follow := _FOLLOWUP_REVIEW_RE.search(wording, result.end())):
            wording = wording[:follow.start()]
        if result and not _review_finding(wording, result, ligand_pattern):
            return Classification("other", ("review does not establish the contact",), asides)
        # Only an anaphoric result needs the contact noun from the inquiry.
        if not result or _CONTACT_RE.search(wording, result.start()):
            wording = _REVIEWED_CONTACT_RE.sub(" ", wording)
    m = _CONTACT_RE.search(wording)
    if m is None:
        if review:
            return Classification("other", ("investigation without a finding",), asides)
        if wording != blanked:
            return Classification("other", ("contact wording describes the diagram",), asides)
        return Classification("other", ("no contact or distance is stated",), asides)
    return Classification("claim", (f"contact wording: '{m[0]}'", *(["length unit present"] if has_length_sign(blanked) else [])), asides)


_CLAUSE_BREAK_RE = re.compile(
    r";|(?:,\s*|\s+)(?:whereas|while|but|yet)\s+|,\s+(?!as\s+(?:confirmed|shown|demonstrated)\b)(?:and\s+)?", re.IGNORECASE,
)
_AND_RE = re.compile(r"\s+and\s+", re.IGNORECASE)
_SHARED_SCOPE_RE = re.compile(
    r"\b(?:that|which|where|when|whenever|though|unless|because|since|whether|neither|nor|none|either"
    r"|evidence|former|latter|above|same(?!\s+(?:complex|structure)\b)|conditions?|pH|temperatures?|pressure"
    r"|(?:this|these|both|such|those|first|second|previous)\s+(?:[\w-]+\s+){0,2}(?:interactions?|contacts?|bonds?|bridges?)"
    rf"|variants?|isoforms?|constructs?|wild{_HYPHEN}type|WT|unliganded|unbound|DFG{_HYPHEN}(?:in|out)"
    r"|states?|conformations?|[a-z]{3}\d{1,4}[a-z]{3}|[1-9](?!\d{3}\b)[a-z0-9]{3})\b",
    re.IGNORECASE,
)
# A locative phrase belongs to the contact. Other adjuncts can restrict the experiment
# or the state and must not be lost with the other clause.
_LOCATION_RE = re.compile(
    rf"\s+(?:(?:the|a|an|its)\s+)?(?:(?:[\w#]+{_SITE_GAP}?)?binding{_SITE_GAP}?|[\w#]+{_SITE_GAP})?"
    rf"(?:{_SITE_NOUN}|same\s+(?:complex|structure))\b", re.IGNORECASE,
)
_SPATIAL_PHRASE = (
    rf"\b(?:in|at|on|inside|within|near){_LOCATION_RE.pattern}"
    r"(?:\s+(?:for|of|occupied\s+by)\s+(?:the\s+)?[\w#-]+)?"
)
_INTRO_LOCATION_RE = re.compile(rf"(?:^|\b(?:but|yet|and|while|whereas)\s+|;\s*){_SPATIAL_PHRASE}\s*,", re.IGNORECASE)
_LOCATION_INSERT_RE = re.compile(rf"(?<![\w-])(?:{_SPATIAL_PHRASE}),?\s+", re.IGNORECASE)


def without_locations(text: str) -> str:
    """Read a subject and its predicate across a site modifier. Never use for offsets."""
    return _LOCATION_INSERT_RE.sub("", text)


def _clause_cut(text: str) -> re.Match[str] | None:
    # In "In the pocket, X ..., but Y ..." only the second comma separates
    # assertions. Mask the first comma without changing any character positions.
    if "," in text:
        text = _INTRO_LOCATION_RE.sub(lambda m: m[0][:-1] + " ", text)
    cut = _CLAUSE_BREAK_RE.search(text) or _AND_RE.search(text)
    return cut if cut and not cut.re.search(text, cut.end()) else None


_ADJUNCT_RE = re.compile(r"\b(?:and|or|in|on|under|during|upon|after|before|depending|except|at|following|prior|once|exclusively|solely)\b", re.IGNORECASE)
_NEGATED_CLASH_RE = re.compile(r"\b(?:no|without(?:\s+(?:a|any))?)\s+(?:steric\s+)?clash(?:es)?\b", re.IGNORECASE)
# '#' stands for a recognised residue or ligand. Require a local subject and finite predicate
# on both sides. A bare "or form ...", a list of contacts or a relative clause cannot qualify.
_SUBJECT = r"(?:the\s?)?(?:bound\s+)?#(?:\s+in\s+question)?"
_BASE_VERB = rf"(?:(?:participate|engage)\s+in|{_CONTACT_VERB})"
_PRESENT_VERB = rf"(?:(?:participates|engages)\s+in|{_CONTACT_VERB}s|establishes)"
_MODIFIER = r"(?:(?:directly|also|still|indeed|additionally|clearly|consistently)\s+)?"
_BETWEEN = rf"between\s?{_SUBJECT}\s?and\s?{_SUBJECT}"
_PASSIVE_SUBJECT = rf"(?:an?|the)\s+{_CONTACT_WORD}\s+{_BETWEEN}\s+(?:is|was)"
_OBSERVED = rf"(?:observed|detected|found|present|seen|{_PASSIVE_PARTICIPLE})"
_PASSIVE_ACTION = rf"(?:is|are|was|were|(?:has|have|had)\s*been)\s*(?:(?:directly|also|still)\s*)?{_PASSIVE_PARTICIPLE}"
_RECIPIENT = rf"(?:with|to|from)\s*{_SUBJECT}"
_AGENT = rf"by\s*{_SUBJECT}"
# Both argument slots must be filled by the particular mentions under review.
# A lone "by" could instead describe occupancy or a different dependent clause.
_PASSIVE_PAIR = (
    rf"(?:\b{_CONTACT_WORD}|{_WATER_BRIDGE_WORD}|hydrogen[-\u2010-\u2015\u2212 ]?bond\w*|h[-\u2010-\u2015\u2212]?bond\w*)(?:\s*\([^()]*\))?\s*(?:{_RECIPIENT}\s*{_PASSIVE_ACTION}\s*{_AGENT}"
    rf"|{_PASSIVE_ACTION}\s*(?:{_AGENT}\s*(?:{_RECIPIENT}|and\s*{_SUBJECT})|{_RECIPIENT}\s*{_AGENT}))"
)
_PASSIVE_PAIR_RE = re.compile(
    rf"{_PASSIVE_PAIR}(?=\s*(?:$|[.,;:()\[\]]|\b(?:at|near|in|on|within|inside|while|whereas|but|yet)\b))",
    re.IGNORECASE,
)


def passive_contact_pair(text: str, first: tuple[int, int], second: tuple[int, int]) -> bool:
    """Test a passive relation with the two original spans in reading order."""
    if "by" not in text.lower():
        return False
    # The second name can still modify another noun, e.g. "by the ligand-bound
    # water molecule". Never manufacture a phrase boundary by truncating it.
    masked = text[:first[0]] + "#" + text[first[1]:second[0]] + "#" + text[second[1]:]
    return bool(_PASSIVE_PAIR_RE.search(without_locations(masked)))


_AFFIRMATIVE_CLAUSE_RE = re.compile(
    rf"{_SUBJECT}\s+(?:not\s+only\s+)?{_MODIFIER}"
    rf"(?:{_PRESENT_VERB}|{_BOND_ACTION}|(?:has|have|had)\s+{_PAST_PARTICIPLE}|(?:does|did)\s+{_BASE_VERB})\b"
    rf"|{_PASSIVE_SUBJECT}\s+(?:{_OBSERVED}|(?=at\b|\d))"
    rf"|(?:an?|the)\s+{_CONTACT_WORD}\s+(?:is|was)\s+{_OBSERVED}\s+{_BETWEEN}"
    rf"|(?:an?|the)\s+{_PASSIVE_PAIR}",
    re.IGNORECASE,
)
_CONTACT_OBJECT_RE = re.compile(rf"\s+(?:(?:an?|the)\s+)?{_CONTACT_WORD}\s+{_RECIPIENT}", re.IGNORECASE)
_FINDING_RESULT = rf"(?:{_OBSERVED}|confirmed|verified|established|demonstrated|validated|shown|corroborated|determined|identified)"
_FINDING_MODIFIERS = rf"(?:\s+{_FINDING_MODIFIER}){{0,3}}"
_FINDING_PASSIVE = rf"(?:is|was|remains?|ha[sd]{_FINDING_MODIFIERS}\s+been){_FINDING_MODIFIERS}\s+{_FINDING_RESULT}\b"
# A finding may introduce a that-clause or name the pair as its direct object.
_FINDING_LINK_RE = re.compile(
    rf"\b(?:{_FINDING_RESULT}|showed|report(?:s|ed)?|(?:show|confirm|observe|find|demonstrate|determine|detect|validate)s?|"
    rf"establish(?:es)?|(?:verif|identif)(?:y|ies)){_FINDING_MODIFIERS}\s+"
    rf"(?:that\s+|(?P<object>(?:an?|the)\s+{_CONTACT_WORD}\s+{_BETWEEN}))", re.IGNORECASE,
)
_REPORTED_PAIR_RE = re.compile(
    rf"(?:an?|the)\s+{_CONTACT_WORD}\s+(?:(?:{_FINDING_PASSIVE}|exists?)\s+{_BETWEEN}"
    rf"|{_BETWEEN}(?P<distance>.*?)\s+{_FINDING_PASSIVE})",
    re.IGNORECASE,
)
# Only the contact noun or the second named endpoint can carry this aside.
# The inner parentheses accommodate a quoted uncertainty, e.g. 3.3 (± 0.8) Å.
_CONTACT_PAREN_RE = re.compile(rf"(\b{_CONTACT_WORD}|#(?!.*#))\s*\(([^()]*(?:\([^()]*\)[^()]*)?)\)", re.IGNORECASE)
# A new noun phrase can still refer to the contact ("the measured spacing").
# Accept explicit crystal descriptors, study details and outcomes only. A
# chemical group, for example, could itself be one of the contact partners.
_PENDING_SUBJECT_RE = re.compile(
    r"(?!(?:it|its|their|this|these|those|such)\b)(?:(?:the|an?)\s+)?(?:[a-z]+[- ]){0,2}"
    r"(?:(?:crystal(?:lographic)?|lattice|point|space|symmetry|unit)[- ](?:group|system|form|class|cell|symmetry|size)"
    r"|[a-z]+[- ](?:date|schedule|timeline|protocol|dose|dosage|purity|yield|concentration|resolution|benefit|efficacy|toxicity)"
    r"|(?:study|trial|patient|sample|batch|event)[- ](?:size|count|number|rate|outcome|design|location)"
    r"|date of (?:publication|submission|acceptance|release))"
    rf"(?:\s?{_PENDING_CONFIRMATION}(?:\s?{_FINDING_ADVERB}|\s+by\s+(?:(?:X-ray|electron|neutron)\s+)?diffraction)?"
    rf"|\s?{_QUALIFIED_PASSIVE})\.?",
    re.IGNORECASE,
)


def _contact_beside_pending_subject(blanked: str, ligand_pattern: re.Pattern[str] | None) -> str | None:
    """Limit the pending cue to a separate subject, without discarding the contact's qualifiers."""
    cut = _clause_cut(blanked)
    if not cut or not (_ASSERTION_BREAK_RE.fullmatch(cut[0]) or cut[0].lower() == ", and "):
        return None
    claim, pending = blanked[:cut.start()].strip(), blanked[cut.end():].strip()
    if "#" not in claim:
        claim, pending = pending, claim
    # A bare pronoun, a possible reference to the finding, a second endpoint
    # or a quantity on the pending side cannot safely be detached.
    if not _PENDING_SUBJECT_RE.fullmatch(pending) or mentions_contact(pending) or _SHARED_SCOPE_RE.search(pending):
        return None
    if ligand_pattern and ligand_pattern.search(pending):
        return None
    return claim


def _complete_contact_finding(claim: str, ligand_pattern: re.Pattern[str] | None) -> bool:
    # Inspect the relation inside a reporting complement, but keep its prefix
    # for the normal uncertainty, negation and evidence rules.
    marked = _mark_ligands(re.sub(r"#+", "#", claim), ligand_pattern)
    if marked.count("#") != 2:
        return False
    # A quoted distance can interrupt the contact noun and its predicate or
    # object. Skip only a complete measurement in this local grammar view.
    if aside := _CONTACT_PAREN_RE.search(marked):
        value = re.sub(rf"^{_APPROX}\s*", "", aside[2].strip(), flags=re.IGNORECASE)
        measurements = extract_quantities(value, ()).measurements
        if len(measurements) != 1 or measurements[0].raw != value:
            return False
        marked = marked[:aside.end(1)] + marked[aside.end():]
    # The caller has checked the complete clause for limiting language. Only
    # the grammar view needs the bare predicate, including across a lost gap.
    modifiers = _CONFIRMATION_MODIFIERS
    marked = re.sub(rf"\b{_CONFIRMATION_PERFECT}\s?(?={modifiers}confirmed)", r"\g<have> been ", marked, flags=re.IGNORECASE)
    marked = re.sub(rf"\b({_CONFIRMATION_LEAD})(?={modifiers}(?:been\s+)?confirmed\b)", r"\1 ", marked, flags=re.IGNORECASE)
    marked = re.sub(
        rf"\b{modifiers}((?:been\s+)?confirmed)(?:\s?{_CONFIRMATION_MODIFIER}){{0,2}}\b",
        r"\1", marked, flags=re.IGNORECASE,
    )
    relation = marked
    if link := _FINDING_LINK_RE.search(marked):
        prefix = marked[:link.start()]
        if not prefix or _SHARED_SCOPE_RE.search(prefix) or re.search(r"\b(?:will|shall|to)\b", prefix, re.IGNORECASE):
            return False
        relation = marked[link.end():]
        if link["object"]:
            return _complete_finding(relation)
    if _SHARED_SCOPE_RE.search(relation):
        return False
    pair = _REPORTED_PAIR_RE.match(relation)
    if pair and _complete_finding(pair["distance"] or "") and _complete_finding(relation[pair.end():]):
        return True
    head = _AFFIRMATIVE_CLAUSE_RE.match(relation)
    if not head:
        return False
    # A passive pair already contains both names. An active verb still
    # requires its own explicit object before the optional distance.
    if head[0].count("#") == 1:
        head = _CONTACT_OBJECT_RE.match(relation, head.end())
    return bool(head and _complete_finding(relation[head.end():]))


_NEGATIVE_CLAUSE_RE = re.compile(
    rf"(?:although\s+)?{_SUBJECT}\s+{_MODIFIER}(?:(?:{_AUX_NOT}|{_CONTRACTION}|fail(?:s|ed)\s+to|(?:is|was)\s+unable\s+to)\s*{_MODIFIER}{_BASE_VERB}"
    rf"|(?:has\s+)?never\s+(?:{_PRESENT_VERB}|formed|made)|lacks|lacked|lost|{_NEGATED_CONTACT}|(?:forms|makes|shows|has)\s+no"
    r"|(?:is|was)\s+not\s+(?:(?:involved|engaged)\s+in|forming|making))\b"
    rf"|{_PASSIVE_SUBJECT}\s+(?:not\s+{_OBSERVED}|absent|lost)\b"
    rf"|despite\s+(?:the\s+)?(?:lack|absence)\s+of\s+(?:an?\s+)?{_CONTACT_WORD}\b"
    rf"|no\s+{_CONTACT_WORD}\s+(?:was|is)\s+{_OBSERVED}\b",
    re.IGNORECASE,
)


def split_negated_clauses(
    sentence: Sentence, entities: Sequence[Entity], ligand_pattern: re.Pattern[str] | None = None,
    named_ligands: Mapping[str, set[str]] | None = None,
) -> tuple[Sentence, Sentence] | None:
    """Recover two independent statements only when the scope of the negation is unambiguous."""
    text = sentence.text
    if not sentence.complete or len(text) > MAX_SENTENCE_CHARS:
        return None
    # A bare "and" may introduce another statement, but also occurs inside a residue pair.
    # Prefer punctuation or an explicit contrast, then check for additional predicates below.
    cut = _clause_cut(text)
    if not cut:
        return None
    if _CJK_RE.search(text) or text.rstrip("\"'”’)").endswith("?") or any(e.is_mutation for e in entities):
        return None
    # A dispute or a condition can govern both clauses. A line-break hyphen must not
    # hide that evidence when we re-read the two clauses independently.
    for reading in dict.fromkeys((text, sentence.hyphenated_text)):
        if _TEMPERATURE_RE.search(reading) or _SHARED_SCOPE_RE.search(reading):
            return None
        scoped = _scope_text(reading, ligand_pattern, entities if reading == text else ())
        unhedged = re.sub(rf"\b{_AUX}\s+not(?=\s+{_BASE_VERB}\b)", "not", scoped, flags=re.IGNORECASE)
        if _hits(_OTHER_RULES, unhedged):
            return None

    def clause(start: int, end: int) -> tuple[str, str, set[str]]:
        raw = masked = text[start:end]
        keys = set()
        for e in reversed(entities):
            if start <= e.start < end:
                keys.add(e.key.split(":")[-1])  # A:Met769 and Met769 may be the same residue
                masked = masked[:e.start - start] + "#" + masked[e.end - start:]
        return raw.strip(), _mark_ligands(masked, ligand_pattern).strip(), keys

    left, right = clause(0, cut.start()), clause(cut.end(), len(text))
    if any(raw.count("(") != raw.count(")") or raw.count("[") != raw.count("]") for raw in (left[0], right[0])):
        return None
    if not left[2].isdisjoint(right[2]):
        return None

    # Ellipsis is safe only for two explicitly named, distinct ligands. Never
    # detach "but not with the ligand" or an alias of the first partner.
    distinct_object = False
    if named_ligands and ligand_pattern and not right[2] and re.fullmatch(r"(?:not (?:with )?#|# does not|not with water)\.?", right[1], re.IGNORECASE):
        asserted = ligand_mentions(left[0], ligand_pattern)
        denied = ligand_mentions(right[0], ligand_pattern)
        if len(asserted) == 1 and is_contact_object(left[0], asserted[0].start()):
            first = named_ligands.get(asserted[0][0].lower())
            second = named_ligands.get(denied[0][0].lower()) if len(denied) == 1 else None
            distinct_object = bool(first and (right[1].lower().rstrip(".") == "not with water" or (second and first.isdisjoint(second))))

    def polarity(raw: str, masked: str, keys: set[str]) -> str | None:
        if not keys:
            if distinct_object and raw == right[0]:
                return "negative"
            if _NEGATED_CLASH_RE.search(raw) and not mentions_contact(raw) and not has_length_sign(raw) and not _negations(_NEGATED_CLASH_RE.sub("", raw)):
                return "negative"
            return None
        if not mentions_contact(raw):
            return None
        masked = without_locations(masked)
        negative = _NEGATIVE_CLAUSE_RE.match(masked)
        head = negative or _AFFIRMATIVE_CLAUSE_RE.match(masked)
        if not head or _qualified_tail(masked, head.end()):
            return None
        # Another denial after the predicate may refer back to the other clause, even
        # with no conjunction ("lacks a water bridge — the hydrogen bond is absent").
        if negative and _negations(masked[head.end():]):
            return None
        return "negative" if negative else "positive"

    if {polarity(*left), polarity(*right)} != {"positive", "negative"}:
        return None
    # Keep the alternative PDF reading for the normal classifier. A line break within
    # "hydro-gen" does not change which clause owns the word or its local offsets.
    variants = [left[0], right[0]]
    if sentence.hyphenated_text != text:
        alt = _clause_cut(sentence.hyphenated_text)
        if not alt:
            return None
        variants = [sentence.hyphenated_text[:alt.start()], sentence.hyphenated_text[alt.end():]]
    return (
        replace(sentence, text=left[0], hyphenated_text=variants[0].strip()),
        replace(sentence, text=right[0], hyphenated_text=variants[1].strip()),
    )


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
_LENGTH_START_RE = re.compile(
    rf"\s*{_APPROX}?\s*{_PLAIN_NUM_RE.pattern}(?:{_ERROR_GAP_RE.pattern}{_PLAIN_NUM_RE.pattern}\)?)?", re.IGNORECASE,
)
_LENGTH_MOD_BLOCKED = (
    r"(?:and|or|but|with|at|by|in|on|of|for|from|to|between|through|via|near|as|than"
    r"|which|that|who|where|when|while|whereas|is|are|was|were|be|been|has|have|had"
    r"|also|still|nearby|present|bound|interven\w*|other|another|third|each|both"
    r"|it|them|this|these|those|their|its"
    r"|waters?|solvents?|molecules?|residues?|ligands?|ions?|metals?|cofactors?"
    r"|substrates?|inhibitors?|proteins?|peptides?|partners?)\b"
)
_LENGTH_MOD_WORD = (
    r"(?:(?:donor|acceptor)\s+to\s+(?:acceptor|donor)"
    rf"|(?!{_LENGTH_MOD_BLOCKED})"
    r"(?![a-z\u2010-\u2015\u2212\u00b7\u2022\u2026.-]*\b(?:water|solvent|bridg|mediat|ligand|residue|molecule|cofactor|inhibitor|substrate|partner))"
    r"[a-z]+(?:(?:[-\u2010-\u2015\u2212\u00b7\u2022\u2026]+|\.{2,3})[a-z]+)*)"
)
# Require a value and unit. In "with water at an observed distance",
# "observed" modifies the distance, not the state of the water.
_PAIR_LENGTH_RE = re.compile(
    rf"\s+(?:with|at)\s+(?:(?:an?|the)\s+)?(?:{_LENGTH_MOD_WORD}\s+){{0,5}}"
    rf"(?:length|distance|separation)\s+of\b{_LENGTH_START_RE.pattern}{_UNIT_RE.pattern}",
    re.IGNORECASE,
)
_PRE_ARGUMENT_LENGTH_RE = re.compile(
    rf"(?<!\S)(?:at\s+)?{_LENGTH_START_RE.pattern}{_UNIT_RE.pattern}(?=\s+(?:{_CONTACT_WORD}|with|to|from)\b)", re.IGNORECASE,
)


def _qualified_tail(text: str, start: int) -> bool:
    """An 'at' followed by a number is local only if it actually introduces a length."""
    for m in _ADJUNCT_RE.finditer(text, start):
        prep = m[0].lower()
        if prep in {"in", "on", "at"} and _LOCATION_RE.match(text, m.end()):
            continue
        if prep == "at" and (number := _LENGTH_START_RE.match(text, m.end())) and _UNIT_RE.match(text, number.end()):
            continue
        return True
    return False


_RANGE_GAP_RE = re.compile(rf"\s*(?:[-\u2010-\u2015\u2212~∼]|\b(?:to|through)\b)\s*{_APPROX}?\s*", re.IGNORECASE)
_LIST_GAP_RE = re.compile(rf"\s*(?:,\s*(?:and|or)\b|,|&|\b(?:and|or)\b)\s*{_APPROX}?\s*", re.IGNORECASE)
_BETWEEN_RE = re.compile(rf"\bbetween\s*{_APPROX}?\s*$", re.IGNORECASE)

# Numbers that are recognised by what surrounds them. No pattern may swallow a number that carries a decimal or a unit.
_INT = r"\d{1,4}(?![\d]|[.,·]\d|\s*[-\u2010]?\s*(?:Å|[˚°º∘]\s?A|[Aa]ngstr|nm\b|pm\b|Ã|â))"
_REFERENCE_RES = [
    ("water identifier", re.compile(rf"{_WATER_NAME}{_WATER_ID}", re.IGNORECASE)),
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
_AFTER_OK_RE = re.compile(
    r"\s*(?:$|[),.;:\[\]]|\((?!\s*[±+])|(?:is|was)\s+(?:notable|noteworthy)\.?$"
    rf"|\bat(?={_LOCATION_RE.pattern})"
    r"|\b(?:from|between|away|apart|long|and|or|to|in|for|with|while|whereas|although|though|despite|as|on|across|near|via|through|but)\b)", re.IGNORECASE,
)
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
    # Only a terminal, number-free aside can be ignored. The verb "change" would
    # otherwise turn the preceding interatomic distance into a change in length.
    text = _AFFINITY_ASIDE_RE.sub("", text)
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
