"""WP2 adapted-M3 syntax-aware peptide-topology adapter (candidate) -- master-plan M3-1.

The ONLY permitted change is the atomtype field (column 2) inside the [ atoms ] section of the
UNIQUE peptide moleculetype: `Q5 -> Q4` and `TC5 -> SC4`, matched as WHOLE tokens (so `Q5p`,
`TC5v`, comments, macros, other columns and other sections are never touched). Both substitutions
are same-length, so byte columns of every other field are preserved exactly.

Fail-closed (STOP): more than one moleculetype (peptide not unique), a non-numeric/negative/non-finite
explicit mass, a macro-ized / preprocessor atom row, or a malformed atom row. A valid eighth-column
mass override is preserved byte-for-byte: native Martini virtual sites use it to state the dynamics mass
explicitly, so the adapter must not replace it with an atomtype default. The patch is idempotent
(re-running on adapted text changes nothing). Reads no science value; runs no GROMACS.
"""
from __future__ import annotations

import hashlib
import json
import math
import re

__all__ = ["AdapterError", "TYPE_SUBSTITUTIONS", "adapt_peptide_itp", "verify_only_types_changed"]

# same-length pairs: replacing in place preserves every downstream column position
TYPE_SUBSTITUTIONS = {"Q5": "Q4", "TC5": "SC4"}
_MIN_ATOM_COLUMNS = 7                        # nr type resnr residue atom cgnr charge [optional mass]
_SECTION_HEADER = re.compile(r"^\s*\[\s*(.+?)\s*\]\s*$")
_TOKEN = re.compile(r"\S+")


class AdapterError(Exception):
    """Fail-closed refusal while adapting a peptide topology."""


def _noncomment(line):
    return line.split(";", 1)[0]


def _replace_type_token_inplace(line, expected_old, new_type):
    """Replace the 2nd whitespace token (atomtype) of `line` with `new_type`, keeping the full line
    (whitespace + trailing comment) byte-identical elsewhere. Same length -> columns preserved."""
    if len(expected_old) != len(new_type):
        raise AdapterError(f"substitution_not_length_preserving:{expected_old}->{new_type}")
    content = _noncomment(line)
    spans = [(m.start(), m.end()) for m in _TOKEN.finditer(content)]
    if len(spans) < 2:
        raise AdapterError("atom_row_missing_type_token")
    start, end = spans[1]
    if content[start:end] != expected_old:
        raise AdapterError(f"type_token_mismatch:{content[start:end]!r}!={expected_old!r}")
    return line[:start] + new_type + line[end:]


def adapt_peptide_itp(itp_text):
    """Adapt the unique peptide moleculetype's [ atoms ] atomtypes. Returns
    {'adapted_text', 'receipt', 'n_changed', 'receipt_digest', 'idempotent'}."""
    if not isinstance(itp_text, str):
        raise AdapterError("itp_not_str")
    lines = itp_text.split("\n")
    section, moleculetype_count, row_ordinal = None, 0, 0
    out_lines, receipt = [], []
    for line in lines:
        header = _SECTION_HEADER.match(_noncomment(line))
        if header:
            section = header.group(1).strip().lower()
            if section == "moleculetype":
                moleculetype_count += 1
            out_lines.append(line)
            continue
        content = _noncomment(line).strip()
        if section == "atoms" and content:
            if content.startswith("#"):
                raise AdapterError("macro_or_preprocessor_in_atoms")
            tokens = content.split()
            if len(tokens) < _MIN_ATOM_COLUMNS:
                raise AdapterError(f"atom_row_too_few_columns:{len(tokens)}")
            if len(tokens) > _MIN_ATOM_COLUMNS + 1:
                raise AdapterError(f"atom_row_too_many_columns:{len(tokens)}")
            if len(tokens) == _MIN_ATOM_COLUMNS + 1:       # native Martini virtual sites use mass=0
                try:
                    mass = float(tokens[7])
                except ValueError as exc:
                    raise AdapterError(f"atom_row_mass_override_nonfloat:{tokens[7]!r}") from exc
                if not math.isfinite(mass) or mass < 0.0:
                    raise AdapterError(f"atom_row_mass_override_invalid:{tokens[7]!r}")
            row_ordinal += 1
            new_type = TYPE_SUBSTITUTIONS.get(tokens[1])
            if new_type is not None:
                out_lines.append(_replace_type_token_inplace(line, tokens[1], new_type))
                receipt.append({"row_ordinal": row_ordinal, "bead_name": tokens[4],
                                "from_type": tokens[1], "to_type": new_type})
            else:
                out_lines.append(line)
            continue
        out_lines.append(line)
    if moleculetype_count != 1:
        raise AdapterError(f"peptide_moleculetype_not_unique:{moleculetype_count}")
    adapted_text = "\n".join(out_lines)
    receipt_digest = hashlib.sha256(
        json.dumps(receipt, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                   allow_nan=False).encode("utf-8")).hexdigest()
    return {"adapted_text": adapted_text, "receipt": receipt, "n_changed": len(receipt),
            "receipt_digest": receipt_digest,
            "idempotent": adapt_peptide_itp(adapted_text)["n_changed"] == 0 if receipt else True}


def verify_only_types_changed(original, adapted):
    """Confirm original->adapted differs ONLY at the substituted atomtype tokens (defense-in-depth:
    every other byte must be identical). Returns the list of changed (line_index, old, new)."""
    o_lines, a_lines = original.split("\n"), adapted.split("\n")
    if len(o_lines) != len(a_lines):
        raise AdapterError("line_count_changed")
    changed = []
    for i, (ol, al) in enumerate(zip(o_lines, a_lines)):
        if ol == al:
            continue
        oc, ac = _noncomment(ol), _noncomment(al)
        o_spans = [(m.start(), m.end()) for m in _TOKEN.finditer(oc)]
        a_spans = [(m.start(), m.end()) for m in _TOKEN.finditer(ac)]
        if [s for s in o_spans] != [s for s in a_spans] or ol[len(oc):] != al[len(ac):]:
            raise AdapterError(f"non_type_bytes_changed:line{i}")
        diffs = [j for j, (os_, as_) in enumerate(zip(o_spans, a_spans)) if oc[os_[0]:os_[1]] != ac[as_[0]:as_[1]]]
        if diffs != [1]:                                    # only the 2nd token (atomtype) may differ
            raise AdapterError(f"changed_token_not_atomtype:line{i}:tokens{diffs}")
        s, e = o_spans[1]
        old, new = oc[s:e], ac[s:e]
        if TYPE_SUBSTITUTIONS.get(old) != new:
            raise AdapterError(f"unexpected_substitution:line{i}:{old}->{new}")
        changed.append((i, old, new))
    return changed
