"""Change the bead types Q5 to Q4 and TC5 to SC4 in the peptide topology."""
from __future__ import annotations

import hashlib
import json
import math
import re

__all__ = ["AdapterError", "TYPE_SUBSTITUTIONS", "adapt_peptide_itp", "verify_only_types_changed"]

TYPE_SUBSTITUTIONS = {"Q5": "Q4", "TC5": "SC4"}
_MIN_ATOM_COLUMNS = 7  # nr type resnr residue atom cgnr charge [optional mass]
_SECTION_HEADER = re.compile(r"^\s*\[\s*(.+?)\s*\]\s*$")
_TOKEN = re.compile(r"\S+")


class AdapterError(Exception):
    pass


def _noncomment(line):
    return line.split(";", 1)[0]


def _replace_type_token_inplace(line, expected_old, new_type):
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
    """Adapt the unique peptide moleculetype's [ atoms ] atomtypes."""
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
            if len(tokens) == _MIN_ATOM_COLUMNS + 1:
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
        if diffs != [1]:
            raise AdapterError(f"changed_token_not_atomtype:line{i}:tokens{diffs}")
        s, e = o_spans[1]
        old, new = oc[s:e], ac[s:e]
        if TYPE_SUBSTITUTIONS.get(old) != new:
            raise AdapterError(f"unexpected_substitution:line{i}:{old}->{new}")
        changed.append((i, old, new))
    return changed
