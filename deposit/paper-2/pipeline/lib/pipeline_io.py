"""Shared readers for the Paper 2 pipeline.

Steps 01b and 02 each parsed these two files with their own copy of the logic. That was
fine while each produced one count, but steps 07 and 08 must join the SAME rows, and two
parsers that drift apart would silently change a bag count without failing anything. So
the parsing lives here once, and the tests exercise this module rather than the steps.

Dependency-free on purpose: this module is imported by code that runs with python3 -I.
"""
import csv, json, os


def _num(x):
    x = (x or "").strip()
    if x == "" or x.upper() in ("NAN", "NA", "INF", "-INF"):
        return None
    try:
        return float(x)
    except ValueError:
        return None


def _offsets(hdr, start):
    """Locate a strain block's five columns by NAME, never by assumed position."""
    out = {}
    for j in range(start, min(start + 6, len(hdr))):
        h = hdr[j].strip().lower()
        if h.startswith("% consumed std"):
            out["pct_std"] = j
        elif h.startswith("% consumed"):
            out["pct"] = j
        elif h.startswith("fc std"):
            out["fc_std"] = j
        elif h.startswith("fc "):
            out["fc"] = j
        elif h.startswith("p(fdr)"):
            out["fdr"] = j
    return out


def load_depletion(path, fdr_max, pct_min):
    """-> {(drug, strain_name): 0|1} under OUR declared depletion rule.

    The rule (FDR <= fdr_max AND at least pct_min per cent of the parent consumed) is
    ours, not the authors' published call, and every output that uses it says so.
    A cell whose FDR or per-cent value is missing yields NO entry, rather than a 0:
    an unmeasured pair is not a negative, and treating it as one would inflate the
    negative class by thousands of rows.
    """
    rows = list(csv.reader(open(path, newline="", encoding="utf-8-sig"), delimiter=";"))
    top, hdr, body = rows[0], rows[1], rows[2:]
    blocks = [(c.strip(), i) for i, c in enumerate(top) if c.strip()]
    strains = [b for b in blocks if not b[0].lower().startswith("control ph")]

    labels = {}
    for name, start in strains:
        o = _offsets(hdr, start)
        if "fdr" not in o or "pct" not in o:
            continue
        for r in body:
            if not r or not r[0].strip():
                continue
            if max(o.values()) >= len(r):
                continue
            fdr, pct = _num(r[o["fdr"]]), _num(r[o["pct"]])
            if fdr is None or pct is None:
                continue
            labels[(r[0].strip(), name)] = int(fdr <= fdr_max and pct >= pct_min)
    return labels


def norm(name):
    """Join key for a strain name. TableS3's header and the panel table disagree on
    whitespace ("Escherichia coli  K-12" has two spaces, "DSM 22520" has one inside the
    designator), so every join drops whitespace entirely and lowercases. Nothing else is
    normalised: a different designator is a different strain."""
    return "".join((name or "").split()).lower()


def load_strain_map(path, collapsed_designators=()):
    """-> ({norm(strain name): assembly accession}, [dropped strain names])

    Keys are norm()ed, because the caller joins against TableS3's own header text.

    collapsed_designators names strains that several panel entries resolve onto one
    assembly. They are DROPPED, not merged: identical bacterial input carrying different
    depletion labels is label noise of our own making, and silently merging it would be
    a leak nobody reading the paper could see.
    """
    with open(path) as fh:
        d = json.load(fh)

    entries = []
    for x in d["matched"] + d.get("species_fallback", []):
        if not x.get("accession"):
            continue
        label = " ".join(p for p in (x.get("genus"), x.get("species"), x.get("strain")) if p)
        entries.append((label, x["accession"], bool(x.get("substituted_strain"))))

    per_asm = {}
    for label, acc, _ in entries:
        per_asm.setdefault(acc, []).append(label)

    dropped, out, substituted = [], {}, {}
    wanted = {"".join(c.split()).lower() for c in collapsed_designators}
    for label, acc, subst in entries:
        designator = label.split()[-1] if label.split() else ""
        if len(per_asm.get(acc, [])) > 1 and norm(designator) in wanted:
            dropped.append(label)
            continue
        out[norm(label)] = acc
        if subst:
            substituted[norm(label)] = True
    return out, sorted(dropped)


def load_smiles(path):
    """-> {UPPERCASED drug name: SMILES}.

    Keys are uppercased because the deposit is not internally consistent: TableS2's
    MOLENAME and TableS3's row labels are upper case ("ARTEMISININ") while TableS13's
    column headers are title case ("Artemisinin"). Joining on the raw strings silently
    matched 271 of 271 drugs in the training step and 0 of 20 in the scoring step, which
    looked like a modelling result and was a string comparison.
    """
    out = {}
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh, delimiter=";"):
            name = (row.get("MOLENAME") or "").strip()
            smi = (row.get("SMILES") or row.get("smiles") or "").strip()
            if name and smi:
                out.setdefault(name.upper(), smi)
    return out
