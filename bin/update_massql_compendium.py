#!/usr/bin/env python3
"""
update_massql_compendium.py

Writes static/massql_compendium.json: the MassQL Compendium queries the search
pages offer next to their MassQL field.

The MassQL Compendium is the community's collection of MassQL queries that
GNPS2's MassQL dashboard shows: a workbook in Wang-Bioinformatics-Lab/MassQL_Dashboard
(assets/compendium.xlsx). StructureMASST searches public MS2 scans with FASST2, so
it takes the queries that use MS2 scans only - MS2PROD, MS2NL and MS2PREC
conditions, the precursor m/z (MS2PREC) being the one MS1 value - and leaves out
those with MS1 data or conditions (MS1DATA, MS1MZ) or ion mobility. A query of
several rules (joined by |||: MassQL merges what each finds) is taken or left out
whole.

FASST2 is asked whether it runs each rule: its stream endpoint answers a rule it
refuses (422, with its reason) before any row, and the request is closed as soon
as it accepts one, which stops that search. A query with a rule FASST2 refuses
stays in the file with FASST2's reason, and the pages do not offer it. Run this
again when the compendium changes, or when FASST2 runs more (it refuses
neutral-loss conditions for now).

Usage:
    python bin/update_massql_compendium.py [--ref <commit or branch>] [--no-fasst2]
        [--fasst2 https://fasst2.gnps2.org] [--library metabolomicspanrepo_index]
        [--output static/massql_compendium.json]
"""
import argparse
import datetime
import io
import json
import re
import sys
import time
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import requests

REPOSITORY = "Wang-Bioinformatics-Lab/MassQL_Dashboard"
WORKBOOK = "assets/compendium.xlsx"
HEADERS = {"User-Agent": "StructureMASST-compendium-update/1.0"}
# FASST2's rate limit for MassQL requests: 10 a minute
PAUSE = 6.5

MS2_CONDITIONS = {"MS2PROD", "MS2NL", "MS2PREC"}
# attributes of the MS2 scan itself
SCAN_CONDITIONS = {"RTMIN", "RTMAX", "SCANMIN", "SCANMAX", "CHARGE", "POLARITY"}
QUALIFIERS = {"TOLERANCEMZ", "TOLERANCEPPM", "INTENSITYPERCENT", "INTENSITYTICPERCENT", "INTENSITYVALUE",
              "INTENSITYMATCH", "INTENSITYMATCHPERCENT", "INTENSITYMATCHREFERENCE", "EXCLUDED", "MASSDEFECT",
              "CARDINALITY", "MIN", "MAX"}
NAMED = re.compile(r"\b([A-Za-z][A-Za-z0-9_]*)\s*=")
SELECTS = re.compile(r"\bQUERY\s+(?:\w+\s*\(\s*(\w+)\s*\)|(\w+))", re.I)
VARIABLE = re.compile(r"^[A-Z]$")

NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
      "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
      "rel": "http://schemas.openxmlformats.org/package/2006/relationships"}


# ---- the workbook ----------------------------------------------------------

def column_index(ref):
    """0 for A1, 1 for B7, 26 for AA3."""
    n = 0
    for ch in re.match(r"[A-Z]+", ref).group(0):
        n = n * 26 + ord(ch) - 64
    return n - 1


def read_xlsx(data):
    """The first sheet of an .xlsx file as dicts keyed by its first row."""
    z = zipfile.ZipFile(io.BytesIO(data))
    book = ET.fromstring(z.read("xl/workbook.xml"))
    first = book.find("m:sheets/m:sheet", NS)
    rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
    target = next(r.get("Target") for r in rels.findall("rel:Relationship", NS)
                  if r.get("Id") == first.get(f"{{{NS['r']}}}id"))
    sheet_path = target.lstrip("/") if target.startswith("/") else "xl/" + target
    shared = []
    if "xl/sharedStrings.xml" in z.namelist():
        for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("m:si", NS):
            shared.append("".join(t.text or "" for t in si.iter(f"{{{NS['m']}}}t")))
    rows = []
    for row in ET.fromstring(z.read(sheet_path)).iter(f"{{{NS['m']}}}row"):
        cells = {}
        for c in row.findall("m:c", NS):
            kind, v = c.get("t"), c.find("m:v", NS)
            if kind == "s" and v is not None:
                value = shared[int(v.text)]
            elif kind == "inlineStr":
                value = "".join(t.text or "" for t in c.iter(f"{{{NS['m']}}}t"))
            else:
                value = v.text if v is not None else None
            cells[column_index(c.get("r"))] = value
        rows.append([cells.get(i) for i in range(max(cells, default=-1) + 1)])
    if not rows:
        return []
    header = [str(h).strip() if h is not None else "" for h in rows[0]]
    return [{h: (r[i] if i < len(r) else None) for i, h in enumerate(header) if h} for r in rows[1:]]


def fetch_workbook(ref=None):
    """The workbook at `ref` (default: the default branch), and the commit (sha,
    date) that last changed it."""
    params = {"path": WORKBOOK, "per_page": 1}
    if ref:
        params["sha"] = ref
    r = requests.get(f"https://api.github.com/repos/{REPOSITORY}/commits", params=params, headers=HEADERS, timeout=60)
    r.raise_for_status()
    commit = r.json()[0]
    sha, date = commit["sha"], commit["commit"]["committer"]["date"][:10]
    r = requests.get(f"https://raw.githubusercontent.com/{REPOSITORY}/{sha}/{WORKBOOK}", headers=HEADERS, timeout=120)
    r.raise_for_status()
    return r.content, sha, date


# ---- which queries ---------------------------------------------------------

def rules_of(query):
    """The rules of a query (MassQL merges what the queries ||| joins find), each
    on one line, without comment lines."""
    rules = []
    for part in str(query).split("|||"):
        lines = [l for l in part.splitlines() if not l.strip().startswith("#")]
        rule = " ".join(" ".join(lines).split())
        if rule:
            rules.append(rule)
    return rules


def left_out_because(rules):
    """Why a query is not one of MS2 scans only, or None if it is."""
    why = set()
    for rule in rules:
        if not re.match(r"QUERY\b", rule, re.I):
            why.add("not a MassQL query")
            continue
        for m in SELECTS.finditer(rule):
            data = (m.group(1) or m.group(2) or "").upper()
            if data != "MS2DATA":
                why.add("MS1 data or conditions" if data.startswith("MS1") else f"{data} data")
        for name in {n.upper() for n in NAMED.findall(rule)}:
            if name in MS2_CONDITIONS or name in SCAN_CONDITIONS or name in QUALIFIERS or VARIABLE.match(name):
                continue
            why.add("MS1 data or conditions" if name.startswith("MS1") else
                    "ion mobility" if name.startswith("MOBILITY") else f"{name} conditions")
    return "; ".join(sorted(why)) or None


def short_name(description):
    """A name for the query's results: the description, or for a ChemEcho query
    (described as '<class> (...) (ML-generated using ChemEcho) [ionization mode:
    <mode>]') its class and ionization mode."""
    d = " ".join(str(description).split())
    mode = re.search(r"\[ionization mode:\s*([A-Za-z]+)\s*\]", d, re.I)
    if mode:
        head = re.split(r"\s+[(\[]", d, maxsplit=1)[0].strip()
        return f"{head} ({mode.group(1).lower()} mode)"
    return d


def refusal_kind(reason):
    """Why FASST2 refuses a query, as the page counts it ("3 without a selective
    condition"). Its reason for a query without one names MS2NL too."""
    r = reason.upper()
    if "SELECTIVE" in r:
        return "without a selective condition"
    if "QUERY FUNCTION" in r or "AGGREGATE" in r:
        return "with an aggregate function"
    if "MS2NL" in r or "NEUTRAL" in r:
        return "with neutral losses (MS2NL)"
    if "SYNTAX" in r or "PARSE" in r:
        return "in syntax FASST2 does not read"
    return "for another reason"


# ---- FASST2 ------------------------------------------------------------------

class Fasst2:
    def __init__(self, url, library):
        self.url, self.library = url.rstrip("/"), library
        self.http = requests.Session()
        self.http.headers.update(HEADERS)
        self.last = 0.0

    def refusal(self, rule):
        """None if FASST2 runs the rule, else its reason."""
        for attempt in range(6):
            time.sleep(max(0.0, self.last + PAUSE - time.time()))
            self.last = time.time()
            try:
                with self.http.post(f"{self.url}/api/v2/massql/stream", stream=True, timeout=(15, 60),
                                    json={"library": self.library, "query": rule, "max_matches": 1}) as r:
                    if r.status_code == 200:
                        return None  # accepted: closing the request stops the search
                    if r.status_code in (429, 503):
                        time.sleep(float(r.headers.get("Retry-After") or 30))
                        continue
                    try:
                        said = r.json().get("error") or r.text
                    except ValueError:
                        said = r.text
                    return " ".join(str(said).split())[:600]
            except requests.RequestException as e:
                print(f"  FASST2 did not answer ({e}); asking again", file=sys.stderr)
                time.sleep(10 * (attempt + 1))
        raise SystemExit("FASST2 did not answer; nothing was written")


# ---- the file ----------------------------------------------------------------

def compendium(rows, fasst2=None, log=print):
    """The MS2 queries of the compendium's rows (each once, each name once) and
    those left out."""
    queries, left_out, seen, names = [], [], set(), set()
    for row in rows:
        description = " ".join(str(row.get("Query Description") or "").split())
        text = row.get("MassQL Query")
        if not description or not text:
            continue
        rules = rules_of(text)
        key = (description, tuple(rules))
        if key in seen:
            continue
        seen.add(key)
        by = " ".join(str(row.get("Your name") or "").split())
        why = left_out_because(rules)
        if why:
            left_out.append({"description": description, "by": by, "why": why})
            continue
        name, k = short_name(description), 1
        while (f"{name} {k}" if k > 1 else name) in names:
            k += 1
        name = f"{name} {k}" if k > 1 else name
        names.add(name)
        q = {"name": name, "description": description, "by": by,
             "query": "\n|||\n".join(rules), "rules": len(rules),
             "example": (str(row.get("Link to Example Analysis (Optional)") or "").strip() or None),
             "smiles": (str(row.get("Representative SMILES") or "").strip() or None),
             "fasst2": "unchecked"}
        if fasst2 is not None:
            q["fasst2"] = "runs"
            for i, rule in enumerate(rules, 1):
                reason = fasst2.refusal(rule)
                if reason is not None:
                    q.update({"fasst2": "refused", "refused": f"rule {i} of {len(rules)}: {reason}" if len(rules) > 1 else reason,
                              "refused_kind": refusal_kind(reason)})
                    break
            log(f"  {q['fasst2']:8s} {description[:90]}")
        queries.append(q)
    return queries, left_out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", help="the MassQL_Dashboard commit or branch to read (default: its default branch)")
    ap.add_argument("--fasst2", default="https://fasst2.gnps2.org")
    ap.add_argument("--library", default="metabolomicspanrepo_index")
    ap.add_argument("--no-fasst2", action="store_true", help="do not ask FASST2 (every query is offered)")
    ap.add_argument("--output", default=str(Path(__file__).resolve().parent.parent / "static" / "massql_compendium.json"))
    args = ap.parse_args()

    data, sha, date = fetch_workbook(args.ref)
    rows = read_xlsx(data)
    print(f"{REPOSITORY} {WORKBOOK} at {sha[:7]} ({date}): {len(rows)} rows")
    fasst2 = None if args.no_fasst2 else Fasst2(args.fasst2, args.library)
    queries, left_out = compendium(rows, fasst2)
    out = {
        "about": "MassQL Compendium queries that use MS2 scans only, written by bin/update_massql_compendium.py",
        "source": {"repository": REPOSITORY, "path": WORKBOOK, "commit": sha, "date": date,
                   "url": f"https://github.com/{REPOSITORY}/blob/{sha}/{WORKBOOK}"},
        "fasst2": None if fasst2 is None else {"url": args.fasst2, "library": args.library,
                                               "checked": datetime.date.today().isoformat()},
        "entries": len(queries) + len(left_out),
        "queries": queries,
        "left_out": left_out,
    }
    Path(args.output).write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    runs = sum(q["fasst2"] in ("runs", "unchecked") for q in queries)
    print(f"{len(queries)} MS2 queries ({runs} offered), {len(left_out)} left out -> {args.output}")


if __name__ == "__main__":
    main()
