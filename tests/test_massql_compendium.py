"""The MassQL Compendium queries the search offers (bin/update_massql_compendium.py)."""
import importlib.util
import io
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
spec = importlib.util.spec_from_file_location("update_massql_compendium", ROOT / "bin" / "update_massql_compendium.py")
upd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(upd)

MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"


def xlsx(sheet_rows, shared):
    """A workbook of one sheet, its cells given as XML (`<c ...>...</c>`)."""
    rows = "".join(f'<row r="{i}">{"".join(cells)}</row>' for i, cells in enumerate(sheet_rows, 1))
    files = {
        "xl/workbook.xml": f'<workbook xmlns="{MAIN}" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
                           '<sheets><sheet name="Form Responses 1" sheetId="1" r:id="rId1"/></sheets></workbook>',
        "xl/_rels/workbook.xml.rels": '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                                      '<Relationship Id="rId1" Target="worksheets/sheet1.xml"/></Relationships>',
        "xl/worksheets/sheet1.xml": f'<worksheet xmlns="{MAIN}"><sheetData>{rows}</sheetData></worksheet>',
        "xl/sharedStrings.xml": f'<sst xmlns="{MAIN}">{"".join(shared)}</sst>',
    }
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as z:
        for name, text in files.items():
            z.writestr(name, text)
    return buf.getvalue()


def test_the_workbook_is_read_by_its_header():
    shared = ["<si><t>Query Description</t></si>", "<si><t>MassQL Query</t></si>", "<si><t>Your name</t></si>",
              # a rich-text cell: its runs, as one text
              "<si><r><t>Phospho</t></r><r><rPr><b/></rPr><t xml:space=\"preserve\">choline </t></r></si>",
              "<si><t>QUERY scaninfo(MS2DATA) WHERE MS2PROD=184.07</t></si>"]
    data = xlsx([
        ['<c r="A1" t="s"><v>0</v></c>', '<c r="B1" t="s"><v>1</v></c>', '<c r="D1" t="s"><v>2</v></c>'],
        ['<c r="A2" t="s"><v>3</v></c>', '<c r="B2" t="s"><v>4</v></c>', '<c r="D2" t="inlineStr"><is><t>A. Author</t></is></c>'],
        ['<c r="B3"><v>12.5</v></c>'],  # a number, and cells left empty
    ], shared)
    assert upd.read_xlsx(data) == [
        {"Query Description": "Phosphocholine ", "MassQL Query": "QUERY scaninfo(MS2DATA) WHERE MS2PROD=184.07", "Your name": "A. Author"},
        {"Query Description": None, "MassQL Query": "12.5", "Your name": None},
    ]
    assert upd.column_index("A7") == 0 and upd.column_index("AA3") == 26


def test_rules_and_what_is_left_out():
    q = "# a comment\nQUERY scaninfo(MS2DATA) WHERE\n  MS2PROD=396.32:TOLERANCEMZ=0.1 AND\n MS2PROD=253.19\n|||\nQUERY scaninfo(MS2DATA) WHERE MS2NL=163.06 |||"
    assert upd.rules_of(q) == ["QUERY scaninfo(MS2DATA) WHERE MS2PROD=396.32:TOLERANCEMZ=0.1 AND MS2PROD=253.19",
                               "QUERY scaninfo(MS2DATA) WHERE MS2NL=163.06"]
    ms2 = [
        "QUERY scaninfo(MS2DATA) WHERE MS2PREC=X AND MS2PROD=X-18.01:TOLERANCEPPM=10:INTENSITYPERCENT=5:EXCLUDED",
        "QUERY scaninfo(MS2DATA) WHERE MS2PROD=formula(O3S):TOLERANCEPPM=10 AND RTMIN=1 AND POLARITY=Negative AND X=range(min=100, max=200)",
        "QUERY scaninfo(MS2DATA) WHERE MS2PROD=184.07:INTENSITYMATCH=Y:INTENSITYMATCHREFERENCE AND MS2PROD=125.0:INTENSITYMATCH=Y*0.5:CARDINALITY=range(min=1,max=2)",
        "QUERY scansum(MS2DATA) WHERE MS2PROD=184.07",  # FASST2 decides about aggregates
        "QUERY scaninfo(MS2DATA) FILTER MS2PROD=184.07",
    ]
    for rule in ms2:
        assert upd.left_out_because([rule]) is None, rule
    assert upd.left_out_because(["QUERY scaninfo(MS2DATA) WHERE MS1MZ=X:INTENSITYMATCH=Y AND MS2PREC=X"]) == "MS1 data or conditions"
    assert upd.left_out_because(["QUERY scaninfo(MS1DATA) WHERE MS1MZ=500.1"]) == "MS1 data or conditions"
    assert upd.left_out_because(["QUERY MS1DATA WHERE MS1MZ=500.1"]) == "MS1 data or conditions"
    assert upd.left_out_because(["QUERY scaninfo(MS2DATA) WHERE MS2PROD=184.07 AND MOBILITY=range(min=1,max=2)"]) == "ion mobility"
    # a query is left out whole when one of its rules is
    assert upd.left_out_because([ms2[0], "QUERY scaninfo(MS1DATA) WHERE MS1MZ=500.1"]) == "MS1 data or conditions"


def test_names():
    assert upd.short_name("Bromine containing (ML-generated using ChemEcho) [ionization mode: negative]") == "Bromine containing (negative mode)"
    assert upd.short_name("Sulfonic acid functional group ('O=S(=O)(O)*1') (ML-generated using ChemEcho) [ionization mode: Positive]") == \
        "Sulfonic acid functional group (positive mode)"
    assert upd.short_name("Amino acid glycosides from NP-Classifier (Note: most molecules have 2 rules) [ionization mode: negative]") == \
        "Amino acid glycosides from NP-Classifier (negative mode)"
    assert upd.short_name("  Glycoalkaloids \n") == "Glycoalkaloids"
    assert upd.short_name("O-pentoglycosides (arabinose, rhamnose)") == "O-pentoglycosides (arabinose, rhamnose)"


class Fasst2Stub:
    """Refuses the rules with MS2NL, as FASST2 does for now."""

    def __init__(self):
        self.asked = []

    def refusal(self, rule):
        self.asked.append(rule)
        return "MS2NL (neutral-loss) conditions are not enabled on this server yet" if "MS2NL" in rule else None


def test_the_compendium_file():
    row = lambda d, q, by="A": {"Query Description": d, "MassQL Query": q, "Your name": by,
                                "Link to Example Analysis (Optional)": "", "Representative SMILES": "CCO"}
    rows = [
        row("Steranes (ML-generated using ChemEcho) [ionization mode: positive]", "QUERY scaninfo(MS2DATA) WHERE MS2PROD=217.19"),
        row("Steranes (ML-generated using ChemEcho) [ionization mode: positive]", "QUERY scaninfo(MS2DATA) WHERE MS2PROD=217.19"),  # again
        row("Steranes (other rules) [ionization mode: positive]", "QUERY scaninfo(MS2DATA) WHERE MS2PROD=218.2"),
        row("Hexoses", "QUERY scaninfo(MS2DATA) WHERE MS2NL=162.05 ||| QUERY scaninfo(MS2DATA) WHERE MS2NL=180.06 ||| QUERY scaninfo(MS2DATA) WHERE MS2PROD=1"),
        row("Glycoalkaloids", "QUERY scaninfo(MS2DATA) WHERE MS2PROD=396.32 ||| QUERY scaninfo(MS2DATA) WHERE MS2PROD=273.22"),
        row("Lipids by MS1", "QUERY scaninfo(MS1DATA) WHERE MS1MZ=500.1"),
        row("", "QUERY scaninfo(MS2DATA) WHERE MS2PROD=1"),  # no description: no entry
    ]
    fasst2 = Fasst2Stub()
    queries, left_out = upd.compendium(rows, fasst2, log=lambda *_: None)
    assert [q["name"] for q in queries] == ["Steranes (positive mode)", "Steranes (positive mode) 2", "Hexoses", "Glycoalkaloids"]
    assert left_out == [{"description": "Lipids by MS1", "by": "A", "why": "MS1 data or conditions"}]
    hexoses, glyco = queries[2], queries[3]
    assert (hexoses["fasst2"], hexoses["refused_kind"], hexoses["rules"]) == ("refused", "with neutral losses (MS2NL)", 3)
    assert hexoses["refused"].startswith("rule 1 of 3: MS2NL")
    assert glyco == {"name": "Glycoalkaloids", "description": "Glycoalkaloids", "by": "A", "rules": 2, "fasst2": "runs",
                     "query": "QUERY scaninfo(MS2DATA) WHERE MS2PROD=396.32\n|||\nQUERY scaninfo(MS2DATA) WHERE MS2PROD=273.22",
                     "example": None, "smiles": "CCO"}
    # FASST2 is asked once per rule, up to the first it refuses
    assert len(fasst2.asked) == 2 + 1 + 2
    # without FASST2, every query of MS2 scans is offered
    queries, _ = upd.compendium(rows, None, log=lambda *_: None)
    assert {q["fasst2"] for q in queries} == {"unchecked"}


def test_why_fasst2_refuses():
    # FASST2's own words (2026-12)
    said = {
        "MS2NL (neutral-loss) conditions are not enabled on this server yet; use MS2PROD / MS2PREC, or `fasst massql` on an index":
            "with neutral losses (MS2NL)",
        "the query has no selective condition (a numeric MS2PROD or MS2NL without EXCLUDED with windows of at most 10 Da in total, "
        "or MS2PREC windows of at most 2 Da), so it would read every spectrum of the index": "without a selective condition",
        "query function scansum(MS2DATA) is not supported on this index; use scaninfo(MS2DATA) (one row per matching scan)":
            "with an aggregate function",
        "syntax error at line 1": "in syntax FASST2 does not read",
        "something new": "for another reason",
    }
    for reason, kind in said.items():
        assert upd.refusal_kind(reason) == kind, reason
