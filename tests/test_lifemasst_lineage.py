"""LifeMASST's Wikidata lineage, computed from simple QLever queries (external/LifeMASST/data/wd_lineage.py)."""
import importlib.util
import random
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
spec = importlib.util.spec_from_file_location("wd_lineage", ROOT / "external" / "LifeMASST" / "data" / "wd_lineage.py")
wl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(wl)


def lineage(items, links, ranked):
    """{rank: {(item, taxon)}} from wd_lineage.lineage."""
    child = np.array([c for c, _ in links], np.int64)
    parent = np.array([p for _, p in links], np.int64)
    found = wl.lineage(np.array(items, np.int64), child, parent,
                       {r: np.array(sorted(ids), np.int64) for r, ids in ranked.items()})
    return {r: set(zip(i.tolist(), t.tolist())) for r, (i, t) in found.items()}


def by_rule(items, links, ranked):
    """The old query's rule, literally: A of the rank with item ->* A and no C of the
    rank with item ->+ C ->+ A."""
    parents = {}
    for c, p in links:
        parents.setdefault(c, []).append(p)

    def above(x):
        seen, todo = set(), list(parents.get(x, []))
        while todo:
            y = todo.pop()
            if y not in seen:
                seen.add(y)
                todo.extend(parents.get(y, []))
        return seen

    out = {}
    for rank, ids in ranked.items():
        out[rank] = set()
        for i in set(items):
            up = above(i)
            hidden = set().union(*[above(c) for c in up & set(ids)])
            out[rank] |= {(i, a) for a in ((up | {i}) & set(ids)) - hidden}
    return out


def test_the_nearest_taxon_of_each_rank():
    # 1 species -> 2 genus -> 3 family -> 4 order; 5 a subgenus ranked genus, under 2
    links = [(1, 2), (2, 3), (3, 4), (5, 2)]
    ranked = {"species": {1}, "genus": {2, 5}, "family": {3}, "order": {4}}
    got = lineage([1, 2, 5], links, ranked)
    assert got["species"] == {(1, 1)}                      # a species is its own species
    assert got["genus"] == {(1, 2), (2, 2), (5, 5), (5, 2)}  # the item's own rank, and the next one up
    assert got["family"] == {(1, 3), (2, 3), (5, 3)}
    assert got == by_rule([1, 2, 5], links, ranked)


def test_a_path_with_a_taxon_of_the_rank_in_between_hides_the_one_above():
    # 1 has two parents: genus 2 (under genus 3) and 4, which leads straight to genus 3
    links = [(1, 2), (2, 3), (1, 4), (4, 3)]
    ranked = {"genus": {2, 3}}
    assert lineage([1], links, ranked)["genus"] == {(1, 2)}
    # two parents in two genera, neither above the other: both
    links = [(1, 2), (1, 4), (4, 5)]
    assert lineage([1], links, {"genus": {2, 5}})["genus"] == {(1, 2), (1, 5)}


def test_a_taxon_in_a_cycle_does_not_count_but_hides_what_is_above_it():
    # 1 -> 2 <-> 3 -> 4; 2 and 4 are genera; 2 lies strictly between itself and itself
    links = [(1, 2), (2, 3), (3, 2), (3, 4)]
    ranked = {"genus": {2, 4}}
    assert lineage([1], links, ranked)["genus"] == set()
    # an item in a cycle with a taxon of the rank finds nothing of that rank
    links = [(1, 1), (1, 2)]
    assert lineage([1], links, {"genus": {1, 2}})["genus"] == set()
    assert by_rule([1], links, {"genus": {1, 2}})["genus"] == set()


def test_the_rule_on_random_graphs():
    rng = random.Random(5)
    for _ in range(500):
        n = rng.randint(1, 15)
        ids = rng.sample(range(1, 200), n)
        links = []
        for k, v in enumerate(ids):
            for _ in range(rng.choice([0, 1, 1, 2, 3])):
                up = k + 1 < n and rng.random() < 0.8
                links.append((v, ids[rng.randint(k + 1, n - 1)] if up else rng.choice(ids)))
        links = list(dict.fromkeys(links))
        items = rng.sample(ids, rng.randint(1, n))
        ranked = {r: set(rng.sample(ids, rng.randint(0, min(n, 5)))) for r in ("genus", "family")}
        assert lineage(items, links, ranked) == by_rule(items, links, ranked)


def write(path, header, rows):
    path.write_text("\t".join(header) + "\n" + "".join("\t".join(r) + "\n" for r in rows), encoding="utf-8")


def test_the_table_has_the_old_query_columns_and_rows(tmp_path):
    q = "<http://www.wikidata.org/entity/Q{}>".format
    # item 10 twice (two NCBI ids), as the old query's item part gives it
    write(tmp_path / "items.tsv", ["?item", "?ncbi_id", "?ott_id", "?item_rank_name", "?item_name"], [
        [q(10), '"9606"', '"770315"', '"species"@en', '"Homo sapiens"'],
        [q(10), '"63221"', '"770315"', '"species"@en', '"Homo sapiens"'],
        [q(20), '"9605"', "", '"genus"@en', '"Galaxias "Teviot""'],
    ])
    write(tmp_path / "parents.tsv", ["?taxon", "?parent"], [['"10"', '"20"'], ['"20"', '"30"'], ['"30"', '""']])
    write(tmp_path / "ranks.tsv", ["?taxon", "?rank"], [['"10"', '"species"'], ['"20"', '"genus"'], ['"30"', '"family"']])
    # genus 20 has two names; family 30 none
    write(tmp_path / "names.tsv", ["?taxon", "?name"], [['"10"', '"Homo sapiens"'], ['"20"', '"Homo"'],
                                                        ['"20"', '"Helicoön"'], ['""', '"no item"']])
    write(tmp_path / "ncbi.tsv", ["?taxon", "?ncbi"], [['"10"', '"9606"'], ['"20"', '"9605"']])
    t = wl.assemble(tmp_path)
    assert list(t.columns) == wl.COLUMNS
    assert len(t) == 2 * 2 + 2  # item 10: 2 NCBI ids x 2 genus names; item 20: 2 genus names
    assert set(t["genus_name"]) == {"Homo", "Helicoön"}
    assert t["family_name"].isna().all() and t["kingdom_name"].isna().all()
    human = t[t["ncbi_id"] == "9606"]
    assert set(human["item_rank_name"]) == {"species@en"}  # as get_data.py expects it
    assert set(human["species_name"]) == {"Homo sapiens"} and set(human["species_ncbi"]) == {"9606"}
    assert set(t[t["ncbi_id"] == "9605"]["item_name"]) == {'Galaxias "Teviot"'}  # inner quotes kept


def test_an_answer_cut_short_is_not_taken(tmp_path):
    whole = tmp_path / "whole.tsv"
    whole.write_bytes(b'?a\t?b\n"1"\t"x"\n')
    wl._check(whole)
    cut = tmp_path / "cut.tsv"
    cut.write_bytes(b'?a\t?b\n"1"\t"x"\n"2"\t"Xyl\n !!!!>># An error has occurred while exporting the query '
                    b'result. Unfortunately ... The error message was:\nOperation timed out.\n')
    with pytest.raises(RuntimeError, match="cut the answer short"):
        wl._check(cut)
    midline = tmp_path / "midline.tsv"
    midline.write_bytes(b'?a\t?b\n"1"\t"x"\n"2"\t"y')
    with pytest.raises(RuntimeError, match="middle of a line"):
        wl._check(midline)
    error = tmp_path / "error.tsv"
    error.write_bytes(b'{\n  "exception": "Operation timed out."\n}')
    with pytest.raises(RuntimeError, match="returned an error"):
        wl._check(error)
