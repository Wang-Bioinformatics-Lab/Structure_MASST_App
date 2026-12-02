"""Similarity scores FASST can rank raw data matches by, and the column each one fills.

FASST names the score column of its results after the score: `Cosine`, `Entropy`
or `Reverse Cosine`. StructureMASST shows it under that name. The tools downstream
(DomainMASST, LifeMASST, GeoMASST) know a match's score only as `Cosine`, so they
are handed it under that name (as_cosine).
"""

SCORE_COLUMNS = {"cosine": "Cosine", "entropy": "Entropy", "reverse_cosine": "Reverse Cosine"}
# reverse_cosine ignores the unmatched peaks of one side: the indexed (raw data)
# spectrum, or the query spectrum
REVERSE_SIDES = ("index", "query")


def check_score(score, reverse="index"):
    if score not in SCORE_COLUMNS:
        raise ValueError(f"unknown score {score!r} (expected one of {', '.join(SCORE_COLUMNS)})")
    if reverse not in REVERSE_SIDES:
        raise ValueError(f"unknown reverse side {reverse!r} (expected one of {', '.join(REVERSE_SIDES)})")


def score_column(df):
    """The score column of a match table, or None when it has none."""
    for column in SCORE_COLUMNS.values():
        if column in df.columns:
            return column
    return None


def as_cosine(df):
    """The match table with its score column named `Cosine`, for tools that know no other name."""
    column = score_column(df)
    if column is None or column == "Cosine":
        return df
    return df.rename(columns={column: "Cosine"})
