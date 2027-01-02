from __future__ import annotations

import pytest

import Levenshtein


def isclose(a, b, rel_tol=1e-09, abs_tol=0.0):
    return abs(a - b) <= max(rel_tol * max(abs(a), abs(b)), abs_tol)


def test_documented():
    """
    run tests from documentation
    """
    ratio = Levenshtein.seqratio(
        ["newspaper", "litter bin", "tinny", "antelope"],
        ["caribou", "sausage", "gorn", "woody"],
    )
    assert isclose(ratio, 0.21517857142857144)


@pytest.mark.parametrize(
    ("seq1", "seq2", "dist"),
    [
        # a shared prefix does not change the distance
        (["abc"], ["abd", "q"], 5 / 3),
        (["x", "abc"], ["x", "abd", "q"], 5 / 3),
        (["x", "y", "abc"], ["x", "y", "abd", "q"], 5 / 3),
        # pairs of empty strings
        (["ab", "", ""], ["b", "", "ba"], 8 / 3),
        (["", "a"], ["b", ""], 2),
    ],
)
def test_seqratio_distance(seq1, seq2, dist):
    lensum = len(seq1) + len(seq2)
    expected = pytest.approx((lensum - dist) / lensum)
    assert Levenshtein.seqratio(seq1, seq2) == expected
    assert Levenshtein.seqratio(seq2, seq1) == expected
