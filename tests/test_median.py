from __future__ import annotations

import Levenshtein


def test_weight_zero():
    """
    Strings with zero weights should be ignored
    """
    assert Levenshtein.quickmedian(["tes", "teste"], [0, 0]) == ""
    assert Levenshtein.quickmedian(["tes", "teste"], [1, 0]) == "tes"
    assert Levenshtein.quickmedian(["tes", "teste"], [0, 1]) == "teste"
    assert Levenshtein.quickmedian(["", "tes"]) == "e"


def test_empty():
    assert Levenshtein.quickmedian([]) == ""
    assert Levenshtein.setmedian([]) == ""
    assert Levenshtein.median([]) == ""


def test_documented():
    """
    run tests from documentation
    """
    assert Levenshtein.median(["SpSm", "mpamm", "Spam", "Spa", "Sua", "hSam"]) == "Spam"
    fixme = [
        "Levnhtein",
        "Leveshein",
        "Leenshten",
        "Leveshtei",
        "Lenshtein",
        "Lvenstein",
        "Levenhtin",
        "evenshtei",
    ]
    assert Levenshtein.median(fixme) == "Levenshtein"
    assert Levenshtein.quickmedian(fixme) == "Levnshein"
    assert Levenshtein.median_improve("spam", fixme) == "enhtein"
    assert Levenshtein.median_improve(Levenshtein.median_improve("spam", fixme), fixme) == "Levenshtein"
    assert (
        Levenshtein.setmedian(
            [
                "ehee",
                "cceaes",
                "chees",
                "chreesc",
                "chees",
                "cheesee",
                "cseese",
                "chetese",
            ]
        )
        == "chees"
    )


def _total_distance(candidate, strings, weights):
    return sum(w * Levenshtein.distance(candidate, s) for s, w in zip(strings, weights))


def test_setmedian_is_optimal_regression():
    """
    setmedian used to read uninitialised cache entries as distance 255
    """
    assert Levenshtein.setmedian(["", "a", "ab"]) == "a"


def test_setmedian_optimal_random():
    import random

    rng = random.Random(0)
    for _ in range(500):
        n = rng.randint(1, 7)
        strings = ["".join(rng.choice("abc") for _ in range(rng.randint(0, 5))) for _ in range(n)]
        weights = [rng.randint(1, 3) for _ in range(n)]
        result = Levenshtein.setmedian(strings, weights)
        assert result in strings
        best = min(_total_distance(s, strings, weights) for s in strings)
        assert _total_distance(result, strings, weights) == best


def test_median_weights_behave_as_multiplicities():
    """
    the empty string cost used `length + weight` instead of `length * weight`
    """
    strings = ["b", "cac", "bbabca"]
    weights = [2, 2, 3]
    repeated = [s for s, w in zip(strings, weights) for _ in range(w)]
    assert Levenshtein.median(strings, weights) == "bbabc"
    assert Levenshtein.median(strings, weights) == Levenshtein.median(repeated)
