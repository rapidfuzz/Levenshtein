from __future__ import annotations

import pytest

import Levenshtein

WORDS = ["Alpha_item_" + str(i) * 16 for i in range(12)]


def temporary_strings(convert):
    """strings, which are only referenced by the consumer of the generator"""
    return (convert(word.lower()) for word in WORDS)


@pytest.mark.parametrize("convert", [str, str.encode], ids=["str", "bytes"])
@pytest.mark.parametrize(
    "func",
    [
        Levenshtein.median,
        Levenshtein.quickmedian,
        Levenshtein.setmedian,
        lambda strings: Levenshtein.median_improve("alpha", strings),
    ],
    ids=["median", "quickmedian", "setmedian", "median_improve"],
)
def test_median_of_generator(func, convert):
    assert func(temporary_strings(convert)) == func(list(temporary_strings(convert)))


@pytest.mark.parametrize("convert", [str, str.encode], ids=["str", "bytes"])
@pytest.mark.parametrize("func", [Levenshtein.setratio, Levenshtein.seqratio])
def test_ratio_of_generators(func, convert):
    assert func(temporary_strings(convert), temporary_strings(convert)) == 1.0


def test_strings_removed_while_reading_weights():
    strings = list(temporary_strings(str))
    expected = Levenshtein.median(strings)

    def weights():
        count = len(strings)
        strings.clear()
        yield from [1] * count

    assert Levenshtein.median(strings, weights()) == expected
