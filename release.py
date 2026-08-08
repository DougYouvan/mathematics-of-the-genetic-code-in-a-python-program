from __future__ import annotations

import math


def stirling2(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    dp = [0] * (k + 1)
    dp[0] = 1
    for i in range(1, n + 1):
        nxt = [0] * (k + 1)
        for j in range(1, min(i, k) + 1):
            nxt[j] = dp[j - 1] + j * dp[j]
        dp = nxt
    return dp[k]


def unrestricted_maps() -> int:
    return 21 ** 64


def surjective_maps_inclusion_exclusion() -> int:
    return sum((-1) ** j * math.comb(21, j) * (21 - j) ** 64 for j in range(22))


def surjective_maps_stirling() -> int:
    return math.factorial(21) * stirling2(64, 21)


def named_degeneracy_maps() -> int:
    denom = (math.factorial(6) ** 3) * (math.factorial(4) ** 5) * (math.factorial(3) ** 2) * (math.factorial(2) ** 9)
    return math.factorial(64) // denom


def degeneracy_multiset_maps() -> int:
    assignment_of_sizes = math.factorial(21) // (
        math.factorial(3) * math.factorial(5) * math.factorial(2) * math.factorial(9) * math.factorial(2)
    )
    return named_degeneracy_maps() * assignment_of_sizes


def exactly_three_stops_anywhere(require_all_amino_acids: bool = False) -> int:
    if require_all_amino_acids:
        return math.comb(64, 3) * math.factorial(20) * stirling2(61, 20)
    return math.comb(64, 3) * 20 ** 61


def fixed_three_stops(require_all_amino_acids: bool = False) -> int:
    if require_all_amino_acids:
        return math.factorial(20) * stirling2(61, 20)
    return 20 ** 61


def fixed_stops_and_named_amino_acid_degeneracies() -> int:
    denom = (math.factorial(6) ** 3) * (math.factorial(4) ** 5) * math.factorial(3) * (math.factorial(2) ** 9)
    return math.factorial(61) // denom


def log2_bits(n: int) -> float:
    return math.log2(n)
