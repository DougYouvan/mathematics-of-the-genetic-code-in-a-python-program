from __future__ import annotations

from itertools import product
import sympy as sp


def build_word_matrix(q: int, ell: int) -> sp.Matrix:
    symbols = list(range(q))
    words = list(product(symbols, repeat=ell))
    coordinates = [(p, s) for p in range(ell) for s in symbols]
    return sp.Matrix([
        [1 if word[p] == s else 0 for p, s in coordinates]
        for word in words
    ])


def predicted_rank(q: int, ell: int) -> int:
    return 1 + ell * (q - 1)


def predicted_pseudoinverse(D: sp.Matrix, q: int, ell: int) -> sp.Matrix:
    rows = ell * q
    cols = q ** ell
    if D.shape != (cols, rows):
        raise ValueError("Matrix dimensions do not match q and ell")
    return sp.Rational(1, q ** (ell - 1)) * D.T - sp.Rational(ell - 1, ell * (q ** ell)) * sp.ones(rows, cols)


def verify_case(q: int, ell: int) -> dict[str, object]:
    D = build_word_matrix(q, ell)
    Dplus = predicted_pseudoinverse(D, q, ell)
    mp = (
        D * Dplus * D == D,
        Dplus * D * Dplus == Dplus,
        (D * Dplus).T == D * Dplus,
        (Dplus * D).T == Dplus * D,
    )
    values = sorted(set(Dplus), key=lambda x: float(x))
    return {
        "q": q,
        "ell": ell,
        "shape": D.shape,
        "rank": D.rank(),
        "predicted_rank": predicted_rank(q, ell),
        "right_nullity": D.cols - D.rank(),
        "left_nullity": D.rows - D.rank(),
        "mp": mp,
        "pseudoinverse_values": values,
    }
