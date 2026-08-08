from __future__ import annotations

import csv
from pathlib import Path
from fractions import Fraction

ALPHABET = ("G", "A", "C", "U")
COORDINATES = tuple((p, n) for p in range(3) for n in ALPHABET)
AMINO_ACIDS = tuple("ACDEFGHIKLMNPQRSTVWY")


def load_code_table(path: str | Path) -> dict[str, str]:
    path = Path(path)
    out: dict[str, str] = {}
    with path.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames is None or not {"codon", "output"}.issubset(set(reader.fieldnames)):
            raise ValueError(f"Expected CSV columns codon,output in {path}; got {reader.fieldnames}")
        for row in reader:
            codon = row["codon"].strip().upper()
            output = row["output"].strip().upper()
            if len(codon) != 3 or any(n not in ALPHABET for n in codon):
                raise ValueError(f"Invalid RNA codon in {path}: {codon!r}")
            if len(output) != 1 or output not in set(AMINO_ACIDS) | {"X"}:
                raise ValueError(f"Invalid translated output in {path}: {output!r}")
            if codon in out:
                raise ValueError(f"Duplicate codon in {path}: {codon}")
            out[codon] = output
    return out


def load_property_table(path: str | Path) -> dict[str, Fraction]:
    path = Path(path)
    out: dict[str, Fraction] = {}
    with path.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames is None or not {"output", "value"}.issubset(set(reader.fieldnames)):
            raise ValueError(f"Expected CSV columns output,value in {path}; got {reader.fieldnames}")
        for row in reader:
            key = row["output"].strip().upper()
            if key in out:
                raise ValueError(f"Duplicate property key in {path}: {key}")
            if len(key) != 1 or key not in set(AMINO_ACIDS) | {"X"}:
                raise ValueError(f"Invalid property output key in {path}: {key!r}")
            try:
                out[key] = Fraction(row["value"].strip())
            except Exception as exc:
                raise ValueError(f"Invalid numeric property value for {key} in {path}: {row['value']!r}") from exc
    return out


def canonical_codons(alphabet: tuple[str, ...] = ALPHABET) -> list[str]:
    return [a + b + c for a in alphabet for b in alphabet for c in alphabet]
