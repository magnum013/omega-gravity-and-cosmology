#!/usr/bin/env python3
"""
====================================================================================
PROJECT OMEGA - POINT 1 AUDIT: Modular Level Scan PSL(2,Z) -> PSL(2,Z/wZ)
====================================================================================
Purpose:
    Test the MINIMALITY CRITERION for the identification w = N_g = 3 on the
    compactification torus T^2 (Paper: "The Unified Topological Framework of
    Project Omega", Fernandes, 2026, Point 1 of the Author's Rebuttal).

What this script DOES:
    (1) Verifies by explicit enumeration the group orders |PSL(2,Z/wZ)|,
        w = 1..5, and cross-checks them against the closed formula
        |PSL(2,Z/n)| = (n^3/2) * prod_{p|n} (1 - p^-2),  n >= 3.
    (2) Tabulates the irreducible-representation dimensions of each quotient
        from ESTABLISHED CHARACTER TABLES (literature data, see references).
        Representation data is mathematical fact: it is tabulated, not simulated.

What this script DOES NOT do:
    - It does not derive N_g = 3 (no framework does; N_g is an experimental input).
    - It does not select w dynamically: w is topologically quantized (c1 = w),
      and the minimality criterion is an Occam selection CONDITIONED on N_g = 3.
    - It does not count flavor-model free parameters: that count is
      texture-dependent and is declared in Manuscript Section 4.

Criterion under test (declared a priori):
    C1: The quotient PSL(2,Z/wZ) must possess an irreducible representation of
        dimension exactly N_g = 3 (three generations as ONE irreducible multiplet).
    C2: Minimality: the smallest w satisfying C1 is selected; higher levels are
        excluded for carrying redundant multiplet structure, not by dynamics.

References (irrep data):
    [1] Feruglio, "Are neutrino masses modular forms?", in "From My Vast
        Repertoire ..." (A. Smirnov Festschrift), 2018; arXiv:1706.08749.
    [2] Ishimori et al., Prog. Theor. Phys. Suppl. 183 (2010) 1.
    [3] Dummit & Foote, "Abstract Algebra", 3rd ed. (S3, A4, S4, A5 character tables).
====================================================================================
"""

from itertools import product
from fractions import Fraction
from math import prod


# ----------------------------------------------------------------------
# (1) Group-order verification by explicit enumeration
# ----------------------------------------------------------------------
def sl2zn_matrices(n):
    """Enumerate SL(2,Z/nZ): 2x2 matrices mod n with det = 1."""
    if n == 1:
        return [(0, 0, 0, 0)]
    return [(a, b, c, d) for a, b, c, d in product(range(n), repeat=4)
            if (a * d - b * c) % n == 1]


def psl2_order_by_enumeration(n):
    """|PSL(2,Z/nZ)|: for n=2, -I == I (no quotient); for n>=3, divide by {+/-I}."""
    sl = sl2zn_matrices(n)
    if n == 1:
        return 1
    return len(sl) if n == 2 else len(sl) // 2


def prime_divisors(n):
    out, p = set(), 2
    while p * p <= n:
        while n % p == 0:
            out.add(p)
            n //= p
        p += 1
    if n > 1:
        out.add(n)
    return out


def psl2_order_formula(n):
    """|PSL(2,Z/n)| = (n^3/2) * prod_{p|n}(1 - 1/p^2), exact (n >= 3)."""
    if n == 1:
        return 1
    if n == 2:
        return 6
    return Fraction(n ** 3, 2) * prod(Fraction(p * p - 1, p * p)
                                      for p in prime_divisors(n))


# ----------------------------------------------------------------------
# (2) Irrep dimensions from established character tables (literature data)
# ----------------------------------------------------------------------
# Format: {w: (quotient group, |G|, [dims of irreps])}
CHAR_TABLE_DATA = {
    1: ("trivial",          1,  [1]),
    2: ("S_3",              6,  [1, 1, 2]),
    3: ("A_4",             12,  [1, 1, 1, 3]),
    4: ("S_4",             24,  [1, 1, 2, 3, 3]),
    5: ("A_5",             60,  [1, 3, 3, 4, 5]),
}

N_G = 3          # measured number of chiral generations (experimental input)
W_SCAN = (1, 2, 3, 4, 5)


def run_modular_level_scan():
    print("=" * 78)
    print("PROJECT OMEGA - POINT 1 AUDIT: MINIMALITY SCAN OVER MODULAR LEVEL w")
    print("=" * 78)
    print(f"Measured input: N_g = {N_G} (experimental, not derived by any framework)")
    print("Criterion C1: quotient must have an IRREDUCIBLE rep of dimension N_g")
    print("Criterion C2: smallest such w selected (Occam; not a dynamical derivation)")
    print()

    # --- Step 1: verify group orders -------------------------------------
    print("[STEP 1] Group-order verification, |PSL(2,Z/wZ)|")
    print("-" * 78)
    all_ok = True
    for w in W_SCAN:
        enum = psl2_order_by_enumeration(w)
        form = psl2_order_formula(w)
        assert form.denominator == 1, "formula must give an integer"
        form = form.numerator
        table = CHAR_TABLE_DATA[w][1]
        ok = (enum == form == table)
        all_ok &= ok
        print(f"  w = {w}: enumeration = {enum:>3} | formula = {form:>3} | "
              f"character-table source = {table:>3} | {'OK' if ok else 'MISMATCH'}")
    print(f"  -> all orders verified: {all_ok}")
    print()

    # --- Step 2: minimality table ----------------------------------------
    print("[STEP 2] Minimality scan (irrep data: literature character tables)")
    print("-" * 78)
    print(f"{'w':>3} | {'quotient':>8} | {'|G|':>3} | {'irrep dims':>16} | "
          f"{'single triplet?':>16} | verdict")
    print("-" * 78)
    selected = None
    for w in W_SCAN:
        name, order, dims = CHAR_TABLE_DATA[w]
        n_triplets = dims.count(N_G)
        has_triplet = (n_triplets >= 1)
        single = (n_triplets == 1)                      # criterion C1
        if single and selected is None:
            selected = w
        if not has_triplet:
            verdict = ("no chiral structure" if w == 1 else
                       f"no {N_G}-dim irrep (max irrep {max(dims)})")
        elif single:
            verdict = "MINIMAL - selected (C1+C2)"
        else:
            verdict = (f"viable but non-minimal: {n_triplets} distinct "
                       f"{N_G}-dim irreps (multiplet ambiguity)")
        print(f"{w:>3} | {name:>8} | {order:>3} | {str(dims):>16} | "
              f"{str(single):>16} | {verdict}")
    print("-" * 78)
    print()

    # --- Step 3: honest conclusion ---------------------------------------
    print("[STEP 3] Conclusion (as stated in the manuscript)")
    print("-" * 78)
    print(f"  Minimal level satisfying C1: w = {selected} "
          f"-> quotient {CHAR_TABLE_DATA[selected][0]}")
    print("  Interpretation: on T^2 with c1 = w, Index(D) = w (Atiyah-Singer).")
    print("  Identifying w with the measured N_g = 3 yields a GEOMETRIC")
    print("  ACCOUNT of three generations; the choice w = 3 is an Occam")
    print("  selection among discrete candidates, conditioned on N_g.")
    print("  This is NOT a dynamical derivation of N_g; the manuscript")
    print("  states this explicitly (Point 1, rewritten).")
    print()
    print("  Flavor-model free-parameter counts are texture-dependent and are")
    print("  declared separately in Manuscript Section 4; they are not part of")
    print("  this topological audit.")
    print("=" * 78)
    return all_ok and (selected == 3)


if __name__ == "__main__":
    ok = run_modular_level_scan()
    import sys
    sys.exit(0 if ok else 1)
