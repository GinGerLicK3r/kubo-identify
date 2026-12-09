"""Exact, bounded representation audit of the saved multiband q^2 formula.

Importing this module performs no scientific computation. The accounted parent
driver calls run(output_directory). The source's rational reconstructions are
the input: equality here does not upgrade the original fit to a universal proof.
"""

from collections import defaultdict
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import time


ROOT = Path(__file__).resolve().parents[1]
SOURCE = (ROOT / "tmp/colleague-phu-phase5-3efde62/studies/phu/phase5/results/f_fit.json")
DEFINITIONS = (ROOT / "tmp/colleague-phu-phase5-3efde62/src/qgeom/geometry/multistate_invariants.py")


def _trace_calibration():
    """Constructed reverse-Leibniz calibration from the supplied Omega definition.

This is not a new physical response calculation or a learned discovery. Ordinary
projector derivatives commute; no covariant-derivative interchange is used.
"""
    words = [(1, (("b", ()), ("a", ("i",)), ("b", ("j",)))),
             (-1, (("b", ()), ("b", ("j",)), ("a", ("i",))))]
    # The common factor i is kept outside these exact integer coefficients.
    for axis in ("h", "k"):
        expanded = []
        for coefficient, word in words:
            for index, (band, axes) in enumerate(word):
                new = list(word)
                new[index] = (band, tuple(sorted(axes + (axis,))))
                expanded.append((coefficient, tuple(new)))
        words = expanded

    def canonical(word):
        return min(word[s:] + word[:s] for s in range(len(word)))

    collected = defaultdict(int)
    for coefficient, word in words:
        collected[canonical(word)] += coefficient
    collected = {word: value for word, value in collected.items() if value}
    # Independently enumerate where h and k land, to check the product-rule map.
    certificate = defaultdict(int)
    seeds = [(1, (("b", ()), ("a", ("i",)), ("b", ("j",)))),
             (-1, (("b", ()), ("b", ("j",)), ("a", ("i",))))]
    for coefficient, seed in seeds:
        for h_slot in range(3):
            for k_slot in range(3):
                word = tuple((band, tuple(sorted(axes + (("h",) if s == h_slot else ())
                                                       + (("k",) if s == k_slot else ()))))
                             for s, (band, axes) in enumerate(seed))
                certificate[canonical(word)] += coefficient
    certificate = {word: value for word, value in certificate.items() if value}
    return {
        "status": "CONSTRUCTED_DEFINITION_CALIBRATION",
        "source_selected_column": 10,
        "source_weight_after_gap_cancellation": "-1/24",
        "named_output": "partial_h partial_k Omega^{a b}_{i j}",
        "raw_product_rule_terms": len(words),
        "cyclically_collected_trace_terms": len(collected),
        "named_objects": 1,
        "exact_normal_form_equal": collected == certificate,
        "common_phase": "i",
        "raw_normal_form": [{"coefficient": c, "trace_word": [[b, list(ax)] for b, ax in w]}
                            for w, c in sorted(collected.items())],
        "limitation": "Built by expanding a supplied named-object definition; not recovery from the full Kubo expression.",
    }


def run(out: Path) -> dict:
    import sympy as sp

    started = time.perf_counter()
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    payload = json.loads(SOURCE.read_text(encoding="utf-8"))
    terms = payload["least_squares"]["terms"]
    if len(terms) != 47:
        raise ValueError("Expected the preserved 47-term source; refuse a different benchmark")

    E_nu, E_ga, E_mu = sp.symbols("E_nu E_gamma E_mu", real=True)
    D = sp.Symbol("D", nonzero=True, real=True)
    velocities = {(band, axis): sp.Symbol(f"v_{band}_{axis}", real=True)
                  for band in ("nu", "gamma", "mu") for axis in ("h", "i")}
    hessians = {(band, axes): sp.Symbol(f"d{axes}E_{band}", real=True)
                for band in ("nu", "gamma") for axes in ("hi", "hk")}
    gap_derivatives = {axes: sp.Symbol(f"d{axes}D", real=True) for axes in ("h", "i", "hi", "hk")}
    gap = E_ga - E_nu
    energy_map = {
        "(ε^γ − ε^ν) (ε^γ − ε^ν)": gap**2,
        "(ε^γ − ε^ν) (ε^μ − ε^ν)": gap * (E_mu - E_nu),
    }
    for band, glyph in (("gamma", "γ"), ("mu", "μ"), ("nu", "ν")):
        for axis in ("h", "i"):
            energy_map[f"v^{glyph}_{axis} (ε^γ − ε^ν)"] = velocities[band, axis] * gap
    for band, glyph in (("gamma", "γ"), ("nu", "ν")):
        for axes in ("hi", "hk"):
            energy_map[f"∂_{axes[0]}∂_{axes[1]}ε^{glyph} (ε^γ − ε^ν)"] = hessians[band, axes] * gap

    # This is a reversible change of variables, not a fitted constraint.
    forward = {E_ga: E_nu + D}
    backward = {D: gap}
    for axis in ("h", "i"):
        forward[velocities["gamma", axis]] = velocities["nu", axis] + gap_derivatives[axis]
        backward[gap_derivatives[axis]] = velocities["gamma", axis] - velocities["nu", axis]
    for axes in ("hi", "hk"):
        forward[hessians["gamma", axes]] = hessians["nu", axes] + gap_derivatives[axes]
        backward[gap_derivatives[axes]] = hessians["gamma", axes] - hessians["nu", axes]

    grouped = defaultdict(list)
    original = []
    for record in terms:
        energy_name, geometry = record["column"].split(" | ", 1)
        if energy_name not in energy_map:
            raise ValueError(f"Unrecognized source energy block: {energy_name}")
        # Read the source fraction, rather than refitting/rerationalizing a float.
        rational = Fraction(record["fraction"])
        scalar = sp.Rational(rational.numerator, rational.denominator) * energy_map[energy_name] / gap**2
        row = {"source_index": record["index"], "source_fraction": str(rational),
               "energy_block": energy_name, "geometry": geometry,
               "scalar": str(scalar)}
        original.append(row)
        grouped[geometry].append((row, scalar))

    result_groups = []
    input_cost = 0
    output_cost = 0
    for geometry, members in grouped.items():
        before = sum((scalar for _, scalar in members), sp.Integer(0))
        after = sp.factor(before.subs(forward, simultaneous=True))
        residual = sp.cancel(before - after.subs(backward, simultaneous=True))
        exact = residual == 0
        if not exact:
            raise AssertionError(f"Exact energy-factor certificate failed for {geometry}: {residual}")
        input_cost += sum(int(sp.count_ops(scalar)) + 1 for _, scalar in members)
        output_cost += int(sp.count_ops(after)) + 1
        result_groups.append({
            "geometry": geometry,
            "source_indices": [r["source_index"] for r, _ in members],
            "input_count": len(members),
            "energy_coefficient_raw": str(before),
            "energy_coefficient_compact": str(after),
            "energy_coefficient_latex": sp.latex(after),
            "exact_residual": str(residual),
            "exact_equal": exact,
        })

    # Display the verified three-object subgroup with a shared gap derivative.
    selected = {479, 480, 482, 623, 624, 626}
    target_geometries = {r["geometry"] for r in original if r["source_index"] in selected}
    if len(target_geometries) != 3:
        raise AssertionError("Preserved compact subgroup changed")
    named_symbols = {g: sp.Symbol("G" + str(j), real=True) for j, g in enumerate(sorted(target_geometries))}
    # Construct the certificate from the parsed expressions, preserving symbol
    # assumptions rather than reparsing their human-readable strings.
    selected_before = sum((s * named_symbols[g] for g in target_geometries
                           for r, s in grouped[g] if r["source_index"] in selected), sp.Integer(0))
    selected_after = sp.factor(selected_before.subs(forward, simultaneous=True))
    if sp.cancel(selected_before - selected_after.subs(backward, simultaneous=True)) != 0:
        raise AssertionError("Subgroup certificate failed")

    trace = _trace_calibration()
    if not trace["exact_normal_form_equal"]:
        raise AssertionError("Trace calibration failed")
    result = {
        "status": "EXACT_REPRESENTATION_COLLECTION_PASS",
        "method": "classical exact collection and reversible gap-variable factorization",
        "source": str(SOURCE.relative_to(ROOT)),
        "source_sha256": hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
        "definition_source": str(DEFINITIONS.relative_to(ROOT)),
        "definition_source_sha256": hashlib.sha256(DEFINITIONS.read_bytes()).hexdigest(),
        "coefficient_provenance": "Use the existing source fraction fields reconstructed from an earlier least-squares fit; no new fit or coefficient estimation.",
        "normalization": "Each saved energy-block numerator is divided by (E_gamma-E_nu)^2, preserving the source's tensor projection and internal-band-sum conventions.",
        "input_term_count": len(terms),
        "output_distinct_geometry_count": len(result_groups),
        "all_source_terms_accounted": sum(g["input_count"] for g in result_groups) == len(terms),
        "exact_equal_to_reconstructed_input": all(g["exact_equal"] for g in result_groups),
        "arithmetic_tree_cost_input": input_cost + len(terms) - 1,
        "arithmetic_tree_cost_output": output_cost + len(result_groups) - 1,
        "cost_definition": "Sum of SymPy scalar count_ops plus one multiplication per geometry term and additions between terms; does not count hidden geometric-object evaluation or shared intermediates.",
        "geometry_canonicalization": "Only identical existing geometry strings are collected; no guessed tensor/band symmetries are imposed.",
        "compact_group": {
            "source_indices": sorted(selected),
            "expression": str(selected_after),
            "symbol_map": {str(v): k for k, v in named_symbols.items()},
            "readable": "(partial_i D)/(36 D) [partial_h Omega^{nu gamma}_{jk} + Im Torsion^{nu gamma}_{h,jk} - 3 T^{nu gamma}_{hjk}]",
            "exact_equal": True,
        },
        "trace_to_named_calibration": trace,
        "groups": result_groups,
        "original_terms": original,
        "limitations": [
            "Equality is exact relative to the saved rationally reconstructed 47-term formula; its equality to microscopic Kubo theory is not newly proved here.",
            "This collects coefficients of identical named geometry; it is not an independent/minimal invariant-basis reduction.",
            "Unreduced trace loops remain where present in the source. No generic conversion of those loops into g, Omega, T is claimed.",
            "The trace-to-named example is constructed from a supplied definition, not a blind learned recovery.",
        ],
        "seconds": time.perf_counter() - started,
    }
    (out / "multiband_groups.json").write_text(json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8")
    lines = ["Multiband q^2: exact collection of the preserved 47-term formula",
             result["coefficient_provenance"], result["normalization"],
             f"Input terms: {len(terms)}; distinct named-geometry terms: {len(result_groups)}.",
             "D=E_gamma-E_nu; dhD, diD, dhiD, dhkD are its ordinary momentum derivatives.",
             "All energy coefficients below multiply the exact geometry strings retained from the source.",
             "The source tensor antisymmetrization/symmetrization and all band sums remain in force.", ""]
    for number, group in enumerate(result_groups, 1):
        lines.extend([f"{number}. {group['energy_coefficient_compact']} * ({group['geometry']})",
                      f"   Source indices {group['source_indices']}; exact residual {group['exact_residual']}."])
    lines.extend(["", "Compact shared-factor subgroup:", result["compact_group"]["readable"],
                  "", "Constructed definition calibration:",
                  f"{trace['raw_product_rule_terms']} raw product-rule traces -> one partial_h partial_k Omega object.",
                  "", "Scope limits:"] + result["limitations"])
    (out / "multiband_groups.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return result
