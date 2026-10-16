from dataclasses import replace
from hashlib import sha256
import json
from pathlib import Path
import tempfile
import unittest
import numpy as np
from kubo_identify import (Case, Grid, Hamiltonian, Reference, Problem, Direct, Limit,
                           Candidate, Library, energy, constant, FitOptions, compute_dataset,
                           recover, load_fit, InputError)
from kubo_identify.demo import build_problem


def diagonal_model(name, offset):
    return Hamiltonian(name, lambda k: np.diag([offset+k[0], 4+offset+2*k[0]]), 1,
                       lambda k: np.array([np.diag([1, 2])]))


def basic_problem(*, library=None, mode="pointwise"):
    grid = Grid(np.array([[-.2], [.1], [.4]]), np.array([.2, .3, .5]))
    return Problem(Reference("trace", lambda ctx, t: np.trace(ctx.h)), Direct(),
                   library or Library((energy(0), energy(1))),
                   (Case(diagonal_model("trainA", .3), grid), Case(diagonal_model("trainB", .7), grid)),
                   (Case(diagonal_model("held", 1.2), grid),), mode=mode,
                   fit_options=FitOptions(method="linear"), validation_atol=1e-10)


class PipelineTests(unittest.TestCase):
    def test_independent_reference_labels_unchanged_by_library(self):
        problem = basic_problem()
        events = []
        def reference(ctx, t):
            self.assertFalse(hasattr(ctx, "energies"))
            events.append("label")
            return np.trace(ctx.h)
        def feature(ctx):
            self.assertFalse(hasattr(ctx, "label"))
            events.append("feature")
            return ctx.energies[0]
        a = compute_dataset(problem.training, Reference("trace", reference), Direct(), Library((Candidate("E", feature),)))
        first_feature = events.index("feature")
        self.assertTrue(all(e == "label" for e in events[:first_feature]))
        self.assertTrue(all(e == "feature" for e in events[first_feature:]))
        b = compute_dataset(problem.training, problem.reference, Direct(), Library((constant(99),)))
        np.testing.assert_array_equal(a.labels, b.labels)

    def test_validation_frozen_and_successful(self):
        result = recover(basic_problem())
        self.assertEqual(result.status, "VALIDATED_ON_HELD_OUT_MODELS")
        np.testing.assert_allclose(result.fit.coefficients, [1, 1], atol=1e-13)
        self.assertTrue(result.diagnostics["leave_one_model_out"]["available"])
        original = basic_problem()
        bad_validation = (Case(diagonal_model("badheld", 1.7), original.validation[0].grid,
                               parameters={"extra": 2}),)
        changed = replace(original, reference=Reference("shifted held response", lambda ctx, t:
                          np.trace(ctx.h)+ctx.parameters.get("extra", 0)), validation=bad_validation)
        failed = recover(changed)
        np.testing.assert_array_equal(failed.fit.coefficients, result.fit.coefficients)
        self.assertEqual(failed.status, "MISMATCH")

    def test_mismatch_for_incomplete_library(self):
        result = recover(basic_problem(library=Library((constant(),))))
        self.assertEqual(result.status, "MISMATCH")
        self.assertFalse(result.diagnostics["validation"]["passed"])

    def test_overlap_ids_callbacks_and_relabelled_duplicate(self):
        p = basic_problem()
        with self.assertRaises(InputError):
            replace(p, validation=(p.training[0],))
        old = p.training[0].model
        renamed = replace(old, name="renamed")
        with self.assertRaises(InputError):
            replace(p, validation=(Case(renamed, p.training[0].grid),))
        # A new callback wrapping the same sampled matrix is also rejected.
        duplicate = Hamiltonian("wrapped", lambda k: old.matrix(k), 1, old.derivative)
        with self.assertRaisesRegex(InputError, "duplicates"):
            recover(replace(p, validation=(Case(duplicate, p.training[0].grid),)))

    def test_integrated_reference_and_features_use_same_measure(self):
        p = basic_problem(mode="integrated")
        result = recover(p)
        self.assertEqual(result.training.features.shape, (2, 2))
        expected = np.dot(p.training[0].grid.weights,
                          [np.trace(p.training[0].model.matrix(k)) for k in p.training[0].grid.points])
        self.assertAlmostEqual(result.training.labels[0].real, expected)
        np.testing.assert_allclose(result.fit.coefficients, [1, 1], atol=1e-12)
        self.assertTrue(any("Integrated" in w for w in result.diagnostics["warnings"]))
        with self.assertRaises(InputError):
            replace(p, training=(Case(p.training[0].model, Grid([[0.1]])),))

    def test_nonunique_and_unconverged_status(self):
        lib = Library((Candidate("trace", lambda c: sum(c.energies)),
                       Candidate("twice trace", lambda c: 2*sum(c.energies))))
        result = recover(basic_problem(library=lib))
        self.assertEqual(result.status, "VALIDATED_NONUNIQUE")
        p = basic_problem()
        unresolved = replace(p, target=Limit(strict=False),
                             reference=Reference("divergent", lambda ctx, h: np.trace(ctx.h)/h))
        self.assertEqual(recover(unresolved).status, "TARGET_UNRESOLVED")

    def test_integrated_roundoff_cancellation_does_not_create_false_rank(self):
        p = basic_problem(mode="integrated")
        grid = Grid.periodic((8,))
        cases = tuple(Case(c.model, grid) for c in p.training)
        library = Library((constant(), Candidate("sin(k)", lambda c: np.sin(c.k[0]))))
        data = compute_dataset(cases, p.reference, p.target, library, mode="integrated")
        np.testing.assert_array_equal(data.features[:, 1], 0)
        self.assertIn(1, data.feature_diagnostics[0]["zeroed_candidate_indices"])

    def test_report_roundtrip_and_manifest(self):
        result = recover(basic_problem())
        test_root = Path(__file__).resolve().parent
        with tempfile.TemporaryDirectory(dir=test_root) as tmp:
            # The temporary tree cleaned by this context stays inside the test directory.
            self.assertTrue(Path(tmp).resolve().is_relative_to(test_root))
            report = result.save(tmp)
            self.assertTrue(report.exists())
            saved = json.loads((Path(tmp)/"report.json").read_text())
            self.assertEqual(saved["diagnostics"]["split_audit"]["validation_models"], ["held"])
            fitted = load_fit(Path(tmp)/"report.json")
            np.testing.assert_allclose(fitted.predict(result.validation.features), result.validation.labels, atol=1e-12)
            with np.load(Path(tmp)/"data.npz", allow_pickle=False) as arrays:
                np.testing.assert_array_equal(arrays["training_labels"], result.training.labels)
            for line in (Path(tmp)/"MANIFEST.sha256").read_text().splitlines():
                digest, name = line.split("  ")
                self.assertEqual(sha256((Path(tmp)/name).read_bytes()).hexdigest(), digest)
            with self.assertRaises(FileExistsError):
                result.save(tmp)

    def test_resolvent_end_to_end_including_three_band_holdout(self):
        result = recover(build_problem())
        self.assertEqual(result.status, "VALIDATED_ON_HELD_OUT_MODELS")
        self.assertEqual(result.fit.support, (0, 1))
        np.testing.assert_allclose(result.fit.coefficients[:2], [2, .7], atol=1e-8)
        self.assertLess(result.diagnostics["validation"]["max_abs_error"], 1e-8)
        self.assertIn("three_band_holdout", result.diagnostics["validation"]["by_model"])


if __name__ == "__main__":
    unittest.main()
