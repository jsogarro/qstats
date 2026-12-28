"""Unit tests for NaN/Infinity guards in tests/reference/gen_all.py."""

import importlib
import importlib.util
import json
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

GEN_ALL_PATH = Path(__file__).resolve().parents[1] / "reference" / "gen_all.py"


def _load_gen_all():
    stubs = {}
    try:
        for mod_name in ("numpy", "scipy.special", "scipy.stats"):
            importlib.import_module(mod_name)
    except ImportError:
        class _FakeFloating:
            def __init__(self, value):
                self._value = float(value)

            def __float__(self):
                return self._value

        np_mod = types.ModuleType("numpy")
        np_mod.floating = _FakeFloating
        np_mod.float64 = _FakeFloating
        np_mod.nan = _FakeFloating("nan")
        scipy_mod = types.ModuleType("scipy")
        scipy_sp = types.ModuleType("scipy.special")
        scipy_st = types.ModuleType("scipy.stats")
        scipy_mod.special = scipy_sp
        scipy_mod.stats = scipy_st
        stubs = {
            "numpy": np_mod,
            "scipy": scipy_mod,
            "scipy.special": scipy_sp,
            "scipy.stats": scipy_st,
        }

    saved = {name: sys.modules.get(name) for name in stubs}
    sys.modules.update(stubs)
    try:
        spec = importlib.util.spec_from_file_location("qstats_gen_all", GEN_ALL_PATH)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    finally:
        for name, prev in saved.items():
            if prev is None:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = prev


gen_all = _load_gen_all()


class TestLogisticReference(unittest.TestCase):
    def test_logit_float_boundaries(self):
        fixture = json.loads(GEN_ALL_PATH.with_name("substrate_cont.json").read_text())
        p = fixture["special"]["logit"]["x"]
        self.assertEqual((min(p), max(p)), (sys.float_info.min, 1 - sys.float_info.epsilon / 2))


class TestMleReference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fixture = json.loads(GEN_ALL_PATH.with_name("mle.json").read_text())

    def test_negbin_degrees_of_freedom(self):
        fit = self.fixture["negbin"]
        self.assertEqual((fit["df_model"], fit["df_resid"]), (2, 76))

    def test_normal_nm_information_criteria(self):
        fit = self.fixture["normal"]["fits"]["nm"]
        self.assertAlmostEqual(fit["aic"], 160.96491553901848, places=6)
        self.assertAlmostEqual(fit["bic"], 167.72043335547423, places=6)


class TestRejectNanAndWriteJson(unittest.TestCase):
    def test_rejects_python_nan(self):
        with self.assertRaisesRegex(ValueError, r"NaN not allowed.*a\.b\[1\]"):
            gen_all._reject_nan({"a": {"b": [1.0, float("nan")]}})

    def test_rejects_numpy_nan(self):
        val = gen_all.np.float64("nan")
        with self.assertRaisesRegex(ValueError, r"NaN not allowed.*x"):
            gen_all._reject_nan({"x": val})
        with self.assertRaisesRegex(ValueError, r"NaN not allowed.*y"):
            gen_all._reject_nan({"y": gen_all.np.nan})

    def test_rejects_root_nan(self):
        with self.assertRaisesRegex(ValueError, r"NaN not allowed.*<root>"):
            gen_all._reject_nan(float("nan"))

    def test_rejects_neg_inf_at_allowlisted_path(self):
        data = {"chisq": {"df_1": {"dchisq": {"y": [float("-inf"), 0.5]}}}}
        with self.assertRaisesRegex(ValueError, r"Infinity not allowed.*chisq\.df_1\.dchisq\.y\[0\]"):
            gen_all._reject_nan(data, allowed_pos_inf=gen_all._ALLOWED_POS_INF_PATHS)

    def test_rejects_unlisted_pos_inf(self):
        data = {"chisq": {"df_1": {"dchisq": {"y": [0.5, float("inf")]}}}}
        with self.assertRaisesRegex(ValueError, r"Infinity not allowed.*chisq\.df_1\.dchisq\.y\[1\]"):
            gen_all._reject_nan(data, allowed_pos_inf=gen_all._ALLOWED_POS_INF_PATHS)

    def test_rejects_crafted_flat_key_bypass(self):
        with self.assertRaisesRegex(ValueError, r"Infinity not allowed"):
            gen_all._reject_nan(
                {"chisq.df_1.dchisq.y[0]": float("inf")},
                allowed_pos_inf=gen_all._ALLOWED_POS_INF_PATHS,
            )

    def test_rejects_non_finite_dict_key(self):
        with self.assertRaisesRegex(ValueError, r"NaN not allowed.*<key>"):
            gen_all._reject_nan({float("nan"): 1.0})
        with self.assertRaisesRegex(ValueError, r"Infinity not allowed.*<key>"):
            gen_all._reject_nan({float("inf"): 1.0})

    def test_accepts_allowlisted_pos_inf(self):
        data = {
            "chisq": {"df_1": {"dchisq": {"y": [float("inf"), 0.25]}}},
            "f": {"df_1_1": {"df": {"y": [float("inf"), 0.5]}}},
            "label": "ok",
            "count": 2,
        }
        gen_all._reject_nan(data, allowed_pos_inf=gen_all._ALLOWED_POS_INF_PATHS)

    def test_write_json_clean_and_allowlisted_inf(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            with mock.patch.object(gen_all, "_ACTIVE_DIR", tmp_dir):
                gen_all._write_json("clean.json", {"v": [1.0, 2.5]})
                self.assertEqual(json.loads((tmp_dir / "clean.json").read_text()), {"v": [1.0, 2.5]})

                inf_data = {"chisq": {"df_1": {"dchisq": {"y": [float("inf"), 1.0]}}}}
                gen_all._write_json("inf.json", inf_data, allowed_pos_inf=gen_all._ALLOWED_POS_INF_PATHS)
                text = (tmp_dir / "inf.json").read_text()
                self.assertIn("Infinity", text)

                with self.assertRaises(ValueError):
                    gen_all._write_json("bad.json", {"v": float("nan")})
                self.assertFalse((tmp_dir / "bad.json").exists())


if __name__ == "__main__":
    unittest.main()
