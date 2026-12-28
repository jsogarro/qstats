#!/usr/bin/env python3
"""Generate reference values for qstats tie-out tests.

Uses scipy/numpy to compute ground truth values that q implementations
must match. Run from any directory:

    python3 tests/reference/gen_all.py

This regenerates ALL reference JSON files under tests/reference/.
"""
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import scipy.special as sp
import scipy.stats as st

OUT_DIR = Path(__file__).resolve().parent
_ACTIVE_DIR = OUT_DIR


_ALLOWED_POS_INF_PATHS = frozenset({
    ("chisq", "df_1", "dchisq", "y", 0),
    ("f", "df_1_1", "df", "y", 0),
})


def _format_path(path):
    if not path:
        return "<root>"
    parts = []
    for seg in path:
        if isinstance(seg, int):
            parts.append(f"[{seg}]")
        else:
            parts.append(f".{seg}" if parts else str(seg))
    return "".join(parts)


def _reject_nan(obj, allowed_pos_inf=frozenset(), path=()):
    if isinstance(obj, (float, np.floating)):
        val = float(obj)
        if math.isnan(val):
            raise ValueError(f"NaN not allowed in reference fixture at {_format_path(path)}")
        if math.isinf(val):
            if val > 0 and path in allowed_pos_inf:
                return
            raise ValueError(f"Infinity not allowed in reference fixture at {_format_path(path)}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            key_path = (*path, k)
            _reject_nan(k, allowed_pos_inf, (*path, f"{k}<key>"))
            _reject_nan(v, allowed_pos_inf, key_path)
    elif isinstance(obj, (list, tuple)):
        for idx, v in enumerate(obj):
            _reject_nan(v, allowed_pos_inf, (*path, idx))


def _write_json(name, data, allowed_pos_inf=frozenset()):
    _reject_nan(data, allowed_pos_inf=allowed_pos_inf)
    with (_ACTIVE_DIR / name).open("w") as f:
        json.dump(data, f, indent=2, allow_nan=bool(allowed_pos_inf))


def alt_cases(inputs, ref):
    """Both directions for each input; every case must be non-extreme and
    distinguish less from greater, so a swapped direction cannot hide."""
    out = []
    for inp in inputs:
        pair = {a: ref(*inp.values(), a) for a in ("less", "greater")}
        pl, pg = pair["less"]["p_value"], pair["greater"]["p_value"]
        if not (all(1e-3 <= p <= 1 - 1e-3 for p in (pl, pg)) and abs(pl - pg) >= 0.05):
            raise ValueError(f"ineligible one-sided case: {inp} p_less={pl} p_greater={pg}")
        out += [{**inp, "alt": a, **r} for a, r in pair.items()]
    return out


def r_wilcox(x, y, paired, alt, exact=False):
    """R wilcox.test(correct=TRUE, conf.int=TRUE, tol.root=1e-12): statistic,
    p-value, Hodges-Lehmann estimate and the finite CI bounds. ci_null is True
    when R lowers the confidence level ("not achievable") or returns NaN
    bounds; the bound R then reports is not a 95% bound, so none is stored."""
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "in.json"
        path.write_text(json.dumps({"x": list(x), "y": list(y)}, allow_nan=False))
        code = (
            "args<-commandArgs(trailingOnly=TRUE);"
            "suppressMessages(library(jsonlite));d<-fromJSON(args[1]);w<-FALSE;"
            "r<-withCallingHandlers(wilcox.test(d$x,d$y,paired=as.logical(args[2]),"
            "exact=as.logical(args[3]),correct=TRUE,conf.int=TRUE,alternative=args[4],"
            'tol.root=1e-12),warning=function(m){if(grepl("not achievable",conditionMessage(m)))'
            'w<<-TRUE;invokeRestart("muffleWarning")});ci<-r$conf.int;'
            "out<-list(statistic=unname(r$statistic),p_value=r$p.value,"
            "estimate=unname(r$estimate),ci_null=w||any(is.nan(ci)));"
            "if(!out$ci_null){if(is.finite(ci[1]))out$ci_lo<-ci[1];if(is.finite(ci[2]))out$ci_hi<-ci[2]};"
            "cat(toJSON(out,auto_unbox=TRUE,digits=NA))"
        )
        out = subprocess.run(
            ["Rscript", "--vanilla", "-e", code, str(path), str(paired).upper(), str(exact).upper(), str(alt)],
            capture_output=True, text=True, check=True,
        ).stdout
        return json.loads(out)


def gen_special():
    """Generate reference values for special functions."""
    data = {}

    # Log-gamma. Cover (0.1, 0.5) explicitly: the prior reference set jumped
    # 0.01 -> 0.5, leaving the reflection path (used for 0.1 < z < 0.5)
    # untested. That gap masked the right-associative subtraction bug in the
    # reflection formula until the Wave 3 betainc(a=b=0.1) failures forced a
    # closer look.
    x_lgamma = [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 10.0, 50.0, 100.0,
                0.01, 0.001, 0.1, 0.2, 0.3, 0.4, 0.45, 0.49]
    data["lgamma"] = {
        "inputs": {"x": x_lgamma},
        "outputs": {"y": [float(sp.gammaln(x)) for x in x_lgamma]}
    }

    # Regularized incomplete beta I_x(a, b)
    x_beta = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
    ab_pairs = [(1.0, 1.0), (2.0, 5.0), (5.0, 2.0), (0.5, 0.5), (10.0, 10.0), (0.1, 0.1)]
    beta_tests = []
    for a, b in ab_pairs:
        vals = [float(sp.betainc(a, b, x)) for x in x_beta]
        beta_tests.append({"a": a, "b": b, "x": x_beta, "y": vals})
    data["betainc"] = beta_tests

    # Regularized incomplete gamma P(a, x)
    x_gamma = [0.0, 0.1, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0, 20.0]
    a_vals = [0.5, 1.0, 2.0, 3.0, 5.0, 10.0]
    gamma_tests = []
    for a in a_vals:
        vals = [float(sp.gammainc(a, x)) for x in x_gamma]
        gamma_tests.append({"a": a, "x": x_gamma, "y": vals})
    data["gammainc"] = gamma_tests

    _write_json("special.json", data)
    print(f"  special.json: {len(x_lgamma)} lgamma + {len(beta_tests)} betainc + {len(gamma_tests)} gammainc")


def gen_distributions():
    """Generate reference values for distribution functions."""
    data = {}

    # Normal distribution
    x_norm = [-4.0, -3.0, -2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0]
    p_norm = [0.001, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.975, 0.99, 0.999]

    data["normal"] = {
        "dnorm": {
            "x": x_norm,
            "mu": 0.0, "sigma": 1.0,
            "y": [float(st.norm.pdf(x, 0, 1)) for x in x_norm]
        },
        "pnorm": {
            "x": x_norm,
            "mu": 0.0, "sigma": 1.0,
            "y": [float(st.norm.cdf(x, 0, 1)) for x in x_norm]
        },
        "qnorm": {
            "p": p_norm,
            "mu": 0.0, "sigma": 1.0,
            "y": [float(st.norm.ppf(p, 0, 1)) for p in p_norm]
        },
        # Non-standard normal
        "pnorm_nonstandard": {
            "x": [0.0, 5.0, 7.0, 10.0],
            "mu": 5.0, "sigma": 2.0,
            "y": [float(st.norm.cdf(x, 5, 2)) for x in [0.0, 5.0, 7.0, 10.0]]
        },
        # Body, Cody piecewise seams, and extreme tails for erfc-based pnorm accuracy
        "pnorm_tails": {
            "x": (x_tails := [-37.0, -30.0, -20.0, -10.0, -8.0, -6.0, -5.6569, -5.6568, -5.0, -1.4757,
                              -0.6630, -0.6629, 0.6629, 0.6630, 1.4757, 5.0, 5.6568, 5.6569, 6.0, 8.0, 10.0, 15.0, 37.0]),
            "mu": 0.0, "sigma": 1.0,
            "y": [float(st.norm.cdf(x, 0, 1)) for x in x_tails]
        }
    }

    # Chi-squared distribution
    x_chisq = [0.0, 0.5, 1.0, 2.0, 3.84, 5.0, 10.0, 20.0]
    p_chisq = [0.01, 0.025, 0.05, 0.1, 0.5, 0.9, 0.95, 0.975, 0.99]
    df_chisq = [1.0, 2.0, 5.0, 10.0, 20.0]
    # Extreme tail probabilities for Wave 8 Halley precision test
    p_extreme = [0.0001, 0.001, 0.005, 0.01, 0.05, 0.95, 0.99, 0.995, 0.999, 0.9999]

    data["chisq"] = {}
    for df in df_chisq:
        data["chisq"][f"df_{int(df)}"] = {
            "df": df,
            "dchisq": {"x": x_chisq, "y": [float(st.chi2.pdf(x, df)) for x in x_chisq]},
            "pchisq": {"x": x_chisq, "y": [float(st.chi2.cdf(x, df)) for x in x_chisq]},
            "qchisq": {"p": p_chisq, "y": [float(st.chi2.ppf(p, df)) for p in p_chisq]},
            "qchisq_extreme": {"p": p_extreme, "y": [float(st.chi2.ppf(p, df)) for p in p_extreme]}
        }

    # Small and non-integer df chi-squared quantile cases (Bug 5: df < 1.5)
    p_small_df = [1e-6, 0.01, 0.5, 0.99]
    data["chisq_small_df"] = [
        {"df": df, "p": p_small_df, "y": [float(st.chi2.ppf(p, df)) for p in p_small_df]}
        for df in [0.1, 0.5, 1.0, 1.4, 1.5, 2.0]
    ]

    # Student's t distribution
    x_t = [-4.0, -3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0]
    p_t = [0.01, 0.025, 0.05, 0.1, 0.5, 0.9, 0.95, 0.975, 0.99]
    df_t = [1.0, 2.0, 5.0, 10.0, 30.0]

    data["t"] = {}
    for df in df_t:
        data["t"][f"df_{int(df)}"] = {
            "df": df,
            "dt": {"x": x_t, "y": [float(st.t.pdf(x, df)) for x in x_t]},
            "pt": {"x": x_t, "y": [float(st.t.cdf(x, df)) for x in x_t]},
            "qt": {"p": p_t, "y": [float(st.t.ppf(p, df)) for p in p_t]},
            "qt_extreme": {"p": p_extreme, "y": [float(st.t.ppf(p, df)) for p in p_extreme]}
        }

    # F distribution
    x_f = [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 10.0]
    p_f = [0.01, 0.05, 0.1, 0.5, 0.9, 0.95, 0.99]
    df_pairs = [(1, 1), (5, 2), (5, 10), (10, 10), (20, 20)]

    data["f"] = {}
    for df1, df2 in df_pairs:
        data["f"][f"df_{df1}_{df2}"] = {
            "df1": df1, "df2": df2,
            "df": {"x": x_f, "y": [float(st.f.pdf(x, df1, df2)) for x in x_f]},
            "pf": {"x": x_f, "y": [float(st.f.cdf(x, df1, df2)) for x in x_f]},
            "qf": {"p": p_f, "y": [float(st.f.ppf(p, df1, df2)) for p in p_f]}
        }

    # Uniform distribution
    x_unif = [-1.0, 0.0, 0.25, 0.5, 0.75, 1.0, 2.0]
    p_unif = [0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0]

    data["uniform"] = {
        "dunif_01": {
            "x": x_unif, "a": 0.0, "b": 1.0,
            "y": [float(st.uniform.pdf(x, 0, 1)) for x in x_unif]
        },
        "punif_01": {
            "x": x_unif, "a": 0.0, "b": 1.0,
            "y": [float(st.uniform.cdf(x, 0, 1)) for x in x_unif]
        },
        "qunif_01": {
            "p": p_unif, "a": 0.0, "b": 1.0,
            "y": [float(st.uniform.ppf(p, 0, 1)) for p in p_unif]
        },
        "dunif_custom": {
            "x": [0.0, 5.0, 7.5, 10.0, 15.0], "a": 5.0, "b": 10.0,
            "y": [float(st.uniform.pdf(x, 5, 5)) for x in [0.0, 5.0, 7.5, 10.0, 15.0]]  # scale=5 means b-a
        }
    }

    _write_json("distributions.json", data, allowed_pos_inf=_ALLOWED_POS_INF_PATHS)
    sys.stdout.write("  distributions.json: normal, chisq, chisq_small_df, t, F, uniform\n")


def gen_linalg():
    """Generate reference values for linear algebra functions."""
    legacy_rng = np.random.RandomState(42)
    A = legacy_rng.randn(4, 4)
    A = A @ A.T  # Make symmetric positive definite

    data = {
        "matrix_4x4": {
            "A": A.tolist(),
            "diag": np.diag(A).tolist(),
            "trace": float(np.trace(A)),
            "det": float(np.linalg.det(A)),
            "inv": np.linalg.inv(A).tolist(),
            "cond": float(np.linalg.cond(A))
        }
    }

    # Simple 3x3 for solve
    B = np.array([[2.0, 1.0, -1.0], [-3.0, -1.0, 2.0], [-2.0, 1.0, 2.0]])
    b = np.array([8.0, -11.0, -3.0])
    data["solve_3x3"] = {
        "A": B.tolist(),
        "b": b.tolist(),
        "x": np.linalg.solve(B, b).tolist()
    }

    # Symmetric eigenvalue fixtures for .la.eigen_jacobi (sorted ascending)
    rng = np.random.default_rng(2026)

    def sym_case(name, M):
        S = 0.5 * (M + M.T)
        return {
            "name": name,
            "A": S.tolist(),
            "eigenvalues": np.linalg.eigvalsh(S).tolist(),
        }

    Q16, _ = np.linalg.qr(rng.standard_normal((16, 16)))
    rep_eigs = np.array([-2.0, -2.0, -2.0, 0.0, 0.0, 1.0, 1.0, 1.0,
                         1.0, 3.0, 3.0, 5.0, 5.0, 5.0, 10.0, 10.0])
    S16_rep = Q16 @ np.diag(rep_eigs) @ Q16.T

    data["eigen_jacobi"] = [
        sym_case("sym_2x2", np.array([[3.0, 1.0], [1.0, 1.0]])),
        sym_case("sym_2x2_equal_diag", np.array([[2.0, 3.0], [3.0, 2.0]])),
        sym_case("sym_4x4_spd", A),
        sym_case("sym_4x4_indef", rng.standard_normal((4, 4))),
        sym_case("sym_8x8", rng.standard_normal((8, 8))),
        sym_case("sym_16x16", rng.standard_normal((16, 16))),
        sym_case("sym_16x16_repeated", S16_rep),
    ]

    det_rng = np.random.default_rng(2027)
    det_mats = [
        ("det_1x1", np.array([[7.5]])),
        ("det_2x2_pivot", np.array([[0.0, 2.0], [3.0, 4.0]])),
        ("det_3x3_singular", np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]])),
        ("det_8x8", det_rng.standard_normal((8, 8))),
        ("det_16x16", det_rng.standard_normal((16, 16))),
        ("det_20x20", det_rng.standard_normal((20, 20))),
    ]
    data["det_cases"] = [
        {"name": nm, "A": M.tolist(), "det": float(np.linalg.det(M))}
        for nm, M in det_mats
    ]

    _write_json("linalg.json", data)
    sys.stdout.write(f"  linalg.json: 4x4 matrix ops + 3x3 solve + {len(data['eigen_jacobi'])} eigen_jacobi + {len(data['det_cases'])} det cases\n")


def gen_descriptive():
    """Generate reference values for descriptive statistics (Wave 3)."""
    rng = np.random.default_rng(42)
    x_small = [1.0, 2.0, 3.0, 4.0, 5.0]
    x_med = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0]
    x_mixed = [3.5, 1.2, 7.8, -2.4, 5.5, 0.0, 9.1, 4.2]
    x_skew = [1.0, 2.0, 3.0, 4.0, 10.0]
    x_norm = rng.standard_normal(500).tolist()

    cor_x = [1.0, 2.0, 3.0, 4.0, 5.0]
    cor_y_pos = [2.0, 4.0, 6.0, 8.0, 10.0]
    cor_y_neg = [10.0, 8.0, 6.0, 4.0, 2.0]
    cor_y_nonlin = [1.0, 4.0, 9.0, 16.0, 25.0]
    x_noise = rng.standard_normal(100).tolist()
    y_noise = (np.array(x_noise) * 0.7 + rng.standard_normal(100) * 0.3).tolist()

    X_mat = rng.standard_normal((50, 3)).tolist()

    data = {}

    data["mean"] = [
        {"x": x_small, "expected": float(np.mean(x_small))},
        {"x": x_mixed, "expected": float(np.mean(x_mixed))},
        {"x": x_norm, "expected": float(np.mean(x_norm))},
    ]

    data["median"] = [
        {"x": x_small, "expected": float(np.median(x_small))},
        {"x": x_med, "expected": float(np.median(x_med))},
        {"x": x_mixed, "expected": float(np.median(x_mixed))},
    ]

    data["mode"] = [
        {"x": [1.0, 2.0, 2.0, 3.0, 3.0, 3.0], "expected": [3.0]},
        {"x": [1.0, 1.0, 2.0, 2.0, 3.0], "expected": [1.0, 2.0]},
        {"x": [5.0, 5.0, 5.0, 1.0, 2.0], "expected": [5.0]},
    ]

    data["trimmed_mean"] = [
        {"x": x_med, "trim": 0.0, "expected": float(st.trim_mean(x_med, 0.0))},
        {"x": x_med, "trim": 0.1, "expected": float(st.trim_mean(x_med, 0.1))},
        {"x": x_med, "trim": 0.2, "expected": float(st.trim_mean(x_med, 0.2))},
        {"x": x_norm, "trim": 0.1, "expected": float(st.trim_mean(x_norm, 0.1))},
    ]

    data["quantile"] = [
        {"x": x_med, "p": 0.0, "expected": float(np.quantile(x_med, 0.0))},
        {"x": x_med, "p": 0.25, "expected": float(np.quantile(x_med, 0.25))},
        {"x": x_med, "p": 0.5, "expected": float(np.quantile(x_med, 0.5))},
        {"x": x_med, "p": 0.75, "expected": float(np.quantile(x_med, 0.75))},
        {"x": x_med, "p": 1.0, "expected": float(np.quantile(x_med, 1.0))},
        {"x": x_norm, "p": 0.1, "expected": float(np.quantile(x_norm, 0.1))},
        {"x": x_norm, "p": 0.9, "expected": float(np.quantile(x_norm, 0.9))},
    ]

    data["percentile"] = [
        {"x": x_med, "p": 25.0, "expected": float(np.percentile(x_med, 25))},
        {"x": x_med, "p": 50.0, "expected": float(np.percentile(x_med, 50))},
        {"x": x_med, "p": 75.0, "expected": float(np.percentile(x_med, 75))},
    ]

    data["var"] = [
        {"x": x_small, "expected": float(np.var(x_small, ddof=1))},
        {"x": x_mixed, "expected": float(np.var(x_mixed, ddof=1))},
        {"x": x_norm, "expected": float(np.var(x_norm, ddof=1))},
    ]

    data["sd"] = [
        {"x": x_small, "expected": float(np.std(x_small, ddof=1))},
        {"x": x_mixed, "expected": float(np.std(x_mixed, ddof=1))},
        {"x": x_norm, "expected": float(np.std(x_norm, ddof=1))},
    ]

    data["iqr"] = [
        {"x": x_med, "expected": float(st.iqr(x_med))},
        {"x": x_norm, "expected": float(st.iqr(x_norm))},
    ]

    data["mad"] = [
        {"x": x_med, "expected": float(st.median_abs_deviation(x_med, scale="normal"))},
        {"x": x_norm, "expected": float(st.median_abs_deviation(x_norm, scale="normal"))},
    ]

    data["cv"] = [
        {"x": x_small, "expected": float(np.std(x_small, ddof=1) / abs(np.mean(x_small)))},
        {"x": x_med, "expected": float(np.std(x_med, ddof=1) / abs(np.mean(x_med)))},
    ]

    data["skewness"] = [
        {"x": x_med, "expected": float(st.skew(x_med, bias=False))},
        {"x": x_skew, "expected": float(st.skew(x_skew, bias=False))},
        {"x": x_norm, "expected": float(st.skew(x_norm, bias=False))},
    ]

    data["kurtosis"] = [
        {"x": x_med + x_med, "expected": float(st.kurtosis(x_med + x_med, bias=False, fisher=True))},
        {"x": x_norm, "expected": float(st.kurtosis(x_norm, bias=False, fisher=True))},
    ]

    data["cor"] = [
        {"x": cor_x, "y": cor_y_pos, "expected": 1.0},
        {"x": cor_x, "y": cor_y_neg, "expected": -1.0},
        {"x": x_noise, "y": y_noise, "expected": float(st.pearsonr(x_noise, y_noise).statistic)},
    ]

    spearman_ties = [
        ([1.0, 2.0, 2.0, 3.0], [1.0, 2.0, 3.0, 4.0]),
        ([1.0, 2.0, 2.0, 3.0, 3.0, 3.0, 4.0], [2.0, 2.0, 3.0, 3.0, 4.0, 5.0, 5.0]),
        ([1.0, 1.0, 2.0, 3.0, 3.0, 4.0], [10.0, 8.0, 8.0, 5.0, 2.0, 2.0]),
        ([3.0, 1.0, 2.0, 2.0, 1.0, 4.0], [4.0, 2.0, 1.0, 3.0, 1.0, 5.0]),
    ]
    data["spearman"] = [
        {"x": cor_x, "y": cor_y_nonlin, "expected": 1.0},
        {"x": x_noise, "y": y_noise, "expected": float(st.spearmanr(x_noise, y_noise).statistic)},
    ] + [
        {"x": tx, "y": ty, "expected": float(st.spearmanr(tx, ty).statistic)}
        for tx, ty in spearman_ties
    ]

    data["kendall"] = [
        {"x": cor_x, "y": cor_y_pos, "expected": 1.0},
        {"x": x_noise[:30], "y": y_noise[:30],
         "expected": float(st.kendalltau(x_noise[:30], y_noise[:30]).statistic)},
    ]

    data["cov"] = [
        {"x": cor_x, "y": cor_y_pos, "expected": float(np.cov(cor_x, cor_y_pos, ddof=1)[0, 1])},
        {"x": x_noise, "y": y_noise, "expected": float(np.cov(x_noise, y_noise, ddof=1)[0, 1])},
    ]

    Xm = np.array(X_mat)
    data["cov_matrix"] = {
        "X": X_mat,
        "expected": np.cov(Xm, rowvar=False, ddof=1).tolist(),
    }

    data["cor_matrix"] = {
        "X": X_mat,
        "expected": np.corrcoef(Xm, rowvar=False).tolist(),
    }

    _write_json("descriptive.json", data)
    n_cases = sum(len(v) if isinstance(v, list) else 1 for v in data.values())
    print(f"  descriptive.json: {n_cases} test groups across {len(data)} functions")


def gen_htest():
    """Generate reference values for Wave 4 parametric hypothesis tests."""
    rng = np.random.default_rng(42)
    data = {}

    # ----- t-tests -----
    x1 = [1.0, 2.0, 3.0, 4.0, 5.0]
    x2 = rng.standard_normal(30).tolist()
    x_norm0 = rng.standard_normal(50).tolist()
    x_norm2 = (np.array(rng.standard_normal(50)) + 2.0).tolist()
    paired_x = [10.0, 12.0, 9.0, 11.0, 13.0, 14.0, 12.0, 11.0]
    paired_y = [9.5, 11.5, 8.5, 10.5, 12.5, 13.0, 11.5, 10.5]

    def ttest1_ref(x, mu0):
        res = st.ttest_1samp(x, mu0)
        ci = res.confidence_interval(confidence_level=0.95)
        return {"statistic": float(res.statistic), "p_value": float(res.pvalue),
                "df": float(len(x) - 1), "ci_lo": float(ci.low), "ci_hi": float(ci.high)}

    def ttest2_ref(x, y):
        res = st.ttest_ind(x, y, equal_var=True)
        ci = res.confidence_interval(confidence_level=0.95)
        return {"statistic": float(res.statistic), "p_value": float(res.pvalue),
                "df": float(len(x) + len(y) - 2), "ci_lo": float(ci.low), "ci_hi": float(ci.high)}

    def welch_ref(x, y):
        res = st.ttest_ind(x, y, equal_var=False)
        ci = res.confidence_interval(confidence_level=0.95)
        return {"statistic": float(res.statistic), "p_value": float(res.pvalue),
                "df": float(res.df), "ci_lo": float(ci.low), "ci_hi": float(ci.high)}

    def ttest_paired_ref(x, y):
        res = st.ttest_rel(x, y)
        ci = res.confidence_interval(confidence_level=0.95)
        return {"statistic": float(res.statistic), "p_value": float(res.pvalue),
                "df": float(len(x) - 1), "ci_lo": float(ci.low), "ci_hi": float(ci.high)}

    data["ttest1"] = [
        {"x": x1, "mu0": 3.0, **ttest1_ref(x1, 3.0)},
        {"x": x1, "mu0": 5.0, **ttest1_ref(x1, 5.0)},
        {"x": x2, "mu0": 0.0, **ttest1_ref(x2, 0.0)},
        {"x": x2, "mu0": 0.5, **ttest1_ref(x2, 0.5)},
    ]
    data["ttest2"] = [
        {"x": x_norm0, "y": x_norm2, **ttest2_ref(x_norm0, x_norm2)},
        {"x": x1, "y": [2.0, 3.0, 4.0, 5.0, 6.0], **ttest2_ref(x1, [2.0, 3.0, 4.0, 5.0, 6.0])},
    ]
    data["welch"] = [
        {"x": x_norm0, "y": x_norm2, **welch_ref(x_norm0, x_norm2)},
        {"x": x1, "y": [2.0, 3.0, 4.0, 5.0, 6.0], **welch_ref(x1, [2.0, 3.0, 4.0, 5.0, 6.0])},
        {"x": x_norm0, "y": rng.standard_normal(80).tolist(),
         "_meta": "different n"},
    ]
    # populate the placeholder
    data["welch"][2].update(welch_ref(data["welch"][2]["x"], data["welch"][2]["y"]))
    del data["welch"][2]["_meta"]

    data["ttest_paired"] = [
        {"x": paired_x, "y": paired_y, **ttest_paired_ref(paired_x, paired_y)},
    ]

    # ----- F-test for variance ratio -----
    def ftest_ref(x, y):
        vx = np.var(x, ddof=1)
        vy = np.var(y, ddof=1)
        F = vx / vy
        df1, df2 = len(x) - 1, len(y) - 1
        cdf = st.f.cdf(F, df1, df2)
        pval = 2.0 * min(cdf, 1.0 - cdf)
        # CI for variance ratio
        f_lo = st.f.ppf(0.025, df1, df2)
        f_hi = st.f.ppf(0.975, df1, df2)
        ci_lo = F / f_hi
        ci_hi = F / f_lo
        return {"statistic": float(F), "df1": df1, "df2": df2, "p_value": float(pval),
                "ci_lo": float(ci_lo), "ci_hi": float(ci_hi)}

    data["ftest"] = [
        {"x": x_norm0, "y": x_norm2, **ftest_ref(x_norm0, x_norm2)},
        {"x": x1, "y": [10.0, 11.0, 9.0, 12.0, 8.0], **ftest_ref(x1, [10.0, 11.0, 9.0, 12.0, 8.0])},
    ]

    # ----- Chi-squared -----
    def gof_ref(obs, exp):
        # scipy.stats.chisquare needs sum(obs) == sum(exp)
        res = st.chisquare(obs, f_exp=exp)
        return {"statistic": float(res.statistic), "df": len(obs) - 1,
                "p_value": float(res.pvalue)}

    def ind_ref(table):
        chi2, p, dof, _ = st.chi2_contingency(table)
        return {"statistic": float(chi2), "df": int(dof), "p_value": float(p)}

    # scipy.chisquare insists sum(obs) == sum(exp) exactly, so choose totals
    # that divide evenly into k categories.
    obs1 = [10.0, 12.0, 11.0, 9.0, 13.0, 17.0]   # sum 72, k=6, expected=12 each
    exp1 = [12.0] * 6
    obs2 = [27.0, 30.0, 45.0]                    # sum 102, k=3, expected=34 each
    exp2 = [34.0] * 3
    obs3 = [85.0, 95.0, 110.0, 90.0]             # sum 380, k=4, expected=95 each
    exp3 = [95.0] * 4
    data["chisq_gof"] = [
        {"observed": obs1, "expected": exp1, **gof_ref(obs1, exp1)},
        {"observed": obs2, "expected": exp2, **gof_ref(obs2, exp2)},
        {"observed": obs3, "expected": exp3, **gof_ref(obs3, exp3)},
    ]

    table_2x2 = [[10, 15], [20, 25]]
    table_3x3 = [[10, 20, 15], [12, 18, 20], [15, 22, 18]]
    table_2x2_zero = [[10, 0], [5, 20]]
    table_3x2_zero = [[2, 1], [1, 1], [0, 1]]
    data["chisq_ind"] = [
        {"table": table_2x2, **ind_ref(table_2x2)},
        {"table": table_3x3, **ind_ref(table_3x3)},
        {"table": table_2x2_zero, **ind_ref(table_2x2_zero)},
        {"table": table_3x2_zero, **ind_ref(table_3x2_zero)},
    ]

    # ----- ANOVA -----
    def anova1_ref(y, grp):
        groups_split = {}
        for yi, gi in zip(y, grp):
            groups_split.setdefault(gi, []).append(yi)
        res = st.f_oneway(*groups_split.values())
        k = len(groups_split)
        n = len(y)
        return {"statistic": float(res.statistic), "df1": k - 1, "df2": n - k,
                "p_value": float(res.pvalue)}

    anova_y = (10 * [5.0]) + (10 * [10.0]) + (10 * [15.0])
    # add noise so the F-stat is finite
    anova_y = [v + n for v, n in zip(anova_y, rng.standard_normal(30).tolist())]
    anova_grp = (10 * [1]) + (10 * [2]) + (10 * [3])

    anova2_y = rng.standard_normal(60).tolist()
    anova2_grp = (15 * [1]) + (15 * [2]) + (15 * [3]) + (15 * [4])

    data["anova1"] = [
        {"y": anova_y, "grp": anova_grp, **anova1_ref(anova_y, anova_grp)},
        {"y": anova2_y, "grp": anova2_grp, **anova1_ref(anova2_y, anova2_grp)},
    ]

    # ----- Correlation test -----
    def cortest_ref(x, y):
        res = st.pearsonr(x, y)
        n = len(x)
        r = res.statistic
        # t = r * sqrt(n-2) / sqrt(1 - r^2)
        tstat = r * np.sqrt(n - 2) / np.sqrt(1.0 - r * r)
        # Fisher z CI
        z = np.arctanh(r)
        se_z = 1.0 / np.sqrt(n - 3)
        z_crit = st.norm.ppf(0.975)
        z_lo = z - z_crit * se_z
        z_hi = z + z_crit * se_z
        ci_lo = np.tanh(z_lo)
        ci_hi = np.tanh(z_hi)
        return {"r": float(r), "statistic": float(tstat),
                "df": n - 2, "p_value": float(res.pvalue),
                "ci_lo": float(ci_lo), "ci_hi": float(ci_hi)}

    cor_x = list(range(100))
    cor_y = (np.array(cor_x) + rng.standard_normal(100) * 5.0).tolist()
    cor_x2 = rng.standard_normal(50).tolist()
    cor_y2 = rng.standard_normal(50).tolist()

    data["cortest"] = [
        {"x": cor_x, "y": cor_y, **cortest_ref(cor_x, cor_y)},
        {"x": cor_x2, "y": cor_y2, **cortest_ref(cor_x2, cor_y2)},
    ]

    # ----- Proportion test -----
    def proptest_ref(x, n, p0):
        from statsmodels.stats.proportion import proportion_confint
        phat = x / n
        se = np.sqrt(p0 * (1 - p0) / n)
        z = (phat - p0) / se
        p = 2.0 * (1.0 - st.norm.cdf(abs(z)))
        # Wilson CI via statsmodels
        ci_lo, ci_hi = proportion_confint(x, n, alpha=0.05, method='wilson')
        return {"statistic": float(z), "p_value": float(p),
                "ci_lo": float(ci_lo), "ci_hi": float(ci_hi)}

    data["proptest"] = [
        {"x": 60, "n": 100, "p0": 0.5, **proptest_ref(60, 100, 0.5)},
        {"x": 45, "n": 100, "p0": 0.5, **proptest_ref(45, 100, 0.5)},
        {"x": 530, "n": 1000, "p0": 0.5, **proptest_ref(530, 1000, 0.5)},
    ]

    # ----- One-sided alternatives (wave 9a) -----
    # Separate generator so the draws above, and the committed values, stay reproducible.
    rng_alt = np.random.default_rng(9)

    def finite_ci(res, alt):
        ci = res.confidence_interval(confidence_level=0.95)
        return {"ci_lo": float(ci.low)} if alt == "greater" else {"ci_hi": float(ci.high)}

    def ttest1_alt_ref(x, mu0, a):
        res = st.ttest_1samp(x, mu0, alternative=a)
        return {"statistic": float(res.statistic), "p_value": float(res.pvalue),
                "df": float(len(x) - 1), **finite_ci(res, a)}

    def ttest2_alt_ref(x, y, a):
        res = st.ttest_ind(x, y, equal_var=True, alternative=a)
        return {"statistic": float(res.statistic), "p_value": float(res.pvalue),
                "df": float(len(x) + len(y) - 2), **finite_ci(res, a)}

    def welch_alt_ref(x, y, a):
        res = st.ttest_ind(x, y, equal_var=False, alternative=a)
        return {"statistic": float(res.statistic), "p_value": float(res.pvalue),
                "df": float(res.df), **finite_ci(res, a)}

    def ttest_paired_alt_ref(x, y, a):
        res = st.ttest_rel(x, y, alternative=a)
        return {"statistic": float(res.statistic), "p_value": float(res.pvalue),
                "df": float(len(x) - 1), **finite_ci(res, a)}

    def ftest_alt_ref(x, y, a):
        F = np.var(x, ddof=1) / np.var(y, ddof=1)
        df1, df2 = len(x) - 1, len(y) - 1
        if a == "greater":
            p, ci = st.f.sf(F, df1, df2), {"ci_lo": float(F / st.f.ppf(0.95, df1, df2))}
        else:
            p, ci = st.f.cdf(F, df1, df2), {"ci_hi": float(F / st.f.ppf(0.05, df1, df2))}
        return {"statistic": float(F), "df1": df1, "df2": df2, "p_value": float(p), **ci}

    def cortest_alt_ref(x, y, a):
        res = st.pearsonr(x, y, alternative=a)
        n = len(x)
        r = res.statistic
        return {"r": float(r), "statistic": float(r * np.sqrt(n - 2) / np.sqrt(1.0 - r * r)),
                "df": n - 2, "p_value": float(res.pvalue), **finite_ci(res, a)}

    def proptest_alt_ref(k, n, p0, a):
        z = (k / n - p0) / np.sqrt(p0 * (1 - p0) / n)
        p = st.norm.sf(z) if a == "greater" else st.norm.cdf(z)
        ci = st.binomtest(k, n, p0, alternative=a).proportion_ci(0.95, "wilson")
        return {"statistic": float(z), "p_value": float(p),
                **({"ci_lo": float(ci.low)} if a == "greater" else {"ci_hi": float(ci.high)})}

    x_a = rng_alt.standard_normal(12).tolist()
    y_a = (rng_alt.standard_normal(15) * 1.5 + 0.5).tolist()
    pa_x = rng_alt.standard_normal(10).tolist()
    pa_y = (np.array(pa_x) - 0.4 + rng_alt.standard_normal(10) * 0.6).tolist()
    pb_x = rng_alt.standard_normal(14).tolist()
    pb_y = (np.array(pb_x) + 0.2 + rng_alt.standard_normal(14)).tolist()
    ft_x = (rng_alt.standard_normal(14) * 1.4).tolist()
    ft_y = rng_alt.standard_normal(9).tolist()
    ca_x = rng_alt.standard_normal(30).tolist()
    ca_y = (np.array(ca_x) * 0.3 + rng_alt.standard_normal(30)).tolist()
    y15 = [2.0, 3.0, 4.0, 5.0, 6.0]

    data["ttest1_alt"] = alt_cases(
        [{"x": x1, "mu0": 5.0}, {"x": x2, "mu0": 0.0}], ttest1_alt_ref)
    data["ttest2_alt"] = alt_cases(
        [{"x": x1, "y": y15}, {"x": x_a, "y": y_a}], ttest2_alt_ref)
    data["welch_alt"] = alt_cases(
        [{"x": x1, "y": y15}, {"x": x_norm0, "y": data["welch"][2]["y"]}], welch_alt_ref)
    data["ttest_paired_alt"] = alt_cases(
        [{"x": pa_x, "y": pa_y}, {"x": pb_x, "y": pb_y}], ttest_paired_alt_ref)
    data["ftest_alt"] = alt_cases(
        [{"x": x_norm0, "y": x_norm2}, {"x": ft_x, "y": ft_y}], ftest_alt_ref)
    data["cortest_alt"] = alt_cases(
        [{"x": cor_x2, "y": cor_y2}, {"x": ca_x, "y": ca_y}], cortest_alt_ref)
    data["proptest_alt"] = alt_cases(
        [{"x": 60, "n": 100, "p0": 0.5}, {"x": 45, "n": 100, "p0": 0.5}, {"x": 530, "n": 1000, "p0": 0.5}],
        proptest_alt_ref)

    _write_json("htest.json", data)
    n_cases = sum(len(v) for v in data.values())
    print(f"  htest.json: {n_cases} test groups across {len(data)} functions")


def gen_nonparam():
    """Generate reference values for Wave 5 nonparametric tests."""
    rng = np.random.default_rng(42)
    data = {}

    # Test samples
    x_norm = rng.standard_normal(50).tolist()
    y_norm = rng.standard_normal(50).tolist()
    y_shift = (np.array(rng.standard_normal(50)) + 1.5).tolist()
    x_small = [3.0, 5.0, 7.0, 9.0, 11.0]
    y_small = [4.0, 6.0, 8.0, 10.0, 12.0]
    x_ties = [1.0, 2.0, 2.0, 3.0, 3.0, 3.0, 4.0, 5.0]
    y_ties = [2.0, 2.0, 3.0, 4.0, 4.0, 5.0, 6.0, 7.0]

    # Paired samples for Wilcoxon
    paired_x = rng.standard_normal(30).tolist()
    paired_y = (np.array(paired_x) + 0.5 + rng.standard_normal(30) * 0.2).tolist()
    paired_x_ties = [10.0, 12.0, 9.0, 11.0, 13.0, 14.0, 12.0, 11.0, 10.0, 12.0]
    paired_y_ties = [9.5, 11.5, 9.0, 10.5, 12.5, 13.0, 11.5, 10.5, 9.5, 11.5]

    # ----- KS test -----
    # NOTE: scipy.ks_2samp(method='asymp') actually uses kstwo.sf (the FINITE-n
    # Kolmogorov-Smirnov distribution), not the limiting Kolmogorov SF that the
    # plan calls for. We reference scipy.special.kolmogorov (the limiting form,
    # SF(y) = 2 sum (-1)^(k-1) exp(-2 k^2 y^2)) directly so the q impl can match.
    def ks_ref(x, y):
        nx, ny = len(x), len(y)
        x_arr, y_arr = np.array(x), np.array(y)
        # Match the q impl's D computation on the pooled support
        pooled = np.unique(np.concatenate([x_arr, y_arr]))
        fx = np.array([(x_arr <= t).mean() for t in pooled])
        fy = np.array([(y_arr <= t).mean() for t in pooled])
        d = float(np.max(np.abs(fx - fy)))
        en = np.sqrt(nx * ny / (nx + ny))
        pval = float(sp.kolmogorov(en * d))
        return {"statistic": d, "p_value": max(0.0, min(1.0, pval))}

    data["ks"] = [
        {"x": x_norm, "y": y_norm, **ks_ref(x_norm, y_norm)},
        {"x": x_norm, "y": y_shift, **ks_ref(x_norm, y_shift)},
        {"x": x_small, "y": y_small, **ks_ref(x_small, y_small)},
    ]

    # ----- Mann-Whitney U -----
    def mw_ref(x, y):
        res = st.mannwhitneyu(x, y, alternative="two-sided",
                              method="asymptotic", use_continuity=True)
        return {"statistic": float(res.statistic), "p_value": float(res.pvalue)}

    data["mannwhitney"] = [
        {"x": x_norm, "y": y_norm, **mw_ref(x_norm, y_norm)},
        {"x": x_norm, "y": y_shift, **mw_ref(x_norm, y_shift)},
        {"x": x_small, "y": y_small, **mw_ref(x_small, y_small)},
        {"x": x_ties, "y": y_ties, **mw_ref(x_ties, y_ties)},
    ]

    # ----- Wilcoxon signed-rank -----
    def wcx_ref(x, y):
        # scipy returns min(W+, W-) as statistic in two-sided mode; we will
        # match by storing both W+ and the scipy statistic.
        res = st.wilcoxon(x, y, alternative="two-sided", method="approx",
                          correction=True, zero_method="wilcox")
        d = np.array(x) - np.array(y)
        d = d[d != 0]
        ranks_abs = st.rankdata(np.abs(d))
        w_plus = float(np.sum(ranks_abs[d > 0]))
        return {"statistic": float(res.statistic), "w_plus": w_plus,
                "p_value": float(res.pvalue)}

    data["wilcoxon"] = [
        {"x": paired_x, "y": paired_y, **wcx_ref(paired_x, paired_y)},
        {"x": paired_x_ties, "y": paired_y_ties, **wcx_ref(paired_x_ties, paired_y_ties)},
    ]

    # ----- Shapiro-Wilk -----
    def shapiro_ref(x):
        res = st.shapiro(x)
        return {"statistic": float(res.statistic), "p_value": float(res.pvalue)}

    sw_norm15 = rng.standard_normal(15).tolist()
    sw_norm30 = rng.standard_normal(30).tolist()
    sw_norm100 = rng.standard_normal(100).tolist()
    sw_unif50 = rng.uniform(-1, 1, 50).tolist()
    sw_exp50 = rng.exponential(1.0, 50).tolist()

    data["shapiro"] = [
        {"x": sw_norm15, **shapiro_ref(sw_norm15)},
        {"x": sw_norm30, **shapiro_ref(sw_norm30)},
        {"x": sw_norm100, **shapiro_ref(sw_norm100)},
        {"x": sw_unif50, **shapiro_ref(sw_unif50)},
        {"x": sw_exp50, **shapiro_ref(sw_exp50)},
    ]

    # Add small-sample Shapiro-Wilk cases (n in [4, 11]) for Wave 8 Gap B2
    sw_small_samples = {
        4: rng.standard_normal(4).tolist(),
        5: rng.standard_normal(5).tolist(),
        6: rng.standard_normal(6).tolist(),
        7: rng.standard_normal(7).tolist(),
        8: rng.standard_normal(8).tolist(),
        9: rng.standard_normal(9).tolist(),
        10: rng.standard_normal(10).tolist(),
        11: rng.standard_normal(11).tolist(),
    }
    data["shapiro_small"] = [
        {"n": n, "x": x, **shapiro_ref(x)}
        for n, x in sw_small_samples.items()
    ]
    # Also add edge cases: uniform and exponential for small n
    sw_unif8 = rng.uniform(-1, 1, 8).tolist()
    sw_exp10 = rng.exponential(1.0, 10).tolist()
    data["shapiro_small"].extend([
        {"n": 8, "x": sw_unif8, **shapiro_ref(sw_unif8)},
        {"n": 10, "x": sw_exp10, **shapiro_ref(sw_exp10)},
    ])

    # ----- Jarque-Bera -----
    def jb_ref(x):
        res = st.jarque_bera(x)
        return {"statistic": float(res.statistic), "df": 2,
                "p_value": float(res.pvalue)}

    data["jarque_bera"] = [
        {"x": rng.standard_normal(100).tolist(),
         **jb_ref(rng.standard_normal(100).tolist())},
        # NOTE: above generates fresh samples for each call; instead use the
        # same sample for x and ref:
    ]
    jb_samples = [
        rng.standard_normal(100).tolist(),
        rng.exponential(1.0, 100).tolist(),
        rng.standard_normal(500).tolist(),
        list(range(20)),
    ]
    data["jarque_bera"] = [{"x": s, **jb_ref(s)} for s in jb_samples]

    # ----- One-sided alternatives (wave 9b) -----
    rng_alt = np.random.default_rng(9)

    def ks_alt_ref(x, y, a):
        res = st.ks_2samp(x, y, alternative=a, method="asymp")
        return {"statistic": float(res.statistic), "p_value": float(res.pvalue)}

    def mw_alt_ref(x, y, a):
        res = st.mannwhitneyu(x, y, alternative=a, method="asymptotic", use_continuity=True)
        return {"statistic": float(res.statistic), "p_value": float(res.pvalue)}

    def wcx_alt_ref(x, y, a):
        res = st.wilcoxon(x, y, alternative=a, method="approx", correction=True,
                          zero_method="wilcox")
        d = np.array(x) - np.array(y)
        d = d[d != 0]
        w_plus = float(np.sum(st.rankdata(np.abs(d))[d > 0]))
        if float(res.statistic) != w_plus:
            raise ValueError(f"wilcoxon statistic {res.statistic} != W+ {w_plus} ({a})")
        return {"statistic": w_plus, "p_value": float(res.pvalue)}

    pw_x = rng_alt.standard_normal(14).tolist()
    pw_y = (np.array(pw_x) + 0.3 + rng_alt.standard_normal(14) * 0.8).tolist()
    ks_a = rng_alt.standard_normal(12).tolist()
    ks_b = (rng_alt.standard_normal(20) + 0.4).tolist()
    ks_c = (rng_alt.standard_normal(22) * 1.2).tolist()
    ks_d = (rng_alt.standard_normal(11) + 0.3).tolist()

    data["ks_alt"] = alt_cases(
        [{"x": x_norm, "y": y_norm}, {"x": ks_a, "y": ks_b}, {"x": ks_c, "y": ks_d}], ks_alt_ref)
    data["mannwhitney_alt"] = alt_cases(
        [{"x": x_norm, "y": y_norm}, {"x": x_small, "y": y_small}, {"x": x_ties, "y": y_ties}],
        mw_alt_ref)
    data["wilcoxon_alt"] = alt_cases(
        [{"x": paired_x_ties, "y": paired_y_ties}, {"x": pw_x, "y": pw_y}], wcx_alt_ref)

    # ----- Two-sided p-value at the null centre (U1 = mu, W+ = mu) -----
    # R and scipy both give exactly 1 here.
    centre = []
    for test, x, y in (("mannwhitney", [1.0, 4.0], [2.0, 3.0]),
                       ("wilcoxon", [1.0, 2.0, -3.0], [0.0, 0.0, 0.0])):
        p = r_wilcox(x, y, test == "wilcoxon", "two.sided")["p_value"]
        if p != 1.0 or (mw_ref(x, y) if test == "mannwhitney" else wcx_ref(x, y))["p_value"] != 1.0:
            raise ValueError(f"{test} centre case: expected p = 1 from R and scipy")
        centre.append({"test": test, "x": x, "y": y, "p_value": p})
    data["two_sided_centre"] = centre

    # ----- Hodges-Lehmann CI and estimate, from R (wave 10) -----
    def hl_cases(inputs, paired):
        out = []
        for inp in inputs:
            x, y = inp["x"], inp["y"]
            # R's exact path (used for an even-N estimate) needs no ties in
            # the ranked values: |d| when paired, the pooled sample otherwise.
            if paired:
                d = np.array(x) - np.array(y)
                vals = np.abs(d[d != 0])
                n_w = len(vals) * (len(vals) + 1) // 2
            else:
                vals = np.concatenate([x, y])
                n_w = len(x) * len(y)
            ties = len(np.unique(vals)) < len(vals)
            if n_w % 2:
                est = r_wilcox(x, y, paired, "two.sided")["estimate"]
            elif not ties:
                est = r_wilcox(x, y, paired, "two.sided", exact=True)["estimate"]
            else:
                est = None  # R's estimate is arbitrary inside its zero interval
            for a in ("two.sided", "less", "greater"):
                r = r_wilcox(x, y, paired, a)
                row = {"x": x, "y": y, "alt": a, "ci_null": r["ci_null"],
                       **{k: r[k] for k in ("ci_lo", "ci_hi") if k in r}}
                if est is not None:
                    row["estimate"] = est
                out.append(row)
        return out

    mw_tie_x = rng_alt.integers(0, 6, 7).astype(float).tolist()
    mw_tie_y = rng_alt.integers(1, 7, 9).astype(float).tolist()
    data["mannwhitney_hl"] = hl_cases(
        [{"x": x_norm, "y": y_norm}, {"x": x_small, "y": y_small},
         {"x": x_ties, "y": y_ties}, {"x": [1.0, 4.0], "y": [2.0, 3.0]},
         {"x": mw_tie_x, "y": mw_tie_y},
         # Cross-sample ties: the bound moves if sig uses pooled ties.
         {"x": [1.0, 2.0, 3.0, 1.0, 2.0, 1.0, 3.0, 2.0, 3.0, 0.0, 5.0],
          "y": [6.0, 5.0, 2.0, 4.0, 3.0, 1.0, 1.0]}], paired=False)

    pe_x = rng_alt.standard_normal(12).tolist()
    pe_y = (np.array(pe_x) - 0.3 + rng_alt.standard_normal(12) * 0.7).tolist()
    # d = x - y has +-0.5 and +-1.0 (the bound moves if sig uses |d| ties)
    # and one zero difference, which is dropped before the CI.
    pt_d = [0.5, -0.5, -1.0, 0.5, -0.5, -0.5, -0.5, -1.0, -1.0, -0.5, 3.0, -0.5, 2.5, 0.0]
    data["wilcoxon_hl"] = hl_cases(
        [{"x": paired_x, "y": paired_y},             # n=30, odd N, no ties
         {"x": pw_x, "y": pw_y},                     # n=14
         {"x": pe_x, "y": pe_y},                     # n=12, even N, no ties
         {"x": [10.0 + v for v in pt_d], "y": [10.0] * len(pt_d)},
         {"x": paired_x_ties, "y": paired_y_ties},   # R lowers the level: null bounds
         # R tests less against z(0.975): W(max d) = -1.888 fails it, z(0.95) would not
         {"x": [-1.3, 0.6, 0.7, -0.3, -0.4, 0.1], "y": [0.0] * 6},
         {"x": [2.0, 2.0, 2.0], "y": [1.0, 1.0, 1.0]},  # all d equal: R gives NaN
         # two.sided check fails only with R's sign(zd) correction at the extremes
         {"x": [1.5, 1.0, 1.5, 1.0, -0.5, -1.5, 1.5], "y": [0.0] * 7}],
        paired=True)

    _write_json("nonparam.json", data)
    n_cases = sum(len(v) for v in data.values())
    print(f"  nonparam.json: {n_cases} test groups across {len(data)} functions")


def dw_monte_carlo_pvalue(X, dw_stat, draws=400_000, seed=20260101):
    """P(DW <= dw_stat) under H0 by simulation: e = M eps, eps ~ N(0, I).

    Returns (p, standard error). Independent of any moment approximation.
    """
    n = X.shape[0]
    rng = np.random.default_rng(seed)
    M = np.eye(n) - X @ np.linalg.solve(X.T @ X, X.T)
    e = rng.standard_normal((draws, n)) @ M
    d = (np.diff(e, axis=1)**2).sum(axis=1) / (e**2).sum(axis=1)
    p = float(np.mean(d <= dw_stat))
    return p, float(np.sqrt(p * (1 - p) / draws))


def dw_exact_pvalue(X, dw_stat):
    """P(DW <= dw_stat) under H0 by Imhof (1961) inversion over the eigenvalues
    of M A M. Agrees with lmtest's exact Pan p-value to 1e-13 at n=30.
    """
    from scipy.integrate import quad
    n, p = X.shape
    M = np.eye(n) - X @ np.linalg.solve(X.T @ X, X.T)
    D = np.diff(np.eye(n), axis=0)
    c = np.sort(np.linalg.eigvalsh(M @ D.T @ D @ M))[p:] - dw_stat

    def integrand(u):
        log_rho = 0.25 * np.log1p((c * u)**2).sum()
        return np.sin(0.5 * np.arctan(c * u).sum()) * np.exp(-log_rho) / u

    val, _ = quad(integrand, 0, np.inf, limit=2000, epsabs=1e-13)
    return 0.5 - val / np.pi


def r_dwtest_pvalue(X, y, alternative="greater"):
    """p-value from R lmtest::dwtest(alternative=), default method; greater is P(DW <= d).

    Pan's exact method below n=100, a normal approximation above.
    """
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "d.csv"
        np.savetxt(path, np.column_stack([y, X[:, 1:]]), delimiter=",")
        code = (
            "args<-commandArgs(trailingOnly=TRUE);"
            "suppressMessages(library(lmtest));"
            "d<-read.csv(args[1],header=FALSE);"
            "m<-lm(V1~.,data=d);"
            "cat(format(dwtest(m,alternative=args[2])$p.value,digits=15))"
        )
        out = subprocess.run(
            ["Rscript", "--vanilla", "-e", code, str(path), str(alternative)],
            capture_output=True, text=True, check=True,
        ).stdout
        return float(out)


def gen_diagnostics():
    """Generate reference values for Wave 6 regression diagnostics."""
    import statsmodels.api as sm
    from statsmodels.stats.diagnostic import het_breuschpagan, het_white
    from statsmodels.stats.outliers_influence import variance_inflation_factor
    from statsmodels.stats.stattools import durbin_watson

    rng = np.random.default_rng(42)
    n = 30
    p_nonconst = 3
    # Build design matrix with intercept + 3 predictors, then deliberately
    # introduce one high-leverage point and one outlier to exercise the
    # influence diagnostics.
    X_raw = rng.standard_normal((n, p_nonconst))
    X_raw[5, :] *= 4.0  # high leverage row
    X = np.hstack([np.ones((n, 1)), X_raw])
    true_beta = np.array([1.5, 0.7, -0.4, 1.1])
    y = X @ true_beta + rng.standard_normal(n) * 0.5
    y[10] += 4.0  # outlier on the response

    model = sm.OLS(y, X).fit()
    infl = model.get_influence()

    data = {}
    data["dataset"] = {
        "X": X.tolist(),
        "y": y.tolist(),
        "beta": model.params.tolist(),
        "residuals": model.resid.tolist(),
        "fitted": model.fittedvalues.tolist(),
        "leverage": infl.hat_matrix_diag.tolist(),
        "n": int(n),
        "p": int(X.shape[1]),
        "rss": float(model.ssr),
        "tss": float(model.centered_tss),
    }

    # VIF: statsmodels returns VIF per column including intercept; we skip
    # the intercept column (R `car::vif` convention, matches the plan).
    data["vif"] = [float(variance_inflation_factor(X, i))
                   for i in range(1, X.shape[1])]

    data["cooks_distance"] = infl.cooks_distance[0].tolist()
    data["dffits"] = infl.dffits[0].tolist()
    data["dfbetas"] = infl.dfbetas.tolist()

    data["durbin_watson"] = float(durbin_watson(model.resid))

    # Independent references: lmtest::dwtest (exact Pan at n=30) and simulation.
    data["durbin_watson_pvalue"] = r_dwtest_pvalue(X, y)
    mc_p, mc_se = dw_monte_carlo_pvalue(X, data["durbin_watson"])
    data["durbin_watson_pvalue_mc"] = {"p": mc_p, "se": mc_se}

    # n=1000 case: AR(1) errors so the p-value is not saturated at 0 or 1.
    # Guards the trace-based moments in .diag.durbin_watson at large n. lmtest
    # cannot serve here: its exact method fails at n=1000 and its normal
    # approximation is 3.7e-5 off, so the reference is the Imhof exact value.
    nl = 1000
    Xl = np.hstack([np.ones((nl, 1)), rng.standard_normal((nl, 2))])
    el = np.zeros(nl)
    for i in range(1, nl):
        el[i] = 0.05 * el[i - 1] + rng.standard_normal()
    yl = Xl @ np.array([1.0, 2.0, -1.0]) + el
    ml = sm.OLS(yl, Xl).fit()
    dwl = float(durbin_watson(ml.resid))
    data["durbin_watson_large"] = {
        "X": Xl[:, 1:].tolist(), "y": yl.tolist(), "durbin_watson": dwl,
        "exact_pvalue": dw_exact_pvalue(Xl, dwl),
    }

    # Alternatives (wave 10). n=30: lmtest exact, the independent check of the
    # less / two.sided transforms. n=1000: the Imhof value P with lmtest's
    # definitions less = 1 - P, two.sided = 2 min(P, 1 - P).
    pl = data["durbin_watson_large"]["exact_pvalue"]
    data["durbin_watson_alt"] = {
        "n30": {a: r_dwtest_pvalue(X, y, a) for a in ("greater", "less", "two.sided")},
        "n1000": {"greater": pl, "less": 1 - pl, "two.sided": 2 * min(pl, 1 - pl)},
    }

    bp = het_breuschpagan(model.resid, X)
    # statsmodels het_breuschpagan returns (lm_stat, lm_pvalue, fvalue, f_pvalue)
    data["breusch_pagan"] = {"statistic": float(bp[0]), "df": X.shape[1] - 1,
                             "p_value": float(bp[1])}

    wh = het_white(model.resid, X)
    i0_w, i1_w = np.triu_indices(X.shape[1])
    wh_df = int(np.linalg.matrix_rank(X[:, i0_w] * X[:, i1_w]) - 1)
    data["white_test"] = {"statistic": float(wh[0]), "df": wh_df,
                          "p_value": float(wh[1])}

    data["rsquared"] = {"rsq": float(model.rsquared),
                        "adj_rsq": float(model.rsquared_adj)}
    data["aic"] = float(model.aic)
    data["bic"] = float(model.bic)

    # Jarque-Bera on residuals via the same Wave 5 scipy.stats reference,
    # except we use biased moments (matches scipy.stats.jarque_bera).
    jb_res = st.jarque_bera(model.resid)
    data["jarque_bera"] = {"statistic": float(jb_res.statistic),
                           "df": 2, "p_value": float(jb_res.pvalue)}

    # Ill-conditioned Longley dataset (cond(X) ~ 4.9e9): guards QR OLS precision
    longley = sm.datasets.longley.load()
    X_long = sm.add_constant(np.asarray(longley.exog, dtype=float))
    y_long = np.asarray(longley.endog, dtype=float)
    m_long = sm.OLS(y_long, X_long).fit()
    infl_long = m_long.get_influence()
    bp_long = het_breuschpagan(m_long.resid, X_long)
    wh_long = het_white(m_long.resid, X_long)
    i0_l, i1_l = np.triu_indices(X_long.shape[1])
    wh_long_df = int(np.linalg.matrix_rank(X_long[:, i0_l] * X_long[:, i1_l]) - 1)
    data["longley"] = {
        "X": X_long.tolist(),
        "y": y_long.tolist(),
        "beta": m_long.params.tolist(),
        "residuals": m_long.resid.tolist(),
        "fitted": m_long.fittedvalues.tolist(),
        "leverage": infl_long.hat_matrix_diag.tolist(),
        "XtX_inv": m_long.normalized_cov_params.tolist(),
        "dfbetas": infl_long.dfbetas.tolist(),
        "rss": float(m_long.ssr),
        "cooks_distance": infl_long.cooks_distance[0].tolist(),
        "breusch_pagan": {"statistic": float(bp_long[0]), "df": X_long.shape[1] - 1,
                          "p_value": float(bp_long[1])},
        "white_test": {"statistic": float(wh_long[0]), "df": wh_long_df,
                       "p_value": float(wh_long[1])},
    }

    # Genuinely near-collinear design (cond(X) ~ 2e8, cond(X'X) ~ 1e16):
    # normal equations fail catastrophically on XtX_inv, leverage, dfbetas, and BP.
    rng_nc = np.random.default_rng(202612)
    n_nc = 40
    x1_nc = rng_nc.standard_normal(n_nc)
    x2_nc = rng_nc.standard_normal(n_nc)
    X_nc = np.column_stack([np.ones(n_nc), x1_nc, x1_nc + 1e-8 * x2_nc])
    y_nc = 1.0 + 2.0 * x1_nc - 3.0 * (x1_nc + 1e-8 * x2_nc) + rng_nc.standard_normal(n_nc) * (0.5 + np.abs(x1_nc))
    m_nc = sm.OLS(y_nc, X_nc).fit()
    infl_nc = m_nc.get_influence()
    bp_nc = het_breuschpagan(m_nc.resid, X_nc)
    data["near_collinear"] = {
        "X": X_nc.tolist(),
        "y": y_nc.tolist(),
        "beta": m_nc.params.tolist(),
        "leverage": infl_nc.hat_matrix_diag.tolist(),
        "XtX_inv": m_nc.normalized_cov_params.tolist(),
        "dfbetas": infl_nc.dfbetas.tolist(),
        "breusch_pagan": {"statistic": float(bp_nc[0]), "df": X_nc.shape[1] - 1,
                          "p_value": float(bp_nc[1])},
    }

    # White's test with a 0/1 binary regressor (d^2 = d -> rank-deficient auxiliary X)
    rng_wb = np.random.default_rng(77)
    n_wb = 60
    x_wb = rng_wb.standard_normal(n_wb)
    d_wb = rng_wb.integers(0, 2, n_wb).astype(float)
    X_wb = np.column_stack([np.ones(n_wb), x_wb, d_wb])
    y_wb = 1.0 + 2.0 * x_wb - 0.5 * d_wb + rng_wb.standard_normal(n_wb) * (0.5 + 0.4 * d_wb)
    m_wb = sm.OLS(y_wb, X_wb).fit()
    wh_wb = het_white(m_wb.resid, X_wb)
    i0_b, i1_b = np.triu_indices(X_wb.shape[1])
    wh_wb_df = int(np.linalg.matrix_rank(X_wb[:, i0_b] * X_wb[:, i1_b]) - 1)
    data["white_binary"] = {
        "X": X_wb.tolist(),
        "y": y_wb.tolist(),
        "statistic": float(wh_wb[0]),
        "df": wh_wb_df,
        "p_value": float(wh_wb[1]),
    }

    # Unsaturated wide+collinear White's test: rank(X_aug) = 12 < n = 14 < m_aug = 15
    rng_wc = np.random.default_rng(202613)
    n_wc = 14
    x_wc = rng_wc.standard_normal(n_wc)
    d1_wc = np.array([1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0], dtype=float)
    d2_wc = np.array([1, 1, 0, 0, 1, 1, 0, 0, 1, 1, 0, 0, 1, 1], dtype=float)
    d3_wc = np.array([1, 1, 1, 1, 0, 0, 0, 0, 1, 1, 1, 1, 0, 0], dtype=float)
    X_wc = np.column_stack([np.ones(n_wc), x_wc, d1_wc, d2_wc, d3_wc])
    y_wc = 1.0 + 1.5 * x_wc + 0.5 * d1_wc - 0.8 * d2_wc + 0.3 * d3_wc + rng_wc.standard_normal(n_wc) * (0.4 + 0.6 * d1_wc)
    m_wc = sm.OLS(y_wc, X_wc).fit()
    wh_wc = het_white(m_wc.resid, X_wc)
    i0_c, i1_c = np.triu_indices(X_wc.shape[1])
    wh_wc_df = int(np.linalg.matrix_rank(X_wc[:, i0_c] * X_wc[:, i1_c]) - 1)
    data["white_wide_collinear"] = {
        "X": X_wc.tolist(),
        "y": y_wc.tolist(),
        "statistic": float(wh_wc[0]),
        "df": wh_wc_df,
        "p_value": float(wh_wc[1]),
    }

    # Implicit-constant White's test: X = [d, 1-d, x] spans the same space as [1, d, x]
    rng_wi = np.random.default_rng(202614)
    n_wi = 60
    x_wi = rng_wi.standard_normal(n_wi)
    d_wi = rng_wi.integers(0, 2, n_wi).astype(float)
    X_wi_imp = np.column_stack([d_wi, 1.0 - d_wi, x_wi])
    X_wi_exp = np.column_stack([np.ones(n_wi), d_wi, x_wi])
    y_wi = 2.0 + 0.5 * x_wi - 1.0 * d_wi + rng_wi.standard_normal(n_wi) * (0.5 + 0.7 * d_wi)
    m_wi_exp = sm.OLS(y_wi, X_wi_exp).fit()
    wh_wi = het_white(m_wi_exp.resid, X_wi_exp)
    i0_i, i1_i = np.triu_indices(X_wi_exp.shape[1])
    wh_wi_df = int(np.linalg.matrix_rank(X_wi_exp[:, i0_i] * X_wi_exp[:, i1_i]) - 1)
    data["white_implicit_const"] = {
        "X": X_wi_imp.tolist(),
        "y": y_wi.tolist(),
        "statistic": float(wh_wi[0]),
        "df": wh_wi_df,
        "p_value": float(wh_wi[1]),
    }

    # R^2 variants: no constant (uncentered), non-unit constant not in col 0,
    # and implicit constant (two complementary dummies spanning 1)
    rng_r2 = np.random.default_rng(123)
    n_r2 = 60
    x_r2 = rng_r2.standard_normal(n_r2)
    d_r2 = rng_r2.integers(0, 2, n_r2).astype(float)
    y_r2 = 2.0 + 0.5 * x_r2 + rng_r2.standard_normal(n_r2) * 0.8
    r2_variants = {}
    for name, Xv in [
        ("no_const", np.column_stack([x_r2, d_r2])),
        ("const_col1", np.column_stack([x_r2, np.full(n_r2, 5.0)])),
        ("implicit_const", np.column_stack([d_r2, 1.0 - d_r2, x_r2])),
    ]:
        mv = sm.OLS(y_r2, Xv).fit()
        r2_variants[name] = {
            "X": Xv.tolist(),
            "y": y_r2.tolist(),
            "rsq": float(mv.rsquared),
            "adj_rsq": float(mv.rsquared_adj),
        }
    data["rsquared_variants"] = r2_variants

    _write_json("diagnostics.json", data)
    print(f"  diagnostics.json: 1 dataset + {len(data) - 1} diagnostic groups")


def gen_dist_extra():
    """Generate reference values for Wave 7 additional distributions."""
    data = {}

    # ---------- Beta ----------
    beta_params = [(0.5, 0.5), (2.0, 5.0), (5.0, 2.0), (2.0, 2.0)]
    x_beta = [0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95]
    p_beta = [0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99]
    beta_groups = {}
    for a, b in beta_params:
        key = f"a{a}_b{b}"
        beta_groups[key] = {
            "alpha": a, "beta": b,
            "dbeta": {"x": x_beta, "y": [float(st.beta.pdf(x, a, b)) for x in x_beta]},
            "pbeta": {"x": x_beta, "y": [float(st.beta.cdf(x, a, b)) for x in x_beta]},
            "qbeta": {"p": p_beta, "y": [float(st.beta.ppf(p, a, b)) for p in p_beta]},
        }
    data["beta"] = beta_groups

    # ---------- Gamma (shape-rate; scipy uses scale = 1/rate) ----------
    gamma_params = [(1.0, 1.0), (2.0, 0.5), (5.0, 1.0), (0.5, 2.0)]
    x_gamma = [0.1, 0.5, 1.0, 2.0, 5.0, 10.0]
    p_gamma = [0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99]
    gamma_groups = {}
    for a, b in gamma_params:
        key = f"a{a}_b{b}"
        scale = 1.0 / b
        gamma_groups[key] = {
            "alpha": a, "beta": b,
            "dgamma": {"x": x_gamma, "y": [float(st.gamma.pdf(x, a, scale=scale)) for x in x_gamma]},
            "pgamma": {"x": x_gamma, "y": [float(st.gamma.cdf(x, a, scale=scale)) for x in x_gamma]},
            "qgamma": {"p": p_gamma, "y": [float(st.gamma.ppf(p, a, scale=scale)) for p in p_gamma]},
        }
    data["gamma"] = gamma_groups

    # ---------- Binomial ----------
    binom_params = [(10, 0.5), (20, 0.3), (50, 0.1), (100, 0.5)]
    binom_groups = {}
    for n, p in binom_params:
        ks = list(range(0, n + 1, max(1, n // 10)))
        ps = [0.01, 0.1, 0.5, 0.9, 0.99]
        binom_groups[f"n{n}_p{p}"] = {
            "n": n, "p": p,
            "dbinom": {"k": ks, "y": [float(st.binom.pmf(k, n, p)) for k in ks]},
            "pbinom": {"k": ks, "y": [float(st.binom.cdf(k, n, p)) for k in ks]},
            "qbinom": {"prob": ps, "y": [int(st.binom.ppf(p2, n, p)) for p2 in ps]},
        }
    data["binom"] = binom_groups
    data["dbinom_boundary"] = [
        {"n": n, "p": p, "k": ks, "y": [float(st.binom.pmf(k, n, p)) for k in ks]}
        for n, p, ks in [
            (10, 0.0, [0, 1, 5, 10]),
            (10, 1.0, [0, 1, 5, 10]),
            (0, 0.0, [0, 1]),
            (0, 1.0, [0, 1]),
        ]
    ]

    # ---------- Poisson ----------
    pois_lams = [0.5, 1.0, 3.0, 10.0, 50.0]
    pois_groups = {}
    for lam in pois_lams:
        ks = list(range(0, max(10, int(3 * lam) + 1)))
        ps = [0.01, 0.1, 0.5, 0.9, 0.99]
        pois_groups[f"lam{lam}"] = {
            "lambda": lam,
            "dpois": {"k": ks, "y": [float(st.poisson.pmf(k, lam)) for k in ks]},
            "ppois": {"k": ks, "y": [float(st.poisson.cdf(k, lam)) for k in ks]},
            "qpois": {"p": ps, "y": [int(st.poisson.ppf(p, lam)) for p in ps]},
        }
    data["poisson"] = pois_groups

    # ---------- Exponential ----------
    exp_rates = [0.5, 1.0, 2.0, 5.0]
    x_exp = [0.1, 0.5, 1.0, 2.0, 5.0]
    p_exp = [0.01, 0.1, 0.5, 0.9, 0.99]
    exp_groups = {}
    for rate in exp_rates:
        scale = 1.0 / rate
        exp_groups[f"rate{rate}"] = {
            "rate": rate,
            "dexp": {"x": x_exp, "y": [float(st.expon.pdf(x, scale=scale)) for x in x_exp]},
            "pexp": {"x": x_exp, "y": [float(st.expon.cdf(x, scale=scale)) for x in x_exp]},
            "qexp": {"p": p_exp, "y": [float(st.expon.ppf(p, scale=scale)) for p in p_exp]},
        }
    data["expon"] = exp_groups

    _write_json("dist_extra.json", data)
    n_dists = len(data)
    n_groups = sum(len(g) for g in data.values())
    print(f"  dist_extra.json: {n_groups} groups across {n_dists} distributions")


def _numdiff_scalar_bundle(nd, fn, x_list, eps_custom=None):
    xv = np.array(x_list, dtype=float)
    h1, g1 = nd.approx_hess1(xv, fn, return_grad=True)
    h2, g2 = nd.approx_hess2(xv, fn, return_grad=True)
    h3 = nd.approx_hess3(xv, fn)
    entry = {
        "x": x_list,
        "fprime_fwd": np.atleast_1d(nd.approx_fprime(xv, fn, centered=False)).ravel().tolist(),
        "fprime_ctr": np.atleast_1d(nd.approx_fprime(xv, fn, centered=True)).ravel().tolist(),
        "hess1": h1.tolist(),
        "hess1_grad": g1.tolist(),
        "hess2": h2.tolist(),
        "hess2_grad": g2.tolist(),
        "hess3": h3.tolist(),
    }
    if eps_custom is not None:
        entry["eps_custom"] = eps_custom
        entry["fprime_fwd_eps"] = np.atleast_1d(
            nd.approx_fprime(xv, fn, epsilon=eps_custom, centered=False)
        ).ravel().tolist()
        entry["fprime_ctr_eps"] = np.atleast_1d(
            nd.approx_fprime(xv, fn, epsilon=eps_custom, centered=True)
        ).ravel().tolist()
        entry["hess1_eps"] = nd.approx_hess1(xv, fn, epsilon=eps_custom).tolist()
        entry["hess2_eps"] = nd.approx_hess2(xv, fn, epsilon=eps_custom).tolist()
        entry["hess3_eps"] = nd.approx_hess3(xv, fn, epsilon=eps_custom).tolist()
    return entry


def _make_logit_fixture():
    logit_X_rows = [
        [1.0, math.sin(i * 0.45), math.cos(i * 0.30) - 0.25]
        for i in range(1, 21)
    ]
    logit_X = np.array(logit_X_rows, dtype=float)
    logit_y_list = [
        1.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0,
        0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.0, 1.0,
    ]
    logit_y = np.array(logit_y_list, dtype=float)

    def f_logit(beta):
        eta = logit_X @ np.asarray(beta, dtype=float)
        return float(np.sum(np.log(1.0 + np.exp(eta)) - logit_y * eta))

    def logit_exact(beta):
        eta = logit_X @ np.asarray(beta, dtype=float)
        p = 1.0 / (1.0 + np.exp(-eta))
        grad = logit_X.T @ (p - logit_y)
        hess = (logit_X.T * (p * (1.0 - p))) @ logit_X
        return grad.tolist(), hess.tolist()

    return logit_X, logit_y, f_logit, logit_exact


def _gen_numdiff_cases():
    import statsmodels.tools.numdiff as nd

    quad_A = np.array([[4.0, 1.0, -2.0], [1.0, 3.0, 0.5], [-2.0, 0.5, 5.0]])
    quad_b = np.array([1.0, -2.0, 3.0])
    quad_c = 7.0

    def f_quad(x):
        xv = [float(v) for v in x]
        s = sum(
            xv[i] * sum(float(quad_A[i, j]) * xv[j] for j in range(3))
            for i in range(3)
        )
        bx = sum(float(quad_b[i]) * xv[i] for i in range(3))
        return float((0.5 * s - bx) + quad_c)

    def f_rosen(x):
        xv = np.asarray(x, dtype=float)
        return float((1.0 - xv[0]) ** 2 + 100.0 * (xv[1] - xv[0] ** 2) ** 2)

    logit_X, logit_y, f_logit, _logit_exact = _make_logit_fixture()

    def f_vec(x):
        xv = np.asarray(x, dtype=float)
        return np.array([
            xv[0] ** 2 + xv[1] * xv[2],
            math.sin(xv[0]) * math.exp(xv[1]) - xv[2],
            xv[0] * (xv[1] ** 2) + math.cos(xv[2]),
            xv[0] - 2.0 * xv[1] + 3.0 * xv[2],
        ])

    def f_vec_poly(x):
        xv = np.asarray(x, dtype=float)
        return np.array([
            xv[0] ** 2 + xv[1] * xv[2],
            xv[0] * xv[1] - 2.0 * xv[2] ** 2,
            xv[0] * (xv[1] ** 2) + xv[2] ** 3,
            xv[0] - 2.0 * xv[1] + 3.0 * xv[2],
        ])

    def f_vec_2x4(x):
        xv = [float(v) for v in x]
        return np.array([
            xv[0] ** 2 + 2.0 * xv[1] * xv[2] - xv[3],
            xv[0] * xv[3] - xv[1] ** 2 + 3.0 * xv[2] * xv[3],
        ])

    def f_vec1(x):
        x0 = float(np.asarray(x, dtype=float)[0])
        return np.array([x0 ** 2, math.sin(x0), math.exp(x0)])

    def f_scalar1(x):
        x0 = float(np.asarray(x, dtype=float)[0])
        return float(x0 ** 3 - 2.0 * x0)

    g_pt, h_pt = _logit_exact([0.1, -0.3, 0.5])
    g_zero, h_zero = _logit_exact([0.0, 0.0, 0.0])
    g_large, h_large = _logit_exact([1.2, -1.5, 2.0])
    jx = np.array([0.7, -0.4, 1.2])
    jx4 = np.array([0.5, -1.2, 0.3, 2.0])
    eps4 = [1e-4, 2e-4, 5e-5, 1e-3]
    return {
        "quad_params": {"A": quad_A.tolist(), "b": quad_b.tolist(), "c": quad_c},
        "logit_data": {"X": logit_X.tolist(), "y": logit_y.tolist()},
        "quad_pt": _numdiff_scalar_bundle(nd, f_quad, [1.5, -0.5, 2.0], eps_custom=1e-4),
        "quad_zero": _numdiff_scalar_bundle(
            nd, f_quad, [0.0, 0.0, 0.0], eps_custom=[1e-4, 2e-4, 5e-5]
        ),
        "quad_small_x": _numdiff_scalar_bundle(nd, f_quad, [0.02, -0.03, 0.5], eps_custom=1e-4),
        "rosen_off": _numdiff_scalar_bundle(nd, f_rosen, [-1.2, 1.0]),
        "rosen_min": _numdiff_scalar_bundle(nd, f_rosen, [1.0, 1.0]),
        "logit_pt": {
            **_numdiff_scalar_bundle(nd, f_logit, [0.1, -0.3, 0.5], eps_custom=1e-3),
            "grad_exact": g_pt,
            "hess_exact": h_pt,
        },
        "logit_zero": {
            **_numdiff_scalar_bundle(nd, f_logit, [0.0, 0.0, 0.0], eps_custom=1e-3),
            "grad_exact": g_zero,
            "hess_exact": h_zero,
        },
        "logit_large": {
            **_numdiff_scalar_bundle(nd, f_logit, [1.2, -1.5, 2.0], eps_custom=1e-3),
            "grad_exact": g_large,
            "hess_exact": h_large,
        },
        "scalar_1d": _numdiff_scalar_bundle(nd, f_scalar1, [1.5], eps_custom=1e-3),
        "jacobian_poly": {
            "x": [0.7, -0.4, 1.2],
            "fwd": nd.approx_fprime(jx, f_vec_poly, centered=False).tolist(),
            "ctr": nd.approx_fprime(jx, f_vec_poly, centered=True).tolist(),
        },
        "jacobian_4x3": {
            "x": [0.7, -0.4, 1.2],
            "fwd": nd.approx_fprime(jx, f_vec, centered=False).tolist(),
            "ctr": nd.approx_fprime(jx, f_vec, centered=True).tolist(),
            "eps": 1e-5,
            "fwd_eps": nd.approx_fprime(jx, f_vec, epsilon=1e-5, centered=False).tolist(),
            "ctr_eps": nd.approx_fprime(jx, f_vec, epsilon=1e-5, centered=True).tolist(),
        },
        "jacobian_2x4": {
            "x": jx4.tolist(),
            "fwd": nd.approx_fprime(jx4, f_vec_2x4, centered=False).tolist(),
            "ctr": nd.approx_fprime(jx4, f_vec_2x4, centered=True).tolist(),
            "eps": eps4,
            "fwd_eps": nd.approx_fprime(jx4, f_vec_2x4, epsilon=eps4, centered=False).tolist(),
            "ctr_eps": nd.approx_fprime(jx4, f_vec_2x4, epsilon=eps4, centered=True).tolist(),
        },
        "jacobian_3x1": {
            "x": [0.8],
            "fwd": nd.approx_fprime(np.array([0.8]), f_vec1, centered=False).tolist(),
            "ctr": nd.approx_fprime(np.array([0.8]), f_vec1, centered=True).tolist(),
            "eps": 1e-4,
            "fwd_eps": nd.approx_fprime(np.array([0.8]), f_vec1, epsilon=1e-4, centered=False).tolist(),
            "ctr_eps": nd.approx_fprime(np.array([0.8]), f_vec1, epsilon=1e-4, centered=True).tolist(),
        },
    }


def _gen_brent_cases():
    import scipy.optimize as opt

    brent_specs = [
        ("cubic", lambda x: x ** 3 - x - 2.0, 1.0, 2.0),
        ("trig", lambda x: math.cos(x) - x, 0.0, 1.0),
        ("exp_shift", lambda x: math.exp(x) - 5.0, 0.0, 3.0),
        ("reversed_bracket", lambda x: 3.0 - x ** 2, 3.0, 1.0),
        ("endpoint_lo", lambda x: x - 2.0, 2.0, 5.0),
        ("endpoint_hi", lambda x: x - 2.0, 0.0, 2.0),
        ("near_zero", lambda x: math.sin(x) + 0.5 * x - 1e-7, -1.0, 1.0),
        ("large_root", lambda x: x - 12345.6789, 0.0, 20000.0),
        ("steep_exp", lambda x: math.exp(10.0 * x) - 100.0, 0.0, 1.0),
    ]
    cases = []
    for name, fn, lo, hi in brent_specs:
        root, res = opt.brentq(fn, lo, hi, xtol=1e-12, maxiter=100, full_output=True)
        cases.append({
            "name": name,
            "lo": lo,
            "hi": hi,
            "x": float(root),
            "fval": float(fn(root)),
            "converged": bool(res.converged),
            "iterations": int(res.iterations),
        })
    return cases


def _gen_brentq_expanding_cases():
    import statsmodels.tools.rootfinding as rf

    bqe_specs = [
        ("inc_pos", lambda x: x - 25.5, {}),
        ("inc_neg", lambda x: x + 42.75, {}),
        ("dec_pos", lambda x: 18.25 - x, {}),
        ("dec_neg", lambda x: -33.5 - x, {}),
        ("fixed_low_log", lambda x: math.log(x) - 3.5, {"low": 0.1, "start_upp": 2.0}),
        ("fixed_upp_exp", lambda x: math.exp(x) - 0.001, {"upp": 0.0, "start_low": -1.0}),
        ("explicit_dec", lambda x: 100.0 - x ** 3, {"increasing": False, "xtol": 1e-8}),
        ("symmetric_zero", lambda x: x ** 2 - 9.0, {}),
        ("custom_factor", lambda x: x - 500.25, {"factor": 2.0, "xtol": 1e-10}),
        ("both_bounds", lambda x: x ** 3 - 8.0, {"low": 0.0, "upp": 5.0, "xtol": 1e-10}),
    ]
    cases = []
    for name, fn, kwargs in bqe_specs:
        val, info = rf.brentq_expanding(fn, full_output=True, **kwargs)
        cases.append({
            "name": name,
            "opts": kwargs,
            "x": float(val),
            "fval": float(fn(val)),
            "converged": bool(info.converged),
            "iterations_expand": int(info.iterations_expand),
            "start_bounds": [float(info.start_bounds[0]), float(info.start_bounds[1])],
            "brentq_bounds": [float(info.brentq_bounds[0]), float(info.brentq_bounds[1])],
            "increasing": None if info.increasing is None else bool(info.increasing),
        })
    return cases


def _gen_min1_cases():
    import scipy.optimize as opt

    min1_specs = [
        ("quad_interior", lambda x: (x - 2.3) ** 2 + 1.0, 0.0, 5.0),
        ("trig_unimodal", lambda x: -math.sin(x), 0.0, math.pi),
        ("skewed_exp", lambda x: math.exp(x) - 3.0 * x, -2.0, 4.0),
        ("skewed_log", lambda x: x * math.log(x) - x, 0.05, 5.0),
        ("boundary_left", lambda x: (x + 2.0) ** 2, 0.0, 5.0),
        ("boundary_right", lambda x: (x - 10.0) ** 2, 0.0, 5.0),
        ("steep_asym", lambda x: (x - 1.7) ** 2 + 0.1 * math.exp(2.0 * x), -1.0, 3.0),
        ("narrow_sym", lambda x: math.cos(x) + 0.5 * x ** 2, -0.5, 0.5),
    ]
    cases = []
    for name, fn, lo, hi in min1_specs:
        res = opt.minimize_scalar(
            fn, bounds=(lo, hi), method="bounded", options={"xatol": 1e-8, "maxiter": 500}
        )
        cases.append({
            "name": name,
            "lo": lo,
            "hi": hi,
            "x": float(res.x),
            "fval": float(res.fun),
            "converged": bool(res.success),
            "iterations": int(res.nit),
        })
    return cases


def gen_numdiff_root():
    """Generate reference values for numerical differentiation and 1D root/min."""
    nd_cases = _gen_numdiff_cases()
    n_nd = sum(1 for k in nd_cases if k not in ("quad_params", "logit_data"))
    brent_cases = _gen_brent_cases()
    bqe_cases = _gen_brentq_expanding_cases()
    min1_cases = _gen_min1_cases()
    data = {
        "numdiff": nd_cases,
        "brent": brent_cases,
        "brentq_expanding": bqe_cases,
        "min1": min1_cases,
    }
    _write_json("numdiff_root.json", data)
    sys.stdout.write(
        f"  numdiff_root.json: {len(brent_cases)} brent, "
        f"{len(bqe_cases)} brentq_expanding, {len(min1_cases)} min1, {n_nd} numdiff cases\n"
    )


def _erfcinv_ref(v):
    # SciPy's erfcinv computes ndtri(0.5*v), which underflows/rounds subnormal v (< DBL_MIN).
    if 0.0 < v < np.finfo(float).tiny:
        import scipy.optimize as opt
        ly = float(np.log(v))
        return float(opt.brentq(lambda x: float(np.log(sp.erfcx(x))) - x * x - ly, 25.0, 28.0, xtol=1e-15, rtol=1e-15))
    return float(sp.erfcinv(v))


def _gen_la_core_special():
    x_grid = np.linspace(-8.0, 8.0, 33).tolist()
    x_seams = [-26.0, -10.0, -5.0, -4.0001, -3.9999, -0.4688, -0.4687,
               -1e-6, 0.0, 1e-6, 0.4687, 0.4688, 3.9999, 4.0001, 5.0, 10.0, 26.0]
    y_erfinv = [-1.0 + 2.0**-53, -1.0 + 1e-15, -0.9999999999, -0.9999, -0.99, -0.95151, -0.95149,
                -0.9, -0.7501, -0.75, -0.7499, -0.5, -0.1, -1e-6, 0.0, 1e-6,
                0.1, 0.5, 0.7499, 0.75, 0.7501, 0.9, 0.95149, 0.95151, 0.99,
                0.9999, 0.9999999999, 1.0 - 1e-15, 1.0 - 2.0**-53]
    y_erfcinv = [5e-324, 1e-323, 1e-315, 1e-300, 1e-100, 1e-30, 1e-15, 1e-8, 1e-4, 0.01,
                 0.04849, 0.04851, 0.05, 0.1, 0.2499, 0.25, 0.2501, 0.5, 0.75,
                 1.0, 1.25, 1.5, 1.7499, 1.75, 1.7501, 1.9, 1.95, 1.95149,
                 1.95151, 1.99, 1.9999, 2.0 - 1e-8, 2.0 - 1e-12, 2.0 - 1e-15, 2.0 - 2.0**-52]
    p_qnorm = [5e-324, 1e-320, 1e-300, 1e-100, 1e-15, 1e-12, 1e-8, 1e-4, 0.001, 0.01,
               0.02424, 0.02426, 0.025, 0.05, 0.25, 0.5 - 2.0**-53, 0.5, 0.5 + 2.0**-53,
               0.75, 0.95, 0.975, 0.97574, 0.97576, 0.99, 0.999, 1.0 - 1e-4,
               1.0 - 1e-8, 1.0 - 1e-12, 1.0 - 1e-15, 1.0 - 2.0**-53]
    return {
        "grid_33": {
            "x": x_grid,
            "erf": [float(sp.erf(v)) for v in x_grid],
            "erfc": [float(sp.erfc(v)) for v in x_grid],
            "pnorm": [float(st.norm.cdf(v)) for v in x_grid],
        },
        "pnorm_z14757": {
            "z": 1.4757,
            "cdf": float(st.norm.cdf(1.4757)),
            "two_sided": float(2.0 * st.norm.sf(1.4757)),
        },
        "seams": {
            "x": x_seams,
            "erf": [float(sp.erf(v)) for v in x_seams],
            "erfc": [float(sp.erfc(v)) for v in x_seams],
        },
        "erfinv": {"y": y_erfinv, "x": [float(sp.erfinv(v)) for v in y_erfinv]},
        "erfcinv": {"y": y_erfcinv, "x": [_erfcinv_ref(v) for v in y_erfcinv]},
        "qnorm_refined": {"p": p_qnorm, "z": [float(st.norm.ppf(p)) for p in p_qnorm]},
    }


def _gen_la_core_qr_tri(rng, ctx):
    X_long, H6, b6, sla = ctx["X_long"], ctx["H6"], ctx["b6"], ctx["sla"]
    A_tall = rng.standard_normal((8, 4))
    A_sq = rng.standard_normal((5, 5))
    A_wide = rng.standard_normal((4, 7))
    A_rdef = rng.standard_normal((6, 3))
    A_rdef = np.column_stack([A_rdef, A_rdef[:, 0] + 2.0 * A_rdef[:, 1]])
    qr_cases = [
        {"name": nm, "A": M.tolist(), "m": int(M.shape[0]), "n": int(M.shape[1])}
        for nm, M in [
            ("tall_8x4", A_tall),
            ("square_5x5", A_sq),
            ("wide_4x7", A_wide),
            ("longley_16x7", X_long),
            ("rank_def_6x4", A_rdef),
        ]
    ]
    R5 = np.triu(rng.standard_normal((5, 5)))
    np.fill_diagonal(R5, np.sign(np.diag(R5) + 1e-3) * (1.0 + np.abs(np.diag(R5))))
    L5 = R5.T.copy()
    b5 = rng.standard_normal(5)
    B5 = rng.standard_normal((5, 3))
    LH6 = np.linalg.cholesky(H6)
    RH6 = LH6.T.copy()
    solve_tri_cases = {
        "upper_5x5_vec": {
            "R": R5.tolist(), "b": b5.tolist(),
            "x": sla.solve_triangular(R5, b5, lower=False).tolist(),
        },
        "upper_5x5_mat": {
            "R": R5.tolist(), "B": B5.tolist(),
            "X": sla.solve_triangular(R5, B5, lower=False).tolist(),
        },
        "lower_5x5_vec": {
            "L": L5.tolist(), "b": b5.tolist(),
            "x": sla.solve_triangular(L5, b5, lower=True).tolist(),
        },
        "lower_5x5_mat": {
            "L": L5.tolist(), "B": B5.tolist(),
            "X": sla.solve_triangular(L5, B5, lower=True).tolist(),
        },
        "hilbert6_lower": {
            "L": LH6.tolist(), "b": b6.tolist(),
            "x": sla.solve_triangular(LH6, b6, lower=True).tolist(),
        },
        "hilbert6_upper": {
            "R": RH6.tolist(), "b": b6.tolist(),
            "x": sla.solve_triangular(RH6, b6, lower=False).tolist(),
        },
    }
    return A_tall, qr_cases, solve_tri_cases


def _gen_la_core_spd(rng, H6):
    def make_spd(n):
        G = rng.standard_normal((n, n))
        return G @ G.T + 0.5 * np.eye(n)

    spd_cases = [
        {
            "name": nm,
            "A": M.tolist(),
            "chol": np.linalg.cholesky(M).tolist(),
            "logdet": float(np.linalg.slogdet(M)[1]),
            "eigh_values": np.linalg.eigvalsh(M).tolist(),
            "det": float(np.linalg.det(M)),
            "cond": float(np.linalg.cond(M)),
        }
        for nm, M in [
            ("spd_4x4", make_spd(4)),
            ("spd_8x8", make_spd(8)),
            ("spd_20x20", make_spd(20)),
            ("hilbert_6x6", H6),
        ]
    ]
    G6 = rng.standard_normal((6, 6))
    S6_indef = 0.5 * (G6 + G6.T)
    Q6, _ = np.linalg.qr(rng.standard_normal((6, 6)))
    S6_rep = Q6 @ np.diag([-3.0, -3.0, 0.0, 2.0, 2.0, 5.0]) @ Q6.T
    S6_rep = 0.5 * (S6_rep + S6_rep.T)
    eigh_extra = [
        {"name": nm, "A": M.tolist(), "values": np.linalg.eigvalsh(M).tolist()}
        for nm, M in [("indef_6x6", S6_indef), ("repeated_6x6", S6_rep)]
    ]
    return spd_cases, eigh_extra


def _gen_la_core_svd_lstsq(rng, ctx):
    X_long, y_long, H6, b6 = ctx["X_long"], ctx["y_long"], ctx["H6"], ctx["b6"]
    A_tall, sm = ctx["A_tall"], ctx["sm"]
    def lstsq_case(name, A, b):
        x, _, rk, sv = np.linalg.lstsq(A, b, rcond=None)
        rc = max(A.shape) * np.finfo(float).eps
        return {
            "name": name,
            "A": A.tolist(),
            "b": b.tolist(),
            "x": x.tolist(),
            "rank": int(rk),
            "sv": sv.tolist(),
            "pinv": np.linalg.pinv(A, rcond=rc).tolist(),
            "matrix_rank": int(np.linalg.matrix_rank(A)),
        }

    X_c = rng.standard_normal((20, 3))
    A_col = np.column_stack([X_c, 2.0 * X_c[:, 0] - X_c[:, 1]])
    b_col = rng.standard_normal(20)
    X_z = rng.standard_normal((12, 2))
    A_zcol = np.column_stack([X_z[:, 0], np.zeros(12), X_z[:, 1]])
    b_zcol = rng.standard_normal(12)
    A_w58 = rng.standard_normal((5, 8))
    b_w58 = rng.standard_normal(5)
    A_r1 = np.outer([1.0, -2.0, 3.0, 0.5], [2.0, -1.0, 4.0])
    b_r1 = np.array([1.0, 2.0, -1.0, 0.5])

    lstsq_cases = [
        lstsq_case("longley_16x7", X_long, y_long),
        lstsq_case("collinear_20x4", A_col, b_col),
        lstsq_case("zero_col_12x3", A_zcol, b_zcol),
        lstsq_case("wide_5x8", A_w58, b_w58),
        lstsq_case("rank1_4x3", A_r1, b_r1),
        lstsq_case("hilbert_6x6", H6, b6),
    ]

    B_tall = rng.standard_normal((8, 2))
    X_tall, _, rk_tall, sv_tall = np.linalg.lstsq(A_tall, B_tall, rcond=None)
    lstsq_2d = {
        "A": A_tall.tolist(),
        "B": B_tall.tolist(),
        "X": X_tall.tolist(),
        "rank": int(rk_tall),
        "sv": sv_tall.tolist(),
    }

    A_ns = np.diag([1.0, 7e-16])
    b_ns = np.array([1.0, 1.0])
    x_ns_np, _, rk_ns_np, sv_ns = np.linalg.lstsq(A_ns, b_ns, rcond=None)
    x_ns_sm, _, rk_ns_sm, _ = np.linalg.lstsq(A_ns, b_ns, rcond=1e-15)
    ols_ns = sm.OLS(b_ns, A_ns).fit()

    U_ns, _ = np.linalg.qr(rng.standard_normal((4, 3)))
    V_ns, _ = np.linalg.qr(rng.standard_normal((3, 3)))
    A_ns_rot = U_ns @ np.diag([1.0, 0.5, 5e-11]) @ V_ns.T
    b_ns_rot = rng.standard_normal(4)
    x_rot_none, _, rk_rot_none, sv_rot = np.linalg.lstsq(A_ns_rot, b_ns_rot, rcond=None)
    x_rot_1e10, _, rk_rot_1e10, _ = np.linalg.lstsq(A_ns_rot, b_ns_rot, rcond=1e-10)
    x_rot_1e12, _, rk_rot_1e12, _ = np.linalg.lstsq(A_ns_rot, b_ns_rot, rcond=1e-12)

    near_singular = {
        "diag_1_7e16": {
            "A": A_ns.tolist(),
            "b": b_ns.tolist(),
            "sv": sv_ns.tolist(),
            "matrix_rank": int(np.linalg.matrix_rank(A_ns)),
            "pinv": np.linalg.pinv(A_ns, rcond=max(A_ns.shape) * np.finfo(float).eps).tolist(),
            "rcond_none": {"x": x_ns_np.tolist(), "rank": int(rk_ns_np)},
            "rcond_1e15": {"x": x_ns_sm.tolist(), "rank": int(rk_ns_sm)},
            "sm_ols_params": ols_ns.params.tolist(),
        },
        "rotated_4x3": {
            "A": A_ns_rot.tolist(),
            "b": b_ns_rot.tolist(),
            "sv": sv_rot.tolist(),
            "matrix_rank": int(np.linalg.matrix_rank(A_ns_rot)),
            "rcond_none": {"x": x_rot_none.tolist(), "rank": int(rk_rot_none)},
            "rcond_1e10": {"x": x_rot_1e10.tolist(), "rank": int(rk_rot_1e10)},
            "rcond_1e12": {"x": x_rot_1e12.tolist(), "rank": int(rk_rot_1e12)},
        },
    }
    return lstsq_cases, lstsq_2d, near_singular


def gen_la_core():
    """Generate reference values for parity Wave 1: .la core and .special erf/erfc substrate."""
    import scipy.linalg as sla
    import statsmodels.api as sm

    rng = np.random.default_rng(202601)
    longley = sm.datasets.longley.load()
    X_long = sm.add_constant(np.asarray(longley.exog, dtype=float))
    y_long = np.asarray(longley.endog, dtype=float)
    H6 = sla.hilbert(6)
    b6 = np.array([1.0, -2.0, 3.0, -1.0, 0.5, 2.0])

    ctx = {"X_long": X_long, "y_long": y_long, "H6": H6, "b6": b6, "sla": sla, "sm": sm}
    special_erf = _gen_la_core_special()
    A_tall, qr_cases, solve_tri_cases = _gen_la_core_qr_tri(rng, ctx)
    ctx["A_tall"] = A_tall
    spd_cases, eigh_extra = _gen_la_core_spd(rng, H6)
    lstsq_cases, lstsq_2d, near_singular = _gen_la_core_svd_lstsq(rng, ctx)
    data = {
        "special_erf": special_erf,
        "qr_cases": qr_cases,
        "solve_tri_cases": solve_tri_cases,
        "spd_cases": spd_cases,
        "eigh_extra": eigh_extra,
        "lstsq_cases": lstsq_cases,
        "lstsq_2d": lstsq_2d,
        "near_singular": near_singular,
    }
    _write_json("la_core.json", data)
    sys.stdout.write(
        f"  la_core.json: special_erf + {len(qr_cases)} qr + {len(spd_cases)} spd"
        f" + {len(lstsq_cases)} lstsq + near_singular\n"
    )


def _gen_la_tools_linalg(rng, sla, sml):
    def make_spd(n):
        G = rng.standard_normal((n, n))
        M = G @ G.T + 0.5 * np.eye(n)
        return 0.5 * (M + M.T)

    H6 = sla.hilbert(6)
    M_spd3 = make_spd(3)
    M_spd8 = make_spd(8)
    S4 = make_spd(4)
    Q4, _ = np.linalg.qr(rng.standard_normal((4, 4)))
    S_rdef = Q4 @ np.diag([4.0, 1.5, 0.0, 0.0]) @ Q4.T
    S_rdef = 0.5 * (S_rdef + S_rdef.T)
    S_rdef_pinv = np.linalg.pinv(S_rdef, rcond=1e-12)
    Q4b, _ = np.linalg.qr(rng.standard_normal((4, 4)))
    S_small = Q4b @ np.diag([4.0, 1.0, 1e-6, 1e-8]) @ Q4b.T
    S_small = 0.5 * (S_small + S_small.T)
    logdet_symm_cases = [
        {"name": nm, "A": M.tolist(), "logdet": float(sml.logdet_symm(M, check_symm=True))}
        for nm, M in [
            ("spd_1x1", np.array([[2.5]])),
            ("spd_3x3", M_spd3),
            ("spd_8x8", M_spd8),
            ("hilbert_6x6", H6),
            ("diag_wide", np.diag([1e10, 1.0, 1e-10])),
            ("spd_huge_1e100", 1e100 * make_spd(4)),
            ("spd_tiny_1e_100", 1e-100 * make_spd(4)),
        ]
    ]

    def msqrt_rec(M, **kw):
        R = sml.matrix_sqrt(M, **kw).copy()
        if not kw.get("full", False):
            for i in range(R.shape[0]):
                j = int(np.argmax(np.abs(R[i])))
                if R[i, j] < 0.0:
                    R[i] = -R[i]
        RtR = R.T @ R
        RtR = 0.5 * (RtR + RtR.T)
        return {"R": R.tolist(), "RtR": RtR.tolist(), "shape": list(R.shape)}

    ms_small_def = msqrt_rec(S_small, threshold=1e-4)
    ms_small_ns = msqrt_rec(S_small, nullspace=True, threshold=1e-4)
    ms_small_nsi = msqrt_rec(S_small, nullspace=True, inverse=True, threshold=1e-4)

    matrix_sqrt_cases = {
        "spd_4x4": {
            "A": S4.tolist(),
            "inv_A": np.linalg.inv(S4).tolist(),
            "default": msqrt_rec(S4),
            "inverse": msqrt_rec(S4, inverse=True),
            "full": msqrt_rec(S4, full=True),
            "full_inverse": msqrt_rec(S4, inverse=True, full=True),
        },
        "psd_rdef_4x4": {
            "A": S_rdef.tolist(),
            "pinv_A": S_rdef_pinv.tolist(),
            "default": msqrt_rec(S_rdef),
            "inverse": msqrt_rec(S_rdef, inverse=True),
            "full": msqrt_rec(S_rdef, full=True),
            "full_inverse": msqrt_rec(S_rdef, inverse=True, full=True),
        },
        "psd_small_sv_4x4": {
            "A": S_small.tolist(),
            "threshold": 1e-4,
            "S_hi": ms_small_def["RtR"],
            "S_lo": ms_small_ns["RtR"],
            "S_lo_inv": ms_small_nsi["RtR"],
            "default": ms_small_def,
            "nullspace": ms_small_ns,
            "nullspace_full": msqrt_rec(S_small, nullspace=True, full=True, threshold=1e-4),
            "nullspace_inverse": ms_small_nsi,
            "nullspace_full_inverse": msqrt_rec(
                S_small, nullspace=True, full=True, inverse=True, threshold=1e-4
            ),
        },
    }

    r_ar1_p = 0.7 ** np.arange(1, 8)
    r_ar1_n = (-0.6) ** np.arange(1, 8)
    r_ar1_hi = 0.99 ** np.arange(1, 12)
    r_ma2 = np.array([0.6, 0.2, 0.0, 0.0, 0.0, 0.0, 0.0])
    r_ar1_2d = 0.8 ** np.arange(1, 8)
    b8 = rng.standard_normal(8)
    b12 = rng.standard_normal(12)
    B8 = rng.standard_normal((8, 3))
    B8_1 = rng.standard_normal((8, 1))
    B6 = rng.standard_normal((6, 2))
    stationary_solve_cases = [
        {"name": nm, "r": r_v.tolist(), "b": b_v.tolist(),
         "x": sml.stationary_solve(r_v, b_v).tolist()}
        for nm, r_v, b_v in [
            ("ar1_pos_1d", r_ar1_p, b8),
            ("ar1_neg_1d", r_ar1_n, b8),
            ("ar1_high_1d", r_ar1_hi, b12),
            ("ma2_1d", r_ma2, b8),
            ("ar1_2d", r_ar1_2d, B8),
            ("ar1_2d_1col", r_ar1_2d, B8_1),
            ("ma2_extra_r_2d", r_ma2, B6),
            ("single_1d", np.array([], dtype=float), np.array([3.5])),
            ("single_2d", np.array([], dtype=float), np.array([[3.5, -1.25]])),
            ("single_2d_1x1", np.array([], dtype=float), np.array([[3.5]])),
            ("n2_1d", np.array([0.5]), np.array([1.0, 2.0])),
        ]
    ]

    c_1x4 = np.array([[1.0, 1.0, 1.0, 1.0]])
    c_2x5 = np.array([[1.0, -1.0, 0.0, 0.0, 0.0], [0.0, 0.0, 1.0, 1.0, 1.0]])
    c_3x4 = np.array([[1.0, 0.0, 0.0, -1.0], [0.0, 1.0, 0.0, -1.0], [0.0, 0.0, 1.0, -1.0]])
    c_2x6 = rng.standard_normal((2, 6))
    c_3x3 = np.eye(3)
    transf_constraints_cases = []
    for nm, C in [
        ("c_1x4", c_1x4),
        ("c_2x5", c_2x5),
        ("c_3x4", c_3x4),
        ("c_2x6_dense", c_2x6),
        ("c_3x3_full", c_3x3),
    ]:
        T = sml.transf_constraints(C)
        transf_constraints_cases.append({
            "name": nm,
            "C": C.tolist(),
            "shape": list(T.shape),
            "proj": (T @ T.T).tolist(),
        })
    return logdet_symm_cases, matrix_sqrt_cases, stationary_solve_cases, transf_constraints_cases


def _gen_la_tools_tools(rng, smt):
    A_tall = rng.standard_normal((6, 3))
    A_wide = rng.standard_normal((3, 6))
    X_col = rng.standard_normal((8, 3))
    A_col = np.column_stack([X_col, 2.0 * X_col[:, 0] - 0.5 * X_col[:, 1]])
    A_ns = np.diag([1.0, 7e-16])
    U_ns, _ = np.linalg.qr(rng.standard_normal((4, 3)))
    V_ns, _ = np.linalg.qr(rng.standard_normal((3, 3)))
    A_rot = U_ns @ np.diag([1.0, 0.5, 5e-11]) @ V_ns.T
    A_zero = np.zeros((3, 2))

    pinv_ext_cases = []
    for nm, M, rc in [
        ("tall_6x3", A_tall, 1e-15),
        ("wide_3x6", A_wide, 1e-15),
        ("collinear_8x4", A_col, 1e-15),
        ("diag_1_7e16_default", A_ns, 1e-15),
        ("diag_1_7e16_small", A_ns, 1e-16),
        ("rotated_4x3_1e10", A_rot, 1e-10),
        ("rotated_4x3_1e12", A_rot, 1e-12),
        ("zero_3x2", A_zero, 1e-15),
    ]:
        pi, sv = smt.pinv_extended(M, rcond=rc)
        pinv_ext_cases.append({
            "name": nm, "A": M.tolist(), "rcond": rc,
            "pinv": pi.tolist(), "sv": sv.tolist(),
        })

    A_full = rng.standard_normal((6, 4))
    X_r2 = rng.standard_normal((8, 2))
    A_r2 = np.column_stack([X_r2, X_r2[:, 0] + X_r2[:, 1], 2.0 * X_r2[:, 0] - X_r2[:, 1]])
    A_zcol0 = np.column_stack([np.zeros(5), rng.standard_normal((5, 2))])
    A_wprop = np.array([[1.0, 2.0, 3.0, 4.0], [2.0, 4.0, 5.0, 6.0]])
    A_dtol = np.diag([10.0, 1.0, 1e-4, 0.0])
    A_corr = np.array([[1.0, 1.0 + 1e-3], [0.0, 1e-3], [1.0, 1.0]])
    A_col_ip = np.array([[1.0, 1.0], [0.0, 1e-10]])
    Q10, _ = np.linalg.qr(rng.standard_normal((10, 2)))
    V10, _ = np.linalg.qr(rng.standard_normal((2, 2)))
    A_t10 = Q10 @ np.diag([1.0, 1e-15]) @ V10.T

    matrix_rank_cases = [
        {
            "name": nm, "A": M.tolist(),
            "qr": int(smt.matrix_rank(M, method="qr")),
            "svd": int(smt.matrix_rank(M, method="svd")),
            # why: statsmodels' method="ip" drops all-zero columns and raises ValueError on an
            # empty Gram matrix, whereas qstats returns exact rank 0.
            "ip": 0 if not np.any(M) else int(smt.matrix_rank(M, method="ip")),
        }
        for nm, M in [
            ("full_6x4", A_full),
            ("collinear_8x4", A_r2),
            ("zero_col0_5x3", A_zcol0),
            ("wide_3x6", A_wide),
            ("zero_3x2", A_zero),
            ("collinear_1e10", A_col_ip),
            ("tall_10x2_1e15", A_t10),
        ]
    ]
    matrix_rank_tol_cases = [
        {
            "name": nm,
            "A": M.tolist(),
            "tol": tv,
            "qr": int(smt.matrix_rank(M, tol=tv, method="qr")),
            "svd": int(smt.matrix_rank(M, tol=tv, method="svd")),
            "ip": int(smt.matrix_rank(M, tol=tv, method="ip")),
        }
        for nm, M, tv in [
            ("diag_tol_none", A_dtol, None),
            ("diag_tol_1e3", A_dtol, 1e-3),
            ("diag_tol_2", A_dtol, 2.0),
            ("corr_ip_none", A_corr, None),
            ("corr_ip_1e5", A_corr, 1e-5),
            ("corr_ip_1e7", A_corr, 1e-7),
        ]
    ]
    # why: statsmodels' unpivoted QR sees a zero pivot on proportional col 1 of A_wprop and
    # undercounts rank, whereas qstats uses column-pivoted QR and matches exact_rank.
    matrix_rank_pivoted_qr = {
        "name": "wide_prop_2x4",
        "A": A_wprop.tolist(),
        "exact_rank": int(np.linalg.matrix_rank(A_wprop)),
        "sm_unpivoted_qr": int(smt.matrix_rank(A_wprop, method="qr")),
        "svd": int(smt.matrix_rank(A_wprop, method="svd")),
        "ip": int(smt.matrix_rank(A_wprop, method="ip")),
    }

    A_r1 = np.outer([1.0, -2.0, 3.0, 0.5], [2.0, -1.0, 4.0])
    fullrank_cases = []
    for nm, M, r_arg in [
        ("full_5x3", rng.standard_normal((5, 3)), None),
        ("collinear_8x4", A_r2, None),
        ("collinear_8x4_r1", A_r2, 1),
        ("wide_3x6", A_wide, None),
        ("rank1_4x3", A_r1, None),
        ("diag_1_7e16", A_ns, None),
        ("tall_10x2_1e15", A_t10, None),
    ]:
        U = smt.fullrank(M, r=r_arg)
        fullrank_cases.append({
            "name": nm, "A": M.tolist(), "r": r_arg,
            "shape": list(U.shape), "proj": (U @ U.T).tolist(),
        })

    D_doc = np.array([
        [1, 1, 1, 0, 0, 0],
        [0, 0, 0, 1, 1, 1],
        [1, 1, 1, 1, 1, 1],
    ], dtype=float).T
    D_full = rng.standard_normal((8, 3))
    X_e2 = rng.standard_normal((10, 2))
    D_r2 = np.column_stack([X_e2, X_e2[:, 0] + X_e2[:, 1], 2.0 * X_e2[:, 0] - X_e2[:, 1]])
    D_wide = np.array([[1.0, 0.0, 1.0, 0.0], [0.0, 1.0, 0.0, 1.0]])
    U_ill, _ = np.linalg.qr(rng.standard_normal((4, 3)))
    V_ill, _ = np.linalg.qr(rng.standard_normal((3, 3)))
    D_ill = U_ill[:, :2] @ np.diag([1.0, 1e-8]) @ V_ill[:, :2].T
    isestimable_cases = [
        {"name": nm, "C": C_v.tolist(), "D": D_v.tolist(),
         "expected": bool(smt.isestimable(C_v, D_v))}
        for nm, C_v, D_v in [
            ("doc_1d_false", np.array([1.0, 0.0, 0.0]), D_doc),
            ("doc_1d_true", np.array([1.0, -1.0, 0.0]), D_doc),
            ("doc_1d_true_sum", np.array([1.0, 1.0, 2.0]), D_doc),
            ("doc_2d_true", np.array([[1.0, -1.0, 0.0], [1.0, 1.0, 2.0]]), D_doc),
            ("doc_2d_false", np.array([[1.0, -1.0, 0.0], [1.0, 0.0, 0.0]]), D_doc),
            ("doc_2d_single_row_true", np.array([[1.0, -1.0, 0.0]]), D_doc),
            ("full_1d_true", np.array([1.0, 0.0, 0.0]), D_full),
            ("full_2d_true", np.array([[1.0, 0.0, 0.0], [0.0, 1.0, -1.0]]), D_full),
            ("rdef4_1d_true", np.array([1.0, 1.0, 2.0, 1.0]), D_r2),
            ("rdef4_1d_false", np.array([0.0, 0.0, 1.0, 0.0]), D_r2),
            ("wide_2x4_true", np.array([1.0, 1.0, 1.0, 1.0]), D_wide),
            ("wide_2x4_false", np.array([1.0, 0.0, 0.0, 0.0]), D_wide),
            ("ill_rdef_true", V_ill[:, 1], D_ill),
            ("ill_rdef_false", V_ill[:, 2], D_ill),
        ]
    ]
    return (
        pinv_ext_cases,
        matrix_rank_cases,
        matrix_rank_tol_cases,
        matrix_rank_pivoted_qr,
        fullrank_cases,
        isestimable_cases,
    )


def gen_la_tools():
    """Generate reference values for parity Wave 2: statsmodels tools.linalg & tools.tools."""
    import scipy.linalg as sla
    import statsmodels.tools.linalg as sml
    import statsmodels.tools.tools as smt

    rng = np.random.default_rng(202602)
    logdet_symm_cases, matrix_sqrt_cases, stationary_solve_cases, transf_constraints_cases = (
        _gen_la_tools_linalg(rng, sla, sml)
    )
    (
        pinv_ext_cases,
        matrix_rank_cases,
        matrix_rank_tol_cases,
        matrix_rank_pivoted_qr,
        fullrank_cases,
        isestimable_cases,
    ) = _gen_la_tools_tools(rng, smt)
    data = {
        "logdet_symm": logdet_symm_cases,
        "matrix_sqrt": matrix_sqrt_cases,
        "stationary_solve": stationary_solve_cases,
        "transf_constraints": transf_constraints_cases,
        "pinv_ext": pinv_ext_cases,
        "matrix_rank": matrix_rank_cases,
        "matrix_rank_tol": matrix_rank_tol_cases,
        "matrix_rank_pivoted_qr": matrix_rank_pivoted_qr,
        "fullrank": fullrank_cases,
        "isestimable": isestimable_cases,
    }
    _write_json("la_tools.json", data)
    sys.stdout.write(
        f"  la_tools.json: {len(logdet_symm_cases)} logdet_symm + {len(matrix_sqrt_cases)} matrix_sqrt"
        f" + {len(stationary_solve_cases)} stationary_solve + {len(transf_constraints_cases)} transf_constraints"
        f" + {len(pinv_ext_cases)} pinv_ext + {len(matrix_rank_cases) + len(matrix_rank_tol_cases) + 1} matrix_rank"
        f" + {len(fullrank_cases)} fullrank + {len(isestimable_cases)} isestimable\n"
    )


def _opt_core_run_methods(sm_opt, prob, *, nm_maxiter=1000, run_nm=True):
    """Run statsmodels _fit_{newton,bfgs,lbfgs,nm} at tight tolerances and record optima."""
    fn, grad, hess, x0 = prob["fn"], prob["grad"], prob["hess"], prob["x0"]
    out = {}
    x_nw, rv_nw = sm_opt._fit_newton(
        fn, grad, x0, (), {"tol": 1e-10, "ridge_factor": 1e-10},
        disp=False, maxiter=200, hess=hess,
    )
    out["newton"] = {
        "x": np.asarray(x_nw, dtype=float).tolist(),
        "fval": float(rv_nw["fopt"]),
        "converged": bool(rv_nw["converged"]),
    }
    x_bf, rv_bf = sm_opt._fit_bfgs(
        fn, grad, x0, (), {"gtol": 1e-8}, disp=False, maxiter=500,
    )
    out["bfgs"] = {
        "x": np.asarray(x_bf, dtype=float).tolist(),
        "fval": float(rv_bf["fopt"]),
        "gopt": np.asarray(rv_bf["gopt"], dtype=float).tolist(),
        "converged": bool(rv_bf["converged"]),
    }
    x_lb, rv_lb = sm_opt._fit_lbfgs(
        fn, grad, x0, (), {"pgtol": 1e-8, "factr": 10.0, "m": 10}, disp=False, maxiter=500,
    )
    out["lbfgs"] = {
        "x": np.asarray(x_lb, dtype=float).tolist(),
        "fval": float(rv_lb["fopt"]),
        "gopt": np.asarray(rv_lb["gopt"], dtype=float).tolist(),
        "converged": bool(rv_lb["converged"]),
    }
    if run_nm:
        x_nm, rv_nm = sm_opt._fit_nm(
            fn, None, x0, (), {"xtol": 1e-4, "ftol": 1e-4}, disp=False, maxiter=nm_maxiter,
        )
        out["nm_default"] = {
            "x": np.asarray(x_nm, dtype=float).tolist(),
            "fval": float(rv_nm["fopt"]),
            "converged": bool(rv_nm["converged"]),
        }
        x_nmt, rv_nmt = sm_opt._fit_nm(
            fn, None, x0, (), {"xtol": 1e-8, "ftol": 1e-8}, disp=False, maxiter=nm_maxiter * 4,
        )
        out["nm_tight"] = {
            "x": np.asarray(x_nmt, dtype=float).tolist(),
            "fval": float(rv_nmt["fopt"]),
            "converged": bool(rv_nmt["converged"]),
        }
    return out


def _gen_opt_core_rosen(sm_opt):
    def f_rosen(x):
        return float((1.0 - x[0]) ** 2 + 100.0 * (x[1] - x[0] ** 2) ** 2)

    def g_rosen(x):
        return np.array([
            -2.0 * (1.0 - x[0]) - 400.0 * x[0] * (x[1] - x[0] ** 2),
            200.0 * (x[1] - x[0] ** 2),
        ], dtype=float)

    def h_rosen(x):
        return np.array([
            [2.0 - 400.0 * (x[1] - 3.0 * x[0] ** 2), -400.0 * x[0]],
            [-400.0 * x[0], 200.0],
        ], dtype=float)

    prob = {"fn": f_rosen, "grad": g_rosen, "hess": h_rosen, "x0": np.array([-1.2, 1.0])}
    return {
        "x0": [-1.2, 1.0],
        "x_exact": [1.0, 1.0],
        "fval_exact": 0.0,
        "methods": _opt_core_run_methods(sm_opt, prob),
    }


def _opt_logit_problem(rng):
    X_log = np.column_stack([np.ones(30), rng.standard_normal((30, 3))])
    p_true = 1.0 / (1.0 + np.exp(-(X_log @ np.array([-0.3, 0.8, -0.6, 0.5]))))
    y_log = (rng.uniform(size=30) < p_true).astype(float)

    def f_logit(b):
        eta = X_log @ np.asarray(b, dtype=float)
        return float(np.sum(np.logaddexp(0.0, eta) - y_log * eta))

    def g_logit(b):
        eta = X_log @ np.asarray(b, dtype=float)
        p = 1.0 / (1.0 + np.exp(-eta))
        return X_log.T @ (p - y_log)

    def h_logit(b):
        eta = X_log @ np.asarray(b, dtype=float)
        p = 1.0 / (1.0 + np.exp(-eta))
        return (X_log.T * (p * (1.0 - p))) @ X_log

    return X_log, y_log, {"fn": f_logit, "grad": g_logit, "hess": h_logit, "x0": np.zeros(4)}


def _gen_opt_core_logit(rng, sm, sm_opt):
    X_log, y_log, prob = _opt_logit_problem(rng)
    sm_logit = sm.Logit(y_log, X_log).fit(disp=False, method="newton", tol=1e-12)
    return {
        "X": X_log.tolist(),
        "y": y_log.tolist(),
        "x0": [0.0, 0.0, 0.0, 0.0],
        "sm_params": sm_logit.params.tolist(),
        "sm_nll": float(-sm_logit.llf),
        "hess_inv_opt": np.linalg.inv(prob["hess"](sm_logit.params)).tolist(),
        "methods": _opt_core_run_methods(sm_opt, prob, nm_maxiter=1500),
    }


def _gen_opt_core_poisson(rng, sm, sm_opt):
    X_poi = np.column_stack([np.ones(30), rng.standard_normal((30, 4)) * 0.5])
    y_poi = rng.poisson(np.exp(X_poi @ np.array([0.6, 0.4, -0.3, 0.25, -0.2]))).astype(float)
    lgamma_yp1 = float(np.sum(sp.gammaln(y_poi + 1.0)))

    def f_pois(b):
        eta = X_poi @ np.asarray(b, dtype=float)
        return float(np.sum(np.exp(eta) - y_poi * eta) + lgamma_yp1)

    def g_pois(b):
        eta = X_poi @ np.asarray(b, dtype=float)
        return X_poi.T @ (np.exp(eta) - y_poi)

    def h_pois(b):
        eta = X_poi @ np.asarray(b, dtype=float)
        return (X_poi.T * np.exp(eta)) @ X_poi

    sm_pois = sm.Poisson(y_poi, X_poi).fit(disp=False, method="newton", tol=1e-12)
    prob = {"fn": f_pois, "grad": g_pois, "hess": h_pois, "x0": np.zeros(5)}
    return {
        "X": X_poi.tolist(),
        "y": y_poi.tolist(),
        "x0": [0.0, 0.0, 0.0, 0.0, 0.0],
        "sm_params": sm_pois.params.tolist(),
        "sm_nll": float(-sm_pois.llf),
        "methods": _opt_core_run_methods(sm_opt, prob, nm_maxiter=2000),
    }


def _gen_opt_core_quad10(rng, sm_opt):
    Q10, _ = np.linalg.qr(rng.standard_normal((10, 10)))
    A10 = Q10 @ np.diag(np.geomspace(1.0, 1e3, 10)) @ Q10.T
    A10 = 0.5 * (A10 + A10.T)
    b10 = rng.standard_normal(10)
    c10 = 3.5
    x_star10 = np.linalg.solve(A10, b10)

    def f_q10(x):
        xv = np.asarray(x, dtype=float)
        return float(0.5 * (xv @ (A10 @ xv)) - b10 @ xv + c10)

    def g_q10(x):
        return A10 @ np.asarray(x, dtype=float) - b10

    def h_q10(_x):
        # Newton adds its ridge to the returned matrix in place.
        return A10.copy()

    prob = {"fn": f_q10, "grad": g_q10, "hess": h_q10, "x0": np.zeros(10)}
    return {
        "A": A10.tolist(),
        "b": b10.tolist(),
        "c": c10,
        "x0": [0.0] * 10,
        "x_exact": x_star10.tolist(),
        "fval_exact": float(f_q10(x_star10)),
        "methods": _opt_core_run_methods(sm_opt, prob, run_nm=False),
    }


def _gen_opt_core_box_quad(sm_opt):
    A3 = np.array([[4.0, 1.2, -0.8], [1.2, 3.0, 0.6], [-0.8, 0.6, 2.5]])
    x_unc = np.array([2.5, -1.8, 0.7])
    b3 = A3 @ x_unc
    c3 = 1.0

    def f_q3(x):
        xv = np.asarray(x, dtype=float)
        return float(0.5 * (xv @ (A3 @ xv)) - b3 @ xv + c3)

    def g_q3(x):
        return A3 @ np.asarray(x, dtype=float) - b3

    specs = [
        ("active_lo_hi", [(-1.0, 1.0), (-0.5, 2.0), (-2.0, 5.0)], [0.0, 0.0, 0.0]),
        ("one_sided", [(0.0, None), (None, -2.0), (None, None)], [1.0, -3.0, 0.0]),
        ("broadcast_nonneg", [(0.0, None), (0.0, None), (0.0, None)], [0.5, 0.5, 0.5]),
        ("pinned", [(0.5, 0.5), (-1.0, 1.0), (-2.0, 2.0)], [0.0, 0.0, 0.0]),
        ("interior_only", [(-5.0, 5.0), (-5.0, 5.0), (-5.0, 5.0)], [0.0, 0.0, 0.0]),
    ]
    cases = []
    for name, bnds, x0 in specs:
        x_opt, rv = sm_opt._fit_lbfgs(
            f_q3, g_q3, np.array(x0, dtype=float), (),
            {"bounds": bnds, "pgtol": 1e-10, "factr": 0.0, "m": 10},
            disp=False, maxiter=200,
        )
        cases.append({
            "name": name,
            "x0": x0,
            "bounds": [[lo, hi] for lo, hi in bnds],
            "x": np.asarray(x_opt, dtype=float).tolist(),
            "fval": float(rv["fopt"]),
            "gopt": np.asarray(rv["gopt"], dtype=float).tolist(),
            "converged": bool(rv["converged"]),
        })
    return {"A": A3.tolist(), "b": b3.tolist(), "c": c3, "cases": cases}


def gen_opt_core():
    """Generate reference values for Wave 4 core multivariate optimisers."""
    import statsmodels.api as sm
    import statsmodels.base.optimizer as sm_opt

    rng = np.random.default_rng(202604)
    rosen = _gen_opt_core_rosen(sm_opt)
    logit_4d = _gen_opt_core_logit(rng, sm, sm_opt)
    poisson_5d = _gen_opt_core_poisson(rng, sm, sm_opt)
    quad_10d = _gen_opt_core_quad10(rng, sm_opt)
    box_quad_3d = _gen_opt_core_box_quad(sm_opt)
    data = {
        "rosenbrock": rosen,
        "logit_4d": logit_4d,
        "poisson_5d": poisson_5d,
        "quad_10d": quad_10d,
        "box_quad_3d": box_quad_3d,
    }
    _write_json("opt_core.json", data)
    sys.stdout.write(
        f"  opt_core.json: rosenbrock, logit_4d, poisson_5d, quad_10d, "
        f"{len(box_quad_3d['cases'])} box_quad_3d cases\n"
    )


def _opt_extra_methods(sm_opt, prob):
    out = {}
    for name, fit, opts in (
        ("cg", sm_opt._fit_cg, {"gtol": 1e-8}),
        ("ncg", sm_opt._fit_ncg, {"avextol": 1e-10}),
        ("powell", sm_opt._fit_powell, {"xtol": 1e-9, "ftol": 1e-12}),
        ("minimize", sm_opt._fit_minimize, {"min_method": "CG", "gtol": 1e-8}),
    ):
        x, rv = fit(
            prob["fn"], prob["grad"], prob["x0"], (), opts,
            disp=False, maxiter=200, hess=prob["hess"],
        )
        out[name] = {
            "x": x.tolist(), "fval": float(rv["fopt"]), "converged": bool(rv["converged"]),
        }
    return {"x0": prob["x0"].tolist(), "methods": out}


def _opt_basin_case(sm_opt, opt, dim):
    def objective(x):
        return float(np.sum(x**2 + 2 * np.sin(5 * x)))

    def gradient(x):
        return 2 * x + 10 * np.cos(5 * x)

    # Outside [-pi/5, 0], x² - 2 or the sign of sin(5x) excludes a lower basin.
    minimum = opt.brentq(gradient, -np.pi / 10, 0)
    x0 = np.full(dim, 0.9)
    opts = {"niter": 60, "stepsize": 1.5, "T": 1.0, "seed": 202605}
    x, rv = sm_opt._fit_basinhopping(objective, gradient, x0, (), opts, disp=False)
    np.testing.assert_allclose(x, minimum, atol=1e-5, rtol=0)
    return {
        "x0": x0.tolist(), "x": [minimum] * dim, "fval": objective(np.full(dim, minimum)),
        "local_min": float(opt.minimize(objective, x0, jac=gradient).fun),
        "sm_fval": float(rv["fopt"]),
    }


def gen_opt_extra():
    import scipy.optimize as opt
    import statsmodels.base.optimizer as sm_opt

    rosen = {
        "fn": opt.rosen, "grad": opt.rosen_der, "hess": opt.rosen_hess, "x0": np.array([-1.2, 1.0]),
    }
    _, _, logit = _opt_logit_problem(np.random.default_rng(202604))
    matrix = np.array([[5.0, 2.0, 0.0], [2.0, 4.0, 1.0], [0.0, 1.0, 3.0]])
    center = np.array([-2.0, 1.0, 4.0])
    quad = {
        "fn": lambda x: float(0.5 * (x - center) @ matrix @ (x - center)),
        "grad": lambda x: matrix @ (x - center),
        "hess": lambda _x: matrix,
        "x0": np.array([7.0, -3.0, 0.0]),
    }
    data = {
        "rosenbrock": _opt_extra_methods(sm_opt, rosen),
        "logit_4d": _opt_extra_methods(sm_opt, logit),
        "quadratic": {**_opt_extra_methods(sm_opt, quad), "A": matrix.tolist(), "center": center.tolist()},
        "basinhopping": [_opt_basin_case(sm_opt, opt, dim) for dim in (1, 2)],
    }
    _write_json("opt_extra.json", data)
    sys.stdout.write("  opt_extra.json: rosenbrock, logit_4d, quadratic, 1D/2D basinhopping\n")


def _model_results(fit):
    fields = ("params", "bse", "tvalues", "pvalues")
    model = {field: np.asarray(getattr(fit, field)).tolist() for field in fields}
    model.update(cov_params=np.asarray(fit.cov_params()).tolist(), df_resid=fit.df_resid,
                 names=fit.model.exog_names, use_t=bool(fit.use_t))
    R = np.eye(len(fit.params))[1:3]
    R[0, 3] = -1
    r = np.array([0.5, -0.05])
    test = fit.t_test((R, r))
    wald = fit.wald_test((R, r), scalar=True)
    return {
        "model": model, "R": R.tolist(), "r": r.tolist(),
        "ci": np.asarray(fit.conf_int()).tolist(),
        "ci80": np.asarray(fit.conf_int(alpha=0.2)).tolist(),
        "effect": test.effect.tolist(), "sd": test.sd.tolist(),
        "tvalue": test.tvalue.tolist(), "pvalue": test.pvalue.tolist(),
        "test_ci": test.conf_int().tolist(),
        "wald": float(wald.statistic), "wald_p": float(wald.pvalue),
    }


def gen_model_helpers():
    import statsmodels.api as sm
    from statsmodels.tools import eval_measures as em
    from statsmodels.tools.transform_model import StandardizeTransform

    criteria = []
    for llf, n, k, variance in [(-42.5, 16, 7, 2.75), (3.25, 5, 3, 0.125), (-1.0, 30, 0, 1.0)]:
        criteria.append({
            "llf": llf, "n": n, "k": k, "variance": variance,
            "ic": [fn(llf, n, k) for fn in (em.aic, em.bic, em.hqic, em.aicc)],
            "sigma": [fn(variance, n, k) for fn in (em.aic_sigma, em.bic_sigma, em.hqic_sigma, em.aicc_sigma)],
        })
    rng = np.random.default_rng(202606)
    iqr = []
    for n in range(1, 34):
        x, y = rng.standard_normal((2, n))
        iqr.append({"x": x.tolist(), "y": y.tolist(), "iqr": float(em.iqr(x, y))})

    longley = sm.datasets.longley.load()
    ols = sm.OLS(longley.endog, sm.add_constant(longley.exog)).fit()
    X, y, _ = _opt_logit_problem(np.random.default_rng(202604))
    logit = sm.Logit(y, X).fit(disp=False)
    transforms = {}
    for name, data in (("intercept", X[:6]), ("no_const", X[:6, 1:])):
        tr = StandardizeTransform(data)
        new = X[6:9, -data.shape[1]:]
        params = rng.standard_normal(data.shape[1])
        transforms[name] = {
            "data": data.tolist(), "mean": tr.mean.tolist(), "scale": tr.scale.tolist(),
            "X": tr.transform(data).tolist(), "new": new.tolist(), "applied": tr.transform(new).tolist(),
            "params": params.tolist(), "original": tr.transform_params(params).tolist(),
        }
    _write_json("model_helpers.json", {
        "criteria": criteria, "iqr": iqr, "longley": _model_results(ols),
        "logit": _model_results(logit), "transforms": transforms,
    })
    sys.stdout.write("  model_helpers.json: criteria, IQR, Longley OLS, Logit, standardization\n")


def _mle_summary(fit):
    from statsmodels.tools import eval_measures as em

    nobs, k = int(fit.nobs), int(fit.df_modelwc)
    llf = float(fit.llf)
    return {
        "params": fit.params.tolist(), "bse": fit.bse.tolist(), "tvalues": fit.tvalues.tolist(),
        "pvalues": fit.pvalues.tolist(), "cov_params": np.asarray(fit.cov_params()).tolist(),
        "nobs": nobs, "df_model": int(fit.df_model), "df_resid": float(fit.df_resid),
        "llf": llf, "aic": float(fit.aic), "bic": float(fit.bic),
        "hqic": float(em.hqic(llf, nobs, k)), "aicc": float(em.aicc(llf, nobs, k)),
        "hessv": np.asarray(fit.hessv).tolist(), "ci": np.asarray(fit.conf_int()).tolist(),
        "converged": bool(fit.mle_retvals["converged"]),
    }


def gen_mle():
    import warnings

    from scipy.special import gammaln
    from statsmodels.base.model import GenericLikelihoodModel

    warnings.simplefilter("ignore")

    class Normal(GenericLikelihoodModel):
        def loglike(self, p):
            return float(np.sum(st.norm.logpdf(self.endog, p[0], np.exp(p[1]))))

    class NegBin(GenericLikelihoodModel):
        def loglikeobs(self, p):
            mu, r = np.exp(self.exog @ p[:3]), np.exp(-p[3])
            y = self.endog
            return (gammaln(y + r) - gammaln(r) - gammaln(y + 1)
                    + r * np.log(r / (r + mu)) + y * np.log(mu / (r + mu)))

    class Exponential(GenericLikelihoodModel):
        def loglike(self, p):
            return len(self.endog) * np.log(p[0]) - p[0] * self.endog.sum()

        def score(self, p):
            return np.array([len(self.endog) / p[0] - self.endog.sum()])

        def hessian(self, p):
            return np.array([[-len(self.endog) / p[0] ** 2]])

    rng = np.random.default_rng(202607)
    y_norm = rng.normal(2.0, 1.5, 40)
    normal = {"y": y_norm.tolist(), "x0": [0.1, 0.1], "fits": {}}
    for name, method, kwds in (("nm", "nm", {}), ("bfgs", "bfgs", {"gtol": 1e-8})):
        fit = Normal(y_norm).fit(start_params=[0.1, 0.1], method=method, maxiter=500, disp=0, **kwds)
        normal["fits"][name] = {"method": method, "opts": kwds, **_mle_summary(fit)}

    rng = np.random.default_rng(202608)
    n = 80
    X = np.column_stack([np.ones(n), rng.standard_normal(n), rng.uniform(-1, 1, n)])
    mu = np.exp(X @ np.array([0.5, 0.4, -0.3]))
    alpha = 0.6
    y_nb = rng.negative_binomial(1 / alpha, 1 / (1 + alpha * mu)).astype(float)
    model = NegBin(y_nb, X, extra_params_names=["lnalpha"])
    fit = model.fit(start_params=[0.1] * 4, method="bfgs", maxiter=500, disp=0, gtol=1e-8)
    nbin = {
        "y": y_nb.tolist(), "X": X.tolist(), "x0": [0.1] * 4,
        "method": "bfgs", "opts": {"gtol": 1e-8}, **_mle_summary(fit),
        "covjac": fit.covjac.tolist(), "bsejac": fit.bsejac.tolist(),
        "covjhj": fit.covjhj.tolist(), "bsejhj": fit.bsejhj.tolist(),
        "contrast": _model_results(fit),
    }

    y_exp = np.random.default_rng(202609).exponential(1 / 2.5, 50)
    fit = Exponential(y_exp).fit(start_params=[1.0], method="newton", maxiter=100, disp=0)
    expo = {"y": y_exp.tolist(), "x0": [1.0], "method": "newton", **_mle_summary(fit),
            "closed_form": float(len(y_exp) / y_exp.sum())}

    _write_json("mle.json", {"normal": normal, "negbin": nbin, "exponential": expo})
    sys.stdout.write("  mle.json: Normal (nm, bfgs), negative binomial loglikeobs, exponential analytic\n")


def gen_substrate_cont():
    psi = np.array([-12.25, -3.5, -1.75, -0.5, 0.25, 0.75, 1, 2, 7.9, 8, 12, 100, 1e5])
    small = np.array([-0.99, -0.1, -1e-4, -1e-5, -1e-16, 0, 1e-16, 1e-5, 1e-4, 0.1, 2])
    logits = np.array([-1000., -700, -40, -1, 0, 1, 40, 1000])
    p = np.array([0.001, 0.01, 0.1, 0.25, 0.49, 0.5, 0.51, 0.75, 0.9, 0.99, 0.999])
    logit_p = np.r_[sys.float_info.min, p, np.nextafter(1., 0.)]
    special = {}
    for name, x, fn in (
        ("digamma", psi, sp.digamma), ("trigamma", psi, lambda z: sp.polygamma(1, z)),
        ("expit", logits, sp.expit), ("logit", logit_p, sp.logit),
        ("log1p", small, sp.log1p), ("expm1", small, sp.expm1),
    ):
        special[name] = {"x": x.tolist(), "y": fn(x).tolist()}
    poly = {}
    for n in (0, 1, 2, 3, 5, 10):
        x = psi if n < 4 else np.array([1.5, 3., 8., 19.])
        poly[f"order{n}"] = {"n": n, "x": x.tolist(), "y": sp.polygamma(n, x).tolist()}
    k = np.array([0, 1, 2, 10, 50, 90, 99, 100])
    lc = sp.gammaln(101) - sp.gammaln(k + 1) - sp.gammaln(101 - k)
    grid = np.array([-12., -3, -0.1, 0, 0.001, 0.1, 0.5, 1, 1.5, 2, 2.01, 3, 5, 10, 25])
    families = {}
    for name, a, b, rv in (
        ("logis", 1.5, 2., st.logistic(1.5, 2.)),
        ("cauchy", -0.1, 1.2, st.cauchy(-0.1, 1.2)),
        ("lnorm", 0.5, 0.75, st.lognorm(0.75, scale=np.exp(0.5))),
        ("weibull", 1.5, 2., st.weibull_min(1.5, scale=2.)),
        ("laplace", 1.5, 0.8, st.laplace(1.5, 0.8)),
        ("gumbel", 1., 1.5, st.gumbel_r(1., 1.5)),
        # scipy uses shape mu/lam and scale lam for mean mu.
        ("invgauss", 2., 3., st.invgauss(2. / 3., scale=3.)),
        ("invgaussSmall", 2., 0.02, st.invgauss(2. / 0.02, scale=0.02)),
        ("invgaussLarge", 2., 1000., st.invgauss(0.002, scale=1000.)),
    ):
        families[name] = {
            "a": a, "b": b, "pdf": rv.pdf(grid).tolist(), "cdf": rv.cdf(grid).tolist(),
            "quantile": rv.ppf(p).tolist(),
        }
    mu = [1., -2., 0.5]
    sigma = [[2., 0.6, -0.2], [0.6, 1., 0.3], [-0.2, 0.3, 1.5]]
    points = [mu, [0., 0., 0.], [1.5, -3., 2.], [-50., 30., 0.]]
    mvn = st.multivariate_normal(mu, sigma)
    _write_json("substrate_cont.json", {
        "special": special, "poly": poly, "lse": float(sp.logsumexp(logits)),
        "choose": {"n": 100, "k": k.tolist(), "y": lc.tolist()},
        "x": grid.tolist(), "p": p.tolist(), "families": families,
        "mvn": {"mu": mu, "sigma": sigma, "x": points, "pdf": mvn.pdf(points).tolist(),
                "logpdf": mvn.logpdf(points).tolist()},
    })
    sys.stdout.write("  substrate_cont.json: special functions, continuous distributions, MVN\n")


def gen_substrate_disc_test():
    p = np.array([1e-8, 0.001, 0.05, 0.25, 0.5, 0.75, 0.95, 0.999, 1 - 1e-8])
    k = [-2, 0, 0.5, 1, 2, 3.7, 4, 7, 10, 20, 50, 100]
    discrete = {}
    for name, args, grid, rv in (
        ("nbinom", [2.5, 0.35], k, st.nbinom(2.5, 0.35)),
        ("nbinomLarge", [150, 0.04], [0, 1000, 3000, 3600, 4000, 6000], st.nbinom(150, 0.04)),
        ("geom", [0.3], k, st.geom(0.3)),
        ("hyper", [40, 13, 18], k, st.hypergeom(40, 13, 18)),
        ("hyperShift", [30, 25, 23], [17, 18, 18.5, 19, 20, 22, 23, 24], st.hypergeom(30, 25, 23)),
    ):
        discrete[name] = {
            "args": args, "k": grid, "pmf": rv.pmf(grid).tolist(),
            "cdf": rv.cdf(np.floor(grid)).tolist(),
            "quantile": rv.ppf(p).tolist(),
        }
    x = [-1, 0, 0.05, 0.1, 0.2, 0.5, 0.8, 1, 1.179999, 1.18, 1.180001, 1.5, 2, 4, 8, 15]
    kp = np.r_[1e-100, p, 1 - 1e-12]
    kolmogorov = {
        "x": x, "cdf": st.kstwobign.cdf(x).tolist(), "sf": st.kstwobign.sf(x).tolist(),
        "p": kp.tolist(), "quantile": st.kstwobign.ppf(kp).tolist(),
    }
    ranges = {}
    for r, v, prob in ((2, 1, 0.95), (3, 3, 0.95), (4, 20, 0.5), (10, 1000, 0.99),
                       (50, 12, 0.025), (5, np.inf, 0.999), (100, np.inf, 0.9)):
        rv = st.studentized_range(r, v)
        q = [0.1, 1, 2, 3.5, 5, 8, 12]
        ranges[f"r{r}"] = {
            "r": r, "v": None if np.isinf(v) else v, "q": q, "cdf": rv.cdf(q).tolist(),
            "sf": rv.sf(q).tolist(), "p": prob, "quantile": float(rv.ppf(prob)),
        }
    _write_json("substrate_disc_test.json", {
        "discrete": discrete, "p": p.tolist(), "kolmogorov": kolmogorov, "ranges": ranges,
    })
    sys.stdout.write("  substrate_disc_test.json: discrete, Kolmogorov, Studentized range\n")


def gen_noncentral():
    from scipy.optimize import brentq

    def residual(nc, dist, x, dfs, prob):
        return dist.cdf(x, *dfs, nc) - prob

    p = [1e-5, 0.01, 0.25, 0.5, 0.95, 0.999]
    data = {"p": p, "divergence": {}}
    for name, dist, cases in (
        ("ncx2", st.ncx2, [(3, 0), (0.5, 1), (5, 4), (10, 20), (50, 50),
                           (10, 100), (500, 200), (1000, 2000)]),
        ("nct", st.nct, [(3, 0), (1, 1), (10, -5), (12.5, 4), (100, 20),
                         (15, -50), (1000, 100), (10, 200)]),
        ("ncf", st.ncf, [(5, 10, 0), (3, 20, 0.1), (1, 10, 1), (3, 20, 5),
                         (5, 10, 20), (10, 100, 50), (5, 10, 100),
                         (30, 500, 200), (2, 100, 2000)]),
    ):
        rows = {}
        for i, args in enumerate(cases):
            rv = dist(*args)
            x = [-2, 0, 0.1, 1, 2, 5, 10, 20, 50, 100, 200, 500, 700, 1000, 3000]
            if name == "nct":
                x = [-200, -100, -50, -5, -1, -0.1, *x[1:]]
            # Boost raises intermediate flags for df=1 and large F arguments.
            # _write_json still rejects every non-finite result.
            with np.errstate(divide="ignore", over="ignore"):
                rows[f"case{i}"] = {
                    "args": args, "x": x, "cdf": rv.cdf(x).tolist(),
                    "quantile": rv.ppf(p).tolist(),
                }
        data[name] = rows

    # Use the smaller beta argument directly where SciPy's distribution
    # wrappers overflow or lose the complement. For F(2,b), SF=(1+2x/b)^(-b/2).
    data["edge_cdf"] = {
        "ncx2": [[199000, 199000, 0, float(st.ncx2.cdf(199000, 199000, 0))]],
        "nct": [[1e155, 0.01, 0, 1 - sp.betainc(0.005, 0.5, 1e-312) / 2]],
        "ncf": [
            [1e308, 2, 0.02, 0, 1 - 10**-3.1],
            [1, 1e12, 3000, 0, 1 - sp.betainc(1500, 5e11, 3000 / (1e12 + 3000))],
        ],
    }
    data["edge_quantile"] = {
        "ncx2": [[0.25, 0.01, 1, float(st.ncx2.ppf(0.25, 0.01, 1))]],
        "nct": [[0.95, 0.01, 1, float(st.nct.ppf(0.95, 0.01, 1))]],
        "ncf": [
            [0.25, 0.01, 10, 1, float(st.ncf.ppf(0.25, 0.01, 10, 1))],
            [0.95, 2, 0.02, 0, (20**100 - 1) / 100],
        ],
    }
    x = float(st.nct.ppf(1e-100, 1000000, -200))
    root = brentq(residual, -210, -190, args=(st.nct, x, (1000000,), 1e-100))
    data["reflected_nct"] = [x, 1000000, 1e-100, root]

    data["ncx2_nc"] = [
        [x, df, prob, float(sp.chndtrinc(x, df, prob))]
        for x, df, prob in [(3, 2, 0.5), (25, 5, 0.25), (110, 10, 0.5),
                            (700, 500, 0.9), (3000, 1000, 0.5)]
    ]
    # ncfdtrinc loses more than 1e-6 even at moderate noncentrality.
    # The Boost roots agree with 45-digit mpmath Poisson-beta sums to 4e-13.
    data["ncf_nc"] = []
    data["divergence"]["ncfdtrinc"] = []
    for x, a, b, prob in [(0.84, 3, 20, 0.5), (2, 3, 20, 0.25),
                          (10, 5, 10, 0.95), (22, 5, 10, 0.5), (8, 30, 500, 0.5)]:
        legacy = float(sp.ncfdtrinc(a, b, prob, x))
        with np.errstate(over="ignore"):
            root = brentq(residual, 0, 500, args=(st.ncf, x, (a, b), prob))
        expected = legacy if abs(legacy - root) < 1e-8 else root
        data["ncf_nc"].append([x, a, b, prob, expected])
        data["divergence"]["ncfdtrinc"].append([x, a, b, prob, legacy, legacy - root])

    data["nct_nc"] = []
    data["nct_nc_large_nc_oracle"] = []
    data["divergence"]["nctdtrinc"] = []
    for x, df, prob in [(-5, 10, 0.9), (0, 3, 0.025), (5, 10, 0.5), (100, 4, 0.1),
                        (200, 10, float(st.nct.cdf(200, 10, 200))), (200, 10, 0.5)]:
        root = brentq(residual, -500, 500, args=(st.nct, x, (df,), prob))
        legacy = float(sp.nctdtrinc(df, prob, x))
        key = "nct_nc_large_nc_oracle" if x == 200 else "nct_nc"
        data[key].append([x, df, prob, root])
        data["divergence"]["nctdtrinc"].append([x, df, prob, legacy, legacy - root])
    _write_json("noncentral.json", data)
    sys.stdout.write("  noncentral.json: noncentral chi-squared, t and F\n")


if __name__ == "__main__":
    print("Generating qstats reference values...")
    with tempfile.TemporaryDirectory(dir=OUT_DIR) as tmp:
        stage = Path(tmp)
        _ACTIVE_DIR = stage
        try:
            gen_special()
            gen_distributions()
            gen_linalg()
            gen_descriptive()
            gen_htest()
            gen_nonparam()
            gen_diagnostics()
            gen_dist_extra()
            gen_la_core()
            gen_la_tools()
            gen_numdiff_root()
            gen_opt_core()
            gen_opt_extra()
            gen_model_helpers()
            gen_mle()
            gen_substrate_cont()
            gen_substrate_disc_test()
            gen_noncentral()
        finally:
            _ACTIVE_DIR = OUT_DIR
        for staged in sorted(stage.glob("*.json")):
            staged.replace(OUT_DIR / staged.name)
    print("Done. All reference JSON files generated.")
