#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

MPL_CONFIG_DIR = Path(__file__).resolve().parent / ".mpl-cache"
MPL_CONFIG_DIR.mkdir(exist_ok=True)
CACHE_DIR = Path(__file__).resolve().parent / ".cache"
CACHE_DIR.mkdir(exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CONFIG_DIR))
os.environ.setdefault("XDG_CACHE_HOME", str(CACHE_DIR))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Attempt to confirm or falsify Claim 3 from CLAIMS.md."
    )
    parser.add_argument("--seed", type=int, default=42, help="Random seed.")
    parser.add_argument(
        "--paths",
        type=int,
        default=192,
        help="Number of paths per family.",
    )
    parser.add_argument(
        "--horizon",
        type=int,
        default=4096,
        help="Number of time steps per path.",
    )
    parser.add_argument(
        "--epsilon",
        type=float,
        default=0.05,
        help="Depth of the near-envelope band used to define an event.",
    )
    parser.add_argument(
        "--fbm-h",
        type=float,
        nargs="+",
        default=[0.6, 0.7],
        help="Persistent fBm Hurst values to test.",
    )
    parser.add_argument(
        "--ar-rho",
        type=float,
        nargs="+",
        default=[0.3, 0.6],
        help="Positive AR(1) increment correlations to test.",
    )
    parser.add_argument(
        "--bootstrap-reps",
        type=int,
        default=2000,
        help="Bootstrap repetitions for confidence intervals.",
    )
    parser.add_argument(
        "--batch-size",
        type=int,
        default=32,
        help="Batch size for fBm simulation.",
    )
    return parser.parse_args()


def output_dir() -> Path:
    return Path(__file__).resolve().parent


def brownian_envelope(times: np.ndarray, ell: np.ndarray) -> np.ndarray:
    out = np.full(times.shape, np.nan, dtype=float)
    valid = np.isfinite(ell)
    out[valid] = np.sqrt(2.0 * times[valid] * ell[valid])
    return out


def fbm_envelope(times: np.ndarray, ell: np.ndarray, hurst: float) -> np.ndarray:
    out = np.full(times.shape, np.nan, dtype=float)
    valid = np.isfinite(ell)
    out[valid] = (times[valid] ** hurst) * np.sqrt(2.0 * ell[valid])
    return out


def ar1_partial_sum_variance(horizon: int, rho: float) -> np.ndarray:
    times = np.arange(1, horizon + 1, dtype=float)
    variances = np.empty(horizon, dtype=float)
    for index, time in enumerate(times.astype(int), start=0):
        if time == 1:
            variances[index] = 1.0
            continue
        powers = rho ** np.arange(1, time, dtype=float)
        weights = time - np.arange(1, time, dtype=float)
        variances[index] = time + 2.0 * np.sum(weights * powers)
    return variances


def ar1_envelope(times: np.ndarray, ell: np.ndarray, rho: float) -> np.ndarray:
    out = np.full(times.shape, np.nan, dtype=float)
    variances = ar1_partial_sum_variance(len(times), rho)
    valid = np.isfinite(ell)
    out[valid] = np.sqrt(2.0 * variances[valid] * ell[valid])
    return out


def davies_harte_fgn_batch(
    n_paths: int,
    horizon: int,
    hurst: float,
    rng: np.random.Generator,
) -> np.ndarray:
    k = np.arange(0, horizon)
    gamma = 0.5 * (
        np.abs(k - 1) ** (2 * hurst)
        - 2 * (k ** (2 * hurst))
        + (k + 1) ** (2 * hurst)
    )
    row = np.concatenate([gamma, [0.0], gamma[1:][::-1]])
    lam = np.fft.fft(row).real
    if np.any(lam < -1e-10):
        raise ValueError(
            f"Davies-Harte produced negative eigenvalues for H={hurst}. Try a smaller horizon."
        )
    lam = np.clip(lam, 0.0, None)

    m = 2 * horizon
    spectrum = np.zeros((n_paths, m), dtype=np.complex128)
    spectrum[:, 0] = np.sqrt(lam[0] / m) * rng.normal(size=n_paths)
    spectrum[:, horizon] = np.sqrt(lam[horizon] / m) * rng.normal(size=n_paths)

    scales = np.sqrt(lam[1:horizon] / (2 * m))
    a = rng.normal(size=(n_paths, horizon - 1))
    b = rng.normal(size=(n_paths, horizon - 1))
    spectrum[:, 1:horizon] = (a + 1j * b) * scales
    spectrum[:, horizon + 1 :] = np.conj(spectrum[:, 1:horizon][:, ::-1])
    return np.fft.ifft(spectrum, axis=1).real[:, :horizon] * m


def simulate_brownian_paths(
    n_paths: int,
    horizon: int,
    rng: np.random.Generator,
) -> np.ndarray:
    return np.cumsum(rng.normal(size=(n_paths, horizon)), axis=1)


def simulate_fbm_paths(
    n_paths: int,
    horizon: int,
    hurst: float,
    rng: np.random.Generator,
    batch_size: int,
) -> np.ndarray:
    out = np.empty((n_paths, horizon), dtype=float)
    for start in range(0, n_paths, batch_size):
        stop = min(start + batch_size, n_paths)
        fgn = davies_harte_fgn_batch(stop - start, horizon, hurst, rng)
        out[start:stop] = np.cumsum(fgn, axis=1)
    return out


def simulate_ar1_increment_paths(
    n_paths: int,
    horizon: int,
    rho: float,
    rng: np.random.Generator,
) -> np.ndarray:
    increments = np.empty((n_paths, horizon), dtype=float)
    increments[:, 0] = rng.normal(size=n_paths)
    innovation_scale = np.sqrt(1.0 - rho * rho)
    for index in range(1, horizon):
        increments[:, index] = (
            rho * increments[:, index - 1] + innovation_scale * rng.normal(size=n_paths)
        )
    return np.cumsum(increments, axis=1)


def detect_contact_events(normalized: np.ndarray, epsilon: float) -> np.ndarray:
    enter = 1.0 - epsilon
    reset = 1.0 - 2.0 * epsilon

    armed = True
    in_event = False
    peak_idx = -1
    peak_value = -np.inf
    event_times: list[int] = []

    for idx, value in enumerate(normalized):
        if not np.isfinite(value):
            continue

        if in_event:
            if value > peak_value:
                peak_value = float(value)
                peak_idx = idx
            if value < reset:
                event_times.append(peak_idx + 1)
                in_event = False
                armed = True
        else:
            if value < reset:
                armed = True
            if armed and value >= enter:
                in_event = True
                armed = False
                peak_idx = idx
                peak_value = float(value)

    if in_event:
        event_times.append(peak_idx + 1)

    return np.asarray(event_times, dtype=int)


def total_contact_counts(
    paths: np.ndarray,
    envelope: np.ndarray,
    epsilon: float,
) -> np.ndarray:
    normalized = np.abs(paths) / envelope[None, :]
    counts = np.empty(normalized.shape[0], dtype=int)
    for path_id, series in enumerate(normalized):
        counts[path_id] = detect_contact_events(series, epsilon).size
    return counts


def bootstrap_mean_diff_ci(
    left: np.ndarray,
    right: np.ndarray,
    rng: np.random.Generator,
    reps: int,
    alpha: float = 0.05,
) -> tuple[float, float]:
    left_draws = rng.choice(left, size=(reps, left.size), replace=True).mean(axis=1)
    right_draws = rng.choice(right, size=(reps, right.size), replace=True).mean(axis=1)
    diffs = left_draws - right_draws
    return (
        float(np.quantile(diffs, alpha / 2)),
        float(np.quantile(diffs, 1 - alpha / 2)),
    )


def evaluate_family(
    family_group: str,
    parameter_name: str,
    parameter_value: float,
    label: str,
    correlated_counts: np.ndarray,
    brownian_counts: np.ndarray,
    bootstrap_rng: np.random.Generator,
    reps: int,
) -> dict[str, float | str]:
    mean_diff = float(np.mean(correlated_counts) - np.mean(brownian_counts))
    ci_low, ci_high = bootstrap_mean_diff_ci(
        correlated_counts, brownian_counts, bootstrap_rng, reps
    )
    verdict = "inconclusive"
    if ci_high < 0:
        verdict = "supports_claim_3"
    elif ci_low > 0:
        verdict = "challenges_claim_3"

    return {
        "family_group": family_group,
        "parameter_name": parameter_name,
        "parameter_value": float(parameter_value),
        "label": label,
        "brownian_mean_total_contacts": float(np.mean(brownian_counts)),
        "correlated_mean_total_contacts": float(np.mean(correlated_counts)),
        "correlated_minus_brownian_mean": mean_diff,
        "correlated_minus_brownian_ci_low": ci_low,
        "correlated_minus_brownian_ci_high": ci_high,
        "verdict": verdict,
    }


def plot_family_means(summary_df: pd.DataFrame, output_path: Path) -> None:
    errors = np.vstack(
        [
            summary_df["correlated_mean_total_contacts"]
            - summary_df["correlated_minus_brownian_ci_low"]
            - summary_df["brownian_mean_total_contacts"],
            summary_df["correlated_minus_brownian_ci_high"]
            + summary_df["brownian_mean_total_contacts"]
            - summary_df["correlated_mean_total_contacts"],
        ]
    )
    x = np.arange(len(summary_df))
    width = 0.36

    plt.figure(figsize=(10, 5))
    plt.bar(
        x - width / 2,
        summary_df["brownian_mean_total_contacts"],
        width=width,
        label="Brownian",
    )
    plt.bar(
        x + width / 2,
        summary_df["correlated_mean_total_contacts"],
        width=width,
        yerr=errors,
        capsize=3,
        label="Correlated family",
    )
    plt.xticks(x, summary_df["label"], rotation=20)
    plt.ylabel("Mean total normalized near-boundary contacts")
    plt.title("Claim 3: Total Contact Counts by Family")
    plt.legend()
    plt.tight_layout()
    plt.savefig(output_path, dpi=180)
    plt.close()


def markdown_table(summary_df: pd.DataFrame) -> str:
    header = (
        "| Family | Brownian Mean | Correlated Mean | Corr - Brown | 95% CI | Verdict |\n"
        "| --- | ---: | ---: | ---: | --- | --- |\n"
    )
    lines = []
    for row in summary_df.itertuples(index=False):
        verdict_label = {
            "supports_claim_3": "Supported",
            "challenges_claim_3": "Challenged",
            "inconclusive": "Inconclusive",
        }[row.verdict]
        lines.append(
            "| "
            f"{row.label} | "
            f"{row.brownian_mean_total_contacts:.3f} | "
            f"{row.correlated_mean_total_contacts:.3f} | "
            f"{row.correlated_minus_brownian_mean:.3f} | "
            f"[{row.correlated_minus_brownian_ci_low:.3f}, {row.correlated_minus_brownian_ci_high:.3f}] | "
            f"{verdict_label} |"
        )
    return header + "\n".join(lines)


def write_results_markdown(
    output_path: Path,
    args: argparse.Namespace,
    summary_df: pd.DataFrame,
) -> None:
    per_family_sections: list[str] = []
    for row in summary_df.itertuples(index=False):
        verdict_label = {
            "supports_claim_3": "Supported",
            "challenges_claim_3": "Challenged",
            "inconclusive": "Inconclusive",
        }[row.verdict]
        if row.verdict == "supports_claim_3":
            interpretation = "This family shows fewer normalized total contacts than Brownian motion in this run."
        elif row.verdict == "challenges_claim_3":
            interpretation = "This family shows equal or larger normalized total contacts than Brownian motion in this run."
        else:
            interpretation = "This family trends lower than Brownian motion in this run, but the interval still crosses zero."
        per_family_sections.extend(
            [
                f"### {row.label}",
                "",
                f"Verdict: **{verdict_label}**",
                "",
                f"- Brownian mean total contacts: `{row.brownian_mean_total_contacts:.3f}`",
                f"- Correlated-family mean total contacts: `{row.correlated_mean_total_contacts:.3f}`",
                f"- Correlated minus Brownian: `{row.correlated_minus_brownian_mean:.3f}`",
                f"- 95% bootstrap interval: `[{row.correlated_minus_brownian_ci_low:.3f}, {row.correlated_minus_brownian_ci_high:.3f}]`",
                f"- Interpretation: {interpretation}",
                "",
            ]
        )

    lines = [
        "# Claim 3 Results",
        "",
        "## Claim Under Test",
        "",
        "> Over a fixed finite horizon, a positively correlated process with the same marginal variance as Brownian motion has fewer normalized near-boundary events than Brownian motion.",
        "",
        "## Operationalization",
        "",
        "- Baseline family: standard Brownian motion.",
        "- Correlated families tested: persistent fractional Brownian motion and AR(1)-increment paths with positive correlation.",
        "- Envelope normalization: each family uses its own variance-matched envelope.",
        "- Brownian envelope: `sqrt(2 t log log t)` for `t >= 3`.",
        "- fBm envelope: `t^H sqrt(2 log log t)` for `t >= 3`.",
        "- AR(1) envelope: `sqrt(2 Var(S_t) log log t)` using the exact finite-time partial-sum variance, not only the asymptotic diffusion factor.",
        "- Event rule: one near-boundary event is counted when `|X_t| / envelope(t)` enters the band `>= 1 - epsilon` and is not counted again until it drops below `1 - 2 * epsilon`.",
        "- Comparison rule: each correlated family is evaluated separately against Brownian motion over the same fixed horizon.",
        "- Family verdict rule: if the 95% bootstrap interval for `correlated - brownian` is fully below zero, that family supports Claim 3. If it is fully above zero, that family challenges Claim 3. Otherwise it is inconclusive.",
        "- No pooled overall verdict is reported here, because the point of this version of the experiment is to resolve the evidence family by family before revising the claim.",
        "",
        "## Bottom Line",
        "",
        "This report is intentionally family-specific.",
        "",
        "It does not collapse `fBm` and `AR(1)` evidence into one pooled verdict.",
        "",
        "## Run Configuration",
        "",
        f"- Seed: `{args.seed}`",
        f"- Paths per family: `{args.paths}`",
        f"- Horizon: `{args.horizon}`",
        f"- Near-boundary epsilon: `{args.epsilon}`",
        f"- fBm H values: `{', '.join(str(value) for value in args.fbm_h)}`",
        f"- AR(1) rho values: `{', '.join(str(value) for value in args.ar_rho)}`",
        f"- Bootstrap repetitions: `{args.bootstrap_reps}`",
        "",
        "## Family Summary",
        "",
        markdown_table(summary_df),
        "",
        "## Per-Family Results",
        "",
        *per_family_sections,
        "",
        "## Artifacts",
        "",
        "- `claim_3_path_counts.csv`: path-level total contact counts for every tested family.",
        "- `claim_3_family_summary.csv`: per-family mean differences and bootstrap intervals.",
        "- `claim_3_family_totals.png`: mean total-contact comparison plot.",
        "- `CLAIM_3_RESULTS.md`: this report.",
    ]

    output_path.write_text("\n".join(lines) + "\n")


def main() -> None:
    args = parse_args()
    out_dir = output_dir()

    rng = np.random.default_rng(args.seed)
    bootstrap_rng = np.random.default_rng(args.seed + 10_000)

    times = np.arange(1, args.horizon + 1, dtype=int)
    ell = np.full(args.horizon, np.nan, dtype=float)
    valid = times >= 3
    ell[valid] = np.log(np.log(times[valid]))

    brownian_paths = simulate_brownian_paths(args.paths, args.horizon, rng)
    brownian_counts = total_contact_counts(
        brownian_paths,
        brownian_envelope(times, ell),
        args.epsilon,
    )

    path_rows: list[dict[str, str | int]] = []
    for path_id, count in enumerate(brownian_counts):
        path_rows.append(
            {
                "family": "brownian",
                "label": "Brownian",
                "path_id": path_id,
                "total_contacts": int(count),
            }
        )

    per_family: list[dict[str, float | str]] = []

    for hurst in args.fbm_h:
        label = f"fBm H={hurst:.2f}"
        paths = simulate_fbm_paths(
            n_paths=args.paths,
            horizon=args.horizon,
            hurst=hurst,
            rng=rng,
            batch_size=args.batch_size,
        )
        counts = total_contact_counts(paths, fbm_envelope(times, ell, hurst), args.epsilon)
        for path_id, count in enumerate(counts):
            path_rows.append(
                {
                    "family": f"fbm_{hurst:.2f}",
                    "label": label,
                    "path_id": path_id,
                    "total_contacts": int(count),
                }
            )
        per_family.append(
            evaluate_family(
                "fbm",
                "hurst",
                hurst,
                label,
                counts,
                brownian_counts,
                bootstrap_rng,
                args.bootstrap_reps,
            )
        )

    for rho in args.ar_rho:
        label = f"AR(1) increments rho={rho:.2f}"
        paths = simulate_ar1_increment_paths(args.paths, args.horizon, rho, rng)
        counts = total_contact_counts(paths, ar1_envelope(times, ell, rho), args.epsilon)
        for path_id, count in enumerate(counts):
            path_rows.append(
                {
                    "family": f"ar1_{rho:.2f}",
                    "label": label,
                    "path_id": path_id,
                    "total_contacts": int(count),
                }
            )
        per_family.append(
            evaluate_family(
                "ar1",
                "rho",
                rho,
                label,
                counts,
                brownian_counts,
                bootstrap_rng,
                args.bootstrap_reps,
            )
        )

    path_counts_df = pd.DataFrame(path_rows)
    summary_df = pd.DataFrame(per_family)

    config = {
        "seed": args.seed,
        "paths": args.paths,
        "horizon": args.horizon,
        "epsilon": args.epsilon,
        "fbm_h": args.fbm_h,
        "ar_rho": args.ar_rho,
        "bootstrap_reps": args.bootstrap_reps,
        "batch_size": args.batch_size,
    }

    path_counts_csv = out_dir / "claim_3_path_counts.csv"
    family_summary_csv = out_dir / "claim_3_family_summary.csv"
    plot_path = out_dir / "claim_3_family_totals.png"
    results_path = out_dir / "CLAIM_3_RESULTS.md"
    config_path = out_dir / "claim_3_config.json"

    path_counts_df.to_csv(path_counts_csv, index=False)
    summary_df.to_csv(family_summary_csv, index=False)
    plot_family_means(summary_df, plot_path)
    write_results_markdown(results_path, args, summary_df)
    config_path.write_text(json.dumps(config, indent=2) + "\n")

    print("Claim 3 experiment complete.")
    print("Family-specific summary:")
    print(
        summary_df[
            [
                "family_group",
                "parameter_name",
                "parameter_value",
                "label",
                "brownian_mean_total_contacts",
                "correlated_mean_total_contacts",
                "correlated_minus_brownian_mean",
                "correlated_minus_brownian_ci_low",
                "correlated_minus_brownian_ci_high",
                "verdict",
            ]
        ].to_string(index=False)
    )
    print()
    print(f"Wrote {path_counts_csv}")
    print(f"Wrote {family_summary_csv}")
    print(f"Wrote {plot_path}")
    print(f"Wrote {results_path}")
    print(f"Wrote {config_path}")


if __name__ == "__main__":
    main()
