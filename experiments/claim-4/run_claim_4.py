#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import os
import tempfile
from pathlib import Path

TMP_BASE = Path(tempfile.gettempdir()) / "brownian-fuel-gauge-claim-4-cache"
TMP_BASE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(TMP_BASE / "mpl"))
os.environ.setdefault("XDG_CACHE_HOME", str(TMP_BASE / "xdg"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Attempt to confirm or falsify Claim 4 from CLAIMS.md."
    )
    parser.add_argument("--seed", type=int, default=42, help="Random seed.")
    parser.add_argument(
        "--paths",
        type=int,
        default=512,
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
        "--window-count",
        type=int,
        default=8,
        help="Number of pre-registered non-overlapping raw-time windows.",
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
        default=1500,
        help="Bootstrap repetitions for window and aggregate intervals.",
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
    variances = np.empty(horizon, dtype=float)
    for index, time in enumerate(range(1, horizon + 1)):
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

    for index, value in enumerate(normalized):
        if not np.isfinite(value):
            continue
        if in_event:
            if value > peak_value:
                peak_value = float(value)
                peak_idx = index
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
                peak_idx = index
                peak_value = float(value)

    if in_event:
        event_times.append(peak_idx + 1)

    return np.asarray(event_times, dtype=int)


def make_windows(horizon: int, window_count: int) -> list[tuple[int, int]]:
    edges = np.linspace(3, horizon + 1, window_count + 1)
    rounded = np.round(edges).astype(int)
    rounded[0] = 3
    rounded[-1] = horizon + 1

    windows: list[tuple[int, int]] = []
    left = rounded[0]
    for right in rounded[1:]:
        right = max(right, left + 1)
        windows.append((left, right))
        left = right

    if windows[-1][1] != horizon + 1:
        windows[-1] = (windows[-1][0], horizon + 1)
    return windows


def path_window_rates(
    paths: np.ndarray,
    envelope: np.ndarray,
    epsilon: float,
    windows: list[tuple[int, int]],
) -> np.ndarray:
    normalized = np.abs(paths) / envelope[None, :]
    rates = np.zeros((normalized.shape[0], len(windows)), dtype=float)
    for path_id, series in enumerate(normalized):
        event_times = detect_contact_events(series, epsilon)
        for window_index, (start, end) in enumerate(windows):
            left = np.searchsorted(event_times, start, side="left")
            right = np.searchsorted(event_times, end, side="left")
            rates[path_id, window_index] = (right - left) / (end - start)
    return rates


def bootstrap_window_diffs(
    family_rates: np.ndarray,
    brownian_rates: np.ndarray,
    reps: int,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    window_count = family_rates.shape[1]
    window_diffs = family_rates.mean(axis=0) - brownian_rates.mean(axis=0)
    bootstrap_window = np.empty((reps, window_count), dtype=float)
    bootstrap_aggregate = np.empty(reps, dtype=float)

    for rep in range(reps):
        family_idx = rng.integers(0, family_rates.shape[0], size=family_rates.shape[0])
        brownian_idx = rng.integers(
            0, brownian_rates.shape[0], size=brownian_rates.shape[0]
        )
        family_mean = family_rates[family_idx].mean(axis=0)
        brownian_mean = brownian_rates[brownian_idx].mean(axis=0)
        diffs = family_mean - brownian_mean
        bootstrap_window[rep] = diffs
        bootstrap_aggregate[rep] = float(np.mean(diffs))

    return window_diffs, bootstrap_window, bootstrap_aggregate


def evaluate_family_window_effect(
    family_group: str,
    parameter_name: str,
    parameter_value: float,
    label: str,
    family_rates: np.ndarray,
    brownian_rates: np.ndarray,
    bootstrap_rng: np.random.Generator,
    reps: int,
) -> tuple[dict[str, float | str], pd.DataFrame]:
    window_diffs, bootstrap_window, bootstrap_aggregate = bootstrap_window_diffs(
        family_rates,
        brownian_rates,
        reps,
        bootstrap_rng,
    )
    aggregate_mean = float(np.mean(window_diffs))
    aggregate_ci_low = float(np.quantile(bootstrap_aggregate, 0.025))
    aggregate_ci_high = float(np.quantile(bootstrap_aggregate, 0.975))

    verdict = "inconclusive"
    if aggregate_ci_high < 0:
        verdict = "supports_claim_4"
    elif aggregate_ci_low > 0:
        verdict = "challenges_claim_4"

    window_rows: list[dict[str, float | int | str]] = []
    for window_index in range(family_rates.shape[1]):
        ci_low = float(np.quantile(bootstrap_window[:, window_index], 0.025))
        ci_high = float(np.quantile(bootstrap_window[:, window_index], 0.975))
        window_verdict = "inconclusive"
        if ci_high < 0:
            window_verdict = "supports_claim_4"
        elif ci_low > 0:
            window_verdict = "challenges_claim_4"
        window_rows.append(
            {
                "family_group": family_group,
                "parameter_name": parameter_name,
                "parameter_value": float(parameter_value),
                "label": label,
                "window_index": int(window_index),
                "brownian_mean_rate": float(brownian_rates[:, window_index].mean()),
                "correlated_mean_rate": float(family_rates[:, window_index].mean()),
                "correlated_minus_brownian_mean_rate": float(window_diffs[window_index]),
                "correlated_minus_brownian_ci_low": ci_low,
                "correlated_minus_brownian_ci_high": ci_high,
                "verdict": window_verdict,
            }
        )

    family_summary = {
        "family_group": family_group,
        "parameter_name": parameter_name,
        "parameter_value": float(parameter_value),
        "label": label,
        "brownian_mean_window_rate": float(brownian_rates.mean()),
        "correlated_mean_window_rate": float(family_rates.mean()),
        "aggregate_correlated_minus_brownian_mean_rate": aggregate_mean,
        "aggregate_correlated_minus_brownian_ci_low": aggregate_ci_low,
        "aggregate_correlated_minus_brownian_ci_high": aggregate_ci_high,
        "verdict": verdict,
    }
    return family_summary, pd.DataFrame(window_rows)


def plot_window_effects(
    window_summary_df: pd.DataFrame,
    output_path: Path,
) -> None:
    plt.figure(figsize=(10, 6))
    for label, subset in window_summary_df.groupby("label", sort=False):
        plt.plot(
            subset["window_index"],
            subset["correlated_minus_brownian_mean_rate"],
            marker="o",
            label=label,
        )
    plt.axhline(0.0, color="black", linewidth=1, linestyle="--")
    plt.xlabel("Window index")
    plt.ylabel("Correlated minus Brownian mean rate")
    plt.title("Claim 4: Family-Specific Fixed-Window Rate Differences")
    plt.legend()
    plt.tight_layout()
    plt.savefig(output_path, dpi=180)
    plt.close()


def family_markdown_table(family_summary_df: pd.DataFrame) -> str:
    header = (
        "| Family | Brownian Mean Rate | Correlated Mean Rate | Corr - Brown | 95% CI | Verdict |\n"
        "| --- | ---: | ---: | ---: | --- | --- |\n"
    )
    lines = []
    for row in family_summary_df.itertuples(index=False):
        verdict_label = {
            "supports_claim_4": "Supported",
            "challenges_claim_4": "Challenged",
            "inconclusive": "Inconclusive",
        }[row.verdict]
        lines.append(
            "| "
            f"{row.label} | "
            f"{row.brownian_mean_window_rate:.6f} | "
            f"{row.correlated_mean_window_rate:.6f} | "
            f"{row.aggregate_correlated_minus_brownian_mean_rate:.6f} | "
            f"[{row.aggregate_correlated_minus_brownian_ci_low:.6f}, {row.aggregate_correlated_minus_brownian_ci_high:.6f}] | "
            f"{verdict_label} |"
        )
    return header + "\n".join(lines)


def per_window_markdown_table(window_summary_df: pd.DataFrame, label: str) -> str:
    subset = window_summary_df[window_summary_df["label"] == label].sort_values("window_index")
    header = (
        "| Window | Brownian Rate | Correlated Rate | Corr - Brown | 95% CI | Verdict |\n"
        "| ---: | ---: | ---: | ---: | --- | --- |\n"
    )
    lines = []
    for row in subset.itertuples(index=False):
        verdict_label = {
            "supports_claim_4": "Supported",
            "challenges_claim_4": "Challenged",
            "inconclusive": "Inconclusive",
        }[row.verdict]
        lines.append(
            "| "
            f"{row.window_index} | "
            f"{row.brownian_mean_rate:.6f} | "
            f"{row.correlated_mean_rate:.6f} | "
            f"{row.correlated_minus_brownian_mean_rate:.6f} | "
            f"[{row.correlated_minus_brownian_ci_low:.6f}, {row.correlated_minus_brownian_ci_high:.6f}] | "
            f"{verdict_label} |"
        )
    return header + "\n".join(lines)


def write_results_markdown(
    output_path: Path,
    args: argparse.Namespace,
    windows: list[tuple[int, int]],
    family_summary_df: pd.DataFrame,
    window_summary_df: pd.DataFrame,
) -> None:
    window_ranges = ", ".join(f"[{start}, {end - 1}]" for start, end in windows)
    family_sections: list[str] = []
    for row in family_summary_df.itertuples(index=False):
        verdict_label = {
            "supports_claim_4": "Supported",
            "challenges_claim_4": "Challenged",
            "inconclusive": "Inconclusive",
        }[row.verdict]
        family_sections.extend(
            [
                f"### {row.label}",
                "",
                f"Verdict: **{verdict_label}**",
                "",
                f"- Brownian mean window rate: `{row.brownian_mean_window_rate:.6f}`",
                f"- Correlated-family mean window rate: `{row.correlated_mean_window_rate:.6f}`",
                f"- Aggregate correlated minus Brownian mean rate: `{row.aggregate_correlated_minus_brownian_mean_rate:.6f}`",
                f"- Aggregate 95% CI: `[{row.aggregate_correlated_minus_brownian_ci_low:.6f}, {row.aggregate_correlated_minus_brownian_ci_high:.6f}]`",
                "",
                per_window_markdown_table(window_summary_df, row.label),
                "",
            ]
        )

    lines = [
        "# Claim 4 Results",
        "",
        "## Claim Under Test",
        "",
        "> Over a fixed raw-time window, a positively correlated process has fewer normalized near-boundary events than Brownian motion, when both are compared from the same starting condition.",
        "",
        "## Operationalization",
        "",
        "- Baseline family: standard Brownian motion.",
        "- Correlated families tested: persistent fractional Brownian motion and AR(1)-increment paths with positive correlation.",
        "- Same starting condition: all paths start at zero.",
        "- Envelope normalization: each family uses its own variance-matched envelope.",
        "- Brownian envelope: `sqrt(2 t log log t)` for `t >= 3`.",
        "- fBm envelope: `t^H sqrt(2 log log t)` for `t >= 3`.",
        "- AR(1) envelope: `sqrt(2 Var(S_t) log log t)` using the exact finite-time partial-sum variance.",
        "- Event rule: one near-boundary event is counted when `|X_t| / envelope(t)` enters the band `>= 1 - epsilon` and is not counted again until it drops below `1 - 2 * epsilon`.",
        "- Fixed-window design: the horizon is partitioned into pre-registered non-overlapping raw-time windows.",
        f"- Windows used in this run: {window_ranges}.",
        "- Primary family-level endpoint: the equal-weight average of window-specific rate differences (`correlated - brownian`) across the full pre-registered window set.",
        "- Family verdict rule: if the family-level aggregate 95% bootstrap interval is fully below zero, that family supports Claim 4. If it is fully above zero, that family challenges Claim 4. Otherwise it is inconclusive.",
        "- Per-window results are reported as diagnostics, not as the sole decision rule.",
        "",
        "## Run Configuration",
        "",
        f"- Seed: `{args.seed}`",
        f"- Paths per family: `{args.paths}`",
        f"- Horizon: `{args.horizon}`",
        f"- Near-boundary epsilon: `{args.epsilon}`",
        f"- Window count: `{args.window_count}`",
        f"- fBm H values: `{', '.join(str(value) for value in args.fbm_h)}`",
        f"- AR(1) rho values: `{', '.join(str(value) for value in args.ar_rho)}`",
        f"- Bootstrap repetitions: `{args.bootstrap_reps}`",
        "",
        "## Family Summary",
        "",
        family_markdown_table(family_summary_df),
        "",
        "## Per-Family Results",
        "",
        *family_sections,
        "",
        "## Artifacts",
        "",
        "- `claim_4_path_window_rates.csv`: path-level window contact rates for every family.",
        "- `claim_4_family_summary.csv`: family-level aggregate window-effect estimates and intervals.",
        "- `claim_4_window_summary.csv`: per-window rate differences and intervals.",
        "- `claim_4_window_differences.png`: plot of family-specific per-window differences.",
        "- `CLAIM_4_RESULTS.md`: this report.",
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
    windows = make_windows(args.horizon, args.window_count)

    brownian_paths = simulate_brownian_paths(args.paths, args.horizon, rng)
    brownian_rates = path_window_rates(
        brownian_paths,
        brownian_envelope(times, ell),
        args.epsilon,
        windows,
    )

    path_rows: list[dict[str, float | int | str]] = []
    family_rows: list[dict[str, float | str]] = []
    window_frames: list[pd.DataFrame] = []

    def append_path_rows(label: str, family: str, values: np.ndarray) -> None:
        for path_id in range(values.shape[0]):
            for window_index, (start, end) in enumerate(windows):
                path_rows.append(
                    {
                        "family": family,
                        "label": label,
                        "path_id": int(path_id),
                        "window_index": int(window_index),
                        "window_start": int(start),
                        "window_end_exclusive": int(end),
                        "window_rate": float(values[path_id, window_index]),
                    }
                )

    append_path_rows("Brownian", "brownian", brownian_rates)

    for hurst in args.fbm_h:
        label = f"fBm H={hurst:.2f}"
        paths = simulate_fbm_paths(
            args.paths,
            args.horizon,
            hurst,
            rng,
            args.batch_size,
        )
        rates = path_window_rates(paths, fbm_envelope(times, ell, hurst), args.epsilon, windows)
        append_path_rows(label, f"fbm_{hurst:.2f}", rates)
        family_summary, window_summary = evaluate_family_window_effect(
            "fbm",
            "hurst",
            hurst,
            label,
            rates,
            brownian_rates,
            bootstrap_rng,
            args.bootstrap_reps,
        )
        family_rows.append(family_summary)
        window_frames.append(window_summary)

    for rho in args.ar_rho:
        label = f"AR(1) increments rho={rho:.2f}"
        paths = simulate_ar1_increment_paths(args.paths, args.horizon, rho, rng)
        rates = path_window_rates(paths, ar1_envelope(times, ell, rho), args.epsilon, windows)
        append_path_rows(label, f"ar1_{rho:.2f}", rates)
        family_summary, window_summary = evaluate_family_window_effect(
            "ar1",
            "rho",
            rho,
            label,
            rates,
            brownian_rates,
            bootstrap_rng,
            args.bootstrap_reps,
        )
        family_rows.append(family_summary)
        window_frames.append(window_summary)

    path_window_df = pd.DataFrame(path_rows)
    family_summary_df = pd.DataFrame(family_rows)
    window_summary_df = pd.concat(window_frames, ignore_index=True)

    config = {
        "seed": args.seed,
        "paths": args.paths,
        "horizon": args.horizon,
        "epsilon": args.epsilon,
        "window_count": args.window_count,
        "fbm_h": args.fbm_h,
        "ar_rho": args.ar_rho,
        "bootstrap_reps": args.bootstrap_reps,
        "windows": [[int(start), int(end)] for start, end in windows],
    }

    path_csv = out_dir / "claim_4_path_window_rates.csv"
    family_csv = out_dir / "claim_4_family_summary.csv"
    window_csv = out_dir / "claim_4_window_summary.csv"
    plot_path = out_dir / "claim_4_window_differences.png"
    report_path = out_dir / "CLAIM_4_RESULTS.md"
    config_path = out_dir / "claim_4_config.json"

    path_window_df.to_csv(path_csv, index=False)
    family_summary_df.to_csv(family_csv, index=False)
    window_summary_df.to_csv(window_csv, index=False)
    plot_window_effects(window_summary_df, plot_path)
    write_results_markdown(report_path, args, windows, family_summary_df, window_summary_df)
    config_path.write_text(json.dumps(config, indent=2) + "\n")

    print("Claim 4 experiment complete.")
    print()
    print("Family-specific summary:")
    print(
        family_summary_df[
            [
                "family_group",
                "parameter_name",
                "parameter_value",
                "label",
                "brownian_mean_window_rate",
                "correlated_mean_window_rate",
                "aggregate_correlated_minus_brownian_mean_rate",
                "aggregate_correlated_minus_brownian_ci_low",
                "aggregate_correlated_minus_brownian_ci_high",
                "verdict",
            ]
        ].to_string(index=False)
    )
    print()
    print(f"Wrote {path_csv}")
    print(f"Wrote {family_csv}")
    print(f"Wrote {window_csv}")
    print(f"Wrote {plot_path}")
    print(f"Wrote {report_path}")
    print(f"Wrote {config_path}")


if __name__ == "__main__":
    main()
