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
        description="Attempt to confirm or falsify Claim 1 from CLAIMS.md."
    )
    parser.add_argument("--seed", type=int, default=42, help="Random seed.")
    parser.add_argument(
        "--paths",
        type=int,
        default=512,
        help="Number of Brownian paths to simulate.",
    )
    parser.add_argument(
        "--horizon",
        type=int,
        default=8192,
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
        help="Number of non-overlapping raw-time windows.",
    )
    parser.add_argument(
        "--bootstrap-reps",
        type=int,
        default=2000,
        help="Bootstrap repetitions for confidence intervals.",
    )
    return parser.parse_args()


def output_dir() -> Path:
    return Path(__file__).resolve().parent


def bootstrap_mean_ci(
    values: np.ndarray,
    rng: np.random.Generator,
    reps: int,
    alpha: float = 0.05,
) -> tuple[float, float]:
    if values.size == 0:
        return (float("nan"), float("nan"))
    if values.size == 1:
        value = float(values[0])
        return (value, value)
    draws = rng.choice(values, size=(reps, values.size), replace=True)
    means = draws.mean(axis=1)
    return (
        float(np.quantile(means, alpha / 2)),
        float(np.quantile(means, 1 - alpha / 2)),
    )


def brownian_envelope(times: np.ndarray, ell: np.ndarray) -> np.ndarray:
    out = np.full(times.shape, np.nan, dtype=float)
    valid = np.isfinite(ell)
    out[valid] = np.sqrt(2.0 * times[valid] * ell[valid])
    return out


def simulate_brownian_paths(
    n_paths: int,
    horizon: int,
    rng: np.random.Generator,
) -> np.ndarray:
    return np.cumsum(rng.normal(size=(n_paths, horizon)), axis=1)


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


def make_non_overlapping_windows(horizon: int, window_count: int) -> list[tuple[int, int]]:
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


def count_events_per_window(
    event_times: np.ndarray,
    windows: list[tuple[int, int]],
) -> np.ndarray:
    counts = np.zeros(len(windows), dtype=int)
    if event_times.size == 0:
        return counts

    for index, (start, end) in enumerate(windows):
        left = np.searchsorted(event_times, start, side="left")
        right = np.searchsorted(event_times, end, side="left")
        counts[index] = right - left
    return counts


def build_path_window_frame(
    normalized_paths: np.ndarray,
    epsilon: float,
    windows: list[tuple[int, int]],
) -> pd.DataFrame:
    rows: list[dict[str, float | int]] = []
    widths = np.array([end - start for start, end in windows], dtype=float)

    for path_id, series in enumerate(normalized_paths):
        event_times = detect_contact_events(series, epsilon)
        counts = count_events_per_window(event_times, windows)

        for window_index, ((start, end), width, count) in enumerate(
            zip(windows, widths, counts, strict=True)
        ):
            rows.append(
                {
                    "path_id": path_id,
                    "window_index": window_index,
                    "window_start": start,
                    "window_end_exclusive": end,
                    "window_width": int(width),
                    "window_midpoint": start + width / 2.0,
                    "contact_count": int(count),
                    "contact_rate": float(count / width),
                }
            )

    return pd.DataFrame(rows)


def summarize_windows(
    path_window_df: pd.DataFrame,
    bootstrap_rng: np.random.Generator,
    reps: int,
) -> pd.DataFrame:
    rows: list[dict[str, float | int]] = []

    for window_index, subset in path_window_df.groupby("window_index", sort=True):
        rates = subset["contact_rate"].to_numpy(dtype=float)
        counts = subset["contact_count"].to_numpy(dtype=float)
        ci_low, ci_high = bootstrap_mean_ci(rates, bootstrap_rng, reps)
        rows.append(
            {
                "window_index": int(window_index),
                "window_start": int(subset["window_start"].iloc[0]),
                "window_end_exclusive": int(subset["window_end_exclusive"].iloc[0]),
                "window_width": int(subset["window_width"].iloc[0]),
                "window_midpoint": float(subset["window_midpoint"].iloc[0]),
                "mean_contact_count": float(np.mean(counts)),
                "mean_contact_rate": float(np.mean(rates)),
                "mean_contact_rate_ci_low": ci_low,
                "mean_contact_rate_ci_high": ci_high,
            }
        )

    return pd.DataFrame(rows)


def evaluate_claim_1(
    path_window_df: pd.DataFrame,
    window_count: int,
    bootstrap_rng: np.random.Generator,
    reps: int,
) -> dict[str, float | int | str]:
    edge_n = max(1, window_count // 3)
    early_windows = list(range(edge_n))
    late_windows = list(range(window_count - edge_n, window_count))

    early = (
        path_window_df[path_window_df["window_index"].isin(early_windows)]
        .groupby("path_id")["contact_rate"]
        .mean()
        .sort_index()
        .to_numpy(dtype=float)
    )
    late = (
        path_window_df[path_window_df["window_index"].isin(late_windows)]
        .groupby("path_id")["contact_rate"]
        .mean()
        .sort_index()
        .to_numpy(dtype=float)
    )

    diff = late - early
    ci_low, ci_high = bootstrap_mean_ci(diff, bootstrap_rng, reps)

    verdict = "inconclusive"
    if ci_high < 0:
        verdict = "supports_claim_1"
    elif ci_low > 0:
        verdict = "challenges_claim_1"

    return {
        "verdict": verdict,
        "edge_window_count": edge_n,
        "early_window_mean_rate": float(np.mean(early)),
        "late_window_mean_rate": float(np.mean(late)),
        "late_minus_early_mean_rate": float(np.mean(diff)),
        "late_minus_early_ci_low": ci_low,
        "late_minus_early_ci_high": ci_high,
    }


def plot_window_rates(window_summary: pd.DataFrame, output_path: Path) -> None:
    plt.figure(figsize=(9, 5))
    plt.errorbar(
        window_summary["window_midpoint"],
        window_summary["mean_contact_rate"],
        yerr=[
            window_summary["mean_contact_rate"] - window_summary["mean_contact_rate_ci_low"],
            window_summary["mean_contact_rate_ci_high"] - window_summary["mean_contact_rate"],
        ],
        marker="o",
        capsize=3,
        linewidth=1.5,
    )
    plt.xlabel("Window midpoint (raw time)")
    plt.ylabel("Mean near-boundary event rate")
    plt.title("Claim 1: Brownian Near-Boundary Event Rate by Non-Overlapping Window")
    plt.tight_layout()
    plt.savefig(output_path, dpi=180)
    plt.close()


def markdown_table(window_summary: pd.DataFrame) -> str:
    header = (
        "| Window | Start | End | Width | Mean Count | Mean Rate | 95% CI |\n"
        "| --- | ---: | ---: | ---: | ---: | ---: | --- |\n"
    )
    lines = []
    for row in window_summary.itertuples(index=False):
        lines.append(
            "| "
            f"{row.window_index} | "
            f"{row.window_start} | "
            f"{row.window_end_exclusive - 1} | "
            f"{row.window_width} | "
            f"{row.mean_contact_count:.3f} | "
            f"{row.mean_contact_rate:.6f} | "
            f"[{row.mean_contact_rate_ci_low:.6f}, {row.mean_contact_rate_ci_high:.6f}] |"
        )
    return header + "\n".join(lines)


def write_results_markdown(
    output_path: Path,
    args: argparse.Namespace,
    windows: list[tuple[int, int]],
    claim_result: dict[str, float | int | str],
    window_summary: pd.DataFrame,
) -> None:
    verdict = str(claim_result["verdict"])
    verdict_label = {
        "supports_claim_1": "Supported",
        "challenges_claim_1": "Challenged",
        "inconclusive": "Inconclusive",
    }[verdict]

    if verdict == "supports_claim_1":
        bottom_line = "This run supports Claim 1."
    elif verdict == "challenges_claim_1":
        bottom_line = "This run challenges Claim 1."
    else:
        bottom_line = "This run is inconclusive for Claim 1."

    window_ranges = ", ".join(f"[{start}, {end - 1}]" for start, end in windows)

    lines = [
        "# Claim 1 Results",
        "",
        "## Claim Under Test",
        "",
        "> For a Brownian path measured against an iterated-logarithm-style envelope, the rate of near-boundary events per unit raw time decreases with time.",
        "",
        "## Operationalization",
        "",
        "- Process family: standard Brownian motion.",
        "- Envelope: `sqrt(2 t log log t)` for `t >= 3`.",
        "- Event rule: one near-boundary event is counted when `|X_t| / envelope(t)` enters the band `>= 1 - epsilon` and is not counted again until it drops below `1 - 2 * epsilon`.",
        "- Time comparison: non-overlapping raw-time windows.",
        f"- Windows used in this run: {window_ranges}.",
        "- Decision rule: compare each path's mean event rate in the first third of windows to its mean event rate in the last third. If the 95% bootstrap interval for `late - early` is fully below zero, the claim is supported. If it is fully above zero, the claim is challenged. Otherwise it is inconclusive.",
        "",
        "## Bottom Line",
        "",
        f"Overall outcome: **{verdict_label}**",
        "",
        bottom_line,
        "",
        f"Early-window mean event rate: `{claim_result['early_window_mean_rate']:.6f}`",
        "",
        f"Late-window mean event rate: `{claim_result['late_window_mean_rate']:.6f}`",
        "",
        f"Late minus early mean event rate: `{claim_result['late_minus_early_mean_rate']:.6f}`",
        "",
        f"95% bootstrap interval for late minus early: `[{claim_result['late_minus_early_ci_low']:.6f}, {claim_result['late_minus_early_ci_high']:.6f}]`",
        "",
        "## Run Configuration",
        "",
        f"- Seed: `{args.seed}`",
        f"- Paths: `{args.paths}`",
        f"- Horizon: `{args.horizon}`",
        f"- Near-boundary epsilon: `{args.epsilon}`",
        f"- Window count: `{args.window_count}`",
        f"- Bootstrap repetitions: `{args.bootstrap_reps}`",
        "",
        "## Window Summary",
        "",
        markdown_table(window_summary),
        "",
        "## Artifacts",
        "",
        "- `claim_1_path_window_rates.csv`: path-level event counts and rates for each non-overlapping window.",
        "- `claim_1_window_summary.csv`: per-window means and bootstrap intervals.",
        "- `claim_1_event_rate.png`: mean event-rate profile across windows.",
        "- `CLAIM_1_RESULTS.md`: this report.",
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

    windows = make_non_overlapping_windows(args.horizon, args.window_count)

    paths = simulate_brownian_paths(args.paths, args.horizon, rng)
    envelope = brownian_envelope(times, ell)
    normalized_paths = np.abs(paths) / envelope[None, :]

    path_window_df = build_path_window_frame(normalized_paths, args.epsilon, windows)
    window_summary = summarize_windows(path_window_df, bootstrap_rng, args.bootstrap_reps)
    claim_result = evaluate_claim_1(
        path_window_df=path_window_df,
        window_count=args.window_count,
        bootstrap_rng=bootstrap_rng,
        reps=args.bootstrap_reps,
    )

    config = {
        "seed": args.seed,
        "paths": args.paths,
        "horizon": args.horizon,
        "epsilon": args.epsilon,
        "window_count": args.window_count,
        "bootstrap_reps": args.bootstrap_reps,
        "windows": [[int(start), int(end)] for start, end in windows],
    }

    path_window_csv = out_dir / "claim_1_path_window_rates.csv"
    window_summary_csv = out_dir / "claim_1_window_summary.csv"
    plot_path = out_dir / "claim_1_event_rate.png"
    results_path = out_dir / "CLAIM_1_RESULTS.md"
    config_path = out_dir / "claim_1_config.json"

    path_window_df.to_csv(path_window_csv, index=False)
    window_summary.to_csv(window_summary_csv, index=False)
    plot_window_rates(window_summary, plot_path)
    write_results_markdown(results_path, args, windows, claim_result, window_summary)
    config_path.write_text(json.dumps(config, indent=2) + "\n")

    print("Claim 1 experiment complete.")
    print(
        "Verdict:",
        claim_result["verdict"],
        f"(late - early mean rate = {claim_result['late_minus_early_mean_rate']:.6f},",
        f"95% CI [{claim_result['late_minus_early_ci_low']:.6f}, {claim_result['late_minus_early_ci_high']:.6f}])",
    )
    print()
    print("Window summary:")
    print(
        window_summary[
            [
                "window_index",
                "window_start",
                "window_end_exclusive",
                "window_width",
                "mean_contact_count",
                "mean_contact_rate",
                "mean_contact_rate_ci_low",
                "mean_contact_rate_ci_high",
            ]
        ].to_string(index=False)
    )
    print()
    print(f"Wrote {path_window_csv}")
    print(f"Wrote {window_summary_csv}")
    print(f"Wrote {plot_path}")
    print(f"Wrote {results_path}")
    print(f"Wrote {config_path}")


if __name__ == "__main__":
    main()
