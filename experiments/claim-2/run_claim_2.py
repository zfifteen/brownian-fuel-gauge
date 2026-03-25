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
        description="Attempt to confirm or falsify Claim 2 from CLAIMS.md."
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
        "--bin-count",
        type=int,
        default=8,
        help="Number of non-overlapping raw-time bins for event epochs.",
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


def make_non_overlapping_bins(horizon: int, bin_count: int) -> list[tuple[int, int]]:
    edges = np.linspace(3, horizon + 1, bin_count + 1)
    rounded = np.round(edges).astype(int)
    rounded[0] = 3
    rounded[-1] = horizon + 1

    bins: list[tuple[int, int]] = []
    left = rounded[0]
    for right in rounded[1:]:
        right = max(right, left + 1)
        bins.append((left, right))
        left = right

    if bins[-1][1] != horizon + 1:
        bins[-1] = (bins[-1][0], horizon + 1)

    return bins


def build_gap_frame(
    normalized_paths: np.ndarray,
    epsilon: float,
    bins: list[tuple[int, int]],
) -> pd.DataFrame:
    rows: list[dict[str, float | int]] = []

    for path_id, series in enumerate(normalized_paths):
        event_times = detect_contact_events(series, epsilon)
        if event_times.size < 2:
            continue

        start_times = event_times[:-1]
        next_event_times = event_times[1:]
        raw_gaps = np.diff(event_times)

        for event_time, next_event_time, raw_gap in zip(
            start_times, next_event_times, raw_gaps, strict=True
        ):
            for bin_index, (start, end) in enumerate(bins):
                if start <= event_time < end:
                    rows.append(
                        {
                            "path_id": path_id,
                            "event_time": int(event_time),
                            "next_event_time": int(next_event_time),
                            "raw_gap": int(raw_gap),
                            "bin_index": bin_index,
                            "bin_start": start,
                            "bin_end_exclusive": end,
                            "bin_width": end - start,
                            "bin_midpoint": start + (end - start) / 2.0,
                        }
                    )
                    break

    return pd.DataFrame(rows)


def summarize_bins(
    gap_df: pd.DataFrame,
    bootstrap_rng: np.random.Generator,
    reps: int,
) -> pd.DataFrame:
    rows: list[dict[str, float | int]] = []

    for bin_index, subset in gap_df.groupby("bin_index", sort=True):
        gaps = subset["raw_gap"].to_numpy(dtype=float)
        ci_low, ci_high = bootstrap_mean_ci(gaps, bootstrap_rng, reps)
        rows.append(
            {
                "bin_index": int(bin_index),
                "bin_start": int(subset["bin_start"].iloc[0]),
                "bin_end_exclusive": int(subset["bin_end_exclusive"].iloc[0]),
                "bin_width": int(subset["bin_width"].iloc[0]),
                "bin_midpoint": float(subset["bin_midpoint"].iloc[0]),
                "gap_count": int(len(subset)),
                "path_count": int(subset["path_id"].nunique()),
                "mean_raw_gap": float(np.mean(gaps)),
                "median_raw_gap": float(np.median(gaps)),
                "mean_raw_gap_ci_low": ci_low,
                "mean_raw_gap_ci_high": ci_high,
            }
        )

    return pd.DataFrame(rows)


def evaluate_claim_2(
    gap_df: pd.DataFrame,
    bin_count: int,
    bootstrap_rng: np.random.Generator,
    reps: int,
) -> dict[str, float | int | str]:
    edge_n = max(1, bin_count // 3)
    early_bins = list(range(edge_n))
    late_bins = list(range(bin_count - edge_n, bin_count))

    early_df = gap_df[gap_df["bin_index"].isin(early_bins)].copy()
    late_df = gap_df[gap_df["bin_index"].isin(late_bins)].copy()

    path_ids = np.sort(gap_df["path_id"].unique())
    path_index = pd.Index(path_ids)
    early_grouped = early_df.groupby("path_id")["raw_gap"].agg(["sum", "count"]).reindex(
        path_index, fill_value=0.0
    )
    late_grouped = late_df.groupby("path_id")["raw_gap"].agg(["sum", "count"]).reindex(
        path_index, fill_value=0.0
    )
    early_sums = early_grouped["sum"].to_numpy(dtype=float)
    early_counts = early_grouped["count"].to_numpy(dtype=float)
    late_sums = late_grouped["sum"].to_numpy(dtype=float)
    late_counts = late_grouped["count"].to_numpy(dtype=float)

    bootstrap_diffs = np.empty(reps, dtype=float)

    for rep in range(reps):
        sampled_index = bootstrap_rng.integers(0, path_ids.size, size=path_ids.size)
        multiplicities = np.bincount(sampled_index, minlength=path_ids.size).astype(float)
        sampled_early_sum = float(np.dot(early_sums, multiplicities))
        sampled_early_count = float(np.dot(early_counts, multiplicities))
        sampled_late_sum = float(np.dot(late_sums, multiplicities))
        sampled_late_count = float(np.dot(late_counts, multiplicities))
        bootstrap_diffs[rep] = (sampled_late_sum / sampled_late_count) - (
            sampled_early_sum / sampled_early_count
        )

    ci_low = float(np.quantile(bootstrap_diffs, 0.025))
    ci_high = float(np.quantile(bootstrap_diffs, 0.975))
    verdict = "inconclusive"
    if ci_low > 0:
        verdict = "supports_claim_2"
    elif ci_high < 0:
        verdict = "challenges_claim_2"

    matched = pd.concat(
        [
            early_df.groupby("path_id")["raw_gap"].mean().rename("early_mean_gap"),
            late_df.groupby("path_id")["raw_gap"].mean().rename("late_mean_gap"),
        ],
        axis=1,
    ).dropna()

    return {
        "verdict": verdict,
        "edge_bin_count": edge_n,
        "early_gap_observation_count": int(len(early_df)),
        "late_gap_observation_count": int(len(late_df)),
        "early_path_count": int(early_df["path_id"].nunique()),
        "late_path_count": int(late_df["path_id"].nunique()),
        "matched_path_count": int(len(matched)),
        "early_bin_mean_gap": float(early_df["raw_gap"].mean()) if len(early_df) else float("nan"),
        "late_bin_mean_gap": float(late_df["raw_gap"].mean()) if len(late_df) else float("nan"),
        "late_minus_early_mean_gap": float(late_df["raw_gap"].mean() - early_df["raw_gap"].mean())
        if len(early_df) and len(late_df)
        else float("nan"),
        "late_minus_early_ci_low": ci_low,
        "late_minus_early_ci_high": ci_high,
    }


def plot_gap_profile(bin_summary: pd.DataFrame, output_path: Path) -> None:
    plt.figure(figsize=(9, 5))
    plt.errorbar(
        bin_summary["bin_midpoint"],
        bin_summary["mean_raw_gap"],
        yerr=[
            bin_summary["mean_raw_gap"] - bin_summary["mean_raw_gap_ci_low"],
            bin_summary["mean_raw_gap_ci_high"] - bin_summary["mean_raw_gap"],
        ],
        marker="o",
        capsize=3,
        linewidth=1.5,
    )
    plt.xlabel("Event-time bin midpoint (raw time)")
    plt.ylabel("Mean subsequent raw-time gap")
    plt.yscale("log")
    plt.title("Claim 2: Brownian Inter-Event Gaps by Event Epoch")
    plt.tight_layout()
    plt.savefig(output_path, dpi=180)
    plt.close()


def markdown_table(bin_summary: pd.DataFrame) -> str:
    header = (
        "| Bin | Start | End | Gap Observations | Paths | Mean Gap | Median Gap | 95% CI |\n"
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |\n"
    )
    lines = []
    for row in bin_summary.itertuples(index=False):
        lines.append(
            "| "
            f"{row.bin_index} | "
            f"{row.bin_start} | "
            f"{row.bin_end_exclusive - 1} | "
            f"{row.gap_count} | "
            f"{row.path_count} | "
            f"{row.mean_raw_gap:.3f} | "
            f"{row.median_raw_gap:.3f} | "
            f"[{row.mean_raw_gap_ci_low:.3f}, {row.mean_raw_gap_ci_high:.3f}] |"
        )
    return header + "\n".join(lines)


def write_results_markdown(
    output_path: Path,
    args: argparse.Namespace,
    bins: list[tuple[int, int]],
    claim_result: dict[str, float | int | str],
    bin_summary: pd.DataFrame,
) -> None:
    verdict = str(claim_result["verdict"])
    verdict_label = {
        "supports_claim_2": "Supported",
        "challenges_claim_2": "Challenged",
        "inconclusive": "Inconclusive",
    }[verdict]

    if verdict == "supports_claim_2":
        bottom_line = "This run supports Claim 2."
    elif verdict == "challenges_claim_2":
        bottom_line = "This run challenges Claim 2."
    else:
        bottom_line = "This run is inconclusive for Claim 2."

    bin_ranges = ", ".join(f"[{start}, {end - 1}]" for start, end in bins)

    lines = [
        "# Claim 2 Results",
        "",
        "## Claim Under Test",
        "",
        "> For Brownian motion, the waiting time from one near-boundary event to the next tends to increase as the event occurs later in the path.",
        "",
        "## Operationalization",
        "",
        "- Process family: standard Brownian motion.",
        "- Envelope: `sqrt(2 t log log t)` for `t >= 3`.",
        "- Event rule: one near-boundary event is counted when `|X_t| / envelope(t)` enters the band `>= 1 - epsilon` and is not counted again until it drops below `1 - 2 * epsilon`.",
        "- Gap rule: for each pair of successive events, the raw-time gap is `next_event_time - event_time`.",
        "- Time comparison: event epochs are grouped into non-overlapping raw-time bins according to the earlier event in the pair.",
        f"- Bins used in this run: {bin_ranges}.",
        "- Decision rule: compare the mean subsequent gap in the first third of bins to the mean subsequent gap in the last third, using a bootstrap that resamples whole paths so path-level dependence is preserved while all available gaps remain in play. If the 95% bootstrap interval for `late - early` is fully above zero, the claim is supported. If it is fully below zero, the claim is challenged. Otherwise it is inconclusive.",
        "",
        "## Bottom Line",
        "",
        f"Overall outcome: **{verdict_label}**",
        "",
        bottom_line,
        "",
        f"Early-gap observations used in the comparison: `{claim_result['early_gap_observation_count']}` across `{claim_result['early_path_count']}` paths",
        "",
        f"Late-gap observations used in the comparison: `{claim_result['late_gap_observation_count']}` across `{claim_result['late_path_count']}` paths",
        "",
        f"Matched paths with both early and late gaps: `{claim_result['matched_path_count']}`",
        "",
        f"Early-bin mean subsequent gap: `{claim_result['early_bin_mean_gap']:.3f}`",
        "",
        f"Late-bin mean subsequent gap: `{claim_result['late_bin_mean_gap']:.3f}`",
        "",
        f"Late minus early mean subsequent gap: `{claim_result['late_minus_early_mean_gap']:.3f}`",
        "",
        f"95% bootstrap interval for late minus early: `[{claim_result['late_minus_early_ci_low']:.3f}, {claim_result['late_minus_early_ci_high']:.3f}]`",
        "",
        "## Run Configuration",
        "",
        f"- Seed: `{args.seed}`",
        f"- Paths: `{args.paths}`",
        f"- Horizon: `{args.horizon}`",
        f"- Near-boundary epsilon: `{args.epsilon}`",
        f"- Bin count: `{args.bin_count}`",
        f"- Bootstrap repetitions: `{args.bootstrap_reps}`",
        "",
        "## Bin Summary",
        "",
        markdown_table(bin_summary),
        "",
        "## Artifacts",
        "",
        "- `claim_2_gap_records.csv`: event-pair-level raw gaps and their event-time bins.",
        "- `claim_2_bin_summary.csv`: per-bin means, medians, path counts, and bootstrap intervals.",
        "- `claim_2_gap_profile.png`: mean subsequent gap profile across event-time bins.",
        "- `CLAIM_2_RESULTS.md`: this report.",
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

    bins = make_non_overlapping_bins(args.horizon, args.bin_count)
    paths = simulate_brownian_paths(args.paths, args.horizon, rng)
    envelope = brownian_envelope(times, ell)
    normalized_paths = np.abs(paths) / envelope[None, :]

    gap_df = build_gap_frame(normalized_paths, args.epsilon, bins)
    bin_summary = summarize_bins(gap_df, bootstrap_rng, args.bootstrap_reps)
    claim_result = evaluate_claim_2(
        gap_df=gap_df,
        bin_count=args.bin_count,
        bootstrap_rng=bootstrap_rng,
        reps=args.bootstrap_reps,
    )

    config = {
        "seed": args.seed,
        "paths": args.paths,
        "horizon": args.horizon,
        "epsilon": args.epsilon,
        "bin_count": args.bin_count,
        "bootstrap_reps": args.bootstrap_reps,
        "bins": [[int(start), int(end)] for start, end in bins],
    }

    gap_csv = out_dir / "claim_2_gap_records.csv"
    bin_summary_csv = out_dir / "claim_2_bin_summary.csv"
    plot_path = out_dir / "claim_2_gap_profile.png"
    results_path = out_dir / "CLAIM_2_RESULTS.md"
    config_path = out_dir / "claim_2_config.json"

    gap_df.to_csv(gap_csv, index=False)
    bin_summary.to_csv(bin_summary_csv, index=False)
    plot_gap_profile(bin_summary, plot_path)
    write_results_markdown(results_path, args, bins, claim_result, bin_summary)
    config_path.write_text(json.dumps(config, indent=2) + "\n")

    print("Claim 2 experiment complete.")
    print(
        "Verdict:",
        claim_result["verdict"],
        f"(late - early mean gap = {claim_result['late_minus_early_mean_gap']:.3f},",
        f"95% CI [{claim_result['late_minus_early_ci_low']:.3f}, {claim_result['late_minus_early_ci_high']:.3f}])",
    )
    print(f"Matched paths: {claim_result['matched_path_count']}")
    print()
    print("Bin summary:")
    print(
        bin_summary[
            [
                "bin_index",
                "bin_start",
                "bin_end_exclusive",
                "gap_count",
                "path_count",
                "mean_raw_gap",
                "median_raw_gap",
                "mean_raw_gap_ci_low",
                "mean_raw_gap_ci_high",
            ]
        ].to_string(index=False)
    )
    print()
    print(f"Wrote {gap_csv}")
    print(f"Wrote {bin_summary_csv}")
    print(f"Wrote {plot_path}")
    print(f"Wrote {results_path}")
    print(f"Wrote {config_path}")


if __name__ == "__main__":
    main()
