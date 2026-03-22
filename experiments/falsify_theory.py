#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Attempt to falsify the direct claims made in THEORY.md."
    )
    parser.add_argument("--seed", type=int, default=42, help="Random seed.")
    parser.add_argument(
        "--paths",
        type=int,
        default=128,
        help="Number of simulated paths per family.",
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
        help="Depth of the near-envelope band used to count contact events.",
    )
    parser.add_argument(
        "--window-count",
        type=int,
        default=8,
        help="Number of fixed-width raw-time windows for the thinning test.",
    )
    parser.add_argument(
        "--window-width",
        type=int,
        default=0,
        help="Fixed raw-time window width. If 0, uses horizon // 16.",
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
        "--recovery-bins",
        type=int,
        default=3,
        help="Number of event-time bins for descriptive recovery summaries.",
    )
    parser.add_argument(
        "--bootstrap-reps",
        type=int,
        default=1000,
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
    return Path(__file__).resolve().with_suffix("")


def make_log_spaced_points(start: int, stop: int, count: int) -> np.ndarray:
    if count <= 1:
        return np.array([start], dtype=int)

    needed = count
    samples = count
    while True:
        points = np.unique(
            np.clip(np.round(np.geomspace(start, stop, samples)).astype(int), start, stop)
        )
        if points[0] != start:
            points = np.insert(points, 0, start)
        if points[-1] != stop:
            points = np.append(points, stop)
        points = np.unique(points)
        if len(points) >= needed:
            selector = np.round(np.linspace(0, len(points) - 1, needed)).astype(int)
            return np.sort(points[selector])
        samples += 1


def bootstrap_mean_ci(
    values: np.ndarray,
    rng: np.random.Generator,
    reps: int,
    alpha: float = 0.05,
) -> tuple[float, float]:
    if values.size == 0:
        return (float("nan"), float("nan"))
    if values.size == 1:
        return (float(values[0]), float(values[0]))
    draws = rng.choice(values, size=(reps, values.size), replace=True)
    means = draws.mean(axis=1)
    return (
        float(np.quantile(means, alpha / 2)),
        float(np.quantile(means, 1 - alpha / 2)),
    )


def bootstrap_mean_diff_ci(
    left: np.ndarray,
    right: np.ndarray,
    rng: np.random.Generator,
    reps: int,
    alpha: float = 0.05,
) -> tuple[float, float]:
    if left.size == 0 or right.size == 0:
        return (float("nan"), float("nan"))
    left_draws = rng.choice(left, size=(reps, left.size), replace=True).mean(axis=1)
    right_draws = rng.choice(right, size=(reps, right.size), replace=True).mean(axis=1)
    diffs = left_draws - right_draws
    return (
        float(np.quantile(diffs, alpha / 2)),
        float(np.quantile(diffs, 1 - alpha / 2)),
    )


def brownian_envelope(times: np.ndarray, ell: np.ndarray, sigma: float = 1.0) -> np.ndarray:
    out = np.full(times.shape, np.nan, dtype=float)
    valid = np.isfinite(ell)
    out[valid] = sigma * np.sqrt(2.0 * times[valid] * ell[valid])
    return out


def fbm_envelope(times: np.ndarray, ell: np.ndarray, hurst: float, sigma: float = 1.0) -> np.ndarray:
    out = np.full(times.shape, np.nan, dtype=float)
    valid = np.isfinite(ell)
    out[valid] = sigma * (times[valid] ** hurst) * np.sqrt(2.0 * ell[valid])
    return out


def ar1_envelope(times: np.ndarray, ell: np.ndarray, rho: float) -> np.ndarray:
    sigma_eff = np.sqrt((1.0 + rho) / (1.0 - rho))
    return brownian_envelope(times, ell, sigma=sigma_eff)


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
            f"Davies-Harte produced negative eigenvalues for H={hurst}. "
            "Try a smaller horizon."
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
    n_paths: int, horizon: int, rng: np.random.Generator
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
    for idx in range(1, horizon):
        increments[:, idx] = rho * increments[:, idx - 1] + innovation_scale * rng.normal(
            size=n_paths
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


def count_events_in_windows(
    event_times: np.ndarray,
    window_starts: np.ndarray,
    window_width: int,
) -> np.ndarray:
    if event_times.size == 0:
        return np.zeros(len(window_starts), dtype=int)
    left = np.searchsorted(event_times, window_starts, side="left")
    right = np.searchsorted(event_times, window_starts + window_width, side="left")
    return right - left


def analyze_family(
    family: str,
    label: str,
    paths: np.ndarray,
    envelope: np.ndarray,
    epsilon: float,
    window_starts: np.ndarray,
    window_width: int,
    ell: np.ndarray,
    recovery_bins: int,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    normalized = np.abs(paths) / envelope[None, :]
    path_rows: list[dict[str, object]] = []
    window_rows: list[dict[str, object]] = []

    for path_id, series in enumerate(normalized):
        event_times = detect_contact_events(series, epsilon)
        path_rows.append(
            {
                "family": family,
                "label": label,
                "path_id": path_id,
                "total_contacts": int(event_times.size),
            }
        )
        counts = count_events_in_windows(event_times, window_starts, window_width)
        for start, count in zip(window_starts, counts):
            window_rows.append(
                {
                    "family": family,
                    "label": label,
                    "path_id": path_id,
                    "window_start": int(start),
                    "window_end": int(start + window_width),
                    "window_midpoint": float(start + window_width / 2.0),
                    "contact_count": int(count),
                }
            )

    path_df = pd.DataFrame(path_rows)
    window_df = pd.DataFrame(window_rows)

    if family == "brownian":
        recovery_rows: list[dict[str, object]] = []
        bin_edges = make_log_spaced_points(3, len(envelope) + 1, recovery_bins + 1)
        for path_id, series in enumerate(normalized):
            event_times = detect_contact_events(series, epsilon)
            if event_times.size < 2:
                continue
            raw_gaps = np.diff(event_times)
            loglog_gaps = ell[event_times[1:] - 1] - ell[event_times[:-1] - 1]
            for low, high in zip(bin_edges[:-1], bin_edges[1:]):
                in_bin = (event_times[:-1] >= low) & (event_times[:-1] < high)
                for raw_gap, loglog_gap in zip(raw_gaps[in_bin], loglog_gaps[in_bin]):
                    recovery_rows.append(
                        {
                            "family": family,
                            "label": label,
                            "path_id": path_id,
                            "bin_label": f"{low}-{high - 1}",
                            "raw_gap": int(raw_gap),
                            "loglog_gap": float(loglog_gap),
                        }
                    )
        recovery_df = pd.DataFrame(recovery_rows)
    else:
        recovery_df = pd.DataFrame(columns=["family", "label", "path_id", "bin_label", "raw_gap", "loglog_gap"])

    return path_df, window_df, recovery_df


def summarize_brownian_thinning(
    window_counts: pd.DataFrame,
    window_starts: np.ndarray,
    rng: np.random.Generator,
    reps: int,
) -> dict[str, object]:
    brown = window_counts[window_counts["family"] == "brownian"].copy()
    edge_n = max(1, len(window_starts) // 3)
    early_starts = set(window_starts[:edge_n])
    late_starts = set(window_starts[-edge_n:])

    early = (
        brown[brown["window_start"].isin(early_starts)]
        .groupby("path_id")["contact_count"]
        .mean()
        .sort_index()
        .to_numpy(dtype=float)
    )
    late = (
        brown[brown["window_start"].isin(late_starts)]
        .groupby("path_id")["contact_count"]
        .mean()
        .sort_index()
        .to_numpy(dtype=float)
    )

    diff = late - early
    ci_low, ci_high = bootstrap_mean_ci(diff, rng, reps)
    verdict = "inconclusive"
    if ci_high < 0:
        verdict = "supports"
    elif ci_low > 0:
        verdict = "challenges"

    return {
        "verdict": verdict,
        "early_window_mean": float(np.mean(early)),
        "late_window_mean": float(np.mean(late)),
        "late_minus_early_mean": float(np.mean(diff)),
        "late_minus_early_ci_low": ci_low,
        "late_minus_early_ci_high": ci_high,
    }


def summarize_correlated_comparisons(
    path_summaries: pd.DataFrame,
    family_labels: list[str],
    rng: np.random.Generator,
    reps: int,
) -> dict[str, object]:
    brown = path_summaries[path_summaries["family"] == "brownian"]["total_contacts"].to_numpy(
        dtype=float
    )
    per_family: list[dict[str, object]] = []
    verdicts: list[str] = []

    for label in family_labels:
        comp = path_summaries[path_summaries["label"] == label]["total_contacts"].to_numpy(
            dtype=float
        )
        ci_low, ci_high = bootstrap_mean_diff_ci(comp, brown, rng, reps)
        mean_diff = float(np.mean(comp) - np.mean(brown))
        verdict = "inconclusive"
        if ci_high < 0:
            verdict = "supports"
        elif ci_low > 0:
            verdict = "challenges"
        verdicts.append(verdict)
        per_family.append(
            {
                "label": label,
                "brownian_mean_total": float(np.mean(brown)),
                "correlated_mean_total": float(np.mean(comp)),
                "correlated_minus_brownian_mean": mean_diff,
                "correlated_minus_brownian_ci_low": ci_low,
                "correlated_minus_brownian_ci_high": ci_high,
                "verdict": verdict,
            }
        )

    overall = "inconclusive"
    if any(v == "challenges" for v in verdicts):
        overall = "challenges"
    elif verdicts and all(v == "supports" for v in verdicts):
        overall = "supports"

    return {"overall_verdict": overall, "per_family": per_family}


def summarize_brownian_recovery(
    recovery_rows: pd.DataFrame,
) -> dict[str, object]:
    if recovery_rows.empty:
        return {"bin_summaries": []}

    rows: list[dict[str, object]] = []
    for bin_label, subset in recovery_rows.groupby("bin_label", sort=False):
        rows.append(
            {
                "bin_label": str(bin_label),
                "count": int(len(subset)),
                "raw_gap_mean": float(subset["raw_gap"].mean()),
                "raw_gap_median": float(subset["raw_gap"].median()),
                "loglog_gap_mean": float(subset["loglog_gap"].mean()),
                "loglog_gap_median": float(subset["loglog_gap"].median()),
            }
        )
    return {"bin_summaries": rows}


def overall_verdict(thinning: dict[str, object], correlated: dict[str, object]) -> str:
    if thinning["verdict"] == "challenges" or correlated["overall_verdict"] == "challenges":
        return "challenged_by_this_run"
    if thinning["verdict"] == "supports" and correlated["overall_verdict"] == "supports":
        return "not_falsified_by_this_run"
    return "inconclusive"


def verdict_label(verdict: str) -> str:
    return {
        "supports": "Supported",
        "challenges": "Challenged",
        "inconclusive": "Inconclusive",
        "challenged_by_this_run": "Challenged By This Run",
        "not_falsified_by_this_run": "Not Falsified By This Run",
    }.get(verdict, verdict)


def write_report(
    out_dir: Path,
    args: argparse.Namespace,
    thinning: dict[str, object],
    correlated: dict[str, object],
    recovery: dict[str, object],
    overall: str,
) -> None:
    if overall == "challenged_by_this_run":
        overall_text = (
            "At least one direct theory claim was challenged in this run."
        )
    elif overall == "not_falsified_by_this_run":
        overall_text = (
            "The direct theory claims tested here were supported in this run."
        )
    else:
        overall_text = (
            "This run was mixed. Nothing here cleanly falsified all of the direct theory claims, but the support was not decisive."
        )

    support_labels = [row["label"] for row in correlated["per_family"] if row["verdict"] == "supports"]
    challenge_labels = [row["label"] for row in correlated["per_family"] if row["verdict"] == "challenges"]

    lines = [
        "# Falsification Attempt for THEORY.md",
        "",
        "## Bottom Line",
        "",
        f"Overall outcome: **{verdict_label(overall)}**",
        "",
        overall_text,
        "",
        "This script is intentionally narrow. It only tries to test the direct simulation-facing claims in THEORY.md. It does not test the downstream real-world decision rule.",
        "",
        "## What This Script Actually Tests",
        "",
        "1. Brownian near-boundary contact events should become sparser in later raw-time windows.",
        "2. Positively correlated processes should show fewer normalized near-boundary contact events than the Brownian baseline.",
        "",
        "The theory also talks about long recovery on the log-log clock. Because the document does not specify an exact numerical falsification rule for that idea, this script reports Brownian recovery-gap summaries as descriptive evidence only. It does not use those summaries by themselves to fail the theory.",
        "",
        "## Direct Results",
        "",
        "### Claim 1: Brownian Thinning Over Time",
        "",
        "Claim: counted near-boundary contact events should thin out in ordinary time.",
        "",
        f"Result: **{verdict_label(thinning['verdict'])}**. Early fixed windows averaged `{thinning['early_window_mean']:.3f}` counted contacts, while late fixed windows averaged `{thinning['late_window_mean']:.3f}`. The late-minus-early difference was `{thinning['late_minus_early_mean']:.3f}`, with bootstrap interval `[{thinning['late_minus_early_ci_low']:.3f}, {thinning['late_minus_early_ci_high']:.3f}]`.",
        "",
        "Interpretation: if later windows are genuinely sparser than earlier ones, this part of the theory survives. If they are not, this part is challenged.",
        "",
        "### Claim 2: Positively Correlated Processes Show Fewer Contacts",
        "",
        "Claim: after each process is normalized by the envelope appropriate to that process, positively correlated paths should show fewer counted near-boundary contacts than Brownian motion over the same finite horizon.",
        "",
        f"Result: **{verdict_label(correlated['overall_verdict'])}**.",
        "",
    ]

    for row in correlated["per_family"]:
        lines.append(
            f"For `{row['label']}`, the result was **{verdict_label(row['verdict']).lower()}**. "
            f"Brownian paths averaged `{row['brownian_mean_total']:.3f}` total counted contacts, while this family averaged `{row['correlated_mean_total']:.3f}`. "
            f"The correlated-minus-Brownian difference was `{row['correlated_minus_brownian_mean']:.3f}`, with interval "
            f"`[{row['correlated_minus_brownian_ci_low']:.3f}, {row['correlated_minus_brownian_ci_high']:.3f}]`."
        )

    lines.extend(
        [
            "",
            "Interpretation: the original theory says positive correlation should reduce normalized contacts. "
            + (
                f"That happened clearly for {', '.join(f'`{label}`' for label in support_labels)}."
                if support_labels
                else "That did not happen clearly for any tested correlated family."
            )
            + " "
            + (
                f"It went the wrong way for {', '.join(f'`{label}`' for label in challenge_labels)}."
                if challenge_labels
                else "No tested correlated family clearly went the wrong way in this run."
            ),
            "",
            "## Descriptive Recovery Summary",
            "",
            "This section is descriptive only. It reports how Brownian inter-event spacing looks on the raw-time and log-log clocks, but it is not used as a standalone pass/fail rule.",
            "",
        ]
    )

    if recovery["bin_summaries"]:
        for row in recovery["bin_summaries"]:
            lines.append(
                f"In event-time bin `{row['bin_label']}`, there were `{row['count']}` measured inter-event gaps. "
                f"The mean raw-time gap was `{row['raw_gap_mean']:.3f}` and the mean log-log gap was `{row['loglog_gap_mean']:.3f}`. "
                f"The median raw-time gap was `{row['raw_gap_median']:.3f}` and the median log-log gap was `{row['loglog_gap_median']:.3f}`."
            )
    else:
        lines.append("This run did not produce enough Brownian contact events to summarize recovery gaps.")

    lines.extend(
        [
            "",
            "## How The Overall Verdict Was Assigned",
            "",
            "The overall run is marked as challenged if either direct theory claim is challenged. It is marked as not falsified only if both direct claims are supported. Anything in between is labeled inconclusive.",
            "",
            "## Run Configuration",
            "",
            f"- Seed: `{args.seed}`",
            f"- Paths per family: `{args.paths}`",
            f"- Horizon: `{args.horizon}`",
            f"- Contact band epsilon: `{args.epsilon}`",
            f"- fBm H values: `{', '.join(str(h) for h in args.fbm_h)}`",
            f"- AR(1) increment correlations: `{', '.join(str(r) for r in args.ar_rho)}`",
            f"- Window count: `{args.window_count}`",
            f"- Window width: `{args.window_width if args.window_width else args.horizon // 16}`",
            "",
            "## Artifact Guide",
            "",
            "- `report.md`: human-readable summary of what was tested and what happened.",
            "- `summary.json`: machine-readable verdicts and intervals.",
            "- `path_summaries.csv`: total counted contacts by path and family.",
            "- `window_counts.csv`: per-window contact counts used for the thinning test.",
            "- `recovery_summary.csv`: descriptive Brownian inter-event gap summaries.",
            "- `brownian_thinning.png`: the easiest visual for the Brownian thinning claim.",
            "- `family_total_counts.png`: total counted contacts across Brownian and correlated families.",
            "- `family_window_counts.png`: how per-window contact counts compare across families.",
        ]
    )

    (out_dir / "report.md").write_text("\n".join(lines) + "\n")


def plot_brownian_thinning(out_dir: Path, window_counts: pd.DataFrame) -> None:
    brown = window_counts[window_counts["family"] == "brownian"]
    grouped = (
        brown.groupby(["window_start", "window_midpoint"])["contact_count"]
        .agg(["mean", "std", "count"])
        .reset_index()
    )
    stderr = grouped["std"] / np.sqrt(grouped["count"].clip(lower=1))

    plt.figure(figsize=(9, 5))
    plt.errorbar(
        grouped["window_midpoint"],
        grouped["mean"],
        yerr=stderr,
        marker="o",
        capsize=3,
        linewidth=1.5,
    )
    plt.xscale("log")
    plt.xlabel("Window midpoint (raw time, log scale)")
    plt.ylabel("Mean counted contacts")
    plt.title("Brownian Near-Boundary Contacts Across Raw-Time Windows")
    plt.tight_layout()
    plt.savefig(out_dir / "brownian_thinning.png", dpi=180)
    plt.close()


def plot_family_total_counts(out_dir: Path, path_summaries: pd.DataFrame) -> None:
    grouped = path_summaries.groupby("label")["total_contacts"].mean()
    plt.figure(figsize=(8, 5))
    plt.bar(grouped.index, grouped.values)
    plt.ylabel("Mean total counted contacts")
    plt.title("Total Near-Boundary Contacts by Family")
    plt.xticks(rotation=18)
    plt.tight_layout()
    plt.savefig(out_dir / "family_total_counts.png", dpi=180)
    plt.close()


def plot_family_window_counts(out_dir: Path, window_counts: pd.DataFrame) -> None:
    grouped = (
        window_counts.groupby(["label", "window_midpoint"])["contact_count"]
        .mean()
        .reset_index()
    )
    plt.figure(figsize=(9, 5))
    for label, subset in grouped.groupby("label"):
        plt.plot(subset["window_midpoint"], subset["contact_count"], marker="o", label=label)
    plt.xscale("log")
    plt.xlabel("Window midpoint (raw time, log scale)")
    plt.ylabel("Mean counted contacts")
    plt.title("Near-Boundary Contacts Across Families")
    plt.legend()
    plt.tight_layout()
    plt.savefig(out_dir / "family_window_counts.png", dpi=180)
    plt.close()


def main() -> None:
    args = parse_args()
    out_dir = output_dir()
    out_dir.mkdir(parents=True, exist_ok=True)

    rng = np.random.default_rng(args.seed)
    bootstrap_rng = np.random.default_rng(args.seed + 10_000)

    horizon = args.horizon
    window_width = args.window_width if args.window_width > 0 else max(64, horizon // 16)
    times = np.arange(1, horizon + 1, dtype=int)
    ell = np.full(horizon, np.nan, dtype=float)
    valid = times >= 3
    ell[valid] = np.log(np.log(times[valid]))

    window_starts = make_log_spaced_points(3, max(3, horizon - window_width), args.window_count)

    family_path_frames: list[pd.DataFrame] = []
    family_window_frames: list[pd.DataFrame] = []
    brownian_recovery_frames: list[pd.DataFrame] = []
    family_labels: list[str] = []

    brownian_paths = simulate_brownian_paths(args.paths, horizon, rng)
    brownian_env = brownian_envelope(times, ell)
    brownian_paths_df, brownian_windows_df, brownian_recovery_df = analyze_family(
        family="brownian",
        label="Brownian",
        paths=brownian_paths,
        envelope=brownian_env,
        epsilon=args.epsilon,
        window_starts=window_starts,
        window_width=window_width,
        ell=ell,
        recovery_bins=args.recovery_bins,
    )
    family_path_frames.append(brownian_paths_df)
    family_window_frames.append(brownian_windows_df)
    brownian_recovery_frames.append(brownian_recovery_df)

    for hurst in args.fbm_h:
        paths = simulate_fbm_paths(
            n_paths=args.paths,
            horizon=horizon,
            hurst=hurst,
            rng=rng,
            batch_size=args.batch_size,
        )
        env = fbm_envelope(times, ell, hurst=hurst)
        label = f"fBm H={hurst:.2f}"
        path_df, window_df, _ = analyze_family(
            family=f"fbm_{hurst:.2f}",
            label=label,
            paths=paths,
            envelope=env,
            epsilon=args.epsilon,
            window_starts=window_starts,
            window_width=window_width,
            ell=ell,
            recovery_bins=args.recovery_bins,
        )
        family_path_frames.append(path_df)
        family_window_frames.append(window_df)
        family_labels.append(label)

    for rho in args.ar_rho:
        paths = simulate_ar1_increment_paths(
            n_paths=args.paths,
            horizon=horizon,
            rho=rho,
            rng=rng,
        )
        env = ar1_envelope(times, ell, rho=rho)
        label = f"AR(1) increments rho={rho:.2f}"
        path_df, window_df, _ = analyze_family(
            family=f"ar1_{rho:.2f}",
            label=label,
            paths=paths,
            envelope=env,
            epsilon=args.epsilon,
            window_starts=window_starts,
            window_width=window_width,
            ell=ell,
            recovery_bins=args.recovery_bins,
        )
        family_path_frames.append(path_df)
        family_window_frames.append(window_df)
        family_labels.append(label)

    path_summaries = pd.concat(family_path_frames, ignore_index=True)
    window_counts = pd.concat(family_window_frames, ignore_index=True)
    recovery_rows = pd.concat(brownian_recovery_frames, ignore_index=True)

    thinning = summarize_brownian_thinning(
        window_counts=window_counts,
        window_starts=window_starts,
        rng=bootstrap_rng,
        reps=args.bootstrap_reps,
    )
    correlated = summarize_correlated_comparisons(
        path_summaries=path_summaries,
        family_labels=family_labels,
        rng=bootstrap_rng,
        reps=args.bootstrap_reps,
    )
    recovery = summarize_brownian_recovery(recovery_rows)
    overall = overall_verdict(thinning, correlated)

    summary = {
        "overall_verdict": overall,
        "brownian_thinning": thinning,
        "correlated_comparisons": correlated,
        "brownian_recovery_descriptive": recovery,
    }

    config = {
        "seed": args.seed,
        "paths": args.paths,
        "horizon": args.horizon,
        "epsilon": args.epsilon,
        "fbm_h": args.fbm_h,
        "ar_rho": args.ar_rho,
        "window_count": args.window_count,
        "window_width": window_width,
        "recovery_bins": args.recovery_bins,
        "bootstrap_reps": args.bootstrap_reps,
        "window_starts": window_starts.tolist(),
    }

    (out_dir / "config.json").write_text(json.dumps(config, indent=2) + "\n")
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    path_summaries.to_csv(out_dir / "path_summaries.csv", index=False)
    window_counts.to_csv(out_dir / "window_counts.csv", index=False)
    pd.DataFrame(recovery["bin_summaries"]).to_csv(out_dir / "recovery_summary.csv", index=False)

    plot_brownian_thinning(out_dir, window_counts)
    plot_family_total_counts(out_dir, path_summaries)
    plot_family_window_counts(out_dir, window_counts)
    write_report(out_dir, args, thinning, correlated, recovery, overall)

    print(f"Wrote experiment artifacts to {out_dir}")
    print(f"Overall verdict: {overall}")


if __name__ == "__main__":
    main()
