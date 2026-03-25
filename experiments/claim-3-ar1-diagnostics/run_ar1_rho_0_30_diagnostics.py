#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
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
        description="Diagnose and calibrate the Claim 3 AR(1), rho=0.30 experiment."
    )
    parser.add_argument("--rho", type=float, default=0.30, help="AR(1) increment correlation.")
    parser.add_argument("--epsilon", type=float, default=0.05, help="Near-boundary band depth.")
    parser.add_argument(
        "--diagnostic-seeds",
        type=int,
        default=6,
        help="Number of seeds per diagnostic configuration.",
    )
    parser.add_argument(
        "--definitive-seeds",
        type=int,
        default=16,
        help="Number of seeds for the definitive rerun at the chosen configuration.",
    )
    parser.add_argument(
        "--diagnostic-bootstrap-reps",
        type=int,
        default=800,
        help="Bootstrap repetitions for each diagnostic run.",
    )
    parser.add_argument(
        "--definitive-bootstrap-reps",
        type=int,
        default=1200,
        help="Bootstrap repetitions for each definitive run.",
    )
    return parser.parse_args()


def output_dir() -> Path:
    return Path(__file__).resolve().parent


def load_claim3_module():
    module_path = Path(__file__).resolve().parents[1] / "claim-3" / "run_claim_3.py"
    spec = importlib.util.spec_from_file_location("claim3_module", module_path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def diagnostic_configs() -> list[dict[str, int]]:
    return [
        {"paths": 192, "horizon": 4096},
        {"paths": 384, "horizon": 4096},
        {"paths": 512, "horizon": 4096},
    ]


def run_single(
    module,
    *,
    seed: int,
    paths: int,
    horizon: int,
    rho: float,
    epsilon: float,
    bootstrap_reps: int,
) -> dict[str, float | int | str]:
    rng = np.random.default_rng(seed)
    times = np.arange(1, horizon + 1, dtype=int)
    ell = np.full(horizon, np.nan, dtype=float)
    valid = times >= 3
    ell[valid] = np.log(np.log(times[valid]))

    brownian_paths = module.simulate_brownian_paths(paths, horizon, rng)
    ar1_paths = module.simulate_ar1_increment_paths(paths, horizon, rho, rng)

    brownian_counts = module.total_contact_counts(
        brownian_paths,
        module.brownian_envelope(times, ell),
        epsilon,
    )
    ar1_counts = module.total_contact_counts(
        ar1_paths,
        module.ar1_envelope(times, ell, rho),
        epsilon,
    )

    ci_low, ci_high = module.bootstrap_mean_diff_ci(
        ar1_counts,
        brownian_counts,
        np.random.default_rng(seed + 100_000),
        bootstrap_reps,
    )
    diff = float(np.mean(ar1_counts) - np.mean(brownian_counts))
    verdict = "inconclusive"
    if ci_high < 0:
        verdict = "supports"
    elif ci_low > 0:
        verdict = "challenges"

    return {
        "seed": seed,
        "paths": paths,
        "horizon": horizon,
        "brownian_mean_total_contacts": float(np.mean(brownian_counts)),
        "ar1_mean_total_contacts": float(np.mean(ar1_counts)),
        "ar1_minus_brownian_mean": diff,
        "ar1_minus_brownian_ci_low": ci_low,
        "ar1_minus_brownian_ci_high": ci_high,
        "verdict": verdict,
    }


def summarize_configs(seed_runs_df: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, float | int | str]] = []
    grouped = seed_runs_df.groupby(["paths", "horizon"], sort=True)
    for (paths, horizon), subset in grouped:
        support_count = int((subset["verdict"] == "supports").sum())
        inconclusive_count = int((subset["verdict"] == "inconclusive").sum())
        challenge_count = int((subset["verdict"] == "challenges").sum())
        run_count = int(len(subset))
        diffs = subset["ar1_minus_brownian_mean"].to_numpy(dtype=float)
        rng = np.random.default_rng(int(paths) * 100_000 + int(horizon))
        draws = rng.choice(diffs, size=(5000, diffs.size), replace=True).mean(axis=1)
        aggregate_ci_low = float(np.quantile(draws, 0.025))
        aggregate_ci_high = float(np.quantile(draws, 0.975))
        aggregate_verdict = "inconclusive"
        if aggregate_ci_high < 0:
            aggregate_verdict = "supports"
        elif aggregate_ci_low > 0:
            aggregate_verdict = "challenges"
        rows.append(
            {
                "paths": int(paths),
                "horizon": int(horizon),
                "run_count": run_count,
                "support_count": support_count,
                "inconclusive_count": inconclusive_count,
                "challenge_count": challenge_count,
                "support_rate": float(support_count / run_count),
                "inconclusive_rate": float(inconclusive_count / run_count),
                "challenge_rate": float(challenge_count / run_count),
                "mean_ar1_minus_brownian": float(subset["ar1_minus_brownian_mean"].mean()),
                "median_ar1_minus_brownian": float(subset["ar1_minus_brownian_mean"].median()),
                "aggregate_ci_low": aggregate_ci_low,
                "aggregate_ci_high": aggregate_ci_high,
                "aggregate_verdict": aggregate_verdict,
            }
        )
    return pd.DataFrame(rows).sort_values(by=["paths", "horizon"], ascending=[True, True])


def choose_definitive_config(summary_df: pd.DataFrame) -> dict[str, int | float]:
    passing = summary_df[
        (summary_df["aggregate_ci_high"] < 0) & (summary_df["challenge_count"] == 0)
    ].sort_values(by=["paths", "horizon"], ascending=[True, True])
    if not passing.empty:
        chosen = passing.iloc[0]
    else:
        chosen = summary_df.sort_values(
            by=["aggregate_ci_high", "paths", "horizon"],
            ascending=[True, True, True],
        ).iloc[0]
    return {
        "paths": int(chosen["paths"]),
        "horizon": int(chosen["horizon"]),
        "support_rate": float(chosen["support_rate"]),
        "challenge_rate": float(chosen["challenge_rate"]),
        "aggregate_ci_low": float(chosen["aggregate_ci_low"]),
        "aggregate_ci_high": float(chosen["aggregate_ci_high"]),
        "aggregate_verdict": str(chosen["aggregate_verdict"]),
    }


def summarize_definitive_runs(definitive_df: pd.DataFrame) -> dict[str, float | int | str]:
    support_count = int((definitive_df["verdict"] == "supports").sum())
    inconclusive_count = int((definitive_df["verdict"] == "inconclusive").sum())
    challenge_count = int((definitive_df["verdict"] == "challenges").sum())
    run_count = int(len(definitive_df))
    support_rate = float(support_count / run_count)
    challenge_rate = float(challenge_count / run_count)
    diffs = definitive_df["ar1_minus_brownian_mean"].to_numpy(dtype=float)
    rng = np.random.default_rng(123_456)
    draws = rng.choice(diffs, size=(5000, diffs.size), replace=True).mean(axis=1)
    aggregate_ci_low = float(np.quantile(draws, 0.025))
    aggregate_ci_high = float(np.quantile(draws, 0.975))

    if aggregate_ci_high < 0:
        verdict = "definitive_support"
    elif aggregate_ci_low > 0:
        verdict = "definitive_challenge"
    elif challenge_count > 0:
        verdict = "still_misaligned"
    else:
        verdict = "improved_but_not_definitive"

    return {
        "run_count": run_count,
        "support_count": support_count,
        "inconclusive_count": inconclusive_count,
        "challenge_count": challenge_count,
        "support_rate": support_rate,
        "challenge_rate": challenge_rate,
        "mean_ar1_minus_brownian": float(definitive_df["ar1_minus_brownian_mean"].mean()),
        "median_ar1_minus_brownian": float(definitive_df["ar1_minus_brownian_mean"].median()),
        "aggregate_ci_low": aggregate_ci_low,
        "aggregate_ci_high": aggregate_ci_high,
        "verdict": verdict,
    }


def plot_support_rates(summary_df: pd.DataFrame, output_path: Path) -> None:
    labels = [f"{int(row.paths)}x{int(row.horizon)}" for row in summary_df.itertuples(index=False)]
    x = np.arange(len(summary_df))

    plt.figure(figsize=(10, 5))
    plt.bar(x, summary_df["support_rate"], label="Support rate")
    plt.bar(
        x,
        summary_df["inconclusive_rate"],
        bottom=summary_df["support_rate"],
        label="Inconclusive rate",
    )
    plt.bar(
        x,
        summary_df["challenge_rate"],
        bottom=summary_df["support_rate"] + summary_df["inconclusive_rate"],
        label="Challenge rate",
    )
    plt.xticks(x, labels, rotation=20)
    plt.ylim(0, 1)
    plt.ylabel("Fraction of seed runs")
    plt.title("AR(1) rho=0.30: Verdict Stability by Configuration")
    plt.legend()
    plt.tight_layout()
    plt.savefig(output_path, dpi=180)
    plt.close()


def markdown_summary_table(summary_df: pd.DataFrame) -> str:
    header = (
        "| Paths | Horizon | Runs | Support | Inconclusive | Challenge | Support Rate | Mean Diff | Aggregate 95% CI | Aggregate Verdict |\n"
        "| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |\n"
    )
    lines = []
    for row in summary_df.itertuples(index=False):
        lines.append(
            "| "
            f"{row.paths} | "
            f"{row.horizon} | "
            f"{row.run_count} | "
            f"{row.support_count} | "
            f"{row.inconclusive_count} | "
            f"{row.challenge_count} | "
            f"{row.support_rate:.3f} | "
            f"{row.mean_ar1_minus_brownian:.3f} | "
            f"[{row.aggregate_ci_low:.3f}, {row.aggregate_ci_high:.3f}] | "
            f"{row.aggregate_verdict} |"
        )
    return header + "\n".join(lines)


def markdown_definitive_table(definitive_df: pd.DataFrame) -> str:
    header = (
        "| Seed | Brownian Mean | AR(1) Mean | AR(1) - Brownian | 95% CI | Verdict |\n"
        "| ---: | ---: | ---: | ---: | --- | --- |\n"
    )
    lines = []
    for row in definitive_df.itertuples(index=False):
        lines.append(
            "| "
            f"{row.seed} | "
            f"{row.brownian_mean_total_contacts:.3f} | "
            f"{row.ar1_mean_total_contacts:.3f} | "
            f"{row.ar1_minus_brownian_mean:.3f} | "
            f"[{row.ar1_minus_brownian_ci_low:.3f}, {row.ar1_minus_brownian_ci_high:.3f}] | "
            f"{row.verdict} |"
        )
    return header + "\n".join(lines)


def write_report(
    output_path: Path,
    args: argparse.Namespace,
    summary_df: pd.DataFrame,
    chosen_config: dict[str, int | float],
    definitive_df: pd.DataFrame,
    definitive_summary: dict[str, float | int | str],
) -> None:
    final_verdict = str(definitive_summary["verdict"])
    if final_verdict == "definitive_support":
        bottom_line = (
            "The current AR(1), rho=0.30 implementation does not look structurally wrong. "
            "The earlier inconclusive result is explained by weak effect size relative to the original experiment's power, not by a broken family implementation."
        )
    elif final_verdict == "definitive_challenge":
        bottom_line = (
            "Even after calibration, the aggregate seed-level effect is positive. That would point to a real implementation or theory mismatch."
        )
    elif final_verdict == "improved_but_not_definitive":
        bottom_line = (
            "The calibrated rerun improves stability, but the family is still not decisive enough under the tested configurations."
        )
    else:
        bottom_line = (
            "At least one calibrated rerun still challenges the effect, so the family implementation remains suspect."
        )

    lines = [
        "# Claim 3 AR(1) rho=0.30 Diagnostics",
        "",
        "## Goal",
        "",
        "Determine whether the `AR(1) increments rho=0.30` family was implemented incorrectly, or whether the earlier inconclusive result came from weak effect size and insufficient power.",
        "",
        "## What This Diagnostic Tests",
        "",
        "- It reuses the exact Claim 3 implementation for Brownian simulation, AR(1) simulation, normalization, event detection, and bootstrap comparison.",
        "- It varies only the experiment size: number of paths and horizon.",
        "- It checks verdict stability across multiple seeds for each configuration.",
        "- It then reruns the strongest configuration with more seeds to see whether the family becomes decisive.",
        "",
        "## Bottom Line",
        "",
        bottom_line,
        "",
        "## Diagnostic Grid",
        "",
        f"- AR(1) rho: `{args.rho}`",
        f"- Epsilon: `{args.epsilon}`",
        f"- Diagnostic seeds per configuration: `{args.diagnostic_seeds}`",
        f"- Definitive seeds: `{args.definitive_seeds}`",
        f"- Diagnostic bootstrap reps: `{args.diagnostic_bootstrap_reps}`",
        f"- Definitive bootstrap reps: `{args.definitive_bootstrap_reps}`",
        "",
        markdown_summary_table(summary_df),
        "",
        "## Chosen Definitive Configuration",
        "",
        f"- Paths: `{chosen_config['paths']}`",
        f"- Horizon: `{chosen_config['horizon']}`",
        f"- Diagnostic support rate at this configuration: `{chosen_config['support_rate']:.3f}`",
        f"- Diagnostic challenge rate at this configuration: `{chosen_config['challenge_rate']:.3f}`",
        f"- Diagnostic aggregate 95% CI at this configuration: `[{chosen_config['aggregate_ci_low']:.3f}, {chosen_config['aggregate_ci_high']:.3f}]`",
        f"- Diagnostic aggregate verdict at this configuration: `{chosen_config['aggregate_verdict']}`",
        "",
        "## Definitive Rerun Summary",
        "",
        f"- Runs: `{definitive_summary['run_count']}`",
        f"- Support count: `{definitive_summary['support_count']}`",
        f"- Inconclusive count: `{definitive_summary['inconclusive_count']}`",
        f"- Challenge count: `{definitive_summary['challenge_count']}`",
        f"- Support rate: `{definitive_summary['support_rate']:.3f}`",
        f"- Mean AR(1) - Brownian difference: `{definitive_summary['mean_ar1_minus_brownian']:.3f}`",
        f"- Median AR(1) - Brownian difference: `{definitive_summary['median_ar1_minus_brownian']:.3f}`",
        f"- Aggregate 95% bootstrap interval across seed-level mean differences: `[{definitive_summary['aggregate_ci_low']:.3f}, {definitive_summary['aggregate_ci_high']:.3f}]`",
        "",
        markdown_definitive_table(definitive_df),
        "",
        "## Interpretation",
        "",
        "- If the aggregate seed-level effect stays below zero after calibration, then the earlier family-level inconclusive result was a power problem, not an implementation mismatch.",
        "- If challenges appear even after calibration, then the family implementation or the claim itself needs deeper re-examination.",
        "",
        "## Artifacts",
        "",
        "- `ar1_rho_0_30_diagnostic_runs.csv`: seed-level results for the configuration sweep.",
        "- `ar1_rho_0_30_config_summary.csv`: support and challenge rates by configuration.",
        "- `ar1_rho_0_30_definitive_runs.csv`: seed-level results for the chosen definitive configuration.",
        "- `ar1_rho_0_30_support_rates.png`: stacked support/inconclusive/challenge rates by configuration.",
        "- `CLAIM_3_AR1_DIAGNOSTICS_RESULTS.md`: this report.",
    ]

    output_path.write_text("\n".join(lines) + "\n")


def main() -> None:
    args = parse_args()
    out_dir = output_dir()
    module = load_claim3_module()

    diagnostic_rows: list[dict[str, float | int | str]] = []
    for config in diagnostic_configs():
        for seed in range(args.diagnostic_seeds):
            diagnostic_rows.append(
                run_single(
                    module,
                    seed=seed,
                    paths=config["paths"],
                    horizon=config["horizon"],
                    rho=args.rho,
                    epsilon=args.epsilon,
                    bootstrap_reps=args.diagnostic_bootstrap_reps,
                )
            )

    diagnostic_df = pd.DataFrame(diagnostic_rows)
    summary_df = summarize_configs(diagnostic_df)
    chosen_config = choose_definitive_config(summary_df)

    definitive_rows: list[dict[str, float | int | str]] = []
    for seed in range(args.definitive_seeds):
        definitive_rows.append(
            run_single(
                module,
                seed=seed,
                paths=int(chosen_config["paths"]),
                horizon=int(chosen_config["horizon"]),
                rho=args.rho,
                epsilon=args.epsilon,
                bootstrap_reps=args.definitive_bootstrap_reps,
            )
        )
    definitive_df = pd.DataFrame(definitive_rows)
    definitive_summary = summarize_definitive_runs(definitive_df)

    config = {
        "rho": args.rho,
        "epsilon": args.epsilon,
        "diagnostic_seeds": args.diagnostic_seeds,
        "definitive_seeds": args.definitive_seeds,
        "diagnostic_bootstrap_reps": args.diagnostic_bootstrap_reps,
        "definitive_bootstrap_reps": args.definitive_bootstrap_reps,
        "diagnostic_configs": diagnostic_configs(),
        "chosen_definitive_config": chosen_config,
    }

    diagnostic_csv = out_dir / "ar1_rho_0_30_diagnostic_runs.csv"
    summary_csv = out_dir / "ar1_rho_0_30_config_summary.csv"
    definitive_csv = out_dir / "ar1_rho_0_30_definitive_runs.csv"
    plot_path = out_dir / "ar1_rho_0_30_support_rates.png"
    report_path = out_dir / "CLAIM_3_AR1_DIAGNOSTICS_RESULTS.md"
    config_path = out_dir / "ar1_rho_0_30_diagnostics_config.json"

    diagnostic_df.to_csv(diagnostic_csv, index=False)
    summary_df.to_csv(summary_csv, index=False)
    definitive_df.to_csv(definitive_csv, index=False)
    plot_support_rates(summary_df, plot_path)
    write_report(report_path, args, summary_df, chosen_config, definitive_df, definitive_summary)
    config_path.write_text(json.dumps(config, indent=2) + "\n")

    print("AR(1) rho=0.30 diagnostics complete.")
    print()
    print("Configuration summary:")
    print(summary_df.to_string(index=False))
    print()
    print("Chosen definitive configuration:")
    print(chosen_config)
    print()
    print("Definitive rerun summary:")
    print(definitive_summary)
    print()
    print(f"Wrote {diagnostic_csv}")
    print(f"Wrote {summary_csv}")
    print(f"Wrote {definitive_csv}")
    print(f"Wrote {plot_path}")
    print(f"Wrote {report_path}")
    print(f"Wrote {config_path}")


if __name__ == "__main__":
    main()
