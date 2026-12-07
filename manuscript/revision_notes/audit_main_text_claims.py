#!/usr/bin/env python3
"""Check every numerical claim in main.tex against the frozen WiNN 0.1.6 source data.

Each check recomputes the displayed value from a CSV and requires the formatted token to
appear in the main-text paragraph that starts the claim. Run from the manuscript directory:

  python3 revision_notes/audit_main_text_claims.py

All input CSVs needed for the current main-text claims are bundled with the manuscript.
"""
import csv
from statistics import mean, median, stdev
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "generated/supplementary_table_data"
VAL = ROOT / "generated/review_validation"
SRC = ROOT / "figures/source_data"


text = (ROOT / "main.tex").read_text()
paragraphs = text.split("\n\n")
checks = []


def read(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def one(rows, **keys):
    hits = [r for r in rows if all(r[k] == v for k, v in keys.items())]
    assert len(hits) == 1, (keys, len(hits))
    return hits[0]


def lead(value):
    return float(str(value).split()[0])


def check(claim, anchor, token):
    blocks = [p for p in paragraphs if anchor in p]
    assert len(blocks) == 1, (anchor, len(blocks))
    checks.append((claim, token, token in blocks[0]))


ABS = "\\textbf{Results:}"
SIM = "Ground-truth RMSE fell"
PC = "With randomized labels"
BC = "BatchCorr contains repeated measurements"
CL = "The clinical cohort provided cross-plate replicates"
WV = "WaveICA has strong batch separation"
MT = "MTBLS79 provided a strong"
AB = "We examined each correction step"

# Simulation benchmark (ten-seed means)
s4 = read(DATA / "table_s4_simulation.csv")
raw, winn = one(s4, method_id="raw"), one(s4, method_id="winn_fixed_no_qc")
for anchor in (SIM,):
    check("Sim raw QC CV", anchor, f"{lead(raw['QC CV']):.2f}\\%")
    check("Sim WiNN QC CV", anchor, f"{lead(winn['QC CV']):.2f}\\%")
    check("Sim raw GAM", anchor, f"{lead(raw['GAM']) * 100:.2f}\\%")
    check("Sim WiNN GAM", anchor, f"{lead(winn['GAM']) * 100:.2f}\\%")
for anchor in (SIM, ABS):
    check("Sim raw RMSE", anchor, f"{lead(raw['RMSE']):.3f}")
    check("Sim WiNN RMSE", anchor, f"{lead(winn['RMSE']):.3f}")
check("Sim raw ICC", SIM, f"{lead(raw['ICC']):.3f}")
check("Sim WiNN ICC", SIM, f"{lead(winn['ICC']):.3f}")
check("Sim raw Pearson", SIM, f"{lead(raw['Pearson']):.3f}")
check("Sim WiNN Pearson", SIM, f"{lead(winn['Pearson']):.3f}")
seed = read(ROOT / "generated/revision_panel_inputs/simulation_seed_method_metrics.csv")
for metric, sign in (("truth_log1p_rmse", -1), ("truth_metabolite_profile_icc_mean", 1), ("truth_sample_profile_pearson_mean", 1)):
    by = {}
    for r in seed:
        if r["metric"] == metric and r["value"] not in ("", "NA"):
            by.setdefault(r["seed_id"], {})[r["method_id"]] = float(r["value"])
    wins = all(all((d["winn_fixed_no_qc"] - d[m]) * sign > 0 for m in ("combat", "qc_rlsc", "qc_rfsc", "tiger", "serrf")) for d in by.values())
    checks.append((f"WiNN beats all comparators every seed: {metric}", "all ten seeds", wins and len(by) == 10))
base = read(VAL / "baseline_simulation_summary.csv")
for r in base:
    if r.get("metric") == "truth_log1p_rmse" and r.get("method_id") in ("mean_batch_all", "wehrens_ancova_all"):
        check(f"Baseline RMSE {r['method_id']}", SIM, f"{float(r['mean']):.3f}")

# Revised Figure 2E–F confounding experiment (all 190 prespecified tasks).
conf = read(ROOT / "generated/figure2_confounding/summary.csv")
for axis, strength, metric in (("batch", "0.0", "effect_recovery"),
    ("batch", "0.9", "effect_recovery"), ("batch", "0.9", "true_positive_rate"),
    ("joint", "0.9", "effect_recovery"), ("joint", "0.9", "true_positive_rate"),
    ("batch", "1.0", "effect_recovery"), ("run_order", "1.0", "effect_recovery"),
    ("run_order", "1.0", "true_positive_rate")):
    r = one(conf, axis=axis, strength=strength, method="WiNN", endpoint="marginal", metric=metric)
    check(f"Confounding {axis} {strength} {metric}", PC, f"{float(r['mean']):.3f}")
for metric, expected in (("true_positive_rate",0), ("empirical_fdr",0), ("zero_discoveries",1), ("discoveries",0)):
    r=one(conf,axis="batch",strength="1.0",method="WiNN",endpoint="marginal",metric=metric)
    checks.append((f"Complete batch confounding {metric}", str(expected),float(r['mean'])==expected and int(r['n_seeds'])==10))
truth=[r for r in conf if r['method']=='Truth' and r['endpoint']=='marginal' and r['metric']=='true_positive_rate']
checks.append(("Artifact-free sensitivity throughout grid", "1.000",len(truth)==21 and all(float(r['mean'])==1 for r in truth)))
check("Artifact-free sensitivity text",PC,"1.000")
checks.append(("No main-text selection-limit subsection", "supplement only", "\\subsection{Limits of the selection test and preprocessing}" not in text))

# Repeated-identity datasets (Figure 3 source data)
for stem, anchor, cv_label in (("F3A_batchcorr_qc_cv_vs_run_order_deviance", BC, None), ("F3C_clinical_qc_cv_vs_run_order_deviance", CL, None)):
    rows = read(SRC / f"{stem}.csv")
    for method in ("raw", "winn_fixed_no_qc"):
        r = one(rows, method_id=method)
        cv_value, gam_value = float(r["qc_cv"]), float(r["residual_run_order_gam_deviance_percent"])
        batch_value = float(r["point_estimate_batch_weighted_pc_r2_categorical"]) * 100
        icc = float(r["point_estimate_genuine_replicate_icc_median"])
        check(f"{stem} {method} CV", anchor, f"{cv_value:.2f}\\%")
        check(f"{stem} {method} GAM", anchor, f"{gam_value:.2f}\\%")
        digits = 2 if method == "raw" else 3
        check(f"{stem} {method} batch", anchor, f"{batch_value:.{digits}f}\\%")
        check(f"{stem} {method} ICC", anchor, f"{icc:.3f}" if "batchcorr" in stem else f"{icc:.4f}")
ret = read(VAL / "frozen_identity_retrieval_estimates.csv")
main_table = (ROOT / "generated/main_matching_table.tex").read_text().splitlines()
assert r"\input{generated/main_matching_table.tex}" in text
for dataset, anchor, methods in (("batchcorr_set1", BC, ("raw", "winn_fixed_no_qc", "combat", "qc_rlsc")),
                                 ("clinical_fiams", CL, ("raw", "winn_fixed_no_qc", "tiger"))):
    for method in methods:
        r = one(ret, dataset=dataset, metric="cross_batch_top1_accuracy", method_id=method)
        label = {"raw": "Raw", "winn_fixed_no_qc": "WiNN", "combat": "ComBat", "qc_rlsc": "QC-RLSC", "tiger": "TIGER"}[method]
        lines = [line.split(" & ") for line in main_table if line.startswith(label + " & ")]
        assert len(lines) == 1
        column = 1 if dataset == "batchcorr_set1" else 2
        value = f"{float(r['point_estimate']) * 100:.1f}"
        checks.append((f"Retrieval {dataset} {method}", value, lines[0][column].split()[0] == value))
        if method in ("raw", "winn_fixed_no_qc"):
            check(f"Abstract retrieval {dataset} {method}", ABS, f"{float(r['point_estimate']) * 100:.1f}\\%")

# Public biological contrasts (Figure 4 source data)
for stem, anchor in (("F4A_waveica_batch_vs_group", WV), ("F4B_mtbls79_batch_vs_group", MT)):
    rows = read(SRC / f"{stem}.csv")
    for method in ("raw", "winn_fixed_no_qc"):
        r = one(rows, method_id=method)
        batch = float(r["point_estimate_batch_weighted_pc_r2_categorical"]) * 100
        group = float(r["point_estimate_biological_weighted_pc_r2"]) * 100
        check(f"{stem} {method} batch", anchor, f"{batch:.2f}\\%" if method == "raw" else f"{batch:.3f}\\%")
        check(f"{stem} {method} group", anchor, f"{group:.3f}\\%" if "waveica" in stem else f"{group:.2f}\\%")
discovery = read(DATA / "table_s11_association_permutation.csv")
for method in ("Raw", "WiNN"):
    row = one(discovery, Dataset="MTBLS79", Endpoint="cow vs sheep", Method=method)
    check(f"MTBLS79 discoveries {method}", MT, f"{int(row['Significant']):,}")
check("MTBLS79 tested features", MT, f"{int(row['Tested']):,}")

# Recomputed five-PC coverage uses the same study units and association metric
# as the corresponding published axis, including MTBLS79's two distinct PCAs.
coverage = read(SRC / "empirical_pc_variance_coverage.csv")
panels = {
    "batchcorr_set1": "F3B_batchcorr_batch_variance_vs_replicate_icc.csv",
    "clinical_fiams": "F3D_clinical_plate_variance_vs_replicate_icc.csv",
    "waveica": "F4A_waveica_batch_vs_group.csv",
    "mtbls79": "F4B_mtbls79_batch_vs_group.csv",
}
for dataset, metric, anchor in [
    ("batchcorr_set1", "batch_weighted_pc_r2_categorical", r"\label{fig:replicates}"),
    ("clinical_fiams", "batch_weighted_pc_r2_categorical", r"\label{fig:replicates}"),
    ("waveica", "batch_weighted_pc_r2_categorical", r"\label{fig:public-biology}"),
    ("mtbls79", "batch_weighted_pc_r2_categorical", r"\label{fig:public-biology}"),
    ("mtbls79", "biological_weighted_pc_r2", r"\label{fig:public-biology}"),
]:
    for method in ("raw", "winn_fixed_no_qc"):
        r = one(coverage, dataset=dataset, metric=metric, method_id=method)
        frozen = one(read(SRC / panels[dataset]), method_id=method)
        assert abs(float(r["weighted_pc_r2"]) - float(frozen["point_estimate_" + metric])) < 1e-8
        check(f"PC coverage {dataset} {metric} {method}", anchor, f"{float(r['pc1_to_5_variance_percent']):.1f}\\%")

# Include the validated QC-RFSC adapter, which is archived separately from
# the six older method outputs. Evaluate the exact clinical comparator set.
rfsc = read(DATA / "table_s26_qcrfsc_empirical.csv")
for dataset, table, expected in (
    ("mtbls79", "table_s5_mtbls79", "TIGER"),
    ("batchcorr_set1", "table_s6_batchcorr", "TIGER"),
    ("clinical_fiams", "table_s7_clinical", "WiNN"),
    ("sacurine", "table_s8_sacurine", "TIGER"),
    ("waveica", "table_s9_waveica", "TIGER"),
):
    values = {r["Method"]: float(r["QC CV"]) for r in read(DATA / (table + ".csv"))
              if r["Method"] in {"WiNN", "ComBat", "QC-RLSC", "TIGER", "SERRF"}}
    values["QC-RFSC"] = float(one(rfsc, dataset_key=dataset)["qcrfsc_cv_percent"])
    assert len(values) == 6
    checks.append((f"Lowest primary-method held-out QC CV {dataset}", expected,
                   all(values[expected] < v for m, v in values.items() if m != expected)))

# Feature-level results promoted from the supplement; no analysis was refitted.
fx = read(VAL / "paired_feature_effects_descriptive.csv")
folds = read(DATA / "table_s12_lobo_fold_level.csv")
for dataset, endpoint in (("mtbls79", "cow_vs_sheep"), ("waveica", "biological_group"),
                          ("sacurine", "age"), ("sacurine", "bmi"), ("sacurine", "gender")):
    row = one(fx, dataset_key=dataset, endpoint=endpoint, method_id="winn_fixed_no_qc")
    for field in ("slope_through_origin_vs_raw", "sign_concordance_vs_raw"):
        check(f"Matched effects {dataset} {endpoint} {field}",
              "Through-origin slopes", f"{float(row[field]):.3f}")
    for method in ("raw", "winn_fixed_no_qc"):
        values = [float(r["bootstrap_mean"]) for r in folds if r["dataset_key"] == dataset
                  and r["endpoint"] == endpoint and r["method_id"] == method and r["metric"] == "pearson"]
        assert len(values) == {"mtbls79": 8, "waveica": 3, "sacurine": 2}[dataset]
        check(f"Cross-batch Pearson {dataset} {endpoint} {method}",
              "Median fold-specific bootstrap mean", f"{median(values):.3f}")

# Ablations
s15 = {(r["Dataset"], r["Policy"], r["Metric"]): float(r["Value"]) for r in read(DATA / "table_s15_selective_forced.csv")}
datasets = sorted({k[0] for k in s15})
up = [d for d in datasets if s15[(d, "forced drift / selective batch", "held-out QC CV")] > s15[(d, "selective drift / selective batch", "held-out QC CV")]]
checks.append(("Forced drift raises CV in four datasets", "four of six", len(up) == 4 and set(datasets) - set(up) == {"BatchCorr Set 1", "Sacurine"}))
f2a = read(SRC / "F2A_selective_forced_truth_rmse.csv")
# Use the four frozen policy runs per seed, independently of the figure export.
inputs = read(ROOT / "generated/revision_panel_inputs/selective_forced_truth_rmse.csv")
assert len(inputs) == 40
for policy in ("G_AS", "G_SA", "G_AA"):
    percent = []
    for i in range(1, 11):
        seed_id = f"SIM{i:02d}"
        selective = float(one(inputs, seed_id=seed_id, method_id="G_SS")["value"])
        forced = float(one(inputs, seed_id=seed_id, method_id=policy)["value"])
        relative = 100 * (forced - selective) / forced
        plotted = float(one(f2a, seed_id=seed_id, method_id=policy)["percent_reduction"])
        assert abs(relative - plotted) < 1e-10 and relative > 0
        percent.append(relative)
    # Two-sided 95% Student t critical value for 9 degrees of freedom.
    margin = 2.2621571628540993 * stdev(percent) / len(percent)**0.5
    summary = one(read(ROOT / "generated/final_review_gating_matching/paired_gate_rmse_summary.csv"), method_id=policy)
    for field, value in (("mean_percent_reduction", mean(percent)), ("percent_ci_lower", mean(percent)-margin),
                         ("percent_ci_upper", mean(percent)+margin)):
        checks.append((f"Figure 2A {policy} {field}", str(value), abs(value-float(summary[field])) < 1e-10))
    if policy == "G_AS":
        check("Forced drift percent RMSE reduction", SIM, f"{mean(percent):.2f}\\%")
        check("Forced drift percent RMSE confidence interval", SIM,
              f"{mean(percent)-margin:.2f}--{mean(percent)+margin:.2f}\\%")
s10 = read(DATA / "table_s10_runtime_retention.csv")
frac = [int(r["Batch features"]) / int(r["Features"]) * 100 for r in s10 if r["Method"] == "WiNN"]
check("Batch selection min", AB, f"{min(frac):.1f}")
check("Batch selection max", AB, f"{max(frac):.1f}\\%")

# Selection/preprocessing claims moved to Supplementary Methods S10;
# verified by audit_new_claims.py and the standalone calibration audit.

# Runtime ratio
times = {(r["Dataset"], r["Method"]): float(r["Runtime"]) for r in s10 if r["Runtime"] not in ("--", "")}
ratios = [times[(d, m)] / times[(d, "WiNN")] for (d, m) in times if m in ("SERRF", "TIGER")]
checks.append(("Runtime ratio range 5-300", f"{min(ratios):.1f}-{max(ratios):.1f}", 5 <= min(ratios) < 6 and 290 <= max(ratios) < 310))

failed = [c for c in checks if not c[2]]
for claim, token, _ in failed:
    print("FAILED:", claim, "expected", token)
print(f"Checked {len(checks)} main-text claims; {len(failed)} failed.")
raise SystemExit(bool(failed))
