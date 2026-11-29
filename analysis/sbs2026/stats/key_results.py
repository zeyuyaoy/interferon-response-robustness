"""Extract selected estimates and their original uncertainty from repository outputs.

Run from the repository root with python3. Independent arithmetic checks are in
synthesis_verification.R. NA marks absent or unidentified quantities.
"""

import csv
import sys
from functools import lru_cache
from pathlib import Path


FIELDS = (
    "result_id question dataset conditions unit n estimand estimate lower upper "
    "uncertainty p_value test status sensitivity specification analysis_script result_file"
).split()
rows = []


@lru_cache
def read_csv(path):
    with Path(path).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def record(result_id, question, dataset, conditions, estimand, columns, uncertainty,
           status, sensitivity, spec, script, file, *, where=None,
           p=None, test="NA", n="n", unit="donor"):
    matches = [
        row for row in read_csv(file)
        if all(row[k] == str(v) for k, v in (where or {}).items())
    ]
    if len(matches) != 1:
        raise ValueError(f"{result_id}: expected one source row in {file}, got {len(matches)}")
    row = matches[0]
    values = [row[c] if c else "NA" for c in columns]
    if isinstance(n, str):
        n = row[n]
    rows.append((result_id, question, dataset, conditions, unit, n, estimand, *values,
                 uncertainty, row[p] if p else "NA", test, status, sensitivity, spec, script, file))


A = "analysis/stimulated-state/"
R = "results/stimulated-state/"
V2, V3, V4, V5, V6 = (
    A + "spec_" + name + ".md"
    for name in ("gse181897", "measurement", "gse85176", "context", "extensions")
)
THETA = "Mean monocyte minus NK ten-gene induction (log2 relative units)"
T_CI = "95% donor t interval"
B_CI = "95% paired donor bootstrap percentile interval"
C = "log2(untreated/stimulated variance)"
L = "log2(R848/IFN-beta stimulated variance)"
COHORT = "GSE181897"
C_B = "untreated vs IFN-beta 500 IU/mL, 9 h"
C_BR = "IFN-beta 500 IU/mL vs R848 1 ug/mL, 9 h"
CONDITIONAL = "GSE181897 treatment label conditional on released-file correspondence"

for context, dataset, condition in (
    ("GSE96583", "GSE96583", "100 U/mL, 6 h, mixed SLE PBMC"),
    ("HIRISA_separated", "GSE306664", "100 U/mL, 21 h, separated healthy donor cells"),
    ("GSE226572_4h", "GSE226572", "1000 U/mL, 4 h, mixed PBMC"),
    ("GSE226572_24h", "GSE226572", "1000 U/mL, 24 h, same donors and baseline as 4 h"),
    ("HCD", "Human Cytokine Dictionary", "100 ng/mL, 24 h, mixed PBMC, pooled PBS"),
):
    record("theta_" + context, "Does the lineage induction contrast transfer?", dataset,
           condition, THETA, ("theta", "ci_lower", "ci_upper"), T_CI,
           "observed; limited transferability",
           "Contrast uses per-lineage TMM and prior 2; see alternative methods in source",
           "README.md", A + "normalisation.R", R + "normalisation/theta_by_normalisation.csv",
           where={"context": context, "gene_set": "panel_10", "method": "tmm_per_lineage"})

for lineage in ("mono", "nk"):
    for programme in ("panel_10", "hallmark_ifna_minus_panel"):
        record(f"HCD_C_{lineage}_{programme}", "Does observed contraction recur in independent PBMC?",
               "Human Cytokine Dictionary", f"100 ng/mL, 24 h, IFN-beta vs pooled PBS, {lineage}",
               C, ("C", "C_lower", "C_upper"), B_CI, "independent donor support; exploratory observed scale",
               "Disjoint programme sensitivity; no external split-well or information matching",
               V2, A + "hcd_cross_cytokine.R", R + "cross-cytokine/convergence_matrix.csv",
               where={"lineage": lineage, "gene_set": programme, "ligand": "IFN-beta"},
               p="pitman_morgan_p", test="Pitman-Morgan")

for key, value, lo, hi in (
    ("primary", "theta", "ci_lower", "ci_upper"),
    ("pool_FE", "theta_pool_fe", "pool_fe_lower", "pool_fe_upper"),
    ("cluster_interval", "theta", "cgm_lower", "cgm_upper"),
):
    record("theta_GSE181897_" + key, "Does the positive lineage contrast recur?", COHORT,
           C_B, THETA, (value, lo, hi),
           T_CI if key == "primary" else "95% pool-aware interval", CONDITIONAL,
           "39/39 positive; cell eligibility and 12-pool sensitivity",
           V2, A + "gse181897_audit.R", R + "gse181897-audit/theta_pool_aware.csv")

record("theta_GSE96583_fixed", "Does primary direction survive regularisation changes?",
       "GSE96583", "100 U/mL, 6 h, mixed SLE PBMC", THETA,
       ("theta", "ci_lower", "ci_upper"), T_CI, "same-cohort sensitivity",
       "Fixed 1 CPM offset; 7/8 positive", "analysis/inputs/fixed_offset_specification.tsv",
       "analysis/primary-contrast/fixed_offset_measurement.R",
       "results/primary-contrast/fixed-offset-measurement/fixed_offset_summary.csv",
       where={"measurement": "log2(CPM + 1), fixed offset"}, n=8)

record("HIRISA_fresh_minus_separated", "Where does the HIRISA baseline gap arise?", "GSE306664",
       "Untreated fresh PBMC vs untreated separated cells", "Paired fresh minus separated monocyte minus NK baseline gap (log2)",
       ("mean_diff", "ci_low_descriptive", "ci_high_descriptive"), T_CI, "paired descriptive comparison",
       "Fixed 1 CPM offset; Flex batch, ISG or lineage selective effects remain",
       "analysis/hirisa/preparation/specification.tsv", "analysis/hirisa/preparation/preparation.R",
       "results/hirisa/preparation/paired_summary.csv",
       where={"scale": "log2_cpm_plus_1", "comparison": "pbmc_fresh - separated", "quantity": "Delta_ctrl"}, n="n_donors")

for context, n in (("GSE96583", 8), ("HIRISA", 5), ("HCD", 12),
                   ("GSE226572_4h", 3), ("GSE226572_24h", 3)):
    record("mean_NB_" + context, "Does the lineage ordering hold under a count likelihood?",
           context, "IFN-beta vs matched controls", "Mean ten-gene NB interaction (log2)",
           ("Gamma_panel", "boot_lower", "boot_upper"), B_CI if n > 3 else "point only",
           "same-cohort methodological triangulation",
           "Joint TMM and common stimulation coefficients; different estimand from theta",
           "analysis/count-model/specification.tsv", "analysis/count-model/count_model.R",
           "results/count-model/summary.csv", where={"cohort": context}, n=n)

for lineage in ("mono", "nk"):
    c_b = C_B + ", " + lineage
    for key, columns, p, test in (
        ("observed", ("C", "C_lower", "C_upper"), "pitman_morgan_p", "Pitman-Morgan"),
        ("split_score", ("C_signal", "C_signal_lower", "C_signal_upper"), None, "NA"),
        ("pool_residual", ("C_pool_adjusted", None, None), None, "NA"),
    ):
        record(f"{key}_{lineage}", "How much does the within-lineage score variance contract?",
               COHORT, c_b, C if key != "split_score" else "log2 cross-half score covariance ratio",
               columns, B_CI if key != "pool_residual" else "point only", CONDITIONAL,
               "Same-sample shared effects remain; pool residualisation is a sensitivity",
               V2, A + "gse181897_audit.R", R + "gse181897-audit/convergence_panel_ifnb_measurement_aware.csv",
               where={"lineage": lineage}, p=p, test=test)
    record(f"v2_thinning_{lineage}", "Does original donor-specific thinning retain the ratio?",
           COHORT, c_b, C, ("median", "q025", "q975"), "95% range over 50 thinning draws",
           "prespecified rule failed; inconclusive", "Re-estimated TMM and prior-2 readout",
           V2, A + "gse181897_audit.R", R + "gse181897-audit/thinning.csv",
           where={"lineage": lineage, "mode": "panel", "stat": "C"}, n=39)
    record(f"E1_depth_{lineage}", "Does depth matching retain the ratio?", COHORT, c_b, C,
           ("C_obs_median", "C_obs_min", "C_obs_max"), "range over 10 seeds", CONDITIONAL,
           "Original TMM factors, thinned exposure, 0.5 count prior; see 1 and 2 sensitivities",
           V3, A + "measurement_validation.R", R + "measurement/e1_summary.csv",
           where={"lineage": lineage, "readout": "exposure-aware (thinned lib x original nf)",
                  "pseudocount": "0.5"}, n=39)
    record(f"E2_information_{lineage}", "Does information matching retain the ratio?",
           COHORT, c_b, C, ("C_obs_E2_median", "C_obs_E2_boot_lo", "C_obs_E2_boot_hi"),
           B_CI, CONDITIONAL + ("; NK near information ceiling 3.51" if lineage == "nk" else ""),
           "Ten matchable genes in mono, nine in NK; common gene retention, fixed scaling, prior 0.5",
           V3, A + "measurement_validation.R", R + "measurement/e2_summary.csv",
           where={"lineage": lineage, "programme": "panel_10", "stim": "B", "pseudocount": "0.5"})
    record(f"E3_count_{lineage}", "Does a count likelihood retain the ratio?", COHORT,
           c_b, "log2 ratio of sums of gene-wise NB-lognormal random-intercept variances",
           ("C_count_sum", "boot_lo", "boot_hi"), B_CI,
           CONDITIONAL + ("; NK prespecified stability failed" if lineage == "nk" else ""),
           "Model-dependent; corrected PPC passed; shared technical effects can enter the intercept",
           V3, A + "measurement_validation.R", R + "measurement/e3_summary.csv",
           where={"lineage": lineage, "programme": "panel_10", "stim": "B", "variant": "primary"})
    record(f"moment_{lineage}", "Does the count-moment estimator retain the ratio?", COHORT,
           c_b, "log2 ratio of untreated to stimulated sums of cross-half squared CVs",
           ("C_mom", "C_mom_lo", "C_mom_hi"), B_CI, CONDITIONAL + "; exploratory",
           "Shared signal; alternate non-IFN exposure weakens NK result",
           V5, A + "context_dependence.R", R + "context/phase2_moment_estimator.csv",
           where={"lineage": lineage, "case": "panel_10 B"})
    record(f"coordination_C_{lineage}", "How much resting programme variance is off-diagonal?",
           COHORT, "untreated, " + lineage, "Off-diagonal covariance contribution (log2 score squared)",
           ("observed", "boot_lo", "boot_hi"), B_CI, "observed within cohort",
           "36 coherent non-IFN Hallmark programmes and abundance-matched random benchmarks; descriptive ranks",
           V5, A + "context_dependence.R", R + "context/phase8_absolute_decomposition.csv",
           where={"lineage": lineage, "donors": "D10", "cond": "C", "quantity": "coordination_term"}, n=39)
    for part in ("D", "R"):
        record(f"shapley_{part}_{lineage}", "What accounts for observed covariance contraction?",
               COHORT, c_b, f"Shapley contribution of {'marginal SDs' if part == 'D' else 'correlations'} to {C}",
               (f"delta_{part}", f"delta_{part}_lo", f"delta_{part}_hi"), B_CI,
               CONDITIONAL + "; exploratory observed scale only",
               "Cross-half signal covariance matrix decomposition not identified",
               V6, A + "covariance_architecture.R", R + "extensions/ws1_decomposition.csv",
               where={"lineage": lineage, "stim": "B", "programme": "panel_10", "mode": "total"})

for programme in ("panel_10", "hallmark_ifna_minus_panel"):
    for lineage in ("mono", "nk"):
        for typ, cols, p in (
            ("L", ("L", "L_lo", "L_hi"), None),
            ("mean_diff", ("mean_diff_R_minus_beta", "diff_lo", "diff_hi"), "tost_p"),
        ):
            record(f"ligand_{typ}_{lineage}_{programme}", "Does a matched endpoint mean imply matched variance?",
                   COHORT, C_BR + ", " + lineage,
                   L if typ == "L" else "Paired R848 minus IFN-beta mean (log2 relative units)",
                   cols, B_CI if typ == "L" else T_CI,
                   CONDITIONAL if lineage == "nk" else "descriptive; means not equivalent",
                   "Joint normalisation, C+B+R donors, endpoint only; count model unstable in NK",
                   V3, A + "measurement_validation.R", R + "measurement/phase5_r848_vs_ifnb.csv",
                   where={"lineage": lineage, "programme": programme},
                   p=p, test="TOST margin +/-0.5 log2" if p else "NA")

record("whole_blood_C", "Does contraction transfer to whole blood?", "GSE85176",
       "TruCulture whole blood, untreated vs IFN-beta, 22 h, NanoString", C,
       ("C", "C_lo", "C_hi"), B_CI, "prespecified independent replication not met",
       "22-gene programme; induced +2.22 log2; dose unverified; deposited normalised matrix independently agreed",
       V4, A + "gse85176_replication.R", R + "gse85176/convergence.csv",
       where={"programme": "primary", "normalisation": "normalisation_primary", "stim": "B"},
       p="pitman_morgan_p", test="Pitman-Morgan")
record("whole_blood_L", "Does the matched-mean variance contrast transfer to whole blood?", "GSE85176",
       "TruCulture whole blood, R848 vs IFN-beta, 22 h, NanoString", L,
       ("L", "L_lo", "L_hi"), B_CI, "prespecified independent replication not met",
       "Mean difference +0.016 log2; TOST p=1.26e-8; assay, matrix and timing differ",
       V4, A + "gse85176_replication.R", R + "gse85176/r848_vs_ifnb.csv",
       where={"programme": "primary"}, p="pitman_morgan_p_R_vs_beta", test="Pitman-Morgan")
record("bulk_fixed_attenuation", "Does fixed lineage mixing hide the contraction?", COHORT,
       C_B + ", synthetic PBMC bulk", "cM-only C minus fixed-transcript-weight C",
       ("attenuation", "attenuation_lo", "attenuation_hi"), B_CI, "prespecified rule not met",
       "No observed whole-blood sample is reconstructed",
       V5, A + "context_dependence.R", R + "context/phase6_attenuation.csv",
       where={"comparison": "B (D10)", "programme": "panel_10"}, n=39)
for programme in ("panel_10", "gse85176_primary"):
    record(f"bulk_permuted_{programme}", "Does attenuation persist when expression and shares are re-paired?",
           COHORT, C_B + ", synthetic PBMC bulk", "Fixed C minus permuted-paired C",
           ("A_perm_paired", "A_perm_paired_lo", "A_perm_paired_hi"), "2.5th–97.5th percentiles over 200 permutations",
           "exploratory rule met for core panel; sufficiency in this synthetic system",
           "Varying transcript shares; no granulocytes or matched whole blood; per-aggregate gene filter",
           V6, A + "bulk_composition_audit.R", R + "extensions/ws3_attenuation.csv",
           where={"programme": programme})

record("cross_lineage_specificity", "Is cross-lineage association unusual among programmes?",
       COHORT, "untreated, eight lineages", "Disattenuated rank percentile (fraction)",
       ("percentile_disattenuated", None, None), "empirical percentile across 36 comparators",
       "prespecified rule not met", "Raw 94.4th and technical-residual 100th; split-dependent",
       V5, A + "context_dependence.R", R + "context/phase9_cross_lineage_by_programme.csv",
       where={"programme": "panel_10"}, n=39)

for lineage in ("mono", "nk"):
    for run in ("primary_thinned", "subsample_20_cells"):
        record(f"cell_state_{lineage}_{run}", "Does donor variation persist within a defined resting state?",
               COHORT, "untreated " + lineage, "Between-donor variance of non-high-state score, less sampling estimate",
               ("var_l_corrected", "var_l_corrected_lo", "var_l_corrected_hi"), B_CI,
               "exploratory; overall acceptance met for NK only",
               "Stimulated q05 threshold; prevalence unidentified, continuous state possible",
               V6, A + "cellular_origin.R", R + "extensions/ws2_decomposition.csv",
               where={"lineage": lineage, "analysis": run, "threshold": "ifnb_q05"}, n="donors")

for path in {r[-3] for r in rows} | {r[-2] for r in rows}:
    if not Path(path).is_file():
        sys.exit(f"Missing provenance file: {path}")
if len({r[0] for r in rows}) != len(rows):
    sys.exit("Duplicate result ID")
out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("reports/key_results.tsv")
with out.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(FIELDS)
    writer.writerows(rows)
print(f"{len(rows)} estimates written to {out}")
