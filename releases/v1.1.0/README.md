# Version 1.1.0 evidence and saved-record checks

Run from this directory:

```sh
python3 tools/verify_connection_records.py
python3 tools/verify_extended_records.py
```

Current named PDFs are in ../../manuscript/. Editable manuscript sources and working research administration remain in the private parent.

The two verification scripts use Python's standard library. The connection script verifies and repeats the original exact rational saved-record audit. The extension script verifies all archived member hashes and checks selected coverage, extremum inequalities, six pairs and their disjoint outer windows, ten connected parameter boxes and the saved sector and evolution outcomes. Neither script integrates an ODE. The figures can be regenerated using Python 3, NumPy and Matplotlib. Run `python3 tools/plot_extended_results.py` to regenerate the two new article figures from the supplied records. Run `python3 tools/plot_connection_fold.py` for the reference fold figure.

## Claims and evidence

The public baseline replay is linked in the manuscript. The archive in data/PAIR_FOLD_CONNECTION_REVIEW.zip includes the original accepted and adverse proposals for the 80-slab reference curve. The new archive data/extended_evidence.zip uses the following relative directories. The directories contain the original code, unmodified outputs, hash records and individual reports. The included original code may reference the working layout and its historical native Linux environment. Rebuilding every numerical producer from this rearranged reader package has not been tested.

| Manuscript claim | Evidence inside extended_evidence.zip | What can be checked |
| --- | --- | --- |
| Oriented slope and kernel, one checked point per monotone arm | class/REPORT.txt, class/REPORT_ADDENDUM_01.txt, class/results/SYMBOLIC_IDENTITIES*_RESULT.json | Analytic steps, corrected continuity argument and general-potential algebra. The main text supplies the proof. |
| Nonquadratic example and soft-wall counterexample | class/results/E3_FULL_RESULT.json, E7_THIN_FOLD.json, E11/E12_FULL_RESULT.json and E11/E12_THIN.json in that directory | Exact launch coverage and point-image comparisons. The soft-wall example proves existence of extrema, without an exact census of all critical points. |
| Parameter boxes and six named pairs | robustness/results/AGGREGATE_THEOREM_A.json, robustness/results/audits/AUDIT_C2b_B1_32.json, pairs/code/thetas.json, pairs/results/AUDIT_X1.json, AUDIT_X3.json and E0.json through E5.json | Per-action windows, inward numerical subwindows, exact rational coefficients, direct Krawczyk enclosures, and first-event identification. |
| Connected fold through two softer wall curvatures | pairs/results/AUDIT_X4.json, AUDIT_X4_CH*.json, jobs_CH_segments.json in that directory | Ten squares and shared corners, terminal link and per-box event evidence. The historical key faces_shared includes corner contacts; it does not assert shared edges. |
| Other reference-curve sectors and two-sided alternative | sectors/REPORT.txt, REPORT_ADDENDUM_01.txt, REPORT_ADDENDUM_02.txt; sectors/results/N1, N2, OS1, OS2, OV4, TA1 | Even-domain tensor margin, vector/exceptional equations, and the distinct odd-domain count and symplectic sign. The separated results require the stated Lorentzian harmonic domain. |
| Two repaired homogeneous families | evolution/stage1/DERIVATION.md, stage1/data/STAGE1_EVALUATION.json, stage2/FREEZE.md, stage2/RESULTS.json and stage2/runs.tar.gz under evolution/ | Exact launch identities conditional on the equilibrium and positive root, finite numerical residuals, all 12 trajectories and accepted-step monitors, seven prespecified numerical tests. |
| Superseded or inconclusive tests | history/, class and robustness reports, pairs/REPORT.txt, pairs/results/x1_x3_x4_all.tar.gz, historical_checks/ | Historical oscillator defects, resolution failures, inconclusive larger direct-root boxes, missed common-window predicate, omitted pilot end signs and freeze-header limitations. |

To recompute the seven evolution gates from the saved trajectories and the three preceding matching control records, extract extended_evidence.zip into an empty directory and run the following there. This reanalysis needs NumPy and does not evolve a field.

```sh
tar -xzf evolution/stage2/runs.tar.gz -C evolution/stage2
python3 evolution/code/evaluate_evolution.py evolution/stage2 history/scalar_seeds/TARGETS_BACKGROUND_E1.json history/scalar_seeds/control_records replayed.json
```

The numerical producer code is supplied for inspection. Its model construction, native dependencies and historical authorization records are distinct from the saved-output checks performed during manuscript review.
