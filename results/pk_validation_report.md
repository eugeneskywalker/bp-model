# PK literature validation report

Date: 2026-04-20. Drug PK models integrated in isolation (scipy LSODA; no SBML).
Targets = published ranges from FDA labels and primary PK papers; see source column.

## Summary

| Drug | Checks | Passed |
|---|---|---|
| enalapril | 5 | 2 |
| azilsartan | 3 | 3 |
| amlodipine | 5 | 4 |
| **total** | **13** | **9** |

### Enalapril 10.0 mg PO single dose

![enalapril](pk_validation_enalapril.png)

| Metric | Observed | Reference | Status | Source |
|---|---|---|---|---|
| Parent Cmax (ng/mL) | 43.51 | [80, 180] | FAIL | Ulm 1983 (peak parent drug within 1 h) |
| Parent Tmax (h) | 1.20 | [0.5, 1.5] | PASS | FDA Vasotec label |
| Enalaprilat Cmax (ng/mL) | 45.76 | [50, 70] | FAIL | FDA Vasotec label; Ulm 1983 |
| Enalaprilat Tmax (h) | 5.20 | [3.0, 4.0] | FAIL | FDA Vasotec label |
| Enalaprilat t1/2 eff. (h) | 11.00 | [9.0, 13.0] | PASS | FDA Vasotec label (effective t1/2) |

### Azilsartan 40.0 mg PO single dose

![azilsartan](pk_validation_azilsartan.png)

| Metric | Observed | Reference | Status | Source |
|---|---|---|---|---|
| Cmax plasma (ng/mL) | 319.03 | [250, 450] | PASS | FDA Edarbi label |
| Tmax plasma (h) | 2.30 | [1.5, 3.0] | PASS | FDA Edarbi label |
| t1/2 plasma (h) | 11.00 | [9.0, 13.0] | PASS | FDA Edarbi label |

Effect-compartment diagnostics (captures insurmountable antagonism lag):

  - Cmax_eff = 242.4 ng/mL (expected lower than plasma Cmax)
  - Tmax_eff = 7.40 h (expected later than plasma Tmax)

### Amlodipine 5.0 mg PO q24h x 14 days

![amlodipine](pk_validation_amlodipine.png)

| Metric | Observed | Reference | Status | Source |
|---|---|---|---|---|
| Cmax day 1 (ng/mL) | 2.06 | [3.0, 5.0] | FAIL | Faulkner 1986; FDA Norvasc |
| Tmax day 1 (h) | 11.50 | [6.0, 12.0] | PASS | FDA Norvasc (6-12 h) |
| Cmax SS day 14 (ng/mL) | 6.56 | [5.0, 7.0] | PASS | FDA Norvasc at steady state |
| Peak/trough ratio (SS) | 1.26 | [1.2, 1.8] | PASS | FDA Norvasc once-daily profile |
| Days to 90% SS | 6.00 | [4.0, 7.0] | PASS | 4-5 elimination half-lives |


## Notes

- Where a metric fails, see calibration_log.md for adjustments and reasoning. PK kinetic *shape* metrics (Tmax, t1/2) validate the ODE structure; Cmax metrics are parameter-dependent and drive calibration of Vd or F.