"""Independent programme QC (SAP section 12): re-computes key results in Python.
Compares: development coefficients (M0), validation calibration slope and Harrell's C.
Tolerance: 0.005 (SAP). Reads data/adam/*.csv; compares with outputs/*.csv written by 03_Statistical_Analysis.R."""
import numpy as np, pandas as pd
from statsmodels.duration.hazard_regression import PHReg
from lifelines.utils import concordance_index

adsl = pd.read_csv("data/adam/ADSL.csv"); adtte = pd.read_csv("data/adam/ADTTE.csv")
d = adsl.merge(adtte, on=["STUDYID", "USUBJID"])
def code(x):
    x = x.copy()
    x["age1"] = (x.AGE / 100) ** 3
    x["age2"] = (x.AGE / 100) ** 3 * np.log(x.AGE / 100)
    x["meno"] = (x.MENOPFL == "Y").astype(float)
    x["size2"] = (x.TUMSIZE == "20-50").astype(float); x["size3"] = (x.TUMSIZE == ">50").astype(float)
    x["nodes_t"] = 1 / np.sqrt(x.NODES); x["er_k"] = x.ER / 1000; x["horm"] = (x.HORMFL == "Y").astype(float)
    x["T"] = x.AVAL; x["E"] = 1 - x.CNSR
    return x
cols = ["age1", "age2", "meno", "size2", "size3", "nodes_t", "er_k", "horm"]
dev = code(d[d.DEVFL == "Y"]); val = code(d[d.VALFL == "Y"])
m = PHReg(dev["T"].values, dev[cols].values, status=dev["E"].values, ties="breslow").fit()
beta = pd.Series(m.params, index=cols)
pi_val = (val[cols].values - dev[cols].values.mean(axis=0)) @ beta.values
slope_fit = PHReg(val["T"].values, pi_val.reshape(-1, 1), status=val["E"].values, ties="breslow").fit()
c_val = concordance_index(val["T"], -pi_val, val["E"])

r2 = pd.read_csv("outputs/Table_2_Model_Coefficients_vs_Published.csv")
r3 = pd.read_csv("outputs/Table_3_External_Validation_Performance.csv")
rows = []
for term, b in zip(r2.Term, r2.Estimate):
    pass
for col, (term, est) in zip(cols, zip(r2.Term, r2.Estimate)):
    rows.append((f"DEV coefficient: {term}", est, beta[col]))
rows.append(("VAL calibration slope", r3.Estimate[0], float(slope_fit.params[0])))
rows.append(("VAL Harrell's C", r3.Estimate[1], c_val))
out = pd.DataFrame(rows, columns=["Quantity", "R_result", "Python_result"])
out["Abs_difference"] = (out.R_result - out.Python_result).abs().round(4)
out["Within_0.005"] = np.where(out.Abs_difference <= 0.005, "Yes", "No")
out["R_result"] = out.R_result.round(3); out["Python_result"] = out.Python_result.round(3)
out.to_csv("outputs/QC_Python_vs_R_Comparison.csv", index=False)
print(out.to_string(index=False))
assert (out["Within_0.005"] == "Yes").all(), "QC tolerance exceeded"
