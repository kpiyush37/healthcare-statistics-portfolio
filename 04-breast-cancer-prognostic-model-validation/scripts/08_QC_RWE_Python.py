# 08_QC_RWE_Python.py  (SAP-A1 section 8)
# Independent re-programming of the RWE module in Python (statsmodels, lifelines): propensity score,
# IPTW and overlap weights, balance, weighted Cox models and weighted Kaplan-Meier at 5 years.
# Compares with the R results (07_RWE_Treatment_Effect.R). Run from the project folder.
import numpy as np, pandas as pd, statsmodels.api as sm
from lifelines import CoxPHFitter, KaplanMeierFitter

adsl = pd.read_csv("data/adam/ADSL.csv"); adtte = pd.read_csv("data/adam/ADTTE.csv")
d = adsl.merge(adtte[["USUBJID", "AVAL", "CNSR"]], on="USUBJID")
d = d[d.DEVFL == "Y"].reset_index(drop=True)
d["E"] = (d.CNSR == 0).astype(int); d["trt"] = (d.HORMFL == "Y").astype(int)
assert len(d) == 1546 and d.E.sum() == 965

X = pd.DataFrame({"age_c": (d.AGE - 55) / 10, "meno": (d.MENOPFL == "Y").astype(int),
    "size2": (d.TUMSIZE == "20-50").astype(int), "size3": (d.TUMSIZE == ">50").astype(int),
    "lognodes": np.log(d.NODES), "er_l": np.log2(d.ER + 1), "pgr_l": np.log2(d.PGR + 1),
    "grade3": (d.GRADE == 3).astype(int), "chemo": (d.CHEMOFL == "Y").astype(int), "yr_c": (d.SURGYR - 1988) / 5})
X.insert(1, "age_c2", X.age_c ** 2); X["yr_c2"] = X.yr_c ** 2

ps = sm.Logit(d.trt, sm.add_constant(X)).fit(disp=0, maxiter=200).predict(sm.add_constant(X)).values
pt = d.trt.mean()
w = np.where(d.trt == 1, pt / ps, (1 - pt) / (1 - ps)); lo, hi = np.quantile(w, [0.01, 0.99]); w = np.clip(w, lo, hi)
ow = np.where(d.trt == 1, 1 - ps, ps)

def smd_max(w_):
    out = []
    for c in X.columns:
        v = X[c].values; t = d.trt.values
        m1 = np.average(v[t == 1], weights=w_[t == 1]); m0 = np.average(v[t == 0], weights=w_[t == 0])
        s = np.sqrt((v[t == 1].var(ddof=1) + v[t == 0].var(ddof=1)) / 2); out.append(abs(m1 - m0) / s if s > 0 else 0)
    return max(out)

def cox(w_):
    df = pd.DataFrame({"AVAL": d.AVAL, "E": d.E, "trt": d.trt, "w": w_})
    f = CoxPHFitter().fit(df, "AVAL", "E", weights_col="w", robust=True)
    return float(np.exp(f.params_["trt"]))

def km5(w_):
    out = []
    for g in (0, 1):
        i = d.trt.values == g; k = KaplanMeierFitter().fit(d.AVAL[i], d.E[i], weights=w_[i])
        out.append(100 * float(k.predict(1826)))
    return out

cm = CoxPHFitter().fit(pd.concat([d[["AVAL", "E", "trt"]], X], axis=1), "AVAL", "E")
r = pd.read_csv("outputs/Table_10_RWE_Treatment_Effect.csv"); t10b = pd.read_csv("outputs/Table_10b_RWE_5y_RFS.csv")
diag = pd.read_csv("outputs/SUPP_RWE_Diagnostics.csv").set_index("Item").Value
sup = pd.read_csv("outputs/SUPP_RWE_Propensity_Weights.csv").set_index("USUBJID").loc[d.USUBJID]   # align patients by ID
get = lambda key: float(r[r.Analysis.str.startswith(key)].HR.iloc[0])
k_iptw, k_ow = km5(w), km5(ow)
rows = [
 ("Propensity score, maximum absolute difference per patient", 0.0, float(np.abs(sup.PS.values - ps).max()), 1e-4),
 ("IPTW weights (truncated), max abs difference", 0.0, float(np.abs(sup.Weight_IPTW_truncated.values - w).max()), 1e-3),
 ("Primary IPTW hazard ratio", get("Primary"), cox(w), 0.005),
 ("R2 multivariable Cox hazard ratio", get("R2"), float(np.exp(cm.params_["trt"])), 0.005),
 ("R8 overlap-weighted hazard ratio", get("R8"), cox(ow), 0.005),
 ("Max absolute SMD after IPTW", float(diag["Max abs SMD weighted"]), smd_max(w), 0.005),
 ("Max absolute SMD after overlap weighting", 0.0, smd_max(ow), 0.005),
 ("IPTW 5-year RFS, untreated (%)", float(t10b.IPTW[0]), k_iptw[0], 0.1), ("IPTW 5-year RFS, treated (%)", float(t10b.IPTW[1]), k_iptw[1], 0.1),
 ("Overlap 5-year RFS, untreated (%)", float(t10b.Overlap[0]), k_ow[0], 0.1), ("Overlap 5-year RFS, treated (%)", float(t10b.Overlap[1]), k_ow[1], 0.1)]
out = pd.DataFrame(rows, columns=["Quantity", "R_result", "Python_result", "Tolerance"])
out["Abs_difference"] = (out.R_result - out.Python_result).abs()
out["Within_tolerance"] = np.where(out.Abs_difference <= out.Tolerance, "Yes", "No")
out[["R_result", "Python_result"]] = out[["R_result", "Python_result"]].round(4); out["Abs_difference"] = out.Abs_difference.round(5)
out.to_csv("outputs/QC_RWE_Python_vs_R_Comparison.csv", index=False)
print(out.to_string(index=False))
assert (out.Within_tolerance == "Yes").all(), "RWE QC tolerance exceeded"
print("RWE QC passed")
