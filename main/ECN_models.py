import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
def linear_func(x, a, b):
    return a * x + b
def quadratic_func(x, a, b, c):
    return a * x ** 2 + b * x + c
def filter_x_by_subclass(subclass, x, y):
    if subclass in ['LPC', 'LPE']:
        mask = (x >= 10) & (x <= 23)
    elif subclass == 'SM':
        mask = (x >= 26) & (x <= 50)
    elif subclass == 'TG':
        mask = (x >= 30) & (x <= 72)
    elif subclass in ['DG', 'PC', 'PE', 'PC-O', 'PC-P', 'PE-O', 'PE-P']:
        mask = (x >= 25) & (x <= 48)
    else:
        return x, y
    return x[mask], y[mask]
def ms2dataset_to_df(ms2_list):
    rows = []
    for ms2 in ms2_list:
        n = len(ms2.Subclass)
        for i in range(n):
            rows.append({
                "Subclass": ms2.Subclass[i],
                "DB_number": ms2.DB_number[i],
                "C_number": ms2.C_number[i],
                "RT_top": ms2.RT_top[i],
                "Height": ms2.Height[i] if hasattr(ms2, "Height") else np.nan })
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    df = df.sort_values("Height", ascending=False)
    df = df.groupby(["Subclass", "DB_number", "C_number"], as_index=False).first()
    return df
def step2_fit_ecn_data(ms2_df):
    required_cols = ['Subclass', 'DB_number', 'C_number', 'RT_top']
    if not all(col in ms2_df.columns for col in required_cols):
        raise ValueError("ms2_df missing columns：Subclass / DB_number / C_number / RT_top")
    data = ms2_df.copy()
    data['C_number'] = pd.to_numeric(data['C_number'], errors='coerce')
    data = data.dropna(subset=['C_number'])
    data['C_number'] = data['C_number'].astype(float)
    results = []
    for subclass, group in data.groupby('Subclass'):
        db_groups = group.groupby('DB_number')
        all_slopes = []
        for db, db_group in db_groups:
            if len(db_group) < 2:
                continue
            x = db_group['C_number'].astype(float).to_numpy()
            y = db_group['RT_top'].astype(float).to_numpy()
            x_f, y_f = filter_x_by_subclass(subclass, x, y)
            if len(x_f) < 2:
                continue
            try:
                popt_lin, _ = curve_fit(linear_func, x_f, y_f)
                all_slopes.append(popt_lin[0])
            except:
                pass
        avg_slope = np.mean(all_slopes) if all_slopes else None
        for db, db_group in db_groups:
            x = db_group['C_number'].astype(float).to_numpy()
            y = db_group['RT_top'].astype(float).to_numpy()
            x_f, y_f = filter_x_by_subclass(subclass, x, y)
            if len(x_f) < 2:
                continue
            residuals_linear = np.inf
            try:
                popt_lin, _ = curve_fit(linear_func, x_f, y_f)
                residuals_linear = y_f - linear_func(x_f, *popt_lin)
                r2_lin = 1 - np.sum(residuals_linear**2) / np.sum((y_f - np.mean(y_f))**2)
                if avg_slope and abs(popt_lin[0] - avg_slope) > 0.6:
                    r2_lin = 0
            except:
                r2_lin = 0
            x_q, y_q = x_f.copy(), y_f.copy()
            r2_quad = 0
            try:
                if len(x_q) >= 3:
                    popt_quad, _ = curve_fit(quadratic_func, x_q, y_q)
                    res_q = y_q - quadratic_func(x_q, *popt_quad)
                    r2_quad = 1 - np.sum(res_q**2) / np.sum((y_q - np.mean(y_q))**2)
            except:
                pass
            while (r2_quad < 0.99 and r2_lin < 0.99) and len(x_q) > 2:
                residuals = res_q if r2_quad < r2_lin else residuals_linear
                idx = np.argmax(np.abs(residuals))
                x_q = np.delete(x_q, idx)
                y_q = np.delete(y_q, idx)
                # linear
                try:
                    popt_lin, _ = curve_fit(linear_func, x_q, y_q)
                    residuals_linear = y_q - linear_func(x_q, *popt_lin)
                    r2_lin = 1 - np.sum(residuals_linear**2) / np.sum((y_q - np.mean(y_q))**2)
                    if avg_slope and abs(popt_lin[0] - avg_slope) > 0.6:
                        r2_lin = 0
                except:
                    r2_lin = 0
                # quadratic
                try:
                    if len(x_q) >= 3:
                        popt_quad, _ = curve_fit(quadratic_func, x_q, y_q)
                        res_q = y_q - quadratic_func(x_q, *popt_quad)
                        r2_quad = 1 - np.sum(res_q**2) / np.sum((y_q - np.mean(y_q))**2)
                    else:
                        r2_quad = 0
                except:
                    r2_quad = 0
            fit_data = {
                "Subclass": subclass,
                "DB_number": db,
                "X_data": x.tolist(),
                "Y_data": y.tolist(),
                "X_R_data": x_q.tolist() if len(x_q) > 0 else x.tolist(),
                "Y_R_data": y_q.tolist() if len(y_q) > 0 else y.tolist(), }

            if r2_lin >= 0.99:
                eq = f"y = {popt_lin[0]:.4f}x + {popt_lin[1]:.4f}"
                results.append({
                    **fit_data,
                    "Fit Type": "Linear",
                    "Equation": eq,
                    "R^2": round(r2_lin, 3)
                })
            elif r2_quad >= 0.99:
                eq = f"y = {popt_quad[0]:.4f}x^2 + {popt_quad[1]:.4f}x + {popt_quad[2]:.4f}"
                results.append({
                    **fit_data,
                    "Fit Type": "Quadratic",
                    "Equation": eq,
                    "R^2": round(r2_quad, 3)
                })

    return pd.DataFrame(results)

def solve_Equation(Equation, carbon_number_value):
    try:
        eq = Equation.replace(" ", "")
        if "=" in eq:
            eq = eq.split("=")[1]
        eq = eq.replace("^", "**")
        eq = eq.replace("x", f"*{carbon_number_value}")
        eq = eq.replace("+-", "-")
        result = eval(eq)
        return result
    except Exception as e:
        print(f"[ECN] Error parsing Equation '{Equation}': {e}")
        return np.nan

def apply_ecn_model_to_ms2(ms2_list, ecn_model_df):
    if ecn_model_df is None or len(ecn_model_df) == 0:
        return
    for ms2 in ms2_list:
        n = len(ms2.Subclass)
        ms2.theorRT = [np.nan] * n
        ms2.delta_RT_percent = [np.nan] * n
        if not hasattr(ms2, "results"):
            ms2.results = {}
        if "ECN" not in ms2.results:
            ms2.results["ECN"] = {}
        for i in range(n):
            sub = ms2.Subclass[i]
            db = ms2.DB_number[i]
            c = ms2.C_number[i]
            match = ecn_model_df[(ecn_model_df["Subclass"] == sub) &
                                 (ecn_model_df["DB_number"] == db)]
            if match.empty:
                continue
            eq = match.iloc[0]["Equation"]
            ms2.results["ECN"][f"Equation_{i}"] = eq
            ms2.results["ECN"][f"FitType_{i}"] = match.iloc[0]["Fit Type"]
            ms2.results["ECN"][f"R2_{i}"] = match.iloc[0]["R^2"]
            try:
                theor_rt = solve_Equation(eq, c)
                ms2.theorRT[i] = theor_rt
                if ms2.RT_top[i] and theor_rt != 0:
                    ms2.delta_RT_percent[i] = ((ms2.RT_top[i] - theor_rt) / theor_rt) * 100
            except:
                pass
def process(ms2_dataset: dict):
    for sample_name, ms2_list in ms2_dataset.items():
        ms2_list_df = ms2dataset_to_df(ms2_list)
        if ms2_list_df.empty:
            continue
        ecn_model_df = step2_fit_ecn_data(ms2_list_df)
        apply_ecn_model_to_ms2(ms2_list, ecn_model_df)
    return ms2_dataset
