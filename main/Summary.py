import os
import pandas as pd
import numpy as np
import step1
import step2
import step3
import step4
import ECN_models
import stepF
from config import Config

os.environ["ARVIZ_JAX_BACKEND"] = "disabled"
os.environ["PYTENSOR_FLAGS"] = "cxx="
# Annotation level
def judge_annotation_level(row):
    subclass_targets = ['LPC', 'LPC-O', 'LPC-P', 'LPE', 'LPE-O', 'LPE-P']
    subclass = row.get("Subclass", None)
    has_sn2 = pd.notna(row.get("sn_composition", None))
    has_db = pd.notna(row.get("db_composition", None))
    if subclass in subclass_targets:
        return "level 1" if has_db else "level 2"
    else:
        if has_sn2 and has_db:
            return "level 1"
        elif has_sn2 or has_db:
            return "level 2"
        else:
            return "level 3"
# DB
def parse_db_and_ri(db_str, ri_str):
    result = {}
    if pd.isna(db_str):
        return result
    db_list = str(db_str).split(";")
    if pd.isna(ri_str):
        ri_list = []
    else:
        ri_list = str(ri_str).replace("%", "").split(";")
    for i, db in enumerate(db_list):
        db = db.strip()
        if not db:
            continue
        try:
            ri = float(ri_list[i]) if i < len(ri_list) else 0.0
        except:
            ri = 0.0
        result.setdefault(db, []).append(ri)
    return result

def step5(ms2_dataset, input_file, output_folder):
    os.makedirs(output_folder, exist_ok=True)
    base_name = os.path.splitext(os.path.basename(input_file))[0]
    output_file = os.path.join(output_folder, f"{base_name}_output.xlsx")
    records = []
    for sample_name, spectra in ms2_dataset.items():
        for spectrum in spectra:
            row = {"Sample": sample_name,
                "ms1_mz": getattr(spectrum, "ms1_mz", None),
                "RT": getattr(spectrum, "RT", None),
                "average_db": getattr(spectrum, "average_db", None),}
            for attr_name in dir(spectrum):
                if attr_name.startswith("_"):
                    continue
                if attr_name in ["ms1_mz", "RT", "results", "average_db"]:
                    continue
                value = getattr(spectrum, attr_name)
                if isinstance(value, list):
                    row[attr_name] = ";".join(map(str, value)) if value else None
                else:
                    row[attr_name] = value
            if hasattr(spectrum, "results"):
                for step_name, result_block in spectrum.results.items():
                    for key, value in result_block.items():
                        col_name = f"{step_name}_{key}"
                        if isinstance(value, list):
                            row[col_name] = ";".join(map(str, value)) if value else None
                        else:
                            row[col_name] = value
            records.append(row)
    df = pd.DataFrame(records)
    try:
        df["Annotation level"] = df.apply(judge_annotation_level, axis=1)
    except Exception as e:
        print(f"⚠️ Annotation level failed: {e}")
    # Format arrangement
    def aggregate_by_id(df):
        result_rows = []
        single_value_cols = ["ID", "Sample", "Adduction", "Subclass", "Formula",
            "TheoMz", "theorRT","ECN_Equation_0", "ECN_FitType_0", "ECN_R2_0","Annotation level"]
        merge_cols = ["RT_left", "RT_right", "RT_top", "SN","resp_used"]
        for id_val, group in df.groupby("ID"):
            row = {}
            # sn average
            all_sn_set = []
            for _, r in group.iterrows():
                sn_str = str(r.get("sn_composition", ""))
                if not sn_str:
                    continue
                for sn in sn_str.split(";"):
                    if sn and sn not in all_sn_set:
                        all_sn_set.append(sn)
            if not all_sn_set:
                row["sn_composition"] = None
                row["average_sn"] = None
                row["relative_sn"] = None
            else:
                sn_index = {sn: i for i, sn in enumerate(all_sn_set)}
                mat = np.zeros((len(group), len(all_sn_set)))
                for row_idx, (_, r) in enumerate(group.iterrows()):
                    sn_list = str(r.get("sn_composition", "")).split(";")
                    int_list = str(r.get("intensity_sn", "")).split(";")
                    for sn, inten in zip(sn_list, int_list):
                        try:
                            val = float(inten)
                        except:
                            val = 0.0
                        if sn in sn_index:
                            mat[row_idx, sn_index[sn]] = val
                avg_vals = np.mean(mat, axis=0)
                total_all = np.sum(avg_vals)
                if total_all > 0:
                    rel_vals = avg_vals / total_all
                else:
                    rel_vals = np.zeros_like(avg_vals)
                # filter relative intensity >= 0.1
                valid_mask = rel_vals >= 0.1    #定量时：过滤掉相对含量小于10%的脂质异构体；定性过滤3%；
                sn_filtered = [sn for sn, v in zip(all_sn_set, valid_mask) if v]
                avg_filtered = [v for v, m in zip(avg_vals, valid_mask) if m]
                if sn_filtered:
                    total_filtered = sum(avg_filtered)
                    if total_filtered > 0:
                        rel_filtered = [v / total_filtered for v in avg_filtered]
                    else:
                        rel_filtered = [0] * len(avg_filtered)
                    row["sn_composition"] = ";".join(sn_filtered)
                    row["average_sn"] = ";".join([str(round(v, 4)) for v in avg_filtered])
                    row["relative_sn"] = ";".join([f"{v:.3g}" for v in rel_filtered])
                else:
                    row["sn_composition"] = None
                    row["average_sn"] = None
                    row["relative_sn"] = None
            for col in ["RT", "ms1_mz"]:
                if col in group.columns:
                    try:
                        row[col] = group[col].astype(float).median()  #mean --median
                    except:
                        row[col] = None
            for col in single_value_cols:
                if col in group.columns:
                    row[col] = group[col].dropna().iloc[0] if not group[col].dropna().empty else None
            for col in ["Area", "Height"]:
                if col in group.columns:
                    try:
                        row[col] = pd.to_numeric(group[col], errors="coerce").max()
                    except:
                        row[col] = None
            # DB average
            db_dict = {}
            for _, r in group.iterrows():
                parsed = parse_db_and_ri(r.get("db_composition", ""),
                    r.get("average_db", ""))
                for db_pos, vals in parsed.items():
                    db_dict.setdefault(db_pos, []).extend(vals)
            db_number = None
            if "DB_number" in group.columns:
                try:
                    db_number = int(pd.to_numeric(group["DB_number"], errors="coerce").dropna().iloc[0])
                except:
                    db_number = None
            # db = 1
            if db_number == 1:
                final_db = []
                final_ri = []
                for db_pos, vals in db_dict.items():
                    if not vals:
                        vals = [0.0]
                    final_db.append(db_pos)
                    final_ri.append(np.mean(vals))
                sorted_pairs = sorted(zip(final_db, final_ri), key=lambda x: x[0])
                if sorted_pairs:
                    db_list = [p[0] for p in sorted_pairs]
                    avg_list = [p[1] for p in sorted_pairs]
                    total = sum(avg_list)
                    rel_list = [v / total for v in avg_list] if total > 0 else [0]*len(avg_list)
                    row["db_composition"] = ";".join(db_list)
                    row["average_db"] = ";".join([f"{v:.3g}" for v in avg_list])
                    row["relative_db"] = ";".join([f"{v:.3g}" for v in rel_list])
                else:
                    row["db_composition"] = None
                    row["average_db"] = None
                    row["relative_db"] = None
            # db ≠ 1
            else:
                unique_db = sorted(db_dict.keys())
                row["db_composition"] = (";".join(unique_db)
                    if unique_db
                    else None)
                row["average_db"] = None
                row["relative_db"] = None
            for col in merge_cols:
                if col in group.columns:
                    values = group[col].dropna().astype(str).unique()
                    row[col] = ";".join(values) if len(values) > 0 else None
            result_rows.append(row)
        return pd.DataFrame(result_rows)
    if "ID" in df.columns:
        df = aggregate_by_id(df)
    cols = df.columns.tolist()
    move_cols = [c for c in ["sn_composition", "average_sn", "relative_sn"] if c in cols]
    move_cols += [c for c in ["db_composition", "average_db", "relative_db"] if c in cols]
    for c in move_cols:
        if c in cols:
            cols.remove(c)
    df = df[cols[:2] + move_cols + cols[2:]]
    df.to_excel(output_file, index=False)

def run_pipeline(input_folder, output_folder):
    os.makedirs(output_folder, exist_ok=True)
    mzml_files = [f for f in os.listdir(input_folder) if f.lower().endswith(".mzml")]

    if Config.run_stepF:
        print(">>> Running stepF to compute resp...")
        resp_lib = stepF.process_resp(
            input_folder="Standards_mzml",
            index_file="Standards.xlsx",
            index2_file="index2.xlsx",
            debug=True)
    else:
        print(">>> Using default response factors from Config...")
        resp_lib = {
            "PC": Config.pc_resp_default,
            "PE": Config.pe_resp_default,
            "DG": Config.dg_resp_default,
            "TG": Config.tg_resp_default}
    for file_name in mzml_files:
        input_file = os.path.join(input_folder, file_name)
        print(f"\nProcessing file: {file_name}")
        ms2_dataset = step1.process(input_file, index_file="index1.xlsx")
        ms2_dataset = step2.process(ms2_dataset)
        ms2_dataset = step3.process(ms2_dataset, resp_lib=resp_lib)
        ms2_dataset = step4.process(ms2_dataset)
        if Config.run_ecn:
            ms2_dataset = ECN_models.process(ms2_dataset)
        step5(ms2_dataset, input_file, output_folder)
    print("\n✅ All files processed successfully!")
if __name__ == '__main__':
    run_pipeline(Config.input_folder, Config.output_folder)
