import pandas as pd
import re
import numbers
from typing import List, Dict, Optional, Union, Tuple


# ---------- 1) 浏览/体检 phenotype 中的表型列 ----------
def inspect_phenotypes(
        df: pd.DataFrame,
        exclude_cols: Optional[List[str]] = None,
        patterns: Optional[List[str]] = None,
        case: bool = False,
) -> pd.DataFrame:
    """
    返回一个 DataFrame，列出候选“表型列”的体检信息：
    - col, dtype, non_null, n_unique, example
    """
    if exclude_cols is None:
        exclude_cols = ["ID", "IID", "FID", "Sex", "sex", "Gender", "gender"]

    cols = [c for c in df.columns if c not in set(exclude_cols)]

    if patterns:
        flags = 0 if case else re.IGNORECASE
        keep = []
        for c in cols:
            for pat in patterns:
                if re.search(pat, c, flags=flags):
                    keep.append(c)
                    break
        cols = keep

    out = []
    for c in cols:
        s = df[c]
        ex = s.dropna().iloc[0] if s.notna().any() else None
        out.append({
            "col": c,
            "dtype": str(s.dtype),
            "non_null": int(s.notna().sum()),
            "n_unique": int(s.nunique(dropna=True)),
            "example": ex
        })
    return (
        pd.DataFrame(out)
        .sort_values(["non_null", "col"], ascending=[False, True])
        .reset_index(drop=True)
    )


import re
import numbers
from typing import Optional, List, Union, Tuple, Dict

import numpy as np
import pandas as pd


def extract_phenotypes_for_fgwas(
        df: pd.DataFrame,
        phenotype_cols: Optional[List[Union[str, int]]] = None,
        include_patterns: Optional[List[str]] = None,
        exclude_patterns: Optional[List[str]] = None,
        id_col: str = "IID",
        fid_col: str = "FID",
        make_fid_from: Optional[str] = "IID",  # 若缺 FID，默认复制自 IID
        deduplicate_on: Optional[str] = None,  # 例如 "IID"：若重复样本，保留第一条
        dropna: Optional[str] = "any",  # None / "any" / "all"：在所选表型上删 NA
        min_non_missing_ratio: float = 0.0,  # 若某列非缺失占比低于阈值则丢弃
        cast_numeric: Union[bool, str] = "coerce",  # True="coerce"；也可取 "raise"/"ignore"
        standardize: bool = False,  # True 则对数值表型做 z-score
        clip_quantiles: Optional[Tuple[float, float]] = None,  # 例如 (0.01, 0.99) 先 Winsorize
        na_sentinels: Tuple[float, ...] = (-7.0, -3.0),  # 这些值视为缺失
        sort_output: bool = True,  # 输出按 [FID, IID] 稳定排序
        outfile: Optional[str] = None,  # 保存到 .txt/.tsv/.csv；默认制表符
        sep: str = "\t",
        write_name_map: bool = True,  # 同路径写出 .name_map.csv
        write_stats: bool = True  # 同路径写出 .stats.csv（缺失率、均值、SD等）
) -> Tuple[pd.DataFrame, Dict[str, str]]:
    """
    将 df 中选定的表型列导出为 FGWAS/PLINK 风格：
        [FID, IID, phenotype1, phenotype2, ...]
    返回 (结果 DataFrame, {原列名: 新列名})

    选择逻辑：
    1) 若指定 phenotype_cols（列名或在候选中的整数索引），按其顺序选；
    2) 否则用 include_patterns（忽略大小写的正则）匹配；
    3) 若仍为空，则默认选数值/布尔列；
    4) 可用 exclude_patterns 进一步排除。
    """

    df_in = df.copy()

    # ---- 统一列名空白/大小写常见别名 ----
    # 去掉首尾空白
    df_in.columns = [str(c).strip() for c in df_in.columns]

    # 常见 ID 别名统一：id/eid -> IID；fid/family_id -> FID
    alias_map = {}
    cols_lower = {c.lower(): c for c in df_in.columns}

    # IID
    if id_col not in df_in.columns:
        for cand in ("iid", "id", "eid", "participant_id"):
            if cand in cols_lower:
                alias_map[cols_lower[cand]] = id_col
                break

    # FID
    if fid_col not in df_in.columns:
        for cand in ("fid", "family_id", "familyid"):
            if cand in cols_lower:
                alias_map[cols_lower[cand]] = fid_col
                break

    if alias_map:
        df_in = df_in.rename(columns=alias_map)

    # ---- 保底：没有 FID 就按 make_fid_from 复制 ----
    if id_col not in df_in.columns:
        raise ValueError(f"找不到 id_col='{id_col}' 列（尝试过常见别名：ID/eid/participant_id）。")
    if fid_col not in df_in.columns:
        src = make_fid_from if (make_fid_from is not None) else id_col
        if src not in df_in.columns:
            raise ValueError(
                f"找不到 fid_col='{fid_col}'，且无法根据 make_fid_from='{make_fid_from}' 生成。"
            )
        df_in[fid_col] = df_in[src]

    # ---- 清理可能的“重复表头行”（拼接造成）----
    # 若 FID 列中出现字符串 'FID' 的行，视为重复表头丢弃
    mask_dup_header = df_in[fid_col].astype(str).str.upper().eq(fid_col.upper())
    if mask_dup_header.any():
        df_in = df_in.loc[~mask_dup_header].copy()

    # ---- 可选：样本去重 ----
    if deduplicate_on:
        if deduplicate_on not in df_in.columns:
            raise ValueError(f"deduplicate_on='{deduplicate_on}' 不在列中。")
        df_in = df_in.drop_duplicates(subset=[deduplicate_on], keep="first")

    # ---- 候选表型列（排除常见 ID/行政列）----
    excluded_admin = {id_col, fid_col, "ID", "id", "IID", "FID", "Sex", "sex", "Gender", "gender"}
    all_cols = [c for c in df_in.columns if c not in excluded_admin]

    # ---- 将整数索引映射到列名（基于候选集 all_cols 的位置）----
    def to_name(x):
        if isinstance(x, numbers.Integral):
            if x < 0 or x >= len(all_cols):
                raise IndexError(f"整数索引 {x} 超出候选列范围 0..{len(all_cols) - 1}")
            return all_cols[int(x)]
        return str(x)

    # ---- 选列 ----
    selected: List[str] = []
    if phenotype_cols:
        selected = [to_name(c) for c in phenotype_cols]
    else:
        if include_patterns:
            flags = re.IGNORECASE
            for c in all_cols:
                if any(re.search(pat, c, flags=flags) for pat in include_patterns):
                    selected.append(c)
        if not selected:
            # 默认选数值/布尔列
            selected = [
                c for c in all_cols
                if pd.api.types.is_numeric_dtype(df_in[c]) or pd.api.types.is_bool_dtype(df_in[c])
            ]

    # 排除 exclude_patterns
    if exclude_patterns and selected:
        flags = re.IGNORECASE
        selected = [c for c in selected if not any(re.search(p, c, flags=flags) for p in exclude_patterns)]

    if not selected:
        raise ValueError("没有选到任何表型列，请检查 phenotype_cols 或 include_patterns。")

    # ---- 去重并保持首次顺序 ----
    seen = set()
    selected = [c for c in selected if not (c in seen or seen.add(c))]

    # ---- 类型处理：数值化 + sentinel 缺失 ----
    if cast_numeric:
        strategy = "coerce" if cast_numeric is True else cast_numeric
        if strategy not in ("coerce", "raise", "ignore"):
            raise ValueError("cast_numeric 只能为 True/'coerce'/'raise'/'ignore'")
        for c in selected:
            if strategy != "ignore":
                df_in[c] = pd.to_numeric(df_in[c], errors="coerce" if strategy == "coerce" else "raise")
            # 将 -7/-3 等视为缺失
            if pd.api.types.is_numeric_dtype(df_in[c]) and na_sentinels:
                s = df_in[c]
                for sv in na_sentinels:
                    s = s.mask(s == sv)
                df_in[c] = s

    # ---- 可选：Winsorize（剪掉极端值再统计/标准化更稳健）----
    if clip_quantiles:
        ql, qh = clip_quantiles
        if not (0.0 <= ql < qh <= 1.0):
            raise ValueError("clip_quantiles 必须满足 0 <= ql < qh <= 1")
        for c in selected:
            if pd.api.types.is_numeric_dtype(df_in[c]):
                lo, hi = df_in[c].quantile([ql, qh])
                df_in[c] = df_in[c].clip(lower=lo, upper=hi)

    # ---- 丢弃非缺失率过低的列 ----
    if min_non_missing_ratio > 0:
        keep_cols = []
        for c in selected:
            ratio = 1.0 - pd.isna(df_in[c]).mean()
            if ratio >= min_non_missing_ratio:
                keep_cols.append(c)
        selected = keep_cols
        if not selected:
            raise ValueError("所有候选表型列的非缺失率均低于阈值，已被丢弃。")

    # ---- 组成输出并重命名（phenotype1,2,...）----
    rename_map: Dict[str, str] = {orig: f"phenotype{i + 1}" for i, orig in enumerate(selected)}
    out = df_in[[fid_col, id_col] + selected].copy().rename(columns=rename_map)

    # ---- 缺失行处理（在选定表型列上）----
    if dropna in ("any", "all"):
        out = out.dropna(subset=list(rename_map.values()), how=dropna)

    # ---- 可选：标准化 ----
    if standardize and rename_map:
        for newc in rename_map.values():
            if pd.api.types.is_numeric_dtype(out[newc]):
                mu = out[newc].mean()
                sd = out[newc].std(ddof=0)
                if sd and np.isfinite(sd) and sd > 0:
                    out[newc] = (out[newc] - mu) / sd

    # ---- 确保 ID 列为字符串，避免写盘时被科学计数法/截断 ----
    out[fid_col] = out[fid_col].astype(str)
    out[id_col] = out[id_col].astype(str)

    # ---- 可选：排序（稳定）----
    if sort_output:
        out = out.sort_values(by=[fid_col, id_col], kind="mergesort")
    # ---- 可选：写盘 ----
    if outfile:
        out.to_csv(outfile, sep=sep, index=False, na_rep="NA")

        if write_name_map:
            dict_path = re.sub(r"(\.txt|\.tsv|\.csv)?$", ".name_map.csv", outfile)
            pd.Series(rename_map, name="new_name").to_csv(
                dict_path, index_label="original_name"
            )

        if write_stats and rename_map:
            stats = []
            for orig, newc in rename_map.items():
                s = out[newc]
                is_num = pd.api.types.is_numeric_dtype(s)
                stats.append({
                    "original_name": orig,
                    "new_name": newc,
                    "n": int(s.shape[0]),
                    "n_missing": int(pd.isna(s).sum()),
                    "missing_rate": float(pd.isna(s).mean()),
                    "mean": float(np.nanmean(s)) if is_num else np.nan,
                    "std": float(np.nanstd(s, ddof=0)) if is_num else np.nan,
                    "min": float(np.nanmin(s)) if is_num else np.nan,
                    "max": float(np.nanmax(s)) if is_num else np.nan,
                })
            stats_df = pd.DataFrame(stats)
            stats_path = re.sub(r"(\.txt|\.tsv|\.csv)?$", ".stats.csv", outfile)
            stats_df.to_csv(stats_path, index=False)

    # ---- 最终列名校验：严格满足 FGWAS 需要 ----
    expected_prefix = [fid_col, id_col]
    if list(out.columns[:2]) != expected_prefix:
        raise AssertionError(f"前两列必须是 [{fid_col}, {id_col}]，当前为 {list(out.columns[:2])}")

    # phenotypeX 连续递增
    for i, col in enumerate(out.columns[2:], start=1):
        if col != f"phenotype{i}":
            raise AssertionError("表型列必须为 phenotype1, phenotype2, ... 且连续递增。")

    # 行索引清理
    out = out.reset_index(drop=True)

    return out, rename_map


# 为兼容你现有函数名：保持旧接口，但升级内部能力
def extract_phenotypes_as_numbered(
        df: pd.DataFrame,
        phenotype_cols: Optional[List[Union[str, int]]] = None,
        include_patterns: Optional[List[str]] = None,
        id_col: str = "IID",
        fid_col: str = "FID",
        make_fid_from: Optional[str] = "IID",
        dropna: Optional[str] = "any",
        cast_numeric: bool = True,
        outfile: Optional[str] = None,
        sep: str = "\t"
) -> Tuple[pd.DataFrame, Dict[str, str]]:
    return extract_phenotypes_for_fgwas(
        df=df,
        phenotype_cols=phenotype_cols,
        include_patterns=include_patterns,
        id_col=id_col,
        fid_col=fid_col,
        make_fid_from=make_fid_from,
        dropna=dropna,
        cast_numeric="coerce" if cast_numeric else "ignore",
        outfile=outfile,
        sep=sep,
        # 合理的 FGWAS 默认：
        sort_output=True,
        write_name_map=True,
        write_stats=True,
    )


phenotype = pd.read_csv("/media/jiahaomai/mjh秘密硬盘(学习资料)/UKBdata/0925_renamed.csv", encoding="utf-8")
# 看有哪些表型列
print(inspect_phenotypes(phenotype, exclude_cols=["ID", "IID", "FID", "Sex"]).head(30))

phenotype.columns
c = phenotype["Systolic blood pressure, automated reading"]
c.dropna()

# 选两列试跑
phenotype = phenotype.rename(
    columns={"ID": "IID"})
out, name_map = extract_phenotypes_for_fgwas(
    phenotype,
    phenotype_cols=["Height", "Pack years of smoking",
                    "Systolic blood pressure, automated reading", "Vascular/heart problems diagnosed by doctor",
                    "Diabetes diagnosed by doctor"],  # 按你的真实列名改
    id_col="IID",
    fid_col="FID",
    make_fid_from="IID",
    deduplicate_on="IID",
    dropna="any",
    outfile="/media/jiahaomai/mjh秘密硬盘(学习资料)/UKB/snipar/phenotype_normal_2.txt"
)
print(out.columns)  # 期望: Index(['FID','IID','phenotype1','phenotype2'], ...)
print(name_map)  # 映射关系
out = out.rename(columns={"ID": "IID"})
out.to_csv("/media/jiahaomai/mjh秘密硬盘(学习资料)/UKB/snipar/phenotype_normal_2.txt", index=False)
phenotype_input = phenotype[["ID", "Sex", "Body mass index (BMI)_caculated"]]
phenotype_ionput = phenotype_input.rename(columns={"ID": "IID", "Body mass index (BMI)_caculated": "phenotype1"})
phenotype_input["FID"] = phenotype_input["IID"].copy()
phenotype_inlput = phenotype_input[["FID", "IID", "phenotype1"]]

# drop NA row
phenotype_input = phenotype_input.dropna(subset=["phenotype1"])

phenotype_input.to_csv("/media/jiahaomai/mjh秘密硬盘(学习资料)/UKB/snipar/phenotype.txt", index=False)
# 家庭 ID


family_data = pd.read_csv("/media/jiahaomai/mjh秘密硬盘(学习资料)/UKB/snipar/test/Parent-offspring_pairs.csv",
                          encoding="utf-8")

family_data = family_data.rename(columns={"Child": "IID",
                                          "Mother": "MOTHER_ID", "Father": "FATHER_ID"})
family_data["FID"] = family_data["IID"].copy()
family_data = family_data.drop(["AgeDifference"], axis=1)
family_data = family_data[["FID", "IID", "FATHER_ID", "MOTHER_ID"]]
family_data["FATHER_ID"] = family_data["FATHER_ID"].astype("Int64")
family_data["MOTHER_ID"] = family_data["MOTHER_ID"].astype("Int64")
family_data.head()
family_data.fillna(0, inplace=True)
family_data.to_csv("/media/jiahaomai/mjh秘密硬盘(学习资料)/UKB/snipar/pedigree.txt", index=False, sep="\t")
