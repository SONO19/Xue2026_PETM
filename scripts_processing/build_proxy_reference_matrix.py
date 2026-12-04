#!/usr/bin/env python3
from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd


DEFAULT_XRF = Path("data/source_standardized/xrf_qc_filtered.csv")
DEFAULT_OUT_DIR = Path("outputs/paper1_workflow/02_proxy")

BIN_WIDTH_M = 0.05
SMOOTH_WINDOW_M = 0.25
SCREEN_LO_M = 0.0
SCREEN_HI_M = 125.0
PETM_LO_M = 65.0
PETM_HI_M = 78.0
CIE_CENTER_M = 72.0
JUMP_PRE = (-1.5, -0.5)
JUMP_POST = (0.5, 1.5)


REFERENCE_LIBRARY = [
    {
        "reference_id": "R1",
        "citation": "Weltje & Tjallingii, 2008",
        "topic": "XRF counts 与 log-ratio 方法基础",
        "url": "https://www.sciencedirect.com/science/article/pii/S0012821X08004974",
    },
    {
        "reference_id": "R2",
        "citation": "Croudace & Rothwell, 2015",
        "topic": "XRF core scanning proxy 总论",
        "url": "https://link.springer.com/book/10.1007/978-94-017-9849-5",
    },
    {
        "reference_id": "R3",
        "citation": "Hennekam & de Lange, 2012",
        "topic": "湿沉积物 XRF 质量控制、Ca/Ti、Ca/K 稳定性",
        "url": "https://dspace.library.uu.nl/handle/1874/282967",
    },
    {
        "reference_id": "R4",
        "citation": "Gebregiorgis et al., 2020",
        "topic": "Ti/Ca、Fe/Ca、Zr/Rb 在海洋岩心中的解释与风险",
        "url": "https://doi.pangaea.de/10.1594/PANGAEA.910533",
    },
    {
        "reference_id": "R5",
        "citation": "Young & Nesbitt, 1998",
        "topic": "Ti/Al 物源与风化稳定性",
        "url": "https://eurekamag.com/research/018/421/018421404.php",
    },
    {
        "reference_id": "R6",
        "citation": "Wei et al., 2003",
        "topic": "K/Ti、Al/Ti、Ti 作为陆源端元",
        "url": "https://cir.nii.ac.jp/crid/1390001204549324416?lang=en",
    },
    {
        "reference_id": "R7",
        "citation": "Xu et al., 2010",
        "topic": "Rb/Sr 风化/陆源输入解释及湖盆差异",
        "url": "https://geochemicaltransactions.biomedcentral.com/articles/10.1186/1467-4866-11-3",
    },
    {
        "reference_id": "R8",
        "citation": "Wei & Algeo, 2020",
        "topic": "Sr/Ba 古盐度理论与限制",
        "url": "https://www.sciencedirect.com/science/article/pii/S0016703719303837",
    },
    {
        "reference_id": "R9",
        "citation": "Wang et al., 2021",
        "topic": "Sr/Ba 对盐度响应的实验/三角洲验证",
        "url": "https://www.sciencedirect.com/science/article/pii/S0009254120304629",
    },
    {
        "reference_id": "R10",
        "citation": "Wu et al., 2020",
        "topic": "Zr/Rb 粒度 proxy",
        "url": "https://discovery.ucl.ac.uk/id/eprint/10113285/",
    },
    {
        "reference_id": "R11",
        "citation": "Naeher et al., 2013",
        "topic": "Mn/Fe 底水含氧/氧化还原 proxy",
        "url": "https://www.sciencedirect.com/science/article/pii/S0009254113002635",
    },
    {
        "reference_id": "R12",
        "citation": "Makri et al., 2021",
        "topic": "Mn/Fe 解释风险与 Fe-Mn 分相",
        "url": "https://www.sciencedirect.com/science/article/pii/S0048969720369497",
    },
    {
        "reference_id": "R13",
        "citation": "Tribovillard et al., 2006",
        "topic": "V、Cr、Ni、Cu、Zn 等微量金属氧化还原/生产力综述",
        "url": "https://www.sciencedirect.com/science/article/pii/S000925410600132X",
    },
    {
        "reference_id": "R14",
        "citation": "Tribovillard, 2021",
        "topic": "Cu、Ni 作为古生产力 proxy 的再评估",
        "url": "https://www.bsgf.fr/articles/bsgf/full_html/2021/01/bsgf200047/bsgf200047.html",
    },
    {
        "reference_id": "R15",
        "citation": "Dymond et al., 1992",
        "topic": "Ba 古生产力 proxy",
        "url": "https://cir.nii.ac.jp/crid/1364233268248239488",
    },
    {
        "reference_id": "R16",
        "citation": "McManus et al., 1998",
        "topic": "Ba 保存/成岩风险",
        "url": "https://www.sciencedirect.com/science/article/pii/S0016703798002488",
    },
    {
        "reference_id": "R17",
        "citation": "Roychoudhury et al., 2003",
        "topic": "S-Fe 黄铁矿化/氧化还原 proxy 风险",
        "url": "https://www.sciencedirect.com/science/article/abs/pii/S0272771403000581",
    },
]


PROXY_ROWS = [
    {
        "ratio": "Ti/Al",
        "proxy_group": "碳酸盐-陆源稀释",
        "role": "主线/敏感性",
        "environmental_meaning": "陆源碎屑输入、物源端元；Al 可作为硅铝碎屑归一化端元。",
        "expected_direction": "升高通常指示 Ti-bearing 陆源端元相对增强；但 Al 为轻元素，需注意水含量和基质效应。",
        "risk": "中：Al 受 XRF 轻元素吸收、含水量和表面状态影响，适合作为敏感性而非唯一主轴。",
        "references": "R1; R3; R5",
    },
    {
        "ratio": "Ti/Ca",
        "proxy_group": "碳酸盐-陆源稀释",
        "role": "主线",
        "environmental_meaning": "陆源碎屑输入增强或碳酸盐相对稀释。",
        "expected_direction": "升高通常表示陆源/硅铝碎屑增强，或 carbonate dilution。",
        "risk": "中：同时受 Ca 碳酸盐端元和 Ti 陆源端元控制，需要与 Ca/Ti、PC1 和岩性共同解释。",
        "references": "R3; R4; R6",
    },
    {
        "ratio": "Fe/Ca",
        "proxy_group": "碳酸盐-陆源稀释",
        "role": "主线",
        "environmental_meaning": "陆源输入、Fe-bearing 碎屑或 Fe 相相对碳酸盐增强。",
        "expected_direction": "升高通常表示 Fe-bearing 陆源相增强或 Ca 碳酸盐稀释。",
        "risk": "中-高：Fe 也参与氧化还原和成岩迁移，需与 Mn/Fe、S/Fe 分开解释。",
        "references": "R3; R4; R6",
    },
    {
        "ratio": "K/Ca",
        "proxy_group": "碳酸盐-陆源稀释",
        "role": "主线",
        "environmental_meaning": "K-bearing 黏土/长石输入相对碳酸盐增强。",
        "expected_direction": "升高通常表示黏土/陆源端元增强或碳酸盐稀释。",
        "risk": "中：K 受黏土矿物和长石端元共同控制，不能直接等同单一风化强度。",
        "references": "R3; R4; R6",
    },
    {
        "ratio": "Ca/Ti",
        "proxy_group": "碳酸盐-陆源稀释",
        "role": "主线反向指标",
        "environmental_meaning": "碳酸盐相对富集，或陆源 Ti-bearing 碎屑减弱。",
        "expected_direction": "升高通常表示碳酸盐端元增强；降低与 Ti/Ca 升高方向一致。",
        "risk": "中：是 Ti/Ca 的反向表达，避免与 Ti/Ca 同时当作独立证据。",
        "references": "R3; R4",
    },
    {
        "ratio": "Ca/Fe",
        "proxy_group": "碳酸盐-陆源稀释",
        "role": "主线反向指标",
        "environmental_meaning": "碳酸盐相对富集，或 Fe-bearing 陆源/成岩相减弱。",
        "expected_direction": "升高通常表示碳酸盐端元增强；降低与 Fe/Ca 升高方向一致。",
        "risk": "中-高：Fe 可受氧化还原和成岩影响，需与 Fe/Ca、Mn/Fe 共同判读。",
        "references": "R3; R4",
    },
    {
        "ratio": "Rb/Sr",
        "proxy_group": "风化/陆源输入",
        "role": "支撑",
        "environmental_meaning": "风化强度、陆源黏土/碎屑输入以及 Sr 碳酸盐效应的混合信号。",
        "expected_direction": "升高常被解释为更强陆源/黏土输入或 Sr-bearing carbonate 稀释。",
        "risk": "中-高：Sr 可进入碳酸盐和蒸发盐/盐度相关相，不能单独等同风化强度。",
        "references": "R7",
    },
    {
        "ratio": "Sr/Ba",
        "proxy_group": "盐度/水体开放性",
        "role": "支撑/谨慎解释",
        "environmental_meaning": "古盐度、水体开放性或 Sr-Ba 相分配变化。",
        "expected_direction": "升高可指向更高盐度/更开放水体，但在碳酸盐体系中也可能反映 Sr-bearing carbonate 增强。",
        "risk": "高：强烈受碳酸盐 Sr、Ba 相、粒度和成岩影响，必须与 Ca、Ba/Al、粒度 proxy 交叉验证。",
        "references": "R8; R9",
    },
    {
        "ratio": "Ba/Sr",
        "proxy_group": "盐度/水体开放性",
        "role": "支撑/谨慎解释",
        "environmental_meaning": "Sr/Ba 的反向表达，可突出 Ba 相或低 Sr 条件。",
        "expected_direction": "升高可能表示 Ba 相相对增强或 Sr-bearing carbonate 减弱；需按 Sr/Ba 反向解释。",
        "risk": "高：不可直接等同低盐度；需排除 Ba 生产力、粒度和成岩保存效应。",
        "references": "R8; R9",
    },
    {
        "ratio": "K/Ti",
        "proxy_group": "岩性/物源校验",
        "role": "岩性背景",
        "environmental_meaning": "K-bearing 黏土/长石比例、物源或风化差异。",
        "expected_direction": "升高通常表示 K-bearing 矿物相相对 Ti-bearing 陆源端元增强。",
        "risk": "中：受矿物组成和物源控制，适合说明岩性背景而不是独立环境驱动。",
        "references": "R6",
    },
    {
        "ratio": "Si/Ti",
        "proxy_group": "岩性/物源校验",
        "role": "岩性背景",
        "environmental_meaning": "石英/硅质组分相对 Ti-bearing 陆源端元变化。",
        "expected_direction": "升高可能表示石英或硅质组分增强；降低可能表示 Ti-bearing 碎屑端元增强。",
        "risk": "中：Si 可能来自石英、黏土或生物硅，需结合 Zr/Rb、K/Ti 判断。",
        "references": "R2; R4",
    },
    {
        "ratio": "Zr/Rb",
        "proxy_group": "粒度/分选校验",
        "role": "粒度校验",
        "environmental_meaning": "粒度、分选或重矿物输入；用于排查主 proxy 是否只是粒度效应。",
        "expected_direction": "升高通常表示较粗粒/重矿物 Zr-bearing 相相对增强。",
        "risk": "中：Zr 也受物源和重矿物输入影响，不宜只解释为粒度。",
        "references": "R4; R10",
    },
    {
        "ratio": "Zr/Ti",
        "proxy_group": "粒度/分选校验",
        "role": "粒度校验",
        "environmental_meaning": "Zr-bearing 重矿物相相对 Ti-bearing 碎屑端元变化。",
        "expected_direction": "升高可指示重矿物/较粗粒端元增强。",
        "risk": "中：更像物源/分选背景指标，不能单独解释环境事件。",
        "references": "R4; R10",
    },
    {
        "ratio": "Mn/Fe",
        "proxy_group": "氧化还原/成岩",
        "role": "重要诊断 proxy",
        "environmental_meaning": "含氧条件、氧化还原边界或 Fe-Mn 分相/成岩迁移。",
        "expected_direction": "升高常表示 Mn 相相对保留或氧化条件增强；降低可能表示还原溶解/Fe 相增强。",
        "risk": "高：Mn 和 Fe 都可成岩迁移，必须结合岩性、S/Fe 和 Fe/Ca 判断。",
        "references": "R11; R12",
    },
    {
        "ratio": "V/Cr",
        "proxy_group": "氧化还原/成岩",
        "role": "SI/交叉验证",
        "environmental_meaning": "辅助氧化还原 proxy，反映 V 与 Cr 在还原条件下的相对富集差异。",
        "expected_direction": "升高可支持更还原/更强微量金属富集条件。",
        "risk": "高：V、Cr counts 与碎屑输入、粒度和检测噪声耦合，适合辅助而非主结论。",
        "references": "R13",
    },
    {
        "ratio": "Cu/Ca",
        "proxy_group": "Cu-微量金属诊断",
        "role": "Cu 重点候选",
        "environmental_meaning": "Cu 相对碳酸盐增强，可能与有机质通量、还原保存或金属富集有关。",
        "expected_direction": "升高可表示 Cu 富集或 carbonate dilution；需检查是否只是 Ca 下降造成。",
        "risk": "高：必须与 Cu/Al、Cu/Ti、Cu/Fe 同步性一起判断 Cu 是否独立富集。",
        "references": "R13; R14",
    },
    {
        "ratio": "Cu/Sr",
        "proxy_group": "Cu-微量金属诊断",
        "role": "Cu 重点候选",
        "environmental_meaning": "Cu 相对 Sr-bearing carbonate/盐度相关相增强。",
        "expected_direction": "升高可表示 Cu 富集或 Sr 相对减弱。",
        "risk": "高：受 Sr 碳酸盐/盐度相影响，需与 Cu/Al、Cu/Ti、Sr/Ba 共同判断。",
        "references": "R13; R14",
    },
    {
        "ratio": "Cu/Fe",
        "proxy_group": "Cu-微量金属诊断",
        "role": "Cu 机制判别",
        "environmental_meaning": "判断 Cu 是否独立于 Fe 相或 Fe-bearing 碎屑/成岩相。",
        "expected_direction": "若与 Cu/Ca、Cu/Sr 同步升高，可支持 Cu 独立富集；若下降，说明 Fe 相或碎屑控制更强。",
        "risk": "高：Fe 本身有氧化还原/成岩敏感性，不能单独作为 Cu 校正端元。",
        "references": "R13; R14",
    },
    {
        "ratio": "Cu/Ti",
        "proxy_group": "Cu-微量金属诊断",
        "role": "Cu 机制判别",
        "environmental_meaning": "判断 Cu 是否独立于 Ti-bearing 陆源碎屑输入。",
        "expected_direction": "若升高，支持 Cu 相对陆源端元富集；若下降，可能只是陆源端元或碳酸盐稀释耦合。",
        "risk": "高：Cu counts 在 QC 中自相关偏低，适合机制判别而非主轴。",
        "references": "R13; R14",
    },
    {
        "ratio": "Cu/Al",
        "proxy_group": "Cu-微量金属诊断",
        "role": "Cu 机制判别",
        "environmental_meaning": "判断 Cu 是否相对硅铝碎屑端元富集。",
        "expected_direction": "若与 Cu/Ca、Cu/Sr 同步升高，可支持 Cu 有独立富集成分。",
        "risk": "高：Al 轻元素效应和 Cu 噪声共同增加不确定性。",
        "references": "R13; R14",
    },
    {
        "ratio": "Cu/Ni",
        "proxy_group": "Cu-微量金属诊断",
        "role": "SI/探索项",
        "environmental_meaning": "有机质-微量金属组合或金属来源差异。",
        "expected_direction": "升高表示 Cu 相对 Ni 增强；方向需结合 Cu/Al、Ni/Al 判断。",
        "risk": "高：本岩心 72 m 响应不应预设为强，且 Cu/Ni 不宜单独支撑主结论。",
        "references": "R13; R14",
    },
    {
        "ratio": "Cu/Zn",
        "proxy_group": "Cu-微量金属诊断",
        "role": "SI/探索项",
        "environmental_meaning": "有机质/氧化还原相关微量金属组合。",
        "expected_direction": "升高可表示 Cu 相对 Zn 增强，但机制不唯一。",
        "risk": "很高：Zn 在 QC 中全段自相关较低，建议只作为探索项。",
        "references": "R13; R14",
    },
    {
        "ratio": "Ba/Al",
        "proxy_group": "生产力/非陆源 Ba",
        "role": "SI，需排除陆源和成岩",
        "environmental_meaning": "可能的非陆源 Ba 或古生产力信号。",
        "expected_direction": "升高可表示 Ba 相相对硅铝碎屑增强；需排除重晶石保存和成岩影响。",
        "risk": "高：Ba 有低 counts/零值风险，且保存受硫酸盐还原和成岩控制。",
        "references": "R15; R16",
    },
    {
        "ratio": "Ba/Ti",
        "proxy_group": "生产力/非陆源 Ba",
        "role": "SI，需排除陆源和成岩",
        "environmental_meaning": "Ba 相对 Ti-bearing 陆源端元增强，可作为 Ba/Al 的敏感性。",
        "expected_direction": "升高可支持非陆源 Ba 增强，但也可能受 Ti 下降或粒度影响。",
        "risk": "高：与 Ba/Al 同样有 Ba 保存和低 counts 风险。",
        "references": "R15; R16",
    },
    {
        "ratio": "S/Fe",
        "proxy_group": "硫化/黄铁矿化",
        "role": "SI，不能单独代表底水缺氧",
        "environmental_meaning": "黄铁矿化、硫化或还原成岩诊断。",
        "expected_direction": "升高可表示 S 相对 Fe 增强，可能与硫化作用/黄铁矿形成有关。",
        "risk": "很高：S counts 全段有零值风险，S/Fe 只能作为诊断，不能单独代表底水缺氧。",
        "references": "R17",
    },
]


def parse_ratio(ratio: str) -> tuple[str, str]:
    parts = ratio.split("/")
    if len(parts) != 2 or not all(parts):
        raise ValueError(f"Bad ratio definition: {ratio}")
    return parts[0], parts[1]


def safe_ln_ratio(numerator: pd.Series, denominator: pd.Series) -> pd.Series:
    num = pd.to_numeric(numerator, errors="coerce")
    den = pd.to_numeric(denominator, errors="coerce")
    out = pd.Series(np.nan, index=num.index, dtype=float)
    ok = np.isfinite(num) & np.isfinite(den) & (num > 0) & (den > 0)
    out.loc[ok] = np.log(num.loc[ok] / den.loc[ok])
    return out


def robust_z(values: pd.Series) -> pd.Series:
    x = pd.to_numeric(values, errors="coerce").astype(float)
    center = np.nanmedian(x)
    mad = np.nanmedian(np.abs(x - center)) * 1.4826
    scale = mad if np.isfinite(mad) and mad > 0 else np.nanstd(x)
    if not np.isfinite(scale) or scale == 0:
        return pd.Series(np.nan, index=x.index, dtype=float)
    return (x - center) / scale


def rolling_median(values: pd.Series) -> pd.Series:
    k = max(3, int(round(SMOOTH_WINDOW_M / BIN_WIDTH_M)))
    if k % 2 == 0:
        k += 1
    return values.rolling(window=k, center=True, min_periods=max(3, k // 2 + 1)).median()


def window_median(depth: np.ndarray, value: np.ndarray, lo: float, hi: float) -> float:
    mask = (depth >= lo) & (depth <= hi) & np.isfinite(value)
    if mask.sum() < 3:
        return math.nan
    return float(np.nanmedian(value[mask]))


def percent_rank(values: np.ndarray, target: float) -> float:
    finite = values[np.isfinite(values)]
    if len(finite) <= 1 or not np.isfinite(target):
        return math.nan
    return float(np.sum(finite < target) / (len(finite) - 1) * 100.0)


def build_ratio_evidence(xrf: pd.DataFrame, ratio: str) -> dict[str, float | str]:
    numerator, denominator = parse_ratio(ratio)
    missing_elements = [element for element in (numerator, denominator) if element not in xrf.columns]
    if missing_elements:
        return {
            "data_status_class": "missing_elements",
            "QMG_data_status": f"数据表缺少元素：{', '.join(missing_elements)}；暂不能计算。",
        }

    work = xrf[["Depth", numerator, denominator]].copy()
    work["Depth"] = pd.to_numeric(work["Depth"], errors="coerce")
    work = work.dropna(subset=["Depth"])
    work = work[(work["Depth"] >= SCREEN_LO_M) & (work["Depth"] <= SCREEN_HI_M)].copy()
    work["ln_ratio"] = safe_ln_ratio(work[numerator], work[denominator])
    raw_missing_pct = float((~np.isfinite(work["ln_ratio"])).mean() * 100.0) if len(work) else math.nan
    work["Depth_bin"] = np.round(work["Depth"] / BIN_WIDTH_M) * BIN_WIDTH_M

    binned = (
        work.groupby("Depth_bin", as_index=False)
        .agg(ln_ratio=("ln_ratio", lambda x: float(np.nanmedian(x)) if np.isfinite(x).any() else math.nan))
        .rename(columns={"Depth_bin": "Depth"})
        .sort_values("Depth")
    )
    binned["z"] = robust_z(binned["ln_ratio"])
    binned["z_smooth"] = rolling_median(binned["z"])

    depth = binned["Depth"].to_numpy(dtype=float)
    z_smooth = binned["z_smooth"].to_numpy(dtype=float)
    centers = np.arange(SCREEN_LO_M + 1.5, SCREEN_HI_M - 1.5 + BIN_WIDTH_M / 2.0, BIN_WIDTH_M)
    jump_rows = []
    for center in centers:
        pre = window_median(depth, z_smooth, center + JUMP_PRE[0], center + JUMP_PRE[1])
        post = window_median(depth, z_smooth, center + JUMP_POST[0], center + JUMP_POST[1])
        jump = post - pre if np.isfinite(pre) and np.isfinite(post) else math.nan
        jump_rows.append((center, jump, abs(jump) if np.isfinite(jump) else math.nan))

    jump_df = pd.DataFrame(jump_rows, columns=["center_depth_m", "jump", "abs_jump"])
    i_cie = int((jump_df["center_depth_m"] - CIE_CENTER_M).abs().idxmin()) if not jump_df.empty else -1
    cie_jump = float(jump_df.loc[i_cie, "jump"]) if i_cie >= 0 else math.nan
    cie_abs_jump = abs(cie_jump) if np.isfinite(cie_jump) else math.nan
    cie_percentile = percent_rank(jump_df["abs_jump"].to_numpy(dtype=float), cie_abs_jump)
    finite_abs = jump_df["abs_jump"].replace([np.inf, -np.inf], np.nan).dropna()
    if np.isfinite(cie_abs_jump) and len(finite_abs):
        cie_rank = int((finite_abs > cie_abs_jump).sum() + 1)
    else:
        cie_rank = math.nan

    pre_raw = window_median(depth, binned["ln_ratio"].to_numpy(dtype=float), 70.5, 71.5)
    post_raw = window_median(depth, binned["ln_ratio"].to_numpy(dtype=float), 72.5, 73.5)
    raw_delta = post_raw - pre_raw if np.isfinite(pre_raw) and np.isfinite(post_raw) else math.nan
    petm_mask = (depth >= PETM_LO_M) & (depth <= PETM_HI_M)
    petm_values = binned.loc[petm_mask, "ln_ratio"].replace([np.inf, -np.inf], np.nan).dropna()
    petm_range = float(petm_values.max() - petm_values.min()) if len(petm_values) else math.nan

    if np.isfinite(cie_percentile) and cie_percentile >= 95:
        strength = "强"
    elif np.isfinite(cie_percentile) and cie_percentile >= 85:
        strength = "中等"
    elif np.isfinite(cie_percentile):
        strength = "弱/背景型"
    else:
        strength = "不可评估"

    status = (
        f"QMG 5 cm 数据：72 m 平滑 z-jump = {cie_jump:.2f}，"
        f"全深度 percentile = {cie_percentile:.1f}，rank = {cie_rank}，"
        f"PETM ln-range = {petm_range:.2f}，raw missing = {raw_missing_pct:.1f}%；"
        f"数据表现为{strength}。"
    )
    if abs(raw_delta) > 0:
        status += f" 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = {raw_delta:.2f}。"

    return {
        "data_status_class": strength,
        "QMG_data_status": status,
        "cie_jump_z": cie_jump,
        "cie_abs_jump_z": cie_abs_jump,
        "cie_percentile": cie_percentile,
        "cie_rank": cie_rank,
        "petm_ln_range": petm_range,
        "raw_missing_pct": raw_missing_pct,
        "pre_70_5_71_5_ln": pre_raw,
        "post_72_5_73_5_ln": post_raw,
        "delta_post_minus_pre_ln": raw_delta,
    }


def reference_details(refs: str) -> str:
    library = {row["reference_id"]: row for row in REFERENCE_LIBRARY}
    parts = []
    for ref in [x.strip() for x in refs.split(";") if x.strip()]:
        item = library.get(ref)
        if item:
            parts.append(f"{ref}: {item['citation']}")
        else:
            parts.append(ref)
    return "; ".join(parts)


def make_discussion_sentence(row: pd.Series) -> str:
    ratio = row["ratio"]
    refs = row["references"]
    role = row["role"]
    status = row["data_status_class"]
    if row["proxy_group"] == "Cu-微量金属诊断":
        return (
            f"{ratio} 在本文中作为“{role}”使用；Cu 组指标只有在 Cu/Ca、Cu/Sr 与 Cu/Al、Cu/Ti、Cu/Fe "
            f"共同显示同步富集时，才适合讨论 Cu 的独立有机质通量或还原保存意义（{refs}）。"
            f"本岩心该指标的数据等级为：{status}。"
        )
    if row["proxy_group"] in {"氧化还原/成岩", "硫化/黄铁矿化"}:
        paired = {
            "Mn/Fe": "V/Cr、S/Fe",
            "V/Cr": "Mn/Fe、S/Fe",
            "S/Fe": "Mn/Fe、V/Cr",
        }.get(ratio, "Mn/Fe、V/Cr、S/Fe")
        return (
            f"{ratio} 可用于讨论氧化还原或成岩响应，但不能单独代表底水缺氧；"
            f"本文将其与碳酸盐-陆源 ratios 以及 {paired} 等诊断指标交叉验证（{refs}）。"
            f"本岩心该指标的数据等级为：{status}。"
        )
    if row["proxy_group"] == "盐度/水体开放性":
        return (
            f"{ratio} 可作为盐度/水体开放性候选指标，但在浅海碳酸盐体系中必须排除碳酸盐 Sr、Ba 相、粒度和成岩影响（{refs}）。"
            f"本岩心该指标的数据等级为：{status}。"
        )
    meaning = str(row["environmental_meaning"]).rstrip("。；;")
    return f"{ratio} 用于约束：{meaning}；解释时采用 log-ratio 框架并结合本岩心 72 m 响应（{refs}）。本岩心该指标的数据等级为：{status}。"


def markdown_table(df: pd.DataFrame, columns: list[str]) -> str:
    view = df[columns].copy()
    view = view.fillna("")
    header = "| " + " | ".join(columns) + " |"
    sep = "| " + " | ".join(["---"] * len(columns)) + " |"
    rows = []
    for _, row in view.iterrows():
        values = [str(row[col]).replace("\n", " ").replace("|", "/") for col in columns]
        rows.append("| " + " | ".join(values) + " |")
    return "\n".join([header, sep, *rows])


def cu_summary(matrix: pd.DataFrame) -> str:
    cu = matrix[matrix["proxy_group"] == "Cu-微量金属诊断"].set_index("ratio")
    required = ["Cu/Ca", "Cu/Sr", "Cu/Fe", "Cu/Ti", "Cu/Al"]
    if not all(ratio in cu.index for ratio in required):
        return "Cu 诊断：缺少部分 Cu ratio，暂不能判断 Cu 是否独立富集。"
    direction = {ratio: float(cu.loc[ratio, "cie_jump_z"]) for ratio in required}
    positive_major = direction["Cu/Ca"] > 0 and direction["Cu/Sr"] > 0
    independent = direction["Cu/Fe"] > 0 and direction["Cu/Ti"] > 0 and direction["Cu/Al"] > 0
    if positive_major and independent:
        verdict = "Cu/Ca、Cu/Sr 与陆源/Fe 归一化 Cu 指标同步增强，可讨论 Cu 的独立富集，但仍需保持诊断性表述。"
    elif positive_major:
        verdict = "Cu/Ca、Cu/Sr 增强，但 Cu/Fe、Cu/Ti、Cu/Al 不完全同步；更稳妥的写法是 Cu 相对碳酸盐/Sr 增强，独立有机质或还原保存意义需保留条件句。"
    else:
        verdict = "Cu/Ca、Cu/Sr 未形成一致增强，不建议讨论 Cu 的独立富集。"
    metrics = "; ".join(f"{ratio} z-jump={direction[ratio]:.2f}" for ratio in required)
    return f"Cu 诊断：{metrics}。{verdict}"


def write_report(matrix: pd.DataFrame, references: pd.DataFrame, out_path: Path) -> None:
    columns = ["ratio", "proxy_group", "role", "QMG_data_status", "risk", "references"]
    refs_table = references[["reference_id", "citation", "topic", "url"]]
    lines = [
        "# XRF Ratio Proxy 与参考文献溯源矩阵",
        "",
        "解释框架：Qimugen PETM 浅海碳酸盐-陆源碎屑混合体系。",
        "",
        "计算说明：ratio 均按 `ln(元素1/元素2)` 计算；XRF counts 不直接作为浓度解释。"
        " 数据证据来自 QC 后 XRF 表，按 5 cm bin 中位数、robust z-score 和 0.25 m rolling median 计算；"
        "72 m 响应使用 `median(z+0.5 到 z+1.5 m) - median(z-1.5 到 z-0.5 m)`。",
        "",
        "## Proxy Matrix",
        "",
        markdown_table(matrix, columns),
        "",
        "## Discussion 组织建议",
        "",
        "1. 先写碳酸盐-陆源稀释：`Ti/Ca`, `Fe/Ca`, `K/Ca` 与 `Ca/Ti`, `Ca/Fe` 的反向关系；`Ti/Al` 作为敏感性。",
        "2. 再写粒度/物源校验：`K/Ti`, `Si/Ti`, `Zr/Rb`, `Zr/Ti` 用于排查主信号是否由粒度或重矿物端元造成。",
        "3. 最后写盐度、氧化还原和微量金属诊断：`Sr/Ba`, `Ba/Sr`, `Mn/Fe`, `V/Cr`, `S/Fe`, `Ba/Al`, `Ba/Ti` 和 Cu ratios 只在交叉验证后给出机制解释。",
        "",
        cu_summary(matrix),
        "",
        "## 可直接改写的句子",
        "",
    ]
    for _, row in matrix.iterrows():
        lines.append(f"- **{row['ratio']}**：{row['discussion_sentence']}")
    lines.extend(
        [
            "",
            "## Reference Library",
            "",
            markdown_table(refs_table, ["reference_id", "citation", "topic", "url"]),
            "",
        ]
    )
    out_path.write_text("\n".join(lines), encoding="utf-8")


def build_matrix(xrf_path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    if not xrf_path.exists():
        raise FileNotFoundError(xrf_path)
    xrf = pd.read_csv(xrf_path)
    if "Depth" not in xrf.columns:
        raise ValueError("XRF table must include a Depth column.")

    rows = []
    for spec in PROXY_ROWS:
        evidence = build_ratio_evidence(xrf, spec["ratio"])
        row = {**spec, **evidence}
        row["reference_details"] = reference_details(spec["references"])
        rows.append(row)

    matrix = pd.DataFrame(rows)
    matrix["discussion_sentence"] = matrix.apply(make_discussion_sentence, axis=1)
    ordered_columns = [
        "ratio",
        "proxy_group",
        "environmental_meaning",
        "expected_direction",
        "QMG_data_status",
        "risk",
        "discussion_sentence",
        "references",
        "reference_details",
        "role",
        "data_status_class",
        "cie_jump_z",
        "cie_abs_jump_z",
        "cie_percentile",
        "cie_rank",
        "petm_ln_range",
        "raw_missing_pct",
        "pre_70_5_71_5_ln",
        "post_72_5_73_5_ln",
        "delta_post_minus_pre_ln",
    ]
    matrix = matrix[[col for col in ordered_columns if col in matrix.columns]]
    references = pd.DataFrame(REFERENCE_LIBRARY)
    return matrix, references


def main() -> None:
    parser = argparse.ArgumentParser(description="Build Chinese XRF ratio proxy reference matrix with QMG data evidence.")
    parser.add_argument("--xrf", type=Path, default=DEFAULT_XRF, help="QC-filtered XRF table with Depth and element columns.")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR, help="Output directory.")
    args = parser.parse_args()

    matrix, references = build_matrix(args.xrf)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    matrix_path = args.out_dir / "proxy_reference_matrix.csv"
    references_path = args.out_dir / "proxy_reference_library.csv"
    report_path = args.out_dir / "proxy_reference_matrix.md"

    matrix.to_csv(matrix_path, index=False)
    references.to_csv(references_path, index=False)
    write_report(matrix, references, report_path)

    print(f"Wrote {matrix_path}")
    print(f"Wrote {references_path}")
    print(f"Wrote {report_path}")


if __name__ == "__main__":
    main()
