from __future__ import annotations

from dataclasses import dataclass

from figure_style import COLORS


@dataclass(frozen=True)
class ProxyDef:
    key: str
    label: str
    changepoint_proxy: str
    smooth_col: str
    fig3_col: str
    color: str
    role: str


PRIMARY_PROXIES: tuple[ProxyDef, ...] = (
    ProxyDef("ti_ca", "Ti/Ca", "log10(Ti/Ca)", "z_Ti_Ca_smooth", "std_Ti_Ca_raw", COLORS["ti"], "primary"),
    ProxyDef("rb_sr", "Rb/Sr", "log10(Rb/Sr)", "z_Rb_Sr_smooth", "std_Rb_Sr_raw", COLORS["sr"], "primary"),
    ProxyDef("ca_sr", "Ca/Sr", "log10(Ca/Sr)", "z_Ca_Sr_smooth", "std_Ca_Sr_raw", COLORS["ca"], "primary"),
    ProxyDef("pc1", "PC1", "PC1 original", "z_PC1_smooth", "std_PC1_raw", COLORS["pc1"], "primary"),
)

SUPPORTING_PROXIES: tuple[ProxyDef, ...] = (
    ProxyDef("scan_ms", "Scan MS", "MS scan (z)", "z_MS_smooth", "std_MS_scan_raw", COLORS["ms"], "supporting"),
    ProxyDef("ca_fe", "Ca/Fe", "log10(Ca/Fe)", "z_Ca_Fe_smooth", "", COLORS["pos"], "sensitivity"),
    ProxyDef("k_ca", "K/Ca", "log10(K/Ca)", "z_K_Ca_smooth", "", "#7570b3", "sensitivity"),
)

PRIMARY_LABELS = [proxy.label for proxy in PRIMARY_PROXIES]
PRIMARY_CHANGEPOINT_NAMES = [proxy.changepoint_proxy for proxy in PRIMARY_PROXIES]
PRIMARY_SMOOTH_COLS = [proxy.smooth_col for proxy in PRIMARY_PROXIES]
PRIMARY_FIG3_COLS = [proxy.fig3_col for proxy in PRIMARY_PROXIES]
PRIMARY_LABEL_BY_CHANGEPOINT = {proxy.changepoint_proxy: proxy.label for proxy in PRIMARY_PROXIES}
PRIMARY_COLOR_BY_LABEL = {proxy.label: proxy.color for proxy in PRIMARY_PROXIES}
