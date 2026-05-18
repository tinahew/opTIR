"""Internationalization / localization for OpTIR GUI.

Supports English (en) and Simplified Chinese (zh).
All UI strings go through tr() so the language can be switched at runtime.
"""

from __future__ import annotations

# fmt: off
_TRANSLATIONS: dict[str, dict[str, str]] = {
    "en": {
        # Window / menu
        "window_title": "OpTIR-Py — Translation Initiation Region Optimizer",
        "menu_file": "&File",
        "menu_help": "&Help",
        "action_export_csv": "Export CSV...",
        "action_export_fasta": "Export FASTA...",
        "action_quit": "Quit",
        "action_about": "About OpTIR-Py",
        "action_lang_en": "English",
        "action_lang_zh": "中文",
        "menu_language": "&Language",

        # Input group
        "group_input": "Input Parameters",
        "label_sequence": "Protein Sequence (first 12 AA):",
        "placeholder_sequence": "e.g., MVRSSSRTPSDK",
        "tooltip_sequence": "Enter exactly 12 amino acids, starting with M",
        "btn_load_fasta": "Load FASTA",
        "tooltip_load_fasta": "Load sequence from a FASTA file",
        "label_vector": "Vector:",
        "label_custom_upstream": "Custom Upstream (35 nt):",
        "placeholder_custom_upstream": "Required when vector is Custom",

        # Parameters
        "label_threshold": "ΔG Threshold (kcal/mol):",
        "checkbox_rare": "Allow rare codons if needed",
        "label_top_n": "Top N:",
        "label_workers": "Workers:",
        "workers_auto": "auto",

        # Buttons
        "btn_start": "▶  Start Computation",
        "btn_cancel": "■  Cancel",
        "btn_export_csv": "💾  Export CSV",
        "btn_export_fasta": "📄  Export FASTA",

        # Progress
        "status_ready": "Ready. Enter sequence and click Start.",
        "progress_computing": "Computing...",
        "progress_rerunning": "Re-running with rare codons...",
        "progress_completed": "Completed in {elapsed:.1f}s",
        "progress_eta": "{done:,} / {total:,}  |  ETA: {eta}",
        "status_computing": "Computing... {done:,}/{total:,} sequences evaluated",
        "status_rerunning": "No candidates found with preferred codons. Trying with rare codons...",
        "status_found": "Found {count} candidates in {elapsed:.1f}s{extra}",
        "status_rare_suffix": " (⚠ Rare codons enabled)",
        "status_cancel": "Cancelling...",
        "status_cancelled": "Computation cancelled.",

        # Results table
        "col_rank": "#",
        "col_dg": "ΔG (kcal/mol)",
        "col_rare": "Rare?",
        "col_rare_pos": "Rare Positions",
        "col_dna": "DNA Sequence",
        "col_rna": "RNA Sequence",

        # Validation
        "err_length": "Sequence must be exactly 12 amino acids",
        "err_start_m": "Sequence must start with M",
        "err_invalid_aa": "Invalid amino acid(s): {invalid}",
        "err_fasta_short": "FASTA sequence is only {length} residues (need 12)",

        # Dialog titles
        "dlg_title_export_csv": "Export CSV",
        "dlg_title_export_fasta": "Export FASTA",
        "dlg_title_open_fasta": "Open FASTA File",
        "dlg_title_about": "About OpTIR-Py",
        "dlg_title_error": "Computation Error",
        "dlg_title_fasta_err": "FASTA Error",
        "dlg_title_export_err": "Export Error",
        "dlg_title_detail": "Candidate #{rank} — ΔG = {dg:.2f}",

        # About text
        "about_text": (
            "<h3>OpTIR-Py v{version}</h3>"
            "<p>Translation Initiation Region optimizer for <i>E. coli</i> protein expression.</p>"
            '<p>Based on: Yin et al. (2014) BBRC 455: 198-204.<br>'
            '"<i>An alternative method of enhancing the expression level '
            'of heterologous proteins in Escherichia coli</i>"</p>'
            "<p>Folding backend: {backend}</p>"
            "<p>For research use only. Wet-lab validation required.</p>"
        ),

        # Detail dialog content (used in detail text or structure view)
        "detail_rank": "Rank #{rank}",
        "detail_dg": "ΔG: {dg:.2f} kcal/mol",
        "detail_rare": "Used rare codons: {yes_no}",
        "detail_rare_pos": "Rare codon positions: {positions}",
        "detail_full_tir_rna": "Full TIR RNA (71 nt)",
        "detail_coding_region": "Coding region (36 nt)",
        "detail_full_tir_dna": "Full TIR DNA (71 nt)",
        "detail_structure": "Secondary structure",
        "yes": "Yes",
        "no": "No",

        # Structure view
        "structure_title": "Secondary Structure",
        "structure_hint": "Click a result row to view its 2-D RNA structure.",
        "structure_dg_label": "ΔG = {dg:.2f} kcal/mol",
        "structure_backend_na": "Structure drawing requires ViennaRNA.",
    },
    "zh": {
        # Window / menu
        "window_title": "OpTIR-Py — 翻译起始区优化器",
        "menu_file": "文件(&F)",
        "menu_help": "帮助(&H)",
        "action_export_csv": "导出 CSV...",
        "action_export_fasta": "导出 FASTA...",
        "action_quit": "退出",
        "action_about": "关于 OpTIR-Py",
        "action_lang_en": "English",
        "action_lang_zh": "中文",
        "menu_language": "语言(&L)",

        # Input group
        "group_input": "输入参数",
        "label_sequence": "蛋白序列（前 12 个氨基酸）:",
        "placeholder_sequence": "例如：MVRSSSRTPSDK",
        "tooltip_sequence": "输入恰好 12 个氨基酸，以 M 开头",
        "btn_load_fasta": "加载 FASTA",
        "tooltip_load_fasta": "从 FASTA 文件加载序列",
        "label_vector": "载体:",
        "label_custom_upstream": "自定义上游 (35 nt):",
        "placeholder_custom_upstream": "选择 Custom 载体时必填",

        # Parameters
        "label_threshold": "ΔG 阈值 (kcal/mol):",
        "checkbox_rare": "必要时允许稀有密码子",
        "label_top_n": "保留前 N 个:",
        "label_workers": "工作进程:",
        "workers_auto": "自动",

        # Buttons
        "btn_start": "▶  开始计算",
        "btn_cancel": "■  取消",
        "btn_export_csv": "💾  导出 CSV",
        "btn_export_fasta": "📄  导出 FASTA",

        # Progress
        "status_ready": "就绪。输入序列并点击开始。",
        "progress_computing": "计算中...",
        "progress_rerunning": "使用稀有密码子重新计算...",
        "progress_completed": "{elapsed:.1f} 秒内完成",
        "progress_eta": "{done:,} / {total:,}  |  预计剩余: {eta}",
        "status_computing": "计算中... 已评估 {done:,}/{total:,} 条序列",
        "status_rerunning": "偏好密码子未找到候选。尝试使用稀有密码子...",
        "status_found": "{elapsed:.1f} 秒内找到 {count} 个候选{extra}",
        "status_rare_suffix": " (⚠ 已启用稀有密码子)",
        "status_cancel": "取消中...",
        "status_cancelled": "计算已取消。",

        # Results table
        "col_rank": "排名",
        "col_dg": "ΔG (kcal/mol)",
        "col_rare": "稀有密码子?",
        "col_rare_pos": "稀有位置",
        "col_dna": "DNA 序列",
        "col_rna": "RNA 序列",

        # Validation
        "err_length": "序列必须为恰好 12 个氨基酸",
        "err_start_m": "序列必须以 M 开头",
        "err_invalid_aa": "非法氨基酸: {invalid}",
        "err_fasta_short": "FASTA 序列仅 {length} 个残基（需要 12）",

        # Dialog titles
        "dlg_title_export_csv": "导出 CSV",
        "dlg_title_export_fasta": "导出 FASTA",
        "dlg_title_open_fasta": "打开 FASTA 文件",
        "dlg_title_about": "关于 OpTIR-Py",
        "dlg_title_error": "计算错误",
        "dlg_title_fasta_err": "FASTA 错误",
        "dlg_title_export_err": "导出错误",
        "dlg_title_detail": "候选 #{rank} — ΔG = {dg:.2f}",

        # About text
        "about_text": (
            "<h3>OpTIR-Py v{version}</h3>"
            "<p>大肠杆菌蛋白表达的翻译起始区（TIR）优化工具。</p>"
            '<p>基于: Yin et al. (2014) BBRC 455: 198-204.<br>'
            '"<i>An alternative method of enhancing the expression level '
            'of heterologous proteins in Escherichia coli</i>"</p>'
            "<p>折叠后端: {backend}</p>"
            "<p>仅供研究使用。需经湿实验验证。</p>"
        ),

        # Detail dialog content
        "detail_rank": "排名 #{rank}",
        "detail_dg": "ΔG: {dg:.2f} kcal/mol",
        "detail_rare": "使用稀有密码子: {yes_no}",
        "detail_rare_pos": "稀有密码子位置: {positions}",
        "detail_full_tir_rna": "完整 TIR RNA (71 nt)",
        "detail_coding_region": "编码区 (36 nt)",
        "detail_full_tir_dna": "完整 TIR DNA (71 nt)",
        "detail_structure": "二级结构",
        "yes": "是",
        "no": "否",

        # Structure view
        "structure_title": "二级结构",
        "structure_hint": "点击结果行以查看其二维 RNA 结构。",
        "structure_dg_label": "ΔG = {dg:.2f} kcal/mol",
        "structure_backend_na": "结构绘制需要 ViennaRNA 支持。",
    },
}
# fmt: on


_CURRENT_LANG: str = "en"


def set_language(lang: str) -> None:
    """Set the current GUI language.

    Args:
        lang: "en" or "zh".
    """
    global _CURRENT_LANG
    if lang in _TRANSLATIONS:
        _CURRENT_LANG = lang


def get_language() -> str:
    """Return the current language code."""
    return _CURRENT_LANG


def tr(key: str, **kwargs) -> str:
    """Translate a key into the current language.

    Args:
        key: Translation key.
        **kwargs: Format placeholders.

    Returns:
        The translated (and optionally formatted) string.
    """
    text = _TRANSLATIONS.get(_CURRENT_LANG, _TRANSLATIONS["en"]).get(
        key, _TRANSLATIONS["en"].get(key, key)
    )
    if kwargs:
        try:
            return text.format(**kwargs)
        except KeyError:
            return text
    return text
