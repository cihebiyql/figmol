"""Deterministic Chinese/English Natural Language -> Validated SpecPatch translator (100% offline)."""

from __future__ import annotations

import re
from typing import Any

from figmol.spec.models import FigureSpec, SpecPatch


def parse_natural_language_command(text: str, current: FigureSpec) -> tuple[SpecPatch, str | None, str]:
    """Translate spoken Chinese/English researcher commands into a validated SpecPatch.

    Returns (patch, optional_template_id_to_apply, human_explanation).
    """
    raw = text.strip()
    low = raw.lower()
    updates: dict[str, Any] = {}
    notes: list[str] = []
    template_to_apply: str | None = None

    # 1. Template switches (word-boundary anchored so "Met24"/"T123" NEVER trigger template switches!)
    def _has_tpl(code: str) -> bool:
        return bool(re.search(rf"(?<![a-z0-9]){code}(?![a-z0-9])", low))

    if _has_tpl("t1") or any(k in low for k in ("双联", "放大框", "overview", "inset", "总览")):
        template_to_apply = "T1_overview_inset"
        notes.append("切换至 T1 总览+界面放大双联母版")
    elif _has_tpl("t2") or any(k in low for k in ("2d", "二维", "平面互作", "ligplot", "jmc")):
        template_to_apply = "T2_pocket_2d_split"
        notes.append("切换至 T2 3D+2D 矢量互作双拼母版")
    elif _has_tpl("t3") or any(k in low for k in ("表面性质", "静电母版", "疏水母版")):
        template_to_apply = "T3_surface_physicochem"
        notes.append("切换至 T3 表面物化性质映射母版")
    elif _has_tpl("t4") or any(k in low for k in ("叠合", "阻断", "superpos", "表位对比")):
        template_to_apply = "T4_epitope_superposition"
        notes.append("切换至 T4 表位叠合与空间阻断母版")
    elif _has_tpl("t5") or any(k in low for k in ("plddt", "pae", "置信度", "alphafold", "boltz")):
        template_to_apply = "T5_ai_confidence_pae"
        notes.append("切换至 T5 AI 折叠置信度 (pLDDT + PAE) 母版")
    elif _has_tpl("t6") or any(k in low for k in ("环肽", "闭环", "imhb", "分子内氢键", "修饰特写")):
        template_to_apply = "T6_cyclic_modification"
        notes.append("切换至 T6 环肽闭环与化学修饰母版")
    elif _has_tpl("t7") or any(k in low for k in ("goodsell", "插画", "手绘", "封面", "illustrative")):
        template_to_apply = "T7_goodsell_illustrative"
        notes.append("切换至 T7 Goodsell 期刊插画母版")
    elif _has_tpl("t8") or any(k in low for k in ("单栏", "single col", "极简口袋")):
        template_to_apply = "T8_pocket_single_col"
        notes.append("切换至 T8 85mm 单栏口袋特写母版")

    # 2. Palette overrides
    if any(k in low for k in ("色盲", "okabe", "colorblind")):
        updates["palette"] = "okabe_ito_safe"
        notes.append("配色切换为 Okabe-Ito 色盲友好学术色板")
    elif "jmc" in low:
        updates["palette"] = "jmc_editorial"
        notes.append("配色切换为 J. Med. Chem. 期刊色板")
    elif any(k in low for k in ("nature", "自然")):
        updates["palette"] = "nature_clean"
        notes.append("配色切换为 Nature Clean 学术色板")

    # 3. Surface / transparency / representation
    layers: dict[str, Any] = {}
    if any(k in low for k in ("高斯表面", "gaussian surface", "平滑表面")):
        layers["surface_type"] = "gaussian"
        notes.append("表面模式切换为平滑高斯表面 (Gaussian)")
    elif any(k in low for k in ("分子表面", "molecular surface")):
        layers["surface_type"] = "molecular"
        notes.append("表面模式切换为精细分子表面 (Molecular)")
    if any(k in low for k in ("结合表位表面", "表位表面", "界面表面", "结合足迹", "footprint", "epitope surface")):
        layers["receptor_repr"] = "surface_interface"
        layers["receptor_surface_opacity"] = 0.95
        notes.append("受体表面切换为结合表位足迹 (ΔSASA 埋藏热区) 着色")
    elif any(k in low for k in ("b 因子", "b因子", "bfactor", "b-factor", "柔性表面", "置信度表面")):
        layers["receptor_repr"] = "surface_bfactor"
        layers["receptor_surface_opacity"] = 0.95
        notes.append("受体表面按 B 因子 / pLDDT 柔性-置信度着色")
    elif any(k in low for k in ("疏水", "hydrophob")):
        layers["receptor_repr"] = "surface_hydrophobicity"
        layers["receptor_surface_opacity"] = 0.90
        notes.append("受体表面按 Kyte-Doolittle 疏水性着色")
    elif any(k in low for k in ("静电", "esp", "电荷表面")):
        layers["receptor_repr"] = "surface_esp"
        layers["receptor_surface_opacity"] = 0.90
        notes.append("受体表面按红白蓝静电电荷着色")
    elif any(k in low for k in ("实心表面", "纯表面", "solid surface")):
        layers["receptor_repr"] = "surface"
        layers["receptor_surface_opacity"] = 0.92
        notes.append("受体切换为实心分子表面")
    elif any(k in low for k in ("隐藏表面", "不要表面", "关表面", "hide surface", "纯卡通", "只看卡通")):
        layers["receptor_repr"] = "cartoon"
        layers["receptor_surface_opacity"] = 0.0
        notes.append("隐藏受体表面，保留干净 Cartoon")
    elif any(k in low for k in ("半透明", "transparent surface", "淡灰表面", "透明表面")):
        layers["receptor_repr"] = "cartoon_surface"
        m_op = re.search(r"(?:透明度|opacity)\s*[:=]?\s*(0?\.\d+|\d+%)", low)
        op = 0.24
        if m_op:
            s = m_op.group(1)
            op = float(s.rstrip("%")) / 100.0 if "%" in s else float(s)
        layers["receptor_surface_opacity"] = max(0.05, min(0.95, op))
        notes.append(f"受体开启半透明表面 (opacity={layers['receptor_surface_opacity']:.2f})")

    if any(k in low for k in ("隐藏水", "去掉水", "hide water", "无水")):
        layers["show_waters"] = False
        notes.append("隐藏结晶水分子")
    elif any(k in low for k in ("显示水", "保留水", "催化水", "show water")):
        layers["show_waters"] = True
        notes.append("显示桥联水分子")

    # Color requests for receptor / partner
    color_map = {
        "珊瑚红": "#E11D48", "绯红": "#E11D48", "红": "#DC2626", "蓝": "#2563EB",
        "天蓝": "#0284C7", "青": "#0D9488", "绿": "#059669", "金": "#D97706",
        "橙": "#EA580C", "紫": "#7C3AED", "浅灰": "#CBD5E1", "淡灰": "#CBD5E1", "灰": "#94A3B8",
    }
    if any(k in low for k in ("多肽", "配体", "环肽", "partner", "ligand")):
        for cname, chex in color_map.items():
            if cname in raw and cname not in ("浅灰", "淡灰", "灰"):
                layers["partner_color"] = chex
                notes.append(f"配体/多肽主色调整为 {cname} ({chex})")
                break
    if any(k in low for k in ("受体", "receptor")) and any(k in raw for k in ("浅灰", "淡灰", "灰白")):
        layers["receptor_color"] = "#CBD5E1"
        notes.append("受体主色调整为淡灰 (#CBD5E1)")

    # Residue highlight extraction e.g. "高亮 B:26", "高亮 H:100A", "高亮 A:10-20"
    hl_matches = re.findall(r"\b([A-Za-z0-9]{1,3})\s*[:：]\s*(-?\d+[A-Za-z]?(?:-\d+[A-Za-z]?)?)\b", raw)
    if hl_matches:
        hl = [f"{ch.upper()}:{num}" for ch, num in hl_matches]
        layers["highlight_residues"] = hl
        notes.append(f"高亮指定残基: {', '.join(hl)}")

    if layers:
        updates["layers"] = layers

    # 4. Interactions & cutoffs
    inter: dict[str, Any] = {}
    m_cut = re.search(r"(\d+(?:\.\d+)?)\s*(?:å|a\b|埃)", low)
    if m_cut:
        val = float(m_cut.group(1))
        if 2.2 <= val <= 5.5:
            inter["hbond_cutoff"] = min(4.5, val)
            notes.append(f"氢键截断阈值更新为 {inter['hbond_cutoff']:.1f} Å")
    if any(k in low for k in ("只要氢键", "仅氢键", "only hbond")):
        inter["show_types_3d"] = ["HBond"]
        notes.append("3D 仅展示氢键")
    elif any(k in low for k in ("氢键和盐桥", "盐桥", "salt bridge")):
        inter["show_types_3d"] = ["HBond", "SaltBridge", "CovalentBridge"]
        notes.append("3D 高亮氢键与盐桥")
    if any(k in low for k in ("imhb", "分子内氢键")):
        inter["show_imhb"] = True
        notes.append("开启环肽分子内氢键 (IMHB) 展示")
    if inter:
        updates["interactions"] = inter

    # 5. Postprocessing & Outline & Background
    post: dict[str, Any] = {}
    if any(k in low for k in ("纯白", "白底", "bg white", "背景白")):
        post["background"] = "#FFFFFF"
        notes.append("背景设为纯白 (#FFFFFF)")
    elif any(k in low for k in ("暗色", "黑底", "bg black", "dark")):
        post["background"] = "#0F172A"
        notes.append("背景设为深邃暗夜 (#0F172A)")
    if any(k in low for k in ("轮廓", "描边", "outline")):
        post["outline_enabled"] = True
        post["outline_scale"] = 1.25
        notes.append("强化 Goodsell 墨线轮廓描边")
    elif any(k in low for k in ("关轮廓", "无描边", "no outline")):
        post["outline_enabled"] = False
        notes.append("关闭轮廓描边")
    if any(k in low for k in ("正交", "orthographic", "ortho")):
        post["camera_mode"] = "orthographic"
        notes.append("相机切换为正交投影 (Orthographic)")
    elif any(k in low for k in ("透视", "perspective")):
        post["camera_mode"] = "perspective"
        notes.append("相机切换为透视投影 (Perspective)")
    m_slab = re.search(r"(?:切面|slab|clip)\s*[:=]?\s*(\d+)", low)
    if m_slab:
        post["clip_near"] = max(0.0, min(80.0, float(m_slab.group(1))))
        notes.append(f"前景切面深度设为 {post['clip_near']:.0f}%")
    if post:
        updates["postprocessing"] = post

    # 6. Annotations & Numbering
    ann: dict[str, Any] = {}
    if any(k in low for k in ("隐藏标签", "关标签", "不要标签", "hide label")):
        ann["show_residue_labels"] = False
        notes.append("隐藏 3D 残基标签")
    elif any(k in low for k in ("显示标签", "标出残基", "show label")):
        ann["show_residue_labels"] = True
        notes.append("显示防重叠矢量残基标签")
    if any(k in low for k in ("隐藏键长", "不要距离", "hide distance")):
        ann["show_distance_badges"] = False
        notes.append("隐藏键长数字")
    elif any(k in low for k in ("标出键长", "显示距离", "键长")):
        ann["show_distance_badges"] = True
        notes.append("显示键长距离标注")
    if ann:
        updates["annotations"] = ann

    if "label_seq" in low or "连续编号" in raw:
        updates["numbering"] = "label"
        notes.append("切换为 label_seq_id (AF3/Boltz 连续编号)")
    elif "auth_seq" in low or "论文编号" in raw or "作者编号" in raw:
        updates["numbering"] = "auth"
        notes.append("切换为 auth_seq_id (论文作者编号)")

    # 7. Export DPI / column width
    layout: dict[str, Any] = {}
    if "600" in low and "dpi" in low:
        layout["dpi"] = 600
        notes.append("导出分辨率设为 600 DPI 顶刊印刷级")
    elif "300" in low and "dpi" in low:
        layout["dpi"] = 300
        notes.append("导出分辨率设为 300 DPI")
    if "单栏" in raw or "85mm" in low or "85 mm" in low:
        layout["width_mm"] = 85.0
        layout["height_mm"] = 72.0
        layout["journal_preset"] = "nature_single"
        notes.append("画幅设为 Nature 单栏 85 mm")
    elif "双栏" in raw or "175mm" in low or "175 mm" in low:
        layout["width_mm"] = 175.0
        layout["height_mm"] = 96.0
        layout["journal_preset"] = "nature_double"
        notes.append("画幅设为 Nature/JMC 双栏 175 mm")
    if layout:
        updates["layout"] = layout

    explanation = (
        "；".join(notes)
        if notes
        else "未识别出具体操作关键词（可尝试：'切换为 T2' / '结合表位表面' / '疏水表面' / '暗色背景' / '隐藏水分子' / '高亮 A:769' / '600 DPI'）"
    )
    return SpecPatch(reason=f"NL: {raw[:48]}", updates=updates), template_to_apply, explanation
