"""Deterministic compiler: FigureSpec -> MolViewSpec (MVSJ), Paper Methods, and PyMOL/ChimeraX escape hatches."""

from __future__ import annotations

from datetime import UTC, datetime
from typing import Any

from figmol._version import MOLSTAR_VERSION, __version__
from figmol.science.interactions import InteractionReport
from figmol.science.structure import (
    HYDROPHOBICITY_KD,
    METALS,
    RESIDUE_CHARGE,
    CanonicalComplex,
)
from figmol.spec.models import PLDDT_BANDS, CameraPose, FigureSpec

CPK_HETEROATOMS: list[tuple[str, str]] = [
    ("N", "#2563EB"),
    ("O", "#DC2626"),
    ("S", "#CA8A04"),
    ("P", "#EA580C"),
    ("F", "#16A34A"),
    ("CL", "#16A34A"),
    ("BR", "#991B1B"),
    ("I", "#7E22CE"),
]


def _cpk_color_children(carbon_hex: str) -> list[dict[str, Any]]:
    nodes: list[dict[str, Any]] = [{"kind": "color", "params": {"color": carbon_hex}}]
    for el, hex_c in CPK_HETEROATOMS:
        nodes.append({"kind": "color", "params": {"color": hex_c, "selector": {"type_symbol": el}}})
    return nodes


def _plddt_color_nodes(cpx: CanonicalComplex, chains: list[str] | None = None) -> list[dict[str, Any]]:
    """Build exact 4-band AF3/Boltz-2 pLDDT color selector arrays (never inverted!)."""
    buckets: dict[str, list[dict[str, Any]]] = {color: [] for _, _, color, _ in PLDDT_BANDS}
    scale = 1.0 if cpx.plddt_scale_100 else 100.0
    for r in cpx.residues:
        if not r.is_polymer:
            continue
        if chains is not None and r.chain_auth not in chains:
            continue
        val = r.b_factor_mean * scale
        for lo, hi, color, _ in PLDDT_BANDS:
            if lo <= val < hi:
                buckets[color].append({"auth_asym_id": r.chain_auth, "auth_seq_id": r.auth_seq_id})
                break
    nodes: list[dict[str, Any]] = [{"kind": "color", "params": {"color": "#CBD5E1"}}]
    for _, _, color, _ in PLDDT_BANDS:
        sels = buckets[color]
        if sels:
            nodes.append({"kind": "color", "params": {"color": color, "selector": sels}})
    return nodes


def _physicochem_color_nodes(cpx: CanonicalComplex, chain: str, mode: str) -> list[dict[str, Any]]:
    """Color receptor surface by electrostatic formal charge (ESP proxy) or Kyte-Doolittle hydrophobicity."""
    buckets: dict[str, list[dict[str, Any]]] = {}
    for r in cpx.residues:
        if not r.is_polymer or r.chain_auth != chain:
            continue
        if mode == "surface_esp":
            q = RESIDUE_CHARGE.get(r.resname, 0.0)
            if q >= 0.9:
                col = "#2563EB"  # basic positive -> deep blue
            elif q > 0.1:
                col = "#93C5FD"  # weak positive (His) -> soft blue
            elif q <= -0.9:
                col = "#DC2626"  # acidic negative -> crimson red
            elif r.resname in {"ASN", "GLN", "SER", "THR", "TYR"}:
                col = "#F1F5F9"  # polar neutral -> clean porcelain
            else:
                col = "#F8FAFC"  # apolar neutral -> crisp white
        else:
            kd = HYDROPHOBICITY_KD.get(r.resname, 0.0)
            if kd >= 2.8:
                col = "#D97706"  # strongly hydrophobic -> warm amber-gold
            elif kd >= 1.5:
                col = "#FBBF24"  # moderately hydrophobic -> soft gold
            elif kd <= -3.0:
                col = "#0284C7"  # strongly hydrophilic -> sky blue
            elif kd <= -0.5:
                col = "#BAE6FD"  # mildly polar -> pale cyan
            else:
                col = "#F8FAFC"
        buckets.setdefault(col, []).append({"auth_asym_id": r.chain_auth, "auth_seq_id": r.auth_seq_id})

    nodes: list[dict[str, Any]] = [{"kind": "color", "params": {"color": "#F8FAFC"}}]
    for col, sels in buckets.items():
        if sels:
            nodes.append({"kind": "color", "params": {"color": col, "selector": sels}})
    return nodes


def compile_mvs(
    spec: FigureSpec,
    cpx: CanonicalComplex,
    report: InteractionReport,
    structure_url: str,
    camera: CameraPose | None = None,
    overview_mode: bool = False,
    aligned_mobile_url: str | None = None,
    superposition_info: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Compile FigureSpec + CanonicalComplex + InteractionReport into a valid MolViewSpec v1.8 JSON."""
    pal = spec.resolved_palette()
    rec_ch = spec.receptor_chain or cpx.default_receptor_chain
    par_ch = spec.partner_chain or cpx.default_partner_chain
    par_res = spec.partner_resname if spec.partner_resname is not None else cpx.default_partner_resname
    is_ligand_mode = par_res is not None

    is_superpose_mode = superposition_info is not None and aligned_mobile_url is not None
    hidden_set = set(spec.layers.hidden_chains)
    chain_cols = spec.layers.chain_colors
    surf_type = spec.layers.surface_type
    rec_cartoon_col = (
        chain_cols.get(rec_ch or "")
        or spec.layers.receptor_color
        or ("#0072B2" if is_superpose_mode else pal["receptor_cartoon"])
    )
    rec_surface_col = chain_cols.get(rec_ch or "") or ("#DBEAFE" if is_superpose_mode else pal["receptor_surface"])
    par_col = (
        chain_cols.get(par_ch or "")
        or spec.layers.partner_color
        or (pal["ligand_carbon"] if is_ligand_mode else pal["peptide_carbon"])
    )
    if cpx.partner_kind == "protein" and not spec.layers.partner_color and not chain_cols.get(par_ch or ""):
        par_col = pal["peptide_carbon"]
    # CRITICAL P1-2: Never draw a red partner on a red-acidic/blue-basic formal-charge surface!
    if spec.layers.receptor_repr == "surface_esp" and not spec.layers.partner_color and not chain_cols.get(par_ch or ""):
        par_col = "#0F766E"  # High-contrast deep teal cleanly distinct from red(-)/blue(+) charge patches!

    structure_children: list[dict[str, Any]] = []

    # 1. Receptor representation
    if rec_ch and rec_ch not in hidden_set:
        rec_selector: dict[str, Any] = {"auth_asym_id": rec_ch}
        # If ligand sits on same chain as receptor, keep receptor polymer separate
        if is_ligand_mode and par_ch == rec_ch:
            poly_sels = [
                {"auth_asym_id": r.chain_auth, "auth_seq_id": r.auth_seq_id}
                for r in cpx.residues
                if r.chain_auth == rec_ch and r.is_polymer
            ]
            rec_comp_selector: Any = poly_sels if poly_sels else "protein"
        else:
            rec_comp_selector = rec_selector

        rec_repr = spec.layers.receptor_repr
        if overview_mode and rec_repr == "surface_esp":
            rec_repr = "surface_esp"

        if rec_repr == "spacefill":
            color_children = _plddt_color_nodes(cpx, [rec_ch]) if spec.layers.color_by_plddt else [{"kind": "color", "params": {"color": rec_cartoon_col}}]
            structure_children.append(
                {
                    "kind": "component",
                    "params": {"selector": rec_comp_selector},
                    "children": [{"kind": "representation", "params": {"type": "spacefill"}, "children": color_children}],
                }
            )
        elif rec_repr in ("surface_esp", "surface_hydrophobicity", "surface"):
            if spec.layers.color_by_plddt:
                surf_colors = _plddt_color_nodes(cpx, [rec_ch])
            elif rec_repr in ("surface_esp", "surface_hydrophobicity"):
                surf_colors = _physicochem_color_nodes(cpx, rec_ch, rec_repr)
            else:
                surf_colors = [{"kind": "color", "params": {"color": rec_surface_col}}]
            surf_children = surf_colors + [{"kind": "opacity", "params": {"opacity": max(0.08, spec.layers.receptor_surface_opacity)}}]
            structure_children.append(
                {
                    "kind": "component",
                    "params": {"selector": rec_comp_selector},
                    "children": [{"kind": "representation", "params": {"type": "surface", "surface_type": surf_type}, "children": surf_children}],
                }
            )
        elif rec_repr in ("cartoon", "cartoon_surface"):
            c_colors = _plddt_color_nodes(cpx, [rec_ch]) if spec.layers.color_by_plddt else [{"kind": "color", "params": {"color": rec_cartoon_col}}]
            repr_nodes: list[dict[str, Any]] = [
                {"kind": "representation", "params": {"type": "cartoon", "size_factor": 0.92}, "children": c_colors}
            ]
            if rec_repr == "cartoon_surface" and spec.layers.receptor_surface_opacity > 0.01:
                surf_opacity = min(0.18, spec.layers.receptor_surface_opacity) if overview_mode else spec.layers.receptor_surface_opacity
                repr_nodes.append(
                    {
                        "kind": "representation",
                        "params": {"type": "surface", "surface_type": surf_type},
                        "children": [
                            {"kind": "color", "params": {"color": rec_surface_col}},
                            {"kind": "opacity", "params": {"opacity": surf_opacity}},
                        ],
                    }
                )
            structure_children.append({"kind": "component", "params": {"selector": rec_comp_selector}, "children": repr_nodes})

    # 2. Partner / Ligand / Cyclic Peptide representation
    if par_ch and (par_ch not in hidden_set or is_ligand_mode):
        if is_ligand_mode:
            par_selector: Any = {"auth_asym_id": par_ch, "label_comp_id": par_res}
        else:
            par_poly_sels = [
                {"auth_asym_id": r.chain_auth, "auth_seq_id": r.auth_seq_id}
                for r in cpx.residues
                if r.chain_auth == par_ch and r.is_polymer
            ]
            par_selector = par_poly_sels if par_poly_sels else {"auth_asym_id": par_ch}

        par_repr = spec.layers.partner_repr
        is_superpose_ghost = superposition_info is not None and aligned_mobile_url is not None
        par_repr_nodes: list[dict[str, Any]] = []

        if is_superpose_ghost:
            # Soft pale translucent ghost for the competed natural partner (clearly distinct from deep-blue target receptor!)
            par_repr_nodes.append(
                {
                    "kind": "representation",
                    "params": {"type": "cartoon", "size_factor": 0.85},
                    "children": [
                        {"kind": "color", "params": {"color": "#CBD5E1"}},
                        {"kind": "opacity", "params": {"opacity": 0.30}},
                    ],
                }
            )
            par_repr_nodes.append(
                {
                    "kind": "representation",
                    "params": {"type": "surface", "surface_type": "molecular"},
                    "children": [
                        {"kind": "color", "params": {"color": "#E2E8F0"}},
                        {"kind": "opacity", "params": {"opacity": 0.12}},
                    ],
                }
            )
        elif par_repr == "spacefill":
            cols = _plddt_color_nodes(cpx, [par_ch]) if spec.layers.color_by_plddt else _cpk_color_children(par_col)
            par_repr_nodes.append({"kind": "representation", "params": {"type": "spacefill"}, "children": cols})
        elif par_repr == "licorice":
            stick_cols = _plddt_color_nodes(cpx, [par_ch]) if spec.layers.color_by_plddt else _cpk_color_children(par_col)
            par_repr_nodes.append(
                {
                    "kind": "representation",
                    "params": {"type": "ball_and_stick", "size_factor": 0.44, "ignore_hydrogens": True},
                    "children": stick_cols,
                }
            )
        elif is_ligand_mode or (cpx.partner_kind in ("cyclic_peptide", "peptide") and not overview_mode):
            if not is_ligand_mode:
                c_cols = _plddt_color_nodes(cpx, [par_ch]) if spec.layers.color_by_plddt else [{"kind": "color", "params": {"color": par_col}}]
                par_repr_nodes.append(
                    {
                        "kind": "representation",
                        "params": {"type": "cartoon", "size_factor": 0.55},
                        "children": c_cols + [{"kind": "opacity", "params": {"opacity": 0.72}}],
                    }
                )
            stick_cols = _plddt_color_nodes(cpx, [par_ch]) if spec.layers.color_by_plddt else _cpk_color_children(par_col)
            par_repr_nodes.append(
                {
                    "kind": "representation",
                    "params": {"type": "ball_and_stick", "size_factor": 0.96 if is_ligand_mode else 0.58, "ignore_hydrogens": True},
                    "children": stick_cols,
                }
            )
        else:
            # Protein partner (PPI/VHH) or overview mode
            c_cols = _plddt_color_nodes(cpx, [par_ch]) if spec.layers.color_by_plddt else [{"kind": "color", "params": {"color": par_col}}]
            par_repr_nodes.append(
                {
                    "kind": "representation",
                    "params": {"type": "cartoon", "size_factor": 0.98},
                    "children": c_cols,
                }
            )
            if not overview_mode and report.interface_partner_residues:
                # Show partner interface sidechains as crisp sticks
                p_iface_sels = [
                    {"auth_asym_id": r["chain"], "auth_seq_id": r["auth_seq_id"]}
                    for r in report.interface_partner_residues[:12]
                ]
                if p_iface_sels:
                    structure_children.append(
                        {
                            "kind": "component",
                            "params": {"selector": p_iface_sels},
                            "children": [
                                {
                                    "kind": "representation",
                                    "params": {"type": "ball_and_stick", "size_factor": 0.85, "ignore_hydrogens": True},
                                    "children": _cpk_color_children(par_col),
                                }
                            ],
                        }
                    )

        structure_children.append({"kind": "component", "params": {"selector": par_selector}, "children": par_repr_nodes})

    # 3. Interface receptor sidechains (pocket detail only, clean top residues participating in contacts)
    if spec.layers.show_interface_sidechains and not overview_mode and not spec.postprocessing.goodsell_mode:
        visible_types = set(spec.interactions.show_types_3d)
        contact_rec_keys: list[tuple[str, int]] = []
        seen_rk: set[tuple[str, int]] = set()
        for c in report.contacts:
            if c.kind in visible_types and c.kind not in ("IMHB", "CovalentBridge"):
                rk = (c.receptor_chain, c.receptor_auth_seq)
                if rk not in seen_rk:
                    seen_rk.add(rk)
                    contact_rec_keys.append(rk)
        # Fill up to 8 key residues by ΔSASA burial so pocket stays clean and unobscured
        for r in report.interface_receptor_residues:
            if len(contact_rec_keys) >= 8:
                break
            rk = (r["chain"], r["auth_seq_id"])
            if rk not in seen_rk:
                seen_rk.add(rk)
                contact_rec_keys.append(rk)

        if contact_rec_keys:
            rec_stick_sels = [{"auth_asym_id": ch, "auth_seq_id": seq} for ch, seq in contact_rec_keys[:10]]
            structure_children.append(
                {
                    "kind": "component",
                    "params": {"selector": rec_stick_sels},
                    "children": [
                        {
                            "kind": "representation",
                            "params": {"type": "ball_and_stick", "size_factor": 0.62, "ignore_hydrogens": True},
                            "children": _cpk_color_children(pal["interface_carbon"]),
                        }
                    ],
                }
            )

    # 4. Highlighted explicit residues (e.g. from NL prompt or residue inspector)
    if spec.layers.highlight_residues:
        hl_sels = []
        for token in spec.layers.highlight_residues:
            # Accepts "B:26" or "A:198"
            if ":" in token:
                ch_part, seq_part = token.split(":", 1)
                digits = "".join(c for c in seq_part if c.isdigit() or c == "-")
                if digits:
                    hl_sels.append({"auth_asym_id": ch_part.strip(), "auth_seq_id": int(digits)})
        if hl_sels:
            structure_children.append(
                {
                    "kind": "component",
                    "params": {"selector": hl_sels},
                    "children": [
                        {
                            "kind": "representation",
                            "params": {"type": "ball_and_stick", "size_factor": 1.15, "ignore_hydrogens": True},
                            "children": _cpk_color_children("#F59E0B"),
                        }
                    ],
                }
            )

    # 4b. PyMOL-style Named Custom Selections (independent repr, color, opacity & visibility!)
    for sel in spec.layers.custom_selections:
        if not sel.visible or not sel.residues:
            continue
        sel_items = []
        for token in sel.residues:
            if ":" in token:
                ch_part, seq_part = token.split(":", 1)
                digits = "".join(c for c in seq_part if c.isdigit() or c == "-")
                if digits:
                    sel_items.append({"auth_asym_id": ch_part.strip(), "auth_seq_id": int(digits)})
        if not sel_items:
            continue
        if sel.representation == "surface":
            rep_node: dict[str, Any] = {
                "kind": "representation",
                "params": {"type": "surface", "surface_type": surf_type},
                "children": [{"kind": "color", "params": {"color": sel.color}}, {"kind": "opacity", "params": {"opacity": sel.opacity}}],
            }
        elif sel.representation == "cartoon":
            rep_node = {
                "kind": "representation",
                "params": {"type": "cartoon", "size_factor": 1.05},
                "children": [{"kind": "color", "params": {"color": sel.color}}, {"kind": "opacity", "params": {"opacity": sel.opacity}}],
            }
        elif sel.representation == "spacefill":
            rep_node = {
                "kind": "representation",
                "params": {"type": "spacefill"},
                "children": _cpk_color_children(sel.color) + [{"kind": "opacity", "params": {"opacity": sel.opacity}}],
            }
        else:
            sf = 0.48 if sel.representation == "licorice" else 0.92
            rep_node = {
                "kind": "representation",
                "params": {"type": "ball_and_stick", "size_factor": sf, "ignore_hydrogens": True},
                "children": _cpk_color_children(sel.color) + [{"kind": "opacity", "params": {"opacity": sel.opacity}}],
            }
        structure_children.append({"kind": "component", "params": {"selector": sel_items}, "children": [rep_node]})

    # 5. Glycans & Metals
    if spec.layers.show_metals:
        metal_sels = [{"label_comp_id": m} for m in METALS if any(m in ch.metals or any(m == x[:len(m)] for x in ch.metals) for ch in cpx.chains)]
        if metal_sels:
            structure_children.append(
                {
                    "kind": "component",
                    "params": {"selector": metal_sels},
                    "children": [
                        {
                            "kind": "representation",
                            "params": {"type": "spacefill", "size_factor": 0.85},
                            "children": [{"kind": "color", "params": {"color": pal["metal"]}}],
                        }
                    ],
                }
            )
    if spec.layers.show_glycans and any(ch.glycans for ch in cpx.chains):
        structure_children.append(
            {
                "kind": "component",
                "params": {"selector": "branched"},
                "children": [
                    {
                        "kind": "representation",
                        "params": {"type": "ball_and_stick", "size_factor": 0.72, "ignore_hydrogens": True},
                        "children": _cpk_color_children(pal["glycan"]),
                    }
                ],
            }
        )

    # 6. Bridging waters ONLY (clean, zero clutter)
    if spec.layers.show_waters and not overview_mode:
        water_sels = []
        seen_w: set[tuple[str, int]] = set()
        for c in report.contacts:
            if c.kind == "WaterBridge" and c.via_water:
                wk = (c.via_water["chain"], c.via_water["seq"])
                if wk not in seen_w:
                    seen_w.add(wk)
                    water_sels.append({"auth_asym_id": wk[0], "auth_seq_id": wk[1]})
        if water_sels:
            structure_children.append(
                {
                    "kind": "component",
                    "params": {"selector": water_sels[:6]},
                    "children": [
                        {
                            "kind": "representation",
                            "params": {"type": "spacefill", "size_factor": 0.36},
                            "children": [{"kind": "color", "params": {"color": pal["water_bridge"]}}],
                        }
                    ],
                }
            )

    root_children: list[dict[str, Any]] = [
        {
            "kind": "download",
            "params": {"url": structure_url},
            "children": [
                {
                    "kind": "parse",
                    "params": {"format": "mmcif"},
                    "children": [
                        {
                            "kind": "structure",
                            "params": {"type": "model"},
                            "children": structure_children,
                        }
                    ],
                }
            ],
        }
    ]

    # 7. Superposed mobile partner for T4 Epitope Superposition
    if aligned_mobile_url and superposition_info and superposition_info.get("mobile_partner_chain"):
        mob_par = superposition_info["mobile_partner_chain"]
        root_children.append(
            {
                "kind": "download",
                "params": {"url": aligned_mobile_url},
                "children": [
                    {
                        "kind": "parse",
                        "params": {"format": "mmcif"},
                        "children": [
                            {
                                "kind": "structure",
                                "params": {"type": "model"},
                                "children": [
                                    {
                                        "kind": "component",
                                        "params": {"selector": {"auth_asym_id": mob_par}},
                                        "children": [
                                            {
                                                "kind": "representation",
                                                "params": {"type": "cartoon", "size_factor": 1.05},
                                                "children": [{"kind": "color", "params": {"color": pal["peptide_carbon"]}}],
                                            }
                                        ],
                                    }
                                ],
                            }
                        ],
                    }
                ],
            }
        )

    # 8. 3D Cylindrical Dashed Interaction Tubes & Cyclic Covalent Closure Bridges (omit noisy partner-receptor dashes in T4 competition view)
    prim_children: list[dict[str, Any]] = []
    if spec.interactions.enabled and not overview_mode and not is_superpose_mode:
        type_to_color = {
            "HBond": pal["hbond"],
            "SaltBridge": pal["salt_bridge"],
            "PiStacking": pal["pi_stacking"],
            "CationPi": pal["cation_pi"],
            "Halogen": pal["halogen"],
            "Hydrophobic": pal["hydrophobic"],
            "CovalentBridge": pal["covalent_bridge"],
            "IMHB": pal["imhb"],
            "WaterBridge": pal["water_bridge"],
            "Metal": pal["metal"],
            "CHPi": pal.get("ch_pi", "#0D9488"),
            "SPi": pal.get("s_pi", "#CA8A04"),
            "AmidePi": pal.get("amide_pi", "#8B5CF6"),
        }
        visible_types = set(spec.interactions.show_types_3d)
        shown = 0
        for c in report.contacts:
            if c.kind not in visible_types:
                continue
            if shown >= spec.interactions.max_3d_contacts and c.kind != "CovalentBridge":
                continue
            col = type_to_color.get(c.kind, pal["hbond"])
            if c.kind == "CovalentBridge":
                prim_children.append(
                    {
                        "kind": "primitive",
                        "params": {
                            "kind": "tube",
                            "start": c.partner_coord,
                            "end": c.receptor_coord,
                            "radius": 0.14,
                            "color": col,
                            "tooltip": f"Covalent Bridge: {c.partner_resname}{c.partner_auth_seq}.{c.partner_atom} — {c.receptor_resname}{c.receptor_auth_seq}.{c.receptor_atom} ({c.distance:.2f} Å)",
                        },
                    }
                )
            elif c.kind == "WaterBridge" and c.via_water:
                wc = c.via_water["coord"]
                prim_children.append(
                    {
                        "kind": "primitive",
                        "params": {
                            "kind": "tube",
                            "start": c.partner_coord,
                            "end": wc,
                            "radius": spec.interactions.dash_radius * 0.9,
                            "dash_length": spec.interactions.dash_length,
                            "color": col,
                        },
                    }
                )
                prim_children.append(
                    {
                        "kind": "primitive",
                        "params": {
                            "kind": "tube",
                            "start": wc,
                            "end": c.receptor_coord,
                            "radius": spec.interactions.dash_radius * 0.9,
                            "dash_length": spec.interactions.dash_length,
                            "color": col,
                        },
                    }
                )
                shown += 1
            else:
                prim_children.append(
                    {
                        "kind": "primitive",
                        "params": {
                            "kind": "tube",
                            "start": c.partner_coord,
                            "end": c.receptor_coord,
                            "radius": spec.interactions.dash_radius,
                            "dash_length": spec.interactions.dash_length,
                            "color": col,
                            "tooltip": f"{c.kind}: {c.partner_resname}{c.partner_auth_seq}.{c.partner_atom} — {c.receptor_resname}{c.receptor_auth_seq}.{c.receptor_atom} ({c.distance:.2f} Å)",
                        },
                    }
                )
                shown += 1

    # 8b. User-picked Free 3D Distance Measurements (PyMOL Measurement Wizard)
    for meas in spec.layers.custom_measurements:
        prim_children.append(
            {
                "kind": "primitive",
                "params": {
                    "kind": "tube",
                    "start": meas.coord1,
                    "end": meas.coord2,
                    "radius": 0.065,
                    "dash_length": 0.22,
                    "color": meas.color,
                    "tooltip": f"Measure: {meas.label1} — {meas.label2} ({meas.distance:.2f} Å)",
                },
            }
        )

    # Add clash markers for T4 superposition
    if superposition_info and superposition_info.get("clash_points") and not overview_mode:
        for pt in superposition_info["clash_points"][:16]:
            prim_children.append(
                {
                    "kind": "primitive",
                    "params": {
                        "kind": "ellipsoid",
                        "center": pt,
                        "radius": [0.75, 0.75, 0.75],
                        "color": pal["clash_accent"],
                        "tooltip": "Steric overlap (<2.2 Å heavy-atom clash)",
                    },
                }
            )

    if prim_children:
        root_children.append({"kind": "primitives", "params": {"opacity": 0.92}, "children": prim_children})

    # 9. Canvas & Camera
    root_children.append({"kind": "canvas", "params": {"background_color": spec.postprocessing.background}})
    cam = camera or spec.camera
    if cam is not None:
        root_children.append(
            {
                "kind": "camera",
                "params": {
                    "target": cam.target,
                    "position": cam.position,
                    "up": cam.up,
                },
            }
        )

    return {
        "kind": "single",
        "metadata": {
            "version": "1.8",
            "title": spec.layout.title or cpx.title,
            "timestamp": datetime.now(UTC).isoformat(timespec="seconds"),
        },
        "root": {"kind": "root", "children": root_children},
    }


def generate_methods_snippet(
    spec: FigureSpec,
    cpx: CanonicalComplex,
    report: InteractionReport,
    superposition_info: dict[str, Any] | None = None,
) -> str:
    """Auto-generate a strictly accurate Methods paragraph driven ONLY by criteria actually used in the figure."""
    src_desc = (
        f"experimental structure ({cpx.experimental_method})"
        if cpx.source_kind == "experimental"
        else f"AI-predicted structural model ({cpx.experimental_method})"
    )
    numbering_desc = "author residue numbering (auth_seq_id)" if spec.numbering == "auth" else "sequential mmCIF numbering (label_seq_id)"
    r = spec.interactions
    parts = [
        f"Molecular visualization and figure composition were performed with FigMOL v{__version__} (Mol* v{MOLSTAR_VERSION} WebGL2 engine, MolViewSpec v1.8 declarative scene; template '{spec.template_id}', palette '{spec.palette}') using the {src_desc} of {cpx.source_path.name} with {numbering_desc}."
    ]

    # Visual / surface rendering specifics actually active on this figure
    if spec.postprocessing.goodsell_mode:
        parts.append(
            "Molecular surfaces were rendered in Goodsell-inspired matte flat-shaded spacefill style (zero directional specular light, pure ambient illumination with multi-scale SSAO crevices and ink contour outlines)."
        )
    elif spec.layers.receptor_repr == "surface_esp":
        parts.append(
            "The receptor molecular surface was colored by residue formal charge at pH 7.4 (Asp/Glu negative red, Lys/Arg positive blue, His weakly positive pale blue, neutral porcelain; residue-level formal charge mapping rather than Poisson–Boltzmann electrostatic potential)."
        )
    elif spec.layers.receptor_repr == "surface_hydrophobicity":
        parts.append(
            "The receptor molecular surface was colored by Kyte–Doolittle residue hydrophobicity (amber hydrophobic patches to sky-blue hydrophilic patches)."
        )

    # Interaction criteria: STRICTLY driven by contact kinds actually rendered in 3D or 2D!
    displayed_kinds: set[str] = set()
    if spec.interactions.enabled:
        vis_3d = set(spec.interactions.show_types_3d)
        vis_2d = set(spec.interactions.show_types_2d) if spec.layout.mode in ("split_3d_2d", "cyclic_detail") else set()
        active_set = vis_3d | vis_2d
        displayed_kinds = {c.kind for c in report.contacts if c.kind in active_set}

    if displayed_kinds:
        crit_clauses: list[str] = []
        if "HBond" in displayed_kinds:
            h_desc = (
                "Baker–Hubbard explicit-H geometry (H···A ≤ 2.6 Å, D–H···A ≥ 120°)"
                if report.engine_meta.get("explicit_hydrogens_used")
                else f"CCD/hybridization lone-pair cone heavy-atom geometry (D···A ≤ {r.hbond_cutoff:.1f} Å, donor ≥ 92°, sp² acceptor ≥ 74° / aromatic N in-plane lone-pair cone, excluding Pro/N-methylated backbone N)"
            )
            crit_clauses.append(f"hydrogen bonds ({h_desc})")
        if "SaltBridge" in displayed_kinds:
            his_note = "His protonated" if r.protonate_his else "His neutral at pH 7.4"
            crit_clauses.append(
                f"salt bridges (per-residue charged-group centroids ≤ {r.salt_bridge_cutoff:.1f} Å, {his_note}; charge-assisted H-bonds are classified under salt bridges)"
            )
        if "Metal" in displayed_kinds:
            crit_clauses.append("metal coordination (1.70–2.75 Å to N/O/S donors, ≤6 ligands)")
        if "PiStacking" in displayed_kinds:
            crit_clauses.append(f"π–π stacking (aromatic ring centroids ≤ {r.pi_stacking_cutoff:.1f} Å, parallel ≤ 30° / offset ≤ 2.2 Å or T-shaped 60–90° / offset ≤ 2.5 Å)")
        if "CationPi" in displayed_kinds:
            crit_clauses.append(f"cation–π interactions (≤ {r.cation_pi_cutoff:.1f} Å, ring-plane elevation ≥ 45°, lateral offset ≤ 2.2 Å)")
        if "Halogen" in displayed_kinds:
            crit_clauses.append(f"halogen σ-hole bonds (≤ {r.halogen_cutoff:.1f} Å, C–X···A ≥ 140°, X···A–Y ≥ 85°)")
        if "WaterBridge" in displayed_kinds:
            crit_clauses.append("water bridges (ordered HOH ≤ 3.5 Å per leg, 72° ≤ ∠P···Ow···R ≤ 155°)")
        if "CHPi" in displayed_kinds or "SPi" in displayed_kinds or "AmidePi" in displayed_kinds:
            crit_clauses.append("weak aromatic contacts (CH–π / S–π / Amide–π)")
        if "IMHB" in displayed_kinds:
            crit_clauses.append("intramolecular hydrogen bonds (IMHB; |i − j| ≥ 3, ≤ 3.45 Å)")
        if "Hydrophobic" in displayed_kinds:
            crit_clauses.append(f"apolar hydrophobic contacts (C–C ≤ {r.hydrophobic_cutoff:.1f} Å excluding polar/carbonyl carbons, ranked by Shrake–Rupley ΔSASA)")
        if "CovalentBridge" in displayed_kinds:
            crit_clauses.append("covalent macrocycle/warhead bridges")
        if crit_clauses:
            sasa_clause = (
                f" Interface buried surface area (Shrake–Rupley, 1.4 Å probe) was {report.buried_area_a2:.1f} Å² (apolar {report.apolar_buried_area_a2:.1f} Å²)."
                if report.buried_area_a2 > 0
                else ""
            )
            parts.append(
                f"Alternate conformers (altloc) were filtered to the highest-occupancy conformer. Displayed interface contacts between partner ({report.partner_chain}:{report.partner_resname or 'polymer'}) and receptor (chain {report.receptor_chain}) were computed within an 8.5 Å KD-tree pre-filter using: "
                + "; ".join(crit_clauses)
                + "."
                + sasa_clause
            )

    if spec.layout.mode in ("split_3d_2d", "cyclic_detail"):
        if report.layout_2d.get("mode") == "ligand_2d":
            parts.append(
                "The 2D ligand diagram was laid out with RDKit (rdDepictor CoordGen) using SSSR planar aromatic ring and geometric bond-order perception."
            )
        else:
            parts.append(
                "The 2D interface map displays sequence-ordered partner residues linked by crossing-minimized Bézier ribbons to interacting receptor hotspots."
            )

    if superposition_info and spec.layout.mode == "superposition_compare":
        parts.append(
            f"Complexes were superposed on shared receptor chain {superposition_info.get('reference_chain')}↔{superposition_info.get('mobile_chain')} "
            f"({superposition_info.get('aligned_ca_count')} Cα atoms, RMSD = {superposition_info.get('ca_rmsd')} Å); steric overlap between natural partner and candidate binder "
            f"was quantified by Bondi van der Waals overlap > 0.40 Å ({superposition_info.get('steric_clash_atom_pairs', 0)} atom pairs across {superposition_info.get('clashing_binder_residues', 0)} binder residues, "
            f"{superposition_info.get('epitope_overlap_pct', 0)}% receptor epitope overlap), representing geometric competition rather than experimental binding affinity."
        )

    if cpx.repaired_cyclic_bonds:
        rep_str = ", ".join(
            f"{b.chain1}:{b.resname1}{b.auth_seq1}.{b.atom1}–{b.resname2}{b.auth_seq2}.{b.atom2} ({b.distance:.2f} Å)"
            for b in cpx.repaired_cyclic_bonds
        )
        parts.append(
            f"Missing covalent macrocycle closure record(s) absent from _struct_conn were geometrically restored in an internal display copy without modifying the source file: {rep_str}."
        )

    if cpx.source_kind == "predicted":
        annotated_plddts = [c.plddt_min for c in report.contacts if c.kind in displayed_kinds and c.plddt_min is not None]
        if annotated_plddts:
            lo_p, hi_p = min(annotated_plddts), max(annotated_plddts)
            warn = " Contacts involving residues with pLDDT < 70 are flagged as low-confidence." if lo_p < 70.0 else ""
            parts.append(
                f"Per-residue confidence uses the standard 4-band AlphaFold/Boltz pLDDT scale (>90 very high, 70–90 confident, 50–70 low, <50 very low); annotated contact residues span pLDDT {lo_p:.1f}–{hi_p:.1f}.{warn} Geometric contacts represent structural hypotheses rather than experimental binding affinity."
            )
        else:
            parts.append(
                "Per-residue confidence uses the standard 4-band AlphaFold/Boltz pLDDT scale (>90 very high, 70–90 confident, 50–70 low, <50 very low); predicted coordinates represent structural hypotheses rather than experimental structures."
            )

    w_px, h_px = spec.pixel_dimensions()
    parts.append(
        f"Publication panels were exported at {spec.layout.width_mm:.0f} × {spec.layout.height_mm:.0f} mm ({spec.layout.dpi} DPI; {w_px} × {h_px} px) with co-registered editable SVG vector annotations."
    )
    return " ".join(parts)


def compile_pymol_escape_hatch(spec: FigureSpec, cpx: CanonicalComplex, report: InteractionReport) -> str:
    """Export an equivalent PyMOL (.pml) script for collaborators who insist on desktop PyMOL."""
    rec = spec.receptor_chain or cpx.default_receptor_chain or "A"
    par = spec.partner_chain or cpx.default_partner_chain or "B"
    par_res = spec.partner_resname if spec.partner_resname is not None else cpx.default_partner_resname
    pal = spec.resolved_palette()
    par_sel = f"chain {par} and resn {par_res}" if par_res else f"chain {par}"
    lines = [
        f"# Generated by FigMOL v{__version__} (template: {spec.template_id})",
        f"load {cpx.source_path.name}, complex",
        "bg_color white",
        "set ray_opaque_background, 0",
        "set antialias, 2",
        "set cartoon_fancy_helices, 1",
        "hide everything",
        f"select receptor, chain {rec} and polymer.protein",
        f"select partner, {par_sel}",
        "show cartoon, receptor",
        f"color 0x{pal['receptor_cartoon'].lstrip('#')}, receptor",
        "show surface, receptor" if "surface" in spec.layers.receptor_repr else "# surface off",
        f"set transparency, {1.0 - spec.layers.receptor_surface_opacity:.2f}, receptor",
        "show sticks, partner",
        f"color 0x{(pal['ligand_carbon'] if par_res else pal['peptide_carbon']).lstrip('#')}, partner and elem C",
        "util.cnc partner",
    ]
    for idx, c in enumerate(report.contacts[:12], start=1):
        if c.kind in ("HBond", "SaltBridge"):
            lines.append(
                f"distance c_{idx}, (chain {c.partner_chain} and resi {c.partner_auth_seq} and name {c.partner_atom}), "
                f"(chain {c.receptor_chain} and resi {c.receptor_auth_seq} and name {c.receptor_atom})"
            )
    lines.extend(["zoom partner, 6", "set dash_gap, 0.25", "set dash_radius, 0.06"])
    return "\n".join(lines) + "\n"


def compile_chimerax_escape_hatch(spec: FigureSpec, cpx: CanonicalComplex, report: InteractionReport) -> str:
    """Export an equivalent UCSF ChimeraX (.cxc) script."""
    rec = spec.receptor_chain or cpx.default_receptor_chain or "A"
    par = spec.partner_chain or cpx.default_partner_chain or "B"
    par_res = spec.partner_resname if spec.partner_resname is not None else cpx.default_partner_resname
    pal = spec.resolved_palette()
    par_sel = f"/{par}:{par_res}" if par_res else f"/{par}"
    lines = [
        f"# Generated by FigMOL v{__version__} (template: {spec.template_id})",
        f"open {cpx.source_path.name}",
        "set bgColor white",
        "lighting soft",
        "graphics silhouettes true width 1.2",
        "hide atoms",
        f"show /{rec} cartoons",
        f"color /{rec} {pal['receptor_cartoon']}",
        f"surface /{rec}" if "surface" in spec.layers.receptor_repr else "# surface off",
        f"transparency /{rec} {int((1.0 - spec.layers.receptor_surface_opacity)*100)} surfaces",
        f"show {par_sel} atoms",
        f"style {par_sel} stick",
        f"color {par_sel} & C {pal['ligand_carbon'] if par_res else pal['peptide_carbon']}",
        f"hbonds {par_sel} restrict /{rec} reveal true color {pal['hbond']} dashes 6",
        f"view {par_sel} pad 0.35",
    ]
    return "\n".join(lines) + "\n"
