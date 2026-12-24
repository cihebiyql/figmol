export interface CameraPose {
  position: [number, number, number];
  target: [number, number, number];
  up: [number, number, number];
  mode?: 'perspective' | 'orthographic';
  fov?: number;
  auto_framed?: boolean;
}

export interface PostprocessingSpec {
  ssao_enabled: boolean;
  ssao_intensity: number;
  outline_enabled: boolean;
  outline_scale: number;
  outline_color: string;
  shadow_enabled: boolean;
  goodsell_mode: boolean;
  background: string;
  transparent_3d: boolean;
  camera_mode?: 'perspective' | 'orthographic';
  clip_near?: number;
  fog_intensity?: number;
}

export interface CustomSelectionItem {
  id: string;
  name: string;
  residues: string[];
  representation: 'ball_and_stick' | 'licorice' | 'surface' | 'cartoon' | 'spacefill';
  color: string;
  opacity: number;
  visible: boolean;
}

export interface CustomMeasurementItem {
  id: string;
  label1: string;
  coord1: [number, number, number];
  label2: string;
  coord2: [number, number, number];
  distance: number;
  color: string;
}

export interface PickedAtomInfo {
  chain: string;
  auth_seq: number;
  resname: string;
  atom_name: string;
  coord: [number, number, number];
  label: string;
}

export interface TemplateItem {
  id: string;
  name: string;
  name_zh: string;
  description: string;
  journal_ref: string;
  category: string;
  palette: string;
  layout_mode: string;
}

export interface ContactItem {
  id: string;
  kind: string;
  partner_chain: string;
  partner_resname: string;
  partner_auth_seq: number;
  partner_icode?: string;
  partner_label_seq: number;
  partner_label: string;
  partner_atom: string;
  partner_coord: [number, number, number];
  receptor_chain: string;
  receptor_resname: string;
  receptor_auth_seq: number;
  receptor_icode?: string;
  receptor_label_seq: number;
  receptor_label: string;
  receptor_atom: string;
  receptor_coord: [number, number, number];
  distance: number;
  donor_angle_deg?: number | null;
  acceptor_angle_deg?: number | null;
  angle_deg?: number | null;
  evidence_level?: string;
  buried_sasa_a2?: number | null;
}

export interface TriageCandidate {
  rank: number;
  name: string;
  filename: string;
  path: string;
  source_kind: string;
  partner_kind: string;
  receptor_chain: string | null;
  partner: string;
  composite_score: number;
  iptm?: number | null;
  ptm?: number | null;
  ipsae?: number | null;
  pdockq2?: number | null;
  lis?: number | null;
  mean_plddt?: number | null;
  buried_area_a2: number;
  apolar_buried_a2: number;
  hbonds: number;
  salt_bridges: number;
  pi_stacking: number;
  water_bridges: number;
  hydrophobic: number;
  steric_clashes: number;
  exposed_nh?: number | null;
  anchor_hits: number;
  ifp: Record<string, string[]>;
}

export interface TriageResponse {
  folder: string;
  scanned_count: number;
  succeeded_count: number;
  error_count: number;
  errors: Array<{ file: string; error: string }>;
  hotspots: string[];
  candidates: TriageCandidate[];
  ifp_heatmap_svg: string;
}

export interface StudioStatePayload {
  loaded: boolean;
  spec: {
    template_id: string;
    palette: string;
    numbering: 'auth' | 'label';
    receptor_chain: string | null;
    partner_chain: string | null;
    partner_resname: string | null;
    postprocessing: PostprocessingSpec;
    layers: Record<string, any>;
    interactions: Record<string, any>;
    annotations: {
      show_residue_labels: boolean;
      show_distance_badges: boolean;
      label_overrides: Record<string, { id: string; dx: number; dy: number; hidden: boolean }>;
    };
    layout: {
      mode: string;
      width_mm: number;
      height_mm: number;
      dpi: number;
      title: string;
    };
    camera: CameraPose | null;
    overview_camera: CameraPose | null;
  };
  palette_colors?: Record<string, string>;
  inspect?: {
    sha256: string;
    source_path: string;
    title: string;
    source_kind: 'experimental' | 'predicted';
    experimental_method: string;
    default_receptor_chain: string | null;
    default_partner_chain: string | null;
    default_partner_resname: string | null;
    partner_kind: string;
    plddt_detected: boolean;
    confidence_metrics: Record<string, any>;
    has_pae: boolean;
    chains: Array<{
      auth_asym_id: string;
      role: string;
      polymer_length: number;
      is_cyclic: boolean;
      nonstandard_residues: string[];
      ligands: Array<{ resname: string; auth_seq_id: number; heavy_atoms: number }>;
      water_count: number;
      cdr_regions?: Array<{
        name: string;
        start_idx: number;
        end_idx: number;
        start_auth_seq: number;
        end_auth_seq: number;
        sequence: string;
      }>;
      sequence_residues?: Array<{
        auth_seq_id: number;
        icode: string;
        resname: string;
        aa1: string;
        bfactor: number;
      }>;
    }>;
    repaired_cyclic_bonds: Array<{
      chain1: string;
      res1: string;
      atom1: string;
      chain2: string;
      res2: string;
      atom2: string;
      distance_angstrom: number;
      repaired: boolean;
    }>;
    chirality_warnings: string[];
  };
  interactions?: {
    partner_chain: string | null;
    partner_resname: string | null;
    receptor_chain: string | null;
    partner_kind: string;
    summary_counts: Record<string, number>;
    buried_area_a2?: number;
    apolar_buried_area_a2?: number;
    polar_buried_area_a2?: number;
    steric_clashes?: Array<{ partner: string; receptor: string; distance_a: number; overlap_a: number }>;
    permeability_radar?: {
      applicable: boolean;
      total_backbone_n?: number;
      n_methylated_count?: number;
      imhb_shielded_count?: number;
      target_engaged_count?: number;
      exposed_nh_count?: number;
      exposed_nh_sasa_a2?: number;
      permeability_risk?: string;
      n_methylation_candidates?: Array<{
        chain: string;
        auth_seq_id: number;
        resname: string;
        free_nh_sasa_a2: number;
        complex_nh_sasa_a2: number;
      }>;
      per_residue?: Array<{
        chain: string;
        auth_seq_id: number;
        resname: string;
        status: string;
        free_nh_sasa_a2: number;
        recommend_n_methylation: boolean;
      }>;
    };
    contacts: ContactItem[];
    interface_receptor_residues: Array<{
      chain: string;
      resname: string;
      auth_seq_id: number;
      icode?: string;
      label_seq_id: number;
      heavy_contacts: number;
      min_distance: number;
      buried_sasa_a2?: number;
      apolar_buried_a2?: number;
      coord: [number, number, number];
    }>;
    interface_partner_residues: Array<{
      chain: string;
      resname: string;
      auth_seq_id: number;
      icode?: string;
      label_seq_id: number;
      heavy_contacts: number;
      min_distance: number;
      buried_sasa_a2?: number;
      apolar_buried_a2?: number;
      coord: [number, number, number];
    }>;
    layout_2d: Record<string, any>;
  };
  pae_matrix?: number[][] | null;
  superposition?: Record<string, any> | null;
  mvs_primary?: Record<string, any>;
  mvs_overview?: Record<string, any> | null;
  anchors_3d?: Record<string, [number, number, number]>;
  layout_pixels?: {
    width: number;
    height: number;
    panels: Record<string, [number, number, number, number]>;
  };
  methods_snippet?: string;
  equivalent_cli?: string;
  nl_explanation?: string;
  templates: TemplateItem[];
  palettes: Record<string, string>;
  history: {
    can_undo: boolean;
    can_redo: boolean;
    depth: number;
    cursor?: number;
  };
  mod_db: {
    available: boolean;
    merged_modifications?: number;
    scout_methods?: number;
  };
}
