export interface CameraPose {
  position: [number, number, number];
  target: [number, number, number];
  up: [number, number, number];
  mode?: 'perspective' | 'orthographic';
  fov?: number;
  auto_framed?: boolean;
}

export interface SavedScene {
  id: string;
  name: string;
  camera: CameraPose;
  note?: string;
  thumbnail?: string;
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
  icode?: string;
  resname: string;
  atom_name: string;
  bfactor?: number;
  coord: [number, number, number];
  label: string;
}

export interface TemplateItem {
  id: string;
  name: string;
  name_zh: string;
  description: string;
  description_en?: string;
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
  model_family?: string;
  compliance_warning?: string | null;
  partner_kind: string;
  receptor_chain: string | null;
  partner: string;
  partner_sequence?: string;
  composite_score: number;
  is_pareto_optimal?: boolean;
  pareto_excluded_reason?: 'assay_qc_fail' | 'assay_qc_unrecognized' | null;
  seq_cluster_id?: string;
  epitope_cluster_id?: string;
  decision?: 'accept' | 'hold' | 'veto' | 'unreviewed';
  starred?: boolean;
  veto_reasons?: string[];
  note?: string;
  iptm?: number | null;
  ptm?: number | null;
  confidence_score?: number | null;
  affinity_pred_value?: number | null;
  affinity_probability_binary?: number | null;
  vina_kcal_mol?: number | null;
  vinardo_kcal_mol?: number | null;
  pb_valid?: boolean | null;
  pb_status?: string | null;
  pb_pass_ratio?: number | null;
  pb_failed_checks?: string[];
  figdock_consensus_rank_score?: number | null;
  dual_paradigm_consensus?: boolean;
  assay_feedback?: {
    kd_nm?: number | null;
    kd_nm_upper_bound?: number | null;
    ic50_nm?: number | null;
    ec50_nm?: number | null;
    ki_nm?: number | null;
    affinity_metric?: string | null;
    affinity_censored?: boolean;
    tm_c?: number | null;
    monomer_pct?: number | null;
    plate?: string | null;
    well?: string | null;
    spr_model?: string | null;
    assay_status?: string | null;
    qc_status?: string | null;
    qc_pass?: boolean | null;
    fdr_pass?: boolean | null;
    qc_alarms?: string[];
    assay_note?: string | null;
    /** Provenance: an unresolvable off-rate invalidates the kinetic route to a Kd, not the steady-state one. */
    kd_method?: 'kinetic' | 'steady_state' | 'equilibrium' | 'unreported' | null;
    k_off_status?: 'resolved' | 'below_limit' | 'drift' | 'no_convergence' | 'unreported' | null;
    censor_reason?: string | null;
    /** The lab's own number, kept even when the tool declines to use it. Never deleted. */
    reported_kinetic_kd_nm?: number | null;
    affinity_unavailable_kinetic?: boolean;
    affinity_unavailable_reason?: string | null;
    /** Set when the record contradicts itself, e.g. a point estimate above its own upper bound. */
    affinity_self_contradiction?: string | null;
    /** Replicate intervals: both measurements, published rather than reduced to a pick. */
    kd_nm_range?: [number, number] | null;
    ic50_nm_range?: [number, number] | null;
    ec50_nm_range?: [number, number] | null;
    ki_nm_range?: [number, number] | null;
    affinity_range_nm?: [number, number] | null;
    replicate_n?: number;
    replicate_disagreement?: boolean;
    /** The TOOL's own potency conclusion. `unknown` is a first-class answer, not a fallback to weak. */
    wet_strength_call?: 'strong' | 'strong_censored' | 'weak' | 'unknown' | null;
    /** Verdict words the lab gave that the tool could not classify, preserved verbatim. */
    unreadable_status_tokens?: string[];
    /** How this pose/measurement pairing was established. */
    match_tier?: 'rel_path' | 'rel_path_noext' | 'dir_scoped' | 'bare_stem' | null;
    overlay_match_tier?: string | null;
    base_match_tier?: string | null;
    overlay_source?: string | null;
    base_source?: string | null;
    /** Set when two equally-strong records contradict each other: NO value was published. */
    assay_identity_status?: 'ambiguous_assay_identity' | null;
    assay_conflicts?: Array<{
      field: string;
      kind: string;
      kept: string | null;
      kept_value?: number | string | boolean | null;
      overlay_value?: number | string | boolean | null;
      overlay_source?: string | null;
      overlay_match_tier?: string | null;
      base_value?: number | string | boolean | null;
      base_source?: string | null;
      base_match_tier?: string | null;
      suppressed?: string;
    }>;
    /** `recognized` false means the key could not be placed in the known vocabulary at all. */
    assay_key_normalizations?: Array<{
      raw_key: string;
      canonical_key: string;
      recognized?: boolean;
      collision: boolean;
    }>;
    /** Which gate reading set the strictness floor, e.g. `qc:overall_qc`, `bool:fdr_pass`. */
    qc_floor_sources?: string[];
  } | null;
  /** Metric actually judged: `Ki` when an IC50 was converted via Cheng-Prusoff, else as reported. */
  wet_affinity_metric?: string | null;
  /** Metric exactly as the lab reported it; never dropped, even after a conversion. */
  wet_affinity_reported_metric?: string | null;
  /** The value that was judged, in nM. The UI reads THIS -- it never re-derives which metric won. */
  wet_affinity_value_nm?: number | null;
  wet_affinity_reported_value_nm?: number | null;
  wet_affinity_censored?: boolean | null;
  /** Metric-qualified label, e.g. `Kd=0.85 nM`, `Kd<=1000 nM`, `IC50=8.5 nM -> Ki~0.85 nM (...)`. */
  wet_affinity_label?: string | null;
  /** Set only when an IC50 was converted: `IC50 via Cheng-Prusoff`. Never a measured Ki. */
  wet_affinity_derived_from?: string | null;
  wet_affinity_conversion?: {
    mode: 'enzyme_inhibition' | 'competition_binding';
    shift_factor: number;
    context: Record<string, number>;
    source_metric: string;
    source_value_nm: number;
  } | null;
  /**
   * Banded affinity call on Kd/Ki (including Ki derived from IC50). `ambiguous` = inside the grey
   * band, `indeterminate` = censored upper bound above the line. `null` = nothing judgeable.
   */
  wet_potency_call?: 'strong' | 'weak' | 'ambiguous' | 'indeterminate' | null;
  /** Why the value is ambiguous. The band is a UNION of the two tests, never a fallback. */
  wet_ambiguous_reason?: 'soft_zone' | 'reported_ci_crosses_threshold' | 'ci_and_soft_zone' | null;
  /** Cheng-Prusoff derived Ki -- counted at its own evidence tier, never pooled into the headline. */
  wet_affinity_is_derived?: boolean | null;
  wet_affinity_ci_low_nm?: number | null;
  wet_affinity_ci_high_nm?: number | null;
  /** Only a competitive inhibitor's Ki is the same quantity as Kd. Admission gate, not a threshold. */
  wet_inhibition_mode?: string | null;
  /** Mode was not reported and competition was assumed; peelable from any statistic. */
  wet_assumed_competitive?: boolean | null;
  wet_conversion_refusal?: { code: string; reason: string; candidates?: Record<string, unknown> } | null;
  /** Context fields the lab filled in with something unparseable -- distinct from leaving them out. */
  wet_unparseable_context_fields?: string[] | null;
  /** EC50 call against a declared functional criterion. Never pooled into dry-wet concordance. */
  functional_potency_call?: 'strong' | 'weak' | 'ambiguous' | null;
  wet_potency_threshold_nm?: number | null;
  wet_potency_threshold_source?: 'default' | 'user' | 'undeclared' | null;
  /**
   * Neutral channel for everything FigMOL could NOT judge. These describe a missing input, not the
   * candidate, which is why they never appear in `dry_wet_concordance`.
   */
  wet_assessment_status?:
    | 'assessed'
    | 'missing_dry_evidence'
    | 'assessed_censored'
    | 'assessed_functional'
    | 'ambiguous_band'
    | 'censored_above_threshold'
    | 'context_incomplete'
    | 'context_unparseable'
    | 'conversion_context_conflict'
    | 'implausible_context'
    | 'inhibition_mode_not_comparable'
    | 'threshold_undeclared'
    | 'gated'
    | 'unmeasured'
    | null;
  /** Actionable sentence naming the missing input (e.g. "Add [S] and Km ..."). */
  wet_assessment_detail?: string | null;
  dry_strong?: boolean | null;
  dry_strength_basis?: 'vina_kcal_mol' | 'ipsae' | 'iptm' | 'composite_score' | null;
  dry_evidence_type?: DryEvidenceType | null;
  dry_evidence_missing_reason?: string | null;
  /** `null` whenever no verdict is possible -- the reason lives in `wet_assessment_status`. */
  dry_wet_concordance?:
    | 'concordant_hit'
    | 'dry_false_positive'
    | 'wet_surprise'
    | 'concordant_inactive'
    | 'dry_pose_fail'
    | 'assay_qc_fail'
    | 'assay_identity_ambiguous'
    | 'concordant_hit_censored'
    | 'wet_surprise_censored'
    | 'unpaired'
    | null;
  wet_strength_call?: string | null;
  /** A wet-lab record existed but was refused for want of path evidence (bare stem only). */
  assay_identity_rejected?: string | null;
  assay_identity_rejected_source?: string | null;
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

export type DryEvidenceType = 'vina' | 'ipsae' | 'iptm' | 'composite' | 'unknown';

export interface ConcordanceRate {
  n: number;
  concordant: number;
  discordant: number;
  rate: number | null;
}

export interface AssumedCompetitiveCounts {
  direct: number;
  derived: number;
  including_derived: number;
}

export interface DryEvidenceStratum {
  dry_evidence_type: DryEvidenceType;
  dry_strength_basis: string;
  label: string;
  criterion?: string | null;
  category?: string | null;
  candidate_count: number;
  direct_count: number;
  derived_count: number;
  assumed_competitive_counts?: AssumedCompetitiveCounts;
  direct: ConcordanceRate;
  including_derived: ConcordanceRate;
}

export interface HeadlineConcordance {
  assumed_competitive_count?: number;
  scope: 'homogeneous_batch' | 'largest_homogeneous_stratum' | 'mixed_unpooled' | 'empty';
  dry_evidence_homogeneous: boolean;
  dry_evidence_type: DryEvidenceType | null;
  dry_strength_basis: string | null;
  wet_tier: 'direct';
  n: number;
  concordant: number;
  discordant: number;
  rate: number | null;
  excluded_dry_evidence_types?: DryEvidenceType[];
  excluded_direct_n?: number;
  tied_dry_evidence_types?: DryEvidenceType[];
  pooled_warning: string | null;
  note: string;
}

export interface TriageResponse {
  folder: string;
  scanned_count: number;
  succeeded_count: number;
  error_count: number;
  errors: Array<{ file: string; error: string }>;
  discovered_count?: number;
  files_truncated?: boolean;
  sidecar_warning_count?: number;
  /** Uncapped tally: `sidecar_warnings` is capped at 24, this is how many there really were. */
  sidecar_warning_total?: number;
  sidecar_warnings_shown?: number;
  sidecar_warnings_suppressed?: number;
  sidecar_warnings_truncated?: boolean;
  sidecar_warnings?: Array<{ file: string; error: string }>;
  model_families?: Record<string, number>;
  sequence_clustering?: { method: string; min_seq_id: number; cluster_count: number; clusters: Array<{ cluster_id: string; size: number; representative: string }> };
  epitope_clustering?: { method: string; threshold: number; cluster_count: number; clusters: Array<{ cluster_id: string; size: number; signature_residues: string[] }> };
  pareto_frontier_paths?: string[];
  veto_reason_presets?: string[];
  /** The declared, overridable potency policy this scan actually used. */
  wet_potency_policy?: {
    affinity_threshold_nm: number;
    affinity_threshold_source: 'default' | 'user';
    affinity_threshold_basis: string;
    affinity_threshold_applies_to: string[];
    /** Always null, deliberately: Kd and Ki are the same quantity for a competitive inhibitor. */
    ki_threshold_nm: null;
    ki_threshold_note: string;
    /** A declared EC50 criterion always carries its scope; there is no default. */
    ec50_criterion: { value_nm: number; readout: string; cell_system: string } | null;
    functional_threshold_nm: number | null;
    functional_threshold_source: 'user' | 'undeclared';
    functional_threshold_applies_to: string[];
    ambiguous_band_factor: number;
    ambiguous_band_source: 'default' | 'user';
    ambiguous_band_defensible_floor: number;
    /** True when the caller chose a width below the documented defensible floor. */
    ambiguous_band_below_floor: boolean;
    ambiguous_band_warning: string | null;
    ambiguous_band_rule: string;
    ic50_conversion: string;
  };
  /** Explicit denominator disclosure so nobody computes a rate on a quietly shrunken set. */
  wet_assessment_summary?: {
    total_candidates: number;
    by_status: Record<string, number>;
    concordance_denominator: number;
    /** Direct Kd/Ki concordance (homogeneous headline only when `dry_evidence_homogeneous` is true). */
    concordance_rate_direct: ConcordanceRate;
    /** Secondary: plus Cheng-Prusoff derived Ki. Never shown alone. */
    concordance_rate_including_derived: ConcordanceRate;
    headline_rate_key: 'concordance_rate_direct' | 'by_dry_evidence_type';
    dry_evidence_homogeneous?: boolean;
    dry_evidence_types?: DryEvidenceType[];
    dry_evidence_counts_all?: Record<string, number>;
    by_dry_evidence_type?: Record<string, DryEvidenceStratum>;
    headline_concordance?: HeadlineConcordance;
    direct_count: number;
    derived_count: number;
    censored_strong_count?: number;
    /** Legacy count over all candidates, including those outside either denominator. */
    assumed_competitive_count: number;
    assumed_competitive_count_scope?: 'all_candidates';
    assumed_competitive_counts?: AssumedCompetitiveCounts;
    missing_dry_evidence_count?: number;
    functional_only_count: number;
    not_assessed_count: number;
    mode_blocked_count: number;
    gated_count: number;
    unmeasured_count: number;
    disclosure: string;
  };
  hotspots: string[];
  candidates: TriageCandidate[];
  ifp_heatmap_svg: string;
}

export interface HistoryItem {
  index: number;
  reason: string;
  timestamp: string;
  active: boolean;
}

export interface CuratedPaperItem {
  paper_id: string;
  pdb_id: string;
  default_template: string;
  title: string;
  citation: string;
  doi: string;
  tag: string;
  is_local: boolean;
  is_active: boolean;
}

export interface PaperResidueMention {
  key: string;
  raw_text: string;
  resname_3?: string | null;
  seq_num: number;
  is_mutation: boolean;
  mut_to_aa1?: string | null;
  mention_count: number;
  pages: number[];
  status: 'verified_contact' | 'in_interface' | 'matched_non_interface' | 'mismatch_resname' | 'not_in_structure';
  chain?: string | null;
  auth_seq_id?: number | null;
  icode?: string;
  structure_resname?: string | null;
  offset_delta?: number | null;
  coord?: [number, number, number] | null;
  buried_sasa_a2?: number | null;
  min_distance?: number | null;
  contacts: Array<{
    id: string;
    kind: string;
    partner_label: string;
    partner_atom: string;
    receptor_label: string;
    receptor_atom: string;
    distance: number;
    badge: string;
  }>;
  note?: string | null;
}

export interface PaperClaimCard {
  id: string;
  page: number;
  sentence: string;
  claimed_kinds: string[];
  claimed_distances: number[];
  verdict:
    | 'confirmed'
    | 'confirmed_kind_only'
    | 'confirmed_wide_tolerance'
    | 'distance_mismatch'
    | 'partial'
    | 'out_of_scope'
    | 'not_checked'
    | 'context_only'
    | 'unverified';
  verdict_badge: string;
  verdict_reason?: string;
  exclusivity_unchecked?: boolean;
  scope_check?: { claimed_a: number; limit_a: number; cutoff_a: number; tolerance_a: number; kind: string; kind_stated: boolean } | null;
  /** Non-empty when parts of the sentence have different verdicts; the card then carries the weakest one. */
  mixed_parts?: Array<{ verdict: string; badge: string; reason: string }>;
  section?: string;
  sentence_class?: 'claim' | 'negation' | 'other';
  class_evidence?: string[];
  claimed_uncertainties?: Array<number | null>;
  unread_quantities?: string[];
  extraction_warnings?: string[];
  distance_check?: {
    claimed_a: number;
    claimed_uncertainty_a?: number | null;
    measured_a: number;
    delta_a: number;
    tolerance_a?: number;
    effective_tolerance_a?: number;
    within_tolerance?: boolean;
    water_legs?: number[] | null;
  } | null;
  inline_spans: Array<{ start: number; end: number; raw: string; residue_key: string }>;
  residue_keys: string[];
  matched_contacts: Array<{ id: string; kind: string; pair_label: string; distance: number }>;
}

export interface PaperAnalysisResult {
  source_kind: 'pdf' | 'text' | 'curated';
  paper_id?: string | null;
  title: string;
  citation?: string | null;
  doi?: string | null;
  filename?: string | null;
  extraction_status: 'ok' | 'encrypted' | 'scanned_or_custom_encoding' | 'curated';
  extraction_notice?: string | null;
  page_count: number;
  word_count: number;
  active_structure_name?: string | null;
  active_numbering: 'auth' | 'label';
  detected_offset?: { delta: number; matched_count: number; note: string } | null;
  pdb_ids: Array<{
    pdb_id: string;
    mentions: number;
    high_confidence: boolean;
    pages: number[];
    context_snippet: string;
    is_bundled: boolean;
    is_cached?: boolean;
    is_active: boolean;
  }>;
  summary: {
    total_residues: number;
    verified_contact: number;
    in_interface: number;
    matched_non_interface: number;
    mismatch_resname: number;
    not_in_structure: number;
    claims_total: number;
    // One counter per verdict; together they add up to claims_total
    claims_confirmed_with_distance: number;
    claims_confirmed_kind_only: number;
    claims_confirmed_wide_tolerance: number;
    claims_mismatch: number;
    claims_partial: number;
    claims_out_of_scope: number;
    claims_not_checked: number;
    claims_unverified: number;
    claims_context_only: number;
    confirmed_rate: { n: number; of: number; rate: number | null };
    confirmed_rate_including_kind_only: { n: number; of: number; rate: number | null };
    claims_beyond_limit?: number;
    definition_sentences_excluded?: number;
  };
  residues: PaperResidueMention[];
  claims: PaperClaimCard[];
  excluded_sentences?: Array<{ page: number; section: string; sentence: string; class_evidence: string[] }>;
}

export interface StudioStatePayload {
  loaded: boolean;
  structure_revision: number;
  spec: {
    template_id: string;
    palette: string;
    numbering: 'auth' | 'label';
    receptor_chain: string | null;
    receptor_chains?: string[];
    partner_chain: string | null;
    partner_chains?: string[];
    partner_resname: string | null;
    partner_auth_seq?: number | null;
    partner_icode?: string;
    postprocessing: PostprocessingSpec;
    layers: Record<string, any>;
    interactions: Record<string, any>;
    annotations: {
      show_residue_labels: boolean;
      show_distance_badges: boolean;
      show_scale_bar?: boolean;
      max_labels?: number;
      label_overrides: Record<string, { id: string; dx: number; dy: number; hidden: boolean; custom_text?: string | null }>;
      layout_2d_overrides?: Record<string, { x: number; y: number }>;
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
    saved_scenes?: SavedScene[];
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
    model_count?: number;
    has_bioassembly?: boolean;
    bioassembly_id?: string | null;
    bioassembly_chain_count?: number;
    active_assembly_mode?: 'asu' | 'bioassembly';
    plddt_detected: boolean;
    confidence_metrics: Record<string, any>;
    has_pae: boolean;
    chains: Array<{
      auth_asym_id: string;
      role: string;
      polymer_length: number;
      is_cyclic: boolean;
      nonstandard_residues: string[];
      ligands: Array<{ resname: string; auth_seq_id: number; icode?: string; heavy_atoms: number; tier?: number }>;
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
        bfactor: number | null;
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
  active_diff?: {
    summary: Record<string, any>;
    variant_path?: string | null;
    diff_contacts: any[];
    residue_sasa_deltas: any[];
  } | null;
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
    items?: HistoryItem[];
  };
  mod_db: {
    available: boolean;
    merged_modifications?: number;
    scout_methods?: number;
  };
  paper_analysis?: PaperAnalysisResult | null;
}
