import { CuratedPaperItem, PaperAnalysisResult, StudioStatePayload, TriageResponse } from '../types/studio';

function getSessionToken(): string {
  const meta = document.querySelector('meta[name="figmol-token"]');
  return meta?.getAttribute('content') ?? '';
}

function authHeaders(extra: Record<string, string> = {}): Record<string, string> {
  const token = getSessionToken();
  return token ? { 'X-FigMOL-Token': token, ...extra } : extra;
}

function structureHeaders(revision?: number): Record<string, string> {
  return revision == null ? {} : { 'X-FigMOL-Structure-Revision': String(revision) };
}

async function apiJson<T>(url: string, init?: RequestInit): Promise<T> {
  const resp = await fetch(url, {
    ...init,
    headers: {
      'Content-Type': 'application/json',
      ...authHeaders(),
      ...(init?.headers as Record<string, string> | undefined),
    },
  });
  if (!resp.ok) {
    const body = await resp.text();
    let msg = body;
    try {
      const parsed = JSON.parse(body);
      msg = parsed.detail || body;
    } catch {
      /* ignore */
    }
    throw new Error(msg || `HTTP ${resp.status}`);
  }
  return (await resp.json()) as T;
}

export const studioApi = {
  getState: () => apiJson<StudioStatePayload>('/api/state'),
  listBenchmarks: () => apiJson<{ benchmarks: Array<{ name: string; path: string }> }>('/api/benchmarks'),
  openStructure: (body: {
    path_or_id: string;
    template_id?: string | null;
    mobile_path_or_id?: string | null;
  }) => apiJson<StudioStatePayload>('/api/open', { method: 'POST', body: JSON.stringify(body) }),
  uploadFile: async (file: File): Promise<StudioStatePayload> => {
    const fd = new FormData();
    fd.append('file', file);
    const resp = await fetch('/api/upload', {
      method: 'POST',
      headers: authHeaders(),
      body: fd,
    });
    if (!resp.ok) throw new Error(await resp.text());
    return (await resp.json()) as StudioStatePayload;
  },
  applyTemplate: (template_id: string, preserve_camera = false) =>
    apiJson<StudioStatePayload>('/api/template', {
      method: 'POST',
      body: JSON.stringify({ template_id, preserve_camera }),
    }),
  saveTemplate: (body: { recipe_id: string; name: string; description?: string }) =>
    apiJson<{ saved_path: string; yaml: string }>('/api/save-template', {
      method: 'POST',
      body: JSON.stringify(body),
    }),
  nlCommand: (text: string) =>
    apiJson<StudioStatePayload>('/api/nl', { method: 'POST', body: JSON.stringify({ text }) }),
  applyPatch: (reason: string, updates: Record<string, any>, structureRevision?: number) =>
    apiJson<StudioStatePayload>('/api/patch', {
      method: 'POST',
      headers: structureHeaders(structureRevision),
      body: JSON.stringify({ reason, updates }),
    }),
  updateLabelOverride: (label_id: string, dx: number, dy: number, hidden = false) =>
    apiJson<StudioStatePayload>('/api/label-override', {
      method: 'POST',
      body: JSON.stringify({ label_id, dx, dy, hidden }),
    }),
  undo: (revision?: number) => apiJson<StudioStatePayload>('/api/undo', { method: 'POST', headers: structureHeaders(revision) }),
  redo: (revision?: number) => apiJson<StudioStatePayload>('/api/redo', { method: 'POST', headers: structureHeaders(revision) }),
  computeOverlaySvg: (body: {
    projected_primary: Record<string, number[]>;
    projected_overview?: Record<string, number[]> | null;
    inset_box_px?: number[] | null;
    dpi_override?: number | null;
    background_override?: string | null;
  }) =>
    apiJson<{ svg: string; labels: Array<{ id: string; text: string; x: number; y: number; ax: number; ay: number; bw: number; bh: number }> }>(
      '/api/overlay-svg',
      { method: 'POST', body: JSON.stringify(body) },
    ),
  queryModifications: (chain: string, auth_seq_id: number, goal = '') =>
    apiJson<any>(
      `/api/modifications?chain=${encodeURIComponent(chain)}&auth_seq_id=${auth_seq_id}&goal=${encodeURIComponent(goal)}`,
    ),
  exportBoltz2Yaml: async (chain: string, auth_seq_id: number, ccd_code = 'AIB'): Promise<string> => {
    const resp = await fetch('/api/modifications/boltz2-yaml', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json', ...authHeaders() },
      body: JSON.stringify({ chain, auth_seq_id, ccd_code }),
    });
    if (!resp.ok) throw new Error(await resp.text());
    return await resp.text();
  },
  runBatchTriage: (body: { folder?: string | null; anchor_residues?: string[]; max_files?: number; recursive?: boolean }) =>
    apiJson<TriageResponse>('/api/batch/triage', { method: 'POST', body: JSON.stringify(body) }),
  exportBatchTriageCsv: async (body: { folder?: string | null; anchor_residues?: string[] }): Promise<string> => {
    const resp = await fetch('/api/batch/triage-csv', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json', ...authHeaders() },
      body: JSON.stringify(body),
    });
    if (!resp.ok) throw new Error(await resp.text());
    return await resp.text();
  },
  exportStandaloneHtml: async (stem = 'figmol_share'): Promise<string> => {
    const resp = await fetch('/api/export-html', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json', ...authHeaders() },
      body: JSON.stringify({ stem }),
    });
    if (!resp.ok) throw new Error(await resp.text());
    return await resp.text();
  },
  // Live camera settles use record_history=false and return a tiny ack (no payload recompute).
  updateCamera: (pose: Record<string, any>, is_overview = false, record_history = false) =>
    apiJson<Record<string, any>>('/api/camera', {
      method: 'POST',
      body: JSON.stringify({ pose, is_overview, record_history }),
    }),
  exportContactsTable: async (fmt: 'csv' | 'tsv' | 'markdown' = 'csv', signal?: AbortSignal): Promise<string> => {
    const resp = await fetch('/api/interactions/table', {
      method: 'POST',
      signal,
      headers: { 'Content-Type': 'application/json', ...authHeaders() },
      body: JSON.stringify({ fmt }),
    });
    if (!resp.ok) throw new Error(await resp.text());
    return await resp.text();
  },
  createWithinSelection: (body: {
    name: string;
    radius_angstrom: number;
    representation: string;
    color: string;
    opacity?: number;
  }) => apiJson<StudioStatePayload>('/api/selection/within', { method: 'POST', body: JSON.stringify(body) }),
  superposeStructure: (mobile_path_or_id: string) =>
    apiJson<StudioStatePayload>('/api/superpose', { method: 'POST', body: JSON.stringify({ mobile_path_or_id }) }),
  superposeUpload: async (file: File): Promise<StudioStatePayload> => {
    const fd = new FormData();
    fd.append('file', file);
    const resp = await fetch('/api/superpose-upload', {
      method: 'POST',
      headers: authHeaders(),
      body: fd,
    });
    if (!resp.ok) throw new Error(await resp.text());
    return (await resp.json()) as StudioStatePayload;
  },
  exportEscapeHatch: async (fmt: 'pml' | 'cxc'): Promise<string> => {
    const resp = await fetch(`/api/escape-hatch/${fmt}`, {
      method: 'GET',
      headers: authHeaders(),
    });
    if (!resp.ok) throw new Error(await resp.text());
    return await resp.text();
  },
  updateTriageLedger: (body: {
    folder: string;
    candidate_key: string;
    decision: 'accept' | 'hold' | 'veto' | 'unreviewed';
    reasons?: string[];
    note?: string;
    starred?: boolean;
  }) => apiJson<{ ok: boolean; entry: any }>('/api/triage/ledger', { method: 'POST', body: JSON.stringify(body) }),
  exportShortlistFasta: async (body: {
    folder?: string | null;
    anchor_residues?: string[];
    only_accepted_or_starred?: boolean;
    top_n?: number;
  }): Promise<string> => {
    const resp = await fetch('/api/batch/triage-fasta', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json', ...authHeaders() },
      body: JSON.stringify(body),
    });
    if (!resp.ok) throw new Error(await resp.text());
    return await resp.text();
  },
  diffInteractions: (variant_path_or_id: string) =>
    apiJson<any>('/api/interactions/diff', { method: 'POST', body: JSON.stringify({ variant_path_or_id }) }),
  overlayDiff3d: (variant_path_or_id: string) =>
    apiJson<StudioStatePayload>('/api/diff/overlay-3d', {
      method: 'POST',
      body: JSON.stringify({ variant_path_or_id }),
    }),
  clearDiff3d: () => apiJson<StudioStatePayload>('/api/diff/clear-3d', { method: 'POST' }),
  switchAssembly: (mode: 'asu' | 'bioassembly') =>
    apiJson<StudioStatePayload>('/api/assembly', { method: 'POST', body: JSON.stringify({ mode }) }),
  exportPptx: async (
    figure_png_base64: string,
    stem = 'figmol_slides',
    background_override?: string | null,
  ): Promise<Blob> => {
    const resp = await fetch('/api/export-pptx', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json', ...authHeaders() },
      body: JSON.stringify({ figure_png_base64, stem, background_override: background_override ?? null }),
    });
    if (!resp.ok) throw new Error(await resp.text());
    return await resp.blob();
  },
  exportPdf: async (body: {
    layer_3d_png_base64: string;
    svg: string;
    stem?: string;
    include_sheet?: boolean;
    transparent_bg?: boolean;
    background_override?: string | null;
  }): Promise<Blob> => {
    const resp = await fetch('/api/export-pdf', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json', ...authHeaders() },
      body: JSON.stringify(body),
    });
    if (!resp.ok) throw new Error(await resp.text());
    return await resp.blob();
  },
  listCuratedPapers: () => apiJson<{ papers: CuratedPaperItem[] }>('/api/paper/curated'),
  openCuratedPaper: (paper_id: string, open_structure = true) =>
    apiJson<{ paper: PaperAnalysisResult; state?: StudioStatePayload | null }>(
      `/api/paper/curated/${encodeURIComponent(paper_id)}`,
      { method: 'POST', body: JSON.stringify({ open_structure }) },
    ),
  analyzePaperPdf: async (file: File): Promise<PaperAnalysisResult> => {
    const resp = await fetch('/api/paper/analyze-pdf', {
      method: 'POST',
      headers: {
        'Content-Type': 'application/pdf',
        'X-FigMOL-Filename': encodeURIComponent(file.name || 'paper.pdf'),
        ...authHeaders(),
      },
      body: file,
    });
    if (!resp.ok) throw new Error(await resp.text());
    return (await resp.json()) as PaperAnalysisResult;
  },
  analyzePaperText: (text: string, title = 'Paper Excerpt') =>
    apiJson<PaperAnalysisResult>('/api/paper/analyze-text', {
      method: 'POST',
      body: JSON.stringify({ text, title }),
    }),
  regroundPaper: () =>
    apiJson<{ active: boolean; paper?: PaperAnalysisResult | null }>('/api/paper/reground', { method: 'POST' }),
  updateLayout2dOverride: (node_id: string, x: number, y: number) =>
    apiJson<StudioStatePayload>('/api/layout2d-override', { method: 'POST', body: JSON.stringify({ node_id, x, y }) }),
  importLayout2dOverrides: (overrides: Record<string, { x: number; y: number }>) =>
    apiJson<StudioStatePayload>('/api/layout2d-import', { method: 'POST', body: JSON.stringify({ overrides }) }),
  runStructLint: (clash_overlap = 0.4) => apiJson<any>(`/api/struct/lint?clash_overlap=${clash_overlap}`),
  runStructFix: (body: { out_dir: string; stem?: string; strip_waters?: boolean; strip_buffers?: boolean; strip_altlocs?: boolean }) =>
    apiJson<any>('/api/struct/fix', { method: 'POST', body: JSON.stringify(body) }),
  runDevelopability: (target_chain?: string | null) =>
    apiJson<any>('/api/developability', { method: 'POST', body: JSON.stringify({ target_chain: target_chain ?? null }) }),
  listPeptideMonomers: (query = '', limit = 60) =>
    apiJson<{ clean_edition: boolean; db_stats: any; monomers: any[] }>(
      `/api/peptide/monomers?query=${encodeURIComponent(query)}&limit=${limit}`,
    ),
  compilePeptideCofold: (spec: Record<string, any>) =>
    apiJson<any>('/api/peptide/compile', { method: 'POST', body: JSON.stringify({ spec }) }),
  auditPeptideStructure: (peptide_chain?: string | null, expected_spec?: Record<string, any> | null) =>
    apiJson<any>('/api/peptide/audit', {
      method: 'POST',
      body: JSON.stringify({ peptide_chain: peptide_chain ?? null, expected_spec: expected_spec ?? null }),
    }),
  detectPockets: (receptor_chain?: string | null) =>
    apiJson<any>(`/api/plugins/pockets${receptor_chain ? `?receptor_chain=${encodeURIComponent(receptor_chain)}` : ''}`),
};
