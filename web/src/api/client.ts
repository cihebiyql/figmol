import { StudioStatePayload, TriageResponse } from '../types/studio';

function getSessionToken(): string {
  const meta = document.querySelector('meta[name="figmol-token"]');
  return meta?.getAttribute('content') ?? '';
}

function authHeaders(extra: Record<string, string> = {}): Record<string, string> {
  const token = getSessionToken();
  return token ? { 'X-FigMOL-Token': token, ...extra } : extra;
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
  applyPatch: (reason: string, updates: Record<string, any>) =>
    apiJson<StudioStatePayload>('/api/patch', { method: 'POST', body: JSON.stringify({ reason, updates }) }),
  updateLabelOverride: (label_id: string, dx: number, dy: number, hidden = false) =>
    apiJson<StudioStatePayload>('/api/label-override', {
      method: 'POST',
      body: JSON.stringify({ label_id, dx, dy, hidden }),
    }),
  undo: () => apiJson<StudioStatePayload>('/api/undo', { method: 'POST' }),
  redo: () => apiJson<StudioStatePayload>('/api/redo', { method: 'POST' }),
  computeOverlaySvg: (body: {
    projected_primary: Record<string, number[]>;
    projected_overview?: Record<string, number[]> | null;
    inset_box_px?: number[] | null;
    dpi_override?: number | null;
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
  updateCamera: (pose: Record<string, any>, is_overview = false) =>
    apiJson<{ ok: boolean }>('/api/camera', {
      method: 'POST',
      body: JSON.stringify({ pose, is_overview }),
    }),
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
};
