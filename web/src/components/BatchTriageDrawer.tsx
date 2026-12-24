import React, { useState } from 'react';
import { Download, FolderSearch, Star, X } from 'lucide-react';
import { studioApi } from '../api/client';
import { TriageCandidate, TriageResponse } from '../types/studio';

interface Props {
  lang: 'zh' | 'en';
  triageData: TriageResponse | null;
  activeCandidatePath: string | null;
  starredPaths: Set<string>;
  onToggleStar: (path: string) => void;
  onResult: (res: TriageResponse) => void;
  onSelectCandidate: (cand: TriageCandidate) => void;
  onClose: () => void;
}

export function BatchTriageDrawer({
  lang,
  triageData,
  activeCandidatePath,
  starredPaths,
  onToggleStar,
  onResult,
  onSelectCandidate,
  onClose,
}: Props) {
  const [folder, setFolder] = useState('');
  const [anchors, setAnchors] = useState('');
  const [loading, setLoading] = useState(false);
  const [err, setErr] = useState<string | null>(null);
  const [showHeatmap, setShowHeatmap] = useState(false);

  const runScan = async () => {
    setLoading(true);
    setErr(null);
    try {
      const anchorList = anchors
        .split(',')
        .map((s) => s.trim())
        .filter(Boolean);
      const res = await studioApi.runBatchTriage({
        folder: folder.trim() || null,
        anchor_residues: anchorList,
      });
      onResult(res);
    } catch (e: any) {
      setErr(e?.message || 'Scan failed');
    } finally {
      setLoading(false);
    }
  };

  const downloadText = (filename: string, content: string, mime: string) => {
    const blob = new Blob([content], { type: mime });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = filename;
    a.click();
    URL.revokeObjectURL(a.href);
  };

  const handleDownloadCsv = async () => {
    if (!triageData) return;
    const csv = await studioApi.exportBatchTriageCsv({
      folder: triageData.folder,
      anchor_residues: anchors
        .split(',')
        .map((s) => s.trim())
        .filter(Boolean),
    });
    downloadText('triage_summary.csv', csv, 'text/csv;charset=utf-8');
  };

  return (
    <div className="h-full flex flex-col bg-white">
      <div className="flex items-center justify-between px-4 py-3 border-b border-slate-200">
        <div className="flex items-center gap-2">
          <FolderSearch className="w-4 h-4 text-sky-600" />
          <h3 className="text-sm font-bold text-slate-900">
            {lang === 'zh' ? '批量候选分诊台 · IFP 矩阵' : 'Batch Pose Triage & IFP'}
          </h3>
        </div>
        <button onClick={onClose} className="p-1 rounded hover:bg-slate-100 text-slate-500">
          <X className="w-4 h-4" />
        </button>
      </div>

      <div className="p-3 border-b border-slate-200 space-y-2 bg-slate-50/70">
        <input
          value={folder}
          onChange={(e) => setFolder(e.target.value)}
          placeholder={lang === 'zh' ? '本地文件夹路径（留空默认扫描内置基准集）' : 'Local folder path (blank = built-in benchmarks)'}
          className="w-full px-2.5 py-1.5 text-xs rounded-lg border border-slate-200 bg-white focus:outline-none focus:ring-2 ring-sky-500"
        />
        <div className="flex gap-1.5">
          <input
            value={anchors}
            onChange={(e) => setAnchors(e.target.value)}
            placeholder={lang === 'zh' ? '关键热点锚点（可选，如 Tyr56,Met769）' : 'Anchor hotspots (optional: Tyr56,Met769)'}
            className="flex-1 px-2.5 py-1.5 text-xs rounded-lg border border-slate-200 bg-white focus:outline-none focus:ring-2 ring-sky-500"
          />
          <button
            onClick={runScan}
            disabled={loading}
            className="px-3 py-1.5 rounded-lg text-xs font-bold bg-slate-900 text-white hover:bg-slate-800 disabled:opacity-50"
          >
            {loading ? (lang === 'zh' ? '扫描中…' : 'Scanning…') : lang === 'zh' ? '扫描排序' : 'Scan'}
          </button>
        </div>
        {err && <p className="text-[11px] text-rose-600 font-medium">{err}</p>}
        {triageData && (
          <div className="flex items-center justify-between text-[11px] text-slate-600 pt-1">
            <span>
              {lang === 'zh'
                ? `已评 ${triageData.succeeded_count} 个结构 · 按 J/K 键秒切`
                : `Ranked ${triageData.succeeded_count} poses · Press J/K to flip`}
            </span>
            <div className="flex items-center gap-1.5">
              <button
                onClick={() => setShowHeatmap((v) => !v)}
                className="px-2 py-0.5 rounded bg-sky-50 text-sky-700 border border-sky-200 font-semibold"
              >
                {showHeatmap ? (lang === 'zh' ? '列表' : 'Table') : 'IFP SVG'}
              </button>
              <button
                onClick={handleDownloadCsv}
                className="inline-flex items-center gap-1 px-2 py-0.5 rounded bg-white border border-slate-200 font-semibold hover:bg-slate-50"
              >
                <Download className="w-3 h-3" /> CSV
              </button>
              <button
                onClick={() => downloadText('ifp_heatmap.svg', triageData.ifp_heatmap_svg, 'image/svg+xml')}
                className="inline-flex items-center gap-1 px-2 py-0.5 rounded bg-white border border-slate-200 font-semibold hover:bg-slate-50"
              >
                <Download className="w-3 h-3" /> SVG
              </button>
            </div>
          </div>
        )}
      </div>

      <div className="flex-1 overflow-y-auto p-3">
        {!triageData ? (
          <div className="text-center py-10 text-xs text-slate-500 space-y-2">
            <p className="font-semibold text-slate-700">
              {lang === 'zh' ? '批量筛 Boltz-2 / AF3 / BindCraft 候选结构' : 'Triage Boltz-2 / AF3 / BindCraft folders'}
            </p>
            <p>
              {lang === 'zh'
                ? '点击上方「扫描排序」自动计算 ipSAE、pDockQ2、ΔSASA、空间冲突与 2D 互作指纹热图。'
                : 'Click Scan to compute ipSAE, pDockQ2, ΔSASA, clashes, and a publication IFP heatmap.'}
            </p>
          </div>
        ) : showHeatmap ? (
          <div
            className="border border-slate-200 rounded-xl p-2 bg-white overflow-x-auto"
            dangerouslySetInnerHTML={{ __html: triageData.ifp_heatmap_svg }}
          />
        ) : (
          <div className="space-y-1.5">
            {triageData.candidates.map((c) => {
              const active = activeCandidatePath === c.path;
              const starred = starredPaths.has(c.path);
              return (
                <div
                  key={c.path}
                  onClick={() => onSelectCandidate(c)}
                  className={`p-2.5 rounded-xl border cursor-pointer transition ${
                    active
                      ? 'border-sky-500 bg-sky-50/70 ring-1 ring-sky-400'
                      : 'border-slate-200 bg-white hover:border-slate-300 hover:bg-slate-50/60'
                  }`}
                >
                  <div className="flex items-center justify-between gap-2">
                    <div className="flex items-center gap-1.5 min-w-0">
                      <span className="text-[11px] font-bold text-sky-700 bg-sky-100 px-1.5 py-0.5 rounded">#{c.rank}</span>
                      <span className="text-xs font-bold text-slate-900 truncate">{c.name}</span>
                    </div>
                    <button
                      onClick={(e) => {
                        e.stopPropagation();
                        onToggleStar(c.path);
                      }}
                      className={`p-1 rounded ${starred ? 'text-amber-500' : 'text-slate-300 hover:text-amber-400'}`}
                    >
                      <Star className="w-3.5 h-3.5" fill={starred ? 'currentColor' : 'none'} />
                    </button>
                  </div>
                  <div className="flex flex-wrap items-center gap-1.5 mt-1.5 text-[10.5px]">
                    <span className="px-1.5 py-0.5 rounded bg-slate-900 text-white font-bold">
                      S {c.composite_score.toFixed(2)}
                    </span>
                    <span
                      className={`px-1.5 py-0.5 rounded font-semibold ${
                        c.source_kind === 'predicted'
                          ? 'bg-amber-50 text-amber-800 border border-amber-200'
                          : 'bg-slate-100 text-slate-600'
                      }`}
                    >
                      {c.source_kind === 'predicted' ? 'AI' : 'Exp'}
                    </span>
                    <span className="px-1.5 py-0.5 rounded bg-slate-100 text-slate-700 font-semibold">
                      ΔSASA {c.buried_area_a2.toFixed(0)} Å²
                    </span>
                    {c.ipsae !== null && c.ipsae !== undefined && (
                      <span className="px-1.5 py-0.5 rounded bg-violet-50 text-violet-700 font-semibold">
                        ipSAE {c.ipsae.toFixed(2)}
                      </span>
                    )}
                    {c.anchor_hits > 0 && (
                      <span className="px-1.5 py-0.5 rounded bg-teal-50 text-teal-800 border border-teal-200 font-semibold">
                        Anchor ×{c.anchor_hits}
                      </span>
                    )}
                    <span className="px-1.5 py-0.5 rounded bg-sky-50 text-sky-700 font-semibold">
                      HB {c.hbonds} · SB {c.salt_bridges} · π {c.pi_stacking}
                    </span>
                    <span
                      className={`px-1.5 py-0.5 rounded font-semibold ${
                        c.steric_clashes > 0 ? 'bg-rose-50 text-rose-700' : 'bg-emerald-50 text-emerald-700'
                      }`}
                    >
                      {c.steric_clashes > 0 ? `Clash ${c.steric_clashes}` : '0 Clash'}
                    </span>
                  </div>
                </div>
              );
            })}
          </div>
        )}
      </div>
    </div>
  );
}
