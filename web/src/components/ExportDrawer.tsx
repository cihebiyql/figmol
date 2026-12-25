import React, { useState } from 'react';
import { Check, Copy, FileCode2, Film, Presentation, Table2, Terminal } from 'lucide-react';
import { StudioStatePayload } from '../types/studio';
import { Lang, StudioStrings } from './i18n';

interface Props {
  state: StudioStatePayload;
  lang: Lang;
  t: StudioStrings;
  busy: boolean;
  exportDpi: number;
  copiedKey: string | null;
  recordingPct: number | null;
  onChangeDpi: (dpi: number) => void;
  onDownload3DAndSvg: () => void;
  onDownloadPptx: () => void;
  onRecordTurntable: (durationSec: number) => void;
  onDownloadStandaloneHtml: () => void;
  onContactsTable: (fmt: 'csv' | 'markdown') => void;
  onDownloadEscapeHatch: (fmt: 'pml' | 'cxc') => void;
  onCopyText: (key: string, text: string) => void;
}

export function ExportDrawer({
  state,
  lang,
  t,
  busy,
  exportDpi,
  copiedKey,
  recordingPct,
  onChangeDpi,
  onDownload3DAndSvg,
  onDownloadPptx,
  onRecordTurntable,
  onDownloadStandaloneHtml,
  onContactsTable,
  onDownloadEscapeHatch,
  onCopyText,
}: Props) {
  const [videoSec, setVideoSec] = useState<6 | 10>(6);
  const isRecording = recordingPct !== null && recordingPct < 100;

  return (
    <>
      <div className="space-y-2">
        <div className="font-semibold text-slate-700">{t.exportResTitle}</div>
        <div className="flex gap-2">
          {[300, 600].map((d) => (
            <button
              key={d}
              onClick={() => onChangeDpi(d)}
              className={`flex-1 py-2 rounded-xl border font-semibold cursor-pointer ${
                exportDpi === d ? 'bg-slate-900 text-white border-slate-900' : 'bg-white border-slate-200 text-slate-700'
              }`}
            >
              {d} DPI {d === 600 ? t.dpiPrint : t.dpiCommon}
            </button>
          ))}
        </div>

        <button
          data-testid="btn-export-composite"
          disabled={!state.loaded || busy || isRecording}
          onClick={onDownload3DAndSvg}
          className="w-full py-2.5 rounded-xl bg-sky-600 hover:bg-sky-700 text-white font-semibold disabled:opacity-40 cursor-pointer"
        >
          {lang === 'zh' ? '下载完整 a+b 合成论文图 PNG + 可编辑 SVG' : 'Download Composite a+b PNG + Editable SVG'}
        </button>

        {/* v0.4.0 Native Editable PowerPoint (.pptx) Slide Deck */}
        <button
          data-testid="btn-export-pptx"
          disabled={!state.loaded || busy || isRecording}
          onClick={onDownloadPptx}
          className="w-full py-2.5 rounded-xl bg-amber-600 hover:bg-amber-700 text-white font-semibold disabled:opacity-40 cursor-pointer flex items-center justify-center gap-1.5"
        >
          <Presentation className="w-3.5 h-3.5" />
          {lang === 'zh'
            ? `一键导出可编辑组会 PPTX（含附表 S1${state.active_diff ? ' + Δ-Diff 页' : ''}）`
            : `Export Editable PowerPoint (.pptx${state.active_diff ? ' + Δ-Diff' : ''})`}
        </button>

        {/* v0.4.0 Local 360° Smooth Turntable Video (.webm) */}
        <div className="p-2.5 rounded-xl border border-indigo-200/90 bg-indigo-50/50 space-y-2">
          <div className="flex items-center justify-between">
            <span className="font-semibold text-indigo-950 flex items-center gap-1.5 text-[11.5px]">
              <Film className="w-3.5 h-3.5 text-indigo-600" />
              {lang === 'zh' ? '360° 丝滑旋转展示视频 (.webm)' : '360° Smooth Turntable Video (.webm)'}
            </span>
            <div className="inline-flex rounded-lg border border-indigo-200 bg-white p-0.5 text-[10px] font-semibold">
              {([6, 10] as const).map((s) => (
                <button
                  key={s}
                  onClick={() => setVideoSec(s)}
                  disabled={isRecording}
                  className={`px-2 py-0.5 rounded-md cursor-pointer transition ${
                    videoSec === s ? 'bg-indigo-600 text-white' : 'text-slate-600 hover:text-indigo-700'
                  }`}
                >
                  {s}s
                </button>
              ))}
            </div>
          </div>
          <button
            data-testid="btn-export-turntable"
            disabled={!state.loaded || busy || isRecording}
            onClick={() => onRecordTurntable(videoSec)}
            className="w-full py-2 rounded-lg bg-indigo-600 hover:bg-indigo-700 text-white font-semibold disabled:opacity-40 cursor-pointer text-[11.5px] transition"
          >
            {isRecording
              ? lang === 'zh'
                ? `正在纯本地录制 360° 旋转… ${recordingPct}%`
                : `Recording 360° turntable… ${recordingPct}%`
              : lang === 'zh'
                ? `录制 ${videoSec} 秒 360° 视频（可直接插 PPT / 论文补充视频）`
                : `Record ${videoSec}s 360° Video (PPT / Supplementary Movie)`}
          </button>
          {isRecording && (
            <div className="w-full h-1.5 rounded-full bg-indigo-200 overflow-hidden">
              <div
                className="h-full bg-indigo-600 transition-all duration-150"
                style={{ width: `${Math.max(4, recordingPct ?? 0)}%` }}
              />
            </div>
          )}
        </div>

        <button
          data-testid="btn-export-html"
          disabled={!state.loaded || busy || isRecording}
          onClick={onDownloadStandaloneHtml}
          className="w-full py-2.5 rounded-xl bg-emerald-600 hover:bg-emerald-700 text-white font-semibold disabled:opacity-40 cursor-pointer flex items-center justify-center gap-1.5"
        >
          <FileCode2 className="w-3.5 h-3.5" />
          {lang === 'zh' ? '导出单文件离线交互式 HTML（发导师/审稿人）' : 'Export Single-File Offline Interactive HTML'}
        </button>

        <div className="flex gap-2">
          <button
            disabled={!state.loaded || busy}
            onClick={() => onContactsTable('csv')}
            className="flex-1 py-2 rounded-xl border border-slate-200 bg-white hover:border-sky-400 hover:text-sky-700 text-slate-700 font-semibold disabled:opacity-40 cursor-pointer flex items-center justify-center gap-1.5 transition"
          >
            <Table2 className="w-3.5 h-3.5" />
            {lang === 'zh' ? '附表 S1 · CSV' : 'Table S1 · CSV'}
          </button>
          <button
            disabled={!state.loaded || busy}
            onClick={() => onContactsTable('markdown')}
            className="flex-1 py-2 rounded-xl border border-slate-200 bg-white hover:border-sky-400 hover:text-sky-700 text-slate-700 font-semibold disabled:opacity-40 cursor-pointer flex items-center justify-center gap-1.5 transition"
          >
            <Copy className="w-3.5 h-3.5" />
            {lang === 'zh' ? '附表 S1 · Markdown' : 'Table S1 · Markdown'}
          </button>
        </div>

        <div className="flex gap-2">
          <button
            disabled={!state.loaded || busy}
            onClick={() => onDownloadEscapeHatch('pml')}
            className="flex-1 py-1.5 rounded-xl border border-slate-200 bg-slate-50 hover:border-sky-400 hover:bg-white text-slate-700 font-semibold disabled:opacity-40 cursor-pointer text-[11px] transition"
          >
            {lang === 'zh' ? '导出 PyMOL (.pml)' : 'PyMOL (.pml)'}
          </button>
          <button
            disabled={!state.loaded || busy}
            onClick={() => onDownloadEscapeHatch('cxc')}
            className="flex-1 py-1.5 rounded-xl border border-slate-200 bg-slate-50 hover:border-sky-400 hover:bg-white text-slate-700 font-semibold disabled:opacity-40 cursor-pointer text-[11px] transition"
          >
            {lang === 'zh' ? '导出 ChimeraX (.cxc)' : 'ChimeraX (.cxc)'}
          </button>
        </div>
        <p className="text-[10.5px] text-slate-400 leading-relaxed">
          {lang === 'zh'
            ? '附表含：类型 / 伙伴 / 受体 / 距离 Å / 供体·受体角度 / 证据等级 / 埋藏 ΔSASA / pLDDT / 桥联水。'
            : 'Columns: type, partner, receptor, distance Å, donor & acceptor angles, evidence level, buried ΔSASA, pLDDT, bridging water.'}
        </p>
      </div>

      {state.methods_snippet && (
        <div className="space-y-1.5 pt-2 border-t border-slate-200/80">
          <div className="flex items-center justify-between">
            <span className="font-semibold text-slate-700">{t.methodsTitle}</span>
            <button
              onClick={() => onCopyText('methods', state.methods_snippet!)}
              className="text-sky-600 flex items-center gap-1 cursor-pointer"
            >
              {copiedKey === 'methods' ? <Check className="w-3 h-3" /> : <Copy className="w-3 h-3" />}
              {t.copy}
            </button>
          </div>
          <p className="p-2.5 rounded-xl bg-slate-50 border border-slate-200 text-[11px] text-slate-600 leading-relaxed">
            {state.methods_snippet}
          </p>
        </div>
      )}

      {state.equivalent_cli && (
        <div className="space-y-1.5 pt-2 border-t border-slate-200/80">
          <div className="flex items-center justify-between">
            <span className="font-semibold text-slate-700 flex items-center gap-1">
              <Terminal className="w-3.5 h-3.5" /> {t.cliTitle}
            </span>
            <button
              onClick={() => onCopyText('cli', state.equivalent_cli!)}
              className="text-sky-600 flex items-center gap-1 cursor-pointer"
            >
              {copiedKey === 'cli' ? <Check className="w-3 h-3" /> : <Copy className="w-3 h-3" />}
              {t.copy}
            </button>
          </div>
          <pre className="p-2.5 rounded-xl bg-slate-900 text-sky-200 text-[10px] whitespace-pre-wrap break-all leading-relaxed">
            {state.equivalent_cli}
          </pre>
        </div>
      )}

      <div className="space-y-1.5 pt-2 border-t border-slate-200/80">
        <div className="font-semibold text-slate-700">{t.mcpTitle}</div>
        <pre className="p-2.5 rounded-xl bg-slate-900 text-emerald-300 text-[10px] overflow-x-auto">
          {`${t.mcpComment}\nfigmol mcp install workbuddy`}
        </pre>
      </div>
    </>
  );
}
