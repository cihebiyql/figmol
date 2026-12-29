import React, { useState } from 'react';
import {
  Check,
  Copy,
  FileCode2,
  FileSpreadsheet,
  FileText,
  Film,
  Presentation,
  Sparkles,
  Table2,
  Terminal,
} from 'lucide-react';
import { StudioStatePayload } from '../types/studio';
import { Lang, StudioStrings, isDarkHex } from './i18n';

interface Props {
  state: StudioStatePayload;
  lang: Lang;
  t: StudioStrings;
  busy: boolean;
  exportDpi: number;
  copiedKey: string | null;
  recordingPct: number | null;
  onChangeDpi: (dpi: number) => void;
  onDownload3DAndSvg: (printWhite?: boolean) => void;
  onDownloadPdf: (includeSheet: boolean, transparentBg?: boolean, printWhite?: boolean) => void;
  onDownloadPptx: (printWhite?: boolean) => void;
  onRecordTurntable: (durationSec: number) => void;
  onDownloadStandaloneHtml: () => void;
  contactsDisabled: boolean;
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
  onDownloadPdf,
  onDownloadPptx,
  onRecordTurntable,
  onDownloadStandaloneHtml,
  contactsDisabled,
  onContactsTable,
  onDownloadEscapeHatch,
  onCopyText,
}: Props) {
  const [videoSec, setVideoSec] = useState<6 | 10>(6);
  const isDarkBg = isDarkHex(state.spec.postprocessing.background || '#FFFFFF');
  // One-click Print-Ready White mode lets Obsidian dark-mode users export white journal figures without flashing UI theme!
  const [printReadyWhite, setPrintReadyWhite] = useState<boolean>(true);
  const [pdfTransparentBg, setPdfTransparentBg] = useState<boolean>(false);
  const effPrintWhite = isDarkBg && printReadyWhite;
  const isRecording = recordingPct !== null && recordingPct < 100;

  return (
    <div className="space-y-4">
      {/* Resolution Segmented Control */}
      <div className="space-y-2">
        <div className="fm-eyebrow">{t.exportResTitle}</div>
        <div className="grid grid-cols-2 gap-0.5 p-0.5 rounded-xl bg-[var(--fm-bg-subtle)] border border-[var(--fm-border-hairline)]">
          {[300, 600].map((d) => (
            <button
              key={d}
              onClick={() => onChangeDpi(d)}
              className={`py-1.5 rounded-lg text-[11.5px] font-semibold fm-num cursor-pointer transition ${
                exportDpi === d
                  ? 'bg-[var(--fm-bg-surface)] text-[var(--fm-ink-primary)] shadow-[var(--fm-shadow-xs)]'
                  : 'text-[var(--fm-ink-secondary)] hover:text-[var(--fm-ink-primary)]'
              }`}
            >
              {d} DPI {d === 600 ? t.dpiPrint : t.dpiCommon}
            </button>
          ))}
        </div>

        {/* One-Click Print-Ready White Switch when working in Obsidian Dark Studio */}
        {isDarkBg && (
          <div className="space-y-1.5 pt-0.5">
            <div className="fm-eyebrow">
              {lang === 'zh' ? '暗色工作台导出背景模式' : 'Dark Studio Export Background'}
            </div>
            <div className="grid grid-cols-2 gap-0.5 p-0.5 rounded-xl bg-[var(--fm-bg-subtle)] border border-[var(--fm-border-hairline)]">
              <button
                type="button"
                aria-pressed={printReadyWhite}
                data-testid="btn-export-bg-white"
                onClick={() => setPrintReadyWhite(true)}
                className={`py-1.5 px-2 rounded-lg text-[11px] font-semibold cursor-pointer transition ${
                  printReadyWhite
                    ? 'bg-[var(--fm-bg-surface)] text-[var(--fm-ink-primary)] shadow-[var(--fm-shadow-xs)]'
                    : 'text-[var(--fm-ink-secondary)] hover:text-[var(--fm-ink-primary)]'
                }`}
              >
                {lang === 'zh' ? '印刷白底 (期刊推荐)' : 'Print-Ready White'}
              </button>
              <button
                type="button"
                aria-pressed={!printReadyWhite}
                data-testid="btn-export-bg-dark"
                onClick={() => setPrintReadyWhite(false)}
                className={`py-1.5 px-2 rounded-lg text-[11px] font-semibold cursor-pointer transition ${
                  !printReadyWhite
                    ? 'bg-[var(--fm-bg-surface)] text-[var(--fm-ink-primary)] shadow-[var(--fm-shadow-xs)]'
                    : 'text-[var(--fm-ink-secondary)] hover:text-[var(--fm-ink-primary)]'
                }`}
              >
                {lang === 'zh' ? '保留曜石黑 (3D+2D)' : 'Keep Obsidian Dark'}
              </button>
            </div>
            <div className="text-[10px] text-[var(--fm-ink-muted)] leading-snug px-0.5">
              {printReadyWhite
                ? lang === 'zh'
                  ? '不改变当前暗色护眼界面，导出 PNG / SVG / PDF / PPTX 自动切换为纯白底出版风格。'
                  : 'Keeps your dark workspace intact while exporting crisp pure-white journal PNG/SVG/PDF/PPTX.'
                : lang === 'zh'
                  ? '3D 与 2D 矢量图同步以曜石黑暗色主题导出，适合深色 PPT 汇报。'
                  : 'Exports cohesive Obsidian dark 3D + 2D vector layout ideal for dark slide decks.'}
            </div>
          </div>
        )}

        {/* Tier 1: Single Authoritative Cobalt Primary CTA */}
        <button
          data-testid="btn-export-composite"
          disabled={!state.loaded || busy || isRecording}
          onClick={() => onDownload3DAndSvg(effPrintWhite)}
          className="w-full py-2.5 px-3 rounded-xl bg-[var(--fm-accent)] hover:bg-[var(--fm-accent-hover)] text-white text-xs font-semibold shadow-[var(--fm-shadow-xs)] disabled:opacity-40 cursor-pointer transition inline-flex items-center justify-center gap-1.5"
        >
          <Sparkles className="w-3.5 h-3.5" />
          {lang === 'zh' ? '下载完整 a+b 合成论文图 PNG + 可编辑 SVG' : 'Download Composite a+b PNG + Editable SVG'}
        </button>
      </div>

      {/* Tier 2: Bespoke Tonal Publication Artifact Cards (Zero Rainbow Wall!) */}
      <div className="space-y-2">
        <div className="fm-eyebrow">{lang === 'zh' ? '论文投稿 · 组会演示 · 审稿人交付' : 'Journal PDF · Presentation · Shareable'}</div>

        {/* Publication Vector PDF & A4 Manuscript Sheet */}
        <div className="rounded-xl bg-[var(--fm-bg-surface)] border border-[var(--fm-border-hairline)] p-2.5 space-y-2 shadow-[var(--fm-shadow-xs)]">
          <div className="flex items-start gap-2.5">
            <div className="w-7 h-7 rounded-lg bg-[var(--fm-danger-bg)] text-[var(--fm-danger-ink)] border border-[var(--fm-danger-border)] flex items-center justify-center shrink-0 mt-0.5">
              <FileText className="w-3.5 h-3.5" />
            </div>
            <div className="min-w-0 flex-1">
              <div className="text-[11.5px] font-semibold text-[var(--fm-ink-primary)]">
                {lang === 'zh' ? '期刊矢量叠加 PDF / A4 审稿单' : 'Publication Vector PDF & A4 Review Sheet'}
              </div>
              <div className="text-[10.5px] text-[var(--fm-ink-muted)] leading-snug mt-0.5">
                {lang === 'zh'
                  ? `精确物理毫米尺寸 · 矢量标注与 2D 互作图 + ${exportDpi} DPI 3D 底图 (Illustrator 分层可编辑)`
                  : `Exact physical mm size · vector labels & 2D map + ${exportDpi} DPI 3D image (layered PDF 1.4)`}
              </div>
            </div>
          </div>
          {(!isDarkBg || effPrintWhite) && (
            <label className="flex items-center justify-between gap-2 px-1 text-[10.5px] text-[var(--fm-ink-secondary)] cursor-pointer select-none">
              <span>
                {lang === 'zh'
                  ? '3D 透明底导出（仅矢量论文图，适合贴入彩色底图）'
                  : 'Transparent 3D background (vector figure only)'}
              </span>
              <input
                type="checkbox"
                checked={pdfTransparentBg}
                onChange={(e) => setPdfTransparentBg(e.target.checked)}
                className="accent-[var(--fm-accent)] cursor-pointer"
              />
            </label>
          )}
          <div className="grid grid-cols-2 gap-1.5">
            <button
              data-testid="btn-export-pdf"
              disabled={!state.loaded || busy || isRecording}
              onClick={() => onDownloadPdf(false, isDarkBg && !effPrintWhite ? false : pdfTransparentBg, effPrintWhite)}
              className="py-1.5 px-2 rounded-lg bg-[var(--fm-bg-subtle)] hover:bg-[var(--fm-bg-active-soft)] hover:text-[var(--fm-accent-ink)] border border-[var(--fm-border-hairline)] text-[11px] font-semibold text-[var(--fm-ink-primary)] disabled:opacity-40 cursor-pointer transition"
            >
              {lang === 'zh' ? '矢量论文图 .pdf' : 'Vector Figure .pdf'}
            </button>
            <button
              data-testid="btn-export-pdf-sheet"
              disabled={!state.loaded || busy || isRecording}
              onClick={() => onDownloadPdf(true, false, effPrintWhite)}
              className="py-1.5 px-2 rounded-lg bg-[var(--fm-bg-subtle)] hover:bg-[var(--fm-bg-active-soft)] hover:text-[var(--fm-accent-ink)] border border-[var(--fm-border-hairline)] text-[11px] font-semibold text-[var(--fm-ink-primary)] disabled:opacity-40 cursor-pointer transition inline-flex items-center justify-center gap-1"
            >
              <FileSpreadsheet className="w-3 h-3" />
              {lang === 'zh' ? 'A4 图+附表 S1 .pdf' : 'A4 Sheet .pdf'}
            </button>
          </div>
        </div>

        {/* Editable Native PowerPoint (.pptx) */}
        <button
          data-testid="btn-export-pptx"
          disabled={!state.loaded || busy || isRecording}
          onClick={() => onDownloadPptx(effPrintWhite)}
          className="w-full p-2.5 rounded-xl bg-[var(--fm-bg-surface)] hover:bg-[var(--fm-bg-subtle)]/70 border border-[var(--fm-border-hairline)] hover:border-[var(--fm-border-strong)] shadow-[var(--fm-shadow-xs)] text-left flex items-center gap-2.5 disabled:opacity-40 cursor-pointer transition"
        >
          <div className="w-7 h-7 rounded-lg bg-[var(--fm-warn-bg)] text-[var(--fm-warn-ink)] border border-[var(--fm-warn-border)] flex items-center justify-center shrink-0">
            <Presentation className="w-3.5 h-3.5" />
          </div>
          <div className="min-w-0 flex-1">
            <div className="text-[11.5px] font-semibold text-[var(--fm-ink-primary)]">
              {lang === 'zh'
                ? `原生可编辑组会 PPTX${state.active_diff ? '（含 Δ-Diff 页）' : ''}`
                : `Editable PowerPoint (.pptx${state.active_diff ? ' + Δ-Diff' : ''})`}
            </div>
            <div className="text-[10.5px] text-[var(--fm-ink-muted)] truncate">
              {lang === 'zh' ? '16:9 宽屏 · 附表 S1 原生表格 + Methods 备注' : '16:9 native editable Table S1 + Methods speaker notes'}
            </div>
          </div>
          <span className="px-2 py-0.5 rounded-md bg-[var(--fm-bg-subtle)] text-[10.5px] font-semibold text-[var(--fm-ink-secondary)] shrink-0">
            .pptx
          </span>
        </button>

        {/* Local 360° Smooth Turntable Video (.webm) */}
        <div className="p-2.5 rounded-xl bg-[var(--fm-bg-surface)] border border-[var(--fm-border-hairline)] shadow-[var(--fm-shadow-xs)] space-y-2">
          <div className="flex items-center gap-2.5">
            <div className="w-7 h-7 rounded-lg bg-[var(--fm-special-bg)] text-[var(--fm-special-ink)] border border-[var(--fm-special-border)] flex items-center justify-center shrink-0">
              <Film className="w-3.5 h-3.5" />
            </div>
            <div className="min-w-0 flex-1">
              <div className="text-[11.5px] font-semibold text-[var(--fm-ink-primary)]">
                {lang === 'zh' ? '360° 丝滑旋转展示视频' : '360° Smooth Turntable Video'}
              </div>
              <div className="text-[10.5px] text-[var(--fm-ink-muted)]">
                {lang === 'zh' ? '纯本地录制 · 可直接插 PPT / 论文补充视频' : 'Local WebM recording · auto-restores camera'}
              </div>
            </div>
            <div className="inline-flex rounded-lg border border-[var(--fm-border-hairline)] bg-[var(--fm-bg-subtle)] p-0.5 text-[10px] fm-num font-semibold shrink-0">
              {([6, 10] as const).map((s) => (
                <button
                  key={s}
                  onClick={() => setVideoSec(s)}
                  disabled={isRecording}
                  className={`px-1.5 py-0.5 rounded-md cursor-pointer transition ${
                    videoSec === s
                      ? 'bg-[var(--fm-bg-surface)] text-[var(--fm-ink-primary)] shadow-[var(--fm-shadow-xs)]'
                      : 'text-[var(--fm-ink-muted)] hover:text-[var(--fm-ink-primary)]'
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
            className="w-full py-1.5 rounded-lg bg-[var(--fm-bg-subtle)] hover:bg-[var(--fm-bg-active-soft)] hover:text-[var(--fm-accent-ink)] border border-[var(--fm-border-hairline)] text-[var(--fm-ink-primary)] font-semibold disabled:opacity-40 cursor-pointer text-[11px] fm-num transition"
          >
            {isRecording
              ? lang === 'zh'
                ? `正在纯本地录制 360° 旋转… ${recordingPct}%`
                : `Recording 360° turntable… ${recordingPct}%`
              : lang === 'zh'
                ? `录制 ${videoSec} 秒 360° 视频 (.webm)`
                : `Record ${videoSec}s 360° Video (.webm)`}
          </button>
          {isRecording && (
            <div className="w-full h-1 rounded-full bg-[var(--fm-bg-subtle)] overflow-hidden">
              <div
                className="h-full bg-[var(--fm-accent)] transition-all duration-150"
                style={{ width: `${Math.max(4, recordingPct ?? 0)}%` }}
              />
            </div>
          )}
        </div>

        {/* Single-File Offline Interactive HTML */}
        <button
          data-testid="btn-export-html"
          disabled={!state.loaded || busy || isRecording}
          onClick={onDownloadStandaloneHtml}
          className="w-full p-2.5 rounded-xl bg-[var(--fm-bg-surface)] hover:bg-[var(--fm-bg-subtle)]/70 border border-[var(--fm-border-hairline)] hover:border-[var(--fm-border-strong)] shadow-[var(--fm-shadow-xs)] text-left flex items-center gap-2.5 disabled:opacity-40 cursor-pointer transition"
        >
          <div className="w-7 h-7 rounded-lg bg-[var(--fm-ok-bg)] text-[var(--fm-ok-ink)] border border-[var(--fm-ok-border)] flex items-center justify-center shrink-0">
            <FileCode2 className="w-3.5 h-3.5" />
          </div>
          <div className="min-w-0 flex-1">
            <div className="text-[11.5px] font-semibold text-[var(--fm-ink-primary)]">
              {lang === 'zh' ? '单文件离线交互式 HTML' : 'Single-File Offline Interactive HTML'}
            </div>
            <div className="text-[10.5px] text-[var(--fm-ink-muted)] truncate">
              {lang === 'zh' ? '~44 KB 零联网 · 发导师/审稿人双击可旋转' : '~44 KB zero-CDN · rotatable 3D + 2D SVG for PIs'}
            </div>
          </div>
          <span className="px-2 py-0.5 rounded-md bg-[var(--fm-bg-subtle)] text-[10.5px] font-semibold text-[var(--fm-ink-secondary)] shrink-0">
            .html
          </span>
        </button>
      </div>

      {/* Tier 3: Data Table & Escape-Hatch Scripts (Clean 2x2 Grid) */}
      <div className="space-y-1.5">
        <div className="fm-eyebrow">{lang === 'zh' ? '附表 S1 与传统软件互操作脚本' : 'Table S1 & Interop Scripts'}</div>
        <div className="grid grid-cols-2 gap-1.5">
          <button
            disabled={contactsDisabled}
            onClick={() => onContactsTable('csv')}
            className="py-1.5 px-2 rounded-lg border border-[var(--fm-border-hairline)] bg-[var(--fm-bg-surface)] hover:border-[var(--fm-accent)] hover:text-[var(--fm-accent-ink)] text-[var(--fm-ink-primary)] font-semibold disabled:opacity-40 cursor-pointer inline-flex items-center justify-center gap-1 text-[11px] transition"
          >
            <Table2 className="w-3 h-3" />
            {lang === 'zh' ? '附表 S1 · CSV' : 'Table S1 · CSV'}
          </button>
          <button
            disabled={contactsDisabled}
            onClick={() => onContactsTable('markdown')}
            className="py-1.5 px-2 rounded-lg border border-[var(--fm-border-hairline)] bg-[var(--fm-bg-surface)] hover:border-[var(--fm-accent)] hover:text-[var(--fm-accent-ink)] text-[var(--fm-ink-primary)] font-semibold disabled:opacity-40 cursor-pointer inline-flex items-center justify-center gap-1 text-[11px] transition"
          >
            <Copy className="w-3 h-3" />
            {lang === 'zh' ? '附表 S1 · MD' : 'Table S1 · MD'}
          </button>
          <button
            disabled={!state.loaded || busy}
            onClick={() => onDownloadEscapeHatch('pml')}
            className="py-1.5 px-2 rounded-lg border border-[var(--fm-border-hairline)] bg-[var(--fm-bg-subtle)]/70 hover:bg-[var(--fm-bg-surface)] hover:border-[var(--fm-accent)] text-[var(--fm-ink-secondary)] hover:text-[var(--fm-ink-primary)] font-semibold disabled:opacity-40 cursor-pointer text-[11px] transition"
          >
            PyMOL (.pml)
          </button>
          <button
            disabled={!state.loaded || busy}
            onClick={() => onDownloadEscapeHatch('cxc')}
            className="py-1.5 px-2 rounded-lg border border-[var(--fm-border-hairline)] bg-[var(--fm-bg-subtle)]/70 hover:bg-[var(--fm-bg-surface)] hover:border-[var(--fm-accent)] text-[var(--fm-ink-secondary)] hover:text-[var(--fm-ink-primary)] font-semibold disabled:opacity-40 cursor-pointer text-[11px] transition"
          >
            ChimeraX (.cxc)
          </button>
        </div>
      </div>

      {state.methods_snippet && (
        <div className="space-y-1.5 pt-2.5 border-t border-[var(--fm-border-hairline)]">
          <div className="flex items-center justify-between">
            <span className="fm-eyebrow">{t.methodsTitle}</span>
            <button
              onClick={() => onCopyText('methods', state.methods_snippet!)}
              className="text-[var(--fm-accent-ink)] text-[11px] font-semibold flex items-center gap-1 cursor-pointer"
            >
              {copiedKey === 'methods' ? <Check className="w-3 h-3" /> : <Copy className="w-3 h-3" />}
              {t.copy}
            </button>
          </div>
          <p className="p-2.5 rounded-xl bg-[var(--fm-bg-surface)] border border-[var(--fm-border-hairline)] text-[11px] text-[var(--fm-ink-secondary)] leading-relaxed">
            {state.methods_snippet}
          </p>
        </div>
      )}

      {state.equivalent_cli && (
        <div className="space-y-1.5 pt-2.5 border-t border-[var(--fm-border-hairline)]">
          <div className="flex items-center justify-between">
            <span className="fm-eyebrow flex items-center gap-1">
              <Terminal className="w-3 h-3" /> {t.cliTitle}
            </span>
            <button
              onClick={() => onCopyText('cli', state.equivalent_cli!)}
              className="text-[var(--fm-accent-ink)] text-[11px] font-semibold flex items-center gap-1 cursor-pointer"
            >
              {copiedKey === 'cli' ? <Check className="w-3 h-3" /> : <Copy className="w-3 h-3" />}
              {t.copy}
            </button>
          </div>
          <pre className="p-2.5 rounded-xl bg-[var(--fm-code-bg)] text-[var(--fm-code-ink)] border border-[var(--fm-border-hairline)] fm-mono text-[10px] whitespace-pre-wrap break-all leading-relaxed">
            {state.equivalent_cli}
          </pre>
        </div>
      )}

      <div className="space-y-1.5 pt-2.5 border-t border-[var(--fm-border-hairline)]">
        <div className="fm-eyebrow">{t.mcpTitle}</div>
        <pre className="p-2.5 rounded-xl bg-[var(--fm-code-bg)] text-emerald-300 border border-[var(--fm-border-hairline)] fm-mono text-[10px] overflow-x-auto">
          {`${t.mcpComment}\nfigmol mcp install workbuddy`}
        </pre>
      </div>
    </div>
  );
}
