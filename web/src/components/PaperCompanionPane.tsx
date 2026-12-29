import React, { useMemo, useRef, useState } from 'react';
import {
  Activity,
  AlertTriangle,
  BookOpen,
  CheckCircle2,
  ChevronDown,
  ChevronUp,
  Crosshair,
  ExternalLink,
  FileText,
  FlaskConical,
  Highlighter,
  Loader2,
  ShieldCheck,
  Sparkles,
  Upload,
  X,
} from 'lucide-react';
import { CuratedPaperItem, PaperAnalysisResult, PaperClaimCard, PaperResidueMention } from '../types/studio';
import { Lang } from './i18n';
import { confirmedRates, confirmedSplit, mixedNote, remainingClaims, tierLabel } from './paperClaims';

export type PaperSubTab = 'pdf' | 'digest' | 'library';

interface Props {
  lang: Lang;
  paper: PaperAnalysisResult | null;
  docSeq: number;
  curatedPapers: CuratedPaperItem[];
  pdfBlobUrl: string | null;
  busy: boolean;
  highlightedIn3d: boolean;
  onUploadPdf: (file: File) => void;
  onAnalyzeText: (text: string, title: string) => void;
  onOpenCurated: (paperId: string) => void;
  onOpenPdbId: (pdbId: string) => void;
  onFocusResidue: (chain: string, authSeq: number, coord?: [number, number, number], icode?: string) => void;
  onHoverResidue: (res: { chain: string; authSeq: number; icode?: string } | null) => void;
  onHighlightResidues: (residues: string[], label: string) => void;
  onClearHighlight: () => void;
  onInspectSiteTool?: (res: PaperResidueMention, tool: 'lint' | 'dev' | 'mod') => void;
  onClose: () => void;
}

const EXCLUSIVITY_NOTE = 'The check covers the named contact and does not assess exclusivity.';

function contactExplanation(cl: PaperClaimCard) {
  // Separate the legacy suffix before applying the flag, even when the flag
  // suppresses it. The ordinary reason should never repeat the scope note.
  let reason = cl.verdict_reason?.trim() ?? '';
  const legacy = reason.endsWith(EXCLUSIVITY_NOTE);
  while (reason.endsWith(EXCLUSIVITY_NOTE)) {
    reason = reason.slice(0, -EXCLUSIVITY_NOTE.length).trimEnd();
  }
  const showScope = !!cl.matched_contacts?.length && (cl.exclusivity_unchecked ?? legacy);
  return { reason, showScope, showReason: !!reason && (cl.verdict !== 'confirmed' || legacy) };
}

function claimNoteZh(cl: PaperClaimCard): string {
  if (cl.sentence_class === 'negation') return '否定句，不核对';
  switch (cl.verdict) {
    case 'out_of_scope':
      return cl.scope_check
        ? `声称 ${cl.scope_check.claimed_a} Å 超出本次运行的接触判定上限 ${cl.scope_check.limit_a} Å，未核对；这是工具的量程限制，不代表论文有误`
        : '声称距离超出本次运行的接触判定上限，未核对';
    case 'confirmed_kind_only':
      return '仅类型吻合：找到同类接触，但没有距离可比';
    case 'confirmed_wide_tolerance':
      return '论文给出的误差大于判定容差本身，不计入已证实';
    case 'distance_mismatch':
      return '模型中该接触的距离与论文不同';
    case 'partial':
      return '只找到部分依据，不计入已证实';
    case 'not_checked':
      return '未核对';
    case 'unverified':
      return '接触列表中没有对应接触，无法证实';
    default:
      return '仅定位残基';
  }
}

export function PaperCompanionPane({
  lang,
  paper,
  docSeq,
  curatedPapers,
  pdfBlobUrl,
  busy,
  highlightedIn3d,
  onUploadPdf,
  onAnalyzeText,
  onOpenCurated,
  onOpenPdbId,
  onFocusResidue,
  onHoverResidue,
  onHighlightResidues,
  onClearHighlight,
  onInspectSiteTool,
  onClose,
}: Props) {
  const [tab, setTab] = useState<PaperSubTab>(pdfBlobUrl ? 'pdf' : paper ? 'digest' : 'library');
  const [pdfPage, setPdfPage] = useState<number>(1);
  const [stripExpanded, setStripExpanded] = useState<boolean>(false);
  const [selectedSiteKey, setSelectedSiteKey] = useState<string | null>(null);
  const [pasteTitle, setPasteTitle] = useState<string>('');
  const [pasteText, setPasteText] = useState<string>('');
  const fileRef = useRef<HTMLInputElement | null>(null);

  // Switch tab strictly on explicit document change (docSeq) or when paper is cleared to null (never kick out during live regrounding!)
  React.useEffect(() => {
    setSelectedSiteKey(null);
    if (pdfBlobUrl) {
      setTab('pdf');
      setPdfPage(1);
    } else if (paper) {
      setTab('digest');
    } else {
      setTab('library');
    }
  }, [docSeq]);

  // Safety guard: if backend cleared a curated paper (paper -> null) while viewing digest, fall back cleanly to library
  React.useEffect(() => {
    if (!paper && tab === 'digest') {
      setTab('library');
      setSelectedSiteKey(null);
    }
    if (!pdfBlobUrl && tab === 'pdf') {
      setTab(paper ? 'digest' : 'library');
    }
  }, [paper, pdfBlobUrl, tab]);

  const residueMap = useMemo(() => {
    const m = new Map<string, PaperResidueMention>();
    for (const r of paper?.residues ?? []) m.set(r.key, r);
    return m;
  }, [paper]);

  const selectedSite = selectedSiteKey ? residueMap.get(selectedSiteKey) ?? null : null;

  const selectAndFlyResidue = (r: PaperResidueMention) => {
    setSelectedSiteKey(r.key);
    if (r.chain && r.auth_seq_id !== null && r.auth_seq_id !== undefined) {
      onFocusResidue(r.chain, r.auth_seq_id, r.coord ?? undefined, r.icode);
    }
  };

  const renderSiteActionCard = () => {
    if (!selectedSite || !selectedSite.chain || selectedSite.auth_seq_id === null || selectedSite.auth_seq_id === undefined) {
      return null;
    }
    return (
      <div
        data-testid="paper-site-action-card"
        className="p-2.5 rounded-xl bg-[var(--fm-bg-surface)] border border-[var(--fm-accent)]/40 shadow-[var(--fm-shadow-float)] space-y-2 figmol-fade-in"
      >
        <div className="flex items-start justify-between gap-2">
          <div className="min-w-0">
            <div className="flex items-center gap-1.5 flex-wrap">
              <span className="text-[11.5px] font-bold fm-mono text-[var(--fm-ink-primary)]">{selectedSite.key}</span>
              <span className="text-[10.5px] fm-mono text-[var(--fm-accent-ink)]">
                → {selectedSite.chain}:{selectedSite.structure_resname}
                {selectedSite.auth_seq_id}
                {selectedSite.icode ?? ''}
              </span>
              {selectedSite.is_mutation && (
                <span className="px-1.5 py-0.25 rounded-full bg-[var(--fm-special-bg)] text-[var(--fm-special-ink)] border border-[var(--fm-special-border)] text-[9.5px] font-semibold">
                  {lang === 'zh' ? '突变位点' : 'Mutation'}
                </span>
              )}
            </div>
            {(selectedSite.note || selectedSite.contacts[0]) && (
              <div className="text-[10.5px] text-[var(--fm-ink-secondary)] mt-0.5 leading-snug">
                {selectedSite.note ?? selectedSite.contacts.map((c) => c.badge).slice(0, 2).join(' · ')}
              </div>
            )}
          </div>
          <button
            type="button"
            aria-label={lang === 'zh' ? '收起位点卡片' : 'Dismiss site card'}
            title={lang === 'zh' ? '收起位点卡片' : 'Dismiss site card'}
            onClick={() => setSelectedSiteKey(null)}
            className="p-0.5 rounded text-[var(--fm-ink-muted)] hover:text-[var(--fm-ink-primary)] cursor-pointer shrink-0"
          >
            <X className="w-3.5 h-3.5" />
          </button>
        </div>
        {onInspectSiteTool && (
          <div className="flex flex-wrap gap-1.5">
            <button
              type="button"
              data-testid="paper-site-tool-lint"
              onClick={() => onInspectSiteTool(selectedSite, 'lint')}
              className="flex-1 min-w-[82px] py-1.5 px-2 rounded-lg bg-[var(--fm-bg-subtle)] hover:bg-[var(--fm-bg-active-soft)] hover:text-[var(--fm-accent-ink)] border border-[var(--fm-border-hairline)] text-[10.5px] font-semibold text-[var(--fm-ink-primary)] inline-flex items-center justify-center gap-1 whitespace-nowrap cursor-pointer transition"
            >
              <ShieldCheck className="w-3 h-3 shrink-0" />
              {lang === 'zh' ? '结构冲突' : 'StructLint'}
            </button>
            <button
              type="button"
              data-testid="paper-site-tool-dev"
              onClick={() => onInspectSiteTool(selectedSite, 'dev')}
              className="flex-1 min-w-[82px] py-1.5 px-2 rounded-lg bg-[var(--fm-bg-subtle)] hover:bg-[var(--fm-bg-active-soft)] hover:text-[var(--fm-accent-ink)] border border-[var(--fm-border-hairline)] text-[10.5px] font-semibold text-[var(--fm-ink-primary)] inline-flex items-center justify-center gap-1 whitespace-nowrap cursor-pointer transition"
            >
              <Activity className="w-3 h-3 shrink-0" />
              {lang === 'zh' ? '成药性' : 'Develop.'}
            </button>
            <button
              type="button"
              data-testid="paper-site-tool-mod"
              onClick={() => onInspectSiteTool(selectedSite, 'mod')}
              className="flex-1 min-w-[82px] py-1.5 px-2 rounded-lg bg-[var(--fm-accent)] hover:bg-[var(--fm-accent-hover)] text-white text-[10.5px] font-semibold inline-flex items-center justify-center gap-1 whitespace-nowrap cursor-pointer transition"
            >
              <FlaskConical className="w-3 h-3 shrink-0" />
              {lang === 'zh' ? '修饰顾问' : 'Mod Adv.'}
            </button>
          </div>
        )}
      </div>
    );
  };

  const allMappedTokens = useMemo(() => {
    const out: string[] = [];
    for (const r of paper?.residues ?? []) {
      if (r.chain && r.auth_seq_id !== null && r.auth_seq_id !== undefined && r.status !== 'not_in_structure') {
        const tok = `${r.chain}:${r.auth_seq_id}${r.icode ?? ''}`;
        if (!out.includes(tok)) out.push(tok);
      }
    }
    return out;
  }, [paper]);

  const statusDot = (status: PaperResidueMention['status']) => {
    if (status === 'verified_contact') return 'bg-[var(--fm-ok-ink)]';
    if (status === 'in_interface') return 'bg-[var(--fm-accent)]';
    if (status === 'matched_non_interface') return 'bg-[var(--fm-ink-muted)]';
    if (status === 'mismatch_resname') return 'bg-[var(--fm-warn-ink)]';
    return 'bg-slate-300';
  };

  const renderInlineSentence = (cl: PaperClaimCard) => {
    const text = cl.sentence;
    const spans = [...(cl.inline_spans ?? [])].sort((a, b) => a.start - b.start);
    if (spans.length === 0) return <span>{text}</span>;
    const nodes: React.ReactNode[] = [];
    let cursor = 0;
    spans.forEach((sp, idx) => {
      if (sp.start < cursor || sp.end > text.length) return;
      if (sp.start > cursor) {
        nodes.push(<span key={`t-${idx}`}>{text.slice(cursor, sp.start)}</span>);
      }
      const r = residueMap.get(sp.residue_key);
      const canFly = Boolean(r?.chain && r.auth_seq_id !== null && r.auth_seq_id !== undefined);
      nodes.push(
        <button
          key={`s-${idx}`}
          type="button"
          disabled={!canFly}
          onClick={() => canFly && r && selectAndFlyResidue(r)}
          onMouseEnter={() => canFly && r && onHoverResidue({ chain: r.chain!, authSeq: r.auth_seq_id!, icode: r.icode })}
          onMouseLeave={() => onHoverResidue(null)}
          title={
            r?.contacts?.[0]?.badge
              ? `${r.chain}:${r.structure_resname}${r.auth_seq_id} · ${r.contacts[0].badge}`
              : r?.note ?? sp.residue_key
          }
          className={`inline-flex items-center gap-1 mx-0.5 px-1.5 py-0 rounded-md fm-mono fm-num text-[11px] font-semibold align-baseline transition ${
            canFly
              ? r?.status === 'verified_contact'
                ? 'bg-[var(--fm-ok-bg)] text-[var(--fm-ok-ink)] border border-[var(--fm-ok-border)] hover:brightness-95 cursor-pointer'
                : r?.is_mutation
                  ? 'bg-[var(--fm-special-bg)] text-[var(--fm-special-ink)] border border-[var(--fm-special-border)] hover:brightness-95 cursor-pointer'
                  : 'bg-[var(--fm-bg-active-soft)] text-[var(--fm-accent-ink)] border border-[var(--fm-accent)]/25 hover:brightness-95 cursor-pointer'
              : 'bg-[var(--fm-bg-subtle)] text-[var(--fm-ink-muted)]'
          }`}
        >
          {sp.raw}
        </button>,
      );
      cursor = sp.end;
    });
    if (cursor < text.length) nodes.push(<span key="tail">{text.slice(cursor)}</span>);
    return nodes;
  };

  return (
    <div
      data-testid="paper-companion-pane"
      className="h-full w-full flex flex-col bg-[var(--fm-bg-chrome)] border-r border-[var(--fm-border-hairline)] overflow-hidden select-text"
    >
      {/* Editorial Atelier Header */}
      <div className="h-11 shrink-0 px-3.5 border-b border-[var(--fm-border-hairline)] flex items-center justify-between gap-2">
        <div className="flex items-center gap-2 min-w-0">
          <BookOpen className="w-4 h-4 text-[var(--fm-accent-ink)] shrink-0" />
          <span className="text-[13px] font-semibold tracking-[-0.01em] text-[var(--fm-ink-primary)] truncate">
            {lang === 'zh' ? '论文 PDF 伴读工作台' : 'Paper PDF Companion'}
          </span>
          {paper && (
            <span className="px-1.5 py-0.5 rounded-full text-[10px] fm-num font-semibold bg-[var(--fm-ok-bg)] text-[var(--fm-ok-ink)] border border-[var(--fm-ok-border)] shrink-0">
              {lang === 'zh' ? `接触残基 ${paper.summary.verified_contact}` : `${paper.summary.verified_contact} contact residues`}
            </span>
          )}
        </div>
        <div className="flex items-center gap-1 shrink-0">
          <input
            ref={fileRef}
            type="file"
            accept=".pdf,application/pdf"
            className="hidden"
            onChange={(e) => {
              const f = e.target.files?.[0];
              if (f) onUploadPdf(f);
              e.target.value = '';
            }}
          />
          <button
            data-testid="btn-upload-paper-pdf"
            disabled={busy}
            onClick={() => fileRef.current?.click()}
            className="px-2 py-1 rounded-lg text-[11px] font-semibold bg-[var(--fm-bg-surface)] border border-[var(--fm-border-hairline)] hover:border-[var(--fm-accent)] text-[var(--fm-ink-primary)] inline-flex items-center gap-1 cursor-pointer transition"
          >
            <Upload className="w-3 h-3" />
            {lang === 'zh' ? '打开 PDF' : 'Open PDF'}
          </button>
          <button
            onClick={onClose}
            title={lang === 'zh' ? '关闭论文伴读栏' : 'Close Paper Companion'}
            className="p-1 rounded-lg text-[var(--fm-ink-muted)] hover:text-[var(--fm-ink-primary)] hover:bg-[var(--fm-bg-hover)] cursor-pointer transition"
          >
            <X className="w-4 h-4" />
          </button>
        </div>
      </div>

      {/* Segmented Navigation Track */}
      <div className="px-3 py-2 border-b border-[var(--fm-border-hairline)] shrink-0 flex items-center justify-between gap-2">
        <div
          role="tablist"
          aria-label={lang === 'zh' ? '论文伴读视图切换' : 'Paper Companion Views'}
          className="flex-1 grid grid-cols-3 gap-0.5 p-0.5 rounded-xl bg-[var(--fm-bg-subtle)] border border-[var(--fm-border-hairline)] text-[11px] font-semibold"
        >
          {(
            [
              ['pdf', lang === 'zh' ? 'PDF 原文' : 'PDF View', !pdfBlobUrl],
              ['digest', lang === 'zh' ? '验真卡片' : 'Fact-Check', !paper],
              ['library', lang === 'zh' ? '经典·粘贴' : 'Papers / Paste', false],
            ] as Array<[PaperSubTab, string, boolean]>
          ).map(([k, lbl, dis]) => (
            <button
              key={k}
              type="button"
              role="tab"
              aria-selected={tab === k}
              data-testid={`paper-tab-${k}`}
              disabled={dis}
              onClick={() => setTab(k)}
              className={`py-1 rounded-lg transition cursor-pointer disabled:opacity-35 disabled:cursor-not-allowed ${
                tab === k
                  ? 'bg-[var(--fm-bg-surface)] text-[var(--fm-ink-primary)] shadow-[var(--fm-shadow-xs)]'
                  : 'text-[var(--fm-ink-secondary)] hover:text-[var(--fm-ink-primary)]'
              }`}
            >
              {lbl}
            </button>
          ))}
        </div>
      </div>

      {busy && (
        <div className="px-3.5 py-2 text-[11px] text-[var(--fm-accent-ink)] bg-[var(--fm-bg-active-soft)] flex items-center gap-2 border-b border-[var(--fm-border-hairline)]">
          <Loader2 className="w-3.5 h-3.5 animate-spin" />
          {lang === 'zh' ? '正在纯本地解析论文文本并在 3D 结构中逐条验真…' : 'Extracting paper claims locally & grounding on 3D complex…'}
        </div>
      )}

      {/* VIEW 1: NATIVE CRISP PDF + COLLAPSIBLE FLOATING GROUNDING STRIP */}
      {tab === 'pdf' && pdfBlobUrl && (
        <div className="flex-1 min-h-0 relative flex flex-col">
          <div className="px-3 py-1.5 border-b border-[var(--fm-border-hairline)] flex items-center justify-between text-[11px] text-[var(--fm-ink-secondary)] bg-[var(--fm-bg-chrome)]">
            <span className="truncate font-medium">{paper?.filename ?? 'paper.pdf'}</span>
            <a
              href={pdfBlobUrl}
              target="_blank"
              rel="noreferrer"
              className="inline-flex items-center gap-1 text-[var(--fm-accent-ink)] hover:underline shrink-0 ml-2"
            >
              {lang === 'zh' ? '新标签打开' : 'Pop out'}
              <ExternalLink className="w-3 h-3" />
            </a>
          </div>
          <iframe
            key={`${pdfBlobUrl}#p${pdfPage}`}
            src={`${pdfBlobUrl}#page=${pdfPage}&view=FitH`}
            title="Paper PDF Viewer"
            className="flex-1 w-full border-0 bg-slate-100"
          />
          {paper && (
            <div className="shrink-0 border-t border-[var(--fm-border-hairline)] bg-[var(--fm-bg-chrome)]">
              <button
                onClick={() => setStripExpanded((v) => !v)}
                className="w-full px-3 py-2 flex items-center justify-between text-[11px] font-semibold text-[var(--fm-ink-primary)] hover:bg-[var(--fm-bg-hover)] cursor-pointer transition"
              >
                <span className="flex items-center gap-2 fm-num">
                  <CheckCircle2 className="w-3.5 h-3.5 text-[var(--fm-ok-ink)]" />
                  {lang === 'zh'
                    ? `接触残基 ${paper.summary.verified_contact} · 论断：${confirmedSplit(paper.summary, lang)}`
                    : `${paper.summary.verified_contact} contact residues · claims: ${confirmedSplit(paper.summary, lang)}`}
                </span>
                <span className="inline-flex items-center gap-1 text-[10.5px] text-[var(--fm-accent-ink)]">
                  {stripExpanded ? (lang === 'zh' ? '收起' : 'Collapse') : lang === 'zh' ? '展开 3D 联动条' : 'Live 3D Strip'}
                  {stripExpanded ? <ChevronDown className="w-3.5 h-3.5" /> : <ChevronUp className="w-3.5 h-3.5" />}
                </span>
              </button>
              {stripExpanded && (
                <div className="px-3 pb-3 max-h-60 overflow-y-auto space-y-2 border-t border-[var(--fm-border-hairline)] pt-2">
                  <div className="flex flex-wrap gap-1.5">
                    {paper.residues.slice(0, 18).map((r) => {
                      const canFly = Boolean(r.chain && r.auth_seq_id !== null && r.auth_seq_id !== undefined);
                      const isSel = selectedSiteKey === r.key;
                      return (
                        <button
                          key={r.key}
                          disabled={!canFly}
                          onClick={() => canFly && selectAndFlyResidue(r)}
                          onMouseEnter={() => canFly && onHoverResidue({ chain: r.chain!, authSeq: r.auth_seq_id!, icode: r.icode })}
                          onMouseLeave={() => onHoverResidue(null)}
                          className={`inline-flex items-center gap-1.5 px-2 py-1 rounded-lg border text-[10.5px] fm-mono fm-num cursor-pointer disabled:opacity-40 transition ${
                            isSel
                              ? 'bg-[var(--fm-bg-active-soft)] border-[var(--fm-accent)] ring-1 ring-[var(--fm-accent)]/30'
                              : 'bg-[var(--fm-bg-surface)] border-[var(--fm-border-hairline)] hover:border-[var(--fm-accent)]'
                          }`}
                        >
                          <span className={`w-1.5 h-1.5 rounded-full ${statusDot(r.status)}`} />
                          <span className="font-semibold text-[var(--fm-ink-primary)]">{r.key}</span>
                          {r.contacts[0] && <span className="text-[var(--fm-ok-ink)]">{r.contacts[0].badge}</span>}
                        </button>
                      );
                    })}
                  </div>
                  {renderSiteActionCard()}
                </div>
              )}
            </div>
          )}
        </div>
      )}

      {/* VIEW 2: EDITORIAL FACT-CHECK DIGEST (sticky bottom site diagnostic bar stays in view even when scrolled!) */}
      {tab === 'digest' && paper && (
        <div className="flex-1 min-h-0 flex flex-col overflow-hidden">
        <div className="flex-1 overflow-y-auto p-3.5 space-y-3.5 text-xs">
          {/* Paper Meta Header Card */}
          <div className="p-3 rounded-xl bg-[var(--fm-bg-surface)] border border-[var(--fm-border-hairline)] shadow-[var(--fm-shadow-xs)] space-y-2">
            <div className="text-[13px] font-semibold leading-snug text-[var(--fm-ink-primary)]">{paper.title}</div>
            {paper.citation && (
              <div className="text-[11px] text-[var(--fm-ink-secondary)]">
                {paper.citation}
                {paper.doi && <span className="ml-1.5 fm-mono text-[10px] text-[var(--fm-ink-muted)]">DOI: {paper.doi}</span>}
              </div>
            )}

            {paper.extraction_notice && (
              <div className="p-2 rounded-lg bg-[var(--fm-warn-bg)] border border-[var(--fm-warn-border)] text-[11px] text-[var(--fm-warn-ink)] flex items-start gap-1.5">
                <AlertTriangle className="w-3.5 h-3.5 shrink-0 mt-0.5" />
                <span>{paper.extraction_notice}</span>
              </div>
            )}

            {paper.detected_offset && (
              <div className="px-2.5 py-1.5 rounded-lg bg-[var(--fm-special-bg)] border border-[var(--fm-special-border)] text-[11px] text-[var(--fm-special-ink)] fm-num font-medium">
                {lang === 'zh'
                  ? `已自动对齐临床/成熟蛋白编号偏移 Δ${paper.detected_offset.delta >= 0 ? '+' : ''}${paper.detected_offset.delta}（命中 ${paper.detected_offset.matched_count} 个残基）`
                  : paper.detected_offset.note}
              </div>
            )}

            {/* PDB Action Chips & 1-Click 3D Highlight */}
            <div className="flex flex-wrap items-center gap-1.5 pt-0.5">
              {paper.pdb_ids.slice(0, 6).map((p) => (
                <button
                  key={p.pdb_id}
                  data-testid={`paper-pdb-${p.pdb_id}`}
                  onClick={() => !p.is_active && onOpenPdbId(p.pdb_id)}
                  className={`inline-flex items-center gap-1 px-2 py-1 rounded-lg text-[11px] fm-mono font-semibold border transition cursor-pointer ${
                    p.is_active
                      ? 'bg-[var(--fm-ok-bg)] text-[var(--fm-ok-ink)] border-[var(--fm-ok-border)]'
                      : 'bg-[var(--fm-bg-subtle)] text-[var(--fm-ink-primary)] border-[var(--fm-border-hairline)] hover:border-[var(--fm-accent)]'
                  }`}
                >
                  {p.is_active ? '✓' : '→'} PDB {p.pdb_id}
                </button>
              ))}

              {allMappedTokens.length > 0 && (
                <button
                  data-testid="btn-highlight-paper-3d"
                  onClick={() =>
                    highlightedIn3d
                      ? onClearHighlight()
                      : onHighlightResidues(
                          allMappedTokens,
                          lang === 'zh' ? `论文关键残基 (${allMappedTokens.length})` : `Paper Residues (${allMappedTokens.length})`,
                        )
                  }
                  className={`ml-auto inline-flex items-center gap-1 px-2.5 py-1 rounded-lg text-[11px] font-semibold cursor-pointer transition ${
                    highlightedIn3d
                      ? 'bg-[var(--fm-warn-bg)] text-[var(--fm-warn-ink)] border border-[var(--fm-warn-border)]'
                      : 'bg-[var(--fm-accent)] hover:bg-[var(--fm-accent-hover)] text-white'
                  }`}
                >
                  <Highlighter className="w-3 h-3" />
                  {highlightedIn3d
                    ? lang === 'zh'
                      ? '清除 3D 论文高亮'
                      : 'Clear 3D Highlight'
                    : lang === 'zh'
                      ? `3D 标出全部 ${allMappedTokens.length} 个残基`
                      : `Highlight ${allMappedTokens.length} in 3D`}
                </button>
              )}
            </div>
          </div>

          {/* Grounded Residue Pill Cloud */}
          {paper.residues.length > 0 && (
            <div className="space-y-1.5">
              <div className="flex items-center justify-between">
                <span className="fm-eyebrow">
                  {lang === 'zh'
                    ? `论文残基与突变 3D 实证 (${paper.summary.verified_contact}/${paper.summary.total_residues})`
                    : `Grounded Paper Residues (${paper.summary.verified_contact}/${paper.summary.total_residues})`}
                </span>
              </div>
              <div className="flex flex-wrap gap-1.5">
                {paper.residues.slice(0, 28).map((r) => {
                  const canFly = Boolean(r.chain && r.auth_seq_id !== null && r.auth_seq_id !== undefined);
                  const isSel = selectedSiteKey === r.key;
                  return (
                    <button
                      key={r.key}
                      data-testid={`paper-res-${r.key}`}
                      disabled={!canFly}
                      onClick={() => canFly && selectAndFlyResidue(r)}
                      onMouseEnter={() => canFly && onHoverResidue({ chain: r.chain!, authSeq: r.auth_seq_id!, icode: r.icode })}
                      onMouseLeave={() => onHoverResidue(null)}
                      title={r.note ?? r.contacts[0]?.badge ?? r.status}
                      className={`inline-flex items-center gap-1.5 px-2 py-1 rounded-lg border text-[11px] fm-mono fm-num cursor-pointer disabled:opacity-40 transition ${
                        isSel
                          ? 'bg-[var(--fm-bg-active-soft)] border-[var(--fm-accent)] ring-1 ring-[var(--fm-accent)]/30'
                          : r.is_mutation
                            ? 'bg-[var(--fm-special-bg)] border-[var(--fm-special-border)] hover:border-[var(--fm-accent)]'
                            : 'bg-[var(--fm-bg-surface)] border-[var(--fm-border-hairline)] hover:border-[var(--fm-accent)]'
                      }`}
                    >
                      <span className={`w-1.5 h-1.5 rounded-full shrink-0 ${statusDot(r.status)}`} />
                      <span className="font-semibold text-[var(--fm-ink-primary)]">{r.key}</span>
                      {r.offset_delta !== null && r.offset_delta !== undefined && (
                        <span className="text-[9.5px] text-[var(--fm-special-ink)]">→{r.auth_seq_id}</span>
                      )}
                      {r.contacts[0] && (
                        <span className="text-[10px] text-[var(--fm-ok-ink)] font-medium">{r.contacts[0].badge}</span>
                      )}
                    </button>
                  );
                })}
              </div>
            </div>
          )}

          {/* Editorial Claim Fact-Check Cards */}
          <div className="space-y-2">
            <div className="fm-eyebrow">
              {lang === 'zh'
                ? `原文互作论断逐句验真（${confirmedSplit(paper.summary, lang)}）`
                : `Claim-by-Claim 3D Verification (${confirmedSplit(paper.summary, lang)})`}
            </div>
            <p data-testid="paper-claim-breakdown" className="text-[10.5px] text-[var(--fm-ink-muted)] fm-num">
              {[confirmedRates(paper.summary, lang), remainingClaims(paper.summary, lang)].filter(Boolean).join(lang === 'zh' ? '。其余：' : '. Others: ')}
            </p>
            {paper.claims.map((cl) => {
              const { reason, showScope, showReason } = contactExplanation(cl);
              const borderCol =
                cl.verdict === 'confirmed'
                  ? 'border-l-[var(--fm-ok-ink)]'
                  : cl.verdict === 'distance_mismatch'
                    ? 'border-l-[var(--fm-danger-ink)]'
                    : cl.verdict === 'partial' || cl.verdict === 'confirmed_wide_tolerance' || cl.verdict === 'confirmed_kind_only'
                      ? 'border-l-[var(--fm-accent)]'
                      : 'border-l-[var(--fm-border-strong)]';
              const firstRes = cl.residue_keys
                .map((k) => residueMap.get(k))
                .find((r) => r?.chain && r.auth_seq_id !== null && r.auth_seq_id !== undefined);
              return (
                <div
                  key={cl.id}
                  data-testid={`paper-claim-${cl.id}`}
                  className={`p-3 rounded-xl bg-[var(--fm-bg-surface)] border border-[var(--fm-border-hairline)] border-l-[3px] ${borderCol} shadow-[var(--fm-shadow-xs)] space-y-2`}
                >
                  <div className="flex items-center justify-between gap-2 text-[10.5px]">
                    <span
                      className={`px-2 py-0.5 rounded-full font-semibold fm-num ${
                        cl.verdict === 'confirmed'
                          ? 'bg-[var(--fm-ok-bg)] text-[var(--fm-ok-ink)] border border-[var(--fm-ok-border)]'
                          : cl.verdict === 'distance_mismatch'
                            ? 'bg-[var(--fm-danger-bg)] text-[var(--fm-danger-ink)] border border-[var(--fm-danger-border)]'
                            : cl.verdict === 'partial' || cl.verdict === 'confirmed_wide_tolerance' || cl.verdict === 'confirmed_kind_only'
                              ? `bg-[var(--fm-bg-active-soft)] text-[var(--fm-accent-ink)] ${cl.verdict === 'confirmed_kind_only' ? 'border border-dashed border-[var(--fm-accent)]' : ''}`
                              : 'bg-[var(--fm-bg-subtle)] text-[var(--fm-ink-secondary)]'
                      }`}
                    >
                      {tierLabel(cl.verdict, lang)} · {cl.verdict_badge}
                    </span>
                    <div className="flex items-center gap-1.5">
                      {cl.distance_check && (
                        <span
                          className={`fm-mono fm-num text-[10px] ${
                            cl.distance_check.within_tolerance === false
                              ? 'text-[var(--fm-danger-ink)] font-semibold'
                              : 'text-[var(--fm-ink-muted)]'
                          }`}
                        >
                          {lang === 'zh'
                            ? `原文 ${cl.distance_check.claimed_a.toFixed(2)} Å · 实测 ${cl.distance_check.measured_a.toFixed(2)} Å`
                            : `Paper ${cl.distance_check.claimed_a.toFixed(2)} Å · Model ${cl.distance_check.measured_a.toFixed(2)} Å`}
                        </span>
                      )}
                      {pdfBlobUrl && (
                        <button
                          onClick={() => {
                            setPdfPage(cl.page);
                            setTab('pdf');
                          }}
                          className="px-1.5 py-0.5 rounded bg-[var(--fm-bg-subtle)] hover:bg-[var(--fm-bg-active-soft)] text-[10px] fm-mono fm-num text-[var(--fm-ink-secondary)] cursor-pointer"
                        >
                          p.{cl.page}
                        </button>
                      )}
                    </div>
                  </div>
                  <p className="text-[11.5px] leading-relaxed text-[var(--fm-ink-primary)]">{renderInlineSentence(cl)}</p>
                  {cl.mixed_parts && cl.mixed_parts.length > 0 && (
                    <p data-testid="paper-claim-mixed" className="text-[10.5px] font-semibold text-[var(--fm-ink-secondary)]">
                      {mixedNote(cl.mixed_parts, lang)}
                    </p>
                  )}
                  {showScope ? (
                    <p data-testid="paper-contact-scope" className="text-[11px] leading-relaxed text-[var(--fm-ink-secondary)]">
                      {lang === 'zh'
                        ? `${cl.verdict === 'confirmed' ? '' : claimNoteZh(cl) + '。'}仅核对文中指名的接触，未验证排他性。`
                        : [reason, EXCLUSIVITY_NOTE].filter(Boolean).join(' ')}
                    </p>
                  ) : showReason && (
                    <p className="text-[10.5px] text-[var(--fm-ink-muted)]">
                      {lang === 'zh' && cl.verdict !== 'confirmed' ? `${claimNoteZh(cl)}（${reason}）` : reason}
                    </p>
                  )}
                  {cl.extraction_warnings?.map((w) => (
                    <p key={w} className="text-[10.5px] text-[var(--fm-ink-muted)]">
                      {lang === 'zh' ? `抽取告警，数值可能读错：${w}` : `Extraction warning: ${w}`}
                    </p>
                  ))}
                  {firstRes && (
                    <div className="flex items-center gap-2 pt-0.5">
                      <button
                        type="button"
                        onClick={() => selectAndFlyResidue(firstRes)}
                        className="inline-flex items-center gap-1 text-[10.5px] font-semibold text-[var(--fm-accent-ink)] hover:underline cursor-pointer"
                      >
                        <Crosshair className="w-3 h-3" />
                        {lang === 'zh' ? '3D 飞跃聚焦' : 'Fly in 3D'}
                      </button>
                    </div>
                  )}
                </div>
              );
            })}
          </div>
        </div>
        {selectedSite && (
          <div className="shrink-0 p-2.5 border-t border-[var(--fm-border-hairline)] bg-[var(--fm-bg-chrome)]">
            {renderSiteActionCard()}
          </div>
        )}
        </div>
      )}

      {/* VIEW 3: CURATED CLASSIC PAPERS + PDF UPLOAD + TEXT PASTE */}
      {tab === 'library' && (
        <div className="flex-1 overflow-y-auto p-3.5 space-y-4 text-xs">
          {/* PDF Drop / Pick Card (accessible keyboard button) */}
          <button
            type="button"
            onClick={() => fileRef.current?.click()}
            className="w-full p-4 rounded-xl border border-dashed border-[var(--fm-border-strong)] hover:border-[var(--fm-accent)] focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-[var(--fm-accent)] bg-[var(--fm-bg-surface)] text-center space-y-1.5 cursor-pointer transition"
          >
            <FileText className="w-5 h-5 mx-auto text-[var(--fm-accent-ink)]" />
            <div className="font-semibold text-[var(--fm-ink-primary)]">
              {lang === 'zh' ? '点击选择或直接把论文 PDF 拖进窗口' : 'Click or drop any structural paper PDF anywhere'}
            </div>
            <p className="text-[11px] text-[var(--fm-ink-muted)]">
              {lang === 'zh'
                ? '纯本地内存解析 · 不落盘、不上传云端 · 左栏读 PDF，右栏 3D 自动验真'
                : '100% in-memory local parsing · read native PDF on left while grounding in 3D'}
            </p>
          </button>

          {/* 5 Curated Classic Paper Cards */}
          <div className="space-y-2">
            <div className="fm-eyebrow">
              {lang === 'zh' ? '一键体验 · 5 篇内置经典顶刊论文伴读（纯离线）' : 'Instant Demo · 5 Classic Structural Biology Papers (Offline)'}
            </div>
            <div className="space-y-2">
              {curatedPapers.map((cp) => (
                <button
                  key={cp.paper_id}
                  data-testid={`curated-paper-${cp.paper_id}`}
                  disabled={busy}
                  onClick={() => onOpenCurated(cp.paper_id)}
                  className="w-full text-left p-3 rounded-xl bg-[var(--fm-bg-surface)] border border-[var(--fm-border-hairline)] hover:border-[var(--fm-accent)] shadow-[var(--fm-shadow-xs)] transition cursor-pointer space-y-1"
                >
                  <div className="flex items-center justify-between gap-2">
                    <span className="inline-flex items-center gap-1.5">
                      <span className="px-1.5 py-0.5 rounded-md fm-mono text-[10.5px] font-bold bg-[var(--fm-bg-active-soft)] text-[var(--fm-accent-ink)]">
                        PDB {cp.pdb_id}
                      </span>
                      <span className="text-[10px] font-medium text-[var(--fm-ink-muted)]">{cp.tag}</span>
                    </span>
                    <span className="text-[10.5px] font-semibold text-[var(--fm-accent-ink)]">
                      {lang === 'zh' ? '伴读验真 →' : 'Open →'}
                    </span>
                  </div>
                  <div className="text-[11.5px] font-semibold text-[var(--fm-ink-primary)] leading-snug line-clamp-2">
                    {cp.title}
                  </div>
                  <div className="text-[10.5px] text-[var(--fm-ink-muted)] truncate">{cp.citation}</div>
                </button>
              ))}
            </div>
          </div>

          {/* Instant Paragraph / Abstract Paste Analyzer */}
          <div className="space-y-2 pt-2 border-t border-[var(--fm-border-hairline)]">
            <div className="fm-eyebrow">{lang === 'zh' ? '或粘贴论文段落 / 审稿意见即时验真' : 'Or Paste Paper Abstract / Reviewer Note'}</div>
            <input
              value={pasteTitle}
              onChange={(e) => setPasteTitle(e.target.value)}
              placeholder={lang === 'zh' ? '标题（可选）' : 'Title (optional)'}
              className="w-full px-2.5 py-1.5 rounded-lg bg-[var(--fm-bg-surface)] border border-[var(--fm-border-hairline)] focus:border-[var(--fm-accent)] focus:outline-none text-xs"
            />
            <textarea
              data-testid="paper-paste-textarea"
              value={pasteText}
              onChange={(e) => setPasteText(e.target.value)}
              rows={4}
              placeholder={
                lang === 'zh'
                  ? '粘贴任意含 PDB / 残基的英文或中文段落，例如：Met769 forms a hinge hydrogen bond (2.70 Å) while T790M confers resistance…'
                  : 'Paste any excerpt mentioning PDB IDs or residues (e.g. Lys417 forms a salt bridge with Asp30 at 2.90 Å)…'
              }
              className="w-full px-2.5 py-2 rounded-lg bg-[var(--fm-bg-surface)] border border-[var(--fm-border-hairline)] focus:border-[var(--fm-accent)] focus:outline-none text-xs leading-relaxed resize-y"
            />
            <button
              data-testid="btn-analyze-paper-text"
              disabled={busy || !pasteText.trim()}
              onClick={() => onAnalyzeText(pasteText, pasteTitle || (lang === 'zh' ? '论文摘录验真' : 'Paper Excerpt'))}
              className="w-full py-2 rounded-xl bg-[var(--fm-accent)] hover:bg-[var(--fm-accent-hover)] text-white font-semibold disabled:opacity-40 cursor-pointer inline-flex items-center justify-center gap-1.5 transition"
            >
              <Sparkles className="w-3.5 h-3.5" />
              {lang === 'zh' ? '提取残基并在 3D 结构中验真' : 'Extract & Verify in 3D'}
            </button>
          </div>
        </div>
      )}
    </div>
  );
}
