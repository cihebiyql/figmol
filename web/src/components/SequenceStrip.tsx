import React, { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import { StudioStatePayload } from '../types/studio';

interface Props {
  state: StudioStatePayload;
  lang: 'zh' | 'en';
  hoveredResidue?: { chain: string; authSeq: number; icode?: string } | null;
  onHoverResidue?: (res: { chain: string; authSeq: number; icode?: string } | null) => void;
  onFocusResidue: (chain: string, authSeq: number, coord?: [number, number, number], icode?: string) => void;
  /** Focus a whole CDR / loop range directly in 3D (antibody ergonomics). */
  onFocusRange?: (chain: string, startAuthSeq: number, endAuthSeq: number, label: string) => void;
  onClose?: () => void;
}

/**
 * Crisp docked 1D Sequence + ΔSASA + pLDDT + CDR + Cyclic Exposed-NH Strip synced to 3D.
 * Memoized for silky 60fps 3D rotation, insertion-code safe, and supports clicking ANY residue (interface or not!).
 */
export const SequenceStrip = React.memo(function SequenceStrip({
  state,
  lang,
  hoveredResidue,
  onHoverResidue,
  onFocusResidue,
  onFocusRange,
  onClose,
}: Props) {
  const chains = useMemo(
    () => (state.inspect?.chains ?? []).filter((c) => (c.sequence_residues?.length ?? 0) > 0),
    [state.inspect],
  );
  const [selectedChain, setSelectedChain] = useState<string>('');
  const [jumpText, setJumpText] = useState<string>('');
  const trackRef = useRef<HTMLDivElement | null>(null);

  // Reset selectedChain whenever a new structure is opened!
  useEffect(() => {
    setSelectedChain('');
  }, [state.inspect?.sha256]);

  const activeChain = useMemo(() => {
    if (!chains.length) return null;
    const hit = chains.find((c) => c.auth_asym_id === selectedChain);
    if (hit) return hit;
    const partner = chains.find((c) => c.auth_asym_id === state.inspect?.default_partner_chain);
    return partner ?? chains[0];
  }, [chains, selectedChain, state.inspect]);

  const ifaceMap = useMemo(() => {
    const m = new Map<string, { sasa: number; coord: [number, number, number] }>();
    for (const r of state.interactions?.interface_receptor_residues ?? []) {
      const ic = (r as any).icode?.trim?.() ?? '';
      m.set(`${r.chain}:${r.auth_seq_id}:${ic}`, { sasa: r.buried_sasa_a2 ?? 0, coord: r.coord });
    }
    for (const r of state.interactions?.interface_partner_residues ?? []) {
      const ic = (r as any).icode?.trim?.() ?? '';
      m.set(`${r.chain}:${r.auth_seq_id}:${ic}`, { sasa: r.buried_sasa_a2 ?? 0, coord: r.coord });
    }
    return m;
  }, [state.interactions]);

  const exposedNhSet = useMemo(() => {
    const s = new Set<string>();
    for (const r of state.interactions?.permeability_radar?.per_residue ?? []) {
      if (r.recommend_n_methylation) s.add(`${r.chain}:${r.auth_seq_id}`);
    }
    return s;
  }, [state.interactions]);

  /** Centre a residue tile using real DOM geometry (no brittle hardcoded 19 px tile math). */
  const scrollToIndex = useCallback((idx: number, behavior: ScrollBehavior = 'smooth') => {
    const track = trackRef.current;
    if (!track) return;
    const tile = track.querySelector<HTMLElement>(`[data-res-idx="${idx}"]`);
    if (tile) {
      tile.scrollIntoView({ inline: 'center', block: 'nearest', behavior });
    }
  }, []);

  // Auto-scroll smoothly toward the first interface hotspot on structure/chain change
  useEffect(() => {
    if (!activeChain || !trackRef.current) return;
    const list = activeChain.sequence_residues ?? [];
    const firstHot = list.findIndex((r) => ifaceMap.has(`${activeChain.auth_asym_id}:${r.auth_seq_id}:${r.icode ?? ''}`));
    if (firstHot > 8) {
      scrollToIndex(firstHot, 'smooth');
    } else {
      trackRef.current.scrollLeft = 0;
    }
  }, [activeChain?.auth_asym_id, state.inspect?.sha256, ifaceMap, scrollToIndex]);

  if (!activeChain) return null;

  const cdrs = activeChain.cdr_regions ?? [];
  const cdrAt = (seq: number) => cdrs.find((c) => seq >= c.start_auth_seq && seq <= c.end_auth_seq)?.name ?? null;
  const isPred = state.inspect?.source_kind === 'predicted';

  const handleJump = (e: React.FormEvent) => {
    e.preventDefault();
    const raw = jumpText.trim();
    if (!raw || !activeChain) return;
    const m = raw.match(/(-?\d+)([A-Za-z]?)/);
    if (!m) return;
    const seqNum = Number(m[1]);
    const ic = (m[2] ?? '').toUpperCase();
    const list = activeChain.sequence_residues ?? [];
    const idx = list.findIndex((r) => r.auth_seq_id === seqNum && (!ic || (r.icode ?? '').toUpperCase() === ic));
    if (idx >= 0) {
      scrollToIndex(idx, 'smooth');
      const r = list[idx];
      const iface = ifaceMap.get(`${activeChain.auth_asym_id}:${r.auth_seq_id}:${r.icode ?? ''}`);
      onFocusResidue(activeChain.auth_asym_id, r.auth_seq_id, iface?.coord, r.icode);
    }
  };

  return (
    <div className="shrink-0 bg-white border-t border-slate-200 px-3.5 py-2 select-none">
      <div className="flex items-center justify-between gap-3 mb-1">
        <div className="flex items-center gap-1.5 overflow-x-auto min-w-0">
          <span className="text-[11px] font-bold text-slate-700 shrink-0 mr-0.5">
            {lang === 'zh' ? '1D 序列' : '1D Sequence'}
          </span>
          {chains.map((ch) => (
            <button
              key={ch.auth_asym_id}
              onClick={() => setSelectedChain(ch.auth_asym_id)}
              className={`px-2 py-0.5 rounded-md text-[10.5px] font-semibold border transition shrink-0 cursor-pointer ${
                ch.auth_asym_id === activeChain.auth_asym_id
                  ? 'bg-slate-900 text-white border-slate-900'
                  : 'bg-slate-50 text-slate-600 border-slate-200 hover:bg-slate-100'
              }`}
            >
              Chain {ch.auth_asym_id} ({ch.polymer_length})
              {ch.is_cyclic ? ' ◯' : ''}
              {(ch.cdr_regions?.length ?? 0) > 0 ? ' · CDR' : ''}
            </button>
          ))}
          {cdrs.map((c) => (
            <button
              key={`cdr-${c.name}-${c.start_auth_seq}`}
              data-testid={`cdr-${c.name}`}
              onClick={() => {
                const list = activeChain.sequence_residues ?? [];
                const idx = list.findIndex((r) => r.auth_seq_id >= c.start_auth_seq);
                if (idx >= 0) scrollToIndex(idx, 'smooth');
                onFocusRange?.(activeChain.auth_asym_id, c.start_auth_seq, c.end_auth_seq, c.name);
              }}
              title={
                lang === 'zh'
                  ? `在 3D 中聚焦 ${c.name} 环 (${c.start_auth_seq}–${c.end_auth_seq})：${c.sequence}`
                  : `Focus ${c.name} loop (${c.start_auth_seq}–${c.end_auth_seq}) in 3D: ${c.sequence}`
              }
              className="text-[10px] px-1.5 py-0.5 rounded bg-violet-50 text-violet-700 border border-violet-200 hover:bg-violet-100 hover:border-violet-400 shrink-0 font-semibold cursor-pointer transition"
            >
              {c.name} {c.start_auth_seq}-{c.end_auth_seq}
            </button>
          ))}
        </div>

        <div className="flex items-center gap-2.5 shrink-0 text-[10px] text-slate-500">
          <form onSubmit={handleJump} className="hidden lg:flex items-center">
            <input
              value={jumpText}
              onChange={(e) => setJumpText(e.target.value)}
              placeholder={lang === 'zh' ? '跳转残基…' : 'Jump #…'}
              className="w-20 px-1.5 py-0.5 rounded border border-slate-200 text-[10px] text-slate-700 focus:outline-none focus:border-sky-400"
            />
          </form>
          <span className="hidden sm:inline-flex items-center gap-1">
            <span className="w-2 h-2 rounded-[2px] bg-sky-600 inline-block" />
            {lang === 'zh' ? '界面热点' : 'Interface'}
          </span>
          <span className="hidden sm:inline-flex items-center gap-1">
            <span className="w-2 h-2 rounded-[2px] bg-amber-400 inline-block" />
            ΔSASA
          </span>
          {exposedNhSet.size > 0 && (
            <span className="hidden md:inline-flex items-center gap-1 text-amber-700 font-medium">
              <span className="w-1.5 h-1.5 rounded-full bg-amber-500 inline-block" />
              {lang === 'zh' ? '暴露 NH' : 'Exposed NH'}
            </span>
          )}
          {onClose && (
            <button
              onClick={onClose}
              className="text-[10.5px] text-slate-500 hover:text-slate-900 font-semibold cursor-pointer pl-1 border-l border-slate-200"
            >
              {lang === 'zh' ? '收起' : 'Hide'}
            </button>
          )}
        </div>
      </div>

      <div ref={trackRef} className="flex items-end gap-[2px] overflow-x-auto pb-1">
        {(activeChain.sequence_residues ?? []).map((r, i) => {
          const ic = (r.icode ?? '').trim();
          const k = `${activeChain.auth_asym_id}:${r.auth_seq_id}:${ic}`;
          const iface = ifaceMap.get(k);
          const cdr = cdrAt(r.auth_seq_id);
          const isExpNh = exposedNhSet.has(`${activeChain.auth_asym_id}:${r.auth_seq_id}`);
          const isHov3d =
            hoveredResidue &&
            hoveredResidue.chain === activeChain.auth_asym_id &&
            hoveredResidue.authSeq === r.auth_seq_id &&
            (!hoveredResidue.icode || hoveredResidue.icode === ic);
          const sasaH = iface ? Math.min(12, Math.max(3, Math.round(iface.sasa / 8))) : 0;
          const bg = isPred
            ? r.bfactor >= 90
              ? 'bg-blue-600 text-white'
              : r.bfactor >= 70
                ? 'bg-sky-400 text-slate-900'
                : r.bfactor >= 50
                  ? 'bg-amber-300 text-slate-900'
                  : 'bg-orange-500 text-white'
            : iface
              ? 'bg-sky-600 text-white'
              : cdr
                ? 'bg-violet-100 text-violet-900'
                : 'bg-slate-100 text-slate-700';

          return (
            <button
              key={`${r.auth_seq_id}${ic}-${i}`}
              data-res-idx={i}
              onClick={() => onFocusResidue(activeChain.auth_asym_id, r.auth_seq_id, iface?.coord, ic)}
              onMouseEnter={() => onHoverResidue?.({ chain: activeChain.auth_asym_id, authSeq: r.auth_seq_id, icode: ic })}
              onMouseLeave={() => onHoverResidue?.(null)}
              title={`${r.resname}${r.auth_seq_id}${ic}${iface ? ` · ΔSASA ${iface.sasa} Å²` : ''}${cdr ? ` · ${cdr}` : ''}${isExpNh ? ' · Exposed NH (N-Me candidate)' : ''}`}
              className="flex flex-col items-center group shrink-0 w-[17px] cursor-pointer"
            >
              <div className="h-[12px] flex items-end justify-center w-[17px]">
                {sasaH > 0 && <div className="w-[9px] rounded-t bg-amber-400" style={{ height: `${sasaH}px` }} />}
              </div>
              <span
                className={`w-[17px] h-[18px] text-[10px] font-mono font-bold leading-[18px] text-center rounded-[3px] group-hover:ring-2 ring-slate-900 ${
                  isHov3d ? 'ring-2 ring-rose-500 scale-110' : ''
                } ${bg}`}
              >
                {r.aa1}
              </span>
              <div className="h-[12px] flex items-center justify-center overflow-visible">
                {isExpNh ? (
                  <span className="w-1.5 h-1.5 rounded-full bg-amber-500" />
                ) : cdr ? (
                  <span className="w-3.5 h-[2.5px] rounded bg-violet-500" />
                ) : i % 10 === 0 ? (
                  <span className="text-[8.5px] font-mono text-slate-400 leading-none">{r.auth_seq_id}</span>
                ) : null}
              </div>
            </button>
          );
        })}
      </div>
    </div>
  );
});
