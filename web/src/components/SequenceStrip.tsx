import React, { useEffect, useMemo, useRef, useState } from 'react';
import { StudioStatePayload } from '../types/studio';

interface Props {
  state: StudioStatePayload;
  lang: 'zh' | 'en';
  onFocusResidue: (chain: string, authSeq: number, coord?: [number, number, number]) => void;
  onClose?: () => void;
}

/**
 * Crisp docked 1D Sequence + ΔSASA + pLDDT + CDR + Cyclic Exposed-NH Strip synced to 3D.
 * Auto-scrolls to the first interface hotspot so users immediately see active pocket residues.
 */
export function SequenceStrip({ state, lang, onFocusResidue, onClose }: Props) {
  const chains = useMemo(
    () => (state.inspect?.chains ?? []).filter((c) => (c.sequence_residues?.length ?? 0) > 0),
    [state.inspect],
  );
  const [selectedChain, setSelectedChain] = useState<string>('');
  const trackRef = useRef<HTMLDivElement | null>(null);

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
      m.set(`${r.chain}:${r.auth_seq_id}`, { sasa: r.buried_sasa_a2 ?? 0, coord: r.coord });
    }
    for (const r of state.interactions?.interface_partner_residues ?? []) {
      m.set(`${r.chain}:${r.auth_seq_id}`, { sasa: r.buried_sasa_a2 ?? 0, coord: r.coord });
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

  // Auto-scroll smoothly toward the first interface hotspot on structure/chain change
  useEffect(() => {
    if (!activeChain || !trackRef.current) return;
    const list = activeChain.sequence_residues ?? [];
    const firstHot = list.findIndex((r) => ifaceMap.has(`${activeChain.auth_asym_id}:${r.auth_seq_id}`));
    if (firstHot > 8) {
      trackRef.current.scrollLeft = Math.max(0, (firstHot - 6) * 19);
    } else {
      trackRef.current.scrollLeft = 0;
    }
  }, [activeChain?.auth_asym_id, state.inspect?.sha256, ifaceMap]);

  if (!activeChain) return null;

  const cdrs = activeChain.cdr_regions ?? [];
  const cdrAt = (seq: number) => cdrs.find((c) => seq >= c.start_auth_seq && seq <= c.end_auth_seq)?.name ?? null;
  const isPred = state.inspect?.source_kind === 'predicted';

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
          {cdrs.length > 0 && (
            <span className="text-[10px] px-1.5 py-0.5 rounded bg-violet-50 text-violet-700 border border-violet-200 shrink-0">
              {cdrs.map((c) => `${c.name} ${c.start_auth_seq}-${c.end_auth_seq}`).join(' · ')}
            </span>
          )}
        </div>

        <div className="flex items-center gap-3 shrink-0 text-[10px] text-slate-500">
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
          const k = `${activeChain.auth_asym_id}:${r.auth_seq_id}`;
          const iface = ifaceMap.get(k);
          const cdr = cdrAt(r.auth_seq_id);
          const isExpNh = exposedNhSet.has(k);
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
              key={`${r.auth_seq_id}${r.icode}-${i}`}
              onClick={() => onFocusResidue(activeChain.auth_asym_id, r.auth_seq_id, iface?.coord)}
              title={`${r.resname}${r.auth_seq_id}${r.icode}${iface ? ` · ΔSASA ${iface.sasa} Å²` : ''}${cdr ? ` · ${cdr}` : ''}${isExpNh ? ' · Exposed NH (N-Me candidate)' : ''}`}
              className="flex flex-col items-center group shrink-0 cursor-pointer"
            >
              <div className="h-[12px] flex items-end justify-center w-[17px]">
                {sasaH > 0 && <div className="w-[9px] rounded-t bg-amber-400" style={{ height: `${sasaH}px` }} />}
              </div>
              <span
                className={`w-[17px] h-[18px] text-[10px] font-mono font-bold leading-[18px] text-center rounded-[3px] group-hover:ring-2 ring-slate-900 ${bg}`}
              >
                {r.aa1}
              </span>
              <div className="h-[12px] flex items-center justify-center">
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
}
