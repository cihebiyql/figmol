import React from 'react';
import { Atom, Crosshair, FlaskConical, Ruler, Tag, X } from 'lucide-react';
import { StudioStrings } from './i18n';

export interface ActiveResidueSelection {
  chain: string;
  authSeq: number;
  icode: string;
  resname?: string;
  coord?: [number, number, number];
}

interface Props {
  activeResidue: ActiveResidueSelection;
  displayLabel: string;
  darkCanvas: boolean;
  t: StudioStrings;
  onFocus: () => void;
  onSticks: () => void;
  onLabel: () => void;
  onModAdvisor: () => void;
  onMeasure: () => void;
  onClose: () => void;
}

/** Weightless residue micro-action pill (3D / 2D / 1D click -> act in 1 click, zero drawer hijack). */
export function ResidueActionBar({
  displayLabel,
  darkCanvas,
  t,
  onFocus,
  onSticks,
  onLabel,
  onModAdvisor,
  onMeasure,
  onClose,
}: Props) {
  return (
    <div
      data-testid="residue-action-bar"
      className={`absolute bottom-14 left-1/2 -translate-x-1/2 z-30 flex items-center gap-0.5 p-1 pl-2.5 rounded-full border shadow-lg backdrop-blur-md figmol-fade-in w-max max-w-[calc(100%-24px)] overflow-x-auto ${
        darkCanvas ? 'bg-slate-900/88 border-white/15' : 'bg-white/95 border-slate-200'
      }`}
    >
      <span
        className={`text-[11.5px] font-bold font-mono mr-1 shrink-0 ${
          darkCanvas ? 'text-slate-100' : 'text-slate-900'
        }`}
      >
        {displayLabel}
      </span>
      {[
        { key: 'focus', icon: Crosshair, label: t.focus, fn: onFocus },
        { key: 'sticks', icon: Atom, label: t.sticks, fn: onSticks },
        { key: 'label', icon: Tag, label: t.label, fn: onLabel },
        { key: 'mod', icon: FlaskConical, label: t.modAdvisor, fn: onModAdvisor },
        { key: 'measure', icon: Ruler, label: t.measure, fn: onMeasure },
      ].map(({ key, icon: Icon, label, fn }) => (
        <button
          key={key}
          data-testid={`residue-action-${key}`}
          onClick={fn}
          title={label}
          className={`px-2 py-1 rounded-full flex items-center gap-1 text-[11px] font-semibold whitespace-nowrap shrink-0 cursor-pointer transition-colors ${
            darkCanvas ? 'text-slate-200 hover:bg-white/12' : 'text-slate-600 hover:bg-slate-900/[0.06] hover:text-slate-900'
          }`}
        >
          <Icon className="w-3.5 h-3.5 shrink-0" />
          <span className="hidden lg:inline whitespace-nowrap">{label}</span>
        </button>
      ))}
      <button
        data-testid="residue-action-close"
        onClick={onClose}
        title={t.close}
        className={`p-1.5 rounded-full cursor-pointer transition-colors ${
          darkCanvas ? 'text-slate-400 hover:text-white hover:bg-white/12' : 'text-slate-400 hover:text-slate-900 hover:bg-slate-100'
        }`}
      >
        <X className="w-3.5 h-3.5" />
      </button>
    </div>
  );
}
