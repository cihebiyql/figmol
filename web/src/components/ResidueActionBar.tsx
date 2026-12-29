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

/** Weightless frosted residue micro-action capsule (3D / 2D / 1D click -> act in 1 click). */
export function ResidueActionBar({
  displayLabel,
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
      className="fm-glass absolute bottom-14 left-1/2 -translate-x-1/2 z-30 flex items-center gap-0.5 p-1 pl-1.5 rounded-full figmol-fade-in w-max max-w-[calc(100%-24px)] overflow-x-auto"
    >
      <span className="px-2.5 py-0.5 rounded-full bg-[var(--fm-bg-subtle)] text-[11px] font-bold fm-mono fm-num text-[var(--fm-ink-primary)] shrink-0">
        {displayLabel}
      </span>
      <span className="w-px h-3.5 bg-[var(--fm-border-hairline)] mx-1 shrink-0" />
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
          className="px-2 py-1 rounded-full flex items-center gap-1 text-[11px] font-semibold text-[var(--fm-ink-secondary)] hover:text-[var(--fm-ink-primary)] hover:bg-[var(--fm-bg-hover)] whitespace-nowrap shrink-0 cursor-pointer transition-colors"
        >
          <Icon className="w-3.5 h-3.5 shrink-0" />
          <span className="hidden lg:inline whitespace-nowrap">{label}</span>
        </button>
      ))}
      <button
        data-testid="residue-action-close"
        onClick={onClose}
        title={t.close}
        className="p-1.5 rounded-full text-[var(--fm-ink-muted)] hover:text-[var(--fm-ink-primary)] hover:bg-[var(--fm-bg-hover)] cursor-pointer transition-colors"
      >
        <X className="w-3.5 h-3.5" />
      </button>
    </div>
  );
}
