import React from 'react';
import {
  Bookmark,
  Box,
  Camera,
  Crosshair,
  Images,
  Maximize2,
  Pencil,
  Pin,
  RefreshCw,
  Ruler,
  Trash2,
  X,
} from 'lucide-react';
import { SavedScene } from '../types/studio';
import { Lang, StudioStrings } from './i18n';

interface Props {
  lang: Lang;
  t: StudioStrings;
  darkCanvas: boolean;
  isOrtho: boolean;
  measureMode: boolean;
  savedScenes: SavedScene[];
  scenesOpen: boolean;
  sceneRenameId: string | null;
  sceneRenameDraft: string;
  onToggleScenesOpen: () => void;
  onCloseScenes: () => void;
  onStartRename: (id: string, currentName: string) => void;
  onChangeRenameDraft: (val: string) => void;
  onCommitRename: (id: string, val: string) => void;
  onCancelRename: () => void;
  onApplyScene: (sc: SavedScene) => void;
  onUpdateScene: (sc: SavedScene) => void;
  onDeleteScene: (id: string) => void;
  onPocketFocus: () => void;
  onResetView: () => void;
  onToggleOrtho: () => void;
  onToggleMeasure: () => void;
  onCopyHdPng: () => void;
  onSaveScene: () => void;
}

/** Floating bottom-left Quick-Viewpoint HUD + theme-coherent visual Scenes bookmark popover. */
export function ViewportHud({
  lang,
  t,
  isOrtho,
  measureMode,
  savedScenes,
  scenesOpen,
  sceneRenameId,
  sceneRenameDraft,
  onToggleScenesOpen,
  onCloseScenes,
  onStartRename,
  onChangeRenameDraft,
  onCommitRename,
  onCancelRename,
  onApplyScene,
  onUpdateScene,
  onDeleteScene,
  onPocketFocus,
  onResetView,
  onToggleOrtho,
  onToggleMeasure,
  onCopyHdPng,
  onSaveScene,
}: Props) {
  const hudBtn = (
    key: string,
    Icon: any,
    label: string,
    hint: string,
    fn: () => void,
    active: boolean,
  ) => (
    <button
      key={key}
      data-testid={`hud-${key}`}
      onClick={fn}
      title={hint ? `${label} · ${hint}` : label}
      className={`px-2 py-1.5 rounded-lg flex items-center gap-1.5 text-[11px] font-semibold cursor-pointer transition-colors ${
        active
          ? key === 'measure'
            ? 'bg-[var(--fm-danger-ink)] text-white'
            : 'bg-[var(--fm-accent)] text-white'
          : 'text-[var(--fm-ink-secondary)] hover:text-[var(--fm-ink-primary)] hover:bg-[var(--fm-bg-hover)]'
      }`}
    >
      <Icon className="w-3.5 h-3.5" />
      <span className="hidden 2xl:inline">{label}</span>
    </button>
  );

  return (
    <div className="absolute bottom-3 left-3 z-20 flex flex-col items-start gap-1.5 max-w-[calc(100%-24px)] figmol-fade-in">
      {savedScenes.length > 0 && (
        <div className="relative">
          <button
            data-testid="btn-scenes"
            onClick={onToggleScenesOpen}
            className={`inline-flex items-center gap-1.5 pl-2.5 pr-2.5 py-1 rounded-full text-[11px] font-semibold cursor-pointer transition ${
              scenesOpen
                ? 'bg-[var(--fm-accent)] text-white shadow-[var(--fm-shadow-xs)]'
                : 'fm-glass text-[var(--fm-ink-primary)] hover:border-[var(--fm-accent)]'
            }`}
            title={t.scenesTitle}
          >
            <Images className="w-3.5 h-3.5" />
            <span className="fm-num">
              {t.scenes} ({savedScenes.length})
            </span>
          </button>
          {scenesOpen && (
            <>
              <div className="fixed inset-0 z-30" onClick={onCloseScenes} />
              <div
                data-testid="scenes-popover"
                className="fm-popover absolute bottom-[calc(100%+8px)] left-0 z-40 w-[272px] max-h-[56vh] overflow-y-auto rounded-xl p-2 space-y-1.5 figmol-fade-in"
              >
                <div className="flex items-center justify-between px-1 py-0.5">
                  <span className="fm-eyebrow">{t.scenesTitle}</span>
                  <button
                    onClick={onCloseScenes}
                    className="p-0.5 rounded text-[var(--fm-ink-muted)] hover:text-[var(--fm-ink-primary)] cursor-pointer"
                  >
                    <X className="w-3.5 h-3.5" />
                  </button>
                </div>
                {savedScenes.map((sc, i) => (
                  <div
                    key={sc.id}
                    className="group rounded-lg border border-[var(--fm-border-hairline)] bg-[var(--fm-bg-surface)] hover:border-[var(--fm-accent)] transition overflow-hidden"
                  >
                    <div className="flex items-stretch gap-2">
                      <button
                        onClick={() => onApplyScene(sc)}
                        title={t.sceneJump}
                        className="shrink-0 cursor-pointer"
                      >
                        {sc.thumbnail ? (
                          <img src={sc.thumbnail} alt="" className="w-[74px] h-[46px] object-cover" />
                        ) : (
                          <div className="w-[74px] h-[46px] bg-[var(--fm-bg-subtle)] flex items-center justify-center text-[10px] fm-num font-bold text-[var(--fm-ink-muted)]">
                            {i + 1}
                          </div>
                        )}
                      </button>
                      <div className="flex-1 min-w-0 py-1.5 pr-1.5 flex flex-col justify-between">
                        {sceneRenameId === sc.id ? (
                          <input
                            autoFocus
                            value={sceneRenameDraft}
                            onChange={(e) => onChangeRenameDraft(e.target.value)}
                            onBlur={() => onCommitRename(sc.id, sceneRenameDraft)}
                            onKeyDown={(e) => {
                              if (e.key === 'Enter') onCommitRename(sc.id, sceneRenameDraft);
                              if (e.key === 'Escape') onCancelRename();
                            }}
                            className="w-full px-1.5 py-0.5 rounded border border-[var(--fm-accent)] bg-[var(--fm-bg-surface)] text-[11.5px] font-semibold text-[var(--fm-ink-primary)] focus:outline-none"
                          />
                        ) : (
                          <button
                            onClick={() => onApplyScene(sc)}
                            title={t.sceneJump}
                            className="text-left text-[11.5px] font-semibold text-[var(--fm-ink-primary)] truncate cursor-pointer hover:text-[var(--fm-accent-ink)]"
                          >
                            {sc.name}
                          </button>
                        )}
                        <div className="flex items-center gap-0.5">
                          <button
                            onClick={() => onUpdateScene(sc)}
                            title={t.sceneUpdate}
                            className="p-1 rounded text-[var(--fm-ink-muted)] hover:text-[var(--fm-accent-ink)] hover:bg-[var(--fm-bg-hover)] cursor-pointer"
                          >
                            <RefreshCw className="w-3 h-3" />
                          </button>
                          <button
                            onClick={() => onStartRename(sc.id, sc.name)}
                            title={t.sceneRename}
                            className="p-1 rounded text-[var(--fm-ink-muted)] hover:text-[var(--fm-ink-primary)] hover:bg-[var(--fm-bg-hover)] cursor-pointer"
                          >
                            <Pencil className="w-3 h-3" />
                          </button>
                          <button
                            onClick={() => onApplyScene(sc)}
                            title={t.sceneJump}
                            className="p-1 rounded text-[var(--fm-ink-muted)] hover:text-[var(--fm-accent-ink)] hover:bg-[var(--fm-bg-hover)] cursor-pointer"
                          >
                            <Pin className="w-3 h-3" />
                          </button>
                          <button
                            onClick={() => onDeleteScene(sc.id)}
                            title={t.sceneDelete}
                            className="p-1 rounded text-[var(--fm-ink-muted)] hover:text-[var(--fm-danger-ink)] hover:bg-[var(--fm-danger-bg)] cursor-pointer ml-auto"
                          >
                            <Trash2 className="w-3 h-3" />
                          </button>
                        </div>
                      </div>
                    </div>
                  </div>
                ))}
              </div>
            </>
          )}
        </div>
      )}

      {/* Apple-grade Frosted Glass HUD with Hairline Group Separators: Camera | Measure | Capture */}
      <div data-testid="viewport-hud" className="fm-glass flex items-center gap-0.5 p-1 rounded-xl transition">
        {hudBtn('focus', Crosshair, lang === 'zh' ? '口袋聚焦' : 'Pocket', 'F', onPocketFocus, false)}
        {hudBtn('overview', Maximize2, lang === 'zh' ? '全景' : 'Overview', 'R', onResetView, false)}
        {hudBtn('ortho', Box, lang === 'zh' ? '正交' : 'Ortho', '', onToggleOrtho, isOrtho)}
        <span className="w-px h-4 bg-[var(--fm-border-hairline)] mx-0.5" />
        {hudBtn('measure', Ruler, lang === 'zh' ? '测距' : 'Measure', 'M', onToggleMeasure, measureMode)}
        <span className="w-px h-4 bg-[var(--fm-border-hairline)] mx-0.5" />
        {hudBtn('copy', Camera, lang === 'zh' ? '复制高清图' : 'Copy PNG', '⇧C', onCopyHdPng, false)}
        {hudBtn('scene', Bookmark, lang === 'zh' ? '保存机位' : 'Save Scene', '', onSaveScene, scenesOpen)}
      </div>
    </div>
  );
}
