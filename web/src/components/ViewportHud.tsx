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

/** Floating bottom-left Quick-Viewpoint HUD + visual Scenes bookmark popover. */
export function ViewportHud({
  lang,
  t,
  darkCanvas,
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
  return (
    <div className="absolute bottom-3 left-3 z-20 flex flex-col items-start gap-1.5 max-w-[calc(100%-24px)] figmol-fade-in">
      {savedScenes.length > 0 && (
        <div className="relative">
          <button
            data-testid="btn-scenes"
            onClick={onToggleScenesOpen}
            className={`inline-flex items-center gap-1.5 pl-2 pr-2.5 py-1 rounded-full border text-[11px] font-semibold backdrop-blur-md cursor-pointer transition ${
              scenesOpen
                ? 'bg-sky-600 text-white border-sky-600'
                : darkCanvas
                  ? 'bg-slate-900/75 border-white/15 text-slate-100 hover:border-sky-400/70'
                  : 'bg-white/88 border-slate-200 text-slate-700 hover:border-sky-400'
            }`}
            title={t.scenesTitle}
          >
            <Images className="w-3.5 h-3.5" />
            {t.scenes} ({savedScenes.length})
          </button>
          {scenesOpen && (
            <>
              <div className="fixed inset-0 z-30" onClick={onCloseScenes} />
              <div
                data-testid="scenes-popover"
                className="absolute bottom-[calc(100%+8px)] left-0 z-40 w-[268px] max-h-[56vh] overflow-y-auto rounded-xl bg-white/97 backdrop-blur-md border border-slate-200 shadow-xl p-2 space-y-1.5 figmol-fade-in"
              >
                <div className="flex items-center justify-between px-0.5">
                  <span className="text-[10.5px] font-semibold uppercase tracking-[0.12em] text-slate-400">
                    {t.scenesTitle}
                  </span>
                  <button
                    onClick={onCloseScenes}
                    className="p-0.5 rounded text-slate-400 hover:text-slate-700 cursor-pointer"
                  >
                    <X className="w-3.5 h-3.5" />
                  </button>
                </div>
                {savedScenes.map((sc, i) => (
                  <div
                    key={sc.id}
                    className="group rounded-lg border border-slate-200 bg-white hover:border-sky-300 transition overflow-hidden"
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
                          <div className="w-[74px] h-[46px] bg-slate-100 flex items-center justify-center text-[10px] font-bold text-slate-400">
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
                            className="w-full px-1.5 py-0.5 rounded border border-sky-400 text-[11.5px] font-semibold text-slate-800 focus:outline-none"
                          />
                        ) : (
                          <button
                            onClick={() => onApplyScene(sc)}
                            title={t.sceneJump}
                            className="text-left text-[11.5px] font-semibold text-slate-800 truncate cursor-pointer hover:text-sky-700"
                          >
                            {sc.name}
                          </button>
                        )}
                        <div className="flex items-center gap-0.5">
                          <button
                            onClick={() => onUpdateScene(sc)}
                            title={t.sceneUpdate}
                            className="p-1 rounded text-slate-400 hover:text-sky-700 hover:bg-sky-50 cursor-pointer"
                          >
                            <RefreshCw className="w-3 h-3" />
                          </button>
                          <button
                            onClick={() => onStartRename(sc.id, sc.name)}
                            title={t.sceneRename}
                            className="p-1 rounded text-slate-400 hover:text-slate-800 hover:bg-slate-100 cursor-pointer"
                          >
                            <Pencil className="w-3 h-3" />
                          </button>
                          <button
                            onClick={() => onApplyScene(sc)}
                            title={t.sceneJump}
                            className="p-1 rounded text-slate-400 hover:text-sky-700 hover:bg-sky-50 cursor-pointer"
                          >
                            <Pin className="w-3 h-3" />
                          </button>
                          <button
                            onClick={() => onDeleteScene(sc.id)}
                            title={t.sceneDelete}
                            className="p-1 rounded text-slate-400 hover:text-rose-600 hover:bg-rose-50 cursor-pointer ml-auto"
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

      <div
        data-testid="viewport-hud"
        className={`flex items-center gap-0.5 p-1 rounded-xl border shadow-sm backdrop-blur-md transition ${
          darkCanvas ? 'bg-slate-900/65 border-white/12' : 'bg-white/85 border-slate-200/90'
        }`}
      >
        {[
          { key: 'focus', icon: Crosshair, label: lang === 'zh' ? '口袋聚焦' : 'Pocket', hint: 'F', fn: onPocketFocus, active: false },
          { key: 'overview', icon: Maximize2, label: lang === 'zh' ? '全景' : 'Overview', hint: 'R', fn: onResetView, active: false },
          { key: 'ortho', icon: Box, label: lang === 'zh' ? '正交' : 'Ortho', hint: '', fn: onToggleOrtho, active: isOrtho },
          { key: 'measure', icon: Ruler, label: lang === 'zh' ? '测距' : 'Measure', hint: 'M', fn: onToggleMeasure, active: measureMode },
          { key: 'copy', icon: Camera, label: lang === 'zh' ? '复制高清图' : 'Copy PNG', hint: '⇧C', fn: onCopyHdPng, active: false },
          { key: 'scene', icon: Bookmark, label: lang === 'zh' ? '保存机位' : 'Save Scene', hint: '', fn: onSaveScene, active: scenesOpen },
        ].map(({ key, icon: Icon, label, hint, fn, active }) => (
          <button
            key={key}
            data-testid={`hud-${key}`}
            onClick={fn}
            title={hint ? `${label} · ${hint}` : label}
            className={`group/hud relative px-2 py-1.5 rounded-lg flex items-center gap-1.5 text-[11px] font-semibold cursor-pointer transition-colors ${
              active
                ? key === 'measure'
                  ? 'bg-rose-600 text-white'
                  : 'bg-sky-600 text-white'
                : darkCanvas
                  ? 'text-slate-200 hover:bg-white/12'
                  : 'text-slate-600 hover:bg-slate-900/[0.06] hover:text-slate-900'
            }`}
          >
            <Icon className="w-3.5 h-3.5" />
            <span className="hidden 2xl:inline">{label}</span>
          </button>
        ))}
      </div>
    </div>
  );
}
