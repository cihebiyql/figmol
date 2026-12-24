import React, { useState } from 'react';
import { Eye, EyeOff, Layers, Plus, Ruler, Trash2, X } from 'lucide-react';
import { studioApi } from '../api/client';
import { CustomMeasurementItem, CustomSelectionItem, PickedAtomInfo, StudioStatePayload } from '../types/studio';

interface Props {
  state: StudioStatePayload;
  lang: 'zh' | 'en';
  measureMode: boolean;
  measureStart: PickedAtomInfo | null;
  onToggleMeasureMode: () => void;
  onStateChange: (next: StudioStatePayload) => void;
  onFlash: (msg: string) => void;
  onClose: () => void;
}

const RECEPTOR_MODES = [
  { id: 'cartoon', zh: '纯飘带', en: 'Cartoon', descZh: '干净二级结构', descEn: 'Clean ribbon' },
  { id: 'cartoon_surface', zh: '飘带+表面', en: 'Cartoon+Surf', descZh: '半透明分子壳', descEn: 'Ribbon + shell' },
  { id: 'surface', zh: '纯表面', en: 'Solid Surface', descZh: '完整口袋表面', descEn: 'Molecular surface' },
  { id: 'surface_esp', zh: '电荷表面', en: 'Charge Surf', descZh: '红酸/白中/蓝碱', descEn: 'Formal charge' },
  { id: 'surface_hydrophobicity', zh: '疏水表面', en: 'Hydrophobic', descZh: '琥珀金↔天蓝', descEn: 'Kyte-Doolittle' },
  { id: 'spacefill', zh: '球形插画', en: 'Spacefill', descZh: 'Goodsell 质感', descEn: 'Atomic spheres' },
] as const;

const PARTNER_MODES = [
  { id: 'ball_and_stick', zh: '球棍', en: 'Sticks' },
  { id: 'licorice', zh: '细棍', en: 'Thin' },
  { id: 'cartoon', zh: '飘带', en: 'Ribbon' },
  { id: 'spacefill', zh: '球形', en: 'Spheres' },
] as const;

const CHAIN_SWATCHES = ['#94A3B8', '#0284C7', '#0D9488', '#D97706', '#E11D48', '#7C3AED'];

export function AppearanceDrawer({
  state,
  lang,
  measureMode,
  measureStart,
  onToggleMeasureMode,
  onStateChange,
  onFlash,
  onClose,
}: Props) {
  const [withinRadius, setWithinRadius] = useState<number>(5.0);
  const [withinRepr, setWithinRepr] = useState<'ball_and_stick' | 'licorice' | 'surface' | 'spacefill'>('ball_and_stick');
  const [withinColor, setWithinColor] = useState<string>('#F59E0B');
  const [busySel, setBusySel] = useState(false);

  const layers = state.spec.layers;
  const post = state.spec.postprocessing;
  const ann = state.spec.annotations;
  const hiddenChains: string[] = layers.hidden_chains ?? [];
  const chainColors: Record<string, string> = layers.chain_colors ?? {};
  const selections: CustomSelectionItem[] = layers.custom_selections ?? [];
  const measurements: CustomMeasurementItem[] = layers.custom_measurements ?? [];

  const patch = async (reason: string, updates: Record<string, any>) => {
    try {
      const next = await studioApi.applyPatch(reason, updates);
      onStateChange(next);
    } catch (e: any) {
      onFlash(e?.message || 'Update failed');
    }
  };

  const handleSetReceptorMode = (modeId: string) => {
    const defaultOpacity =
      modeId === 'cartoon'
        ? 0.0
        : modeId === 'cartoon_surface'
          ? Math.max(0.24, Math.min(0.45, layers.receptor_surface_opacity || 0.28))
          : 0.92;
    const goodsell = modeId === 'spacefill';
    patch(`Receptor ${modeId}`, {
      layers: { receptor_repr: modeId, receptor_surface_opacity: defaultOpacity },
      postprocessing: { goodsell_mode: goodsell },
    });
  };

  const toggleChainHidden = (ch: string) => {
    const next = hiddenChains.includes(ch) ? hiddenChains.filter((x) => x !== ch) : [...hiddenChains, ch];
    patch(`Chain ${ch} visibility`, { layers: { hidden_chains: next } });
  };

  const setChainColor = (ch: string, color: string | null) => {
    const next = { ...chainColors };
    if (!color) delete next[ch];
    else next[ch] = color;
    patch(`Chain ${ch} color`, { layers: { chain_colors: next } });
  };

  const handleAddWithinSelection = async () => {
    setBusySel(true);
    try {
      const next = await studioApi.createWithinSelection({
        name: lang === 'zh' ? `口袋 ${withinRadius}Å` : `Within ${withinRadius}Å`,
        radius_angstrom: withinRadius,
        representation: withinRepr,
        color: withinColor,
        opacity: withinRepr === 'surface' ? 0.65 : 1.0,
      });
      onStateChange(next);
      onFlash(lang === 'zh' ? `已创建配体周围 ${withinRadius} Å 选区` : `Created within-${withinRadius} Å selection`);
    } catch (e: any) {
      onFlash(e?.message || 'Selection failed');
    } finally {
      setBusySel(false);
    }
  };

  const toggleSelectionVisible = (id: string) => {
    const next = selections.map((s) => (s.id === id ? { ...s, visible: !s.visible } : s));
    patch('Toggle selection', { layers: { custom_selections: next } });
  };

  const removeSelection = (id: string) => {
    const next = selections.filter((s) => s.id !== id);
    patch('Delete selection', { layers: { custom_selections: next } });
  };

  const removeMeasurement = (id: string) => {
    const next = measurements.filter((m) => m.id !== id);
    patch('Delete measurement', { layers: { custom_measurements: next } });
  };

  return (
    <div className="h-full flex flex-col bg-white">
      <div className="flex items-center justify-between px-4 py-3 border-b border-slate-200 shrink-0">
        <div className="flex items-center gap-2">
          <Layers className="w-4 h-4 text-sky-600" />
          <h3 className="text-sm font-bold text-slate-900">
            {lang === 'zh' ? '表面外观 · 切面 · 测距与选区' : 'Surface, Slab, Measure & Selections'}
          </h3>
        </div>
        <button onClick={onClose} className="p-1 rounded-lg hover:bg-slate-100 text-slate-500 cursor-pointer">
          <X className="w-4 h-4" />
        </button>
      </div>

      <div className="flex-1 overflow-y-auto p-3.5 space-y-4 text-xs">
        {/* 1. Receptor Surface & Representation */}
        <section className="space-y-2">
          <div className="flex items-center justify-between">
            <span className="font-bold text-slate-800">{lang === 'zh' ? '受体蛋白表面与表示' : 'Receptor Surface & Style'}</span>
            <div className="flex rounded-md border border-slate-200 overflow-hidden text-[10.5px]">
              {(['molecular', 'gaussian'] as const).map((st) => (
                <button
                  key={st}
                  onClick={() => patch(`Surface ${st}`, { layers: { surface_type: st } })}
                  className={`px-2 py-0.5 font-semibold cursor-pointer ${
                    (layers.surface_type ?? 'molecular') === st ? 'bg-slate-900 text-white' : 'bg-white text-slate-600 hover:bg-slate-50'
                  }`}
                >
                  {st === 'molecular' ? (lang === 'zh' ? '分子表面' : 'Mol') : lang === 'zh' ? '高斯表面' : 'Gauss'}
                </button>
              ))}
            </div>
          </div>

          <div className="grid grid-cols-3 gap-1.5">
            {RECEPTOR_MODES.map((m) => {
              const active = layers.receptor_repr === m.id;
              return (
                <button
                  key={m.id}
                  data-testid={`surf-${m.id}`}
                  onClick={() => handleSetReceptorMode(m.id)}
                  className={`px-2 py-2 rounded-lg border text-left transition cursor-pointer ${
                    active
                      ? 'bg-sky-50 border-sky-500 ring-1 ring-sky-400/30 text-sky-950'
                      : 'bg-white border-slate-200 hover:border-slate-300 text-slate-700'
                  }`}
                >
                  <div className="font-bold text-[11px] leading-tight">{lang === 'zh' ? m.zh : m.en}</div>
                  <div className="text-[9.5px] text-slate-400 mt-0.5 truncate">{lang === 'zh' ? m.descZh : m.descEn}</div>
                </button>
              );
            })}
          </div>

          {/* Surface Opacity Slider */}
          <div className="bg-slate-50 rounded-lg p-2.5 border border-slate-200/80 space-y-1.5">
            <div className="flex items-center justify-between text-[11px]">
              <span className="font-semibold text-slate-700">{lang === 'zh' ? '表面不透明度' : 'Surface Opacity'}</span>
              <span className="font-mono font-bold text-sky-700">{Math.round((layers.receptor_surface_opacity ?? 0.22) * 100)}%</span>
            </div>
            <input
              type="range"
              min={0}
              max={100}
              step={2}
              value={Math.round((layers.receptor_surface_opacity ?? 0.22) * 100)}
              onChange={(e) => {
                const op = Number(e.target.value) / 100;
                const nextRepr =
                  op > 0.02 && layers.receptor_repr === 'cartoon' ? 'cartoon_surface' : layers.receptor_repr;
                patch('Surface opacity', { layers: { receptor_repr: nextRepr, receptor_surface_opacity: op } });
              }}
              className="w-full accent-sky-600 cursor-pointer"
            />
          </div>

          {/* Partner / Ligand representation */}
          <div className="flex items-center justify-between pt-1">
            <span className="font-semibold text-slate-700">{lang === 'zh' ? '配体 / 多肽表示' : 'Ligand / Peptide'}</span>
            <div className="flex rounded-lg border border-slate-200 overflow-hidden text-[11px]">
              {PARTNER_MODES.map((pm) => (
                <button
                  key={pm.id}
                  onClick={() => patch(`Partner ${pm.id}`, { layers: { partner_repr: pm.id } })}
                  className={`px-2 py-1 font-semibold cursor-pointer ${
                    layers.partner_repr === pm.id ? 'bg-slate-900 text-white' : 'bg-white text-slate-600 hover:bg-slate-50'
                  }`}
                >
                  {lang === 'zh' ? pm.zh : pm.en}
                </button>
              ))}
            </div>
          </div>
        </section>

        {/* 2. Depth Slab Clipping, Projection & Scene Toggles */}
        <section className="pt-3 border-t border-slate-200/80 space-y-2.5">
          <div className="flex items-center justify-between">
            <span className="font-bold text-slate-800">{lang === 'zh' ? '切面 (Slab) · 投影与场景' : 'Slab Clipping & Camera'}</span>
            <div className="flex rounded-md border border-slate-200 overflow-hidden text-[10.5px]">
              {(['perspective', 'orthographic'] as const).map((cm) => (
                <button
                  key={cm}
                  onClick={() => patch(`Camera ${cm}`, { postprocessing: { camera_mode: cm } })}
                  className={`px-2 py-0.5 font-semibold cursor-pointer ${
                    (post.camera_mode ?? 'perspective') === cm ? 'bg-slate-900 text-white' : 'bg-white text-slate-600'
                  }`}
                >
                  {cm === 'perspective' ? (lang === 'zh' ? '透视' : 'Persp') : lang === 'zh' ? '正交' : 'Ortho'}
                </button>
              ))}
            </div>
          </div>

          <div className="grid grid-cols-2 gap-2">
            <div className="bg-slate-50 rounded-lg p-2 border border-slate-200/80">
              <div className="flex justify-between text-[10.5px] mb-1">
                <span className="font-semibold text-slate-700">{lang === 'zh' ? '口袋切面' : 'Slab Cut'}</span>
                <span className="font-mono text-sky-700 font-bold">{Math.round(post.clip_near ?? 0)}%</span>
              </div>
              <input
                type="range"
                min={0}
                max={80}
                step={2}
                value={Math.round(post.clip_near ?? 0)}
                onChange={(e) => patch('Slab clip', { postprocessing: { clip_near: Number(e.target.value) } })}
                className="w-full accent-sky-600 cursor-pointer"
              />
            </div>
            <div className="bg-slate-50 rounded-lg p-2 border border-slate-200/80">
              <div className="flex justify-between text-[10.5px] mb-1">
                <span className="font-semibold text-slate-700">{lang === 'zh' ? '景深雾效' : 'Depth Fog'}</span>
                <span className="font-mono text-sky-700 font-bold">{Math.round(post.fog_intensity ?? 18)}%</span>
              </div>
              <input
                type="range"
                min={0}
                max={75}
                step={3}
                value={Math.round(post.fog_intensity ?? 18)}
                onChange={(e) => patch('Depth fog', { postprocessing: { fog_intensity: Number(e.target.value) } })}
                className="w-full accent-sky-600 cursor-pointer"
              />
            </div>
          </div>

          {/* Background swatches & crisp toggles */}
          <div className="flex items-center justify-between">
            <span className="font-semibold text-slate-700">{lang === 'zh' ? '画布底色' : 'Background'}</span>
            <div className="flex items-center gap-1.5">
              {[
                { hex: '#FFFFFF', zh: '纯白', en: 'White' },
                { hex: '#F1F5F9', zh: '柔灰', en: 'Slate' },
                { hex: '#0F172A', zh: '暗黑', en: 'Dark' },
              ].map((bg) => (
                <button
                  key={bg.hex}
                  onClick={() => patch(`BG ${bg.hex}`, { postprocessing: { background: bg.hex } })}
                  className={`px-2 py-0.5 rounded-md border text-[10.5px] font-semibold cursor-pointer ${
                    post.background.toUpperCase() === bg.hex
                      ? 'border-sky-500 bg-sky-50 text-sky-800'
                      : 'border-slate-200 bg-white text-slate-600'
                  }`}
                >
                  {lang === 'zh' ? bg.zh : bg.en}
                </button>
              ))}
            </div>
          </div>

          <div className="flex flex-wrap gap-1.5">
            {[
              { key: 'sidechains', label: lang === 'zh' ? '界面侧链' : 'Pocket Sticks', on: !!layers.show_interface_sidechains, fn: () => patch('Sidechains', { layers: { show_interface_sidechains: !layers.show_interface_sidechains } }) },
              { key: 'waters', label: lang === 'zh' ? '水分子' : 'Waters', on: !!layers.show_waters, fn: () => patch('Waters', { layers: { show_waters: !layers.show_waters } }) },
              { key: 'metals', label: lang === 'zh' ? '金属' : 'Metals', on: !!layers.show_metals, fn: () => patch('Metals', { layers: { show_metals: !layers.show_metals } }) },
              { key: 'labels', label: lang === 'zh' ? '3D 标签' : '3D Labels', on: !!ann.show_residue_labels, fn: () => patch('Labels', { annotations: { show_residue_labels: !ann.show_residue_labels } }) },
              { key: 'outline', label: lang === 'zh' ? '墨线描边' : 'Outline', on: !!post.outline_enabled, fn: () => patch('Outline', { postprocessing: { outline_enabled: !post.outline_enabled } }) },
              { key: 'plddt', label: 'pLDDT', on: !!layers.color_by_plddt, fn: () => patch('pLDDT color', { layers: { color_by_plddt: !layers.color_by_plddt } }) },
            ].map((t) => (
              <button
                key={t.key}
                onClick={t.fn}
                className={`px-2 py-1 rounded-md text-[10.5px] font-semibold border cursor-pointer transition ${
                  t.on ? 'bg-slate-900 text-white border-slate-900' : 'bg-white text-slate-500 border-slate-200 hover:bg-slate-50'
                }`}
              >
                {t.label}
              </button>
            ))}
          </div>
        </section>

        {/* 3. Per-Chain Visibility & Color Picker */}
        {(state.inspect?.chains?.length ?? 0) > 0 && (
          <section className="pt-3 border-t border-slate-200/80 space-y-1.5">
            <span className="font-bold text-slate-800 block">{lang === 'zh' ? '按链显隐与配色' : 'Chains & Colors'}</span>
            {state.inspect!.chains.map((ch) => {
              const hidden = hiddenChains.includes(ch.auth_asym_id);
              const curCol = chainColors[ch.auth_asym_id];
              return (
                <div key={ch.auth_asym_id} className="flex items-center justify-between bg-slate-50 rounded-lg px-2.5 py-1.5 border border-slate-200/80">
                  <div className="flex items-center gap-2 min-w-0">
                    <button
                      onClick={() => toggleChainHidden(ch.auth_asym_id)}
                      className={`p-1 rounded cursor-pointer ${hidden ? 'text-slate-300' : 'text-slate-700 hover:bg-slate-200/70'}`}
                      title={hidden ? 'Show chain' : 'Hide chain'}
                    >
                      {hidden ? <EyeOff className="w-3.5 h-3.5" /> : <Eye className="w-3.5 h-3.5" />}
                    </button>
                    <span className={`font-bold ${hidden ? 'line-through text-slate-400' : 'text-slate-800'}`}>
                      Chain {ch.auth_asym_id}
                    </span>
                    <span className="text-[10px] text-slate-400 truncate">({ch.polymer_length || ch.ligands.length})</span>
                  </div>
                  <div className="flex items-center gap-1">
                    {CHAIN_SWATCHES.map((sw) => (
                      <button
                        key={sw}
                        onClick={() => setChainColor(ch.auth_asym_id, curCol === sw ? null : sw)}
                        className={`w-3.5 h-3.5 rounded-full cursor-pointer transition ${
                          curCol === sw ? 'ring-2 ring-slate-900 ring-offset-1 scale-110' : 'opacity-80 hover:opacity-100'
                        }`}
                        style={{ backgroundColor: sw }}
                      />
                    ))}
                  </div>
                </div>
              );
            })}
          </section>
        )}

        {/* 4. PyMOL Free 2-Point Distance Measurement */}
        <section className="pt-3 border-t border-slate-200/80 space-y-2">
          <div className="flex items-center justify-between">
            <span className="font-bold text-slate-800 flex items-center gap-1.5">
              <Ruler className="w-3.5 h-3.5 text-rose-600" />
              {lang === 'zh' ? '自由两点测距 (Measure)' : 'Free 2-Point Measure'}
            </span>
            <button
              data-testid="btn-measure-toggle"
              onClick={onToggleMeasureMode}
              className={`px-2.5 py-1 rounded-lg text-[11px] font-bold cursor-pointer transition ${
                measureMode
                  ? 'bg-rose-600 text-white'
                  : 'bg-rose-50 text-rose-700 border border-rose-200 hover:bg-rose-100'
              }`}
            >
              {measureMode ? (lang === 'zh' ? '退出测距' : 'Stop') : lang === 'zh' ? '点选测距' : 'Start'}
            </button>
          </div>
          {measureMode && (
            <div className="p-2 rounded-lg bg-rose-50 border border-rose-200 text-[11px] text-rose-900 font-medium">
              {measureStart
                ? lang === 'zh'
                  ? `已选起点 ${measureStart.label}，请在 3D 画面点击第二个原子…`
                  : `Start: ${measureStart.label}. Click a second atom in 3D…`
                : lang === 'zh'
                  ? '请在左侧 3D 结构上依次点击两个任意原子测量距离 (Å)。'
                  : 'Click any two atoms in the 3D canvas to measure distance (Å).'}
            </div>
          )}
          {measurements.length > 0 && (
            <div className="space-y-1">
              {measurements.map((m) => (
                <div key={m.id} className="flex items-center justify-between px-2.5 py-1.5 rounded-lg bg-white border border-slate-200 text-[11px]">
                  <span className="truncate font-medium text-slate-700">
                    {m.label1} ↔ {m.label2}
                  </span>
                  <div className="flex items-center gap-1.5 shrink-0">
                    <span className="font-bold text-rose-600">{m.distance.toFixed(2)} Å</span>
                    <button onClick={() => removeMeasurement(m.id)} className="text-slate-400 hover:text-rose-600 cursor-pointer">
                      <Trash2 className="w-3 h-3" />
                    </button>
                  </div>
                </div>
              ))}
            </div>
          )}
        </section>

        {/* 5. PyMOL-Style Custom Selections ("byres all within R of partner") */}
        <section className="pt-3 border-t border-slate-200/80 space-y-2">
          <span className="font-bold text-slate-800 block">
            {lang === 'zh' ? '自定义选区 (Selection Manager)' : 'Custom Selections'}
          </span>
          <div className="bg-slate-50 rounded-lg p-2.5 border border-slate-200/80 space-y-2">
            <div className="flex items-center gap-1.5 text-[11px]">
              <span className="text-slate-600 shrink-0">{lang === 'zh' ? '配体周围' : 'Within'}</span>
              <input
                type="number"
                min={2.5}
                max={12}
                step={0.5}
                value={withinRadius}
                onChange={(e) => setWithinRadius(Number(e.target.value) || 5.0)}
                className="w-14 px-1.5 py-0.5 rounded border border-slate-200 bg-white font-mono text-center"
              />
              <span className="text-slate-600">Å</span>
              <select
                value={withinRepr}
                onChange={(e) => setWithinRepr(e.target.value as any)}
                className="flex-1 px-1.5 py-0.5 rounded border border-slate-200 bg-white text-[11px]"
              >
                <option value="ball_and_stick">{lang === 'zh' ? '球棍' : 'Sticks'}</option>
                <option value="licorice">{lang === 'zh' ? '细棍' : 'Thin'}</option>
                <option value="surface">{lang === 'zh' ? '表面' : 'Surface'}</option>
                <option value="spacefill">{lang === 'zh' ? '球形' : 'Spheres'}</option>
              </select>
            </div>
            <div className="flex items-center justify-between gap-2">
              <div className="flex items-center gap-1">
                {['#F59E0B', '#0EA5E9', '#10B981', '#E11D48', '#8B5CF6'].map((c) => (
                  <button
                    key={c}
                    onClick={() => setWithinColor(c)}
                    className={`w-4 h-4 rounded-full cursor-pointer ${withinColor === c ? 'ring-2 ring-slate-900 ring-offset-1' : ''}`}
                    style={{ backgroundColor: c }}
                  />
                ))}
              </div>
              <button
                disabled={busySel || !state.loaded}
                onClick={handleAddWithinSelection}
                className="inline-flex items-center gap-1 px-2.5 py-1 rounded-lg bg-slate-900 hover:bg-slate-800 text-white text-[11px] font-semibold disabled:opacity-40 cursor-pointer"
              >
                <Plus className="w-3 h-3" />
                {lang === 'zh' ? '新建选区' : 'Add Selection'}
              </button>
            </div>
          </div>

          {selections.length > 0 && (
            <div className="space-y-1">
              {selections.map((s) => (
                <div key={s.id} className="flex items-center justify-between px-2.5 py-1.5 rounded-lg bg-white border border-slate-200 text-[11px]">
                  <div className="flex items-center gap-2 min-w-0">
                    <span className="w-2.5 h-2.5 rounded-full shrink-0" style={{ backgroundColor: s.color }} />
                    <span className={`font-semibold truncate ${s.visible ? 'text-slate-800' : 'line-through text-slate-400'}`}>
                      {s.name}
                    </span>
                    <span className="text-[10px] text-slate-400">{s.representation}</span>
                  </div>
                  <div className="flex items-center gap-1 shrink-0">
                    <button onClick={() => toggleSelectionVisible(s.id)} className="p-1 text-slate-500 hover:text-slate-800 cursor-pointer">
                      {s.visible ? <Eye className="w-3.5 h-3.5" /> : <EyeOff className="w-3.5 h-3.5" />}
                    </button>
                    <button onClick={() => removeSelection(s.id)} className="p-1 text-slate-400 hover:text-rose-600 cursor-pointer">
                      <Trash2 className="w-3.5 h-3.5" />
                    </button>
                  </div>
                </div>
              ))}
            </div>
          )}
        </section>
      </div>
    </div>
  );
}
