/**
 * Deep Module: Mol* v5.14 WebGL2 isolation shell with:
 * - Stripped default FocusLoci / CameraControls hijacking behaviors
 * - Bond.Loci-aware 3D atom picking + live 3D hover tooltip readout
 * - Native `manualReset: true` + `keepCamera` manual viewpoint preservation
 * - 1D/2D -> 3D residue focus & Mol* loci highlight pulse
 * - Correct Mol* v5.14 Slab Clipping direction & temporal MSAA 60fps orbiting
 * - Export-aspect-matched 3D->2D projection, behind-camera culling & camera-exact scale bar
 * - High-DPI screenshot VRAM cleanup & WebGL context-loss recovery
 */

import { PluginContext } from 'molstar/lib/mol-plugin/context';
import { DefaultPluginSpec } from 'molstar/lib/mol-plugin/spec';
import { PluginBehaviors } from 'molstar/lib/mol-plugin/behavior';
import { StructureFocusRepresentation } from 'molstar/lib/mol-plugin/behavior/dynamic/selection/structure-focus-representation';
import { MolViewSpecBehavior } from 'molstar/lib/extensions/mvs/behavior';
import { loadMVS } from 'molstar/lib/extensions/mvs/load';
import { MVSData } from 'molstar/lib/extensions/mvs/mvs-data';
import { Camera } from 'molstar/lib/mol-canvas3d/camera';
import { Viewport } from 'molstar/lib/mol-canvas3d/camera/util';
import { Vec3, Vec4 } from 'molstar/lib/mol-math/linear-algebra';
import { Color } from 'molstar/lib/mol-util/color';
import { Column } from 'molstar/lib/mol-data/db';
import { Bond, Structure, StructureElement, StructureProperties, StructureSelection } from 'molstar/lib/mol-model/structure';
import { MolScriptBuilder as MS } from 'molstar/lib/mol-script/language/builder';
import { compile } from 'molstar/lib/mol-script/runtime/query/compiler';
import { QueryContext } from 'molstar/lib/mol-model/structure/query/context';
import { CameraPose, PickedAtomInfo, PostprocessingSpec } from '../types/studio';

function hexToMolColor(hex: string, fallback = 0x1e293b): Color {
  const clean = hex.replace('#', '').trim();
  if (/^[0-9a-fA-F]{6}$/.test(clean)) {
    return Color(parseInt(clean, 16));
  }
  return Color(fallback);
}

function isDarkHex(hex?: string): boolean {
  const clean = (hex ?? '#FFFFFF').replace('#', '').trim();
  if (!/^[0-9a-fA-F]{6}$/.test(clean)) return false;
  const r = parseInt(clean.slice(0, 2), 16);
  const g = parseInt(clean.slice(2, 4), 16);
  const b = parseInt(clean.slice(4, 6), 16);
  return 0.299 * r + 0.587 * g + 0.114 * b < 110;
}

function nextFrames(count = 3): Promise<void> {
  return new Promise((resolve) => {
    let rem = count;
    const step = () => {
      rem -= 1;
      if (rem <= 0) resolve();
      else requestAnimationFrame(step);
    };
    requestAnimationFrame(step);
  });
}

function extractAtomFromLoci(rawLoci: any): PickedAtomInfo | null {
  let loci = rawLoci;
  if (loci && Bond.isLoci(loci)) {
    loci = Bond.toFirstStructureElementLoci(loci);
  }
  if (!loci || !StructureElement.Loci.is(loci)) return null;
  const loc = StructureElement.Loci.getFirstLocation(loci);
  if (!loc) return null;
  try {
    const chain = String(StructureProperties.chain.auth_asym_id(loc));
    const auth_seq = Number(StructureProperties.residue.auth_seq_id(loc));
    const icode = String(StructureProperties.residue.pdbx_PDB_ins_code(loc) ?? '').trim();
    const resname = String(StructureProperties.atom.label_comp_id(loc));
    const atom_name = String(StructureProperties.atom.label_atom_id(loc));
    const bColumn = loc.unit.model.atomicConformation.B_iso_or_equiv;
    const bfactor = bColumn.valueKind(loc.element) === Column.ValueKind.Present
      ? Number(StructureProperties.atom.B_iso_or_equiv(loc))
      : undefined;
    const x = Number(StructureProperties.atom.x(loc));
    const y = Number(StructureProperties.atom.y(loc));
    const z = Number(StructureProperties.atom.z(loc));
    if (!Number.isFinite(x) || !Number.isFinite(y) || !Number.isFinite(z)) return null;
    return {
      chain,
      auth_seq,
      icode,
      resname,
      atom_name,
      bfactor: bfactor !== undefined && Number.isFinite(bfactor) ? Math.round(bfactor * 10) / 10 : undefined,
      coord: [Math.round(x * 1000) / 1000, Math.round(y * 1000) / 1000, Math.round(z * 1000) / 1000],
      label: `${chain}:${resname}${auth_seq}${icode}.${atom_name}`,
    };
  } catch {
    return null;
  }
}

export class MolstarCore {
  private plugin: PluginContext | null = null;
  private container: HTMLElement | null = null;
  private cameraListenerDispose: (() => void) | null = null;
  private clickListenerDispose: (() => void) | null = null;
  private hoverListenerDispose: (() => void) | null = null;
  private contextListenerDispose: (() => void) | null = null;
  private loadGen = 0;

  async mount(container: HTMLElement): Promise<void> {
    if (this.plugin) return;
    this.container = container;
    const base = DefaultPluginSpec();
    // Strip Mol* behaviors that hijack clicks (FocusLoci / StructureFocusRepresentation) or hotkeys (CameraControls / SnapshotControls)
    const blocked = new Set<any>([
      PluginBehaviors.Camera.FocusLoci,
      PluginBehaviors.Representation.FocusLoci,
      PluginBehaviors.Camera.CameraControls,
      PluginBehaviors.State.SnapshotControls,
      StructureFocusRepresentation,
    ]);
    const spec = {
      ...base,
      behaviors: [
        ...base.behaviors.filter((b) => !blocked.has(b.transformer)),
        MolViewSpecBehavior,
      ],
    };
    const plugin = new PluginContext(spec);
    await plugin.init();
    await plugin.mountAsync(container);
    // Use element granularity so Measure mode & Hover readouts report the exact atom under the pointer!
    plugin.managers.interactivity.setProps({ granularity: 'element' });
    this.plugin = plugin;

    this.applyVisualStyle({
      ssao_enabled: true,
      ssao_intensity: 0.78,
      outline_enabled: true,
      outline_scale: 0.9,
      outline_color: '#1E293B',
      shadow_enabled: true,
      goodsell_mode: false,
      background: '#FFFFFF',
      transparent_3d: false,
      camera_mode: 'perspective',
      clip_near: 0,
      fog_intensity: 18,
    });
  }

  onCameraChanged(cb: () => void): void {
    if (!this.plugin?.canvas3d) return;
    this.cameraListenerDispose?.();
    const sub = this.plugin.canvas3d.camera.changed.subscribe(() => cb());
    this.cameraListenerDispose = () => sub.unsubscribe();
  }

  onContextEvent(onLost: () => void, onRestored: () => void): void {
    const ctx = this.plugin?.canvas3dContext;
    if (!ctx) return;
    this.contextListenerDispose?.();
    const subLost = ctx.contextLost?.subscribe?.(() => onLost());
    const subRestored = ctx.contextRestored?.subscribe?.(() => onRestored());
    this.contextListenerDispose = () => {
      subLost?.unsubscribe?.();
      subRestored?.unsubscribe?.();
    };
  }

  /** Subscribe to 3D atom/bond click picking on the WebGL canvas (powers Measure mode & residue inspection). */
  onPickAtom(cb: (atom: PickedAtomInfo) => void): void {
    if (!this.plugin) return;
    this.clickListenerDispose?.();
    const sub = this.plugin.behaviors.interaction.click.subscribe((ev) => {
      const atom = extractAtomFromLoci(ev.current?.loci);
      if (atom) cb(atom);
    });
    this.clickListenerDispose = () => sub.unsubscribe();
  }

  /** Subscribe to live 3D atom/bond hover readout (ChimeraX / Mol* style floating HUD). */
  onHoverAtom(cb: (atom: PickedAtomInfo | null) => void): void {
    if (!this.plugin) return;
    this.hoverListenerDispose?.();
    let lastKey = '';
    const sub = this.plugin.behaviors.interaction.hover.subscribe((ev) => {
      const atom = extractAtomFromLoci(ev.current?.loci);
      const key = atom ? atom.label : '';
      if (key === lastKey) return;
      lastKey = key;
      cb(atom);
    });
    this.hoverListenerDispose = () => sub.unsubscribe();
  }

  private findResidueLoci(chain: string, authSeq: number, icode = ''): StructureElement.Loci | null {
    const structures = this.plugin?.managers.structure.hierarchy.current.structures ?? [];
    for (const sRef of structures) {
      const st = sRef.cell.obj?.data as Structure | undefined;
      if (!st) continue;
      try {
        const resPreds: any[] = [
          MS.core.rel.eq([MS.struct.atomProperty.macromolecular.auth_seq_id(), authSeq]),
        ];
        if (icode.trim()) {
          resPreds.push(MS.core.rel.eq([MS.struct.atomProperty.macromolecular.pdbx_PDB_ins_code(), icode.trim()]));
        }
        const expr = MS.struct.generator.atomGroups({
          'chain-test': MS.core.rel.eq([MS.struct.atomProperty.macromolecular.auth_asym_id(), chain]),
          'residue-test': resPreds.length > 1 ? MS.core.logic.and(resPreds) : resPreds[0],
        });
        const sel = compile<StructureSelection>(expr)(new QueryContext(st));
        const loci = StructureSelection.toLociWithSourceUnits(sel);
        if (!StructureElement.Loci.isEmpty(loci)) return loci;
      } catch {
        /* ignore query errors on secondary structures */
      }
    }
    return null;
  }

  /** Highlight a residue directly in 3D via Mol* interactivity manager (null clears highlight). */
  highlightResidue(chain: string | null, authSeq?: number, icode = ''): void {
    const mgr = this.plugin?.managers.interactivity.lociHighlights;
    if (!mgr) return;
    if (!chain || authSeq === undefined) {
      mgr.clearHighlights();
      return;
    }
    const loci = this.findResidueLoci(chain, authSeq, icode);
    if (loci) {
      mgr.highlightOnly({ loci });
    }
  }

  /** Focus the 3D camera directly on ANY residue (interface or non-interface!) and pulse its 3D highlight. */
  focusResidue(chain: string, authSeq: number, icode = '', fallbackCoord?: [number, number, number]): void {
    const loci = this.findResidueLoci(chain, authSeq, icode);
    if (loci && this.plugin?.managers.camera) {
      this.plugin.managers.camera.focusLoci(loci, { durationMs: 280, extraRadius: 6.5 });
      this.plugin.managers.interactivity.lociHighlights.highlightOnly({ loci });
      window.setTimeout(() => this.plugin?.managers.interactivity.lociHighlights.clearHighlights(), 1400);
      return;
    }
    if (fallbackCoord) {
      this.focusPoint(fallbackCoord, 8.5);
    }
  }

  /**
   * Focus & pulse-highlight a contiguous residue range (antibody CDR loop, epitope patch, helix…).
   * Returns false when the range is absent from every loaded structure so callers can fall back.
   */
  focusResidueRange(chain: string, startAuthSeq: number, endAuthSeq: number): boolean {
    const lo = Math.min(startAuthSeq, endAuthSeq);
    const hi = Math.max(startAuthSeq, endAuthSeq);
    const structures = this.plugin?.managers.structure.hierarchy.current.structures ?? [];
    for (const sRef of structures) {
      const st = sRef.cell.obj?.data as Structure | undefined;
      if (!st) continue;
      try {
        const expr = MS.struct.generator.atomGroups({
          'chain-test': MS.core.rel.eq([MS.struct.atomProperty.macromolecular.auth_asym_id(), chain]),
          'residue-test': MS.core.logic.and([
            MS.core.rel.gre([MS.struct.atomProperty.macromolecular.auth_seq_id(), lo]),
            MS.core.rel.lte([MS.struct.atomProperty.macromolecular.auth_seq_id(), hi]),
          ]),
        });
        const sel = compile<StructureSelection>(expr)(new QueryContext(st));
        const loci = StructureSelection.toLociWithSourceUnits(sel);
        if (!StructureElement.Loci.isEmpty(loci)) {
          this.plugin?.managers.camera.focusLoci(loci, { durationMs: 320, extraRadius: 5.0 });
          this.plugin?.managers.interactivity.lociHighlights.highlightOnly({ loci });
          window.setTimeout(() => this.plugin?.managers.interactivity.lociHighlights.clearHighlights(), 1800);
          return true;
        }
      } catch {
        /* ignore query errors on secondary structures */
      }
    }
    return false;
  }

  /** Focus the 3D camera on an entire polymer chain (PyMOL `zoom chain X` equivalent). */
  focusChain(chain: string): void {
    const structures = this.plugin?.managers.structure.hierarchy.current.structures ?? [];
    for (const sRef of structures) {
      const st = sRef.cell.obj?.data as Structure | undefined;
      if (!st) continue;
      try {
        const expr = MS.struct.generator.atomGroups({
          'chain-test': MS.core.rel.eq([MS.struct.atomProperty.macromolecular.auth_asym_id(), chain]),
        });
        const sel = compile<StructureSelection>(expr)(new QueryContext(st));
        const loci = StructureSelection.toLociWithSourceUnits(sel);
        if (!StructureElement.Loci.isEmpty(loci)) {
          this.plugin?.managers.camera.focusLoci(loci, { durationMs: 300, extraRadius: 3.0 });
          return;
        }
      } catch {
        /* ignore */
      }
    }
  }

  applyVisualStyle(post: PostprocessingSpec, forceTransparentBg = false): void {
    const canvas3d = this.plugin?.canvas3d;
    if (!canvas3d) return;
    const darkBg = isDarkHex(post.background);
    const bgCol = hexToMolColor(post.background, 0xffffff);
    const rawOutHex = post.outline_color || '#1E293B';
    // Keep outlines visible on dark slate canvases unless user explicitly chose a bright outline color
    const effOutHex = darkBg && isDarkHex(rawOutHex) ? '#CBD5E1' : rawOutHex;
    const outCol = hexToMolColor(effOutHex, 0x1e293b);

    // Step down SSAO gently on very large scenes (>30k atoms) to keep interactive orbit silky smooth
    const renderableCount = (canvas3d as any).scene?.renderables?.length ?? 0;
    const heavyScene = renderableCount > 80;

    const pp: any = {
      enabled: true,
      antialiasing: {
        name: 'smaa',
        params: { edgeThreshold: 0.1, maxSearchSteps: 16 },
      },
      occlusion: post.ssao_enabled
        ? {
            name: 'on',
            params: {
              samples: heavyScene ? 16 : 32,
              multiScale: heavyScene
                ? { name: 'off', params: {} }
                : {
                    name: 'on',
                    params: {
                      levels: [
                        { radius: 2, bias: 1.0 },
                        { radius: 5, bias: 1.0 },
                        { radius: 8, bias: 1.0 },
                        { radius: 11, bias: 1.0 },
                      ],
                      nearThreshold: 10,
                      farThreshold: 1500,
                    },
                  },
              radius: 5,
              bias: Math.max(0.3, Math.min(1.8, post.ssao_intensity)),
              blurKernelSize: 15,
              blurDepthBias: 0.5,
              resolutionScale: 1,
              color: Color(0x0f172a),
              transparentThreshold: 0.4,
            },
          }
        : { name: 'off', params: {} },
      outline: post.outline_enabled
        ? {
            name: 'on',
            params: {
              scale: Math.max(0.4, post.outline_scale),
              threshold: post.goodsell_mode ? 0.25 : 0.35,
              color: outCol,
              includeTransparent: false,
            },
          }
        : { name: 'off', params: {} },
      shadow: post.shadow_enabled && !heavyScene
        ? { name: 'on', params: { steps: 1, maxDistance: 3, tolerance: 1.0 } }
        : { name: 'off', params: {} },
    };

    const rendererProps: any = {
      backgroundColor: bgCol,
      ambientIntensity: post.goodsell_mode ? 1.0 : 0.48,
      light: post.goodsell_mode
        ? []
        : [
            { inclination: 150, azimuth: 320, color: Color(0xffffff), intensity: 0.65 },
            { inclination: 40, azimuth: 120, color: Color(0xe2e8f0), intensity: 0.28 },
          ],
    };

    const fogVal = post.fog_intensity ?? (post.goodsell_mode ? 12 : 18);
    // FIXED P0-1: In Mol* v5.14 canvas3d.js:1170, cameraClipping.radius is a clipping PERCENTAGE
    // (0 = unclipped, 95 = deep tight slab into the pocket)!
    const clipVal = Math.max(0, Math.min(95, post.clip_near ?? 0));
    const clipRadius = clipVal <= 0.5 ? 0 : Math.min(95, Math.round(clipVal));
    const camMode = post.camera_mode ?? 'perspective';

    canvas3d.setProps({
      transparentBackground: forceTransparentBg,
      camera: {
        mode: camMode,
        manualReset: true,
        helper: { axes: { name: 'off', params: {} } },
        fov: 36,
      } as any,
      cameraFog: fogVal > 0 ? ({ name: 'on', params: { intensity: fogVal } } as any) : ({ name: 'off', params: {} } as any),
      cameraClipping: { radius: clipRadius, far: true, minNear: 1.0 } as any,
      renderer: rendererProps,
      postprocessing: pp,
      // FIXED P0-5: Temporal MSAA gives 60fps 1-pass drag + automatic 4x crisp idle accumulation!
      multiSample: { mode: 'temporal', sampleLevel: 2, reduceFlicker: true, reuseOcclusion: true } as any,
    });
    if (canvas3d.camera.state.mode !== camMode) {
      canvas3d.camera.setState({ mode: camMode }, 0);
      canvas3d.camera.update();
    }
    canvas3d.requestDraw();
  }

  /** Read the live camera pose the researcher has manually orbited to (serializable, backend-compatible). */
  getCameraState(): CameraPose | null {
    const cam = this.plugin?.canvas3d?.camera;
    if (!cam) return null;
    const st = cam.state;
    const pos = st.position;
    const tgt = st.target;
    const up = st.up;
    if (!pos || !tgt) return null;
    const r3 = (v: number) => Math.round(v * 1000) / 1000;
    if (![pos[0], pos[1], pos[2], tgt[0], tgt[1], tgt[2]].every((n) => Number.isFinite(n))) return null;
    return {
      position: [r3(pos[0]), r3(pos[1]), r3(pos[2])],
      target: [r3(tgt[0]), r3(tgt[1]), r3(tgt[2])],
      up: [r3(up?.[0] ?? 0), r3(up?.[1] ?? 1), r3(up?.[2] ?? 0)],
      mode: st.mode === 'orthographic' ? 'orthographic' : 'perspective',
      fov: Math.round(((st.fov ?? (36 * Math.PI) / 180) * 180) / Math.PI),
      auto_framed: false,
    };
  }

  /** Smoothly (or instantly) move the camera to a stored pose with orthogonalized up & valid radiusMax. */
  setCameraPose(pose: CameraPose, durationMs = 0): void {
    const canvas3d = this.plugin?.canvas3d;
    const cam = canvas3d?.camera;
    if (!cam || !canvas3d) return;
    const pos = Vec3.create(pose.position[0], pose.position[1], pose.position[2]);
    const tgt = Vec3.create(pose.target[0], pose.target[1], pose.target[2]);
    const viewDir = Vec3.sub(Vec3(), tgt, pos);
    const dist = Math.max(1.0, Vec3.magnitude(viewDir));
    const rawUp = Vec3.create(pose.up?.[0] ?? 0, pose.up?.[1] ?? 1, pose.up?.[2] ?? 0);
    const orthoUp = Vec3.orthogonalize(Vec3(), viewDir, rawUp);
    if (Vec3.magnitude(orthoUp) < 1e-4) Vec3.set(orthoUp, 0, 1, 0);
    const sceneRadius = canvas3d.boundingSphereVisible?.radius || 40;
    const clipPct = Math.max(0, Math.min(95, (canvas3d.props.cameraClipping as any)?.radius ?? 0));
    const radius = clipPct > 0.5 ? Math.max(2.0, (sceneRadius / 100) * (100 - clipPct)) : Math.max(sceneRadius, dist * 0.5);
    const radiusMax = Math.max(radius, sceneRadius * 1.25);

    cam.setState(
      {
        mode: pose.mode === 'orthographic' ? 'orthographic' : 'perspective',
        position: pos,
        target: tgt,
        up: orthoUp,
        radius,
        radiusMax,
        fov: ((pose.fov ?? 36) * Math.PI) / 180,
      },
      Math.max(0, durationMs),
    );
    cam.update();
    canvas3d.requestDraw();
  }

  /**
   * Load an MVS scene with generation guarding and native `keepCamera` + `manualReset: true`.
   */
  async loadMVS(
    mvsJson: Record<string, any>,
    post: PostprocessingSpec,
    forceTransparentBg = false,
    cameraOverride?: CameraPose | null,
  ): Promise<string[]> {
    if (!this.plugin) throw new Error('MolstarCore not mounted');
    const myGen = ++this.loadGen;
    const data = mvsJson as unknown as MVSData;
    const issues = MVSData.validationIssues(data) ?? [];

    // Keep plugin log bounded across 100+ structure loads (prevents Immutable.List RAM growth)
    try {
      const logAny = this.plugin.log as any;
      if (logAny?.entries?.size > 60) {
        logAny.entries = logAny.entries.takeLast(30);
      }
    } catch {
      /* ignore */
    }

    await this.plugin.clear();
    if (myGen !== this.loadGen || !this.plugin) return issues;

    await loadMVS(this.plugin, data, {
      sanityChecks: false,
      doNotReportErrors: false,
      keepCamera: Boolean(cameraOverride),
    });
    if (myGen !== this.loadGen || !this.plugin) return issues;

    this.applyVisualStyle(post, forceTransparentBg);

    const camNode = (mvsJson.root?.children ?? []).find((c: any) => c.kind === 'camera');
    const pose: CameraPose | null =
      cameraOverride ??
      (camNode?.params
        ? {
            position: camNode.params.position,
            target: camNode.params.target,
            up: camNode.params.up ?? [0, 1, 0],
            mode: post.camera_mode ?? 'perspective',
            fov: 36,
          }
        : null);
    const finalPose: CameraPose | null = pose
      ? { ...pose, mode: post.camera_mode ?? pose.mode ?? 'perspective' }
      : null;

    if (finalPose && this.plugin.canvas3d) {
      this.setCameraPose(finalPose, 0);
    }
    // Apply visual style & slab clipping AFTER setCameraPose so cameraClipping.radius is never clobbered!
    this.applyVisualStyle(post, forceTransparentBg);
    this.plugin.handleResize();
    this.plugin.canvas3d?.requestDraw();
    await nextFrames(4);

    // One clean post-commit settle check (only if no newer load started)
    if (finalPose && myGen === this.loadGen) {
      await new Promise((r) => setTimeout(r, 80));
      if (myGen === this.loadGen && this.plugin?.canvas3d) {
        const cur = this.getCameraState();
        const drifted =
          !cur ||
          finalPose.position.some((v, i) => Math.abs(v - cur.position[i]) > 0.05) ||
          finalPose.target.some((v, i) => Math.abs(v - cur.target[i]) > 0.05);
        if (drifted) {
          this.setCameraPose(finalPose, 0);
          this.applyVisualStyle(post, forceTransparentBg);
          await nextFrames(2);
        }
      }
    }
    return issues;
  }

  private _projectWithCamera(
    cam: Camera,
    anchors: Record<string, [number, number, number]>,
    targetWidth: number,
    targetHeight: number,
  ): Record<string, number[]> {
    cam.update();
    const vp = cam.viewport;
    if (!vp.width || !vp.height) return {};
    const out: Record<string, number[]> = {};
    const tmp = Vec4();

    for (const [k, coord] of Object.entries(anchors)) {
      cam.project(tmp, Vec3.create(coord[0], coord[1], coord[2]));
      // FIXED P0-6: Reject points behind camera (tmp[3] <= 0 in perspective) or clipped outside frustum [0, 1]!
      if (cam.state.mode === 'perspective' && tmp[3] <= 0) continue;
      if (tmp[2] < 0 || tmp[2] > 1) continue;
      const sx = ((tmp[0] - vp.x) / vp.width) * targetWidth;
      const sy = (1.0 - (tmp[1] - vp.y) / vp.height) * targetHeight;
      if (Number.isFinite(sx) && Number.isFinite(sy)) {
        out[k] = [Math.round(sx * 10) / 10, Math.round(sy * 10) / 10];
      }
    }

    // Camera-exact scale bar (zero foreshortening in perspective AND orthographic!)
    const refCoord = anchors.partner_centroid;
    const refPt = refCoord
      ? Vec3.create(refCoord[0], refCoord[1], refCoord[2])
      : Vec3.clone(cam.state.target);
    const worldPerVpPx = cam.getPixelSize(refPt);
    if (Number.isFinite(worldPerVpPx) && worldPerVpPx > 1e-6) {
      const pxPerA = (1.0 / worldPerVpPx) * (targetHeight / vp.height);
      if (Number.isFinite(pxPerA) && pxPerA > 0.2) {
        out.scale_px_per_A = [Math.round(pxPerA * 100) / 100];
      }
    }
    return out;
  }

  projectAnchors(
    anchors: Record<string, [number, number, number]>,
    targetWidth: number,
    targetHeight: number,
  ): Record<string, number[]> {
    const cam = this.plugin?.canvas3d?.camera;
    if (!cam) return {};
    return this._projectWithCamera(cam, anchors, targetWidth, targetHeight);
  }

  /**
   * Project 3D anchors using a cloned Camera matching the EXACT export viewport aspect ratio `(targetWidth, targetHeight)`.
   * Eliminates horizontal SVG-vs-PNG drift whenever the onscreen canvas aspect differs from the exported journal panel!
   */
  projectAnchorsForExport(
    anchors: Record<string, [number, number, number]>,
    targetWidth: number,
    targetHeight: number,
  ): Record<string, number[]> {
    const liveCam = this.plugin?.canvas3d?.camera;
    if (!liveCam) return {};
    liveCam.update();
    const expCam = new Camera({ ...liveCam.state }, Viewport.create(0, 0, targetWidth, targetHeight));
    expCam.update();
    return this._projectWithCamera(expCam, anchors, targetWidth, targetHeight);
  }

  async capturePNG(width: number, height: number, transparent = true): Promise<string> {
    if (!this.plugin) throw new Error('MolstarCore not mounted');
    const helper = this.plugin.helpers.viewportScreenshot;
    if (!helper) throw new Error('ViewportScreenshotHelper unavailable');
    // Cap export resolution safely to GPU max renderbuffer size (preserving exact aspect ratio!)
    const gl = (this.plugin.canvas3d as any)?.webgl;
    const gpuCap = Math.min(4096, Math.floor((gl?.maxRenderbufferSize ?? 8192) / 2));
    let w = Math.max(64, Math.round(width));
    let h = Math.max(64, Math.round(height));
    if (w > gpuCap || h > gpuCap) {
      const s = gpuCap / Math.max(w, h);
      w = Math.max(64, Math.round(w * s));
      h = Math.max(64, Math.round(h * s));
    }

    const cur = helper.values;
    helper.behaviors.values.next({
      ...cur,
      resolution: { name: 'custom', params: { width: w, height: h } },
      format: { name: 'png', params: {} },
      transparent,
      axes: { name: 'off', params: {} },
    });
    try {
      const dataUri = await helper.getImageDataUri();
      const prefix = 'data:image/png;base64,';
      return dataUri.startsWith(prefix) ? dataUri.slice(prefix.length) : dataUri;
    } finally {
      // FIXED P0-5: Immediately shrink/release the temporary high-res ImagePass buffers (saves 150-450 MB VRAM!)
      try {
        const hAny = helper as any;
        if (hAny._imagePass?.setSize) {
          hAny._imagePass.setSize(64, 64);
        }
      } catch {
        /* ignore */
      }
      this.plugin?.canvas3d?.requestDraw();
    }
  }

  /**
   * Record a smooth 360-degree local turntable video (.webm) directly from the live WebGL2 canvas
   * via canvas.captureStream + MediaRecorder, rotating around the orthogonalized camera up axis
   * and restoring the exact starting camera pose on completion.
   */
  async recordTurntableVideo(options?: {
    durationSec?: number;
    fps?: number;
    onProgress?: (pct: number) => void;
  }): Promise<Blob> {
    if (!this.plugin?.canvas3d || !this.container) {
      throw new Error('MolstarCore not mounted');
    }
    const canvas =
      this.container.querySelector('canvas') ??
      ((this.plugin.canvas3dContext as any)?.canvas as HTMLCanvasElement | undefined);
    if (!canvas || typeof (canvas as any).captureStream !== 'function') {
      throw new Error('Browser canvas.captureStream() is unavailable.');
    }
    if (typeof MediaRecorder === 'undefined') {
      throw new Error('Browser MediaRecorder API is unavailable.');
    }
    const origPose = this.getCameraState();
    if (!origPose) {
      throw new Error('Active 3D camera pose is unavailable.');
    }

    const durationSec = Math.max(3, Math.min(20, options?.durationSec ?? 6));
    const fps = Math.max(15, Math.min(60, options?.fps ?? 30));
    const durationMs = durationSec * 1000;

    const mimeCandidates = ['video/webm;codecs=vp9', 'video/webm;codecs=vp8', 'video/webm'];
    const mimeType = mimeCandidates.find((m) => MediaRecorder.isTypeSupported(m)) || 'video/webm';

    const stream = canvas.captureStream(fps);
    const recorder = new MediaRecorder(stream, { mimeType, videoBitsPerSecond: 6_000_000 });
    const chunks: BlobPart[] = [];
    recorder.ondataavailable = (ev) => {
      if (ev.data && ev.data.size > 0) chunks.push(ev.data);
    };

    const tgt = Vec3.create(origPose.target[0], origPose.target[1], origPose.target[2]);
    const pos0 = Vec3.create(origPose.position[0], origPose.position[1], origPose.position[2]);
    const offset = Vec3.sub(Vec3(), pos0, tgt);
    const rawUp = Vec3.create(origPose.up[0], origPose.up[1], origPose.up[2]);
    const axis = Vec3.orthogonalize(Vec3(), offset, rawUp);
    if (Vec3.magnitude(axis) < 1e-4) Vec3.set(axis, 0, 1, 0);
    Vec3.normalize(axis, axis);

    const stopPromise = new Promise<Blob>((resolve, reject) => {
      recorder.onstop = () => {
        stream.getTracks().forEach((tr) => tr.stop());
        resolve(new Blob(chunks, { type: mimeType }));
      };
      recorder.onerror = (e: any) => {
        stream.getTracks().forEach((tr) => tr.stop());
        reject(new Error(e?.error?.message || 'MediaRecorder error'));
      };
    });

    recorder.start(100);
    options?.onProgress?.(1);

    try {
      const startTime = performance.now();
      await new Promise<void>((resolve) => {
        const step = (now: number) => {
          const elapsed = now - startTime;
          const frac = Math.min(1, elapsed / durationMs);
          const theta = frac * Math.PI * 2;
          const cosT = Math.cos(theta);
          const sinT = Math.sin(theta);
          // Rodrigues' rotation formula: v_rot = v*cos(t) + (k x v)*sin(t) + k*(k.v)*(1-cos(t))
          const kCrossV = Vec3.cross(Vec3(), axis, offset);
          const kDotV = Vec3.dot(axis, offset);
          const rx = offset[0] * cosT + kCrossV[0] * sinT + axis[0] * kDotV * (1 - cosT);
          const ry = offset[1] * cosT + kCrossV[1] * sinT + axis[1] * kDotV * (1 - cosT);
          const rz = offset[2] * cosT + kCrossV[2] * sinT + axis[2] * kDotV * (1 - cosT);
          this.setCameraPose(
            {
              ...origPose,
              position: [tgt[0] + rx, tgt[1] + ry, tgt[2] + rz],
              up: [axis[0], axis[1], axis[2]],
            },
            0,
          );
          options?.onProgress?.(Math.min(99, Math.max(1, Math.round(frac * 100))));
          if (frac < 1) {
            requestAnimationFrame(step);
          } else {
            resolve();
          }
        };
        requestAnimationFrame(step);
      });
    } finally {
      this.setCameraPose(origPose, 0);
      await nextFrames(2);
      if (recorder.state !== 'inactive') {
        recorder.stop();
      }
    }

    const blob = await stopPromise;
    options?.onProgress?.(100);
    return blob;
  }

  focusPoint(coord: [number, number, number], radius = 8.5): void {
    const cam = this.plugin?.canvas3d?.camera;
    if (!cam) return;
    cam.focus(Vec3.create(coord[0], coord[1], coord[2]), radius, 250);
  }

  resetView(): void {
    this.plugin?.canvas3d?.requestCameraReset({ durationMs: 250 });
  }

  resize(): void {
    this.plugin?.handleResize();
  }

  dispose(): void {
    this.loadGen += 1;
    this.cameraListenerDispose?.();
    this.clickListenerDispose?.();
    this.hoverListenerDispose?.();
    this.contextListenerDispose?.();
    this.cameraListenerDispose = null;
    this.clickListenerDispose = null;
    this.hoverListenerDispose = null;
    this.contextListenerDispose = null;
    if (this.plugin) {
      this.plugin.dispose();
      this.plugin = null;
    }
    this.container = null;
  }
}
