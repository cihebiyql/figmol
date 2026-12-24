/**
 * Deep Module: Mol* v5.14 WebGL2 isolation shell with 3D atom picking, orthographic/slab clipping & MVS rendering.
 * Zero default Mol* sidebars or controls leak outside this module.
 */

import { PluginContext } from 'molstar/lib/mol-plugin/context';
import { DefaultPluginSpec } from 'molstar/lib/mol-plugin/spec';
import { MolViewSpecBehavior } from 'molstar/lib/extensions/mvs/behavior';
import { loadMVS } from 'molstar/lib/extensions/mvs/load';
import { MVSData } from 'molstar/lib/extensions/mvs/mvs-data';
import { Vec3, Vec4 } from 'molstar/lib/mol-math/linear-algebra';
import { Color } from 'molstar/lib/mol-util/color';
import { StructureElement, StructureProperties } from 'molstar/lib/mol-model/structure';
import { PickedAtomInfo, PostprocessingSpec } from '../types/studio';

function hexToMolColor(hex: string, fallback = 0x1e293b): Color {
  const clean = hex.replace('#', '').trim();
  if (/^[0-9a-fA-F]{6}$/.test(clean)) {
    return Color(parseInt(clean, 16));
  }
  return Color(fallback);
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

export class MolstarCore {
  private plugin: PluginContext | null = null;
  private container: HTMLElement | null = null;
  private cameraListenerDispose: (() => void) | null = null;
  private clickListenerDispose: (() => void) | null = null;

  async mount(container: HTMLElement): Promise<void> {
    if (this.plugin) return;
    this.container = container;
    const base = DefaultPluginSpec();
    const spec = {
      ...base,
      behaviors: [...base.behaviors, MolViewSpecBehavior],
    };
    const plugin = new PluginContext(spec);
    await plugin.init();
    await plugin.mountAsync(container);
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

  /** Subscribe to 3D atom/residue click picking on the WebGL canvas (powers free 2-point distance measurement & residue inspection). */
  onPickAtom(cb: (atom: PickedAtomInfo) => void): void {
    if (!this.plugin) return;
    this.clickListenerDispose?.();
    const sub = this.plugin.behaviors.interaction.click.subscribe((ev) => {
      const loci = ev.current?.loci;
      if (!loci || !StructureElement.Loci.is(loci)) return;
      const loc = StructureElement.Loci.getFirstLocation(loci);
      if (!loc) return;
      try {
        const chain = String(StructureProperties.chain.auth_asym_id(loc));
        const auth_seq = Number(StructureProperties.residue.auth_seq_id(loc));
        const resname = String(StructureProperties.atom.label_comp_id(loc));
        const atom_name = String(StructureProperties.atom.label_atom_id(loc));
        const x = Number(StructureProperties.atom.x(loc));
        const y = Number(StructureProperties.atom.y(loc));
        const z = Number(StructureProperties.atom.z(loc));
        if (!Number.isFinite(x) || !Number.isFinite(y) || !Number.isFinite(z)) return;
        cb({
          chain,
          auth_seq,
          resname,
          atom_name,
          coord: [Math.round(x * 1000) / 1000, Math.round(y * 1000) / 1000, Math.round(z * 1000) / 1000],
          label: `${chain}:${resname}${auth_seq}.${atom_name}`,
        });
      } catch {
        /* ignore non-atom loci */
      }
    });
    this.clickListenerDispose = () => sub.unsubscribe();
  }

  applyVisualStyle(post: PostprocessingSpec, forceTransparentBg = false): void {
    const canvas3d = this.plugin?.canvas3d;
    if (!canvas3d) return;
    const bgCol = hexToMolColor(post.background, 0xffffff);
    const outCol = hexToMolColor(post.outline_color, 0x1e293b);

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
              samples: 32,
              multiScale: {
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
              scale: Math.max(0.5, post.outline_scale),
              threshold: post.goodsell_mode ? 0.25 : 0.35,
              color: outCol,
              includeTransparent: false,
            },
          }
        : { name: 'off', params: {} },
      shadow: post.shadow_enabled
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
    const clipVal = Math.max(0, Math.min(85, post.clip_near ?? 0));
    // Map slider 0..85 to Mol* cameraClipping radius (0 = off; higher slider = tighter slab into the pocket!)
    const clipRadius = clipVal <= 0.5 ? 0 : Math.max(2, Math.round(52 - clipVal * 0.55));
    const camMode = post.camera_mode ?? 'perspective';

    canvas3d.setProps({
      transparentBackground: forceTransparentBg,
      camera: {
        mode: camMode,
        helper: { axes: { name: 'off', params: {} } },
        fov: 36,
      } as any,
      cameraFog: fogVal > 0 ? ({ name: 'on', params: { intensity: fogVal } } as any) : ({ name: 'off', params: {} } as any),
      cameraClipping: { radius: clipRadius, far: true, minNear: 0.1 } as any,
      renderer: rendererProps,
      postprocessing: pp,
      multiSample: { mode: 'on', sampleLevel: 2, reduceFlicker: true, reuseOcclusion: true } as any,
    });
    if (canvas3d.camera.state.mode !== camMode) {
      canvas3d.camera.setState({ mode: camMode }, 0);
      canvas3d.camera.update();
    }
    canvas3d.requestDraw();
  }

  async loadMVS(mvsJson: Record<string, any>, post: PostprocessingSpec, forceTransparentBg = false): Promise<string[]> {
    if (!this.plugin) throw new Error('MolstarCore not mounted');
    const data = mvsJson as unknown as MVSData;
    const issues = MVSData.validationIssues(data) ?? [];
    await this.plugin.clear();
    await loadMVS(this.plugin, data, { sanityChecks: false, doNotReportErrors: false });
    this.applyVisualStyle(post, forceTransparentBg);

    // Ensure explicit camera from MVS is snapped immediately with 0ms animation
    const camNode = (mvsJson.root?.children ?? []).find((c: any) => c.kind === 'camera');
    if (camNode?.params && this.plugin.canvas3d) {
      const { position, target, up } = camNode.params;
      this.plugin.canvas3d.camera.setState(
        {
          mode: post.camera_mode ?? 'perspective',
          position: Vec3.create(position[0], position[1], position[2]),
          target: Vec3.create(target[0], target[1], target[2]),
          up: Vec3.create(up?.[0] ?? 0, up?.[1] ?? 1, up?.[2] ?? 0),
          fov: (36 * Math.PI) / 180,
        },
        0,
      );
      this.plugin.canvas3d.camera.update();
    }
    this.plugin.handleResize();
    this.plugin.canvas3d?.requestDraw();
    await nextFrames(4);
    return issues;
  }

  projectAnchors(
    anchors: Record<string, [number, number, number]>,
    targetWidth: number,
    targetHeight: number,
  ): Record<string, number[]> {
    const cam = this.plugin?.canvas3d?.camera;
    if (!cam) return {};
    cam.update();
    const vp = cam.viewport;
    if (!vp.width || !vp.height) return {};
    const out: Record<string, number[]> = {};
    const tmp = Vec4();

    for (const [k, coord] of Object.entries(anchors)) {
      cam.project(tmp, Vec3.create(coord[0], coord[1], coord[2]));
      const sx = ((tmp[0] - vp.x) / vp.width) * targetWidth;
      const sy = (1.0 - (tmp[1] - vp.y) / vp.height) * targetHeight;
      if (Number.isFinite(sx) && Number.isFinite(sy)) {
        out[k] = [Math.round(sx * 10) / 10, Math.round(sy * 10) / 10];
      }
    }
    if (out.scale_a && out.scale_b) {
      const dx = out.scale_b[0] - out.scale_a[0];
      const dy = out.scale_b[1] - out.scale_a[1];
      const dPx = Math.hypot(dx, dy);
      if (dPx > 2) {
        out.scale_px_per_A = [Math.round((dPx / 5.0) * 100) / 100];
      }
    }
    return out;
  }

  async capturePNG(width: number, height: number, transparent = true): Promise<string> {
    if (!this.plugin) throw new Error('MolstarCore not mounted');
    const helper = this.plugin.helpers.viewportScreenshot;
    if (!helper) throw new Error('ViewportScreenshotHelper unavailable');
    const cur = helper.values;
    helper.behaviors.values.next({
      ...cur,
      resolution: { name: 'custom', params: { width, height } },
      format: { name: 'png', params: {} },
      transparent,
      axes: { name: 'off', params: {} },
    });
    const dataUri = await helper.getImageDataUri();
    const prefix = 'data:image/png;base64,';
    return dataUri.startsWith(prefix) ? dataUri.slice(prefix.length) : dataUri;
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
    this.plugin?.canvas3d?.requestDraw();
  }

  dispose(): void {
    this.cameraListenerDispose?.();
    this.clickListenerDispose?.();
    this.plugin?.dispose();
    this.plugin = null;
  }
}
