import { useEffect, useRef } from 'react';
import { MolstarCore } from '../viewport/MolstarCore';
import { PostprocessingSpec } from '../types/studio';

declare global {
  interface Window {
    __figmolHeadlessReady?: boolean;
    __figmolRenderPanel?: (args: {
      mvs: Record<string, any>;
      postprocessing: PostprocessingSpec;
      anchors: Record<string, [number, number, number]>;
      width: number;
      height: number;
      transparent: boolean;
    }) => Promise<{ png_base64: string; projected: Record<string, number[]>; mvs_issues: string[] }>;
    __figmolRasterizeSvg?: (svg: string, width: number, height: number) => Promise<string>;
  }
}

export function HeadlessHarness() {
  const hostRef = useRef<HTMLDivElement | null>(null);
  const coreRef = useRef<MolstarCore | null>(null);

  useEffect(() => {
    let alive = true;
    const init = async () => {
      if (!hostRef.current) return;
      const core = new MolstarCore();
      await core.mount(hostRef.current);
      if (!alive) {
        core.dispose();
        return;
      }
      coreRef.current = core;

      window.__figmolRenderPanel = async ({ mvs, postprocessing, anchors, width, height, transparent }) => {
        const el = hostRef.current!;
        // Match container aspect ratio to target panel dimensions so camera projection aligns 1:1!
        const aspect = width / Math.max(1, height);
        const stageH = Math.min(900, Math.max(480, Math.round(height)));
        const stageW = Math.round(stageH * aspect);
        el.style.width = `${stageW}px`;
        el.style.height = `${stageH}px`;
        core.resize();

        const mvs_issues = await core.loadMVS(mvs, postprocessing, transparent);
        await new Promise((r) => setTimeout(r, 80));
        const projected = core.projectAnchors(anchors, width, height);
        const png_base64 = await core.capturePNG(width, height, transparent);
        return { png_base64, projected, mvs_issues };
      };

      window.__figmolRasterizeSvg = async (svg: string, width: number, height: number) => {
        const blob = new Blob([svg], { type: 'image/svg+xml;charset=utf-8' });
        const url = URL.createObjectURL(blob);
        try {
          const img = await new Promise<HTMLImageElement>((resolve, reject) => {
            const im = new Image();
            im.onload = () => resolve(im);
            im.onerror = (e) => reject(e);
            im.src = url;
          });
          const canvas = document.createElement('canvas');
          canvas.width = width;
          canvas.height = height;
          const ctx = canvas.getContext('2d')!;
          ctx.clearRect(0, 0, width, height);
          ctx.drawImage(img, 0, 0, width, height);
          const uri = canvas.toDataURL('image/png');
          return uri.replace(/^data:image\/png;base64,/, '');
        } finally {
          URL.revokeObjectURL(url);
        }
      };

      window.__figmolHeadlessReady = true;
    };

    init();
    return () => {
      alive = false;
      coreRef.current?.dispose();
    };
  }, []);

  return (
    <div className="w-screen h-screen bg-transparent overflow-hidden flex items-start justify-start">
      <div ref={hostRef} className="molstar-host relative" style={{ width: 960, height: 720 }} />
    </div>
  );
}
