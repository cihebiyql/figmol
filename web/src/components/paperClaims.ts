import { PaperAnalysisResult } from '../types/studio';
import { Lang } from './i18n';

type Summary = PaperAnalysisResult['summary'];

/** Never a single "confirmed N": agreement in distance and agreement in kind only are different strengths of evidence. */
export function confirmedSplit(s: Summary, lang: Lang): string {
  return lang === 'zh'
    ? `距离吻合 ${s.claims_confirmed_with_distance} · 仅类型吻合 ${s.claims_confirmed_kind_only} · 共 ${s.claims_total} 条`
    : `${s.claims_confirmed_with_distance} confirmed by distance · ${s.claims_confirmed_kind_only} by kind only · ${s.claims_total} total`;
}

const pct = (r: { n: number; of: number; rate: number | null }) => (r.rate === null ? '–' : `${Math.round(r.rate * 100)}% (${r.n}/${r.of})`);

export function confirmedRates(s: Summary, lang: Lang): string {
  return lang === 'zh'
    ? `证实率 ${pct(s.confirmed_rate)}；含仅类型吻合 ${pct(s.confirmed_rate_including_kind_only)}`
    : `Confirmed ${pct(s.confirmed_rate)}; including kind only ${pct(s.confirmed_rate_including_kind_only)}`;
}

export function remainingClaims(s: Summary, lang: Lang): string {
  const parts: Array<[number, string, string]> = [
    [s.claims_mismatch, '距离不符', 'distance mismatch'],
    [s.claims_confirmed_wide_tolerance, '误差过宽', 'error too wide'],
    [s.claims_partial, '部分依据', 'partial'],
    [s.claims_out_of_scope, '超出工具量程', 'beyond tool range'],
    [s.claims_not_checked, '未核对', 'not checked'],
    [s.claims_unverified, '无法证实', 'unverified'],
    [s.claims_context_only, '非断言', 'not a claim'],
  ];
  return parts
    .filter(([n]) => n > 0)
    .map(([n, zh, en]) => (lang === 'zh' ? `${zh} ${n}` : `${n} ${en}`))
    .join(' · ');
}

const TIERS: Record<string, [string, string]> = {
  confirmed: ['距离吻合', 'distance agrees'],
  confirmed_kind_only: ['仅类型吻合', 'kind only'],
  confirmed_wide_tolerance: ['误差过宽', 'error too wide'],
  distance_mismatch: ['距离不符', 'distance mismatch'],
  partial: ['部分依据', 'partial'],
  out_of_scope: ['超出工具量程', 'beyond tool range'],
  not_checked: ['未核对', 'not checked'],
  unverified: ['无法证实', 'unverified'],
  context_only: ['非断言', 'not a claim'],
};

export function tierLabel(verdict: string, lang: Lang): string {
  const t = TIERS[verdict];
  return t ? t[lang === 'zh' ? 0 : 1] : verdict;
}

export function mixedNote(parts: Array<{ verdict: string }>, lang: Lang): string {
  const list = parts.map((p) => tierLabel(p.verdict, lang)).join(' + ');
  return lang === 'zh' ? `混合句：${list}，按最弱的一部分计数` : `Mixed sentence: ${list}; counted by its weakest part`;
}
