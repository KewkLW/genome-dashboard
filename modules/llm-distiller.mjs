/**
 * llm-distiller.mjs — Privacy-Tiered LLM Distiller & Sensitive-Finding Gate.
 *
 * Inspired by lucashuizinga/DNAdistiller & corbett3000/OpenDNA:
 *  - Lets users share ONLY the slice of their genome relevant to their conversation
 *    (Longevity/Nutrition, Pharmacogenomics, Doctor Discussion Sheet, or Full Synthesis)
 *  - Sensitive findings (APOE Alzheimer's, BRCA/CHEK2/MLH1 cancer, Factor V Leiden, HFE C282Y)
 *    are WITHHELD by default unless `includeSensitive: true` is explicitly opted into!
 *  - Appends explicit chip blind-spot guardrails so LLMs never hallucinate false negatives
 */

import { countAllele, extractGenome, normalizeGenotype } from './dna-utils.mjs';
import { analyzePharmacogenomics } from './pgx-engine.mjs';
import { analyzeAncestry, analyzeArchaic, analyzeHaplogroups } from './ancestry-haplo.mjs';
import { calculateBundledPRS } from './prs-engine.mjs';
import { analyzeCompositePanels } from './composite-panels.mjs';

/**
 * Correct GRCh37/GRCh38 APOE diplotype resolver (fixes the legacy TT/TT & CT/CC bug).
 * Forward strand:
 *   rs429358: T = Cys112 (e2/e3), C = Arg112 (e4)
 *   rs7412:   T = Cys158 (e2),    C = Arg158 (e3/e4)
 */
export function resolveAPOE(genomeInput) {
  const { snps } = extractGenome(genomeInput);
  const r358 = normalizeGenotype(snps.rs429358);
  const r7412 = normalizeGenotype(snps.rs7412);
  if (!r358 || !r7412) return { diplotype: 'Not Tested', risk: 'unknown', rs429358: r358 || '--', rs7412: r7412 || '--' };

  const table = {
    'TT|TT': { diplotype: 'ε2/ε2', risk: 'protective (watch rare Type III hyperlipoproteinemia)' },
    'TT|CT': { diplotype: 'ε2/ε3', risk: 'below-average Alzheimer’s risk' },
    'TT|CC': { diplotype: 'ε3/ε3', risk: 'average population risk' },
    'CT|CT': { diplotype: 'ε2/ε4', risk: 'moderately elevated (~2–3x; phase assumed trans)' },
    'CT|CC': { diplotype: 'ε3/ε4', risk: 'elevated (~3x Alzheimer’s risk)' },
    'CC|CC': { diplotype: 'ε4/ε4', risk: 'high (~8–15x Alzheimer’s risk)' },
    'CT|TT': { diplotype: 'ε1/ε2 (extremely rare / check strand)', risk: 'uncertain' },
    'CC|CT': { diplotype: 'ε1/ε4 (extremely rare / check strand)', risk: 'uncertain' },
    'CC|TT': { diplotype: 'ε1/ε1 (extremely rare / check strand)', risk: 'uncertain' },
  };
  const match = table[`${r358}|${r7412}`] || { diplotype: 'Indeterminate', risk: 'unknown' };
  return { ...match, rs429358: r358, rs7412: r7412 };
}

/**
 * Evaluate gated sensitive clinical findings (withheld unless explicitly opted in).
 */
export function evaluateSensitiveFindings(genomeInput) {
  const { snps } = extractGenome(genomeInput);
  const apoe = resolveAPOE(snps);
  const fvl = countAllele(snps.rs6025, 'T', 'C');
  const hfeC282Y = countAllele(snps.rs1800562, 'A', 'G');
  const chek2 = countAllele(snps.rs17879961, 'C', 'T'); // I157T (true CHEK2 variant)
  const mutyh = countAllele(snps.rs36053993, 'T', 'C');

  return {
    apoe,
    factorVLeiden: { rsid: 'rs6025', genotype: fvl.genotype || '--', riskCopies: fvl.dosage },
    hfeC282Y: { rsid: 'rs1800562', genotype: hfeC282Y.genotype || '--', riskCopies: hfeC282Y.dosage },
    chek2I157T: { rsid: 'rs17879961', genotype: chek2.genotype || '--', riskCopies: chek2.dosage },
    mutyhG396D: { rsid: 'rs36053993', genotype: mutyh.genotype || '--', riskCopies: mutyh.dosage },
  };
}

/**
 * Distill a genome into a clean, privacy-tiered Markdown prompt ready for Claude / ChatGPT / Ollama.
 *
 * @param {object} genomeInput - `{ snps, ... }` or plain `{ rsid: gt }` map
 * @param {object} options
 * @param {'longevity'|'pharma'|'doctor'|'full'} options.tier
 * @param {boolean} options.includeSensitive - default false! Must be explicitly enabled to reveal APOE/FVL/cancer markers
 * @param {string|null} options.ancestryOverride - 'EUR'|'AFR'|'EAS'|'SAS'|'AMR' (auto-detected if null)
 */
export function distillGenomeForLLM(genomeInput, {
  tier = 'longevity',
  includeSensitive = false,
  ancestryOverride = null,
} = {}) {
  const genome = extractGenome(genomeInput);
  const ancestry = analyzeAncestry(genome);
  const popCode = ancestryOverride || (ancestry.reliable ? ancestry.closestCode : 'EUR');

  const pgx = analyzePharmacogenomics(genome);
  const prs = calculateBundledPRS(genome, popCode);
  const panels = analyzeCompositePanels(genome);
  const haplo = analyzeHaplogroups(genome);
  const archaic = analyzeArchaic(genome);
  const sensitive = includeSensitive ? evaluateSensitiveFindings(genome) : null;

  const lines = [];
  const tierTitles = {
    longevity: 'Distilled Longevity, Nutrition & Performance Profile',
    pharma: 'Pharmacogenomics (CPIC Star-Allele) Medication Safety Profile',
    doctor: 'Clinical & Physician Discussion Brief (Consumer Array Pre-Screen)',
    full: 'Comprehensive Personal Genome Synthesis',
  };

  lines.push(`# ${tierTitles[tier] || tierTitles.longevity}`);
  lines.push('');
  lines.push(`- **Format:** ${genome.format} (Build GRCh${genome.build || 37})`);
  lines.push(`- **PRS Reference Population:** ${popCode}${ancestryOverride ? ' (user-selected)' : ' (AIM-estimated)'}`);
  lines.push(`- **Sensitive Clinical Markers (APOE / Clotting / Cancer):** ${includeSensitive ? 'INCLUDED (user opted in)' : 'WITHHELD BY DEFAULT (opt-in required)'}`);
  lines.push('');

  // --- Pharmacogenomics Section ---
  if (tier === 'pharma' || tier === 'doctor' || tier === 'full') {
    lines.push('## Pharmacogenomics (CPIC Star-Allele Calls)');
    lines.push('');
    for (const g of pgx.genes) {
      if (g.testedCount === 0) continue;
      lines.push(`- **${g.gene}:** ${g.diplotype} → **${g.phenotype}** *(panel coverage: ${g.testedCount}/${g.totalMarkers})*`);
    }
    lines.push('');

    const flagged = pgx.medications.filter(m => m.status === 'avoid' || m.status === 'adjust' || m.status === 'caution');
    if (flagged.length) {
      lines.push('### Flagged Medications (Actionable / Caution)');
      lines.push('');
      for (const m of flagged) {
        lines.push(`- **[${m.status.toUpperCase()}] ${m.name}** (${m.drugClass}, CPIC ${m.cpicLevel}): ${m.headline}. ${m.guidance}`);
      }
      lines.push('');
    }
  }

  // --- Polygenic Scores Section ---
  if (tier === 'longevity' || tier === 'doctor' || tier === 'full') {
    lines.push(`## Illustrative Top-Locus Polygenic Summaries (${popCode} Reference — Not Clinical Percentiles)`);
    lines.push('');
    for (const s of prs.scores) {
      if (s.zScore === null) continue;
      lines.push(`- **${s.name}:** ${s.band} · ${s.effectAlleleCount}/${s.maxAlleleCount} effect alleles across ${s.matchedVariants}/${s.totalVariants} loci · Track: ${s.labsToTrack.join(', ')}`);
    }
    lines.push('');
  }

  // --- Composite Multi-Marker Panels ---
  if (tier === 'longevity' || tier === 'doctor' || tier === 'full') {
    lines.push('## Multi-Marker Pathway Synthesis');
    lines.push('');
    for (const p of panels) {
      if (p.testedCount === 0) continue;
      // In longevity/non-sensitive mode, skip HFE if user opted out of sensitive clinical flags only if high
      if (!includeSensitive && p.id === 'iron_hfe' && p.severity === 'high') continue;
      lines.push(`### ${p.title} (${p.testedCount}/${p.totalMarkers} markers)`);
      lines.push(`- **Result:** ${p.tier} — ${p.summary}`);
      if (p.suggestedLabs?.length) lines.push(`- **Matching Bloodwork / Checks:** ${p.suggestedLabs.join(', ')}`);
      for (const a of p.actions) lines.push(`- ${a}`);
      lines.push('');
    }
  }

  // --- Sensitive Findings (Explicit Opt-In Only) ---
  if (includeSensitive && sensitive) {
    lines.push('## Sensitive Clinical Markers (Explicitly Included)');
    lines.push('');
    lines.push(`- **APOE:** ${sensitive.apoe.diplotype} (${sensitive.apoe.risk}; rs429358=${sensitive.apoe.rs429358}, rs7412=${sensitive.apoe.rs7412})`);
    lines.push(`- **Factor V Leiden (rs6025):** ${sensitive.factorVLeiden.genotype} (${sensitive.factorVLeiden.riskCopies ?? 'not tested'} risk copies)`);
    lines.push(`- **HFE C282Y (rs1800562):** ${sensitive.hfeC282Y.genotype} (${sensitive.hfeC282Y.riskCopies ?? 'not tested'} risk copies)`);
    lines.push(`- **CHEK2 I157T (rs17879961):** ${sensitive.chek2I157T.genotype} (${sensitive.chek2I157T.riskCopies ?? 'not tested'} risk copies)`);
    lines.push(`- **MUTYH G396D (rs36053993):** ${sensitive.mutyhG396D.genotype} (${sensitive.mutyhG396D.riskCopies ?? 'not tested'} risk copies)`);
    lines.push('');
  }

  // --- Ancestry / Haplogroups / Archaic (Full tier) ---
  if (tier === 'full') {
    lines.push('## Ancestry Affinity, Haplogroups & Archaic Tag SNPs');
    lines.push('');
    if (ancestry.reliable) {
      const top = ancestry.ranked.filter(r => r.pct >= 5).map(r => `${r.code}: ${r.band} (${r.rangeLabel})`).join(' · ');
      lines.push(`- **Coarse AIM Continental Affinity (${ancestry.testedAIMs}/${ancestry.totalAIMs} markers):** ${top}`);
    }
    lines.push(`- **Inferred Sex:** ${haplo.inferredSex}`);
    if (haplo.yDNA.available) lines.push(`- **Paternal Y-DNA:** ${haplo.yDNA.haplogroup} (${haplo.yDNA.region})`);
    if (haplo.mtDNA.available) lines.push(`- **Maternal mtDNA:** ${haplo.mtDNA.haplogroup} (${haplo.mtDNA.region})`);
    if (archaic.testedCount > 0) {
      lines.push(`- **Archaic Tag SNP Count:** ${archaic.neanderthalCopies}/${archaic.neanderthalMaxPossible} Neanderthal tag alleles across ${archaic.neanderthalTested} tested loci (tag count only, not genome-wide ancestry %)`);
    }
    lines.push('');
  }

  // --- Mandatory Blind-Spot & AI Guardrail Block ---
  lines.push('## What This File Cannot Show (Guardrails for AI Assistants)');
  lines.push('');
  lines.push('- **Not a clinical diagnostic:** Consumer arrays have a ~0.1–0.5% error rate, especially for rare pathogenic variants. Confirm actionable findings clinically before changing medications.');
  lines.push('- **Missing variants ≠ negative:** A normal call only reflects variants present on this chip. Consumer arrays cannot detect **CYP2D6 copy-number variations** (*5 deletion or *1xN duplication), full BRCA1/2 or Lynch sequencing, or untested rare mutations.');
  lines.push('- **Combine with biomarkers:** Always anchor genetic predispositions against real bloodwork (ApoB, Lp(a), HbA1c, Ferritin, Homocysteine, 25-OH Vitamin D, hs-CRP) and clinical history.');
  lines.push('- **Do not guess unshown SNPs:** If the user asks about an rsID not listed above, state clearly that it is not included in this distillate.');

  return {
    tier,
    includeSensitive,
    ancestryUsed: popCode,
    markdown: lines.join('\n'),
    charCount: lines.join('\n').length,
    structured: { ancestry, pgx, prs, panels, haplo, archaic, sensitive },
  };
}
