/**
 * modules/index.mjs — Unified entry point for all Genome Dashboard v2 extension engines.
 * Zero external dependencies, works identically in browsers (ES modules) and Node.js.
 */

export * from './dna-utils.mjs';
export * from './pgx-engine.mjs';
export * from './ancestry-haplo.mjs';
export * from './prs-engine.mjs';
export * from './composite-panels.mjs';
export * from './compare-engine.mjs';
export * from './llm-distiller.mjs';

import { extractGenome } from './dna-utils.mjs';
import { analyzePharmacogenomics, PGX_GENES } from './pgx-engine.mjs';
import { analyzeAncestry, analyzeArchaic, analyzeHaplogroups, analyzeROH, ANCESTRY_AIMS, ARCHAIC_MARKERS } from './ancestry-haplo.mjs';
import { calculateBundledPRS, BUNDLED_PRS_MODELS } from './prs-engine.mjs';
import { analyzeCompositePanels, COMPOSITE_PANELS } from './composite-panels.mjs';
import { CARRIER_PANEL, OFFSPRING_TRAITS } from './compare-engine.mjs';

/**
 * Return the full set of rsIDs referenced by the extended modules so localStorage caching
 * preserves instant reload support for PGx, PRS, Composite Panels, Ancestry, Archaic & Compare.
 */
export function collectExtendedRsids() {
  const ids = new Set([
    // Key Y-DNA & mtDNA diagnostic rsIDs
    'rs9306841','rs2032631','rs3893','rs2032654','rs13447352','rs2032636','rs9786184',
    'rs2032597','rs2032658','rs9341296','rs17307294','rs13447354','rs9341313','rs2032604',
    'rs9341278','rs2032678','rs17250804','rs8179021','rs2032652','rs17250535','rs3908',
    'rs9786153','rs9786076','rs16981293','rs34276300','rs11799226','rs1236440','rs34283263',
    'rs2853493','rs2853498','rs2853499','rs3915952','rs3088309','rs3087742','rs2854128',
    'rs2853495','rs28357684','rs2854122','rs2853513',
    // Sensitive / distiller rsIDs
    'rs429358','rs7412','rs6025','rs1800562','rs17879961','rs36053993',
  ]);
  for (const g of PGX_GENES) for (const m of g.markers) ids.add(m.rsid);
  for (const a of ANCESTRY_AIMS) ids.add(a.rsid);
  for (const a of ARCHAIC_MARKERS) ids.add(a.rsid);
  for (const m of BUNDLED_PRS_MODELS) for (const v of m.variants) ids.add(v.rsid);
  for (const p of COMPOSITE_PANELS) for (const m of p.markers) ids.add(m.rsid);
  for (const c of CARRIER_PANEL) ids.add(c.rsid);
  for (const t of OFFSPRING_TRAITS) ids.add(t.rsid);
  return ids;
}

/**
 * Run the complete extended analysis suite on a parsed genome object or raw `{ rsid: gt }` map.
 */
export function runExtendedAnalysis(genomeInput, { ancestryOverride = null } = {}) {
  const genome = extractGenome(genomeInput);
  const ancestry = analyzeAncestry(genome);
  const pop = ancestryOverride || (ancestry.reliable ? ancestry.closestCode : 'EUR');
  const pgx = analyzePharmacogenomics(genome);
  const prs = calculateBundledPRS(genome, pop);
  const panels = analyzeCompositePanels(genome);
  const haplogroups = analyzeHaplogroups(genome);
  const archaic = analyzeArchaic(genome);
  const roh = analyzeROH(genome);

  return {
    meta: { format: genome.format, build: genome.build, totalSNPs: genome.totalSNPs },
    ancestry,
    pgx,
    prs,
    panels,
    haplogroups,
    archaic,
    roh,
  };
}
