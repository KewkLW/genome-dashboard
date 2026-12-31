/**
 * compare-engine.mjs — Client-side Two-Genome Comparison (Partner / Family Mode).
 *
 * Computes 100% locally in the browser or Node.js:
 *  1. Identity-By-State (IBS0 / IBS1 / IBS2) & Relationship / Kinship Estimation
 *  2. Recessive Carrier Overlap Screening (flags shared carrier loci with 25%+ child homozygous risk)
 *  3. Offspring Trait Inheritance Predictor (exact Mendelian Punnett-square probabilities)
 */

import { countAllele, extractGenome, normalizeGenotype } from './dna-utils.mjs';

/**
 * Compute exact Punnett-square genotype distribution for a single diploid biallelic locus.
 * Returns map `{ genotype: probability }` (probabilities sum to 1.0).
 */
export function punnettCross(gtA, gtB) {
  const a = normalizeGenotype(gtA);
  const b = normalizeGenotype(gtB);
  if (!a || !b || a.length !== 2 || b.length !== 2) return null;

  const probs = {};
  for (const alleleA of [a[0], a[1]]) {
    for (const alleleB of [b[0], b[1]]) {
      const child = alleleA <= alleleB ? alleleA + alleleB : alleleB + alleleA;
      probs[child] = (probs[child] || 0) + 0.25;
    }
  }
  return probs;
}

/**
 * Estimate Identity-by-State (IBS0, IBS1, IBS2) across overlapping diploid SNPs.
 */
export function computeIBS(genomeA, genomeB, { maxSample = 40000 } = {}) {
  const snpsA = extractGenome(genomeA).snps;
  const snpsB = extractGenome(genomeB).snps;

  const keysA = Object.keys(snpsA);
  const step = keysA.length > maxSample ? Math.floor(keysA.length / maxSample) : 1;

  let compared = 0;
  let ibs0 = 0, ibs1 = 0, ibs2 = 0;

  for (let i = 0; i < keysA.length; i += step) {
    const rsid = keysA[i];
    if (!rsid.startsWith('rs')) continue;
    const rawB = snpsB[rsid];
    if (!rawB) continue;

    const a = normalizeGenotype(snpsA[rsid]);
    const b = normalizeGenotype(rawB);
    if (!a || !b || a.length !== 2 || b.length !== 2) continue;

    compared++;
    if (a === b) {
      ibs2++;
    } else if (a[0] === b[0] || a[0] === b[1] || a[1] === b[0] || a[1] === b[1]) {
      ibs1++;
    } else {
      ibs0++;
    }
  }

  if (compared < 100) {
    return {
      compared,
      reliable: false,
      ibs0Pct: 0, ibs1Pct: 0, ibs2Pct: 0,
      estimatedRelationship: 'Insufficient overlapping SNPs',
      note: 'Need at least 100 overlapping autosomal SNPs to estimate relatedness.',
    };
  }

  const r0 = ibs0 / compared;
  const r1 = ibs1 / compared;
  const r2 = ibs2 / compared;
  const meanIBS = (r1 + 2 * r2) / 2;

  let relationship = 'Unrelated (or distant relative)';
  if (r0 < 0.004 && r2 > 0.96) relationship = 'Same Individual / Identical (MZ) Twins';
  else if (r0 < 0.006 && r2 < 0.96) relationship = 'Parent – Child (1st Degree)';
  else if (r0 < 0.045 && r2 > 0.68) relationship = 'Full Siblings (1st Degree)';
  else if (r0 < 0.075 && meanIBS > 0.80) relationship = '2nd-Degree Relatives (Grandparent / Aunt / Uncle / Half-Sibling)';
  else if (r0 < 0.095 && meanIBS > 0.77) relationship = '3rd-Degree / Close Relatives (e.g. 1st Cousins)';

  return {
    compared,
    reliable: compared >= 2000,
    ibs0Pct: +(r0 * 100).toFixed(2),
    ibs1Pct: +(r1 * 100).toFixed(2),
    ibs2Pct: +(r2 * 100).toFixed(2),
    meanIBS: +meanIBS.toFixed(4),
    estimatedRelationship: relationship,
    note: 'IBS estimates relatedness from allele-sharing ratios across overlapping SNPs. Distant relatives (4th+ degree) require phased IBD segment matching.',
  };
}

/**
 * Curated autosomal recessive / notable carrier markers commonly typed on consumer arrays.
 */
export const CARRIER_PANEL = [
  { rsid: 'rs1800562', gene: 'HFE', condition: 'Hereditary Hemochromatosis (C282Y)', ref: 'G', risk: 'A', severity: 'high' },
  { rsid: 'rs1799945', gene: 'HFE', condition: 'Hemochromatosis / Iron Overload Modifier (H63D)', ref: 'C', risk: 'G', severity: 'moderate' },
  { rsid: 'rs28929474', gene: 'SERPINA1', condition: 'Alpha-1 Antitrypsin Deficiency (Pi*Z)', ref: 'C', risk: 'T', severity: 'high' },
  { rsid: 'rs17580', gene: 'SERPINA1', condition: 'Alpha-1 Antitrypsin Deficiency (Pi*S)', ref: 'T', risk: 'A', severity: 'moderate' },
  { rsid: 'rs80338939', gene: 'GJB2', condition: 'Autosomal Recessive Deafness (35delG)', ref: 'C', risk: 'D', severity: 'high' },
  { rsid: 'rs13078881', gene: 'BTD', condition: 'Biotinidase Deficiency (D444H)', ref: 'G', risk: 'C', severity: 'moderate' },
  { rsid: 'rs36053993', gene: 'MUTYH', condition: 'MUTYH-Associated Polyposis (G396D)', ref: 'C', risk: 'T', severity: 'high' },
  { rsid: 'rs34612342', gene: 'MUTYH', condition: 'MUTYH-Associated Polyposis (Y179C)', ref: 'T', risk: 'C', severity: 'high' },
  { rsid: 'rs334', gene: 'HBB', condition: 'Sickle Cell Trait / Disease (HbS)', ref: 'T', risk: 'A', severity: 'high' },
  { rsid: 'rs75527207', gene: 'CFTR', condition: 'Cystic Fibrosis (G551D)', ref: 'G', risk: 'A', severity: 'high' },
  { rsid: 'rs78655421', gene: 'CFTR', condition: 'Cystic Fibrosis (R117H)', ref: 'G', risk: 'A', severity: 'moderate' },
  { rsid: 'rs1801133', gene: 'MTHFR', condition: 'MTHFR C677T (Reduced Folate Conversion)', ref: 'G', risk: 'A', severity: 'low' },
  { rsid: 'rs671', gene: 'ALDH2', condition: 'ALDH2 Alcohol Flush Deficiency', ref: 'G', risk: 'A', severity: 'low' },
];

export const OFFSPRING_TRAITS = [
  {
    id: 'eye_color',
    title: 'Eye Color (HERC2 primary switch)',
    rsid: 'rs12913832',
    ref: 'A', alt: 'G',
    interpretChild: g => {
      if (g === 'GG') return 'Likely Blue / Light Eyes (~80–90%)';
      if (g === 'AG') return 'Brown or Green/Hazel (mixed)';
      return 'Likely Brown Eyes (~85%+)';
    },
  },
  {
    id: 'lactose',
    title: 'Adult Lactose Tolerance (MCM6/LCT)',
    rsid: 'rs4988235',
    ref: 'G', alt: 'A',
    interpretChild: g => (g.includes('A') ? 'Lactose Tolerant' : 'Likely Lactose Intolerant'),
  },
  {
    id: 'earwax',
    title: 'Earwax & Body Odor (ABCC11)',
    rsid: 'rs17822931',
    ref: 'C', alt: 'T',
    interpretChild: g => (g === 'TT' ? 'Dry Earwax / Low Body Odor' : 'Wet Earwax'),
  },
  {
    id: 'cilantro',
    title: 'Cilantro Tastes Like Soap (OR6A2)',
    rsid: 'rs72921001',
    ref: 'A', alt: 'C',
    interpretChild: g => (g === 'CC' ? 'Higher Soap-Taste Tendency' : g === 'AC' ? 'Slight Soap-Taste Tendency' : 'Normal Herb Taste'),
  },
  {
    id: 'bitter',
    title: 'Bitter Taste Sensitivity (TAS2R38)',
    rsid: 'rs713598',
    ref: 'C', alt: 'G',
    interpretChild: g => (g === 'GG' ? 'Strong Bitter Taster' : g === 'CG' ? 'Moderate Bitter Taster' : 'Non-Taster (mild bitterness)'),
  },
  {
    id: 'red_hair',
    title: 'Red Hair / Fair Skin Variant (MC1R R151C)',
    rsid: 'rs1805007',
    ref: 'C', alt: 'T',
    interpretChild: g => (g === 'TT' ? 'Strong Red-Hair / Fair-Skin Signal' : g === 'CT' ? 'Red-Hair Variant Carrier' : 'Non-Carrier (at R151C)'),
  },
  {
    id: 'actn3',
    title: 'Muscle Fiber Bias (ACTN3)',
    rsid: 'rs1815739',
    ref: 'T', alt: 'C',
    interpretChild: g => (g === 'CC' ? 'Power / Sprint (RR)' : g === 'CT' ? 'Hybrid (RX)' : 'Endurance (XX)'),
  },
  {
    id: 'caffeine',
    title: 'Caffeine Metabolism (CYP1A2)',
    rsid: 'rs762551',
    ref: 'C', alt: 'A',
    interpretChild: g => (g === 'AA' ? 'Fast Caffeine Metabolizer' : 'Slow Caffeine Metabolizer'),
  },
  {
    id: 'comt',
    title: 'COMT Dopamine Clearance (Val158Met)',
    rsid: 'rs4680',
    ref: 'G', alt: 'A',
    interpretChild: g => (g === 'GG' ? 'Fast Clearance (Val/Val — Warrior)' : g === 'AA' ? 'Slow Clearance (Met/Met — Worrier)' : 'Balanced (Val/Met)'),
  },
];

/**
 * Full side-by-side comparison of two genomes.
 */
export function compareGenomes(genomeA, genomeB, { labelA = 'Person A', labelB = 'Person B' } = {}) {
  const snpsA = extractGenome(genomeA).snps;
  const snpsB = extractGenome(genomeB).snps;

  const kinship = computeIBS(snpsA, snpsB);

  // Carrier overlap
  const carrierChecks = [];
  for (const c of CARRIER_PANEL) {
    const resA = countAllele(snpsA[c.rsid], c.risk, c.ref);
    const resB = countAllele(snpsB[c.rsid], c.risk, c.ref);
    if (resA.dosage === null || resB.dosage === null) continue;

    // Probability child inherits 2 risk alleles
    const pRiskA = resA.dosage / 2;
    const pRiskB = resB.dosage / 2;
    const childHomozygousRiskPct = Math.round(pRiskA * pRiskB * 100);
    const childCarrierPct = Math.round((pRiskA * (1 - pRiskB) + (1 - pRiskA) * pRiskB) * 100);

    const status = childHomozygousRiskPct > 0
      ? (c.severity === 'high' ? 'shared_high_alert' : 'shared_overlap')
      : (resA.dosage > 0 || resB.dosage > 0 ? 'single_carrier' : 'clear');

    carrierChecks.push({
      rsid: c.rsid,
      gene: c.gene,
      condition: c.condition,
      severity: c.severity,
      [labelA]: { genotype: resA.genotype, riskCopies: resA.dosage },
      [labelB]: { genotype: resB.genotype, riskCopies: resB.dosage },
      childHomozygousRiskPct,
      childCarrierPct,
      status,
    });
  }
  const rank = { shared_high_alert: 0, shared_overlap: 1, single_carrier: 2, clear: 3 };
  carrierChecks.sort((a, b) => rank[a.status] - rank[b.status]);

  // Offspring trait Punnett predictions
  const traits = [];
  for (const t of OFFSPRING_TRAITS) {
    const rA = countAllele(snpsA[t.rsid], t.alt, t.ref);
    const rB = countAllele(snpsB[t.rsid], t.alt, t.ref);
    if (!rA.genotype || !rB.genotype) continue;

    const cross = punnettCross(rA.genotype, rB.genotype);
    if (!cross) continue;

    // Aggregate probabilities by phenotype label
    const outcomes = {};
    for (const [childGt, prob] of Object.entries(cross)) {
      const label = t.interpretChild(childGt);
      outcomes[label] = (outcomes[label] || 0) + prob;
    }
    const sortedOutcomes = Object.entries(outcomes)
      .map(([label, prob]) => ({ label, pct: Math.round(prob * 100) }))
      .sort((a, b) => b.pct - a.pct);

    traits.push({
      id: t.id,
      title: t.title,
      rsid: t.rsid,
      parentA: rA.genotype,
      parentB: rB.genotype,
      genotypes: cross,
      outcomes: sortedOutcomes,
    });
  }

  return {
    labels: { a: labelA, b: labelB },
    kinship,
    carrierScreening: {
      testedLoci: carrierChecks.length,
      sharedAlerts: carrierChecks.filter(c => c.status === 'shared_high_alert' || c.status === 'shared_overlap'),
      allChecks: carrierChecks,
      disclaimer: 'Consumer arrays test only a tiny subset of recessive mutations and have a ~0.1–0.5% error rate. For family planning, use clinical carrier screening.',
    },
    offspringTraits: traits,
  };
}
