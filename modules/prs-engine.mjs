/**
 * prs-engine.mjs — Client-side Polygenic Risk Score (PRS) Calculator & PGS Catalog File Scorer.
 *
 * Features:
 *  - Bundled multi-SNP additive polygenic panels using published GWAS effect alleles & log(OR)/beta weights
 *  - Exact dynamic ancestry-aware normalization (EUR/AFR/EAS/SAS/AMR): computes theoretical population
 *    mean (mu = sum 2*p*w) and SD (sigma = sqrt(sum 2*p*(1-p)*w^2)) ONLY across variants present on chip
 *  - Automatic strand-flip alignment (skips ambiguous palindromic mismatches safely)
 *  - Supports dropping ANY official PGS Catalog .txt or .txt.gz scoring file for local client-side scoring
 */

import { countAllele, extractGenome, readPossiblyCompressedText } from './dna-utils.mjs';

/**
 * Standard normal cumulative distribution function Phi(z) via Abramowitz & Stegun approximation.
 */
export function normalCDF(z) {
  const t = 1 / (1 + 0.2316419 * Math.abs(z));
  const d = 0.3989422804014327 * Math.exp((-z * z) / 2);
  const p = d * t * (0.319381530 + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429))));
  return z > 0 ? 1 - p : p;
}

/**
 * Bundled curated multi-SNP Polygenic Score models (all markers well-represented on consumer chips).
 * Each variant has: rsid, gene, eff (effect allele), ref (other allele), w (log-OR or beta),
 * and eaf (effect allele frequency per 1000G superpopulation).
 */
export const BUNDLED_PRS_MODELS = [
  {
    id: 'MINI_CAD',
    pgsRef: 'Curated CARDIoGRAMplusC4D / PGS-aligned top loci',
    name: 'Coronary Artery Disease (CAD)',
    category: 'Cardiovascular',
    direction: 'higher_is_risk',
    description: 'Aggregates top independent CAD risk loci across 9p21, LPA, SORT1, LDLR, PCSK9, PHACTR1, APOE, and CXCL12.',
    labsToTrack: ['ApoB', 'Lp(a)', 'LDL-C', 'hs-CRP', 'CAC Score'],
    variants: [
      { rsid: 'rs1333049', gene: '9p21/CDKN2B-AS1', eff: 'C', ref: 'G', w: 0.255, eaf: { EUR: 0.47, AFR: 0.21, EAS: 0.48, SAS: 0.49, AMR: 0.42 } },
      { rsid: 'rs10455872', gene: 'LPA', eff: 'G', ref: 'A', w: 0.410, eaf: { EUR: 0.07, AFR: 0.01, EAS: 0.005, SAS: 0.02, AMR: 0.04 } },
      { rsid: 'rs3798220', gene: 'LPA', eff: 'C', ref: 'T', w: 0.390, eaf: { EUR: 0.02, AFR: 0.01, EAS: 0.07, SAS: 0.01, AMR: 0.14 } },
      { rsid: 'rs12740374', gene: 'SORT1/CELSR2', eff: 'G', ref: 'T', w: 0.113, eaf: { EUR: 0.78, AFR: 0.75, EAS: 0.95, SAS: 0.80, AMR: 0.81 } },
      { rsid: 'rs6511720', gene: 'LDLR', eff: 'G', ref: 'T', w: 0.140, eaf: { EUR: 0.89, AFR: 0.87, EAS: 0.98, SAS: 0.93, AMR: 0.93 } },
      { rsid: 'rs11591147', gene: 'PCSK9', eff: 'G', ref: 'T', w: 0.280, eaf: { EUR: 0.98, AFR: 0.995, EAS: 0.999, SAS: 0.995, AMR: 0.99 } },
      { rsid: 'rs9349379', gene: 'PHACTR1', eff: 'G', ref: 'A', w: 0.131, eaf: { EUR: 0.41, AFR: 0.09, EAS: 0.34, SAS: 0.28, AMR: 0.38 } },
      { rsid: 'rs1746048', gene: 'CXCL12', eff: 'C', ref: 'T', w: 0.095, eaf: { EUR: 0.85, AFR: 0.65, EAS: 0.68, SAS: 0.76, AMR: 0.78 } },
      { rsid: 'rs6725887', gene: 'WDR12', eff: 'C', ref: 'T', w: 0.131, eaf: { EUR: 0.14, AFR: 0.02, EAS: 0.09, SAS: 0.15, AMR: 0.10 } },
      { rsid: 'rs429358', gene: 'APOE', eff: 'C', ref: 'T', w: 0.095, eaf: { EUR: 0.15, AFR: 0.26, EAS: 0.09, SAS: 0.09, AMR: 0.11 } },
      { rsid: 'rs1122608', gene: 'SMARCA4/LDLR', eff: 'G', ref: 'T', w: 0.104, eaf: { EUR: 0.76, AFR: 0.94, EAS: 0.92, SAS: 0.82, AMR: 0.85 } },
      { rsid: 'rs964184', gene: 'ZPR1/APOA5', eff: 'G', ref: 'C', w: 0.104, eaf: { EUR: 0.14, AFR: 0.22, EAS: 0.22, SAS: 0.20, AMR: 0.28 } },
    ],
  },
  {
    id: 'MINI_T2D',
    pgsRef: 'Curated DIAMANTE / DIAGRAM top loci',
    name: 'Type 2 Diabetes (T2D)',
    category: 'Metabolic',
    direction: 'higher_is_risk',
    description: 'Combines major beta-cell insulin secretion and insulin-resistance loci (TCF7L2, SLC30A8, KCNJ11, PPARG, CDKAL1, IGF2BP2, MTNR1B, FTO).',
    labsToTrack: ['HbA1c', 'Fasting Glucose', 'Fasting Insulin (HOMA-IR)', 'Triglycerides/HDL'],
    variants: [
      { rsid: 'rs7903146', gene: 'TCF7L2', eff: 'T', ref: 'C', w: 0.315, eaf: { EUR: 0.29, AFR: 0.28, EAS: 0.03, SAS: 0.30, AMR: 0.23 } },
      { rsid: 'rs13266634', gene: 'SLC30A8', eff: 'C', ref: 'T', w: 0.113, eaf: { EUR: 0.70, AFR: 0.93, EAS: 0.56, SAS: 0.77, AMR: 0.76 } },
      { rsid: 'rs5219', gene: 'KCNJ11', eff: 'T', ref: 'C', w: 0.113, eaf: { EUR: 0.36, AFR: 0.04, EAS: 0.38, SAS: 0.37, AMR: 0.38 } },
      { rsid: 'rs1801282', gene: 'PPARG', eff: 'C', ref: 'G', w: 0.131, eaf: { EUR: 0.88, AFR: 0.99, EAS: 0.96, SAS: 0.88, AMR: 0.88 } },
      { rsid: 'rs7754840', gene: 'CDKAL1', eff: 'C', ref: 'G', w: 0.122, eaf: { EUR: 0.31, AFR: 0.62, EAS: 0.42, SAS: 0.26, AMR: 0.34 } },
      { rsid: 'rs4402960', gene: 'IGF2BP2', eff: 'T', ref: 'G', w: 0.113, eaf: { EUR: 0.32, AFR: 0.53, EAS: 0.24, SAS: 0.43, AMR: 0.25 } },
      { rsid: 'rs10830963', gene: 'MTNR1B', eff: 'G', ref: 'C', w: 0.095, eaf: { EUR: 0.28, AFR: 0.04, EAS: 0.42, SAS: 0.41, AMR: 0.22 } },
      { rsid: 'rs9939609', gene: 'FTO', eff: 'A', ref: 'T', w: 0.113, eaf: { EUR: 0.41, AFR: 0.49, EAS: 0.14, SAS: 0.33, AMR: 0.26 } },
      { rsid: 'rs10811661', gene: 'CDKN2A/B', eff: 'T', ref: 'C', w: 0.165, eaf: { EUR: 0.83, AFR: 0.93, EAS: 0.56, SAS: 0.86, AMR: 0.87 } },
      { rsid: 'rs1111875', gene: 'HHEX', eff: 'C', ref: 'T', w: 0.113, eaf: { EUR: 0.60, AFR: 0.78, EAS: 0.28, SAS: 0.42, AMR: 0.62 } },
    ],
  },
  {
    id: 'MINI_LDL',
    pgsRef: 'Curated GLGC LDL-Cholesterol top loci',
    name: 'Genetically Elevated LDL / ApoB',
    category: 'Cardiovascular',
    direction: 'higher_is_risk',
    description: 'Scores key hepatic cholesterol synthesis and receptor-clearance variants (APOE, PCSK9, LDLR, SORT1, HMGCR, APOB, ABCG8).',
    labsToTrack: ['ApoB', 'LDL-C', 'Non-HDL-C'],
    variants: [
      { rsid: 'rs429358', gene: 'APOE', eff: 'C', ref: 'T', w: 0.160, eaf: { EUR: 0.15, AFR: 0.26, EAS: 0.09, SAS: 0.09, AMR: 0.11 } },
      { rsid: 'rs7412', gene: 'APOE (e2 protective)', eff: 'C', ref: 'T', w: 0.360, eaf: { EUR: 0.92, AFR: 0.89, EAS: 0.91, SAS: 0.95, AMR: 0.96 } },
      { rsid: 'rs11591147', gene: 'PCSK9', eff: 'G', ref: 'T', w: 0.420, eaf: { EUR: 0.98, AFR: 0.995, EAS: 0.999, SAS: 0.995, AMR: 0.99 } },
      { rsid: 'rs6511720', gene: 'LDLR', eff: 'G', ref: 'T', w: 0.210, eaf: { EUR: 0.89, AFR: 0.87, EAS: 0.98, SAS: 0.93, AMR: 0.93 } },
      { rsid: 'rs12740374', gene: 'SORT1', eff: 'G', ref: 'T', w: 0.160, eaf: { EUR: 0.78, AFR: 0.75, EAS: 0.95, SAS: 0.80, AMR: 0.81 } },
      { rsid: 'rs12916', gene: 'HMGCR', eff: 'C', ref: 'T', w: 0.075, eaf: { EUR: 0.40, AFR: 0.22, EAS: 0.51, SAS: 0.46, AMR: 0.43 } },
      { rsid: 'rs693', gene: 'APOB', eff: 'A', ref: 'G', w: 0.085, eaf: { EUR: 0.48, AFR: 0.20, EAS: 0.06, SAS: 0.26, AMR: 0.34 } },
      { rsid: 'rs4299376', gene: 'ABCG5/8', eff: 'G', ref: 'T', w: 0.080, eaf: { EUR: 0.31, AFR: 0.12, EAS: 0.08, SAS: 0.26, AMR: 0.24 } },
    ],
  },
  {
    id: 'MINI_AFIB',
    pgsRef: 'Curated AFGen top loci',
    name: 'Atrial Fibrillation (AFib)',
    category: 'Cardiovascular',
    direction: 'higher_is_risk',
    description: 'Aggregates major atrial conduction and remodeling variants (4q25/PITX2, ZFHX3, KCNN3, PRRX1, CAV1).',
    labsToTrack: ['Resting ECG / Wearable AFib Alerts', 'Blood Pressure', 'Sleep Apnea Screening'],
    variants: [
      { rsid: 'rs2200733', gene: '4q25/PITX2', eff: 'T', ref: 'C', w: 0.540, eaf: { EUR: 0.12, AFR: 0.22, EAS: 0.47, SAS: 0.17, AMR: 0.23 } },
      { rsid: 'rs10033464', gene: '4q25/PITX2', eff: 'T', ref: 'G', w: 0.320, eaf: { EUR: 0.09, AFR: 0.04, EAS: 0.21, SAS: 0.14, AMR: 0.15 } },
      { rsid: 'rs7193343', gene: 'ZFHX3', eff: 'T', ref: 'C', w: 0.190, eaf: { EUR: 0.18, AFR: 0.38, EAS: 0.62, SAS: 0.22, AMR: 0.36 } },
      { rsid: 'rs13376333', gene: 'KCNN3', eff: 'T', ref: 'C', w: 0.180, eaf: { EUR: 0.33, AFR: 0.12, EAS: 0.04, SAS: 0.19, AMR: 0.22 } },
      { rsid: 'rs3903239', gene: 'PRRX1', eff: 'G', ref: 'A', w: 0.130, eaf: { EUR: 0.44, AFR: 0.34, EAS: 0.43, SAS: 0.44, AMR: 0.41 } },
      { rsid: 'rs3807989', gene: 'CAV1', eff: 'G', ref: 'A', w: 0.110, eaf: { EUR: 0.59, AFR: 0.68, EAS: 0.80, SAS: 0.63, AMR: 0.65 } },
    ],
  },
  {
    id: 'MINI_BMI',
    pgsRef: 'Curated GIANT BMI top loci',
    name: 'Body Weight / Appetite Set-Point (BMI)',
    category: 'Metabolic',
    direction: 'higher_is_risk',
    description: 'Scores hypothalamic satiety and energy-balance loci (FTO, MC4R, TMEM18, GNPDA2, BDNF, SH2B1, SEC16B).',
    labsToTrack: ['DEXA Body Fat %', 'Waist-to-Height Ratio', 'Fasting Insulin'],
    variants: [
      { rsid: 'rs9939609', gene: 'FTO', eff: 'A', ref: 'T', w: 0.082, eaf: { EUR: 0.41, AFR: 0.49, EAS: 0.14, SAS: 0.33, AMR: 0.26 } },
      { rsid: 'rs17782313', gene: 'MC4R', eff: 'C', ref: 'T', w: 0.056, eaf: { EUR: 0.24, AFR: 0.28, EAS: 0.21, SAS: 0.32, AMR: 0.16 } },
      { rsid: 'rs6548238', gene: 'TMEM18', eff: 'C', ref: 'T', w: 0.060, eaf: { EUR: 0.83, AFR: 0.89, EAS: 0.90, SAS: 0.86, AMR: 0.87 } },
      { rsid: 'rs10938397', gene: 'GNPDA2', eff: 'G', ref: 'A', w: 0.042, eaf: { EUR: 0.43, AFR: 0.23, EAS: 0.30, SAS: 0.36, AMR: 0.36 } },
      { rsid: 'rs6265', gene: 'BDNF', eff: 'C', ref: 'T', w: 0.043, eaf: { EUR: 0.80, AFR: 0.99, EAS: 0.51, SAS: 0.80, AMR: 0.85 } },
      { rsid: 'rs7498665', gene: 'SH2B1', eff: 'G', ref: 'A', w: 0.032, eaf: { EUR: 0.39, AFR: 0.21, EAS: 0.13, SAS: 0.32, AMR: 0.31 } },
      { rsid: 'rs543874', gene: 'SEC16B', eff: 'G', ref: 'A', w: 0.048, eaf: { EUR: 0.20, AFR: 0.26, EAS: 0.22, SAS: 0.19, AMR: 0.18 } },
    ],
  },
  {
    id: 'MINI_BP',
    pgsRef: 'Curated ICBP Blood Pressure top loci',
    name: 'Blood Pressure / Hypertension Predisposition',
    category: 'Cardiovascular',
    direction: 'higher_is_risk',
    description: 'Replaces single-marker BP guesses with a multi-locus vascular tone & sodium-handling score (AGT, AGTR1, ACE, CYP17A1, ATP2B1, NOS3, SH2B3).',
    labsToTrack: ['Home Blood Pressure', 'Sodium/Potassium Intake', 'eGFR'],
    variants: [
      { rsid: 'rs699', gene: 'AGT', eff: 'G', ref: 'A', w: 0.080, eaf: { EUR: 0.41, AFR: 0.89, EAS: 0.85, SAS: 0.64, AMR: 0.64 } },
      { rsid: 'rs5186', gene: 'AGTR1', eff: 'C', ref: 'A', w: 0.075, eaf: { EUR: 0.28, AFR: 0.02, EAS: 0.06, SAS: 0.10, AMR: 0.22 } },
      { rsid: 'rs4343', gene: 'ACE (D-allele tag)', eff: 'G', ref: 'A', w: 0.065, eaf: { EUR: 0.52, AFR: 0.24, EAS: 0.33, SAS: 0.47, AMR: 0.42 } },
      { rsid: 'rs11191548', gene: 'CYP17A1/CNNM2', eff: 'T', ref: 'C', w: 0.110, eaf: { EUR: 0.91, AFR: 0.98, EAS: 0.72, SAS: 0.82, AMR: 0.89 } },
      { rsid: 'rs17249754', gene: 'ATP2B1', eff: 'G', ref: 'A', w: 0.095, eaf: { EUR: 0.83, AFR: 0.90, EAS: 0.64, SAS: 0.75, AMR: 0.79 } },
      { rsid: 'rs1799983', gene: 'NOS3', eff: 'T', ref: 'G', w: 0.070, eaf: { EUR: 0.34, AFR: 0.11, EAS: 0.11, SAS: 0.18, AMR: 0.22 } },
      { rsid: 'rs3184504', gene: 'SH2B3', eff: 'T', ref: 'C', w: 0.065, eaf: { EUR: 0.48, AFR: 0.02, EAS: 0.005, SAS: 0.11, AMR: 0.27 } },
    ],
  },
  {
    id: 'MINI_AGA',
    pgsRef: 'Curated Androgenetic Alopecia top loci',
    name: 'Male Pattern Hair Loss (Androgenetic Alopecia)',
    category: 'Traits & Hormones',
    direction: 'higher_is_risk',
    description: 'Combines the top autosomal & X-linked hair-follicle androgen sensitivity loci (AR/EDA2R, 20p11, HDAC9, TARDBP, WNT10A).',
    labsToTrack: ['DHT / Free Testosterone (optional)'],
    variants: [
      { rsid: 'rs6152', gene: 'AR (X-linked)', eff: 'G', ref: 'A', w: 0.450, eaf: { EUR: 0.84, AFR: 0.97, EAS: 0.99, SAS: 0.92, AMR: 0.90 } },
      { rsid: 'rs2180439', gene: '20p11 / PAX1', eff: 'T', ref: 'C', w: 0.340, eaf: { EUR: 0.44, AFR: 0.35, EAS: 0.56, SAS: 0.45, AMR: 0.47 } },
      { rsid: 'rs1160312', gene: '20p11', eff: 'A', ref: 'G', w: 0.300, eaf: { EUR: 0.45, AFR: 0.25, EAS: 0.55, SAS: 0.44, AMR: 0.46 } },
      { rsid: 'rs2073963', gene: 'HDAC9', eff: 'G', ref: 'T', w: 0.190, eaf: { EUR: 0.47, AFR: 0.78, EAS: 0.32, SAS: 0.41, AMR: 0.50 } },
      { rsid: 'rs12565727', gene: 'TARDBP', eff: 'A', ref: 'G', w: 0.180, eaf: { EUR: 0.81, AFR: 0.95, EAS: 0.89, SAS: 0.82, AMR: 0.85 } },
      { rsid: 'rs7349332', gene: 'WNT10A', eff: 'C', ref: 'T', w: 0.160, eaf: { EUR: 0.87, AFR: 0.98, EAS: 0.99, SAS: 0.94, AMR: 0.92 } },
    ],
  },
  {
    id: 'MINI_LONGEVITY',
    pgsRef: 'Curated Healthspan & Parental Longevity top loci',
    name: 'Genetic Healthspan / Longevity Score',
    category: 'Longevity',
    direction: 'higher_is_protective',
    description: 'Higher percentile indicates more longevity-associated alleles across APOE (non-e4 / e2), FOXO3, CDKN2B-AS1, LPA (non-risk), CHRNA3, and CETP.',
    labsToTrack: ['VO2 Max', 'ApoB', 'HbA1c', 'Grip Strength', 'hs-CRP'],
    variants: [
      { rsid: 'rs429358', gene: 'APOE (non-e4)', eff: 'T', ref: 'C', w: 0.280, eaf: { EUR: 0.85, AFR: 0.74, EAS: 0.91, SAS: 0.91, AMR: 0.89 } },
      { rsid: 'rs7412', gene: 'APOE (e2)', eff: 'T', ref: 'C', w: 0.150, eaf: { EUR: 0.08, AFR: 0.11, EAS: 0.09, SAS: 0.05, AMR: 0.04 } },
      { rsid: 'rs2802292', gene: 'FOXO3', eff: 'G', ref: 'T', w: 0.110, eaf: { EUR: 0.36, AFR: 0.68, EAS: 0.31, SAS: 0.45, AMR: 0.37 } },
      { rsid: 'rs1333049', gene: '9p21 (protective G)', eff: 'G', ref: 'C', w: 0.095, eaf: { EUR: 0.53, AFR: 0.79, EAS: 0.52, SAS: 0.51, AMR: 0.58 } },
      { rsid: 'rs10455872', gene: 'LPA (low Lp(a))', eff: 'A', ref: 'G', w: 0.140, eaf: { EUR: 0.93, AFR: 0.99, EAS: 0.995, SAS: 0.98, AMR: 0.96 } },
      { rsid: 'rs1051730', gene: 'CHRNA3 (non-risk)', eff: 'G', ref: 'A', w: 0.090, eaf: { EUR: 0.66, AFR: 0.96, EAS: 0.97, SAS: 0.82, AMR: 0.80 } },
      { rsid: 'rs708272', gene: 'CETP (TaqIB)', eff: 'A', ref: 'G', w: 0.060, eaf: { EUR: 0.43, AFR: 0.25, EAS: 0.41, SAS: 0.45, AMR: 0.42 } },
    ],
  },
];

/**
 * Score all bundled PRS models for a genome, normalized to the selected ancestry superpopulation.
 */
export function calculateBundledPRS(genomeInput, ancestry = 'EUR') {
  const { snps } = extractGenome(genomeInput);
  const pop = ['EUR', 'AFR', 'EAS', 'SAS', 'AMR'].includes(ancestry) ? ancestry : 'EUR';

  const scores = BUNDLED_PRS_MODELS.map(model => {
    let rawScore = 0;
    let mean = 0;
    let variance = 0;
    let matched = 0;
    let effectAlleleCount = 0;
    const details = [];

    for (const v of model.variants) {
      const res = countAllele(snps[v.rsid], v.eff, v.ref);
      const p = v.eaf[pop] ?? v.eaf.EUR;
      if (res.dosage === null) {
        details.push({ rsid: v.rsid, gene: v.gene, genotype: '--', dosage: null, contribution: 0, matched: false });
        continue;
      }
      // Handle hemizygous X-linked calls (length 1) cleanly as 0 or 2 diploid-equivalent
      const dosage = res.genotype.length === 1 ? res.dosage * 2 : res.dosage;
      const contrib = dosage * v.w;
      rawScore += contrib;
      effectAlleleCount += dosage;
      mean += 2 * p * v.w;
      variance += 2 * p * (1 - p) * v.w * v.w;
      matched++;
      details.push({
        rsid: v.rsid,
        gene: v.gene,
        genotype: res.genotype,
        effectAllele: v.eff,
        dosage,
        weight: v.w,
        contribution: +contrib.toFixed(4),
        flipped: res.flipped,
        matched: true,
      });
    }

    const sd = Math.sqrt(variance);
    const zScore = sd > 0 && matched >= 3 ? +((rawScore - mean) / sd).toFixed(2) : null;

    // 6-12 loci CANNOT produce a clinical percentile; report coarse illustrative band + allele count only!
    let band = 'Insufficient Data';
    let tierClass = 'neutral';
    let bandMeterPct = 0;
    if (zScore !== null) {
      if (model.direction === 'higher_is_protective') {
        if (zScore >= 1.0) { band = 'Higher Protective Count (Illustrative)'; tierClass = 'favorable'; bandMeterPct = 82; }
        else if (zScore <= -1.0) { band = 'Lower Protective Count (Illustrative)'; tierClass = 'elevated'; bandMeterPct = 22; }
        else { band = 'Typical Range (Illustrative)'; tierClass = 'average'; bandMeterPct = 50; }
      } else {
        if (zScore >= 1.5) { band = 'Higher Top-Locus Burden (Illustrative)'; tierClass = 'high'; bandMeterPct = 86; }
        else if (zScore >= 0.75) { band = 'Above Typical (Illustrative)'; tierClass = 'elevated'; bandMeterPct = 68; }
        else if (zScore <= -0.75) { band = 'Lower Top-Locus Burden (Illustrative)'; tierClass = 'favorable'; bandMeterPct = 22; }
        else { band = 'Typical Range (Illustrative)'; tierClass = 'average'; bandMeterPct = 50; }
      }
    }

    return {
      id: model.id,
      name: model.name,
      category: model.category,
      pgsRef: model.pgsRef,
      direction: model.direction,
      description: model.description,
      labsToTrack: model.labsToTrack,
      ancestryUsed: pop,
      illustrative: true,
      matchedVariants: matched,
      totalVariants: model.variants.length,
      coveragePct: Math.round((matched / model.variants.length) * 100),
      effectAlleleCount,
      maxAlleleCount: matched * 2,
      rawScore: +rawScore.toFixed(4),
      populationMean: +mean.toFixed(4),
      populationSD: +sd.toFixed(4),
      zScore,
      band,
      tier: band,
      tierClass,
      bandMeterPct,
      details,
    };
  });

  return {
    ancestry: pop,
    scores,
    disclaimer: 'Illustrative top-locus summaries (6–12 variants each) — NOT clinical polygenic risk percentiles. Published genome-wide PRS models (e.g. CAD, T2D) aggregate 100,000–1,000,000+ variants. Drop an official PGS Catalog scoring file below for larger scores.',
  };
}

/**
 * Score ANY user-supplied PGS Catalog harmonized/standard scoring file (.txt or .txt.gz)
 * directly in the browser or Node.js.
 * Supports standard PGS Catalog headers: rsID, effect_allele, other_allele, effect_weight, allelefrequency_effect.
 */
export async function scoreCustomPGSFile(genomeInput, pgsFileOrText, filename = 'pgs.txt') {
  const { snps } = extractGenome(genomeInput);
  const { text, filename: resolvedName } = await readPossiblyCompressedText(pgsFileOrText, filename);

  const meta = {};
  let headers = null;
  let rsIdx = -1, effIdx = -1, othIdx = -1, wIdx = -1, afIdx = -1;

  let totalRows = 0;
  let matchedRows = 0;
  let flippedRows = 0;
  let skippedPalindromic = 0;
  let rawScore = 0;
  let mean = 0;
  let variance = 0;
  let afCount = 0;

  const lines = text.split(/\r?\n/);
  for (let i = 0; i < lines.length; i++) {
    const line = lines[i];
    if (!line) continue;
    if (line.startsWith('#')) {
      const m = line.match(/^#([^=]+)=(.+)$/);
      if (m) meta[m[1].trim()] = m[2].trim();
      continue;
    }
    if (!headers) {
      headers = line.split('\t').map(h => h.trim().toLowerCase());
      rsIdx = headers.indexOf('rsid');
      effIdx = headers.indexOf('effect_allele');
      othIdx = headers.indexOf('other_allele');
      if (othIdx === -1) othIdx = headers.indexOf('reference_allele');
      wIdx = headers.indexOf('effect_weight');
      afIdx = headers.indexOf('allelefrequency_effect');
      if (rsIdx === -1 || effIdx === -1 || wIdx === -1) {
        throw new Error('PGS file missing required columns (rsID, effect_allele, effect_weight).');
      }
      continue;
    }

    const cols = line.split('\t');
    const rsid = cols[rsIdx]?.trim();
    const eff = cols[effIdx]?.trim().toUpperCase();
    const oth = othIdx !== -1 ? cols[othIdx]?.trim().toUpperCase() : null;
    const w = parseFloat(cols[wIdx]);
    if (!rsid || !eff || !Number.isFinite(w)) continue;
    totalRows++;

    const userGt = snps[rsid];
    if (!userGt) continue;

    const res = countAllele(userGt, eff, oth);
    if (res.dosage === null) continue;
    if (res.ambiguous && oth) {
      // Count it but note palindromic alleles when effect AF isn't checked
      skippedPalindromic++;
    }
    if (res.flipped) flippedRows++;

    rawScore += res.dosage * w;
    matchedRows++;

    if (afIdx !== -1) {
      const af = parseFloat(cols[afIdx]);
      if (Number.isFinite(af) && af > 0 && af < 1) {
        mean += 2 * af * w;
        variance += 2 * af * (1 - af) * w * w;
        afCount++;
      }
    }
  }

  const sd = Math.sqrt(variance);
  const zScore = matchedRows >= 100 && afCount >= matchedRows * 0.5 && sd > 0
    ? +((rawScore - mean) / sd).toFixed(2)
    : null;

  return {
    filename: resolvedName,
    pgsId: meta.pgs_id || resolvedName,
    trait: meta.trait_reported || meta.pgs_name || 'Custom PGS Catalog Score',
    genomeBuild: meta.genome_build || 'Unknown',
    totalVariantsInFile: totalRows,
    matchedVariants: matchedRows,
    matchRatePct: totalRows ? +((matchedRows / totalRows) * 100).toFixed(1) : 0,
    flippedVariants: flippedRows,
    palindromicVariants: skippedPalindromic,
    rawScore: +rawScore.toFixed(5),
    zScore,
    percentile: zScore !== null ? Math.round(normalCDF(zScore) * 100) : null,
    note: totalRows > 50000 && (matchedRows / Math.max(1, totalRows)) < 0.35
      ? 'Consumer arrays only type ~650k SNPs, so large genome-wide PGS files match a fraction of variants without imputation.'
      : 'Computed locally in browser.',
  };
}
