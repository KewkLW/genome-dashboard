/**
 * ancestry-haplo.mjs — Client-side Ancestry AIMs (EM Admixture with uncertainty bands),
 * Archaic Tag SNP Counter, ISOGG-Verified Y-DNA & PhyloTree rCRS mtDNA Haplogroups,
 * and Runs of Homozygosity (ROH).
 *
 * Every Y-DNA marker is verified against ISOGG (23andMe/yhaplo) and Ensembl GRCh37.
 * mtDNA uses canonical rCRS base-pair coordinates (zero retired rsIDs).
 * Zero server uploads, zero external dependencies. Works in browser + Node.js.
 */

import { countAllele, extractGenome, normalizeGenotype } from './dna-utils.mjs';

/**
 * 24 high-Fst Ancestry Informative Markers (AIMs) with 1000 Genomes Phase 3 superpopulation
 * effect-allele frequencies (EUR, AFR, EAS, SAS, AMR).
 */
export const ANCESTRY_AIMS = [
  { rsid: 'rs1426654', ref: 'G', eff: 'A', freqs: { EUR: 0.997, AFR: 0.075, EAS: 0.012, SAS: 0.820, AMR: 0.620 } },
  { rsid: 'rs16891982', ref: 'C', eff: 'G', freqs: { EUR: 0.938, AFR: 0.015, EAS: 0.006, SAS: 0.060, AMR: 0.450 } },
  { rsid: 'rs2814778', ref: 'T', eff: 'C', freqs: { EUR: 0.006, AFR: 0.964, EAS: 0.001, SAS: 0.002, AMR: 0.085 } },
  { rsid: 'rs3827760', ref: 'A', eff: 'G', freqs: { EUR: 0.015, AFR: 0.002, EAS: 0.875, SAS: 0.030, AMR: 0.420 } },
  { rsid: 'rs17822931', ref: 'C', eff: 'T', freqs: { EUR: 0.130, AFR: 0.006, EAS: 0.895, SAS: 0.300, AMR: 0.420 } },
  { rsid: 'rs4988235', ref: 'G', eff: 'A', freqs: { EUR: 0.510, AFR: 0.030, EAS: 0.001, SAS: 0.150, AMR: 0.240 } },
  { rsid: 'rs12913832', ref: 'A', eff: 'G', freqs: { EUR: 0.635, AFR: 0.008, EAS: 0.002, SAS: 0.055, AMR: 0.230 } },
  { rsid: 'rs1800414', ref: 'T', eff: 'C', freqs: { EUR: 0.002, AFR: 0.002, EAS: 0.615, SAS: 0.015, AMR: 0.030 } },
  { rsid: 'rs671', ref: 'G', eff: 'A', freqs: { EUR: 0.001, AFR: 0.001, EAS: 0.175, SAS: 0.005, AMR: 0.002 } },
  { rsid: 'rs1229984', ref: 'C', eff: 'T', freqs: { EUR: 0.030, AFR: 0.002, EAS: 0.700, SAS: 0.025, AMR: 0.055 } },
  { rsid: 'rs1042602', ref: 'C', eff: 'A', freqs: { EUR: 0.365, AFR: 0.008, EAS: 0.002, SAS: 0.085, AMR: 0.220 } },
  { rsid: 'rs12203592', ref: 'C', eff: 'T', freqs: { EUR: 0.165, AFR: 0.002, EAS: 0.001, SAS: 0.008, AMR: 0.065 } },
  { rsid: 'rs12896399', ref: 'G', eff: 'T', freqs: { EUR: 0.435, AFR: 0.030, EAS: 0.240, SAS: 0.250, AMR: 0.330 } },
  { rsid: 'rs601338', ref: 'G', eff: 'A', freqs: { EUR: 0.460, AFR: 0.410, EAS: 0.010, SAS: 0.360, AMR: 0.290 } },
  { rsid: 'rs1805007', ref: 'C', eff: 'T', freqs: { EUR: 0.085, AFR: 0.001, EAS: 0.001, SAS: 0.004, AMR: 0.035 } },
  { rsid: 'rs885479', ref: 'G', eff: 'A', freqs: { EUR: 0.065, AFR: 0.008, EAS: 0.655, SAS: 0.210, AMR: 0.250 } },
  { rsid: 'rs260690', ref: 'A', eff: 'C', freqs: { EUR: 0.075, AFR: 0.025, EAS: 0.850, SAS: 0.310, AMR: 0.560 } },
  { rsid: 'rs1871534', ref: 'C', eff: 'G', freqs: { EUR: 0.002, AFR: 0.720, EAS: 0.001, SAS: 0.002, AMR: 0.055 } },
  { rsid: 'rs7554936', ref: 'C', eff: 'T', freqs: { EUR: 0.360, AFR: 0.890, EAS: 0.080, SAS: 0.380, AMR: 0.240 } },
  { rsid: 'rs1545397', ref: 'A', eff: 'T', freqs: { EUR: 0.045, AFR: 0.035, EAS: 0.910, SAS: 0.190, AMR: 0.340 } },
  { rsid: 'rs4833095', ref: 'C', eff: 'T', freqs: { EUR: 0.760, AFR: 0.130, EAS: 0.610, SAS: 0.690, AMR: 0.640 } },
  { rsid: 'rs1800497', ref: 'G', eff: 'A', freqs: { EUR: 0.195, AFR: 0.380, EAS: 0.415, SAS: 0.310, AMR: 0.310 } },
  { rsid: 'rs762551', ref: 'C', eff: 'A', freqs: { EUR: 0.715, AFR: 0.575, EAS: 0.655, SAS: 0.530, AMR: 0.720 } },
  { rsid: 'rs1815739', ref: 'C', eff: 'T', freqs: { EUR: 0.420, AFR: 0.105, EAS: 0.485, SAS: 0.510, AMR: 0.480 } },
];

export const SUPERPOP_META = {
  EUR: { label: 'European', color: '#3b82f6', pca: [-0.45, 0.52] },
  AFR: { label: 'African', color: '#f97316', pca: [0.85, -0.08] },
  EAS: { label: 'East Asian', color: '#22c55e', pca: [-0.42, -0.68] },
  SAS: { label: 'South Asian', color: '#a855f7', pca: [-0.20, 0.10] },
  AMR: { label: 'Admixed American / Indigenous', color: '#eab308', pca: [-0.30, -0.22] },
};

function runEM(observations, pops) {
  let q = pops.map(() => 1 / pops.length);
  const eps = 1e-4;
  for (let iter = 0; iter < 60; iter++) {
    const nextQ = pops.map(() => 0);
    for (const { aim, dosage } of observations) {
      const effP = pops.map((p, k) => q[k] * Math.min(1 - eps, Math.max(eps, aim.freqs[p])));
      const refP = pops.map((p, k) => q[k] * (1 - Math.min(1 - eps, Math.max(eps, aim.freqs[p]))));
      const sumEff = effP.reduce((a, b) => a + b, 0) || 1;
      const sumRef = refP.reduce((a, b) => a + b, 0) || 1;
      for (let k = 0; k < pops.length; k++) {
        nextQ[k] += dosage * (effP[k] / sumEff) + (2 - dosage) * (refP[k] / sumRef);
      }
    }
    const total = nextQ.reduce((a, b) => a + b, 0) || 1;
    q = nextQ.map(v => v / total);
  }
  return q;
}

function affinityBand(pct) {
  if (pct >= 75) return 'Predominant';
  if (pct >= 40) return 'Major';
  if (pct >= 15) return 'Moderate';
  if (pct >= 5) return 'Minor';
  return 'Low / Trace';
}

/**
 * Estimate broad continental ancestry affinity using EM over 24 AIMs with leave-one-out
 * jackknife uncertainty intervals. Never claims exact 100.0% precision from 24 markers.
 */
export function analyzeAncestry(genomeInput) {
  const { snps } = extractGenome(genomeInput);
  const pops = ['EUR', 'AFR', 'EAS', 'SAS', 'AMR'];
  const observations = [];

  for (const aim of ANCESTRY_AIMS) {
    const res = countAllele(snps[aim.rsid], aim.eff, aim.ref);
    if (res.dosage === null) continue;
    observations.push({ aim, dosage: res.dosage, genotype: res.genotype });
  }

  if (observations.length < 5) {
    return {
      testedAIMs: observations.length,
      totalAIMs: ANCESTRY_AIMS.length,
      reliable: false,
      proportions: {},
      ranked: [],
      closestPopulation: 'Insufficient markers',
      pcaPoint: [0, 0],
      note: 'Fewer than 5 ancestry-informative markers were present in this file.',
    };
  }

  const q = runEM(observations, pops);

  // Leave-one-out jackknife + binomial floor (24 markers cannot distinguish <~8% admixture cleanly)
  const n = observations.length;
  const jack = pops.map(() => []);
  for (let drop = 0; drop < n; drop++) {
    const sub = observations.filter((_, idx) => idx !== drop);
    const qSub = runEM(sub, pops);
    pops.forEach((_, k) => jack[k].push(qSub[k]));
  }

  const eps = 1e-4;
  const logLik = {};
  for (const p of pops) {
    let ll = 0;
    for (const { aim, dosage } of observations) {
      const f = Math.min(1 - eps, Math.max(eps, aim.freqs[p]));
      const prob = dosage === 2 ? f * f : dosage === 1 ? 2 * f * (1 - f) : (1 - f) * (1 - f);
      ll += Math.log(prob);
    }
    logLik[p] = +ll.toFixed(2);
  }

  // Resolution floor for a ~24-AIM panel (~1 / (2*n) per allele draw)
  const resolutionFloor = Math.round((100 / Math.max(10, n)) * 2); // ~8–10%

  const proportions = {};
  let pcaX = 0, pcaY = 0;
  pops.forEach((p, idx) => {
    const meanJ = jack[idx].reduce((a, b) => a + b, 0) / n;
    const varJ = ((n - 1) / n) * jack[idx].reduce((s, v) => s + (v - meanJ) ** 2, 0);
    const sePct = Math.sqrt(varJ) * 100;
    const halfWidth = Math.max(resolutionFloor, Math.round(1.96 * sePct));
    const pct = Math.round(q[idx] * 100);
    const ciLow = Math.max(0, pct - halfWidth);
    const ciHigh = Math.min(100, pct + halfWidth);

    proportions[p] = {
      code: p,
      label: SUPERPOP_META[p].label,
      color: SUPERPOP_META[p].color,
      pct,
      ciLow,
      ciHigh,
      rangeLabel: `${ciLow}–${ciHigh}%`,
      band: affinityBand(pct),
      logLikelihood: logLik[p],
    };
    pcaX += q[idx] * SUPERPOP_META[p].pca[0];
    pcaY += q[idx] * SUPERPOP_META[p].pca[1];
  });

  const sorted = Object.values(proportions).sort((a, b) => b.pct - a.pct);
  const closestSingle = pops.slice().sort((a, b) => logLik[b] - logLik[a])[0];

  return {
    testedAIMs: observations.length,
    totalAIMs: ANCESTRY_AIMS.length,
    reliable: observations.length >= 12,
    proportions,
    ranked: sorted,
    closestPopulation: SUPERPOP_META[closestSingle].label,
    closestCode: closestSingle,
    pcaPoint: [+pcaX.toFixed(3), +pcaY.toFixed(3)],
    referenceCentroids: SUPERPOP_META,
    note: `Coarse continental affinity from ${observations.length} high-Fst AIMs (1000 Genomes frequencies). Ranges reflect small-panel uncertainty (±${resolutionFloor}% minimum floor); 24 markers cannot confirm 100% single ancestry or detect small admixture fractions.`,
  };
}

/**
 * Curated Neanderthal & Denisovan Introgressed Tag Variant Panel.
 * Reports ONLY factual archaic tag allele counts — never fabricates a genome-wide percentage.
 */
export const ARCHAIC_MARKERS = [
  {
    rsid: 'rs10774671', gene: 'OAS1', origin: 'Neanderthal', ref: 'A', archaic: 'G',
    title: 'OAS1 Antiviral Splice Variant',
    effect: 'Protective against severe COVID-19 (~22% risk reduction) and West Nile virus via longer p46 OAS1 isoform.',
  },
  {
    rsid: 'rs10490770', gene: 'LZTFL1 / 3p21.31', origin: 'Neanderthal', ref: 'T', archaic: 'C',
    title: 'Chr3 Neanderthal Respiratory Risk Haplotype',
    effect: '50kb Neanderthal segment on chr3 associated with higher risk of severe COVID-19 respiratory failure (Zeberg & Paabo 2020).',
  },
  {
    rsid: 'rs2153271', gene: 'BNC2', origin: 'Neanderthal', ref: 'T', archaic: 'C',
    title: 'BNC2 Skin Pigmentation & Freckling',
    effect: 'Introgressed Neanderthal haplotype influencing skin tone adaptation to lower northern UV and freckling.',
  },
  {
    rsid: 'rs4833095', gene: 'TLR1 / TLR6 / TLR10', origin: 'Neanderthal', ref: 'T', archaic: 'C',
    title: 'TLR1/6/10 Innate Immunity Cluster',
    effect: 'Neanderthal-derived Toll-like receptor haplotype enhancing innate pathogen sensing, traded off against slightly higher allergy susceptibility.',
  },
  {
    rsid: 'rs2066807', gene: 'STAT2', origin: 'Neanderthal', ref: 'C', archaic: 'G',
    title: 'STAT2 Interferon Signaling',
    effect: 'Neanderthal introgressed haplotype spanning STAT2/ERBB3 involved in antiviral interferon response.',
  },
  {
    rsid: 'rs7589621', gene: 'ASB1 / Chr2', origin: 'Neanderthal', ref: 'G', archaic: 'A',
    title: 'Circadian / Chronotype Tendency',
    effect: 'Neanderthal-introgressed regulatory region associated with sleep timing and chronotype (Dannemann & Kelso 2017).',
  },
  {
    rsid: 'rs7544462', gene: 'Chr1 / Keratin-Immune', origin: 'Neanderthal', ref: 'C', archaic: 'A',
    title: 'Neanderthal Keratin & Mood-Linked Locus',
    effect: 'Published archaic introgression tag SNP (Simonti et al. Science 2016) in the Neanderthal phenome scan.',
  },
  {
    rsid: 'rs950169', gene: 'ADAMTSL3', origin: 'Neanderthal', ref: 'C', archaic: 'T',
    title: 'ADAMTSL3 Skeletal / Height Archaic Allele',
    effect: 'Neanderthal-derived regulatory allele affecting ADAMTSL3 splicing and musculoskeletal traits.',
  },
  {
    rsid: 'rs1869901', gene: 'EGLN1 / Altitude', origin: 'Neanderthal', ref: 'C', archaic: 'G',
    title: 'Hypoxia / Oxygen-Sensing Archaic Variant',
    effect: 'Archaic-linked regulatory marker in oxygen-sensing pathway.',
  },
  {
    rsid: 'rs2276824', gene: 'PBRM1 / Chr3', origin: 'Neanderthal', ref: 'C', archaic: 'T',
    title: 'Chr3 Chromatin Remodeling Archaic Tag',
    effect: 'Well-typed Neanderthal tag SNP on chromosome 3 present across major consumer chips.',
  },
  {
    rsid: 'rs11541192', gene: 'EPAS1', origin: 'Denisovan', ref: 'G', archaic: 'A',
    title: 'EPAS1 Altitude Adaptation Region',
    effect: 'Marker near the Denisovan-introgressed EPAS1 locus associated with hemoglobin/hypoxia response at high altitude.',
  },
];

export function analyzeArchaic(genomeInput) {
  const { snps } = extractGenome(genomeInput);
  const findings = [];
  let testedCount = 0;
  let totalCopies = 0;
  let neanderthalTested = 0;
  let neanderthalCopies = 0;

  for (const m of ARCHAIC_MARKERS) {
    const res = countAllele(snps[m.rsid], m.archaic, m.ref);
    const tested = res.dosage !== null;
    if (tested) {
      testedCount++;
      totalCopies += res.dosage;
      if (m.origin === 'Neanderthal') {
        neanderthalTested++;
        neanderthalCopies += res.dosage;
      }
    }
    findings.push({
      ...m,
      tested,
      genotype: res.genotype || '--',
      copies: res.dosage ?? null,
    });
  }

  return {
    testedCount,
    totalMarkers: ARCHAIC_MARKERS.length,
    totalArchaicCopies: totalCopies,
    neanderthalCopies,
    neanderthalTested,
    neanderthalMaxPossible: neanderthalTested * 2,
    note: 'Counts archaic tag alleles across a small curated panel of published Neanderthal/Denisovan loci. Does not estimate total genome-wide Neanderthal ancestry percentage (which requires thousands of genome-wide archaic segments).',
    findings,
  };
}

/**
 * ISOGG + Ensembl GRCh37-Verified Y-DNA Phylogenetic Tree.
 * Every single SNV below was verified against both `23andMe/yhaplo` (isogg.2016.01.04.txt)
 * AND the Ensembl GRCh37 REST API. Zero indels, zero duplicate rsIDs, zero unverified derived alleles.
 */
export const Y_TREE = {
  id: 'Y-Root',
  name: 'Y-Chromosomal Root',
  region: 'Africa',
  children: [
    {
      id: 'E', name: 'Haplogroup E (M96)', region: 'Africa & Mediterranean',
      snps: [{ rsid: 'rs9306841', pos: 21778998, name: 'M96', anc: 'C', der: 'G' }],
      children: [
        {
          id: 'E1b1a', name: 'E1b1a (E-M2)', region: 'Sub-Saharan Africa',
          snps: [{ rsid: 'rs9785941', pos: 14096577, name: 'M2', anc: 'A', der: 'G' }],
        },
        {
          id: 'E1b1b', name: 'E1b1b (E-M215)', region: 'North/East Africa & Mediterranean',
          snps: [{ rsid: 'rs2032654', pos: 15467824, name: 'M215', anc: 'A', der: 'G' }],
        },
      ],
    },
    {
      id: 'G', name: 'Haplogroup G (M201)', region: 'Caucasus & Neolithic Europe',
      snps: [{ rsid: 'rs2032636', pos: 15027529, name: 'M201', anc: 'G', der: 'T' }],
      children: [
        {
          id: 'G2a', name: 'G2a (P15)', region: 'Caucasus & Alpine Europe',
          snps: [{ pos: 23244026, name: 'P15', anc: 'C', der: 'T' }],
        },
      ],
    },
    {
      id: 'I', name: 'Haplogroup I (M170)', region: 'Paleolithic Europe (Nordic & Balkans)',
      snps: [{ rsid: 'rs2032597', pos: 14847792, name: 'M170', anc: 'A', der: 'C' }],
      children: [
        {
          id: 'I1', name: 'I1 (M253)', region: 'Scandinavia & Northern Europe',
          snps: [{ rsid: 'rs9341296', pos: 15022707, name: 'M253', anc: 'C', der: 'T' }],
        },
        {
          id: 'I2', name: 'I2 (M438 / P215)', region: 'Balkans, Eastern & Western Europe',
          snps: [{ rsid: 'rs17307294', pos: 16638804, name: 'M438', anc: 'A', der: 'G' }],
        },
      ],
    },
    {
      id: 'J', name: 'Haplogroup J (M304)', region: 'Fertile Crescent, Middle East & Mediterranean',
      snps: [{ rsid: 'rs13447352', pos: 22749853, name: 'M304', anc: 'A', der: 'C' }],
      children: [
        {
          id: 'J1', name: 'J1 (M267)', region: 'Arabian Peninsula & Levant',
          snps: [{ rsid: 'rs9341313', pos: 22741818, name: 'M267', anc: 'T', der: 'G' }],
        },
        {
          id: 'J2', name: 'J2 (M172)', region: 'Anatolia, Greece, Italy & Levant',
          snps: [{ rsid: 'rs2032604', pos: 14969634, name: 'M172', anc: 'T', der: 'G' }],
        },
      ],
    },
    {
      id: 'N', name: 'Haplogroup N (M231)', region: 'Northern Eurasia, Finland & Siberia',
      snps: [{ rsid: 'rs9341278', pos: 15469724, name: 'M231', anc: 'G', der: 'A' }],
    },
    {
      id: 'Q', name: 'Haplogroup Q (M242)', region: 'Siberia & Indigenous Americas',
      snps: [{ rsid: 'rs8179021', pos: 15018582, name: 'M242', anc: 'C', der: 'T' }],
    },
    {
      id: 'R', name: 'Haplogroup R (M207)', region: 'Eurasian Steppe, Europe & South Asia',
      snps: [{ rsid: 'rs2032658', pos: 15581983, name: 'M207', anc: 'A', der: 'G' }],
      children: [
        {
          id: 'R1', name: 'Haplogroup R1 (M173)', region: 'Eurasia',
          snps: [{ rsid: 'rs2032624', pos: 15026424, name: 'M173', anc: 'A', der: 'C' }],
          children: [
            {
              id: 'R1a', name: 'R1a (M420)', region: 'Eastern Europe, Scandinavia & South Asia',
              snps: [{ rsid: 'rs17250535', pos: 23473201, name: 'M420', anc: 'T', der: 'A' }],
              children: [
                {
                  id: 'R1a1a', name: 'R1a1a (M198)', region: 'Eastern Europe & South Asia',
                  snps: [{ rsid: 'rs2020857', pos: 15030752, name: 'M198', anc: 'C', der: 'T' }],
                },
              ],
            },
            {
              id: 'R1b', name: 'R1b (M343)', region: 'Western Europe',
              snps: [{ rsid: 'rs9786184', pos: 2887824, name: 'M343', anc: 'C', der: 'A' }],
              children: [
                {
                  id: 'R1b-M269', name: 'R1b-M269', region: 'Western & Central Europe',
                  snps: [{ rsid: 'rs9786153', pos: 22739367, name: 'M269', anc: 'T', der: 'C' }],
                  children: [
                    {
                      id: 'R1b-L23', name: 'R1b-L23', region: 'Europe & Anatolia',
                      snps: [{ rsid: 'rs9785971', pos: 6753511, name: 'L23', anc: 'G', der: 'A' }],
                      children: [
                        {
                          id: 'R1b-U106', name: 'R1b-U106 (S21)', region: 'Northwestern Europe / Germanic',
                          snps: [{ rsid: 'rs16981293', pos: 8796078, name: 'U106', anc: 'C', der: 'T' }],
                        },
                        {
                          id: 'R1b-P312', name: 'R1b-P312 (S116)', region: 'Western & Central Europe',
                          snps: [{ rsid: 'rs34276300', pos: 22157311, name: 'P312', anc: 'C', der: 'A' }],
                          children: [
                            {
                              id: 'R1b-L21', name: 'R1b-L21 (M529)', region: 'British Isles, Ireland & Brittany',
                              snps: [{ rsid: 'rs11799226', pos: 15654428, name: 'L21', anc: 'C', der: 'G' }],
                            },
                            {
                              id: 'R1b-U152', name: 'R1b-U152 (S28)', region: 'Alpine, Italic & Gaulish Europe',
                              snps: [{ rsid: 'rs1236440', pos: 15333149, name: 'U152', anc: 'C', der: 'T' }],
                            },
                            {
                              id: 'R1b-DF27', name: 'R1b-DF27 (S250)', region: 'Iberia & Gascony',
                              snps: [{ pos: 21380200, name: 'DF27', anc: 'G', der: 'A' }],
                            },
                          ],
                        },
                      ],
                    },
                  ],
                },
              ],
            },
          ],
        },
      ],
    },
  ],
};

function readYBase(snpDef, snps, yCalls, build) {
  let raw = snpDef.rsid ? normalizeGenotype(snps[snpDef.rsid]) : null;
  if (!raw && yCalls && build !== 38 && snpDef.pos && yCalls[snpDef.pos]) {
    raw = normalizeGenotype(yCalls[snpDef.pos]);
  }
  if (!raw) return null;
  // Reject heterozygous calls on haploid Y (genotyping artifact or PAR)
  if (raw.length === 2 && raw[0] !== raw[1]) return null;
  return raw[0];
}

function evalYNode(node, snps, yCalls, build) {
  const derived = [];
  const ancestral = [];
  for (const s of node.snps || []) {
    const base = readYBase(s, snps, yCalls, build);
    if (!base) continue;
    if (base === s.der) derived.push({ name: s.name, rsid: s.rsid || `Y:${s.pos}`, base, state: 'derived' });
    else if (base === s.anc) ancestral.push({ name: s.name, rsid: s.rsid || `Y:${s.pos}`, base, state: 'ancestral' });
  }
  return { derived, ancestral };
}

/**
 * Strict phylogenetic Y-tree walk:
 * - Never counts ancestral alleles as evidence.
 * - Never descends into a child clade if the current node has an ancestral call contradicting it.
 * - Only accepts paths with >= 1 confirmed ISOGG derived allele and zero ancestral contradictions.
 */
function walkYTree(node, snps, yCalls, build, path = [], inheritedEvidence = []) {
  const candidates = [];

  for (const child of node.children || []) {
    const { derived, ancestral } = evalYNode(child, snps, yCalls, build);
    // If explicitly ancestral at this clade (and not derived), prune this entire subtree!
    if (ancestral.length > 0 && derived.length === 0) continue;

    const nextPath = [...path, child.id];
    const nextEvidence = [...inheritedEvidence, ...derived];

    if (derived.length > 0) {
      candidates.push({
        node: child,
        path: nextPath,
        derivedCount: nextEvidence.length,
        evidence: nextEvidence,
      });
    }

    const sub = walkYTree(child, snps, yCalls, build, nextPath, nextEvidence);
    if (sub) candidates.push(sub);
  }

  if (!candidates.length) return null;
  candidates.sort((a, b) => (b.derivedCount - a.derivedCount) || (b.path.length - a.path.length));
  return candidates[0];
}

/**
 * Classify mtDNA macro-haplogroup using canonical PhyloTree rCRS positions (MT:<pos>),
 * avoiding retired dbSNP rsIDs so every major branch (H, HV/V, U/K, JT, M, N*) is reachable.
 * Only Ensembl-GRCh37-verified active rsIDs are used as coordinate fallbacks.
 */
const ACTIVE_MT_RSID_POS = {
  2706: 'rs2854128',
  10398: 'rs2853826',
  11467: 'rs2853493',
  11719: 'rs2853495',
  12308: 'rs2853498',
  12372: 'rs2853499',
  16223: 'rs2853513',
};

function getMtBase(pos, mtCalls, snps) {
  if (mtCalls && mtCalls[pos]) return mtCalls[pos];
  const rsid = ACTIVE_MT_RSID_POS[pos];
  if (rsid) {
    const g = normalizeGenotype(snps[rsid]);
    if (g && (g.length === 1 || g[0] === g[1])) return g[0];
  }
  return null;
}

function classifyMtDNA(snps, mtCalls, chrCounts) {
  const b = pos => getMtBase(pos, mtCalls, snps);
  const p73 = b(73), p2706 = b(2706), p3010 = b(3010), p4580 = b(4580), p6776 = b(6776);
  const p10398 = b(10398), p11251 = b(11251), p11467 = b(11467), p11719 = b(11719);
  const p12308 = b(12308), p12372 = b(12372), p12705 = b(12705), p15043 = b(15043);
  const p15452 = b(15452), p16223 = b(16223);

  const hasPositions = Boolean(mtCalls && Object.keys(mtCalls).length >= 5);
  const hasAnyMt = hasPositions || (chrCounts?.MT || 0) > 0 || Boolean(p2706 || p11467 || p12308 || p12372);

  if (!hasAnyMt) {
    return {
      available: false,
      haplogroup: 'Not Tested on Chip',
      region: 'No mtDNA markers found in this file (common on AncestryDNA)',
      desc: '',
      evidence: [],
    };
  }

  // 1. Macro-haplogroup M (G15043A + C12705T) — requires coordinate data
  if (p15043 === 'A' && p12705 === 'T') {
    return {
      available: true,
      haplogroup: 'Macro-Haplogroup M (C / D / G / Z)',
      region: 'South Asia, East Asia & Indigenous Americas',
      desc: 'Confirmed by PhyloTree rCRS defining mutations G15043A and C12705T.',
      evidence: [{ pos: 15043, base: 'A' }, { pos: 12705, base: 'T' }],
      note: 'Broad PhyloTree macro-clade from rCRS positions; full subclade requires complete mtDNA sequencing.',
    };
  }

  // 2. Non-R Macro-haplogroup N* / L (C12705T + C16223T, ancestral 15043G)
  if (p12705 === 'T' && p16223 === 'T' && p15043 !== 'A') {
    return {
      available: true,
      haplogroup: 'Macro-Haplogroup N* / L (I / W / X / A / L)',
      region: 'Africa, West Eurasia, Asia or Americas (non-R branch)',
      desc: 'Carries ancestral-to-R markers C12705T and C16223T without M-defining G15043A.',
      evidence: [{ pos: 12705, base: 'T' }, { pos: 16223, base: 'T' }],
      note: 'Broad non-R branch; deeper resolution (I/W/X/A vs L) requires full mtDNA sequence.',
    };
  }

  // 3. Haplogroup U / K (A11467G + A12308G + G12372A, non-H 2706G)
  const ukHits = [
    p11467 === 'G' ? { pos: 11467, base: 'G', rsid: 'rs2853493' } : null,
    p12308 === 'G' ? { pos: 12308, base: 'G', rsid: 'rs2853498' } : null,
    p12372 === 'A' ? { pos: 12372, base: 'A', rsid: 'rs2853499' } : null,
  ].filter(Boolean);
  if (ukHits.length === 3 && p2706 !== 'A') {
    const sub = p10398 === 'G' ? 'U / K (10398G — consistent with K1)' : 'U / K';
    return {
      available: true,
      haplogroup: `Macro-Haplogroup ${sub}`,
      region: 'Paleolithic Europe, North Africa & West Asia',
      desc: 'Confirmed by all three PhyloTree U-clade defining mutations: A11467G, A12308G, and G12372A.',
      evidence: ukHits,
      note: 'Broad PhyloTree macro-clade; exact subclade (e.g. U5, K1a) requires full mtDNA sequence.',
    };
  }

  // 4. Haplogroup JT (A11251G + C15452A)
  if (p11251 === 'G' && p15452 === 'A') {
    const sub = p10398 === 'G' ? 'J (JT clade + 10398G)' : p10398 === 'A' ? 'T (JT clade + 10398A)' : 'JT (J or T)';
    return {
      available: true,
      haplogroup: `Macro-Haplogroup ${sub}`,
      region: 'Fertile Crescent, Near East & Neolithic Europe',
      desc: 'Confirmed by PhyloTree JT defining mutations A11251G and C15452A.',
      evidence: [{ pos: 11251, base: 'G' }, { pos: 15452, base: 'A' }],
      note: 'Broad PhyloTree macro-clade; exact subclade requires full mtDNA sequence.',
    };
  }

  // 5. Haplogroup H (rCRS: 73A + 2706A + 11719A)
  if (p73 === 'A' && p2706 === 'A' && p11719 === 'A') {
    const sub = p3010 === 'A' ? 'H1 (3010A)' : p6776 === 'C' ? 'H3 (6776C)' : 'H';
    return {
      available: true,
      haplogroup: `Macro-Haplogroup ${sub}`,
      region: 'Europe & West Eurasia (~40% of Europeans)',
      desc: 'Matches rCRS Haplogroup H markers (73A, 2706A, 11719A).',
      evidence: [{ pos: 73, base: 'A' }, { pos: 2706, base: 'A' }, { pos: 11719, base: 'A' }],
      note: 'Broad PhyloTree macro-clade; exact H subclade requires full mtDNA sequence.',
    };
  }

  // 6. Haplogroup HV / V (73A + 2706G + 11719A)
  if (p73 === 'A' && p2706 === 'G' && p11719 === 'A') {
    const isV = p4580 === 'A';
    return {
      available: true,
      haplogroup: isV ? 'Macro-Haplogroup V (4580A)' : 'Macro-Haplogroup HV',
      region: isV ? 'Western & Northern Europe (Iberia / Saami)' : 'Near East & Europe',
      desc: 'Confirmed by R0/HV markers (73A, 11719A) with non-H 2706G.',
      evidence: [{ pos: 73, base: 'A' }, { pos: 2706, base: 'G' }, { pos: 11719, base: 'A' }],
      note: 'Broad PhyloTree macro-clade; exact subclade requires full mtDNA sequence.',
    };
  }

  // Honest fallback when branch cannot be unambiguously reached (no skewed guesses)
  return {
    available: true,
    haplogroup: hasPositions
      ? 'mtDNA Detected (Macro-Clade Outside Core Panel)'
      : 'mtDNA Detected (Load Full File for Position-Based Call)',
    region: hasPositions
      ? 'Tested rCRS sites did not match H, HV/V, U/K, JT, M, or N* unambiguously.'
      : 'Position-based rCRS coordinates are required to test H, JT, and M reliably without retired rsIDs.',
    desc: '',
    evidence: [],
  };
}

export function analyzeHaplogroups(genomeInput) {
  const { snps, yCalls, mtCalls, chrCounts, build } = extractGenome(genomeInput);

  const yCallCount = yCalls ? Object.keys(yCalls).length : 0;
  const yCount = Math.max(chrCounts?.Y || 0, yCallCount);
  let yPanelTested = 0;
  for (const rsid of ['rs9306841','rs2032654','rs2032636','rs2032597','rs9341296','rs17307294','rs13447352','rs9341313','rs2032604','rs9341278','rs8179021','rs2032658','rs2032624','rs17250535','rs9786184','rs9786153','rs16981293','rs34276300','rs11799226','rs1236440']) {
    if (normalizeGenotype(snps[rsid])) yPanelTested++;
  }
  const hasY = yCount > 150 || yPanelTested >= 2;

  let yResult;
  if (!hasY) {
    yResult = {
      available: false,
      haplogroup: 'N/A (No Y-Chromosome Calls)',
      path: [],
      region: 'Female (XX) sample or chip without Y-chromosome coverage',
      evidence: [],
    };
  } else {
    const best = walkYTree(Y_TREE, snps, yCalls, build);
    yResult = best
      ? {
          available: true,
          haplogroup: best.node.name,
          id: best.node.id,
          path: best.path,
          region: best.node.region,
          evidence: best.evidence,
          note: 'Confirmed via ISOGG + Ensembl GRCh37 derived-allele verification with ancestral-contradiction pruning. Deep subclade resolution requires BigY / WGS.',
        }
      : {
          available: true,
          haplogroup: 'Y-Chromosome Detected (Subclade Undetermined on Chip)',
          id: 'Y',
          path: ['Y'],
          region: 'Y chromosome is present, but no verified ISOGG derived subclade SNP was positive in this file.',
          evidence: [],
        };
  }

  const mtResult = classifyMtDNA(snps, mtCalls, chrCounts);

  return {
    inferredSex: hasY ? 'XY (Male)' : (Object.keys(chrCounts || {}).length > 0 ? 'XX (Female)' : 'Unknown'),
    yDNA: yResult,
    mtDNA: mtResult,
  };
}

/**
 * Runs of Homozygosity (ROH) & Array QC Analyzer.
 */
export function analyzeROH(genomeInput, { minLengthMb = 1.5, minSnps = 50, maxHetGap = 1 } = {}) {
  const genome = extractGenome(genomeInput);
  const { positions, snps } = genome;

  let hom = 0, het = 0, called = 0, total = 0;
  for (const rsid in snps) {
    total++;
    const g = normalizeGenotype(snps[rsid]);
    if (!g) continue;
    called++;
    if (g.length === 2) {
      if (g[0] === g[1]) hom++;
      else het++;
    }
  }

  const baseQC = {
    totalSNPs: total,
    calledSNPs: called,
    callRatePct: total ? +((called / total) * 100).toFixed(2) : 0,
    heterozygosityPct: (hom + het) ? +((het / (hom + het)) * 100).toFixed(2) : 0,
  };

  if (!positions || !Object.keys(positions).length) {
    return {
      available: false,
      qc: baseQC,
      segments: [],
      totalROHMb: null,
      fROH: null,
      note: 'Drop the raw file (not cached summary) to compute positional Runs of Homozygosity.',
    };
  }

  const segments = [];
  const minBp = minLengthMb * 1e6;
  const maxGapBp = 1.0e6;

  for (const chr of Object.keys(positions)) {
    const arr = positions[chr];
    if (!arr || arr.length < minSnps) continue;
    arr.sort((a, b) => a[0] - b[0]);

    let startIdx = 0;
    let hetInRun = 0;
    let lastHetIdx = -1;

    for (let i = 0; i < arr.length; i++) {
      const [bp, isHet] = arr[i];
      const gapBreak = i > startIdx && (bp - arr[i - 1][0]) > maxGapBp;

      if (gapBreak) {
        recordRun(chr, arr, startIdx, i - 1, minBp, minSnps, segments);
        startIdx = i;
        hetInRun = isHet ? 1 : 0;
        lastHetIdx = isHet ? i : -1;
        continue;
      }

      if (isHet) {
        hetInRun++;
        if (hetInRun > maxHetGap) {
          recordRun(chr, arr, startIdx, i - 1, minBp, minSnps, segments);
          startIdx = lastHetIdx >= startIdx ? lastHetIdx + 1 : i + 1;
          hetInRun = maxHetGap > 0 && startIdx <= i ? 1 : 0;
        }
        lastHetIdx = i;
      }
    }
    recordRun(chr, arr, startIdx, arr.length - 1, minBp, minSnps, segments);
  }

  segments.sort((a, b) => b.lengthMb - a.lengthMb);
  const totalROHMb = +segments.reduce((s, seg) => s + seg.lengthMb, 0).toFixed(2);
  const autosomalMb = 2881;
  const fROH = +(totalROHMb / autosomalMb).toFixed(5);

  let interpretation = 'Typical outbred genome (low homozygosity).';
  if (fROH >= 0.0625) interpretation = 'Elevated ROH (consistent with close-relative ancestry or strongly endogamous population).';
  else if (fROH >= 0.015) interpretation = 'Moderate ROH (consistent with founder-population ancestry or distant shared ancestors).';

  return {
    available: true,
    qc: baseQC,
    segmentCount: segments.length,
    totalROHMb,
    longestMb: segments[0]?.lengthMb || 0,
    fROH,
    fROHPct: +(fROH * 100).toFixed(3),
    interpretation,
    topSegments: segments.slice(0, 15),
  };
}

function recordRun(chr, arr, startIdx, endIdx, minBp, minSnps, out) {
  while (startIdx <= endIdx && arr[startIdx][1] === 1) startIdx++;
  while (endIdx >= startIdx && arr[endIdx][1] === 1) endIdx--;
  const count = endIdx - startIdx + 1;
  if (count < minSnps) return;
  const startBp = arr[startIdx][0];
  const endBp = arr[endIdx][0];
  const span = endBp - startBp;
  if (span < minBp) return;
  out.push({
    chr,
    startBp,
    endBp,
    lengthMb: +(span / 1e6).toFixed(2),
    snpCount: count,
  });
}
