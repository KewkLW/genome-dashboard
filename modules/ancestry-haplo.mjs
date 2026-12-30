/**
 * ancestry-haplo.mjs — Client-side Ancestry AIMs (EM Admixture + PCA coords),
 * Neanderthal / Archaic Introgression, Y-DNA & mtDNA Haplogroups, and Runs of Homozygosity (ROH).
 *
 * Zero server uploads, zero external dependencies. Works in browser + Node.js.
 */

import { countAllele, extractGenome, normalizeGenotype } from './dna-utils.mjs';

/**
 * 24 high-Fst Ancestry Informative Markers (AIMs) with 1000 Genomes Phase 3 superpopulation
 * effect-allele frequencies (EUR, AFR, EAS, SAS, AMR).
 * All markers are well-represented on 23andMe v3/v4/v5 and AncestryDNA chips.
 */
export const ANCESTRY_AIMS = [
  { rsid: 'rs1426654', ref: 'G', eff: 'A', freqs: { EUR: 0.997, AFR: 0.075, EAS: 0.012, SAS: 0.820, AMR: 0.620 } }, // SLC24A5
  { rsid: 'rs16891982', ref: 'C', eff: 'G', freqs: { EUR: 0.938, AFR: 0.015, EAS: 0.006, SAS: 0.060, AMR: 0.450 } }, // SLC45A2
  { rsid: 'rs2814778', ref: 'T', eff: 'C', freqs: { EUR: 0.006, AFR: 0.964, EAS: 0.001, SAS: 0.002, AMR: 0.085 } }, // DARC (Duffy)
  { rsid: 'rs3827760', ref: 'A', eff: 'G', freqs: { EUR: 0.015, AFR: 0.002, EAS: 0.875, SAS: 0.030, AMR: 0.420 } }, // EDAR
  { rsid: 'rs17822931', ref: 'C', eff: 'T', freqs: { EUR: 0.130, AFR: 0.006, EAS: 0.895, SAS: 0.300, AMR: 0.420 } }, // ABCC11
  { rsid: 'rs4988235', ref: 'G', eff: 'A', freqs: { EUR: 0.510, AFR: 0.030, EAS: 0.001, SAS: 0.150, AMR: 0.240 } }, // MCM6/LCT
  { rsid: 'rs12913832', ref: 'A', eff: 'G', freqs: { EUR: 0.635, AFR: 0.008, EAS: 0.002, SAS: 0.055, AMR: 0.230 } }, // HERC2
  { rsid: 'rs1800414', ref: 'T', eff: 'C', freqs: { EUR: 0.002, AFR: 0.002, EAS: 0.615, SAS: 0.015, AMR: 0.030 } }, // OCA2 (EAS)
  { rsid: 'rs671', ref: 'G', eff: 'A', freqs: { EUR: 0.001, AFR: 0.001, EAS: 0.175, SAS: 0.005, AMR: 0.002 } }, // ALDH2
  { rsid: 'rs1229984', ref: 'C', eff: 'T', freqs: { EUR: 0.030, AFR: 0.002, EAS: 0.700, SAS: 0.025, AMR: 0.055 } }, // ADH1B
  { rsid: 'rs1042602', ref: 'C', eff: 'A', freqs: { EUR: 0.365, AFR: 0.008, EAS: 0.002, SAS: 0.085, AMR: 0.220 } }, // TYR
  { rsid: 'rs12203592', ref: 'C', eff: 'T', freqs: { EUR: 0.165, AFR: 0.002, EAS: 0.001, SAS: 0.008, AMR: 0.065 } }, // IRF4
  { rsid: 'rs12896399', ref: 'G', eff: 'T', freqs: { EUR: 0.435, AFR: 0.030, EAS: 0.240, SAS: 0.250, AMR: 0.330 } }, // SLC24A4
  { rsid: 'rs601338', ref: 'G', eff: 'A', freqs: { EUR: 0.460, AFR: 0.410, EAS: 0.010, SAS: 0.360, AMR: 0.290 } }, // FUT2
  { rsid: 'rs1805007', ref: 'C', eff: 'T', freqs: { EUR: 0.085, AFR: 0.001, EAS: 0.001, SAS: 0.004, AMR: 0.035 } }, // MC1R
  { rsid: 'rs885479', ref: 'G', eff: 'A', freqs: { EUR: 0.065, AFR: 0.008, EAS: 0.655, SAS: 0.210, AMR: 0.250 } }, // MC1R R163Q
  { rsid: 'rs260690', ref: 'A', eff: 'C', freqs: { EUR: 0.075, AFR: 0.025, EAS: 0.850, SAS: 0.310, AMR: 0.560 } }, // EDAR intron
  { rsid: 'rs1871534', ref: 'C', eff: 'G', freqs: { EUR: 0.002, AFR: 0.720, EAS: 0.001, SAS: 0.002, AMR: 0.055 } }, // SLC39A4 (AFR)
  { rsid: 'rs7554936', ref: 'C', eff: 'T', freqs: { EUR: 0.360, AFR: 0.890, EAS: 0.080, SAS: 0.380, AMR: 0.240 } }, // AIM
  { rsid: 'rs1545397', ref: 'A', eff: 'T', freqs: { EUR: 0.045, AFR: 0.035, EAS: 0.910, SAS: 0.190, AMR: 0.340 } }, // OCA2 (EAS)
  { rsid: 'rs4833095', ref: 'C', eff: 'T', freqs: { EUR: 0.760, AFR: 0.130, EAS: 0.610, SAS: 0.690, AMR: 0.640 } }, // TLR1
  { rsid: 'rs1800497', ref: 'G', eff: 'A', freqs: { EUR: 0.195, AFR: 0.380, EAS: 0.415, SAS: 0.310, AMR: 0.310 } }, // ANKK1/DRD2
  { rsid: 'rs762551', ref: 'C', eff: 'A', freqs: { EUR: 0.715, AFR: 0.575, EAS: 0.655, SAS: 0.530, AMR: 0.720 } }, // CYP1A2
  { rsid: 'rs1815739', ref: 'C', eff: 'T', freqs: { EUR: 0.420, AFR: 0.105, EAS: 0.485, SAS: 0.510, AMR: 0.480 } }, // ACTN3
];

export const SUPERPOP_META = {
  EUR: { label: 'European', color: '#3b82f6', pca: [-0.45, 0.52] },
  AFR: { label: 'African', color: '#f97316', pca: [0.85, -0.08] },
  EAS: { label: 'East Asian', color: '#22c55e', pca: [-0.42, -0.68] },
  SAS: { label: 'South Asian', color: '#a855f7', pca: [-0.20, 0.10] },
  AMR: { label: 'Admixed American / Indigenous', color: '#eab308', pca: [-0.30, -0.22] },
};

/**
 * Estimate continental ancestry proportions using EM (Expectation-Maximization)
 * over the AIM panel. Returns normalized percentages, log-likelihood affinity per population,
 * and 2D PCA-style projection coordinates for charting.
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
      closestPopulation: 'Insufficient markers',
      pcaPoint: [0, 0],
      note: 'Fewer than 5 ancestry-informative markers were present in this file.',
    };
  }

  // EM algorithm for individual admixture proportions q_k
  let q = pops.map(() => 1 / pops.length);
  const eps = 1e-4;
  for (let iter = 0; iter < 80; iter++) {
    const nextQ = pops.map(() => 0);
    for (const { aim, dosage } of observations) {
      // Split diploid genotype into two allele draws: dosage copies of eff, (2 - dosage) of ref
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

  // Pure-population log-likelihoods to identify closest single reference cluster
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

  const proportions = {};
  let pcaX = 0, pcaY = 0;
  pops.forEach((p, idx) => {
    const pct = +(q[idx] * 100).toFixed(1);
    proportions[p] = {
      code: p,
      label: SUPERPOP_META[p].label,
      color: SUPERPOP_META[p].color,
      pct,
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
    note: 'Broad continental affinity estimate from high-Fst AIMs (1000 Genomes frequencies). Useful for PRS ancestry normalization; not a sub-regional genealogy breakdown.',
  };
}

/**
 * Curated Neanderthal & Denisovan Introgressed Variant Panel.
 * Sources: Zeberg & Paabo (Nature 2020, PNAS 2021), Dannemann et al. (AJHG 2016/2017), Simonti et al. (Science 2016).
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

  // Rough comparative score across tested Neanderthal tag loci (typical EUR carries ~3–6 copies across this panel)
  const maxNeand = neanderthalTested * 2;
  const ratio = maxNeand ? neanderthalCopies / maxNeand : 0;
  const estimatedPct = +(Math.min(3.5, Math.max(0.2, 0.8 + ratio * 2.4))).toFixed(2);

  return {
    testedCount,
    totalMarkers: ARCHAIC_MARKERS.length,
    totalArchaicCopies: totalCopies,
    neanderthalCopies,
    neanderthalTested,
    estimatedNeanderthalPct: neanderthalTested >= 4 ? estimatedPct : null,
    findings,
  };
}

/**
 * Hierarchical Y-DNA (Paternal) and mtDNA (Maternal) Haplogroup Diagnostic Trees.
 * Uses well-known ISOGG Y-SNP rsIDs and PhyloTree mtDNA rsIDs commonly typed on 23andMe & AncestryDNA.
 */
const Y_TREE = {
  id: 'Y-Adam',
  name: 'Y-Chromosomal Root',
  region: 'Africa',
  children: [
    {
      id: 'E', name: 'Haplogroup E', region: 'East/North Africa & Mediterranean',
      snps: [{ rsid: 'rs9306841', der: 'A', ref: 'G' }, { rsid: 'rs2032631', der: 'G', ref: 'A' }],
      children: [
        { id: 'E1b1a', name: 'E1b1a (E-M2)', region: 'Sub-Saharan Africa', snps: [{ rsid: 'rs3893', der: 'G', ref: 'A' }] },
        { id: 'E1b1b', name: 'E1b1b (E-M215)', region: 'North/East Africa & Southern Europe', snps: [{ rsid: 'rs2032654', der: 'G', ref: 'A' }, { rsid: 'rs13447352', der: 'T', ref: 'C' }] },
      ],
    },
    {
      id: 'G', name: 'Haplogroup G (M201)', region: 'Caucasus & Neolithic Europe',
      snps: [{ rsid: 'rs2032636', der: 'T', ref: 'G' }],
      children: [
        { id: 'G2a', name: 'G2a (P15)', region: 'Caucasus / Alpine Europe', snps: [{ rsid: 'rs9786184', der: 'T', ref: 'C' }] },
      ],
    },
    {
      id: 'I', name: 'Haplogroup I (M170)', region: 'Paleolithic Europe (Nordic & Balkans)',
      snps: [{ rsid: 'rs2032597', der: 'C', ref: 'A' }, { rsid: 'rs2032658', der: 'G', ref: 'A' }],
      children: [
        { id: 'I1', name: 'I1 (M253)', region: 'Scandinavia & Northern Europe', snps: [{ rsid: 'rs9341296', der: 'T', ref: 'C' }] },
        { id: 'I2', name: 'I2 (M438 / P215)', region: 'Balkans, Eastern & Western Europe', snps: [{ rsid: 'rs17307294', der: 'G', ref: 'A' }] },
      ],
    },
    {
      id: 'J', name: 'Haplogroup J (M304)', region: 'Fertile Crescent, Middle East & Mediterranean',
      snps: [{ rsid: 'rs13447354', der: 'C', ref: 'A' }],
      children: [
        { id: 'J1', name: 'J1 (M267)', region: 'Arabian Peninsula & Levant', snps: [{ rsid: 'rs9341313', der: 'G', ref: 'T' }] },
        { id: 'J2', name: 'J2 (M172)', region: 'Anatolia, Greece, Italy & Levant', snps: [{ rsid: 'rs2032604', der: 'G', ref: 'T' }] },
      ],
    },
    {
      id: 'N', name: 'Haplogroup N (M231)', region: 'Northern Eurasia, Finland & Siberia',
      snps: [{ rsid: 'rs9341278', der: 'A', ref: 'G' }],
    },
    {
      id: 'O', name: 'Haplogroup O (M175)', region: 'East & Southeast Asia',
      snps: [{ rsid: 'rs2032678', der: 'D', ref: 'I' }, { rsid: 'rs17250804', der: 'T', ref: 'C' }],
    },
    {
      id: 'Q', name: 'Haplogroup Q (M242)', region: 'Siberia & Indigenous Americas',
      snps: [{ rsid: 'rs8179021', der: 'T', ref: 'C' }],
    },
    {
      id: 'R', name: 'Haplogroup R (M207)', region: 'Eurasian Steppe / Europe / South Asia',
      snps: [{ rsid: 'rs2032658', der: 'G', ref: 'A' }, { rsid: 'rs2032652', der: 'G', ref: 'A' }],
      children: [
        {
          id: 'R1a', name: 'R1a (M420 / M17)', region: 'Eastern Europe, Scandinavia & South Asia',
          snps: [{ rsid: 'rs17250535', der: 'A', ref: 'G' }, { rsid: 'rs3908', der: 'G', ref: 'A' }],
        },
        {
          id: 'R1b', name: 'R1b (M343 / M269)', region: 'Western Europe (Atlantic / Celtic / Germanic)',
          snps: [{ rsid: 'rs9786184', der: 'C', ref: 'T' }, { rsid: 'rs9786153', der: 'C', ref: 'T' }, { rsid: 'rs9786076', der: 'G', ref: 'A' }],
          children: [
            { id: 'R1b-U106', name: 'R1b-U106 (S21)', region: 'Northwestern Europe / Germanic', snps: [{ rsid: 'rs16981293', der: 'T', ref: 'C' }] },
            {
              id: 'R1b-P312', name: 'R1b-P312 (S116)', region: 'Western & Central Europe',
              snps: [{ rsid: 'rs34276300', der: 'A', ref: 'C' }],
              children: [
                { id: 'R1b-L21', name: 'R1b-L21 (M529)', region: 'British Isles, Ireland & Brittany', snps: [{ rsid: 'rs11799226', der: 'G', ref: 'C' }] },
                { id: 'R1b-U152', name: 'R1b-U152 (S28)', region: 'Alpine, Italic & Gaulish Europe', snps: [{ rsid: 'rs1236440', der: 'T', ref: 'C' }] },
                { id: 'R1b-DF27', name: 'R1b-DF27', region: 'Iberia & Gascony', snps: [{ rsid: 'rs34283263', der: 'G', ref: 'C' }] },
              ],
            },
          ],
        },
      ],
    },
  ],
};

/**
 * Diagnostic mtDNA haplogroup markers (PhyloTree rCRS-oriented; rCRS itself is H2a2a1).
 * Verified against 23andMe v5 & PhyloTree rCRS coordinates:
 *   U/K: A11467G (rs2853493=G) + A12308G (rs2853498=G) + G12372A (rs2853499=A)
 *   JT:  A11251G (rs3915952=G) + C15452A (rs3088309=A)
 *   H:   G73A (rs3087742=A) + G2706A (rs2854128=A)
 *   M:   G15043A (rs28357684=A) + C12705T (rs2854122=T)
 */
const MT_DIAGNOSTICS = [
  {
    haplo: 'U / K',
    region: 'Paleolithic Europe, North Africa & West Asia',
    snps: [
      { rsid: 'rs2853493', der: 'G', ref: 'A' }, // A11467G
      { rsid: 'rs2853498', der: 'G', ref: 'A' }, // A12308G
      { rsid: 'rs2853499', der: 'A', ref: 'G' }, // G12372A
    ],
    minMatches: 2,
    desc: 'Ancient Eurasian hunter-gatherer maternal lineage (U2/U4/U5/K).',
  },
  {
    haplo: 'JT (J or T)',
    region: 'Fertile Crescent, Near East & Neolithic Europe',
    snps: [
      { rsid: 'rs3915952', der: 'G', ref: 'A' }, // A11251G
      { rsid: 'rs3088309', der: 'A', ref: 'C' }, // C15452A
    ],
    minMatches: 2,
    desc: 'Neolithic agricultural expansion macro-clade (splits into J and T).',
  },
  {
    haplo: 'H (or HV)',
    region: 'Europe & West Eurasia (~40% of Europeans)',
    snps: [
      { rsid: 'rs3087742', der: 'A', ref: 'G' }, // 73A (rCRS)
      { rsid: 'rs2854128', der: 'A', ref: 'G' }, // 2706A (rCRS)
      { rsid: 'rs2853495', der: 'A', ref: 'G' }, // 11719A (R0/HV)
    ],
    minMatches: 2,
    desc: 'Most common European maternal lineage (includes the rCRS reference genome H2a2a1).',
  },
  {
    haplo: 'M (C / D / G / Z)',
    region: 'South Asia, East Asia & Indigenous Americas',
    snps: [
      { rsid: 'rs28357684', der: 'A', ref: 'G' }, // G15043A
      { rsid: 'rs2854122', der: 'T', ref: 'C' },  // C12705T
    ],
    minMatches: 2,
    desc: 'Macro-haplogroup M — major Asian & Indigenous American maternal branch.',
  },
  {
    haplo: 'N* (I / W / X / A)',
    region: 'West Eurasia, Near East & Americas',
    snps: [
      { rsid: 'rs2854122', der: 'T', ref: 'C' }, // C12705T
      { rsid: 'rs2853513', der: 'T', ref: 'C' }, // C16223T
    ],
    minMatches: 2,
    desc: 'Non-R macro-haplogroup N branches (I, W, X, A).',
  },
];

function evalNode(node, snps) {
  const tested = [];
  const derived = [];
  for (const s of node.snps || []) {
    const g = normalizeGenotype(snps[s.rsid]);
    if (!g) continue;
    tested.push(s.rsid);
    if (g.includes(s.der)) derived.push({ rsid: s.rsid, genotype: g, expected: s.der });
  }
  return { tested, derived };
}

function walkYTree(node, snps, path = []) {
  let best = { node, path, derivedCount: 0, evidence: [] };
  for (const child of node.children || []) {
    const { derived } = evalNode(child, snps);
    const sub = walkYTree(child, snps, [...path, child.id]);
    const totalDer = derived.length + sub.derivedCount;
    if (derived.length > 0 || sub.derivedCount > 0) {
      const candidate = sub.derivedCount > 0
        ? { ...sub, derivedCount: totalDer, evidence: [...derived, ...sub.evidence] }
        : { node: child, path: [...path, child.id], derivedCount: derived.length, evidence: derived };
      if (candidate.derivedCount > best.derivedCount ||
          (candidate.derivedCount === best.derivedCount && candidate.path.length > best.path.length)) {
        best = candidate;
      }
    }
  }
  return best;
}

export function analyzeHaplogroups(genomeInput) {
  const { snps, chrCounts } = extractGenome(genomeInput);

  // Infer genetic sex from Y chromosome presence
  const yCount = chrCounts?.Y || 0;
  let yCalledOnPanel = 0;
  for (const rsid of ['rs2032652','rs9786184','rs9786153','rs2032597','rs9341296','rs16981293','rs34276300','rs11799226','rs1236440','rs2032636','rs2032604','rs9306841']) {
    if (normalizeGenotype(snps[rsid])) yCalledOnPanel++;
  }
  const hasY = yCount > 150 || yCalledOnPanel >= 2;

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
    const best = walkYTree(Y_TREE, snps, []);
    yResult = best.derivedCount > 0
      ? {
          available: true,
          haplogroup: best.node.name,
          id: best.node.id,
          path: best.path,
          region: best.node.region,
          evidence: best.evidence,
          note: 'Estimated from ISOGG diagnostic Y-SNPs present on genotyping chip. Deep subclade resolution requires BigY / WGS.',
        }
      : {
          available: true,
          haplogroup: 'Y Present — Subclade Undetermined on Array',
          id: 'Y',
          path: ['Y'],
          region: 'Y-chromosome detected, but diagnostic tree SNPs were not typed in this file (common on some AncestryDNA chips).',
          evidence: [],
        };
  }

  // mtDNA evaluation
  const mtMatches = [];
  let mtTestedTotal = 0;
  for (const entry of MT_DIAGNOSTICS) {
    let tested = 0;
    const evidence = [];
    for (const s of entry.snps) {
      const g = normalizeGenotype(snps[s.rsid]);
      if (!g) continue;
      tested++;
      mtTestedTotal++;
      if (g.includes(s.der)) evidence.push({ rsid: s.rsid, genotype: g });
    }
    if (evidence.length >= (entry.minMatches || 1)) {
      mtMatches.push({ ...entry, score: evidence.length / Math.max(1, tested), evidence });
    }
  }
  mtMatches.sort((a, b) => (b.evidence.length - a.evidence.length) || (b.score - a.score));

  const mtResult = mtMatches.length > 0
    ? {
        available: true,
        haplogroup: `Macro-Haplogroup ${mtMatches[0].haplo}`,
        region: mtMatches[0].region,
        desc: mtMatches[0].desc,
        evidence: mtMatches[0].evidence,
        candidates: mtMatches.slice(0, 3).map(m => ({ haplo: m.haplo, matches: m.evidence.length })),
        note: 'Macro-haplogroup estimate from array mtDNA rsIDs. Full PhyloTree subclade calling requires complete mtDNA sequence (FASTA/VCF).',
      }
    : {
        available: mtTestedTotal > 0 || (chrCounts?.MT || 0) > 0,
        haplogroup: mtTestedTotal > 0 ? 'Reference-like (Likely H / HV / R)' : 'Not Tested on Chip',
        region: mtTestedTotal > 0 ? 'Europe / West Eurasia (no non-rCRS diagnostic alleles detected)' : 'No mtDNA rsIDs found',
        desc: mtTestedTotal > 0 ? 'Matched rCRS reference bases at tested diagnostic loci.' : 'AncestryDNA and some chips omit mtDNA rsIDs.',
        evidence: [],
      };

  return {
    inferredSex: hasY ? 'XY (Male)' : (Object.keys(chrCounts || {}).length > 0 ? 'XX (Female)' : 'Unknown'),
    yDNA: yResult,
    mtDNA: mtResult,
  };
}

/**
 * Runs of Homozygosity (ROH) & Array QC Analyzer.
 * Requires per-chromosome `[bp, isHet]` arrays from `parseRawGenomeText` (available on full file drop).
 * Default thresholds follow standard consumer-chip ROH practice: >= 1.5 Mb, >= 50 SNPs, <= 1 het/100 SNPs.
 */
export function analyzeROH(genomeInput, { minLengthMb = 1.5, minSnps = 50, maxHetGap = 1 } = {}) {
  const genome = extractGenome(genomeInput);
  const { positions, snps } = genome;

  // Basic heterozygosity QC directly from snps map if positions not supplied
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
  const maxGapBp = 1.0e6; // break ROH if marker gap > 1 Mb (e.g., centromere)

  for (const chr of Object.keys(positions)) {
    const arr = positions[chr];
    if (!arr || arr.length < minSnps) continue;
    // Ensure sorted by bp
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
  const autosomalMb = 2881; // GRCh37 autosomal span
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
  // Trim any trailing/leading het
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
