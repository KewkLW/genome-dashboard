/**
 * composite-panels.mjs — Multi-Marker Clinical & Wellness Synthesis Panels.
 *
 * Inspired by OpenDNA's multi-marker synthesis + blind-spot reporting:
 *  1. Histamine Intolerance (AOC1/DAO + HNMT + MAOB)
 *  2. Iron Overload / Hemochromatosis (HFE C282Y + H63D + S65C + TMPRSS6)
 *  3. Methylation Cycle (MTHFR C677T/A1298C + MTR + MTRR + COMT + BHMT + PEMT + CBS)
 *  4. Age-Related Macular Degeneration (CFH + ARMS2 + C3)
 *  5. Expanded Athletic, Tendon & Recovery (ACTN3 + ACE + PPARGC1A + COL5A1 + COL1A1 + GDF5 + AMPD1 + NOS3 + MCT1)
 *  6. Vitamin D Synthesis & Transport (GC/VDBP + CYP2R1 + DHCR7 + VDR)
 */

import { countAllele, extractGenome } from './dna-utils.mjs';

export const COMPOSITE_PANELS = [
  {
    id: 'histamine',
    title: 'Histamine Intolerance & Clearance',
    category: 'Nutrition & Immune',
    description: 'Combines extracellular gut diamine oxidase (AOC1/DAO) and intracellular histamine N-methyltransferase (HNMT) variants.',
    suggestedLabs: ['DAO Enzyme Activity (optional)', 'Symptom food diary (aged cheese, wine, fermented foods)'],
    blindSpots: 'Gut inflammation, alcohol, and DAO-blocking meds often affect histamine tolerance more strongly than genetics alone.',
    markers: [
      { rsid: 'rs10156191', gene: 'AOC1 (DAO)', ref: 'C', risk: 'T', weight: 2, label: 'Thr16Met — reduced DAO enzyme activity' },
      { rsid: 'rs1049793', gene: 'AOC1 (DAO)', ref: 'C', risk: 'G', weight: 1.5, label: 'His645Asp — lower serum DAO activity' },
      { rsid: 'rs2052129', gene: 'AOC1 (DAO)', ref: 'G', risk: 'T', weight: 1.5, label: 'Promoter variant — reduced DAO expression' },
      { rsid: 'rs11558538', gene: 'HNMT', ref: 'C', risk: 'T', weight: 2, label: 'Thr105Ile — reduced intracellular histamine breakdown' },
      { rsid: 'rs1050891', gene: 'HNMT (3′-UTR)', ref: 'A', risk: 'G', weight: 1.5, label: 'Altered HNMT mRNA stability & intracellular histamine clearance' },
      { rsid: 'rs1799836', gene: 'MAOB', ref: 'T', risk: 'C', weight: 1, label: 'Downstream N-methylhistamine clearance' },
    ],
    synthesize(hits, tested, total) {
      const score = hits.reduce((s, h) => s + h.dosage * h.weight, 0);
      const daoScore = hits.filter(h => h.gene.startsWith('AOC1')).reduce((s, h) => s + h.dosage * h.weight, 0);
      const hnmtScore = hits.filter(h => h.gene === 'HNMT').reduce((s, h) => s + h.dosage * h.weight, 0);
      if (score >= 5) {
        return {
          tier: 'Elevated Histamine Sensitivity Burden',
          severity: 'high',
          summary: `Multiple reduced-activity variants detected across ${daoScore > 0 && hnmtScore > 0 ? 'both gut DAO and intracellular HNMT' : daoScore > 0 ? 'gut DAO (AOC1)' : 'intracellular HNMT'}.`,
          actions: [
            'If experiencing flushing, headaches, congestion, or hives after aged/fermented foods or wine, trial a 2-week low-histamine diet.',
            'Support DAO cofactors: Vitamin B6 (P5P), Vitamin C, and adequate copper/zinc balance.',
            'Consider DAO enzyme before high-histamine meals if symptomatic.',
          ],
        };
      }
      if (score >= 2.5) {
        return {
          tier: 'Moderate Genetic Burden',
          severity: 'moderate',
          summary: 'Carrying 1–2 reduced-activity histamine clearance alleles. Often asymptomatic unless stacked with alcohol, stress, or gut irritation.',
          actions: ['Monitor tolerance to red wine, fermented foods, and leftovers.', 'Vitamin C and B6 support baseline histamine breakdown.'],
        };
      }
      return {
        tier: 'Typical Histamine Clearance',
        severity: 'normal',
        summary: `No major genetic impairment detected across ${tested}/${total} tested histamine clearance markers.`,
        actions: ['No genetic need for a histamine-restricted diet.'],
      };
    },
  },
  {
    id: 'iron_hfe',
    title: 'Iron Overload & Hemochromatosis (HFE + TMPRSS6)',
    category: 'Health & Labs',
    description: 'Synthesizes the three HFE iron-absorption variants (C282Y, H63D, S65C) alongside TMPRSS6 (which counters iron overload).',
    suggestedLabs: ['Ferritin', 'Transferrin Saturation (%)', 'Serum Iron & TIBC'],
    blindSpots: 'Penetrance of HFE variants varies widely (higher in men and post-menopausal women); ferritin & transferrin saturation confirm actual iron status.',
    markers: [
      { rsid: 'rs1800562', gene: 'HFE (C282Y)', ref: 'G', risk: 'A', weight: 4, label: 'Major hereditary hemochromatosis allele' },
      { rsid: 'rs1799945', gene: 'HFE (H63D)', ref: 'C', risk: 'G', weight: 1.5, label: 'Mild iron-elevation / compound-het allele' },
      { rsid: 'rs1800730', gene: 'HFE (S65C)', ref: 'A', risk: 'T', weight: 1, label: 'Mild iron-elevation variant' },
      { rsid: 'rs855791', gene: 'TMPRSS6 (A736V)', ref: 'G', risk: 'A', weight: -1, label: 'Lowers iron/ferritin (counterbalances HFE)' },
    ],
    synthesize(hits) {
      const c282y = hits.find(h => h.rsid === 'rs1800562')?.dosage || 0;
      const h63d = hits.find(h => h.rsid === 'rs1799945')?.dosage || 0;
      const s65c = hits.find(h => h.rsid === 'rs1800730')?.dosage || 0;
      const tmprss6 = hits.find(h => h.rsid === 'rs855791')?.dosage || 0;

      if (c282y === 2) {
        return {
          tier: 'C282Y Homozygous — High Hemochromatosis Risk',
          severity: 'high',
          summary: 'Two copies of HFE C282Y: highest genetic risk for progressive iron overload (hereditary hemochromatosis).',
          actions: [
            'Get fasting Transferrin Saturation and Ferritin checked promptly.',
            'Avoid iron supplements and high-dose Vitamin C with iron-rich meals unless instructed by a doctor.',
            'Periodic therapeutic phlebotomy / blood donation is highly effective if ferritin is elevated.',
          ],
        };
      }
      if (c282y === 1 && h63d >= 1) {
        return {
          tier: 'C282Y / H63D Compound Heterozygote — Elevated Risk',
          severity: 'moderate',
          summary: 'Carries both C282Y and H63D; mild-to-moderate iron overload risk, especially with alcohol or iron supplementation.',
          actions: ['Check Ferritin and Transferrin Saturation annually.', 'Avoid unnecessary supplemental iron.'],
        };
      }
      if (h63d === 2 || (c282y === 1) || (h63d === 1 && s65c === 1)) {
        return {
          tier: 'Carrier / Mild Iron-Accumulation Tendency',
          severity: 'low',
          summary: `HFE C282Y=${c282y}, H63D=${h63d}, S65C=${s65c}${tmprss6 > 0 ? ` (offset by ${tmprss6} TMPRSS6 iron-lowering allele${tmprss6 > 1 ? 's' : ''})` : ''}. Rarely causes clinical overload alone.`,
          actions: ['Include Ferritin in routine annual bloodwork; avoid routine iron pills unless deficient.'],
        };
      }
      return {
        tier: tmprss6 === 2 ? 'Lower Genetic Iron Set-Point (TMPRSS6)' : 'Normal HFE Iron Regulation',
        severity: 'normal',
        summary: tmprss6 === 2
          ? 'No HFE overload alleles; homozygous TMPRSS6 A736V is associated with slightly lower baseline ferritin/hemoglobin.'
          : 'No HFE iron-overload variants detected across tested markers.',
        actions: ['Standard ferritin monitoring during routine labs.'],
      };
    },
  },
  {
    id: 'methylation',
    title: 'One-Carbon Methylation Cycle',
    category: 'Nutrition & Detox',
    description: 'Integrates folate activation (MTHFR), B12 remethylation (MTR/MTRR), choline backup pathway (BHMT/PEMT), and methyl-donor demand (COMT).',
    suggestedLabs: ['Homocysteine', 'RBC Folate', 'Vitamin B12 / Methylmalonic Acid (MMA)'],
    blindSpots: 'Homocysteine blood level is the real functional readout of this entire cycle — always test before aggressively stacking methyl donors.',
    markers: [
      { rsid: 'rs1801133', gene: 'MTHFR C677T', ref: 'G', risk: 'A', weight: 3, label: 'Reduces enzyme ~35% (het) to ~70% (hom)' },
      { rsid: 'rs1801131', gene: 'MTHFR A1298C', ref: 'T', risk: 'G', weight: 1.5, label: 'Mild reduction; notable if compound het with C677T' },
      { rsid: 'rs1805087', gene: 'MTR (A2756G)', ref: 'A', risk: 'G', weight: 1, label: 'Methionine synthase — B12-dependent homocysteine recycling' },
      { rsid: 'rs1801394', gene: 'MTRR (A66G)', ref: 'A', risk: 'G', weight: 1.5, label: 'Regenerates methylcobalamin (B12) for MTR' },
      { rsid: 'rs12325817', gene: 'PEMT', ref: 'G', risk: 'C', weight: 1.5, label: 'Reduces endogenous choline synthesis' },
      { rsid: 'rs3733890', gene: 'BHMT', ref: 'G', risk: 'A', weight: 1, label: 'Betaine/choline homocysteine backup pathway' },
      { rsid: 'rs4680', gene: 'COMT (Val158Met)', ref: 'G', risk: 'A', weight: 1, label: 'Slow COMT (AA) can feel overstimulated by high-dose methyl donors' },
    ],
    synthesize(hits) {
      const c677t = hits.find(h => h.rsid === 'rs1801133')?.dosage || 0;
      const a1298c = hits.find(h => h.rsid === 'rs1801131')?.dosage || 0;
      const slowComt = (hits.find(h => h.rsid === 'rs4680')?.dosage || 0) === 2;
      const pemt = hits.find(h => h.rsid === 'rs12325817')?.dosage || 0;
      const mtrr = hits.find(h => h.rsid === 'rs1801394')?.dosage || 0;

      const burden = c677t * 3 + a1298c * 1.5 + mtrr * 1 + pemt * 1;
      const actions = [];
      if (c677t === 2 || (c677t === 1 && a1298c >= 1)) {
        actions.push('Test fasting Homocysteine; prioritize dietary folate (leafy greens, legumes) + Riboflavin (B2 — direct MTHFR cofactor).');
        actions.push(slowComt
          ? 'Because COMT is slow (Met/Met), introduce low-dose 5-MTHF or folinic acid gradually (high methyl doses can trigger anxiety/insomnia).'
          : 'If homocysteine is elevated, 400–800mcg 5-MTHF + methyl-B12 is typically well tolerated.');
      }
      if (pemt >= 1) actions.push('Prioritize dietary choline (eggs, liver, phosphatidylcholine) since PEMT synthesis is reduced.');
      if (mtrr >= 1) actions.push('Keep B12 status solid (serum B12 or MMA).');
      if (!actions.length) actions.push('Balanced dietary folate, B12, B2, and choline are sufficient.');

      if (burden >= 6) return { tier: 'High Methylation Support Priority', severity: 'high', summary: `Significant bottleneck across MTHFR (${c677t}×C677T, ${a1298c}×A1298C) and co-pathway genes.`, actions };
      if (burden >= 3) return { tier: 'Moderate Methylation Demand', severity: 'moderate', summary: `Mild-to-moderate reduced flux (C677T=${c677t}, A1298C=${a1298c}, MTRR=${mtrr}, PEMT=${pemt}).`, actions };
      return { tier: 'Efficient Methylation Profile', severity: 'normal', summary: 'No major bottlenecks across tested one-carbon cycle genes.', actions };
    },
  },
  {
    id: 'amd_eye',
    title: 'Age-Related Macular Degeneration (AMD)',
    category: 'Aging & Eye Health',
    description: 'CFH and ARMS2 account for over 50% of the heritable risk of age-related macular degeneration — one of the strongest multi-locus eye-health signals in genetics.',
    suggestedLabs: ['Dilated retinal exam / OCT scan after age 45–50'],
    blindSpots: 'Smoking multiplies CFH/ARMS2 AMD risk dramatically; lutein/zeaxanthin and UV protection are modifiable.',
    markers: [
      { rsid: 'rs1061170', gene: 'CFH (Y402H)', ref: 'T', risk: 'C', weight: 2.5, label: 'Complement factor H — ~2.5x (het) to ~6x (hom) AMD risk' },
      { rsid: 'rs10490924', gene: 'ARMS2 (A69S)', ref: 'G', risk: 'T', weight: 3.0, label: 'ARMS2/HTRA1 — ~2.7x (het) to ~7x (hom) AMD risk' },
      { rsid: 'rs2230199', gene: 'C3 (R102G)', ref: 'C', risk: 'G', weight: 1.5, label: 'Complement C3 — ~1.7x AMD risk' },
    ],
    synthesize(hits) {
      const score = hits.reduce((s, h) => s + h.dosage * h.weight, 0);
      if (score >= 5.5) {
        return {
          tier: 'Elevated Genetic AMD Risk',
          severity: 'high',
          summary: 'Multiple high-impact complement/ARMS2 risk alleles carried.',
          actions: [
            'Do not smoke (smoking compounds CFH/ARMS2 risk severely).',
            'Wear UV-blocking sunglasses outdoors; eat lutein & zeaxanthin-rich greens (spinach, kale, egg yolks) + omega-3 DHA.',
            'Schedule periodic dilated eye exams / OCT retinal imaging starting in your 40s–50s.',
          ],
        };
      }
      if (score >= 2.5) {
        return {
          tier: 'Moderately Increased AMD Risk',
          severity: 'moderate',
          summary: 'Carries at least one CFH or ARMS2 risk allele.',
          actions: ['Protect eyes from UV, prioritize leafy greens (lutein/zeaxanthin) and omega-3s, avoid smoking.'],
        };
      }
      return {
        tier: 'Average / Lower AMD Risk',
        severity: 'normal',
        summary: 'No major CFH/ARMS2 risk burden detected across tested markers.',
        actions: ['Standard eye care and UV protection.'],
      };
    },
  },
  {
    id: 'athletic_expanded',
    title: 'Athletic Fiber Type, Tendon Resilience & Recovery',
    category: 'Athletic & Performance',
    description: 'Expands beyond ACTN3 alone to evaluate power vs. endurance bias, mitochondrial biogenesis, tendon/ligament collagen risk, lactate clearance, and cramp susceptibility.',
    suggestedLabs: ['VO2 Max', 'Creatine Kinase (if chronic soreness)', 'Vitamin D & Iron/Ferritin'],
    blindSpots: 'Training consistency, progressive overload, sleep, and nutrition dwarf single-gene athletic effects; collagen/tendon markers are best used to guide warmups and load progression.',
    markers: [
      { rsid: 'rs1815739', gene: 'ACTN3', ref: 'T', risk: 'C', weight: 1, label: 'C=R577 (fast-twitch power/sprint); T=577X (endurance)' },
      { rsid: 'rs4343', gene: 'ACE (I/D proxy)', ref: 'A', risk: 'G', weight: 1, label: 'G tags D-allele (power/strength); A tags I-allele (endurance)' },
      { rsid: 'rs8192678', gene: 'PPARGC1A (PGC-1a)', ref: 'C', risk: 'T', weight: 1, label: 'Gly482Ser — mitochondrial biogenesis & aerobic trainability (C=higher baseline)' },
      { rsid: 'rs12722', gene: 'COL5A1', ref: 'C', risk: 'T', weight: 1, label: 'TT linked to stiffer tendons & higher Achilles/soft-tissue injury risk' },
      { rsid: 'rs1800012', gene: 'COL1A1', ref: 'C', risk: 'A', weight: 1, label: 'A allele (forward strand GRCh37) associated with lower ACL/cruciate ligament tear risk' },
      { rsid: 'rs143383', gene: 'GDF5', ref: 'G', risk: 'A', weight: 1, label: 'A allele associated with knee/hip joint wear & tendinopathy sensitivity' },
      { rsid: 'rs17602729', gene: 'AMPD1', ref: 'G', risk: 'A', weight: 1, label: 'Q12X — carriers may experience faster fatigue/cramping during intense bursts' },
      { rsid: 'rs1049434', gene: 'MCT1 (SLC16A1)', ref: 'A', risk: 'T', weight: 1, label: 'Lactate transport out of muscle (A=faster lactate clearance)' },
    ],
    synthesize(hits) {
      const actn3C = hits.find(h => h.rsid === 'rs1815739')?.dosage;
      const aceG = hits.find(h => h.rsid === 'rs4343')?.dosage;
      const col5T = hits.find(h => h.rsid === 'rs12722')?.dosage || 0;
      const gdf5A = hits.find(h => h.rsid === 'rs143383')?.dosage || 0;
      const ampd1A = hits.find(h => h.rsid === 'rs17602729')?.dosage || 0;

      const powerScore = (actn3C ?? 1) + (aceG ?? 1); // 0..4
      const profile = powerScore >= 3 ? 'Power / Strength-Biased' : powerScore <= 1 ? 'Endurance-Biased' : 'Hybrid Power / Endurance';
      const injuryFlag = col5T === 2 || gdf5A === 2;

      const actions = [];
      if (profile.startsWith('Power')) actions.push('Strong fast-twitch power bias: responds well to heavy strength/explosive training; don’t neglect Zone 2 aerobic base.');
      else if (profile.startsWith('Endurance')) actions.push('Endurance/aerobic bias: high fatigue resistance; prioritize progressive resistance training to maximize lean mass/power.');
      else actions.push('Balanced hybrid muscle profile: adapts well to both strength and endurance training.');

      if (injuryFlag) actions.push('Tendon/joint sensitivity alleles (COL5A1/GDF5) detected: prioritize eccentric tendon loading, thorough warmups, and gradual volume ramps.');
      if (ampd1A >= 1) actions.push('AMPD1 carrier: pace high-intensity intervals carefully, emphasize warmups, hydration, and creatine/electrolytes.');

      return {
        tier: `${profile}${injuryFlag ? ' · Tendon Care Flag' : ''}`,
        severity: injuryFlag ? 'moderate' : 'normal',
        summary: `ACTN3 power alleles: ${actn3C ?? '?'}/2 · ACE D-proxy: ${aceG ?? '?'}/2 · COL5A1 tendon risk alleles: ${col5T}/2 · GDF5 joint alleles: ${gdf5A}/2.`,
        actions,
      };
    },
  },
  {
    id: 'vitamin_d_pathway',
    title: 'Vitamin D Synthesis, Transport & Receptor',
    category: 'Nutrition & Hormones',
    description: 'Combines skin synthesis (DHCR7), liver 25-hydroxylation (CYP2R1), blood binding protein (GC/VDBP), and cellular receptor (VDR).',
    suggestedLabs: ['25-Hydroxy Vitamin D (25-OH-D)'],
    blindSpots: 'Latitude, sun exposure, body composition, and supplementation determine actual 25(OH)D levels; use labs to dial in dosing.',
    markers: [
      { rsid: 'rs2282679', gene: 'GC (VDBP)', ref: 'T', risk: 'G', weight: 2.5, label: 'Strongest GWAS locus for lower circulating 25(OH)D' },
      { rsid: 'rs10741657', gene: 'CYP2R1', ref: 'A', risk: 'G', weight: 1.5, label: 'Lower hepatic conversion of Vitamin D3 to 25(OH)D' },
      { rsid: 'rs12785878', gene: 'DHCR7/NADSYN1', ref: 'T', risk: 'G', weight: 1.5, label: 'Reduced dermal precursor availability for UV Vitamin D synthesis' },
      { rsid: 'rs2228570', gene: 'VDR (FokI)', ref: 'G', risk: 'A', weight: 1, label: 'Altered Vitamin D receptor transcriptional efficiency' },
    ],
    synthesize(hits) {
      const score = hits.reduce((s, h) => s + h.dosage * h.weight, 0);
      if (score >= 6) {
        return {
          tier: 'High Genetic Risk of Low Vitamin D',
          severity: 'high',
          summary: 'Stacked risk alleles across synthesis, activation, and transport make maintaining optimal 25(OH)D harder without targeted sun/D3.',
          actions: ['Check 25(OH)D blood level.', 'Many carriers need 2,000–5,000 IU/day D3 (with K2 + magnesium) to stay in the 40–60 ng/mL range — verify via labs.'],
        };
      }
      if (score >= 3) {
        return {
          tier: 'Moderate Low-Vitamin-D Tendency',
          severity: 'moderate',
          summary: 'Modest genetic drag on circulating Vitamin D levels, especially in winter.',
          actions: ['Check 25(OH)D annually (ideally late winter) and supplement D3 if <35–40 ng/mL.'],
        };
      }
      return {
        tier: 'Efficient Vitamin D Pathway',
        severity: 'normal',
        summary: 'Favorable genetic profile for maintaining circulating Vitamin D.',
        actions: ['Routine annual 25(OH)D check is still helpful for indoor lifestyles.'],
      };
    },
  },
];

export function analyzeCompositePanels(genomeInput) {
  const { snps } = extractGenome(genomeInput);
  return COMPOSITE_PANELS.map(panel => {
    const markerDetails = [];
    const hits = [];
    let tested = 0;

    for (const m of panel.markers) {
      const res = countAllele(snps[m.rsid], m.risk, m.ref);
      const isTested = res.dosage !== null;
      if (isTested) tested++;
      const entry = {
        rsid: m.rsid,
        gene: m.gene,
        label: m.label,
        ref: m.ref,
        risk: m.risk,
        weight: m.weight,
        genotype: res.genotype || '--',
        dosage: res.dosage ?? 0,
        tested: isTested,
        flipped: res.flipped,
      };
      markerDetails.push(entry);
      if (isTested) hits.push(entry);
    }

    const synthesis = tested > 0
      ? panel.synthesize(hits, tested, panel.markers.length)
      : { tier: 'Not Tested', severity: 'normal', summary: 'None of this panel’s markers were found in the file.', actions: [] };

    return {
      id: panel.id,
      title: panel.title,
      category: panel.category,
      description: panel.description,
      suggestedLabs: panel.suggestedLabs,
      blindSpots: panel.blindSpots,
      testedCount: tested,
      totalMarkers: panel.markers.length,
      coveragePct: Math.round((tested / panel.markers.length) * 100),
      ...synthesis,
      markers: markerDetails,
    };
  });
}
