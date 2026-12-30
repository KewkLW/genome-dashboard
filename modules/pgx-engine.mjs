/**
 * pgx-engine.mjs — Client-side CPIC Star-Allele Pharmacogenomics & Medication Lookup Engine.
 *
 * Inspired by ClinPGx (PharmGKB + CPIC + PharmCAT), OpenDNA, and ClawBio PharmGx Reporter:
 *  - Calls true multi-SNP CPIC star alleles & metabolizer phenotypes where chip data permits
 *  - Explicitly tracks per-gene panel coverage & chip blind spots (e.g. CYP2D6 CNVs / missing alleles)
 *  - Maps phenotypes to 40+ commonly prescribed medications with actionable CPIC guidance
 *  - 100% client-side, zero network calls, zero external dependencies
 */

import { countAllele, extractGenome } from './dna-utils.mjs';

/**
 * Gene panel definitions.
 * Alleles are defined on the GRCh37/GRCh38 PLUS strand (matching 23andMe/AncestryDNA/VCF)
 * with automatic strand-flip fallback for non-palindromic markers.
 */
export const PGX_GENES = [
  {
    gene: 'CYP2C19',
    name: 'Cytochrome P450 2C19',
    role: 'Metabolizes clopidogrel, SSRIs, PPIs, voriconazole, and tricyclic antidepressants.',
    blindSpots: 'Consumer chips typically test *2, *3, and *17, but may miss rare loss-of-function alleles (*4–*8, *35). A *1/*1 call means no tested variant was detected.',
    markers: [
      { rsid: 'rs4244285', allele: '*2', ref: 'G', alt: 'A', func: 'no_function', note: 'c.681G>A splicing defect' },
      { rsid: 'rs4986893', allele: '*3', ref: 'G', alt: 'A', func: 'no_function', note: 'c.636G>A premature stop (common in EAS)' },
      { rsid: 'rs28399504', allele: '*4', ref: 'A', alt: 'G', func: 'no_function', note: 'c.1A>G start-loss' },
      { rsid: 'rs12248560', allele: '*17', ref: 'C', alt: 'T', func: 'increased', note: 'c.-806C>T increased transcription' },
    ],
    callPhenotype(hits) {
      const alleles = [];
      for (const h of hits) {
        for (let i = 0; i < h.dosage; i++) alleles.push({ name: h.allele, func: h.func });
      }
      // Cap to diploid (prioritize no_function if cis/phase collision occurs, e.g. *4B = *4+*17)
      alleles.sort((a, b) => (a.func === 'no_function' ? 0 : 1) - (b.func === 'no_function' ? 0 : 1));
      const picked = alleles.slice(0, 2);
      while (picked.length < 2) picked.push({ name: '*1', func: 'normal' });
      picked.sort((a, b) => a.name.localeCompare(b.name, undefined, { numeric: true }));

      const diplotype = `${picked[0].name}/${picked[1].name}`;
      const noFunc = picked.filter(a => a.func === 'no_function').length;
      const inc = picked.filter(a => a.func === 'increased').length;

      if (noFunc === 2) return { diplotype, phenotype: 'Poor Metabolizer', code: 'PM', severity: 'high' };
      if (noFunc === 1 && inc === 1) return { diplotype, phenotype: 'Likely Intermediate Metabolizer', code: 'IM', severity: 'moderate' };
      if (noFunc === 1) return { diplotype, phenotype: 'Intermediate Metabolizer', code: 'IM', severity: 'moderate' };
      if (inc === 2) return { diplotype, phenotype: 'Ultrarapid Metabolizer', code: 'UM', severity: 'moderate' };
      if (inc === 1) return { diplotype, phenotype: 'Rapid Metabolizer', code: 'RM', severity: 'low' };
      return { diplotype, phenotype: 'Normal Metabolizer', code: 'NM', severity: 'normal' };
    },
  },
  {
    gene: 'CYP2C9',
    name: 'Cytochrome P450 2C9',
    role: 'Primary clearance enzyme for warfarin, NSAIDs (ibuprofen, celecoxib, meloxicam), phenytoin, and fluvastatin.',
    blindSpots: 'Chips cover *2 and *3 well (European/Asian) but often omit *5, *6, *8, *11 (important in African ancestry).',
    markers: [
      { rsid: 'rs1799853', allele: '*2', ref: 'C', alt: 'T', func: 'decreased', activity: 0.5, note: 'R144C decreased activity' },
      { rsid: 'rs1057910', allele: '*3', ref: 'A', alt: 'C', func: 'no_function', activity: 0.0, note: 'I359L minimal activity' },
      { rsid: 'rs28371686', allele: '*5', ref: 'C', alt: 'G', func: 'decreased', activity: 0.5, note: 'D360E' },
      { rsid: 'rs7900194', allele: '*8', ref: 'G', alt: 'A', func: 'decreased', activity: 0.5, note: 'R150H' },
      { rsid: 'rs28371685', allele: '*11', ref: 'C', alt: 'T', func: 'decreased', activity: 0.5, note: 'R335W' },
    ],
    callPhenotype(hits) {
      const alleles = [];
      for (const h of hits) {
        for (let i = 0; i < h.dosage; i++) alleles.push({ name: h.allele, activity: h.activity });
      }
      alleles.sort((a, b) => a.activity - b.activity);
      const picked = alleles.slice(0, 2);
      while (picked.length < 2) picked.push({ name: '*1', activity: 1.0 });
      picked.sort((a, b) => a.name.localeCompare(b.name, undefined, { numeric: true }));

      const score = picked[0].activity + picked[1].activity;
      const diplotype = `${picked[0].name}/${picked[1].name}`;
      if (score <= 0.5) return { diplotype, phenotype: `Poor Metabolizer (AS ${score})`, code: 'PM', severity: 'high', activityScore: score };
      if (score <= 1.5) return { diplotype, phenotype: `Intermediate Metabolizer (AS ${score})`, code: 'IM', severity: 'moderate', activityScore: score };
      return { diplotype, phenotype: `Normal Metabolizer (AS ${score})`, code: 'NM', severity: 'normal', activityScore: score };
    },
  },
  {
    gene: 'SLCO1B1',
    name: 'Organic Anion Transporting Polypeptide 1B1 (OATP1B1)',
    role: 'Hepatic uptake transporter for statins; reduced function raises blood/muscle statin levels and myopathy risk.',
    blindSpots: 'rs4149056 (c.521T>C) tags the key decreased-function *5/*15/*46 haplotypes covered by CPIC 2022 statin guidelines.',
    markers: [
      { rsid: 'rs4149056', allele: '*5/*15', ref: 'T', alt: 'C', func: 'decreased', note: 'V174A reduced hepatic statin uptake' },
    ],
    callPhenotype(hits) {
      const h = hits.find(x => x.rsid === 'rs4149056');
      const d = h ? h.dosage : 0;
      if (d === 2) return { diplotype: '521CC (Poor Function)', phenotype: 'Poor Function', code: 'PF', severity: 'high' };
      if (d === 1) return { diplotype: '521TC (Decreased Function)', phenotype: 'Decreased Function', code: 'DF', severity: 'moderate' };
      return { diplotype: '521TT (Normal Function)', phenotype: 'Normal Function', code: 'NF', severity: 'normal' };
    },
  },
  {
    gene: 'ABCG2',
    name: 'ATP-Binding Cassette G2 (BCRP)',
    role: 'Efflux transporter affecting rosuvastatin plasma levels and allopurinol response in gout.',
    blindSpots: 'rs2231142 (Q141K) is the primary CPIC-evaluated ABCG2 variant.',
    markers: [
      { rsid: 'rs2231142', allele: 'c.421C>A', ref: 'G', alt: 'T', func: 'decreased', note: 'Q141K reduced efflux (plus strand G>T)' },
    ],
    callPhenotype(hits) {
      const h = hits.find(x => x.rsid === 'rs2231142');
      const d = h ? h.dosage : 0;
      if (d === 2) return { diplotype: 'Q141K/Q141K', phenotype: 'Poor Function', code: 'PF', severity: 'high' };
      if (d === 1) return { diplotype: 'Normal/Q141K', phenotype: 'Decreased Function', code: 'DF', severity: 'moderate' };
      return { diplotype: 'Normal/Normal', phenotype: 'Normal Function', code: 'NF', severity: 'normal' };
    },
  },
  {
    gene: 'VKORC1',
    name: 'Vitamin K Epoxide Reductase Complex 1',
    role: 'Direct molecular target of warfarin; promoter variant sets baseline dose requirement.',
    blindSpots: 'rs9923231 (-1639G>A, plus strand C>T) captures the main warfarin sensitivity effect across populations.',
    markers: [
      { rsid: 'rs9923231', allele: '-1639A', ref: 'C', alt: 'T', func: 'sensitive', note: 'Reduced VKORC1 expression (plus strand C>T)' },
    ],
    callPhenotype(hits) {
      const h = hits.find(x => x.rsid === 'rs9923231');
      const d = h ? h.dosage : 0;
      if (d === 2) return { diplotype: '-1639AA (High Sensitivity)', phenotype: 'High Warfarin Sensitivity', code: 'HIGH_SENS', severity: 'high' };
      if (d === 1) return { diplotype: '-1639GA (Moderate Sensitivity)', phenotype: 'Moderate Warfarin Sensitivity', code: 'MOD_SENS', severity: 'moderate' };
      return { diplotype: '-1639GG (Normal Sensitivity)', phenotype: 'Normal Warfarin Sensitivity', code: 'NORM_SENS', severity: 'normal' };
    },
  },
  {
    gene: 'CYP2D6',
    name: 'Cytochrome P450 2D6',
    role: 'Metabolizes ~20–25% of prescribed drugs: codeine, tramadol, tamoxifen, SSRIs, TCAs, beta-blockers, ondansetron.',
    blindSpots: 'CRITICAL CHIP LIMITATION: Genotyping arrays CANNOT detect *5 whole-gene deletions, hybrid rearrangements, or *1xN/*2xN gene duplications (Ultrarapid Metabolizer). Clinical PGx testing is required for definitive CYP2D6 calls.',
    markers: [
      { rsid: 'rs3892097', allele: '*4', ref: 'C', alt: 'T', func: 'no_function', activity: 0.0, note: '1846G>A splicing defect (plus strand C>T)' },
      { rsid: 'rs1065852', allele: '*10', ref: 'G', alt: 'A', func: 'decreased', activity: 0.25, note: '100C>T (plus strand G>A; also linked with *4)' },
      { rsid: 'rs28371725', allele: '*41', ref: 'C', alt: 'T', func: 'decreased', activity: 0.5, note: '2988G>A splicing defect (plus strand C>T)' },
      { rsid: 'rs16947', allele: '*2', ref: 'G', alt: 'A', func: 'normal', activity: 1.0, note: 'R296C backbone marker (normal function)' },
      { rsid: 'rs28371706', allele: '*17', ref: 'G', alt: 'A', func: 'decreased', activity: 0.5, note: 'T107I (common in AFR)' },
    ],
    callPhenotype(hits) {
      // Note: *4 carries rs1065852 (100C>T) in cis; subtract *4 dosage from *10 to avoid double-counting!
      const star4 = hits.find(x => x.allele === '*4')?.dosage || 0;
      const rawStar10 = hits.find(x => x.allele === '*10')?.dosage || 0;
      const star10 = Math.max(0, rawStar10 - star4);
      const star41 = hits.find(x => x.allele === '*41')?.dosage || 0;
      const star17 = hits.find(x => x.allele === '*17')?.dosage || 0;

      const alleles = [];
      for (let i = 0; i < star4; i++) alleles.push({ name: '*4', activity: 0 });
      for (let i = 0; i < star10; i++) alleles.push({ name: '*10', activity: 0.25 });
      for (let i = 0; i < star41; i++) alleles.push({ name: '*41', activity: 0.5 });
      for (let i = 0; i < star17; i++) alleles.push({ name: '*17', activity: 0.5 });
      alleles.sort((a, b) => a.activity - b.activity);
      const picked = alleles.slice(0, 2);
      while (picked.length < 2) picked.push({ name: '*1', activity: 1.0 });
      picked.sort((a, b) => a.name.localeCompare(b.name, undefined, { numeric: true }));

      const score = picked[0].activity + picked[1].activity;
      const diplotype = `${picked[0].name}/${picked[1].name} (array-limited)`;
      if (score === 0) return { diplotype, phenotype: `Poor Metabolizer* (AS ${score}; confirm clinically)`, code: 'PM', severity: 'high', activityScore: score };
      if (score < 1.25) return { diplotype, phenotype: `Reduced Activity Variant Detected* (AS ${score}; CNVs not tested)`, code: 'IM', severity: 'moderate', activityScore: score };
      return { diplotype: 'Indeterminate on Chip', phenotype: 'Cannot Determine on Chip (No Tested LOF Variants; CNVs/Deletions Not Tested)', code: 'INDET', severity: 'normal', activityScore: null };
    },
  },
  {
    gene: 'CYP3A5',
    name: 'Cytochrome P450 3A5',
    role: 'Key determinant of tacrolimus clearance in transplant medicine.',
    blindSpots: 'rs776746 (*3) accounts for the majority of non-expressor phenotypes; *6/*7 are additional loss-of-function alleles common in African ancestry.',
    markers: [
      { rsid: 'rs776746', allele: '*3', ref: 'T', alt: 'C', func: 'no_function', note: '6986A>G splicing defect (plus strand T>C; C=*3 non-expressor)' },
      { rsid: 'rs10264272', allele: '*6', ref: 'C', alt: 'T', func: 'no_function', note: '14690G>A (plus strand C>T)' },
    ],
    callPhenotype(hits) {
      const star3 = hits.find(x => x.allele === '*3')?.dosage || 0;
      const star6 = hits.find(x => x.allele === '*6')?.dosage || 0;
      const lof = Math.min(2, star3 + star6);
      if (lof === 2) return { diplotype: '*3/*3', phenotype: 'Poor Metabolizer (Non-expressor — typical)', code: 'PM', severity: 'normal' };
      if (lof === 1) return { diplotype: '*1/*3', phenotype: 'Intermediate Metabolizer (Expressor)', code: 'IM', severity: 'moderate' };
      return { diplotype: '*1/*1', phenotype: 'Normal Metabolizer (Extensive Expressor)', code: 'NM', severity: 'moderate' };
    },
  },
  {
    gene: 'CYP2B6',
    name: 'Cytochrome P450 2B6',
    role: 'Metabolizes efavirenz, bupropion, sertraline (secondary), and methadone.',
    blindSpots: 'rs3745274 tags *6/*9 decreased function; *18 (rs28399499) is important in African ancestry.',
    markers: [
      { rsid: 'rs3745274', allele: '*6/*9', ref: 'G', alt: 'T', func: 'decreased', note: '516G>T reduced expression' },
      { rsid: 'rs28399499', allele: '*18', ref: 'T', alt: 'C', func: 'no_function', note: '983T>C no function' },
    ],
    callPhenotype(hits) {
      const d6 = hits.find(x => x.allele === '*6/*9')?.dosage || 0;
      const d18 = hits.find(x => x.allele === '*18')?.dosage || 0;
      const total = Math.min(2, d6 + d18);
      if (total === 2) return { diplotype: '*6/*6', phenotype: 'Poor Metabolizer', code: 'PM', severity: 'high' };
      if (total === 1) return { diplotype: '*1/*6', phenotype: 'Intermediate Metabolizer', code: 'IM', severity: 'moderate' };
      return { diplotype: '*1/*1', phenotype: 'Normal Metabolizer', code: 'NM', severity: 'normal' };
    },
  },
  {
    gene: 'DPYD',
    name: 'Dihydropyrimidine Dehydrogenase',
    role: 'Rate-limiting breakdown enzyme for fluoropyrimidine chemotherapy (5-FU, capecitabine). Deficiency causes severe/fatal toxicity.',
    blindSpots: 'Consumer chips may omit one or more of the 4 CPIC DPYD variants; always confirm clinically prior to 5-FU/capecitabine.',
    markers: [
      { rsid: 'rs3918290', allele: '*2A', ref: 'C', alt: 'T', func: 'no_function', activity: 0.0, note: 'c.1905+1G>A (plus strand C>T)' },
      { rsid: 'rs55886062', allele: '*13', ref: 'A', alt: 'C', func: 'no_function', activity: 0.0, note: 'c.1679T>G (plus strand A>C)' },
      { rsid: 'rs67376798', allele: 'c.2846A>T', ref: 'T', alt: 'A', func: 'decreased', activity: 0.5, note: 'D949V (palindromic — check strand carefully)' },
      { rsid: 'rs56038477', allele: 'HapB3', ref: 'C', alt: 'T', func: 'decreased', activity: 0.5, note: 'c.1236G>A HapB3 tag (plus strand C>T)' },
    ],
    callPhenotype(hits, allMarkers = []) {
      let penalty = 0;
      const found = [];
      for (const h of hits) {
        for (let i = 0; i < h.dosage; i++) {
          penalty += (1.0 - h.activity);
          found.push(h.allele);
        }
      }
      const palMarker = allMarkers.find(m => m.rsid === 'rs67376798' && m.tested && m.ambiguous);
      const strandWarning = palMarker
        ? `Palindromic A/T marker rs67376798 (c.2846A>T, genotype ${palMarker.genotype}) cannot be auto strand-corrected. Confirm strand & clinical DPYD genotyping prior to fluoropyrimidine therapy.`
        : null;
      const score = Math.max(0, 2.0 - penalty);
      const diplotype = found.length ? found.slice(0, 2).join('/') : 'No Tested Variant Detected';
      if (score <= 0.5) return { diplotype, phenotype: `Poor Metabolizer (AS ${score}) — CRITICAL`, code: 'PM', severity: 'high', activityScore: score, ambiguous: Boolean(palMarker), strandWarning };
      if (score < 2.0) return { diplotype, phenotype: `Intermediate Metabolizer (AS ${score})`, code: 'IM', severity: 'high', activityScore: score, ambiguous: Boolean(palMarker), strandWarning };
      return {
        diplotype,
        phenotype: palMarker ? 'No Tested Variant Detected (Verify Palindromic rs67376798 Strand)' : 'No Tested Variant Detected (AS 2.0* — untested variants not ruled out)',
        code: 'NM',
        severity: palMarker ? 'low' : 'normal',
        activityScore: 2.0,
        ambiguous: Boolean(palMarker),
        strandWarning,
      };
    },
  },
  {
    gene: 'TPMT',
    name: 'Thiopurine S-Methyltransferase',
    role: 'Inactivates thiopurine immunosuppressants (azathioprine, 6-mercaptopurine, thioguanine).',
    blindSpots: 'Covers *2, *3A/*3B/*3C which represent >90% of TPMT deficiency alleles.',
    markers: [
      { rsid: 'rs1800460', allele: '*3B', ref: 'C', alt: 'T', func: 'no_function', note: 'A154T (plus strand C>T)' },
      { rsid: 'rs1142345', allele: '*3C', ref: 'T', alt: 'C', func: 'no_function', note: 'Y240C (plus strand T>C)' },
      { rsid: 'rs1800462', allele: '*2', ref: 'C', alt: 'G', func: 'no_function', note: 'A80P (palindromic)' },
    ],
    callPhenotype(hits) {
      const b = hits.find(x => x.allele === '*3B')?.dosage || 0;
      const c = hits.find(x => x.allele === '*3C')?.dosage || 0;
      const s2 = hits.find(x => x.allele === '*2')?.dosage || 0;
      // *3A = *3B + *3C in cis!
      const star3A = Math.min(b, c);
      const lof = Math.min(2, star3A + (b - star3A) + (c - star3A) + s2);
      if (lof === 2) return { diplotype: 'Two No-Function Alleles', phenotype: 'Poor Metabolizer', code: 'PM', severity: 'high' };
      if (lof === 1) return { diplotype: star3A ? '*1/*3A' : '*1/variant', phenotype: 'Intermediate Metabolizer', code: 'IM', severity: 'moderate' };
      return { diplotype: '*1/*1', phenotype: 'Normal Metabolizer', code: 'NM', severity: 'normal' };
    },
  },
  {
    gene: 'NUDT15',
    name: 'Nudix Hydrolase 15',
    role: 'Protects against thiopurine-induced myelosuppression (especially important in East Asian & Hispanic/Indigenous ancestries).',
    blindSpots: 'rs116855232 (*3) is the primary CPIC loss-of-function allele.',
    markers: [
      { rsid: 'rs116855232', allele: '*3', ref: 'C', alt: 'T', func: 'no_function', note: 'R139C' },
    ],
    callPhenotype(hits) {
      const d = hits.find(x => x.allele === '*3')?.dosage || 0;
      if (d === 2) return { diplotype: '*3/*3', phenotype: 'Poor Metabolizer', code: 'PM', severity: 'high' };
      if (d === 1) return { diplotype: '*1/*3', phenotype: 'Intermediate Metabolizer', code: 'IM', severity: 'moderate' };
      return { diplotype: '*1/*1', phenotype: 'Normal Metabolizer', code: 'NM', severity: 'normal' };
    },
  },
  {
    gene: 'UGT1A1',
    name: 'UDP-Glucuronosyltransferase 1A1',
    role: 'Glucuronidates bilirubin (Gilbert syndrome) and active irinotecan metabolite SN-38; affects atazanavir jaundice.',
    blindSpots: 'rs887829 (*80) is in near-complete LD with the *28 TA-repeat promoter allele across most populations; rs4148323 (*6) covers East Asian deficiency.',
    markers: [
      { rsid: 'rs887829', allele: '*28/*80', ref: 'C', alt: 'T', func: 'decreased', note: 'Tag for *28 promoter repeat' },
      { rsid: 'rs4148323', allele: '*6', ref: 'G', alt: 'A', func: 'decreased', note: 'G71R (common in EAS)' },
    ],
    callPhenotype(hits) {
      const d = Math.min(2, hits.reduce((s, h) => s + h.dosage, 0));
      if (d === 2) return { diplotype: '*28/*28 (or *6/*6)', phenotype: 'Poor Metabolizer (Gilbert Pattern)', code: 'PM', severity: 'high' };
      if (d === 1) return { diplotype: '*1/*28 (or *1/*6)', phenotype: 'Intermediate Metabolizer', code: 'IM', severity: 'low' };
      return { diplotype: '*1/*1', phenotype: 'Normal Metabolizer', code: 'NM', severity: 'normal' };
    },
  },
  {
    gene: 'CYP1A2',
    name: 'Cytochrome P450 1A2',
    role: 'Involved in clearance of caffeine, melatonin, theophylline, and clozapine.',
    blindSpots: 'rs762551 (*1F) reflects enzyme inducibility (most strongly observed in smokers). Evidence linking AC/CC to slower caffeine clearance or cardiovascular risk in non-smokers is mixed/contested.',
    markers: [
      { rsid: 'rs762551', allele: '*1F', ref: 'C', alt: 'A', func: 'inducible', note: 'AA = higher inducibility (especially in smokers); AC/CC = non-inducible baseline' },
    ],
    callPhenotype(hits) {
      const h = hits.find(x => x.rsid === 'rs762551');
      if (!h) return { diplotype: 'Unknown', phenotype: 'Not Tested', code: 'UNK', severity: 'normal' };
      if (h.dosage === 2) return { diplotype: '*1F/*1F (AA)', phenotype: 'Inducible (*1F/*1F — mainly in smokers)', code: 'RM', severity: 'normal' };
      if (h.dosage === 1) return { diplotype: '*1A/*1F (AC)', phenotype: 'Non-Inducible Baseline (AC)', code: 'IM', severity: 'normal' };
      return { diplotype: '*1A/*1A (CC)', phenotype: 'Non-Inducible Baseline (CC)', code: 'PM', severity: 'normal' };
    },
  },
  {
    gene: 'NAT2',
    name: 'N-Acetyltransferase 2',
    role: 'Acetylates isoniazid, hydralazine, sulfamethoxazole, procainamide, and heterocyclic amines.',
    blindSpots: 'rs1495741 is a validated single-SNP European/Asian tag for acetylator phenotype alongside rs1801280 (*5) and rs1799930 (*6).',
    markers: [
      { rsid: 'rs1495741', allele: 'rapid-tag', ref: 'A', alt: 'G', func: 'rapid_tag', note: 'GG=Rapid, AG=Intermediate, AA=Slow' },
      { rsid: 'rs1801280', allele: '*5', ref: 'T', alt: 'C', func: 'slow', note: 'I114T slow allele' },
      { rsid: 'rs1799930', allele: '*6', ref: 'G', alt: 'A', func: 'slow', note: 'R197Q slow allele' },
      { rsid: 'rs1799931', allele: '*7', ref: 'G', alt: 'A', func: 'slow', note: 'G286E slow allele' },
    ],
    callPhenotype(hits) {
      const tag = hits.find(x => x.rsid === 'rs1495741');
      if (tag && tag.tested) {
        if (tag.dosage === 2) return { diplotype: 'Rapid/Rapid (tag GG)', phenotype: 'Rapid Acetylator', code: 'RM', severity: 'normal' };
        if (tag.dosage === 1) return { diplotype: 'Rapid/Slow (tag AG)', phenotype: 'Intermediate Acetylator', code: 'IM', severity: 'normal' };
        return { diplotype: 'Slow/Slow (tag AA)', phenotype: 'Slow Acetylator', code: 'PM', severity: 'moderate' };
      }
      const slowCount = Math.min(2, hits.filter(x => x.func === 'slow').reduce((s, h) => s + h.dosage, 0));
      if (slowCount === 2) return { diplotype: 'Slow/Slow', phenotype: 'Slow Acetylator', code: 'PM', severity: 'moderate' };
      if (slowCount === 1) return { diplotype: 'Rapid/Slow', phenotype: 'Intermediate Acetylator', code: 'IM', severity: 'normal' };
      return { diplotype: 'Rapid/Rapid', phenotype: 'Rapid Acetylator', code: 'RM', severity: 'normal' };
    },
  },
  {
    gene: 'HLA-B*57:01',
    name: 'HLA-B*57:01 Proxy (HCP5)',
    role: 'Screens for severe abacavir hypersensitivity reaction (CPIC Level A).',
    blindSpots: 'rs2395029 (G allele) is a strong proxy in European ancestry (~99% NPV) but weaker in African ancestry; clinical HLA typing is gold standard.',
    markers: [
      { rsid: 'rs2395029', allele: '*57:01-proxy', ref: 'T', alt: 'G', func: 'risk', note: 'HCP5 proxy for HLA-B*57:01' },
    ],
    callPhenotype(hits) {
      const d = hits.find(x => x.rsid === 'rs2395029')?.dosage || 0;
      if (d >= 1) return { diplotype: d === 2 ? 'GG (Positive)' : 'TG (Positive)', phenotype: 'Proxy Positive — Hypersensitivity Risk', code: 'POS', severity: 'high' };
      return { diplotype: 'TT (Negative)', phenotype: 'Proxy Negative', code: 'NEG', severity: 'normal' };
    },
  },
];

/**
 * Curated CPIC-aligned Medication Database (35+ widely used drugs).
 * `evaluate(geneMap)` returns `{ status: 'standard'|'caution'|'adjust'|'avoid', headline, guidance, genesUsed }`.
 */
export const MEDICATION_DB = [
  {
    name: 'Clopidogrel (Plavix)',
    drugClass: 'Antiplatelet',
    genes: ['CYP2C19'],
    cpicLevel: 'A',
    evaluate: g => {
      const c = g.CYP2C19?.code;
      if (c === 'PM') return { status: 'avoid', headline: 'Discuss Alternative Antiplatelet Immediately', guidance: 'CYP2C19 poor metabolizers have severely reduced clopidogrel activation. CPIC recommends an alternative antiplatelet (prasugrel or ticagrelor) when not contraindicated. Do NOT stop taking clopidogrel without talking to your doctor.' };
      if (c === 'IM') return { status: 'adjust', headline: 'Consider Alternative Antiplatelet (Discuss with Doctor)', guidance: 'CYP2C19 intermediate metabolizers have reduced active metabolite formation. CPIC recommends prasugrel or ticagrelor for ACS/PCI patients when not contraindicated. Do NOT stop or change clopidogrel without talking to your prescribing physician.' };
      return { status: 'standard', headline: 'Standard Dosing Expected', guidance: 'Normal or rapid CYP2C19 bioactivation of clopidogrel expected.' };
    },
  },
  {
    name: 'Simvastatin (Zocor)',
    drugClass: 'Statin / Lipid-Lowering',
    genes: ['SLCO1B1'],
    cpicLevel: 'A',
    evaluate: g => {
      const c = g.SLCO1B1?.code;
      if (c === 'PF') return { status: 'avoid', headline: 'Avoid Simvastatin — High Myopathy Risk', guidance: 'SLCO1B1 521CC carries ~17x simvastatin myopathy risk. CPIC recommends an alternative statin (rosuvastatin, pravastatin, or fluvastatin).' };
      if (c === 'DF') return { status: 'avoid', headline: 'Avoid or Cap at <=20mg / Switch Statin', guidance: 'SLCO1B1 521TC raises simvastatin exposure ~2.2x (4.5x myopathy risk at high doses). CPIC recommends an alternative statin or low dose.' };
      return { status: 'standard', headline: 'Standard Statin Dosing', guidance: 'Normal SLCO1B1 hepatic uptake; standard simvastatin dosing applies.' };
    },
  },
  {
    name: 'Atorvastatin (Lipitor)',
    drugClass: 'Statin / Lipid-Lowering',
    genes: ['SLCO1B1'],
    cpicLevel: 'A',
    evaluate: g => {
      const c = g.SLCO1B1?.code;
      if (c === 'PF') return { status: 'adjust', headline: 'Use <=20mg or Alternative Statin', guidance: 'SLCO1B1 poor function increases atorvastatin plasma levels. CPIC recommends <=20mg starting dose or switching to rosuvastatin/pravastatin.' };
      if (c === 'DF') return { status: 'caution', headline: 'Monitor Muscle Symptoms at High Doses (>40mg)', guidance: 'Moderately increased exposure; standard doses up to 40mg are generally tolerated, consider alternative if >40mg needed.' };
      return { status: 'standard', headline: 'Standard Dosing Expected', guidance: 'Normal SLCO1B1 transporter function.' };
    },
  },
  {
    name: 'Rosuvastatin (Crestor)',
    drugClass: 'Statin / Lipid-Lowering',
    genes: ['SLCO1B1', 'ABCG2'],
    cpicLevel: 'A',
    evaluate: g => {
      const s = g.SLCO1B1?.code, a = g.ABCG2?.code;
      if (a === 'PF' || (s === 'PF' && a === 'DF')) return { status: 'adjust', headline: 'Start Low (<=10–20mg) — Elevated Exposure', guidance: 'ABCG2 poor function (or combined SLCO1B1+ABCG2) roughly doubles rosuvastatin plasma levels. CPIC recommends starting <=10–20mg and monitoring.' };
      if (s === 'PF' || a === 'DF') return { status: 'caution', headline: 'Prefer <=20mg Starting Dose', guidance: 'Mild-to-moderate exposure increase; rosuvastatin remains better tolerated than simvastatin, cap initial dose at 20mg.' };
      return { status: 'standard', headline: 'Standard Dosing Expected', guidance: 'Normal SLCO1B1 and ABCG2 rosuvastatin transport.' };
    },
  },
  {
    name: 'Warfarin (Coumadin)',
    drugClass: 'Anticoagulant',
    genes: ['VKORC1', 'CYP2C9'],
    cpicLevel: 'A',
    evaluate: g => {
      const v = g.VKORC1?.code, c = g.CYP2C9?.code;
      if (v === 'HIGH_SENS' || c === 'PM' || (v === 'MOD_SENS' && c === 'IM')) {
        return { status: 'adjust', headline: 'Substantially Lower Dose Likely Needed', guidance: `Combined VKORC1 (${g.VKORC1?.phenotype || '?'}) + CYP2C9 (${g.CYP2C9?.phenotype || '?'}) indicates elevated bleeding sensitivity. Use a CPIC/IWPC pharmacogenetic dosing algorithm and close INR monitoring.` };
      }
      if (v === 'MOD_SENS' || c === 'IM') {
        return { status: 'caution', headline: 'Moderately Reduced Dose Requirement', guidance: 'Carrying one sensitive VKORC1 or decreased CYP2C9 allele typically lowers maintenance warfarin dose by ~15–30%.' };
      }
      return { status: 'standard', headline: 'Standard Initial Dosing Algorithm', guidance: 'Typical VKORC1 and CYP2C9 sensitivity profile.' };
    },
  },
  {
    name: 'Escitalopram / Citalopram (Lexapro / Celexa)',
    drugClass: 'SSRI Antidepressant',
    genes: ['CYP2C19'],
    cpicLevel: 'A',
    evaluate: g => {
      const c = g.CYP2C19?.code;
      if (c === 'PM') return { status: 'adjust', headline: '50% Dose Reduction or Alternative SSRI', guidance: 'CYP2C19 poor metabolizers accumulate higher plasma drug levels, increasing QT-prolongation and side-effect risk. CPIC recommends alternative non-CYP2C19 SSRI or 50% dose reduction.' };
      if (c === 'UM') return { status: 'avoid', headline: 'Risk of Treatment Failure — Consider Alternative', guidance: 'CYP2C19 ultrarapid metabolizers clear escitalopram/citalopram too quickly, reducing efficacy. CPIC recommends an alternative antidepressant not primarily metabolized by CYP2C19.' };
      if (c === 'RM') return { status: 'caution', headline: 'Monitor Efficacy — Faster Clearance', guidance: 'Rapid CYP2C19 clearance may lower steady-state exposure; if inadequate response, consider an alternative SSRI.' };
      if (c === 'IM') return { status: 'caution', headline: 'Standard Start, Slower Titration', guidance: 'Slightly higher plasma concentrations; consider slower titration and lower ceiling dose.' };
      return { status: 'standard', headline: 'Standard Dosing Expected', guidance: 'Normal CYP2C19 metabolism.' };
    },
  },
  {
    name: 'Sertraline (Zoloft)',
    drugClass: 'SSRI Antidepressant',
    genes: ['CYP2C19', 'CYP2B6'],
    cpicLevel: 'A',
    evaluate: g => {
      const c19 = g.CYP2C19?.code, c2b6 = g.CYP2B6?.code;
      if (c19 === 'PM' || c2b6 === 'PM') return { status: 'adjust', headline: 'Lower Starting Dose / Slower Titration', guidance: 'Reduced CYP2C19 or CYP2B6 clearance increases sertraline exposure and GI/CNS side-effect risk. CPIC recommends lower starting dose or alternative SSRI.' };
      if (c19 === 'UM') return { status: 'caution', headline: 'Monitor for Reduced Efficacy', guidance: 'Faster clearance; if response is inadequate at standard dose, consider an alternative.' };
      return { status: 'standard', headline: 'Standard Dosing Expected', guidance: 'Normal sertraline clearance expected.' };
    },
  },
  {
    name: 'Omeprazole / Pantoprazole / Lansoprazole',
    drugClass: 'Proton Pump Inhibitor (PPI)',
    genes: ['CYP2C19'],
    cpicLevel: 'A',
    evaluate: g => {
      const c = g.CYP2C19?.code;
      if (c === 'UM' || c === 'RM') return { status: 'adjust', headline: 'Increased Dose Often Needed (50–100%)', guidance: 'Rapid/Ultrarapid CYP2C19 metabolizers clear first-generation PPIs fast, risking persistent reflux or H. pylori failure. CPIC recommends increasing dose or using rabeprazole (less CYP2C19-dependent).' };
      if (c === 'PM' || c === 'IM') return { status: 'caution', headline: 'Higher Drug Exposure — Consider 50% Maintenance Cut', guidance: 'Slower clearance boosts acid suppression; for chronic therapy (>12 weeks), CPIC suggests considering a 50% dose reduction once symptoms are controlled.' };
      return { status: 'standard', headline: 'Standard Dosing Expected', guidance: 'Normal CYP2C19 PPI metabolism.' };
    },
  },
  {
    name: 'Ibuprofen / Celecoxib / Meloxicam',
    drugClass: 'NSAID Pain / Anti-inflammatory',
    genes: ['CYP2C9'],
    cpicLevel: 'A',
    evaluate: g => {
      const c = g.CYP2C9?.code;
      if (c === 'PM') return { status: 'avoid', headline: 'Avoid Meloxicam / Start 25–50% Dose for Ibuprofen & Celecoxib', guidance: 'CYP2C9 poor metabolizers have markedly prolonged NSAID half-life, elevating GI bleed and renal/CV toxicity risk. CPIC recommends alternative non-CYP2C9 analgesic or 25–50% dose.' };
      if (c === 'IM') return { status: 'caution', headline: 'Use Lowest Effective Dose', guidance: 'Moderately slowed NSAID clearance; avoid prolonged high-dose therapy and consider gastroprotection if chronic.' };
      return { status: 'standard', headline: 'Standard Dosing Expected', guidance: 'Normal CYP2C9 NSAID clearance.' };
    },
  },
  {
    name: 'Codeine / Tramadol',
    drugClass: 'Opioid Analgesic (Prodrug)',
    genes: ['CYP2D6'],
    cpicLevel: 'A',
    evaluate: g => {
      const c = g.CYP2D6?.code;
      if (c === 'PM') return { status: 'avoid', headline: 'Avoid — Little to No Pain Relief', guidance: 'CYP2D6 poor metabolizers cannot convert codeine to morphine (or tramadol to O-desmethyltramadol). CPIC recommends a non-tramadol, non-codeine analgesic.' };
      if (c === 'IM') return { status: 'caution', headline: 'Reduced Efficacy Possible — Monitor Relief', guidance: 'Lower active metabolite formation; if pain control is poor, switch to a non-CYP2D6 analgesic (avoid simply escalating codeine).' };
      if (c === 'INDET') return { status: 'caution', headline: 'Cannot Determine on Chip (CNVs Not Tested)', guidance: 'No tested loss-of-function alleles were found, but consumer arrays cannot detect CYP2D6 *5 deletions or *1xN/*2xN duplications (ultrarapid toxicity risk). Confirm clinically before relying on this result.' };
      return { status: 'standard', headline: 'Standard* (CNV Duplication Not Tested)', guidance: 'No loss-of-function alleles detected on array, but consumer chips cannot detect CYP2D6 gene duplications (Ultrarapid toxicity risk).' };
    },
  },
  {
    name: 'Tamoxifen',
    drugClass: 'Oncology (SERM)',
    genes: ['CYP2D6'],
    cpicLevel: 'A',
    evaluate: g => {
      const c = g.CYP2D6?.code;
      if (c === 'PM') return { status: 'avoid', headline: 'Avoid Standard Tamoxifen — Reduced Endoxifen', guidance: 'CYP2D6 poor metabolizers produce minimal active endoxifen, raising breast cancer recurrence risk. CPIC recommends an aromatase inhibitor (if postmenopausal) or clinical oncology PGx consultation.' };
      if (c === 'IM') return { status: 'adjust', headline: 'Consider Aromatase Inhibitor or Higher Dose (40mg)', guidance: 'Reduced endoxifen formation; avoid strong CYP2D6 inhibitors (paroxetine/fluoxetine/bupropion) and discuss options with oncologist.' };
      return { status: 'standard', headline: 'Standard* (Confirm Clinically)', guidance: 'No tested loss-of-function variants; confirm clinically before oncology decisions.' };
    },
  },
  {
    name: 'Atomoxetine (Strattera)',
    drugClass: 'ADHD Non-Stimulant',
    genes: ['CYP2D6'],
    cpicLevel: 'A',
    evaluate: g => {
      const c = g.CYP2D6?.code;
      if (c === 'PM') return { status: 'adjust', headline: '5–10x Higher Exposure — Start Low & Titrate Slowly', guidance: 'CYP2D6 poor metabolizers reach much higher atomoxetine levels (more tachycardia/insomnia/dry mouth, though often strong efficacy at low doses). CPIC advises slow titration and lower target dose.' };
      if (c === 'IM') return { status: 'caution', headline: 'Monitor Side Effects During Titration', guidance: 'Moderately elevated exposure; titrate conservatively.' };
      return { status: 'standard', headline: 'Standard Dosing Expected', guidance: 'Normal tested CYP2D6 profile (note: duplications not tested).' };
    },
  },
  {
    name: 'Paroxetine / Fluoxetine / Venlafaxine',
    drugClass: 'SSRI / SNRI Antidepressant',
    genes: ['CYP2D6'],
    cpicLevel: 'A',
    evaluate: g => {
      const c = g.CYP2D6?.code;
      if (c === 'PM') return { status: 'adjust', headline: 'Consider 50% Dose Cut or Alternative', guidance: 'CYP2D6 poor metabolizers experience higher plasma concentrations and adverse effects with paroxetine and venlafaxine (altered parent/metabolite ratio).' };
      if (c === 'IM') return { status: 'caution', headline: 'Monitor Side Effects', guidance: 'Modestly reduced clearance; standard start with attention to tolerability.' };
      return { status: 'standard', headline: 'Standard* (CNV Not Tested)', guidance: 'Normal tested CYP2D6 alleles.' };
    },
  },
  {
    name: 'Amitriptyline / Nortriptyline',
    drugClass: 'Tricyclic Antidepressant / Neuropathic Pain',
    genes: ['CYP2C19', 'CYP2D6'],
    cpicLevel: 'A',
    evaluate: g => {
      const c19 = g.CYP2C19?.code, c2d6 = g.CYP2D6?.code;
      if (c19 === 'PM' || c2d6 === 'PM') return { status: 'avoid', headline: 'Avoid or Cut Dose 50% (Toxicity Risk)', guidance: 'Poor CYP2C19 or CYP2D6 metabolism causes high TCA accumulation (anticholinergic & cardiac conduction risk). CPIC recommends alternative therapy or 50% reduction with TDM.' };
      if (c19 === 'UM') return { status: 'avoid', headline: 'Avoid Amitriptyline (Rapid Conversion)', guidance: 'Ultrarapid CYP2C19 metabolism alters the amitriptyline/nortriptyline ratio and reduces response.' };
      if (c19 === 'IM' || c2d6 === 'IM') return { status: 'caution', headline: 'Consider 25% Dose Reduction', guidance: 'Intermediate clearance; low doses used for sleep/pain usually tolerate well, monitor at higher antidepressant doses.' };
      return { status: 'standard', headline: 'Standard Dosing Expected', guidance: 'Normal CYP2C19 and tested CYP2D6 profile.' };
    },
  },
  {
    name: 'Fluorouracil (5-FU) / Capecitabine',
    drugClass: 'Oncology (Fluoropyrimidine)',
    genes: ['DPYD'],
    cpicLevel: 'A',
    evaluate: g => {
      const c = g.DPYD?.code;
      const warn = g.DPYD?.strandWarning ? ` Note: ${g.DPYD.strandWarning}` : '';
      if (c === 'PM') return { status: 'avoid', headline: 'CRITICAL: Discuss Alternative — Severe Toxicity Risk', guidance: `DPYD poor metabolizers face severe/fatal hematologic and GI toxicity from 5-FU or capecitabine. CPIC recommends an alternative non-fluoropyrimidine regimen.${warn}` };
      if (c === 'IM') return { status: 'adjust', headline: 'CRITICAL: Discuss 50% Starting Dose Reduction', guidance: `DPYD intermediate metabolizers require a 50% initial dose reduction per CPIC guidelines, with clinical confirmation prior to dosing.${warn}` };
      return { status: g.DPYD?.ambiguous ? 'caution' : 'standard', headline: g.DPYD?.ambiguous ? 'No Tested Variant — Confirm Palindromic rs67376798 Clinically' : 'No Tested DPYD Variants Detected', guidance: `Consumer chips do not rule out all rare DPYD mutations; confirm clinically prior to oncology therapy.${warn}` };
    },
  },
  {
    name: 'Azathioprine / 6-Mercaptopurine',
    drugClass: 'Immunosuppressant (Thiopurine)',
    genes: ['TPMT', 'NUDT15'],
    cpicLevel: 'A',
    evaluate: g => {
      const t = g.TPMT?.code, n = g.NUDT15?.code;
      if (t === 'PM' || n === 'PM') return { status: 'avoid', headline: 'Avoid or Cut Dose 90% (Severe Myelosuppression)', guidance: 'Deficiency in TPMT or NUDT15 causes severe bone-marrow toxicity at normal doses. CPIC recommends an alternative immunosuppressant or drastic dose reduction.' };
      if (t === 'IM' || n === 'IM') return { status: 'adjust', headline: 'Start at 30–80% of Standard Dose', guidance: 'Heterozygous TPMT or NUDT15 carrier; CPIC recommends reduced starting dose with close CBC monitoring.' };
      return { status: 'standard', headline: 'Standard Dosing Expected', guidance: 'Normal TPMT and NUDT15 metabolizer status.' };
    },
  },
  {
    name: 'Tacrolimus (Prograf)',
    drugClass: 'Transplant Immunosuppressant',
    genes: ['CYP3A5'],
    cpicLevel: 'A',
    evaluate: g => {
      const c = g.CYP3A5?.code;
      if (c === 'NM' || c === 'IM') return { status: 'adjust', headline: '1.5–2x Higher Starting Dose Needed', guidance: 'CYP3A5 expressors (*1 carriers) clear tacrolimus much faster than typical non-expressors (*3/*3), risking subtherapeutic troughs and rejection. CPIC recommends 1.5–2x starting dose with TDM.' };
      return { status: 'standard', headline: 'Standard Dosing (*3/*3 Non-Expressor)', guidance: 'Standard tacrolimus starting doses were calibrated for CYP3A5 *3/*3 non-expressors.' };
    },
  },
  {
    name: 'Irinotecan (Camptosar)',
    drugClass: 'Oncology (Topoisomerase Inhibitor)',
    genes: ['UGT1A1'],
    cpicLevel: 'A',
    evaluate: g => {
      const c = g.UGT1A1?.code;
      if (c === 'PM') return { status: 'adjust', headline: 'Reduce Starting Dose (~30%) — Neutropenia Risk', guidance: 'UGT1A1 *28/*28 (or *6/*6) slows clearance of active metabolite SN-38, elevating severe neutropenia and diarrhea risk.' };
      if (c === 'IM') return { status: 'caution', headline: 'Standard Dose, Monitor at High Regimens', guidance: 'Heterozygous carrier; standard doses usually tolerated.' };
      return { status: 'standard', headline: 'Standard Dosing Expected', guidance: 'Normal UGT1A1 glucuronidation.' };
    },
  },
  {
    name: 'Atazanavir (Reyataz)',
    drugClass: 'HIV Antiretroviral',
    genes: ['UGT1A1'],
    cpicLevel: 'A',
    evaluate: g => {
      const c = g.UGT1A1?.code;
      if (c === 'PM') return { status: 'avoid', headline: 'Consider Alternative — High Jaundice Risk', guidance: 'UGT1A1 poor metabolizers have high rates of visible hyperbilirubinemia/jaundice leading to discontinuation.' };
      return { status: 'standard', headline: 'Standard Dosing Expected', guidance: 'Low risk of severe atazanavir-induced jaundice.' };
    },
  },
  {
    name: 'Efavirenz (Sustiva)',
    drugClass: 'HIV Antiretroviral',
    genes: ['CYP2B6'],
    cpicLevel: 'A',
    evaluate: g => {
      const c = g.CYP2B6?.code;
      if (c === 'PM') return { status: 'adjust', headline: 'Reduce Dose to 200–400mg (CNS Toxicity Risk)', guidance: 'CYP2B6 poor metabolizers have elevated efavirenz levels linked to vivid dreams, dizziness, and neuropsychiatric effects.' };
      if (c === 'IM') return { status: 'caution', headline: 'Consider 400mg Dose if CNS Side Effects', guidance: 'Moderately higher efavirenz plasma exposure.' };
      return { status: 'standard', headline: 'Standard 600mg Dosing', guidance: 'Normal CYP2B6 clearance.' };
    },
  },
  {
    name: 'Bupropion (Wellbutrin)',
    drugClass: 'Antidepressant / Smoking Cessation',
    genes: ['CYP2B6'],
    cpicLevel: 'B',
    evaluate: g => {
      const c = g.CYP2B6?.code;
      if (c === 'PM') return { status: 'caution', headline: 'Lower Hydroxybupropion Formation', guidance: 'CYP2B6 converts bupropion to active hydroxybupropion; poor metabolizers may show altered efficacy (especially for smoking cessation) and higher parent-drug levels.' };
      if (c === 'IM') return { status: 'caution', headline: 'Mildly Reduced Active Metabolite', guidance: 'Modestly reduced conversion to hydroxybupropion; monitor clinical response.' };
      return { status: 'standard', headline: 'Standard Dosing Expected', guidance: 'Normal CYP2B6 activation of bupropion.' };
    },
  },
  {
    name: 'Allopurinol (Zyloprim)',
    drugClass: 'Gout / Uric Acid Lowering',
    genes: ['ABCG2'],
    cpicLevel: 'B',
    evaluate: g => {
      const c = g.ABCG2?.code;
      if (c === 'PF' || c === 'DF') return { status: 'caution', headline: 'Higher Dose May Be Needed for Urate Target', guidance: 'ABCG2 Q141K reduces renal/gut urate transport and blunts allopurinol response; higher titration or febuxostat may be needed. (Note: HLA-B*58:01 screening is separate and required before starting in high-risk ancestries.)' };
      return { status: 'standard', headline: 'Standard Response Expected', guidance: 'Normal ABCG2 urate transport.' };
    },
  },
  {
    name: 'Abacavir (Ziagen)',
    drugClass: 'HIV Antiretroviral',
    genes: ['HLA-B*57:01'],
    cpicLevel: 'A',
    evaluate: g => {
      const c = g['HLA-B*57:01']?.code;
      if (c === 'POS') return { status: 'avoid', headline: 'DO NOT USE — Severe Hypersensitivity Risk', guidance: 'HLA-B*57:01 proxy positive (rs2395029 G). Abacavir carries high risk of life-threatening hypersensitivity reaction; CPIC strictly recommends an alternative.' };
      return { status: 'standard', headline: 'Proxy Negative (Confirm Clinically)', guidance: 'HCP5 proxy negative; clinical HLA-B*57:01 typing is still standard before prescribing abacavir.' };
    },
  },
  {
    name: 'Isoniazid / Hydralazine',
    drugClass: 'Antitubercular / Antihypertensive',
    genes: ['NAT2'],
    cpicLevel: 'B',
    evaluate: g => {
      const c = g.NAT2?.code;
      if (c === 'PM') return { status: 'caution', headline: 'Slow Acetylator — Higher Toxicity Risk', guidance: 'Slow NAT2 acetylation raises risk of isoniazid hepatotoxicity/neuropathy (supplement vitamin B6) and hydralazine drug-induced lupus.' };
      return { status: 'standard', headline: 'Typical / Rapid Acetylation', guidance: 'Normal or rapid NAT2 clearance expected.' };
    },
  },
  {
    name: 'Caffeine / Melatonin (CYP1A2 Inducibility)',
    drugClass: 'Stimulant / Sleep Hormone (Informational)',
    genes: ['CYP1A2'],
    cpicLevel: 'Informational',
    evaluate: g => {
      const c = g.CYP1A2?.code;
      if (c === 'RM') return { status: 'standard', headline: 'Inducible Variant (rs762551 AA)', guidance: 'Associated with higher CYP1A2 inducibility (primarily documented in smokers). Individual caffeine sensitivity still varies widely based on tolerance, sleep debt, and adenosine receptors.' };
      return { status: 'standard', headline: 'Non-Inducible Baseline (rs762551 AC/CC)', guidance: 'Some observational studies suggest slightly slower caffeine clearance in non-inducible carriers, though the clinical effect in non-smokers is modest and contested. Track your own sleep and blood pressure response.' };
    },
  },
];

/**
 * Evaluate all PGx genes + medications for a user's genome.
 */
export function analyzePharmacogenomics(genomeInput) {
  const { snps } = extractGenome(genomeInput);
  const geneResults = {};
  const geneList = [];

  for (const def of PGX_GENES) {
    const markerDetails = [];
    const hits = [];
    let testedCount = 0;

    for (const m of def.markers) {
      const raw = snps[m.rsid];
      const res = countAllele(raw, m.alt, m.ref);
      const tested = res.dosage !== null;
      if (tested) testedCount++;
      const detail = {
        rsid: m.rsid,
        allele: m.allele,
        ref: m.ref,
        alt: m.alt,
        genotype: res.genotype || '--',
        dosage: res.dosage || 0,
        tested,
        flipped: res.flipped,
        ambiguous: res.ambiguous,
        func: m.func,
        activity: m.activity,
        note: m.note,
      };
      markerDetails.push(detail);
      if (tested && res.dosage > 0) hits.push(detail);
      else if (tested && m.func === 'rapid_tag') hits.push(detail);
      else if (tested && m.func === 'inducible') hits.push(detail);
    }

    const called = testedCount > 0
      ? def.callPhenotype(hits, markerDetails)
      : { diplotype: 'Not Tested', phenotype: 'No Markers on Chip', code: 'UNTESTED', severity: 'normal' };

    const entry = {
      gene: def.gene,
      name: def.name,
      role: def.role,
      ...called,
      testedCount,
      totalMarkers: def.markers.length,
      coveragePct: Math.round((testedCount / def.markers.length) * 100),
      blindSpots: def.blindSpots,
      markers: markerDetails,
    };
    geneResults[def.gene] = entry;
    geneList.push(entry);
  }

  const medications = MEDICATION_DB.map(med => {
    const anyTested = med.genes.some(g => geneResults[g] && geneResults[g].testedCount > 0);
    const evalRes = anyTested
      ? med.evaluate(geneResults)
      : { status: 'untested', headline: 'Relevant Genes Not on Chip', guidance: 'None of the required pharmacogenomic markers were found in this file.' };
    return {
      name: med.name,
      drugClass: med.drugClass,
      genes: med.genes,
      cpicLevel: med.cpicLevel,
      ...evalRes,
      geneCalls: med.genes.map(g => ({
        gene: g,
        diplotype: geneResults[g]?.diplotype || 'Not Tested',
        phenotype: geneResults[g]?.phenotype || 'Not Tested',
      })),
    };
  });

  const severityRank = { avoid: 0, adjust: 1, caution: 2, standard: 3, untested: 4 };
  medications.sort((a, b) => (severityRank[a.status] ?? 9) - (severityRank[b.status] ?? 9));

  const actionableMeds = medications.filter(m => m.status === 'avoid' || m.status === 'adjust');
  const cautionMeds = medications.filter(m => m.status === 'caution');

  return {
    genes: geneList,
    geneMap: geneResults,
    medications,
    safetyNotice: 'Educational pre-screen only. Never stop, start, or change any prescribed medication based on consumer chip data without consulting your prescribing physician or pharmacist.',
    summary: {
      genesTested: geneList.filter(g => g.testedCount > 0).length,
      totalGenes: geneList.length,
      actionableDrugCount: actionableMeds.length,
      cautionDrugCount: cautionMeds.length,
      totalDrugs: medications.length,
    },
  };
}

/**
 * Filter evaluated medications by free-text query (drug name, class, or gene).
 */
export function searchMedications(pgxReport, query) {
  const q = String(query || '').trim().toLowerCase();
  if (!q) return pgxReport.medications;
  return pgxReport.medications.filter(m =>
    m.name.toLowerCase().includes(q) ||
    m.drugClass.toLowerCase().includes(q) ||
    m.genes.some(g => g.toLowerCase().includes(q)) ||
    m.headline.toLowerCase().includes(q)
  );
}
