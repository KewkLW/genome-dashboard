// Tests for extended client-side modules (PGx, PRS, Composite Panels, Ancestry/Haplogroups/ROH,
// Partner Compare, Privacy-Tiered LLM Distiller, .zip/.gz parser) and the local MCP server.
const test = require('node:test');
const assert = require('node:assert/strict');
const zlib = require('node:zlib');
const { spawn } = require('node:child_process');
const fs = require('node:fs/promises');
const os = require('node:os');
const path = require('node:path');

const modPromise = import('../modules/index.mjs');

test('modules: all overlapping rsIDs match GRCh37 forward-strand test/alleles.json', async () => {
  const m = await modPromise;
  const alleles = JSON.parse(await fs.readFile(path.join(__dirname, 'alleles.json'), 'utf8'));
  const mismatches = [];
  const check = (src, rsid, a, b) => {
    if (!alleles[rsid]) return;
    const expected = [...alleles[rsid]].sort().join('/');
    const got = [a, b].map(x => String(x).toUpperCase()).sort().join('/');
    if (expected !== got) mismatches.push({ src, rsid, expected, got });
  };

  for (const g of m.PGX_GENES) for (const mk of g.markers) check(`pgx:${g.gene}`, mk.rsid, mk.ref, mk.alt);
  for (const a of m.ANCESTRY_AIMS) check('aims', a.rsid, a.ref, a.eff);
  for (const a of m.ARCHAIC_MARKERS) check('archaic', a.rsid, a.ref, a.archaic);
  for (const md of m.BUNDLED_PRS_MODELS) for (const v of md.variants) check(`prs:${md.id}`, v.rsid, v.ref, v.eff);
  for (const p of m.COMPOSITE_PANELS) for (const mk of p.markers) check(`panel:${p.id}`, mk.rsid, mk.ref, mk.risk);
  for (const c of m.CARRIER_PANEL) check('carrier', c.rsid, c.ref, c.risk);
  for (const t of m.OFFSPRING_TRAITS) check('trait', t.rsid, t.ref, t.alt);

  assert.deepEqual(mismatches, []);
});

test('dna-utils: normalizeGenotype, strand flip, palindromic detection', async () => {
  const { normalizeGenotype, countAllele } = await modPromise;
  assert.equal(normalizeGenotype('ga'), 'AG');
  assert.equal(normalizeGenotype('C/T'), 'CT');
  assert.equal(normalizeGenotype('--'), null);
  assert.equal(normalizeGenotype('00'), null);

  const flipped = countAllele('GA', 'T', 'C');
  assert.equal(flipped.dosage, 1);
  assert.equal(flipped.flipped, true);
  assert.equal(flipped.ambiguous, false);

  const pal = countAllele('AT', 'A', 'T');
  assert.equal(pal.dosage, 1);
  assert.equal(pal.ambiguous, true);
});

test('dna-utils: AncestryDNA 5-col TSV preserves BOTH alleles & maps chr 23-26', async () => {
  const { parseRawGenomeText } = await modPromise;
  const sample = [
    '#AncestryDNA raw data download',
    'rsid\tchromosome\tposition\tallele1\tallele2',
    'rs429358\t19\t45411941\tC\tT',
    'rs7412\t19\t45412079\tC\tC',
    'rs6152\t23\t66765159\tG\tG',
    'rs2032652\t24\t14813991\tG\tG',
    'rs2853499\t26\t12308\tA\tA',
  ].join('\n');

  const parsed = parseRawGenomeText(sample);
  assert.equal(parsed.format, 'AncestryDNA');
  assert.equal(parsed.snps.rs429358, 'CT');
  assert.equal(parsed.snps.rs7412, 'CC');
  assert.equal(parsed.chrCounts.X, 1);
  assert.equal(parsed.chrCounts.Y, 1);
  assert.equal(parsed.chrCounts.MT, 1);
});

test('dna-utils: VCF and gzipped input decompression', async () => {
  const { readPossiblyCompressedText, parseRawGenomeText } = await modPromise;
  const vcf = [
    '##fileformat=VCFv4.2',
    '##reference=GRCh38',
    '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1',
    'chr19\t44908684\trs429358\tT\tC\t99\tPASS\t.\tGT:DP\t0/1:30',
    'chr19\t44908822\trs7412\tC\tT\t99\tPASS\t.\tGT:DP\t0/0:32',
  ].join('\n');

  const gz = zlib.gzipSync(Buffer.from(vcf, 'utf8'));
  const { text } = await readPossiblyCompressedText(gz, 'sample.vcf.gz');
  const parsed = parseRawGenomeText(text);
  assert.equal(parsed.format, 'VCF');
  assert.equal(parsed.build, 38);
  assert.equal(parsed.snps.rs429358, 'CT');
  assert.equal(parsed.snps.rs7412, 'CC');
});

test('llm-distiller: APOE truth table matches forward strand GRCh37/38', async () => {
  const { resolveAPOE } = await modPromise;
  assert.equal(resolveAPOE({ rs429358: 'TT', rs7412: 'TT' }).diplotype, 'ε2/ε2');
  assert.equal(resolveAPOE({ rs429358: 'TT', rs7412: 'CT' }).diplotype, 'ε2/ε3');
  assert.equal(resolveAPOE({ rs429358: 'TT', rs7412: 'CC' }).diplotype, 'ε3/ε3');
  assert.equal(resolveAPOE({ rs429358: 'CT', rs7412: 'CT' }).diplotype, 'ε2/ε4');
  assert.equal(resolveAPOE({ rs429358: 'CT', rs7412: 'CC' }).diplotype, 'ε3/ε4');
  assert.equal(resolveAPOE({ rs429358: 'CC', rs7412: 'CC' }).diplotype, 'ε4/ε4');
});

test('pgx-engine: CPIC star-allele calling, cis deduplication, CYP2D6 CNV honesty & medication search', async () => {
  const { analyzePharmacogenomics, searchMedications } = await modPromise;
  const snps = {
    rs4244285: 'AG', // CYP2C19 *2 het
    rs4986893: 'GG',
    rs12248560: 'CT', // CYP2C19 *17 het -> *2/*17 Likely Intermediate
    rs4149056: 'CC', // SLCO1B1 521CC Poor Function
    rs3892097: 'CT', // CYP2D6 *4 het
    rs1065852: 'AG', // linked in cis with *4 -> should NOT double-count as *4/*10
    rs3918290: 'CT', // DPYD *2A het -> critical IM
    rs1800460: 'CT', // TPMT *3B
    rs1142345: 'CT', // TPMT *3C -> cis *3A -> *1/*3A IM, NOT PM
  };
  const pgx = analyzePharmacogenomics(snps);
  assert.equal(pgx.geneMap.CYP2C19.code, 'IM');
  assert.equal(pgx.geneMap.CYP2C19.diplotype, '*2/*17');
  assert.equal(pgx.geneMap.SLCO1B1.code, 'PF');
  assert.equal(pgx.geneMap.CYP2D6.diplotype.startsWith('*1/*4'), true);
  assert.equal(pgx.geneMap.TPMT.code, 'IM');
  assert.equal(pgx.geneMap.DPYD.code, 'IM');

  // CYP2D6 with no LOF alleles must never claim normal (CNVs not tested)
  const pgxNo2d6 = analyzePharmacogenomics({ rs3892097: 'CC', rs1065852: 'GG' });
  assert.equal(pgxNo2d6.geneMap.CYP2D6.code, 'INDET');
  assert.match(pgxNo2d6.geneMap.CYP2D6.phenotype, /Cannot Determine/);

  const simva = searchMedications(pgx, 'simvastatin');
  assert.equal(simva.length, 1);
  assert.equal(simva[0].status, 'avoid');

  // Clopidogrel IM is 'adjust' (not 'avoid') and carries explicit do-not-stop safety guidance
  const clopi = searchMedications(pgx, 'clopidogrel');
  assert.equal(clopi[0].status, 'adjust');
  assert.match(clopi[0].guidance, /Do NOT stop/i);

  // DPYD palindromic rs67376798 surfaces strandWarning & ambiguous flag
  const pgxDpydPal = analyzePharmacogenomics({ rs67376798: 'TT', rs3918290: 'CC' });
  assert.equal(pgxDpydPal.geneMap.DPYD.ambiguous, true);
  assert.match(pgxDpydPal.geneMap.DPYD.strandWarning, /Palindromic/i);

  // CYP1A2 AC/CC is softened to Non-Inducible Baseline (never "Slow Metabolizer")
  const pgx1a2 = analyzePharmacogenomics({ rs762551: 'CC' });
  assert.doesNotMatch(pgx1a2.geneMap.CYP1A2.phenotype, /Slow Metabolizer/i);
  assert.match(pgx1a2.geneMap.CYP1A2.phenotype, /Non-Inducible/i);
});

test('ancestry-haplo: Y-tree uniqueness, ancestral pruning, rCRS mtDNA reachability, no fake Neanderthal % & AIM CIs', async () => {
  const { analyzeAncestry, analyzeHaplogroups, analyzeArchaic, analyzeROH, Y_TREE } = await modPromise;

  // Every Y-tree rsID must be unique and have explicit anc !== der
  const seenY = new Set();
  function walkCheck(n) {
    for (const s of n.snps || []) {
      assert.ok(s.anc && s.der && s.anc !== s.der, `Invalid anc/der on ${s.name}`);
      if (s.rsid) {
        assert.ok(!seenY.has(s.rsid), `Duplicate Y rsID: ${s.rsid}`);
        seenY.add(s.rsid);
      }
    }
    for (const c of n.children || []) walkCheck(c);
  }
  walkCheck(Y_TREE);

  // All-ancestral Y markers MUST NOT call any subclade
  const allAncestralY = {
    rs9306841: 'C', rs2032597: 'A', rs2032658: 'A', rs9786184: 'C',
    rs9786153: 'T', rs34276300: 'C', rs11799226: 'C',
  };
  const ancY = analyzeHaplogroups({ snps: allAncestralY, yCalls: { 21380200: 'G' }, chrCounts: { Y: 500 } });
  assert.equal(ancY.yDNA.id, 'Y');
  assert.match(ancY.yDNA.haplogroup, /Undetermined/);

  // Ancestral parent (R1b-P312=C) must prune child even if child has a spurious derived base
  const pruned = analyzeHaplogroups({
    snps: { rs2032658: 'G', rs2032624: 'C', rs9786184: 'A', rs9786153: 'C', rs34276300: 'C', rs11799226: 'G' },
    chrCounts: { Y: 500 },
  });
  assert.equal(pruned.yDNA.id, 'R1b-M269');

  const eurSnps = {
    rs1426654: 'AA', rs16891982: 'GG', rs2814778: 'TT', rs3827760: 'AA',
    rs17822931: 'CC', rs4988235: 'AA', rs12913832: 'GG', rs1800414: 'TT',
    rs671: 'GG', rs1229984: 'CC', rs1042602: 'AA', rs12203592: 'CT',
    rs12896399: 'TT', rs601338: 'AG', rs1871534: 'CC', rs1545397: 'AA',
    // True derived path to R1b-L21 (M207=G, M173=C, M343=A, M269=C, L23=A, P312=A, L21=G)
    rs2032658: 'G', rs2032624: 'C', rs9786184: 'A', rs9786153: 'C', rs9785971: 'A', rs34276300: 'A', rs11799226: 'G',
    // Archaic
    rs10774671: 'GG', rs10490770: 'TT', rs2153271: 'CT', rs4833095: 'CC',
  };
  const anc = analyzeAncestry(eurSnps);
  assert.equal(anc.reliable, true);
  assert.equal(anc.closestCode, 'EUR');
  assert.ok(anc.proportions.EUR.ciLow < 100, '24 AIMs must include an uncertainty band, not zero-width 100%');
  assert.equal(anc.proportions.EUR.band, 'Predominant');

  // Verify every major rCRS mtDNA clade is reachable via mtCalls
  const mtH = analyzeHaplogroups({ snps: eurSnps, mtCalls: { 73: 'A', 2706: 'A', 11719: 'A', 12705: 'C', 15043: 'G', 16223: 'C' }, chrCounts: { Y: 500, MT: 200 } });
  assert.equal(mtH.inferredSex, 'XY (Male)');
  assert.equal(mtH.yDNA.id, 'R1b-L21');
  assert.match(mtH.mtDNA.haplogroup, /Macro-Haplogroup H/);

  const mtJT = analyzeHaplogroups({ snps: {}, mtCalls: { 73: 'G', 2706: 'G', 11251: 'G', 15452: 'A', 10398: 'G', 12705: 'C' } });
  assert.match(mtJT.mtDNA.haplogroup, /Macro-Haplogroup J/);

  const mtM = analyzeHaplogroups({ snps: {}, mtCalls: { 15043: 'A', 12705: 'T', 16223: 'T', 73: 'G', 2706: 'G' } });
  assert.match(mtM.mtDNA.haplogroup, /Macro-Haplogroup M/);

  const mtUK = analyzeHaplogroups({ snps: {}, mtCalls: { 11467: 'G', 12308: 'G', 12372: 'A', 2706: 'G', 12705: 'C' } });
  assert.match(mtUK.mtDNA.haplogroup, /U \/ K/);

  // Archaic panel must report factual tag counts ONLY — never estimatedNeanderthalPct
  const arc = analyzeArchaic(eurSnps);
  assert.equal(arc.neanderthalCopies, 5);
  assert.equal('estimatedNeanderthalPct' in arc, false);

  const positions = { '1': Array.from({ length: 60 }, (_, i) => [1_000_000 + i * 50_000, 0]) };
  const roh = analyzeROH({ snps: eurSnps, positions });
  assert.equal(roh.available, true);
  assert.equal(roh.segmentCount, 1);
  assert.ok(roh.totalROHMb >= 2.9);
});

test('prs-engine: bundled mini-PRS reports coarse illustrative bands (no fake percentile) & custom PGS Catalog scoring', async () => {
  const { calculateBundledPRS, scoreCustomPGSFile } = await modPromise;
  const snps = {
    rs1333049: 'CC', rs10455872: 'AG', rs12740374: 'GG', rs6511720: 'GG',
    rs11591147: 'GG', rs9349379: 'GG', rs1746048: 'CC', rs6725887: 'CT',
    rs429358: 'CT', rs7412: 'CC', rs7903146: 'TT', rs9939609: 'AA',
    rs13266634: 'CC', rs5219: 'TT', rs1801282: 'CC',
  };
  const prs = calculateBundledPRS(snps, 'EUR');
  const cad = prs.scores.find(s => s.id === 'MINI_CAD');
  assert.equal(cad.illustrative, true);
  assert.equal('percentile' in cad, false, '6-12 locus mini-PRS must not output an exact percentile');
  assert.ok(cad.effectAlleleCount > 0 && cad.maxAlleleCount === cad.matchedVariants * 2);
  assert.match(cad.band, /Illustrative/);

  const customPgs = [
    '#pgs_id=PGS_TEST_001',
    '#trait_reported=Synthetic Lipid Test',
    '#genome_build=GRCh37',
    'rsID\teffect_allele\tother_allele\teffect_weight\tallelefrequency_effect',
    'rs1333049\tC\tG\t0.25\t0.47',
    'rs10455872\tG\tA\t0.40\t0.07',
    'rs12740374\tC\tA\t0.10\t0.78',
  ].join('\n');
  const scored = await scoreCustomPGSFile(snps, customPgs, 'PGS_TEST_001.txt');
  assert.equal(scored.matchedVariants, 3);
  assert.equal(scored.flippedVariants, 1);
  assert.equal(scored.percentile, null, 'Small custom PGS (<100 variants) must not claim a percentile');
  assert.ok(Math.abs(scored.rawScore - (2 * 0.25 + 1 * 0.40 + 2 * 0.10)) < 1e-4);
});

test('composite-panels: HFE compound het & slow-COMT methylation interaction', async () => {
  const { analyzeCompositePanels } = await modPromise;
  const snps = {
    rs1800562: 'AG', rs1799945: 'CG',
    rs1801133: 'AA', rs4680: 'AA', rs12325817: 'CC',
    rs1815739: 'CC', rs4343: 'GG', rs12722: 'TT',
  };
  const panels = analyzeCompositePanels(snps);
  const iron = panels.find(p => p.id === 'iron_hfe');
  assert.ok(iron.tier.includes('Compound Heterozygote'));
  const meth = panels.find(p => p.id === 'methylation');
  assert.ok(meth.actions.some(a => a.includes('COMT')));
  const ath = panels.find(p => p.id === 'athletic_expanded');
  assert.ok(ath.tier.includes('Power'));
  assert.ok(ath.tier.includes('Tendon'));
});

test('compare-engine: Punnett cross, IBS self/parent-child, shared carrier alert', async () => {
  const { punnettCross, compareGenomes } = await modPromise;
  assert.deepEqual(punnettCross('AG', 'AG'), { AA: 0.25, AG: 0.5, GG: 0.25 });

  const snpsA = { rs1800562: 'AG', rs12913832: 'AG', rs4988235: 'AG' };
  const snpsB = { rs1800562: 'AG', rs12913832: 'AG', rs4988235: 'GG' };
  for (let i = 0; i < 300; i++) {
    snpsA[`rs${10000 + i}`] = i % 2 === 0 ? 'AG' : 'CC';
    snpsB[`rs${10000 + i}`] = i % 2 === 0 ? 'AG' : 'CC';
  }
  const cmp = compareGenomes(snpsA, snpsB);
  assert.ok(cmp.kinship.ibs2Pct > 98);
  assert.equal(cmp.carrierScreening.sharedAlerts.length, 1);
  assert.equal(cmp.carrierScreening.sharedAlerts[0].childHomozygousRiskPct, 25);
});

test('llm-distiller: withholds sensitive APOE/clotting by default, includes on opt-in', async () => {
  const { distillGenomeForLLM, runExtendedAnalysis, collectExtendedRsids } = await modPromise;
  const snps = { rs429358: 'CT', rs7412: 'CC', rs6025: 'CT', rs4149056: 'CC', rs1801133: 'AG' };
  const safe = distillGenomeForLLM(snps, { tier: 'longevity', includeSensitive: false });
  assert.ok(safe.markdown.includes('WITHHELD BY DEFAULT'));
  assert.ok(!safe.markdown.includes('ε3/ε4'));

  const optedIn = distillGenomeForLLM(snps, { tier: 'full', includeSensitive: true });
  assert.ok(optedIn.markdown.includes('ε3/ε4'));
  assert.ok(optedIn.markdown.includes('Factor V Leiden'));

  const bundle = runExtendedAnalysis(snps);
  assert.ok(bundle.pgx && bundle.prs && bundle.panels);
  assert.ok(collectExtendedRsids().size > 80);
});

test('mcp server: stdio JSON-RPC initialize, tools/list, and tools/call', async () => {
  const tmpFile = path.join(os.tmpdir(), `dna-mcp-test-${Date.now()}.txt`);
  await fs.writeFile(tmpFile, [
    '# This data file is generated by 23andMe.',
    '# rsid\tchromosome\tposition\tgenotype',
    'rs429358\t19\t45411941\tTT',
    'rs7412\t19\t45412079\tCC',
    'rs4149056\t12\t21331549\tTC',
    'rs1815739\t11\t66328095\tCC',
  ].join('\n'));

  try {
    const child = spawn(process.execPath, [path.join(__dirname, '..', 'mcp', 'dna-mcp-server.mjs'), tmpFile], {
      stdio: ['pipe', 'pipe', 'pipe'],
    });
    const responses = [];
    let buffer = '';
    child.stdout.on('data', chunk => {
      buffer += chunk.toString();
      let idx;
      while ((idx = buffer.indexOf('\n')) !== -1) {
        responses.push(JSON.parse(buffer.slice(0, idx)));
        buffer = buffer.slice(idx + 1);
      }
    });

    const reqs = [
      { jsonrpc: '2.0', id: 1, method: 'initialize', params: {} },
      { jsonrpc: '2.0', id: 2, method: 'tools/list', params: {} },
      { jsonrpc: '2.0', id: 3, method: 'tools/call', params: { name: 'dna_lookup_rsid', arguments: { rsids: ['rs429358', 'rs7412', 'rs1815739'] } } },
      { jsonrpc: '2.0', id: 4, method: 'tools/call', params: { name: 'dna_check_medication', arguments: { query: 'simvastatin' } } },
    ];
    for (const r of reqs) child.stdin.write(JSON.stringify(r) + '\n');
    child.stdin.end();

    await new Promise((resolve, reject) => {
      child.on('exit', code => (code === 0 ? resolve() : reject(new Error(`MCP exited ${code}`))));
    });

    assert.equal(responses.length, 4);
    assert.equal(responses[0].result.serverInfo.name, 'genome-dashboard-local-mcp');
    assert.ok(responses[1].result.tools.length >= 6);
    const lookup = JSON.parse(responses[2].result.content[0].text);
    assert.equal(lookup.apoeResolved.diplotype, 'ε3/ε3');
    assert.equal(lookup.results.rs1815739, 'CC');
    const med = JSON.parse(responses[3].result.content[0].text);
    assert.equal(med.medications[0].status, 'avoid');
  } finally {
    await fs.unlink(tmpFile).catch(() => {});
  }
});
