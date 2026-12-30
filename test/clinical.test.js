// Pinned answers for the results that matter most. Forward strand throughout.
const test = require('node:test');
const assert = require('node:assert');
const { DB, SUPPS, apoeType, aboType, riskScores, neuroScores, analyze, renderCard, html } = require('./load.js');
const read = (id, g, extra = {}) => DB.find(c => c.id === id).interpret(g, { [id]: g, ...extra });

test('APOE: all six types', () => {
  const t = (a, b) => apoeType({ rs429358: a, rs7412: b });
  assert.deepEqual([t('TT', 'TT'), t('TT', 'CT'), t('TT', 'CC'), t('CT', 'CT'), t('CT', 'CC'), t('CC', 'CC')],
    ['ε2/ε2', 'ε2/ε3', 'ε3/ε3', 'ε2/ε4', 'ε3/ε4', 'ε4/ε4']);
  assert.equal(t('CT', undefined), null);
  assert.match(read('rs429358', 'CT', { rs7412: 'CC' }).tag, /Elevated/);
  assert.match(read('rs429358', 'CC', { rs7412: 'CC' }).tag, /High/);
  assert.match(read('rs429358', 'TT', { rs7412: 'CC' }).tag, /Average/);
});

test('ABO', () => {
  const t = (o, b) => aboType({ rs8176719: o, rs8176746: b });
  assert.deepEqual([t('DD', 'GG'), t('DI', 'GG'), t('II', 'GG'), t('II', 'GT'), t('DI', 'GT'), t('II', 'TT')], ['O', 'A', 'A', 'AB', 'B', 'B']);
  assert.equal(t(undefined, 'GG'), null);
});

const pins = [
  ['rs1142345', 'TT', /No TPMT/, 'tag-normal'], ['rs1142345', 'CC', /Deficient/, 'tag-risk'],
  ['rs3918290', 'CC', /No DPYD/, 'tag-normal'], ['rs3918290', 'CT', /Carrier/, 'tag-risk'],
  ['rs887829', 'TT', /Gilbert/, 'tag-risk'], ['rs887829', 'CC', /Normal/, 'tag-normal'],
  ['rs776746', 'CC', /Non-Expresser/, 'tag-info'], ['rs776746', 'TT', /^Expresser/, 'tag-notable'],
  ['rs10455872', 'GG', /Very High/, 'tag-risk'], ['rs10455872', 'AA', /Not Found/, 'tag-normal'],
  ['rs1065852', 'AA', /Cannot/, 'tag-info'], ['rs2187668', 'TT', /Two DQ2.5/, 'tag-risk'],
  ['rs13202464', 'AA', /Not Found/, 'tag-normal'], ['rs601338', 'AA', /Non-Secretor/, 'tag-info'],
  ['rs174547', 'CC', /Poor/, 'tag-risk'], ['rs174547', 'TT', /Efficient/, 'tag-normal'],
  ['rs1800566', 'AA', /No Activity/, 'tag-risk'], ['rs4880', 'GG', /Ala\/Ala/, 'tag-normal'],
  ['rs6025', 'CT', /Carrier/, 'tag-carrier'], ['rs4149056', 'CC', /High/, 'tag-risk']
];
for (const [id, g, tag, cls] of pins) test(`${id} ${g}`, () => { const r = read(id, g); assert.match(r.tag, tag); assert.equal(r.tagClass, cls); });

test('CYP2C9 with missing data is not called normal', () => assert.equal(read('rs1799853', undefined), null));
test('eye color direction', () => {
  assert.match(read('rs12913832', 'GG').tag, /Blue/);
  assert.match(read('rs12913832', 'AA').tag, /Brown/);
  assert.match(read('rs12913832', 'AG', { rs1800407: 'CT' }).tag, /Hazel or Green/);
});
test('HFE reads both variants', () => {
  assert.match(read('rs1799945', 'CC', { rs1800562: 'AA' }).tag, /C282Y Homozygous/);
  assert.match(read('rs1799945', 'CG', { rs1800562: 'AG' }).tag, /C282Y \+ H63D/);
  assert.equal(read('rs1799945', 'CC'), null);
});
test('missing markers score null, never average', () => {
  for (const v of [...Object.values(riskScores({})), ...Object.values(neuroScores({}))]) assert.equal(v, null);
});
test('no BRCA or blood pressure score is invented', () => assert.doesNotMatch(html, /name: "BRCA|"BRCA",/));
test('supplements: missing markers produce no findings', () => SUPPS.forEach(s => assert.deepEqual(analyze(s, {}).results, [])));
test('supplements: never tell MTHFR carriers to avoid folic acid', () => {
  const folic = SUPPS.find(s => s.name === 'Folic Acid');
  for (const g of ['GG', 'AG', 'AA']) assert.equal(analyze(folic, { rs1801133: g, rs1801131: 'TT' }).verdict, 'neutral');
});
test('single X letter in males is readable', () => assert.match(renderCard(DB.find(c => c.id === 'rs6152'), { rs6152: 'G' }), /Common Version/));
test('CYP2C9 follows CPIC, and impossible combinations are not normal', () => {
  const t = (c2, c3) => read('rs1799853', c2, { rs1057910: c3 });
  assert.match(t('TT', 'AA').tag, /\*2\/\*2 — Intermediate/);
  assert.match(t('CC', 'CC').tag, /\*3\/\*3 — Poor/);
  for (const [a, b] of [['TT', 'AC'], ['TT', 'CC'], ['CT', 'CC']]) assert.equal(t(a, b), null);
});
test('a clear drug or cancer marker never reads as an all-clear', () => {
  for (const [id, g] of [['rs3918290', 'CC'], ['rs1142345', 'TT'], ['rs4244285', 'GG']]) {
    const card = renderCard(DB.find(c => c.id === id), { [id]: g });
    assert.match(card, /does not rule anything out/);
    assert.doesNotMatch(card, /No specific (action|concerns)/);
  }
});
