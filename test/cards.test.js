// Every card, against forward-strand alleles from Ensembl GRCh37 (alleles.json).
const test = require('node:test');
const assert = require('node:assert');
const { DB } = require('./load.js');
const alleles = require('./alleles.json');

// Cards that deliberately give the same answer for every genotype.
const SAME_ANSWER = new Set(['rs1065852', 'rs363050', 'rs6994992', 'rs6311']);
const genotypes = id => { const [a, b] = alleles[id]; return [a + a, a + b, b + b]; };

test('card ids are unique', () => assert.equal(new Set(DB.map(c => c.id)).size, DB.length));

for (const card of DB.filter(c => !c.multi)) {
  test(`${card.id} ${card.gene}: reads real genotypes, and only those`, () => {
    assert.ok(alleles[card.id], 'add this marker to alleles.json');
    const [homA, het, homB] = genotypes(card.id).map(g => card.interpret(g, { [card.id]: g }));
    assert.ok(homA && het && homB, 'a real genotype has no interpretation (wrong strand?)');
    if (!SAME_ANSWER.has(card.id)) assert.notEqual(homA.tag, homB.tag, 'opposite genotypes give the same answer');
    for (const missing of ['', '--', undefined]) assert.equal(card.interpret(missing, {}), null, 'missing data gave a verdict');
  });
}

for (const card of DB.filter(c => c.multi)) {
  test(`${card.id} ${card.gene} (several markers): no verdict without its main marker`, () => {
    card.multi.forEach(id => assert.ok(alleles[id], `add ${id} to alleles.json`));
    assert.equal(card.interpret(undefined, {}), null);
    const combos = card.multi.reduce((acc, id) => acc.flatMap(s => genotypes(id).map(g => ({ ...s, [id]: g }))), [{}]);
    assert.ok(combos.some(s => card.interpret(s[card.id], s)), 'no combination is readable');
  });
}
