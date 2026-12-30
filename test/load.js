// Loads the page's own data and logic from index.html, without a browser.
const fs = require('fs');
const path = require('path');
const html = fs.readFileSync(path.join(__dirname, '..', 'index.html'), 'utf8');
const script = html.slice(html.lastIndexOf('<script>') + 8, html.lastIndexOf('</script>'));
const start = script.indexOf("const dropZone = document");
const names = 'DB: SNP_DB, SUPPS: SUPPLEMENT_DB, parse: parseGenomeFile, apoeType, aboType, neuroScores, riskScores, renderCard, analyze: analyzeSupplementForUser';
module.exports = new Function('localStorage', 'document', `${script.slice(0, start)}\nreturn { ${names} };`)({ removeItem() {} }, {});
module.exports.html = html;
