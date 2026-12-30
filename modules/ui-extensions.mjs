/**
 * ui-extensions.mjs — Self-contained drop-in UI panel renderer for Genome Dashboard.
 *
 * Usage from index.html (after Claude's fixes land):
 *   import { mountExtendedPanels } from './modules/ui-extensions.mjs';
 *   mountExtendedPanels(document.getElementById('extendedPanels'), data);
 *
 * Respects strict `connect-src 'none'` CSP: zero network calls, zero third-party scripts.
 */

import { extractGenome, parseRawGenomeText, readPossiblyCompressedText } from './dna-utils.mjs';
import { analyzePharmacogenomics, searchMedications } from './pgx-engine.mjs';
import { analyzeAncestry, analyzeArchaic, analyzeHaplogroups, analyzeROH } from './ancestry-haplo.mjs';
import { calculateBundledPRS, scoreCustomPGSFile } from './prs-engine.mjs';
import { analyzeCompositePanels } from './composite-panels.mjs';
import { compareGenomes } from './compare-engine.mjs';
import { distillGenomeForLLM } from './llm-distiller.mjs';

function esc(s) {
  return String(s ?? '')
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;');
}

function injectStyles() {
  if (document.getElementById('gd-ext-styles')) return;
  const style = document.createElement('style');
  style.id = 'gd-ext-styles';
  style.textContent = `
    .gd-ext { margin: 36px auto 0; max-width: 1280px; font-family: inherit; color: var(--text, #e4e4ef); }
    .gd-ext-header { display: flex; flex-wrap: wrap; align-items: center; justify-content: space-between; gap: 12px; margin-bottom: 16px; }
    .gd-ext-title { font-size: 1.35rem; font-weight: 800; letter-spacing: -0.01em; }
    .gd-ext-tabs { display: flex; flex-wrap: wrap; gap: 8px; margin-bottom: 20px; border-bottom: 1px solid var(--border, #2a2a3a); padding-bottom: 12px; }
    .gd-ext-tab { background: var(--surface, #12121a); border: 1px solid var(--border, #2a2a3a); color: var(--text-dim, #8888a0); padding: 8px 14px; border-radius: 10px; cursor: pointer; font-size: 0.85rem; font-weight: 600; transition: all 0.15s; }
    .gd-ext-tab:hover { border-color: var(--accent, #6366f1); color: var(--text, #e4e4ef); }
    .gd-ext-tab.active { background: rgba(99,102,241,0.16); border-color: var(--accent, #6366f1); color: #fff; }
    .gd-ext-pane { display: none; }
    .gd-ext-pane.active { display: block; }
    .gd-grid { display: grid; grid-template-columns: repeat(auto-fill, minmax(320px, 1fr)); gap: 14px; }
    .gd-card { background: var(--surface, #12121a); border: 1px solid var(--border, #2a2a3a); border-radius: 14px; padding: 16px; }
    .gd-card h4 { font-size: 0.98rem; margin: 0 0 6px; display: flex; justify-content: space-between; align-items: center; gap: 8px; }
    .gd-sub { font-size: 0.82rem; color: var(--text-dim, #8888a0); line-height: 1.45; }
    .gd-badge { display: inline-block; padding: 2px 8px; border-radius: 999px; font-size: 0.72rem; font-weight: 700; text-transform: uppercase; letter-spacing: 0.03em; }
    .gd-b-avoid, .gd-b-high { background: rgba(239,68,68,0.18); color: #fca5a5; border: 1px solid rgba(239,68,68,0.4); }
    .gd-b-adjust, .gd-b-moderate, .gd-b-elevated { background: rgba(249,115,22,0.18); color: #fdba74; border: 1px solid rgba(249,115,22,0.4); }
    .gd-b-caution, .gd-b-low { background: rgba(234,179,8,0.16); color: #fde047; border: 1px solid rgba(234,179,8,0.35); }
    .gd-b-standard, .gd-b-normal, .gd-b-favorable { background: rgba(34,197,94,0.15); color: #86efac; border: 1px solid rgba(34,197,94,0.35); }
    .gd-b-average, .gd-b-neutral, .gd-b-untested { background: rgba(148,163,184,0.14); color: #cbd5e1; border: 1px solid rgba(148,163,184,0.3); }
    .gd-input { width: 100%; max-width: 420px; background: var(--surface2, #1a1a26); border: 1px solid var(--border, #2a2a3a); color: var(--text, #e4e4ef); padding: 10px 14px; border-radius: 10px; font-size: 0.9rem; outline: none; }
    .gd-input:focus { border-color: var(--accent, #6366f1); }
    .gd-btn { background: var(--surface2, #1a1a26); border: 1px solid var(--border, #2a2a3a); color: var(--text, #e4e4ef); padding: 8px 14px; border-radius: 10px; cursor: pointer; font-weight: 600; font-size: 0.85rem; }
    .gd-btn:hover { border-color: var(--accent, #6366f1); }
    .gd-btn-primary { background: var(--accent, #6366f1); border-color: var(--accent, #6366f1); color: #fff; }
    .gd-bar-wrap { height: 10px; background: var(--surface2, #1a1a26); border-radius: 999px; overflow: hidden; margin: 8px 0; position: relative; }
    .gd-bar-fill { height: 100%; border-radius: 999px; transition: width 0.3s; }
    .gd-mono { font-family: 'JetBrains Mono', ui-monospace, monospace; font-size: 0.8rem; }
    .gd-pre { background: var(--surface2, #1a1a26); border: 1px solid var(--border, #2a2a3a); border-radius: 10px; padding: 14px; overflow: auto; max-height: 360px; white-space: pre-wrap; font-size: 0.8rem; line-height: 1.5; }
    .gd-row { display: flex; flex-wrap: wrap; gap: 10px; align-items: center; margin-bottom: 14px; }
    .gd-list { margin: 8px 0 0 18px; font-size: 0.82rem; color: var(--text-dim, #8888a0); line-height: 1.5; }
    .gd-details summary { cursor: pointer; font-size: 0.8rem; color: var(--accent, #818cf8); margin-top: 8px; }
    .gd-drop-mini { border: 1.5px dashed var(--border, #2a2a3a); border-radius: 12px; padding: 18px; text-align: center; background: var(--surface, #12121a); cursor: pointer; margin-bottom: 16px; }
    .gd-drop-mini:hover { border-color: var(--accent, #6366f1); }
  `;
  document.head.appendChild(style);
}

function renderPcaSvg(ancestry) {
  const w = 320, h = 220;
  const mapX = x => 30 + ((x + 0.7) / 1.8) * (w - 60);
  const mapY = y => h - 25 - ((y + 0.85) / 1.6) * (h - 50);
  const centroids = Object.entries(ancestry.referenceCentroids || {}).map(([code, m]) => {
    const cx = mapX(m.pca[0]), cy = mapY(m.pca[1]);
    return `<circle cx="${cx}" cy="${cy}" r="16" fill="${m.color}" fill-opacity="0.18" stroke="${m.color}" stroke-width="1.5" />
            <text x="${cx}" y="${cy + 4}" text-anchor="middle" fill="${m.color}" font-size="10" font-weight="700">${code}</text>`;
  }).join('');
  const [ux, uy] = ancestry.pcaPoint || [0, 0];
  const px = mapX(ux), py = mapY(uy);
  return `<svg viewBox="0 0 ${w} ${h}" width="100%" style="max-width:340px;background:#0e0e16;border-radius:10px;border:1px solid #2a2a3a;">
    <line x1="20" y1="${h/2}" x2="${w-20}" y2="${h/2}" stroke="#252536" stroke-dasharray="3 3"/>
    <line x1="${w/2}" y1="15" x2="${w/2}" y2="${h-15}" stroke="#252536" stroke-dasharray="3 3"/>
    ${centroids}
    <circle cx="${px}" cy="${py}" r="6" fill="#fff" stroke="#6366f1" stroke-width="3"/>
    <text x="${px}" y="${py - 10}" text-anchor="middle" fill="#fff" font-size="10" font-weight="700">YOU</text>
  </svg>`;
}

/**
 * Mount the full interactive v2 extension suite into `containerEl`.
 */
export function mountExtendedPanels(containerEl, genomeInput) {
  if (!containerEl) return;
  injectStyles();

  const genome = extractGenome(genomeInput);
  const pgx = analyzePharmacogenomics(genome);
  const ancestry = analyzeAncestry(genome);
  const archaic = analyzeArchaic(genome);
  const haplo = analyzeHaplogroups(genome);
  const roh = analyzeROH(genome);
  const panels = analyzeCompositePanels(genome);
  let activeAncestry = ancestry.reliable ? ancestry.closestCode : 'EUR';
  let prs = calculateBundledPRS(genome, activeAncestry);

  const tabs = [
    { id: 'pgx', label: `Medication & CPIC PGx (${pgx.summary.actionableDrugCount} flagged)` },
    { id: 'prs', label: `Polygenic Scores (${prs.scores.length})` },
    { id: 'pathways', label: `Multi-Marker Pathways (${panels.length})` },
    { id: 'ancestry', label: 'Ancestry, Archaic & Haplogroups' },
    { id: 'compare', label: 'Partner / Family Compare' },
    { id: 'distiller', label: 'Privacy-Tiered LLM Export' },
    { id: 'lookup', label: 'Search Any rsID' },
  ];

  containerEl.innerHTML = `
    <section class="gd-ext">
      <div class="gd-ext-header">
        <div class="gd-ext-title">Advanced Client-Side Modules</div>
        <div class="gd-sub">100% local · Zero uploads · ${genome.totalSNPs.toLocaleString()} SNPs loaded</div>
      </div>
      <div class="gd-ext-tabs" id="gdExtTabs">
        ${tabs.map((t, i) => `<button class="gd-ext-tab ${i === 0 ? 'active' : ''}" data-pane="${t.id}">${esc(t.label)}</button>`).join('')}
      </div>
      <div class="gd-ext-pane active" id="gd-pane-pgx"></div>
      <div class="gd-ext-pane" id="gd-pane-prs"></div>
      <div class="gd-ext-pane" id="gd-pane-pathways"></div>
      <div class="gd-ext-pane" id="gd-pane-ancestry"></div>
      <div class="gd-ext-pane" id="gd-pane-compare"></div>
      <div class="gd-ext-pane" id="gd-pane-distiller"></div>
      <div class="gd-ext-pane" id="gd-pane-lookup"></div>
    </section>
  `;

  // Tab switcher
  containerEl.querySelectorAll('.gd-ext-tab').forEach(btn => {
    btn.addEventListener('click', () => {
      containerEl.querySelectorAll('.gd-ext-tab').forEach(b => b.classList.remove('active'));
      containerEl.querySelectorAll('.gd-ext-pane').forEach(p => p.classList.remove('active'));
      btn.classList.add('active');
      containerEl.querySelector(`#gd-pane-${btn.dataset.pane}`).classList.add('active');
    });
  });

  // 1. PGx & Medication Lookup
  function renderPgxPane(query = '') {
    const meds = searchMedications(pgx, query);
    const pane = containerEl.querySelector('#gd-pane-pgx');
    pane.innerHTML = `
      <div class="gd-card" style="margin-bottom:14px;border-color:rgba(249,115,22,0.45);">
        <div class="gd-sub"><strong>Medication Safety Notice:</strong> ${esc(pgx.safetyNotice)}</div>
      </div>
      <div class="gd-row">
        <input class="gd-input" id="gdMedSearch" placeholder="Search medication, drug class, or gene (e.g. statin, SSRI, codeine, CYP2C19)..." value="${esc(query)}" />
        <span class="gd-sub">${meds.length} medications · ${pgx.summary.genesTested}/${pgx.summary.totalGenes} CPIC genes tested</span>
      </div>
      <div class="gd-grid" style="margin-bottom:20px;">
        ${meds.map(m => `
          <div class="gd-card">
            <h4><span>${esc(m.name)}</span><span class="gd-badge gd-b-${esc(m.status)}">${esc(m.status)}</span></h4>
            <div class="gd-sub" style="margin-bottom:6px;"><strong>${esc(m.headline)}</strong> · ${esc(m.drugClass)} (CPIC ${esc(m.cpicLevel)})</div>
            <div class="gd-sub">${esc(m.guidance)}</div>
            <div class="gd-mono gd-sub" style="margin-top:8px;">${m.geneCalls.map(g => `${esc(g.gene)}: ${esc(g.diplotype)}`).join(' · ')}</div>
          </div>
        `).join('')}
      </div>
      <details class="gd-details gd-card">
        <summary>CPIC Star-Allele Diplotypes & Chip Blind Spots (${pgx.genes.length} genes)</summary>
        <div class="gd-grid" style="margin-top:12px;">
          ${pgx.genes.map(g => `
            <div class="gd-card">
              <h4><span>${esc(g.gene)}</span><span class="gd-badge gd-b-${esc(g.severity)}">${esc(g.diplotype)}</span></h4>
              <div class="gd-sub"><strong>${esc(g.phenotype)}</strong> · Coverage: ${g.testedCount}/${g.totalMarkers} (${g.coveragePct}%)</div>
              ${g.strandWarning ? `<div class="gd-sub" style="margin-top:6px;color:#fde047;"><strong>Strand Warning:</strong> ${esc(g.strandWarning)}</div>` : ''}
              <div class="gd-sub" style="margin-top:6px;"><em>Blind spots:</em> ${esc(g.blindSpots)}</div>
            </div>
          `).join('')}
        </div>
      </details>
    `;
    const input = pane.querySelector('#gdMedSearch');
    input.addEventListener('input', e => {
      const pos = e.target.selectionStart;
      renderPgxPane(e.target.value);
      const next = containerEl.querySelector('#gdMedSearch');
      next.focus();
      next.setSelectionRange(pos, pos);
    });
  }
  renderPgxPane();

  // 2. PRS Pane + Custom PGS Catalog Drop
  function renderPrsPane(customResult = null) {
    prs = calculateBundledPRS(genome, activeAncestry);
    const pane = containerEl.querySelector('#gd-pane-prs');
    pane.innerHTML = `
      <div class="gd-card" style="margin-bottom:14px;">
        <div class="gd-sub">${esc(prs.disclaimer)}</div>
      </div>
      <div class="gd-row">
        <label class="gd-sub">Reference Population:
          <select id="gdPrsPop" class="gd-btn" style="margin-left:6px;">
            ${['EUR','AFR','EAS','SAS','AMR'].map(p => `<option value="${p}" ${p === activeAncestry ? 'selected' : ''}>${p}</option>`).join('')}
          </select>
        </label>
        <span class="gd-sub">Auto-selected: ${esc(ancestry.closestCode || 'EUR')} · Illustrative top-locus allele burden (not clinical percentiles)</span>
      </div>
      <div class="gd-grid" style="margin-bottom:18px;">
        ${prs.scores.map(s => `
          <div class="gd-card">
            <h4><span>${esc(s.name)}</span><span class="gd-badge gd-b-${esc(s.tierClass)}">${s.effectAlleleCount}/${s.maxAlleleCount} alleles</span></h4>
            <div class="gd-bar-wrap"><div class="gd-bar-fill" style="width:${s.bandMeterPct ?? 0}%;background:${s.tierClass === 'high' ? '#ef4444' : s.tierClass === 'elevated' ? '#f97316' : s.tierClass === 'favorable' ? '#22c55e' : '#6366f1'};"></div></div>
            <div class="gd-sub"><strong>${esc(s.band)}</strong> · matched ${s.matchedVariants}/${s.totalVariants} loci</div>
            <div class="gd-sub" style="margin-top:6px;">${esc(s.description)}</div>
            <div class="gd-sub" style="margin-top:6px;"><strong>Track Labs:</strong> ${esc(s.labsToTrack.join(', '))}</div>
          </div>
        `).join('')}
      </div>
      <div class="gd-drop-mini" id="gdPgsDrop">
        <strong>Drop any official PGS Catalog scoring file (.txt or .txt.gz)</strong>
        <div class="gd-sub">Download any score from pgscatalog.org and score it 100% locally in your browser.</div>
        <input type="file" id="gdPgsInput" accept=".txt,.tsv,.gz" style="display:none;" />
      </div>
      ${customResult ? `
        <div class="gd-card">
          <h4><span>${esc(customResult.trait)} (${esc(customResult.pgsId)})</span><span class="gd-badge gd-b-average">${customResult.percentile !== null ? `${customResult.percentile}th %ile` : `Raw ${customResult.rawScore}`}</span></h4>
          <div class="gd-sub">Matched <strong>${customResult.matchedVariants.toLocaleString()} / ${customResult.totalVariantsInFile.toLocaleString()}</strong> variants (${customResult.matchRatePct}%) · Flipped: ${customResult.flippedVariants} · Build: ${esc(customResult.genomeBuild)}</div>
          <div class="gd-sub" style="margin-top:4px;">${esc(customResult.note)}</div>
        </div>
      ` : ''}
    `;
    pane.querySelector('#gdPrsPop').addEventListener('change', e => {
      activeAncestry = e.target.value;
      renderPrsPane(customResult);
    });
    const drop = pane.querySelector('#gdPgsDrop');
    const inp = pane.querySelector('#gdPgsInput');
    drop.addEventListener('click', () => inp.click());
    drop.addEventListener('dragover', e => e.preventDefault());
    drop.addEventListener('drop', async e => {
      e.preventDefault();
      if (e.dataTransfer.files[0]) {
        const res = await scoreCustomPGSFile(genome, e.dataTransfer.files[0]);
        renderPrsPane(res);
      }
    });
    inp.addEventListener('change', async e => {
      if (e.target.files[0]) {
        const res = await scoreCustomPGSFile(genome, e.target.files[0]);
        renderPrsPane(res);
      }
    });
  }
  renderPrsPane();

  // 3. Multi-Marker Pathways
  containerEl.querySelector('#gd-pane-pathways').innerHTML = `
    <div class="gd-grid">
      ${panels.map(p => `
        <div class="gd-card">
          <h4><span>${esc(p.title)}</span><span class="gd-badge gd-b-${esc(p.severity)}">${p.testedCount}/${p.totalMarkers}</span></h4>
          <div class="gd-sub"><strong>${esc(p.tier)}</strong> — ${esc(p.summary)}</div>
          <ul class="gd-list">${p.actions.map(a => `<li>${esc(a)}</li>`).join('')}</ul>
          <div class="gd-sub" style="margin-top:8px;"><strong>Suggested Labs:</strong> ${esc(p.suggestedLabs.join(', '))}</div>
          <details class="gd-details">
            <summary>Markers & Blind Spots</summary>
            <div class="gd-sub" style="margin-top:6px;">${esc(p.blindSpots)}</div>
            <ul class="gd-list gd-mono">${p.markers.map(m => `<li>${esc(m.rsid)} (${esc(m.gene)}): ${esc(m.genotype)} — ${esc(m.label)}</li>`).join('')}</ul>
          </details>
        </div>
      `).join('')}
    </div>
  `;

  // 4. Ancestry, Archaic, Haplogroups & ROH
  containerEl.querySelector('#gd-pane-ancestry').innerHTML = `
    <div class="gd-grid">
      <div class="gd-card">
        <h4><span>Coarse Continental AIM Affinity</span><span class="gd-badge gd-b-average">${ancestry.testedAIMs}/${ancestry.totalAIMs} AIMs</span></h4>
        <div style="margin:10px 0;">${renderPcaSvg(ancestry)}</div>
        ${(ancestry.ranked || []).map(r => `
          <div class="gd-sub" style="display:flex;justify-content:space-between;"><span>${esc(r.label)}</span><strong>${esc(r.band)} (${esc(r.rangeLabel)})</strong></div>
          <div class="gd-bar-wrap"><div class="gd-bar-fill" style="width:${r.pct}%;background:${r.color};"></div></div>
        `).join('')}
        <div class="gd-sub" style="margin-top:8px;">${esc(ancestry.note)}</div>
      </div>
      <div class="gd-card">
        <h4><span>Haplogroups & Array QC</span><span class="gd-badge gd-b-average">${esc(haplo.inferredSex)}</span></h4>
        <div class="gd-sub" style="margin-bottom:10px;"><strong>Paternal Y-DNA:</strong> ${esc(haplo.yDNA.haplogroup)}<br/>${esc(haplo.yDNA.region)}</div>
        <div class="gd-sub" style="margin-bottom:10px;"><strong>Maternal mtDNA:</strong> ${esc(haplo.mtDNA.haplogroup)}<br/>${esc(haplo.mtDNA.region)}</div>
        <hr style="border:none;border-top:1px solid #2a2a3a;margin:10px 0;"/>
        <div class="gd-sub"><strong>Call Rate:</strong> ${roh.qc.callRatePct}% · <strong>Heterozygosity:</strong> ${roh.qc.heterozygosityPct}%</div>
        ${roh.available
          ? `<div class="gd-sub" style="margin-top:6px;"><strong>Runs of Homozygosity (ROH):</strong> ${roh.segmentCount} segments · ${roh.totalROHMb} Mb total (longest ${roh.longestMb} Mb) · F_ROH = ${roh.fROHPct}%<br/>${esc(roh.interpretation)}</div>`
          : `<div class="gd-sub" style="margin-top:6px;">${esc(roh.note)}</div>`}
      </div>
      <div class="gd-card">
        <h4><span>Neanderthal & Archaic Tag SNPs</span><span class="gd-badge gd-b-average">${archaic.neanderthalCopies}/${archaic.neanderthalMaxPossible} tag alleles</span></h4>
        <div class="gd-sub" style="margin-bottom:8px;">Detected <strong>${archaic.neanderthalCopies}</strong> Neanderthal tag alleles out of ${archaic.neanderthalMaxPossible} possible across ${archaic.neanderthalTested} tested loci. ${esc(archaic.note)}</div>
        <ul class="gd-list">
          ${archaic.findings.filter(f => f.tested).map(f => `
            <li><strong>${esc(f.title)}</strong> (<span class="gd-mono">${esc(f.rsid)}: ${esc(f.genotype)}</span>, ${f.copies}/2 ${esc(f.origin)}) — ${esc(f.effect)}</li>
          `).join('')}
        </ul>
      </div>
    </div>
  `;

  // 5. Partner / Family Compare Mode
  function renderComparePane(result = null) {
    const pane = containerEl.querySelector('#gd-pane-compare');
    pane.innerHTML = `
      <div class="gd-drop-mini" id="gdCompareDrop">
        <strong>Drop a 2nd raw DNA file (.txt, .csv, .vcf, .zip, .gz) to compare locally</strong>
        <div class="gd-sub">Computes IBS kinship, recessive carrier overlap alerts, and Punnett-square offspring trait probabilities.</div>
        <input type="file" id="gdCompareInput" accept=".txt,.csv,.tsv,.vcf,.zip,.gz" style="display:none;" />
      </div>
      ${result ? `
        <div class="gd-card" style="margin-bottom:14px;">
          <h4><span>Relatedness (IBS)</span><span class="gd-badge gd-b-average">${esc(result.kinship.estimatedRelationship)}</span></h4>
          <div class="gd-sub">Compared ${result.kinship.compared.toLocaleString()} SNPs · IBS0: ${result.kinship.ibs0Pct}% · IBS1: ${result.kinship.ibs1Pct}% · IBS2: ${result.kinship.ibs2Pct}%</div>
        </div>
        <div class="gd-grid">
          <div class="gd-card">
            <h4><span>Recessive Carrier Overlap</span><span class="gd-badge gd-b-${result.carrierScreening.sharedAlerts.length ? 'high' : 'normal'}">${result.carrierScreening.sharedAlerts.length} shared</span></h4>
            <div class="gd-sub" style="margin-bottom:8px;">${esc(result.carrierScreening.disclaimer)}</div>
            <ul class="gd-list">
              ${result.carrierScreening.allChecks.map(c => `
                <li><strong>${esc(c.gene)}</strong> (${esc(c.condition)}): ${esc(c['Person A'].genotype)} × ${esc(c['Person B'].genotype)} → <strong>${c.childHomozygousRiskPct}%</strong> homozygous risk</li>
              `).join('')}
            </ul>
          </div>
          <div class="gd-card">
            <h4><span>Offspring Trait Probabilities</span><span class="gd-badge gd-b-average">${result.offspringTraits.length} traits</span></h4>
            <ul class="gd-list">
              ${result.offspringTraits.map(t => `
                <li><strong>${esc(t.title)}</strong> (${esc(t.parentA)} × ${esc(t.parentB)}): ${t.outcomes.map(o => `${o.pct}% ${esc(o.label)}`).join(', ')}</li>
              `).join('')}
            </ul>
          </div>
        </div>
      ` : ''}
    `;
    const drop = pane.querySelector('#gdCompareDrop');
    const inp = pane.querySelector('#gdCompareInput');
    const handleSecond = async file => {
      const { text } = await readPossiblyCompressedText(file);
      const parsedB = parseRawGenomeText(text, { collectPositions: false });
      renderComparePane(compareGenomes(genome, parsedB));
    };
    drop.addEventListener('click', () => inp.click());
    drop.addEventListener('dragover', e => e.preventDefault());
    drop.addEventListener('drop', e => { e.preventDefault(); if (e.dataTransfer.files[0]) handleSecond(e.dataTransfer.files[0]); });
    inp.addEventListener('change', e => { if (e.target.files[0]) handleSecond(e.target.files[0]); });
  }
  renderComparePane();

  // 6. Privacy-Tiered LLM Distiller
  let distillTier = 'longevity';
  let includeSensitive = false;
  function renderDistillerPane() {
    const out = distillGenomeForLLM(genome, { tier: distillTier, includeSensitive, ancestryOverride: activeAncestry });
    const pane = containerEl.querySelector('#gd-pane-distiller');
    pane.innerHTML = `
      <div class="gd-row">
        ${['longevity','pharma','doctor','full'].map(t => `<button class="gd-btn ${t === distillTier ? 'gd-btn-primary' : ''}" data-tier="${t}">${t.toUpperCase()}</button>`).join('')}
        <label class="gd-sub" style="display:flex;align-items:center;gap:6px;cursor:pointer;">
          <input type="checkbox" id="gdSensitiveChk" ${includeSensitive ? 'checked' : ''} />
          Reveal Sensitive Clinical Findings (APOE, Clotting, Cancer)
        </label>
        <button class="gd-btn" id="gdCopyDistill">Copy Markdown (${out.charCount.toLocaleString()} chars)</button>
      </div>
      <pre class="gd-pre">${esc(out.markdown)}</pre>
    `;
    pane.querySelectorAll('[data-tier]').forEach(b => b.addEventListener('click', () => {
      distillTier = b.dataset.tier;
      renderDistillerPane();
    }));
    pane.querySelector('#gdSensitiveChk').addEventListener('change', e => {
      includeSensitive = e.target.checked;
      renderDistillerPane();
    });
    pane.querySelector('#gdCopyDistill').addEventListener('click', () => {
      navigator.clipboard?.writeText(out.markdown);
      const btn = pane.querySelector('#gdCopyDistill');
      btn.textContent = 'Copied!';
      setTimeout(() => { btn.textContent = `Copy Markdown (${out.charCount.toLocaleString()} chars)`; }, 1800);
    });
  }
  renderDistillerPane();

  // 7. Instant Any-rsID Lookup
  const lookupPane = containerEl.querySelector('#gd-pane-lookup');
  lookupPane.innerHTML = `
    <div class="gd-row">
      <input class="gd-input" id="gdRsidInput" placeholder="Enter one or more rsIDs (e.g. rs429358, rs1815739, rs4680)..." />
      <span class="gd-sub">Instant lookup across all ${Object.keys(genome.snps).length.toLocaleString()} loaded SNPs</span>
    </div>
    <div id="gdRsidResults" class="gd-grid"></div>
  `;
  lookupPane.querySelector('#gdRsidInput').addEventListener('input', e => {
    const tokens = e.target.value.toLowerCase().split(/[\s,;]+/).filter(Boolean);
    const outEl = lookupPane.querySelector('#gdRsidResults');
    if (!tokens.length) { outEl.innerHTML = ''; return; }
    const cards = tokens.slice(0, 25).map(tok => {
      const id = tok.startsWith('rs') || tok.startsWith('i') ? tok : `rs${tok}`;
      const gt = genome.snps[id];
      return `
        <div class="gd-card">
          <h4><span class="gd-mono">${esc(id)}</span><span class="gd-badge gd-b-${gt && gt !== '--' ? 'normal' : 'untested'}">${esc(gt || 'Not in file')}</span></h4>
          <div class="gd-sub">Reference links (only rsID, never your genotype):
            <a href="https://www.snpedia.com/index.php/${encodeURIComponent(id)}" target="_blank" rel="noopener" style="color:#818cf8;">SNPedia</a> ·
            <a href="https://www.ncbi.nlm.nih.gov/snp/${encodeURIComponent(id)}" target="_blank" rel="noopener" style="color:#818cf8;">dbSNP</a> ·
            <a href="https://www.ncbi.nlm.nih.gov/clinvar/?term=${encodeURIComponent(id)}" target="_blank" rel="noopener" style="color:#818cf8;">ClinVar</a>
          </div>
        </div>
      `;
    }).join('');
    outEl.innerHTML = cards;
  });
}
