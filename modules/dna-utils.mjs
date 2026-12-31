/**
 * dna-utils.mjs — Shared zero-dependency genomics utilities for browser + Node.js.
 * Handles allele normalization, strand orientation, multi-format parsing (incl. .zip & .gz),
 * and genome build inference without ever transmitting data over the network.
 */

export const COMPLEMENT = { A: 'T', T: 'A', C: 'G', G: 'C', I: 'I', D: 'D', '-': '-' };

export const VALID_CHROMS = new Set([
  '1','2','3','4','5','6','7','8','9','10','11','12',
  '13','14','15','16','17','18','19','20','21','22','X','Y','MT'
]);

/**
 * Normalize a genotype string: uppercase, trimmed, alleles sorted alphabetically.
 * Returns null for no-calls / invalid values.
 */
export function normalizeGenotype(raw) {
  if (!raw || typeof raw !== 'string') return null;
  const g = raw.trim().toUpperCase().replace(/[/|\s]/g, '');
  if (!g || g === '--' || g === '00' || g === '..' || g === 'NN' || g === '??' || g === 'NC') {
    return null;
  }
  if (!/^(?:[ACGT]{1,2}|[DI]{1,2})$/.test(g)) return null;
  return g.length === 2 ? (g[0] <= g[1] ? g : g[1] + g[0]) : g;
}

/**
 * Reverse-complement a 1- or 2-letter genotype on the opposite DNA strand.
 */
export function flipGenotype(genotype) {
  const g = normalizeGenotype(genotype);
  if (!g) return null;
  const flipped = [...g].map(a => COMPLEMENT[a] || a).join('');
  return flipped.length === 2 ? (flipped[0] <= flipped[1] ? flipped : flipped[1] + flipped[0]) : flipped;
}

/**
 * True if a SNP pair is palindromic (A/T or C/G), where strand flips cannot be distinguished
 * purely from allele letters without allele-frequency or coordinate alignment.
 */
export function isPalindromic(a1, a2) {
  const pair = [a1, a2].map(x => String(x || '').toUpperCase()).sort().join('');
  return pair === 'AT' || pair === 'CG';
}

/**
 * Count copies (0, 1, or 2) of `effectAllele` in `genotype`, with automatic strand-flip
 * alignment for non-palindromic SNPs when `otherAllele` is provided.
 * Returns `{ dosage: 0|1|2|null, flipped: boolean, ambiguous: boolean, genotype: string|null }`.
 */
export function countAllele(rawGenotype, effectAllele, otherAllele = null) {
  const g = normalizeGenotype(rawGenotype);
  if (!g) return { dosage: null, flipped: false, ambiguous: false, genotype: null };
  const eff = String(effectAllele).toUpperCase();
  const oth = otherAllele ? String(otherAllele).toUpperCase() : null;

  // Hemizygous calls (X/Y/MT) have length 1
  const alleles = [...g];

  if (oth) {
    const allowed = new Set([eff, oth]);
    if (alleles.every(a => allowed.has(a))) {
      const dosage = alleles.filter(a => a === eff).length;
      return { dosage, flipped: false, ambiguous: isPalindromic(eff, oth), genotype: g };
    }
    // Try strand flip only if not palindromic
    if (!isPalindromic(eff, oth)) {
      const fg = flipGenotype(g);
      const falleles = [...fg];
      if (falleles.every(a => allowed.has(a))) {
        const dosage = falleles.filter(a => a === eff).length;
        return { dosage, flipped: true, ambiguous: false, genotype: fg };
      }
    }
    return { dosage: null, flipped: false, ambiguous: false, genotype: g };
  }

  const dosage = alleles.filter(a => a === eff).length;
  return { dosage, flipped: false, ambiguous: false, genotype: g };
}

/**
 * Normalize chromosome identifier across 23andMe, AncestryDNA (23=X, 24=Y, 25=PAR/X, 26=MT), and VCF.
 */
export function normalizeChrom(name, isAncestry = false) {
  if (!name) return null;
  const id = String(name).trim().toUpperCase().replace(/^CHR/, '');
  if (id === 'M' || id === 'MT' || id === 'MITO') return 'MT';
  if (isAncestry || id === '23' || id === '24' || id === '25' || id === '26') {
    const map = { '23': 'X', '24': 'Y', '25': 'X', '26': 'MT' };
    if (map[id]) return map[id];
  }
  return VALID_CHROMS.has(id) ? id : null;
}

/**
 * Accept either a raw `{ rs123: 'AG' }` map or a full parsed object `{ snps, positions, ... }`.
 */
export function extractGenome(input) {
  if (!input || typeof input !== 'object') {
    return { snps: {}, positions: null, yCalls: null, mtCalls: null, chrCounts: {}, totalSNPs: 0, format: 'Unknown', build: 37 };
  }
  if (input.snps && typeof input.snps === 'object') {
    return {
      snps: input.snps,
      positions: input.positions || null,
      yCalls: input.yCalls || null,
      mtCalls: input.mtCalls || null,
      chrCounts: input.chrCounts || {},
      totalSNPs: input.totalSNPs || Object.keys(input.snps).length,
      format: input.format || 'Unknown',
      build: input.build || 37,
    };
  }
  return {
    snps: input,
    positions: null,
    yCalls: null,
    mtCalls: null,
    chrCounts: {},
    totalSNPs: Object.keys(input).length,
    format: 'Map',
    build: 37,
  };
}

/**
 * Pure JS/WebStreams gzip decompression (works in modern browsers & Node 18+).
 */
export async function gunzipBytes(bytes) {
  const ds = new DecompressionStream('gzip');
  const stream = new Blob([bytes]).stream().pipeThrough(ds);
  const buf = await new Response(stream).arrayBuffer();
  return new Uint8Array(buf);
}

/**
 * Minimal zero-dependency PKZIP reader (supports Stored method 0 and Deflate method 8 via DecompressionStream).
 * Extracts the largest text/vcf/csv/tsv entry from a 23andMe / AncestryDNA / MyHeritage / PGS Catalog .zip file.
 */
export async function extractFirstTextFromZip(arrayBuffer) {
  const u8 = arrayBuffer instanceof Uint8Array ? arrayBuffer : new Uint8Array(arrayBuffer);
  const dv = new DataView(u8.buffer, u8.byteOffset, u8.byteLength);

  // Locate End of Central Directory (EOCD) signature 0x06054b50 from the end
  let eocdOffset = -1;
  const minPos = Math.max(0, u8.length - 65557);
  for (let i = u8.length - 22; i >= minPos; i--) {
    if (dv.getUint32(i, true) === 0x06054b50) {
      eocdOffset = i;
      break;
    }
  }
  if (eocdOffset === -1) throw new Error('Invalid ZIP archive (missing EOCD signature).');

  const cdEntries = dv.getUint16(eocdOffset + 10, true);
  const cdOffset = dv.getUint32(eocdOffset + 16, true);
  const dec = new TextDecoder('utf-8');

  const candidates = [];
  let pos = cdOffset;
  for (let i = 0; i < cdEntries; i++) {
    if (dv.getUint32(pos, true) !== 0x02014b50) break;
    const method = dv.getUint16(pos + 10, true);
    const compSize = dv.getUint32(pos + 20, true);
    const uncompSize = dv.getUint32(pos + 24, true);
    const nameLen = dv.getUint16(pos + 28, true);
    const extraLen = dv.getUint16(pos + 30, true);
    const commentLen = dv.getUint16(pos + 32, true);
    const localHeaderOffset = dv.getUint32(pos + 42, true);
    const name = dec.decode(u8.subarray(pos + 46, pos + 46 + nameLen));
    pos += 46 + nameLen + extraLen + commentLen;

    if (!name.endsWith('/') && !name.startsWith('__MACOSX/')) {
      candidates.push({ name, method, compSize, uncompSize, localHeaderOffset });
    }
  }
  if (!candidates.length) throw new Error('ZIP archive contains no readable files.');

  // Prefer largest .txt / .csv / .tsv / .vcf file
  candidates.sort((a, b) => {
    const score = c => /\.(txt|tsv|csv|vcf)$/i.test(c.name) ? 1 : 0;
    return (score(b) - score(a)) || (b.uncompSize - a.uncompSize);
  });
  const entry = candidates[0];

  const lh = entry.localHeaderOffset;
  if (dv.getUint32(lh, true) !== 0x04034b50) throw new Error('Corrupt ZIP local file header.');
  const lhNameLen = dv.getUint16(lh + 26, true);
  const lhExtraLen = dv.getUint16(lh + 28, true);
  const dataStart = lh + 30 + lhNameLen + lhExtraLen;
  const compData = u8.subarray(dataStart, dataStart + entry.compSize);

  let rawBytes;
  if (entry.method === 0) {
    rawBytes = compData;
  } else if (entry.method === 8) {
    const ds = new DecompressionStream('deflate-raw');
    const stream = new Blob([compData]).stream().pipeThrough(ds);
    rawBytes = new Uint8Array(await new Response(stream).arrayBuffer());
  } else {
    throw new Error(`Unsupported ZIP compression method: ${entry.method}`);
  }
  return { filename: entry.name, text: dec.decode(rawBytes) };
}

/**
 * Read a File/Blob or ArrayBuffer that may be plain text, .gz, or .zip into UTF-8 text.
 */
export async function readPossiblyCompressedText(fileOrBuffer, filename = '') {
  let bytes;
  let name = filename;
  if (fileOrBuffer instanceof ArrayBuffer) {
    bytes = new Uint8Array(fileOrBuffer);
  } else if (ArrayBuffer.isView(fileOrBuffer)) {
    bytes = new Uint8Array(fileOrBuffer.buffer, fileOrBuffer.byteOffset, fileOrBuffer.byteLength);
  } else if (typeof fileOrBuffer === 'string') {
    return { filename: name || 'input.txt', text: fileOrBuffer };
  } else if (fileOrBuffer && typeof fileOrBuffer.arrayBuffer === 'function') {
    name = name || fileOrBuffer.name || '';
    bytes = new Uint8Array(await fileOrBuffer.arrayBuffer());
  } else {
    throw new Error('Unsupported input type for genome file.');
  }

  // Magic byte detection: PKZIP (50 4B 03 04) or GZIP (1F 8B)
  if (bytes.length >= 4 && bytes[0] === 0x50 && bytes[1] === 0x4b && bytes[2] === 0x03 && bytes[3] === 0x04) {
    return extractFirstTextFromZip(bytes);
  }
  if (bytes.length >= 2 && bytes[0] === 0x1f && bytes[1] === 0x8b) {
    const out = await gunzipBytes(bytes);
    return { filename: name.replace(/\.gz$/i, ''), text: new TextDecoder('utf-8').decode(out) };
  }
  return { filename: name || 'genome.txt', text: new TextDecoder('utf-8').decode(bytes) };
}

/**
 * Universal, bug-fixed genome text parser (23andMe, AncestryDNA 5-col TSV/CSV,
 * MyHeritage, FTDNA/LivingDNA, Genes for Good, VCF).
 * Preserves per-chromosome positions (needed for ROH & coordinate matching) while keeping
 * the same `{ snps, chrCounts, totalSNPs, format, build, qc, positions }` shape.
 */
export function parseRawGenomeText(text, { collectPositions = true } = {}) {
  const snps = {};
  const chrCounts = {};
  const positions = collectPositions ? {} : null;
  const yCalls = {};
  const mtCalls = {};

  const intro = text.slice(0, 6000);
  const introLower = intro.toLowerCase();
  const isVcf = /^##fileformat=vcf|^#chrom\s+pos/im.test(intro);
  const isAncestryHint = introLower.includes('ancestrydna') || /allele\s*1[\t", ]+allele\s*2/i.test(intro);
  const is23andMeHint = introLower.includes('23andme');
  const isMyHeritageHint = introLower.includes('myheritage') || /rsid,\s*chromosome,\s*position,\s*result/i.test(intro);
  const isFtdnaHint = introLower.includes('familytreedna') || introLower.includes('ftdna');

  // Infer reference build from header metadata
  const buildMatches = [...intro.matchAll(/(?:GRCh|build\s*|hg)(19|37|38)\b/ig)].map(m => (m[1] === '38' ? 38 : 37));
  const uniqueBuilds = [...new Set(buildMatches)];
  const build = uniqueBuilds.length === 1 ? uniqueBuilds[0] : (isVcf ? 0 : 37);

  let format = isVcf ? 'VCF'
    : is23andMeHint ? '23andMe'
    : isAncestryHint ? 'AncestryDNA'
    : isMyHeritageHint ? 'MyHeritage'
    : isFtdnaHint ? 'FamilyTreeDNA'
    : 'Unknown';

  let totalSNPs = 0;
  let calledSNPs = 0;
  let noCalls = 0;
  let hetCount = 0;
  let homCount = 0;

  const lines = text.split(/\r?\n/);
  for (let i = 0; i < lines.length; i++) {
    const raw = lines[i];
    if (!raw) continue;
    const trimmed = raw.trim();
    if (!trimmed || trimmed.startsWith('#') || trimmed.startsWith('//')) continue;
    if (/^"?rsid"?[\t,]/i.test(trimmed)) continue;

    let rsid, chrRaw, posNum, gtRaw;

    if (isVcf) {
      const cols = trimmed.split('\t');
      if (cols.length < 10) continue;
      chrRaw = cols[0];
      posNum = parseInt(cols[1], 10);
      rsid = cols[2];
      const ref = cols[3];
      const alt = cols[4];
      const filter = cols[6];
      if (!rsid || !rsid.startsWith('rs')) continue;
      if (filter !== 'PASS' && filter !== '.') continue;
      if (alt.includes(',') || ref.length !== 1 || (alt !== '.' && alt.length !== 1)) continue;
      const fmt = cols[8].split(':');
      const gtIdx = fmt.indexOf('GT');
      if (gtIdx === -1) continue;
      const samp = cols[9].split(':')[gtIdx] || '';
      if (!samp || samp.includes('.')) {
        gtRaw = '--';
      } else {
        const parts = samp.split(/[|/]/);
        const map = { '0': ref, '1': alt };
        gtRaw = parts.map(p => map[p] || '').join('');
      }
    } else {
      const delim = trimmed.includes('\t') ? '\t' : ',';
      const cols = trimmed.split(delim);
      if (cols.length < 4) continue;
      rsid = cols[0].trim().replace(/^"|"$/g, '');
      if (!rsid.startsWith('rs') && !rsid.startsWith('i')) continue;
      chrRaw = cols[1].trim().replace(/^"|"$/g, '');
      posNum = parseInt(cols[2].trim().replace(/^"|"$/g, ''), 10);

      if (cols.length >= 5) {
        const a1 = cols[3].trim().replace(/^"|"$/g, '');
        const a2 = cols[4].trim().replace(/^"|"$/g, '');
        gtRaw = a1 + a2;
        if (format === 'Unknown') format = delim === '\t' ? 'AncestryDNA' : 'FamilyTreeDNA';
      } else {
        gtRaw = cols[3].trim().replace(/^"|"$/g, '');
        if (format === 'Unknown') format = delim === '\t' ? '23andMe' : 'MyHeritage';
      }
    }

    const chr = normalizeChrom(chrRaw, format === 'AncestryDNA' || isAncestryHint);
    if (!chr) continue;

    const gt = normalizeGenotype(gtRaw);
    totalSNPs++;
    chrCounts[chr] = (chrCounts[chr] || 0) + 1;

    if (!gt) {
      snps[rsid] = '--';
      noCalls++;
      continue;
    }

    snps[rsid] = gt;
    calledSNPs++;

    // Record haploid Y and MT calls by coordinate (enables exact ISOGG / PhyloTree rCRS calling without retired rsIDs)
    if (chr === 'Y' && Number.isFinite(posNum)) {
      if (gt.length === 1 || gt[0] === gt[1]) yCalls[posNum] = gt[0];
    } else if (chr === 'MT' && Number.isFinite(posNum)) {
      if (gt.length === 1 || gt[0] === gt[1]) mtCalls[posNum] = gt[0];
    }

    // Track autosomal heterozygosity & positions for ROH / QC
    if (chr !== 'X' && chr !== 'Y' && chr !== 'MT' && gt.length === 2) {
      if (gt[0] === gt[1]) homCount++;
      else hetCount++;
      if (positions && Number.isFinite(posNum)) {
        if (!positions[chr]) positions[chr] = [];
        positions[chr].push([posNum, gt[0] === gt[1] ? 0 : 1]); // [bp, isHet]
      }
    }
  }

  return {
    snps,
    chrCounts,
    positions,
    yCalls,
    mtCalls,
    totalSNPs,
    format,
    build,
    qc: {
      totalSNPs,
      calledSNPs,
      noCalls,
      callRate: totalSNPs ? +(calledSNPs / totalSNPs).toFixed(4) : 0,
      autosomalHetRate: (hetCount + homCount) ? +(hetCount / (hetCount + homCount)).toFixed(4) : 0,
      hetCount,
      homCount,
    },
  };
}
