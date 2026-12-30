#!/usr/bin/env node
/**
 * dna-mcp-server.mjs — Zero-dependency local stdio MCP server for personal genome files.
 *
 * Lets Claude Code, Codex, or Antigravity query your local 23andMe / AncestryDNA / VCF / .zip
 * file directly on-device without ever pasting 640k SNPs into context or uploading to any cloud.
 *
 * Usage:
 *   DNA_RAW_FILE=/path/to/genome.txt node mcp/dna-mcp-server.mjs
 *   (or pass path as CLI arg: node mcp/dna-mcp-server.mjs /path/to/genome.txt)
 */

import fs from 'node:fs/promises';
import readline from 'node:readline';
import {
  parseRawGenomeText,
  readPossiblyCompressedText,
  analyzePharmacogenomics,
  searchMedications,
  analyzeAncestry,
  analyzeArchaic,
  analyzeHaplogroups,
  analyzeROH,
  calculateBundledPRS,
  analyzeCompositePanels,
  distillGenomeForLLM,
  resolveAPOE,
} from '../modules/index.mjs';

const FILE_PATH = process.argv[2] || process.env.DNA_RAW_FILE || '';
let cachedGenome = null;
let cachedPath = null;

async function loadGenome(filePath = FILE_PATH) {
  const target = filePath || FILE_PATH;
  if (!target) {
    throw new Error('No DNA raw file configured. Set DNA_RAW_FILE env var or pass file_path argument.');
  }
  if (cachedGenome && cachedPath === target) return cachedGenome;
  const buf = await fs.readFile(target);
  const { text } = await readPossiblyCompressedText(buf, target);
  cachedGenome = parseRawGenomeText(text, { collectPositions: true });
  cachedPath = target;
  return cachedGenome;
}

const TOOLS = [
  {
    name: 'dna_summary',
    description: 'Get high-level QC, format, genome build, inferred sex, Y/mtDNA haplogroups, continental ancestry affinity, Neanderthal summary, and Runs of Homozygosity (ROH). Does NOT expose sensitive clinical markers.',
    inputSchema: {
      type: 'object',
      properties: { file_path: { type: 'string', description: 'Optional override path to raw DNA file (.txt, .csv, .vcf, .zip, .gz)' } },
    },
  },
  {
    name: 'dna_lookup_rsid',
    description: 'Look up exact genotypes for one or more rsIDs directly from the local raw genome file (600k+ SNPs).',
    inputSchema: {
      type: 'object',
      properties: {
        rsids: { type: 'array', items: { type: 'string' }, description: 'List of rsIDs to query, e.g. ["rs4680", "rs1815739"]' },
        file_path: { type: 'string' },
      },
      required: ['rsids'],
    },
  },
  {
    name: 'dna_check_medication',
    description: 'Check CPIC pharmacogenomic star-allele calls, chip blind spots, and medication guidance. Optionally filter by drug name, class, or gene.',
    inputSchema: {
      type: 'object',
      properties: {
        query: { type: 'string', description: 'Optional search filter (e.g. "statin", "codeine", "clopidogrel", "SSRI", "CYP2C19")' },
        file_path: { type: 'string' },
      },
    },
  },
  {
    name: 'dna_prs_summary',
    description: 'Compute ancestry-normalized Polygenic Risk Score (PRS) percentiles across bundled cardiovascular, metabolic, blood pressure, hair loss, and longevity models.',
    inputSchema: {
      type: 'object',
      properties: {
        ancestry: { type: 'string', enum: ['EUR', 'AFR', 'EAS', 'SAS', 'AMR'], description: 'Optional ancestry override (auto-detected from AIMs if omitted)' },
        file_path: { type: 'string' },
      },
    },
  },
  {
    name: 'dna_composite_panels',
    description: 'Run multi-marker pathway synthesis panels: Histamine (DAO/HNMT), Iron/HFE, Methylation Cycle, Macular Degeneration (AMD), Expanded Athletic/Tendon, and Vitamin D Pathway, including matching bloodwork labs.',
    inputSchema: {
      type: 'object',
      properties: { file_path: { type: 'string' } },
    },
  },
  {
    name: 'dna_distill_report',
    description: 'Generate a privacy-tiered Markdown summary (longevity, pharma, doctor, or full). Sensitive clinical markers (APOE, clotting, cancer) are withheld unless include_sensitive is explicitly true.',
    inputSchema: {
      type: 'object',
      properties: {
        tier: { type: 'string', enum: ['longevity', 'pharma', 'doctor', 'full'], default: 'longevity' },
        include_sensitive: { type: 'boolean', default: false },
        ancestry: { type: 'string', enum: ['EUR', 'AFR', 'EAS', 'SAS', 'AMR'] },
        file_path: { type: 'string' },
      },
    },
  },
];

async function handleToolCall(name, args = {}) {
  const genome = await loadGenome(args.file_path);

  if (name === 'dna_summary') {
    const ancestry = analyzeAncestry(genome);
    const haplogroups = analyzeHaplogroups(genome);
    const archaic = analyzeArchaic(genome);
    const roh = analyzeROH(genome);
    return {
      format: genome.format,
      build: genome.build,
      qc: genome.qc,
      ancestry: {
        testedAIMs: ancestry.testedAIMs,
        closestPopulation: ancestry.closestPopulation,
        closestCode: ancestry.closestCode,
        ranked: ancestry.ranked,
      },
      haplogroups,
      archaic: {
        neanderthalCopies: archaic.neanderthalCopies,
        neanderthalTested: archaic.neanderthalTested,
        neanderthalMaxPossible: archaic.neanderthalMaxPossible,
        note: archaic.note,
      },
      roh: {
        available: roh.available,
        segmentCount: roh.segmentCount,
        totalROHMb: roh.totalROHMb,
        longestMb: roh.longestMb,
        fROHPct: roh.fROHPct,
        interpretation: roh.interpretation,
      },
    };
  }

  if (name === 'dna_lookup_rsid') {
    const results = {};
    for (const raw of args.rsids || []) {
      const id = String(raw).trim();
      results[id] = genome.snps[id] ?? null;
    }
    const extra = {};
    if (args.rsids?.includes('rs429358') || args.rsids?.includes('rs7412')) {
      extra.apoeResolved = resolveAPOE(genome);
    }
    return { format: genome.format, build: genome.build, results, ...extra };
  }

  if (name === 'dna_check_medication') {
    const pgx = analyzePharmacogenomics(genome);
    const medications = args.query ? searchMedications(pgx, args.query) : pgx.medications;
    return {
      summary: pgx.summary,
      medications,
      genes: pgx.genes.map(g => ({
        gene: g.gene,
        diplotype: g.diplotype,
        phenotype: g.phenotype,
        coverage: `${g.testedCount}/${g.totalMarkers}`,
        blindSpots: g.blindSpots,
      })),
    };
  }

  if (name === 'dna_prs_summary') {
    const anc = args.ancestry || (analyzeAncestry(genome).closestCode || 'EUR');
    return calculateBundledPRS(genome, anc);
  }

  if (name === 'dna_composite_panels') {
    return { panels: analyzeCompositePanels(genome) };
  }

  if (name === 'dna_distill_report') {
    const res = distillGenomeForLLM(genome, {
      tier: args.tier || 'longevity',
      includeSensitive: Boolean(args.include_sensitive),
      ancestryOverride: args.ancestry || null,
    });
    return { tier: res.tier, includeSensitive: res.includeSensitive, ancestryUsed: res.ancestryUsed, markdown: res.markdown };
  }

  throw new Error(`Unknown tool: ${name}`);
}

function send(obj) {
  process.stdout.write(JSON.stringify(obj) + '\n');
}

const rl = readline.createInterface({ input: process.stdin, crlfDelay: Infinity });
rl.on('line', async line => {
  if (!line.trim()) return;
  let req;
  try {
    req = JSON.parse(line);
  } catch {
    return;
  }
  const { id, method, params } = req;

  try {
    if (method === 'initialize') {
      send({
        jsonrpc: '2.0',
        id,
        result: {
          protocolVersion: '2024-11-05',
          capabilities: { tools: {} },
          serverInfo: { name: 'genome-dashboard-local-mcp', version: '1.0.0' },
        },
      });
    } else if (method === 'notifications/initialized') {
      // no response required
    } else if (method === 'tools/list') {
      send({ jsonrpc: '2.0', id, result: { tools: TOOLS } });
    } else if (method === 'tools/call') {
      const data = await handleToolCall(params?.name, params?.arguments);
      send({
        jsonrpc: '2.0',
        id,
        result: {
          content: [{ type: 'text', text: JSON.stringify(data, null, 2) }],
        },
      });
    } else if (id !== undefined) {
      send({ jsonrpc: '2.0', id, error: { code: -32601, message: `Method not found: ${method}` } });
    }
  } catch (err) {
    if (id !== undefined) {
      send({
        jsonrpc: '2.0',
        id,
        result: {
          isError: true,
          content: [{ type: 'text', text: `Error: ${err.message}` }],
        },
      });
    }
  }
});
