# Genome Dashboard — Extended Modules & Local MCP Integration

These modules live cleanly outside `index.html` so they don't collide with ongoing parser/bug fixes. Zero external dependencies, 100% client-side, compatible with `connect-src 'none'` CSP.

## 1. Wiring into `index.html` (2 lines)

Add a mount container inside `#dashboard` (e.g. right below `#supplementSection`):

```html
<div id="extendedPanels"></div>
```

Then inside `renderDashboard(data)` (or a `<script type="module">` block once `data` is ready):

```html
<script type="module">
  import { mountExtendedPanels } from './modules/ui-extensions.mjs';
  // Call whenever dashboard renders with the full parsed genome object:
  window.mountExtendedPanels = mountExtendedPanels;
</script>
```

And at the end of `renderDashboard(data)`:

```js
if (window.mountExtendedPanels) {
  window.mountExtendedPanels(document.getElementById('extendedPanels'), data);
}
```

> **Note for `.zip` / `.vcf.gz` & ROH:** If `handleFile(file)` uses `readPossiblyCompressedText(file)` and `parseRawGenomeText(text)` from `./modules/dna-utils.mjs`, users can drag-and-drop raw `.zip` / `.vcf.gz` exports directly and get full positional Runs of Homozygosity (ROH).

## 2. Local MCP Server (for Claude Code / Codex / Antigravity)

Run directly with Node 18+ (zero `npm install` needed):

```json
{
  "mcpServers": {
    "local-dna": {
      "command": "node",
      "args": ["/mnt/f/genome/genome-dashboard/mcp/dna-mcp-server.mjs"],
      "env": {
        "DNA_RAW_FILE": "/path/to/your/genome_raw.txt"
      }
    }
  }
}
```

Tools exposed locally: `dna_summary`, `dna_lookup_rsid`, `dna_check_medication`, `dna_prs_summary`, `dna_composite_panels`, `dna_distill_report`.

## 3. Running Automated Tests

```bash
node --test tests/test-modules.mjs
```
