#!/usr/bin/env python3
"""
AgBioData MCP - web demo: SWITCHED OFF and unsupported (spec 015).

The periodic review of 2026-12-17 found it reads a result shape the tools no
longer return and inserts upstream text into the page unescaped. It refuses
to start, and answers 503 to every request, unless
AGBIODATA_ENABLE_UNSUPPORTED=1 is set. The code is kept.
"""

import os
import sys
from typing import Optional

# Add source paths
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "src", "adapters"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "src", "core"))

import uvicorn
from fastapi import FastAPI
from fastapi.responses import HTMLResponse, JSONResponse

# Import the MCP server - all queries go through this
from mcp_server import AgBioDataMCP

app = FastAPI(title="AgBioData MCP Server Demo")

# Refuse every request unless opted in, however the app is served (spec 015).
from src.api._guard import OptInGuard  # noqa: E402

app.add_middleware(OptInGuard, component="web demo")

# Create MCP server instance - this is what Claude would use
mcp = AgBioDataMCP()

HTML_TEMPLATE = """
<!DOCTYPE html>
<html>
<head>
    <title>AgBioData MCP Server Demo</title>
    <style>
        * { box-sizing: border-box; }
        body {
            font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif;
            max-width: 1100px;
            margin: 0 auto;
            padding: 20px;
            background: linear-gradient(135deg, #f5f7fa 0%, #e4e8ec 100%);
            min-height: 100vh;
        }

        .header {
            text-align: center;
            padding: 30px 0;
            border-bottom: 3px solid #2c5530;
            margin-bottom: 30px;
        }
        .header h1 { color: #2c5530; margin: 0; font-size: 2.2em; }
        .header .subtitle { color: #666; font-size: 1.1em; margin-top: 10px; }
        .mcp-badge {
            display: inline-block;
            background: #2c5530;
            color: white;
            padding: 5px 15px;
            border-radius: 20px;
            font-size: 0.9em;
            margin-top: 10px;
        }

        .search-section {
            background: white;
            border-radius: 12px;
            padding: 25px;
            margin-bottom: 30px;
            box-shadow: 0 4px 15px rgba(0,0,0,0.1);
        }
        .search-section h2 { color: #2c5530; margin-top: 0; }

        .search-box {
            display: flex;
            gap: 15px;
            margin: 20px 0;
        }
        .search-box input {
            flex: 1;
            padding: 15px 20px;
            border: 2px solid #ddd;
            border-radius: 8px;
            font-size: 16px;
        }
        .search-box input:focus { outline: none; border-color: #4a9; }
        .search-box button {
            padding: 15px 30px;
            background: #2c5530;
            color: white;
            border: none;
            border-radius: 8px;
            font-size: 16px;
            cursor: pointer;
        }
        .search-box button:hover { background: #3a7040; }
        .search-box button:disabled { background: #999; }

        .example-queries {
            margin-top: 15px;
            color: #666;
            font-size: 14px;
        }
        .example-queries span {
            background: #f0f0f0;
            padding: 4px 10px;
            border-radius: 4px;
            margin: 0 5px;
            cursor: pointer;
        }
        .example-queries span:hover { background: #e0e0e0; }

        .results-container { display: none; }
        .results-container.visible { display: block; }

        .loading {
            text-align: center;
            padding: 40px;
            color: #666;
        }
        .loading .spinner {
            width: 40px;
            height: 40px;
            border: 4px solid #f0f0f0;
            border-top: 4px solid #2c5530;
            border-radius: 50%;
            animation: spin 1s linear infinite;
            margin: 0 auto 20px;
        }
        @keyframes spin {
            0% { transform: rotate(0deg); }
            100% { transform: rotate(360deg); }
        }

        .summary-banner {
            background: linear-gradient(135deg, #2c5530 0%, #4a9 100%);
            color: white;
            border-radius: 12px;
            padding: 20px 25px;
            margin-bottom: 20px;
            display: flex;
            justify-content: space-between;
            align-items: center;
            flex-wrap: wrap;
            gap: 15px;
        }
        .summary-banner h3 { margin: 0; }
        .summary-stats { display: flex; gap: 30px; }
        .stat { text-align: center; }
        .stat .number { font-size: 1.8em; font-weight: bold; }
        .stat .label { font-size: 0.85em; opacity: 0.9; }

        .db-result-card {
            background: white;
            border-radius: 12px;
            margin-bottom: 20px;
            box-shadow: 0 4px 15px rgba(0,0,0,0.1);
            overflow: hidden;
        }
        .db-result-header {
            padding: 15px 20px;
            display: flex;
            justify-content: space-between;
            align-items: center;
            border-bottom: 1px solid #eee;
        }
        .db-result-header h3 { margin: 0; display: flex; align-items: center; gap: 10px; }
        .db-badge {
            font-size: 11px;
            padding: 3px 10px;
            border-radius: 20px;
            font-weight: normal;
        }
        .db-badge.soybase { background: #e8f5e9; color: #2e7d32; }
        .db-badge.ensembl { background: #e3f2fd; color: #1565c0; }
        .db-badge.grin { background: #fff3e0; color: #e65100; }
        .db-badge.eva { background: #f3e5f5; color: #7b1fa2; }
        .db-badge.panther { background: #fce4ec; color: #c2185b; }

        .db-result-content { padding: 20px; }
        .db-result-content.empty {
            color: #999;
            font-style: italic;
            text-align: center;
            padding: 30px;
        }

        .result-item {
            background: #f8f9fa;
            border-radius: 8px;
            padding: 15px;
            margin-bottom: 12px;
            border-left: 4px solid #4a9;
        }
        .result-item:last-child { margin-bottom: 0; }
        .result-item-header {
            display: flex;
            justify-content: space-between;
            align-items: flex-start;
            margin-bottom: 8px;
        }
        .result-item-id {
            font-weight: bold;
            color: #2c5530;
            font-size: 1.05em;
        }
        .result-item-link {
            font-size: 13px;
            color: #1976d2;
            text-decoration: none;
            display: flex;
            align-items: center;
            gap: 4px;
        }
        .result-item-link:hover { text-decoration: underline; }
        .result-item-link svg { width: 14px; height: 14px; }
        .result-item-name {
            color: #555;
            font-weight: 500;
            margin-bottom: 5px;
        }
        .result-item-desc {
            color: #666;
            font-size: 0.9em;
            line-height: 1.5;
        }
        .result-item-meta {
            margin-top: 8px;
            font-size: 0.85em;
            color: #888;
        }
        .result-item-meta span {
            margin-right: 15px;
        }

        .ortholog-grid {
            display: grid;
            grid-template-columns: repeat(auto-fill, minmax(250px, 1fr));
            gap: 12px;
        }
        .ortholog-item {
            background: #f8f9fa;
            padding: 12px 15px;
            border-radius: 8px;
            display: flex;
            justify-content: space-between;
            align-items: center;
        }
        .ortholog-species { color: #666; font-size: 0.9em; }
        .ortholog-id { font-weight: bold; color: #2c5530; }

        .tools-section {
            background: white;
            border-radius: 12px;
            padding: 25px;
            margin-bottom: 30px;
            box-shadow: 0 4px 15px rgba(0,0,0,0.1);
        }
        .tools-section h2 { color: #2c5530; margin-top: 0; }
        .tool-grid {
            display: grid;
            grid-template-columns: repeat(auto-fill, minmax(300px, 1fr));
            gap: 15px;
        }
        .tool-card {
            background: #f8f9fa;
            border-radius: 8px;
            padding: 15px;
            border-left: 4px solid #4a9;
        }
        .tool-card h4 { margin: 0 0 8px 0; color: #2c5530; }
        .tool-card p { margin: 0; color: #666; font-size: 0.9em; }

        .config-box {
            background: #fff3e0;
            border: 1px solid #ff9800;
            border-radius: 8px;
            padding: 15px;
            margin-top: 20px;
        }
        .config-box h4 { margin: 0 0 10px 0; color: #e65100; }
        .config-box pre {
            background: #1e1e1e;
            color: #d4d4d4;
            padding: 15px;
            border-radius: 5px;
            font-size: 12px;
            overflow-x: auto;
            margin: 0;
        }

        .connected-dbs {
            background: white;
            border-radius: 12px;
            padding: 25px;
            box-shadow: 0 4px 15px rgba(0,0,0,0.1);
        }
        .connected-dbs h3 { color: #2c5530; margin-top: 0; }
        .db-grid {
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(200px, 1fr));
            gap: 15px;
        }
        .db-status-card {
            background: #f8f9fa;
            padding: 15px;
            border-radius: 8px;
            text-align: center;
        }
        .db-status-card .name { font-weight: bold; color: #333; }
        .db-status-card .desc { font-size: 13px; color: #666; margin-top: 5px; }
        .status-dot {
            width: 10px;
            height: 10px;
            border-radius: 50%;
            display: inline-block;
            margin-right: 5px;
        }
        .status-dot.online { background: #22c55e; }
        .status-dot.offline { background: #ef4444; }
        .status-dot.checking { background: #fbbf24; }
    </style>
</head>
<body>
    <div class="header">
        <h1>AgBioData MCP Server</h1>
        <div class="subtitle">Model Context Protocol server for agricultural databases</div>
        <div class="mcp-badge">All queries go through MCP Server</div>
    </div>

    <div class="search-section">
        <h2>Federated Search</h2>
        <p>Search across all agricultural databases with a single query:</p>
        <div class="search-box">
            <input type="text" id="search-input" placeholder="Enter gene name, ID, or keyword (e.g., DREB1 soybean, drought tolerance maize)">
            <button id="search-btn" onclick="runSearch()">Search All Databases</button>
        </div>
        <div class="example-queries">
            Try:
            <span onclick="setQuery('DREB1 soybean')">DREB1 soybean</span>
            <span onclick="setQuery('drought tolerance maize')">drought tolerance maize</span>
            <span onclick="setQuery('Zm00001eb000010')">Zm00001eb000010</span>
            <span onclick="setQuery('flowering time wheat')">flowering time wheat</span>
        </div>
    </div>

    <div id="results-container" class="results-container"></div>

    <div class="tools-section">
        <h2>Available MCP Tools</h2>
        <p style="color: #666; margin-bottom: 20px;">These tools are available to Claude when this server is configured as an MCP server:</p>
        <div class="tool-grid">
            <div class="tool-card">
                <h4>search_genes</h4>
                <p>Search SoyBase for genes by name, symbol, or keyword</p>
            </div>
            <div class="tool-card">
                <h4>lookup_gene</h4>
                <p>Get detailed gene info from Ensembl Plants by ID</p>
            </div>
            <div class="tool-card">
                <h4>find_orthologs</h4>
                <p>Find orthologous genes across species via Ensembl Compara</p>
            </div>
            <div class="tool-card">
                <h4>search_germplasm</h4>
                <p>Links to USDA GRIN for a taxon (automated search unavailable)</p>
            </div>
            <div class="tool-card">
                <h4>search_variant_studies</h4>
                <p>Find SNP/GWAS studies in the European Variation Archive</p>
            </div>
            <div class="tool-card">
                <h4>federated_search</h4>
                <p>Search ALL databases with a single query</p>
            </div>
        </div>

        <div class="config-box">
            <h4>Configure for Claude Desktop</h4>
            <p style="margin: 0 0 10px 0; font-size: 0.9em;">Add this to your <code>claude_desktop_config.json</code>:</p>
            <pre>{
  "mcpServers": {
    "agbiodata": {
      "command": "python3",
      "args": ["FULL_PATH_TO/mcp_server.py"]
    }
  }
}</pre>
        </div>
    </div>

    <div class="connected-dbs">
        <h3>Connected Databases</h3>
        <div class="db-grid">
            <div class="db-status-card">
                <div class="name"><span class="status-dot checking" id="dot-soybase"></span>SoyBase</div>
                <div class="desc">Soybean genomics & genetics</div>
            </div>
            <div class="db-status-card">
                <div class="name"><span class="status-dot checking" id="dot-ensembl"></span>Ensembl Plants</div>
                <div class="desc">Plant genome browser</div>
            </div>
            <div class="db-status-card">
                <div class="name"><span class="status-dot checking" id="dot-eva"></span>EVA</div>
                <div class="desc">Variant archive</div>
            </div>
            <div class="db-status-card">
                <div class="name"><span class="status-dot checking" id="dot-grin"></span>GRIN</div>
                <div class="desc">Germplasm resources</div>
            </div>
        </div>
    </div>

    <script>
        const EXTERNAL_LINK_ICON = '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 20 20" fill="currentColor"><path fill-rule="evenodd" d="M4.25 5.5a.75.75 0 00-.75.75v8.5c0 .414.336.75.75.75h8.5a.75.75 0 00.75-.75v-4a.75.75 0 011.5 0v4A2.25 2.25 0 0112.75 17h-8.5A2.25 2.25 0 012 14.75v-8.5A2.25 2.25 0 014.25 4h5a.75.75 0 010 1.5h-5z" clip-rule="evenodd" /><path fill-rule="evenodd" d="M6.194 12.753a.75.75 0 001.06.053L16.5 4.44v2.81a.75.75 0 001.5 0v-4.5a.75.75 0 00-.75-.75h-4.5a.75.75 0 000 1.5h2.553l-9.056 8.194a.75.75 0 00-.053 1.06z" clip-rule="evenodd" /></svg>';

        function setQuery(q) {
            document.getElementById('search-input').value = q;
        }

        function getExternalLink(database, id, type) {
            // Generate external links based on database and ID
            if (database === 'soybase' || type === 'soybase') {
                // SoyBase gene link
                if (id.toLowerCase().startsWith('glyma')) {
                    return `https://www.soybase.org/sbt/search/search_results.php?category=FeatureName&version=Glyma2.0&search_term=${id}`;
                }
                return `https://mines.legumeinfo.org/glycinemine/report.do?id=${id}`;
            }
            if (database === 'ensembl' || type === 'ensembl') {
                // Ensembl Plants gene link
                const species = id.toLowerCase().startsWith('zm') ? 'zea_mays' :
                               id.toLowerCase().startsWith('at') ? 'arabidopsis_thaliana' :
                               id.toLowerCase().startsWith('os') ? 'oryza_sativa' : 'zea_mays';
                return `https://plants.ensembl.org/${species}/Gene/Summary?g=${id}`;
            }
            if (database === 'grin' || type === 'grin') {
                // GRIN accession link
                return `https://npgsweb.ars-grin.gov/gringlobal/search`;
            }
            if (database === 'eva' || type === 'eva') {
                // EVA study link
                return `https://www.ebi.ac.uk/eva/?eva-study=${id}`;
            }
            return null;
        }

        async function runSearch() {
            const query = document.getElementById('search-input').value.trim();
            if (!query) {
                alert('Please enter a search term');
                return;
            }

            const btn = document.getElementById('search-btn');
            btn.disabled = true;
            btn.textContent = 'Searching...';

            const container = document.getElementById('results-container');
            container.className = 'results-container visible';
            container.innerHTML = '<div class="loading"><div class="spinner"></div><p>Searching databases via MCP server...</p></div>';

            try {
                const response = await fetch('/api/mcp/federated_search', {
                    method: 'POST',
                    headers: {'Content-Type': 'application/json'},
                    body: JSON.stringify({query: query})
                });
                const data = await response.json();
                renderResults(query, data);
            } catch (e) {
                container.innerHTML = '<div class="db-result-card"><div class="db-result-content empty">Error: ' + e.message + '</div></div>';
            } finally {
                btn.disabled = false;
                btn.textContent = 'Search All Databases';
            }
        }

        function renderResults(query, data) {
            const container = document.getElementById('results-container');
            let html = '';

            // Count results
            const soybaseCount = data.databases?.soybase?.count || 0;
            const ensemblFound = data.databases?.ensembl?.found ? 1 : 0;
            const grinCount = data.databases?.grin?.total_available || 0;
            const evaCount = data.databases?.eva?.count || 0;
            const totalResults = soybaseCount + ensemblFound + grinCount + evaCount;
            const dbsWithResults = (soybaseCount > 0 ? 1 : 0) + ensemblFound + (grinCount > 0 ? 1 : 0) + (evaCount > 0 ? 1 : 0);

            // Summary banner
            html += `
                <div class="summary-banner">
                    <h3>Results for "${query}"</h3>
                    <div class="summary-stats">
                        <div class="stat">
                            <div class="number">4</div>
                            <div class="label">Databases Searched</div>
                        </div>
                        <div class="stat">
                            <div class="number">${dbsWithResults}</div>
                            <div class="label">Had Results</div>
                        </div>
                    </div>
                </div>
            `;

            // Orthologs section (if found)
            if (data.orthologs?.found) {
                html += `
                    <div class="db-result-card">
                        <div class="db-result-header">
                            <h3><span class="db-badge panther">Ensembl Compara</span> Cross-Species Orthologs</h3>
                        </div>
                        <div class="db-result-content">
                            <p style="margin: 0 0 15px 0; color: #666;">This gene has orthologs in other species:</p>
                            <div class="ortholog-grid">
                `;
                for (const orth of data.orthologs.orthologs || []) {
                    const link = getExternalLink('ensembl', orth.gene_id, 'ensembl');
                    html += `
                        <div class="ortholog-item">
                            <span class="ortholog-species">${orth.species}</span>
                            <span class="ortholog-id">
                                ${link ? `<a href="${link}" target="_blank" class="result-item-link">${orth.gene_id} ${EXTERNAL_LINK_ICON}</a>` : orth.gene_id}
                            </span>
                        </div>
                    `;
                }
                html += '</div></div></div>';
            }

            // SoyBase results
            html += `
                <div class="db-result-card">
                    <div class="db-result-header">
                        <h3><span class="db-badge soybase">SoyBase</span> Gene Search Results</h3>
                        <span style="color: #666; font-size: 0.9em;">${soybaseCount} genes found</span>
                    </div>
            `;
            if (data.databases?.soybase?.genes?.length > 0) {
                html += '<div class="db-result-content">';
                for (const gene of data.databases.soybase.genes) {
                    const link = getExternalLink('soybase', gene.id, 'soybase');
                    html += `
                        <div class="result-item">
                            <div class="result-item-header">
                                <span class="result-item-id">${gene.id}</span>
                                ${link ? `<a href="${link}" target="_blank" class="result-item-link">View in SoyBase ${EXTERNAL_LINK_ICON}</a>` : ''}
                            </div>
                            ${gene.name ? `<div class="result-item-name">${gene.name}</div>` : ''}
                            ${gene.description ? `<div class="result-item-desc">${gene.description}</div>` : ''}
                            ${gene.organism ? `<div class="result-item-meta"><span>Organism: ${gene.organism}</span></div>` : ''}
                        </div>
                    `;
                }
                html += '</div>';
            } else {
                html += `<div class="db-result-content empty">No genes found in SoyBase for this query</div>`;
            }
            html += '</div>';

            // Ensembl results
            html += `
                <div class="db-result-card">
                    <div class="db-result-header">
                        <h3><span class="db-badge ensembl">Ensembl Plants</span> Gene Lookup</h3>
                        <span style="color: #666; font-size: 0.9em;">${ensemblFound ? 'Found' : 'Not found'}</span>
                    </div>
            `;
            if (data.databases?.ensembl?.found && data.databases.ensembl.gene) {
                const gene = data.databases.ensembl.gene;
                const link = getExternalLink('ensembl', gene.id, 'ensembl');
                html += `
                    <div class="db-result-content">
                        <div class="result-item">
                            <div class="result-item-header">
                                <span class="result-item-id">${gene.id}</span>
                                ${link ? `<a href="${link}" target="_blank" class="result-item-link">View in Ensembl ${EXTERNAL_LINK_ICON}</a>` : ''}
                            </div>
                            ${gene.description ? `<div class="result-item-desc">${gene.description}</div>` : ''}
                            <div class="result-item-meta">
                                <span>Species: ${gene.species}</span>
                                <span>Location: ${gene.chromosome}:${gene.start}-${gene.end}</span>
                                <span>Biotype: ${gene.biotype}</span>
                            </div>
                        </div>
                    </div>
                `;
            } else {
                const note = data.databases?.ensembl?.note || 'Gene ID not found in Ensembl Plants';
                html += `<div class="db-result-content empty">${note}</div>`;
            }
            html += '</div>';

            // GRIN results
            html += `
                <div class="db-result-card">
                    <div class="db-result-header">
                        <h3><span class="db-badge grin">GRIN</span> Germplasm Resources</h3>
                        <span style="color: #666; font-size: 0.9em;">${grinCount > 0 ? grinCount + ' accessions available' : 'No results'}</span>
                    </div>
            `;
            if (data.databases?.grin?.accessions?.length > 0) {
                html += `
                    <div class="db-result-content">
                        <p style="margin: 0 0 15px 0; color: #666;">
                            ${data.databases.grin.total_available} total accessions available.
                            <a href="https://npgsweb.ars-grin.gov/gringlobal/search" target="_blank" class="result-item-link" style="display: inline;">
                                Search GRIN directly ${EXTERNAL_LINK_ICON}
                            </a>
                        </p>
                `;
                for (const acc of data.databases.grin.accessions) {
                    html += `
                        <div class="result-item">
                            <div class="result-item-header">
                                <span class="result-item-id">${acc.accession_id}</span>
                                <a href="https://npgsweb.ars-grin.gov/gringlobal/search?accession=${encodeURIComponent(acc.accession_id)}" target="_blank" class="result-item-link">
                                    View in GRIN ${EXTERNAL_LINK_ICON}
                                </a>
                            </div>
                            <div class="result-item-meta">
                                <span>Taxon: ${acc.taxon || 'Unknown'}</span>
                                <span>Origin: ${acc.origin_country || 'Unknown'}</span>
                            </div>
                        </div>
                    `;
                }
                html += '</div>';
            } else {
                const note = data.databases?.grin?.note || 'No germplasm found';
                html += `<div class="db-result-content empty">${note}</div>`;
            }
            html += '</div>';

            // EVA results
            html += `
                <div class="db-result-card">
                    <div class="db-result-header">
                        <h3><span class="db-badge eva">EVA</span> Variant Studies</h3>
                        <span style="color: #666; font-size: 0.9em;">${evaCount} studies found</span>
                    </div>
            `;
            if (data.databases?.eva?.studies?.length > 0) {
                html += '<div class="db-result-content">';
                for (const study of data.databases.eva.studies) {
                    const link = `https://www.ebi.ac.uk/eva/?eva-study=${study.study_id}`;
                    html += `
                        <div class="result-item">
                            <div class="result-item-header">
                                <span class="result-item-id">${study.study_id}</span>
                                <a href="${link}" target="_blank" class="result-item-link">View in EVA ${EXTERNAL_LINK_ICON}</a>
                            </div>
                            ${study.name ? `<div class="result-item-desc">${study.name}</div>` : ''}
                            <div class="result-item-meta">
                                <span>Species: ${study.species || 'Unknown'}</span>
                            </div>
                        </div>
                    `;
                }
                html += '</div>';
            } else {
                const note = data.databases?.eva?.note || 'No variant studies found';
                html += `<div class="db-result-content empty">${note}</div>`;
            }
            html += '</div>';

            container.innerHTML = html;
        }

        async function checkStatus() {
            try {
                const response = await fetch('/api/mcp/get_database_status', {
                    method: 'POST',
                    headers: {'Content-Type': 'application/json'},
                    body: JSON.stringify({})
                });
                const data = await response.json();
                if (data.databases) {
                    document.getElementById('dot-soybase').className = 'status-dot ' + (data.databases.soybase?.online ? 'online' : 'offline');
                    document.getElementById('dot-ensembl').className = 'status-dot ' + (data.databases.ensembl_plants?.online ? 'online' : 'offline');
                    document.getElementById('dot-eva').className = 'status-dot ' + (data.databases.eva?.online ? 'online' : 'offline');
                    document.getElementById('dot-grin').className = 'status-dot ' + (data.databases.grin?.online ? 'online' : 'offline');
                }
            } catch (e) {
                console.error('Status check failed:', e);
            }
        }

        // Enter key to search
        document.getElementById('search-input').addEventListener('keypress', function(e) {
            if (e.key === 'Enter') runSearch();
        });

        // Check status on load
        window.addEventListener('load', checkStatus);
    </script>
</body>
</html>
"""


@app.get("/", response_class=HTMLResponse)
async def index():
    return HTML_TEMPLATE


@app.post("/api/mcp/{tool_name}")
async def call_mcp_tool(tool_name: str, args: Optional[dict] = None):
    """
    Call an MCP tool directly.
    This is the same code path that Claude uses via the MCP protocol.
    """
    tool_methods = {
        "search_genes": mcp.search_genes,
        "lookup_gene": mcp.lookup_gene,
        "find_orthologs": mcp.find_orthologs,
        "search_germplasm": mcp.search_germplasm,
        "search_variant_studies": mcp.search_variant_studies,
        "federated_search": mcp.federated_search,
        "get_database_status": mcp.get_database_status,
        "list_organisms": mcp.list_organisms,
    }

    if tool_name not in tool_methods:
        return JSONResponse({"error": f"Unknown tool: {tool_name}"}, status_code=400)

    try:
        result = tool_methods[tool_name](**(args or {}))
        return result
    except TypeError as e:
        return JSONResponse({"error": f"Invalid arguments: {e}"}, status_code=400)
    except Exception as e:
        return JSONResponse({"error": str(e)}, status_code=500)


if __name__ == "__main__":
    from src.unsupported import UnsupportedComponentError, require

    try:
        require("web demo")
    except UnsupportedComponentError as e:
        sys.exit(str(e))
    print("\n" + "=" * 60)
    print("  AgBioData MCP Server - Web Demo")
    print("=" * 60)
    print("\nThis interface calls the MCP server tools directly.")
    print("Open http://localhost:5000 in your browser")
    print("\nPress Ctrl+C to stop\n")

    uvicorn.run(app, host="127.0.0.1", port=5000)  # local testing only
