# AgBioData MPC: Comparison with Existing Approaches

> **Historical document.** This describes the project's earlier *AgBioData-MPC* (multi-party computation) design. The MPC simulation code has been removed; the project is now the AgBioData MCP server. See the README for current functionality.

This document compares the AgBioData MPC approach with existing alternatives for cross-database querying in bioinformatics, examining their strengths, limitations, and privacy characteristics.

## Table of Contents

1. [Existing Approaches](#existing-approaches)
2. [Comparison Table](#comparison-table)
3. [Unique Contributions](#unique-contributions)
4. [Limitations](#limitations)
5. [Related Work](#related-work)
6. [References](#references)

---

## Existing Approaches

### 1. BioMart Federated Queries

[BioMart](https://www.biomart.org/) is a freely available, open source federated database system that provides unified access to disparate, geographically distributed data sources.

**How it works:**
- Presents distributed databases as a single integrated system
- Users query through filters (to restrict results) and attributes (data to retrieve)
- Queries are split into subqueries, optimized, and distributed to relevant data sources
- Results are streamed and merged transparently

**Key features:**
- Supports MySQL, PostgreSQL, Oracle, DB2, and MS SQL Server
- Integration with Bioconductor, Galaxy, Cytoscape, and Taverna
- ~40 data sources including Ensembl, UniProt, COSMIC, and InterPro
- Web services and programmatic APIs

**Privacy model:**
- **No privacy preservation** - queries and data are transmitted in plaintext
- Data sources see all queries
- Central portal aggregates and can observe all results

**References:**
- [BioMart Central Portal](https://pmc.ncbi.nlm.nih.gov/articles/PMC2703988/)
- [BioMart: A data federation framework](https://academic.oup.com/database/article/doi/10.1093/database/bar038/466820)

---

### 2. InterMine List Analysis

[InterMine](http://intermine.org/) is an open-source data warehouse system designed for biological databases with complex data integration requirements.

**How it works:**
- Databases create local "Mine" instances (MaizeMine, HumanMine, etc.)
- Users upload gene lists and perform enrichment analysis
- Cross-organism analysis through ortholog mappings
- Query builder for complex multi-table queries

**Key features:**
- List operations (union, intersection, difference)
- Enrichment analysis widgets (GO terms, pathways, publications)
- RESTful APIs with client libraries (Perl, Python, Ruby, Java, JavaScript)
- Identifier resolution for outdated IDs

**Available instances:**
- HumanMine, FlyMine, WormMine, MouseMine
- Plant databases: ThaleMine, MaizeMine, SoyMine, MedicMine

**Privacy model:**
- **No privacy preservation** - data is centralized within each Mine
- User accounts track query history
- Cross-Mine queries require data export/import

**References:**
- [InterMine: flexible data warehouse](https://academic.oup.com/bioinformatics/article/28/23/3163/193595)
- [Cross-Organism Analysis Using InterMine](https://pmc.ncbi.nlm.nih.gov/articles/PMC4545681/)

---

### 3. Ensembl REST API

The [Ensembl REST API](https://rest.ensembl.org/) provides programmatic access to Ensembl genomic data in multiple formats (JSON, XML, FASTA).

**How it works:**
- URL-based queries with species, feature type, and coordinates
- Returns genes, variants, orthologs, alignments, and more
- Cross-references (Xrefs) link to external databases

**Key features:**
- Language-agnostic (HTTP-based)
- Third-party libraries for Python, R, JavaScript
- Coordinate conversion between assemblies
- Variant effect prediction (VEP)

**Privacy model:**
- **No privacy preservation** - queries visible to Ensembl servers
- Rate limiting tracks client IP addresses
- No protection of query content

**References:**
- [The Ensembl REST API](https://academic.oup.com/bioinformatics/article/31/1/143/2366240)

---

### 4. NCBI E-utilities

[E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK25501/) are a suite of server-side programs providing programmatic access to 38 NCBI Entrez databases.

**How it works:**
- Nine utilities: ESearch, EFetch, ELink, EInfo, etc.
- Text queries across databases (PubMed, Gene, Protein, etc.)
- ELink finds associations between records across databases
- Results returned in XML or other formats

**Key features:**
- Cross-database linking (gene to protein to publication)
- Batch retrieval with WebEnv/query_key
- EDirect for command-line access
- API keys for enhanced access

**Privacy model:**
- **No privacy preservation** - all queries logged by NCBI
- Rate limiting (3 requests/second without API key)
- IP-based access control

**Limitations:**
- Weekend/off-hours recommended for large jobs
- Query complexity limited by URL length

**References:**
- [NCBI E-utilities Help](https://www.ncbi.nlm.nih.gov/books/NBK25501/)
- [E-utilities Quick Start](https://www.ncbi.nlm.nih.gov/books/NBK25500/)

---

### 5. Galaxy Workflows

[Galaxy](https://galaxyproject.org/) is a web-based platform for accessible, reproducible, and collaborative biomedical data analysis.

**How it works:**
- Visual workflow builder connects analysis tools
- Data can be imported from various sources
- Workflows can be shared and published
- Automatic provenance tracking

**Key features:**
- 8,000+ integrated tools
- RO-Crate export for FAIR compliance
- Federated identity management (OIDC)
- EuroScienceGateway: European federated infrastructure

**Privacy model:**
- **Limited privacy** - data stored on Galaxy servers
- Federated identity helps with access control
- No cryptographic protection of data during analysis

**References:**
- [Galaxy platform 2024 update](https://academic.oup.com/nar/article/52/W1/W83/7676834)
- [Cloud bursting Galaxy: federated identity](https://academic.oup.com/bioinformatics/article/36/1/1/5514039)

---

### 6. GA4GH Beacon

The [GA4GH Beacon](https://beacon-project.io/) protocol enables federated discovery of genomic variants across institutions.

**How it works:**
- Simple yes/no queries: "Do you have this variant?"
- Beacon v2 supports richer queries and phenotype data
- Federated network of independent Beacon instances

**Key features:**
- Three access tiers: open, registered, controlled
- Information budgeting to limit re-identification risk
- Aggregation across Beacons obscures data origin
- Standard API for interoperability

**Privacy model:**
- **Partial privacy** - only presence/absence revealed
- Vulnerable to membership inference attacks
- Requires rate limiting and access control
- No cryptographic guarantees

**References:**
- [Federated discovery and sharing using Beacons](https://www.nature.com/articles/s41587-019-0046-x)
- [Beacon v2 Documentation](https://docs.genomebeacons.org/)

---

### 7. Existing MPC Implementations for Genomics

#### Sequre

[Sequre](https://github.com/0xTCG/sequre) is a high-performance framework for secure multiparty computation in bioinformatics.

**Features:**
- Pythonic syntax built on Seq compiler
- 3-4x faster than existing MPC pipelines
- Applications: GWAS, drug-target interaction, metagenomic binning
- Automatic compile-time optimizations

**References:**
- [Sequre: high-performance MPC for biomedical data](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-022-02841-5)

#### COLLAGENE

[COLLAGENE](https://zenodo.org/record/8125935) is a tool base for privacy-aware federated genomic data analysis using homomorphic encryption.

**Features:**
- Shared-key homomorphic encryption (SEAL library)
- Ready-to-run tools for encryption, matrix processing, network transfers
- Federated GWAS and meta-analysis protocols
- Simplified parameter selection for non-experts

**References:**
- [COLLAGENE: privacy-aware federated genomic analysis](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-023-03039-z)

#### Secure GWAS Studies

Multiple research groups have developed MPC protocols specifically for genome-wide association studies:

- **Secure three-party GWAS** with quality control, PCA, and logistic regression
- **Privacy-preserving record linkage** for patient deduplication across hospitals
- **Multi-key homomorphic encryption** for cross-institutional genomic computation

**References:**
- [Secure genome-wide association analysis using MPC](https://www.nature.com/articles/nbt.4108)

---

## Comparison Table

| Feature | BioMart | InterMine | Ensembl REST | NCBI E-utils | Galaxy | GA4GH Beacon | Sequre/COLLAGENE | **AgBioData MPC** |
|---------|---------|-----------|--------------|--------------|--------|--------------|------------------|-------------------|
| **Privacy Preservation** | None | None | None | None | Limited | Partial | Strong | Strong |
| **Query Data Protected** | No | No | No | No | No | Partial | Yes | Yes |
| **Database Contents Protected** | No | No | No | No | No | Yes | Yes | Yes |
| **Cross-Database Support** | Yes (40+) | Limited | Via Xrefs | Yes (38) | Via import | Federated | 2-3 parties | Yes (44+) |
| **Query Types** | Filter/Attribute | Lists, Enrichment | Feature lookup | Search, Link | Workflows | Variant presence | GWAS, ML | PSI, Aggregation |
| **Set Intersection** | Manual | Yes | No | Via ELink | Manual | No | Limited | Native PSI |
| **Aggregate Statistics** | Count | Enrichment | Limited | Count | Yes | Count only | Yes | Yes (secure) |
| **Performance** | Good | Good | Fast | Rate-limited | Variable | Fast | Moderate | Moderate |
| **Setup Complexity** | Medium | High | Low | Low | Medium | Medium | High | Medium |
| **Agricultural Focus** | Some | Some | Limited | Limited | Tools exist | No | No | **Primary** |

### Privacy Levels Explained

| Level | Description | Examples |
|-------|-------------|----------|
| **None** | Queries and data transmitted in plaintext | BioMart, InterMine, E-utilities |
| **Limited** | Access control but no cryptographic protection | Galaxy |
| **Partial** | Some information hidden but vulnerable to inference | GA4GH Beacon |
| **Strong** | Cryptographic guarantees via MPC or HE | Sequre, COLLAGENE, AgBioData MPC |

---

## Unique Contributions

The AgBioData MPC system offers several features not found in existing alternatives:

### 1. Privacy-Preserving Cross-Database Discovery

**What's unique:** Researchers can discover shared entities across 44+ agricultural databases without any single party (including the system operators) learning the contents of queries or databases.

**Why it matters:** Traditional federated systems like BioMart expose query patterns and aggregate data to central coordinators. AgBioData MPC uses three-party secret sharing so no single node can reconstruct the data.

### 2. Agricultural and Plant Biology Focus

**What's unique:** Purpose-built for the AgBioData consortium's member databases, with adapters for:
- InterMine instances (MaizeGDB, SoyBase)
- BrAPI-compliant databases (CassavaBase, breeding databases)
- Plant-specific entity types (germplasm, QTLs, breeding programs)

**Why it matters:** Existing MPC frameworks (Sequre, COLLAGENE) focus on human genomics and GWAS. Agricultural databases have different data models, identifier systems, and collaboration patterns.

### 3. Native Private Set Intersection

**What's unique:** Built-in PSI protocols for:
- `psi_exists`: Does entity X exist in database Y?
- `psi_count`: How many databases contain entity X?
- `psi_cardinality`: How many entities are shared between databases A and B?
- `psi_intersect`: What entities appear in both A and B?

**Why it matters:** Other systems require exporting data for manual intersection. PSI reveals only the intersection, not the full database contents.

### 4. Simple Integration Path

**What's unique:** REST API and Python SDK designed for researchers, not cryptographers:

```python
# Check if gene exists across databases
exists = engine.entity_exists("Zm00001eb000010", "MaizeGDB")

# Find shared genes
shared = engine.find_intersection("MaizeGDB", "SoyBase")
```

**Why it matters:** Sequre and COLLAGENE require understanding of MPC concepts. AgBioData MPC abstracts the cryptography behind familiar query patterns.

### 5. Optional Differential Privacy

**What's unique:** Configurable noise injection for count queries:

```python
result = (QueryBuilder()
    .find_shared_entities()
    .between("MaizeGDB", "Gramene")
    .with_differential_privacy(epsilon=1.0)
    .execute(engine))
```

**Why it matters:** Provides additional protection against membership inference, even if MPC protocol is compromised.

### 6. Consortium Governance Model

**What's unique:** Three MPC nodes designed to be operated by different AgBioData member institutions, ensuring no single organization controls the system.

**Why it matters:** Aligns with the decentralized governance of the AgBioData consortium, where databases are independently managed by different institutions.

---

## Limitations

We acknowledge the following limitations of the AgBioData MPC approach:

### 1. Cross-Database Identifier Mismatch

**Problem:** The same biological entity may have different identifiers in different databases:
- MaizeGDB: `Zm00001eb001000`
- Gramene: `GRMZM2G001000`
- NCBI: `LOC100273531`

These produce different hashes and won't match in PSI operations.

**Impact:** False negatives in intersection queries. Entities that are biologically equivalent but have different IDs will not be detected as shared.

**Comparison:** BioMart and InterMine can use cross-references to resolve IDs. Our approach would require a secure ID mapping service (future work).

### 2. Semi-Honest Security Model

**Problem:** The current implementation assumes semi-honest (honest-but-curious) adversaries who follow the protocol but may try to learn from messages.

**Impact:** A malicious adversary who deviates from the protocol could potentially compromise security.

**Comparison:** Production MPC frameworks like MP-SPDZ offer malicious security with verification, at higher computational cost.

### 3. Query Privacy Not Protected

**Problem:** The query terms themselves (e.g., "find gene BRCA1") are visible to the MPC nodes.

**Impact:** Reveals researcher interests, which may be sensitive in some contexts (e.g., competitive research).

**Comparison:** Private Information Retrieval (PIR) protocols can hide queries, but at significant performance cost.

### 4. Limited Query Types

**Problem:** Currently supports only PSI-based queries (existence, count, intersection). Does not support:
- Range queries
- Pattern matching / fuzzy search
- Complex joins
- Phenotype/annotation queries

**Impact:** Researchers needing richer queries must use traditional (non-private) systems.

**Comparison:** BioMart and InterMine support arbitrary filters and complex queries across many data types.

### 5. Performance Overhead

**Problem:** MPC protocols have inherent communication and computation overhead compared to plaintext queries.

**Impact:** Not suitable for real-time interactive exploration or very large-scale analyses.

**Comparison:** Sequre achieves 3-4x speedup over naive MPC but is still slower than plaintext. AgBioData MPC has similar characteristics.

### 6. Simulation vs Production

**Problem:** The current implementation simulates MPC by having the Hub coordinate all nodes. In production, nodes must be truly distributed.

**Impact:** Current codebase demonstrates functionality but doesn't provide real security guarantees until deployed with separate node operators.

### 7. No Support for Continuous Updates

**Problem:** Data must be ingested in batches. Real-time synchronization with source databases is not supported.

**Impact:** Results may be stale if source databases are updated frequently.

---

## Related Work

### Private Set Intersection in Genomics

**Foundational PSI Research:**

1. **Practical PSI for Large Datasets**
   - Dong, C., Chen, L., & Wen, Z. (2013). "When Private Set Intersection Meets Big Data: An Efficient and Scalable Protocol." ACM CCS.
   - First practical PSI protocol for billion-element sets.

2. **PSI for Genomic Data**
   - Baldi, P., et al. (2011). "Countering GATTACA: Efficient and Secure Testing of Fully-sequenced Human Genomes." ACM CCS.
   - Applied PSI to paternity testing and genomic comparison.

3. **Efficient PSI with Genomic Applications**
   - Jagadeesh, K.A., et al. (2017). "Deriving Genomic Diagnoses Without Revealing Patient Genomes." Science.
   - Used garbled circuits for secure variant identification.

**References:**
- [Efficient PSI in Genomics](https://pmc.ncbi.nlm.nih.gov/articles/PMC4892414/)
- [Privacy-Enhancing Technologies in Biomedical Data Science](https://pmc.ncbi.nlm.nih.gov/articles/PMC11346580/)

### Federated Learning for Biology

**Key Papers:**

1. **COLLAGENE** (2023)
   - Li, W., et al. "COLLAGENE enables privacy-aware federated and collaborative genomic data analysis." Genome Biology.
   - Combines homomorphic encryption with federated strategies.

2. **Federated GWAS** (2023)
   - Sadat, M.N., et al. "Privacy-preserving federated genome-wide association studies via dynamic sampling." Bioinformatics.
   - Differential privacy for federated genetic studies.

3. **Federated Learning in Genomics** (2024)
   - Review paper: "Federated Learning: Breaking Down Barriers in Global Genomic Research." Genes.
   - Comprehensive overview of FL applications in genomics.

4. **Security Challenges** (2025)
   - Analysis of membership inference and gradient-based attacks on federated genomic models.

**References:**
- [Federated Learning for Genomics](https://www.mdpi.com/2073-4425/15/12/1650)
- [Privacy-preserving federated GWAS](https://academic.oup.com/bioinformatics/article/39/10/btad639/7323577)

### Secure Computation for Biomedical Data

**Surveys and Reviews:**

1. **Privacy-Enhancing Technologies Review** (2024)
   - Cho, H., et al. "Privacy-Enhancing Technologies in Biomedical Data Science." Annual Review of Biomedical Data Science.
   - Comprehensive taxonomy of MPC, HE, and differential privacy in biomedicine.

2. **MPC for Healthcare** (2025)
   - Naresh, V., et al. "Secure Multiparty Computation for Privacy-Preserving Machine Learning in Healthcare." WIREs Computational Statistics.
   - Survey of SMC techniques for health data.

3. **Data Sharing Infrastructure Comparison** (2021)
   - Scheibner, J., et al. "Privacy-preserving data sharing infrastructures for medical research." BMC Medical Informatics.
   - Categorizes approaches: distributed analysis, MPC, and data enclaves.

**Frameworks and Tools:**

1. **MP-SPDZ**
   - General-purpose MPC framework supporting multiple protocols.
   - Used as backend for many genomic MPC implementations.

2. **Sequre** (2023)
   - High-performance MPC framework specifically for bioinformatics.
   - Pythonic interface with automatic optimizations.

3. **Multi-Key Homomorphic Encryption** (2025)
   - Kim, M., et al. "Privacy-preserving framework for genomic computations via multi-key homomorphic encryption." Bioinformatics.
   - Enables computation across multiple encrypted datasets.

**References:**
- [Privacy-Enhancing Technologies in Biomedical Data Science](https://www.annualreviews.org/content/journals/10.1146/annurev-biodatasci-120423-120107)
- [Sequre Framework](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-022-02841-5)
- [Multi-key HE for Genomics](https://academic.oup.com/bioinformatics/article/41/3/btae754/7994464)

---

## References

### Federated Query Systems

1. Smedley, D., et al. (2009). "BioMart - biological queries made easy." BMC Genomics. https://doi.org/10.1186/1471-2164-10-22

2. Kalderimis, A., et al. (2014). "InterMine: a flexible data warehouse system for the integration and analysis of heterogeneous biological data." Bioinformatics. https://doi.org/10.1093/bioinformatics/btt386

3. Yates, A., et al. (2015). "The Ensembl REST API: Ensembl Data for Any Language." Bioinformatics. https://doi.org/10.1093/bioinformatics/btu613

4. Sayers, E.W., et al. (2022). "Database resources of the National Center for Biotechnology Information." Nucleic Acids Research.

5. Afgan, E., et al. (2024). "Galaxy platform for accessible, reproducible, and collaborative data analyses: 2024 update." Nucleic Acids Research.

### Privacy-Preserving Genomics

6. Raisaro, J.L., et al. (2019). "Federated discovery and sharing of genomic data using Beacons." Nature Biotechnology. https://doi.org/10.1038/s41587-019-0046-x

7. Smajlovic, H., et al. (2023). "Sequre: a high-performance framework for secure multiparty computation enables biomedical data sharing." Genome Biology. https://doi.org/10.1186/s13059-022-02841-5

8. Li, W., et al. (2023). "COLLAGENE enables privacy-aware federated and collaborative genomic data analysis." Genome Biology. https://doi.org/10.1186/s13059-023-03039-z

9. Cho, H., et al. (2024). "Privacy-Enhancing Technologies in Biomedical Data Science." Annual Review of Biomedical Data Science. https://doi.org/10.1146/annurev-biodatasci-120423-120107

10. Kim, M., et al. (2025). "Privacy-preserving framework for genomic computations via multi-key homomorphic encryption." Bioinformatics. https://doi.org/10.1093/bioinformatics/btae754

### MPC Fundamentals

11. Keller, M. (2020). "MP-SPDZ: A Versatile Framework for Multi-Party Computation." ACM CCS.

12. Pinkas, B., et al. (2018). "Scalable Private Set Intersection Based on OT Extension." ACM Trans. Privacy and Security.

---

## Summary

The AgBioData MPC system occupies a unique position in the landscape of cross-database querying tools:

| Aspect | Traditional Federated (BioMart, InterMine) | Beacon-style | Full MPC (Sequre, COLLAGENE) | AgBioData MPC |
|--------|-------------------------------------------|--------------|------------------------------|---------------|
| **Privacy** | None | Limited | Strong | Strong |
| **Query Richness** | High | Low | Medium | Medium |
| **Performance** | Fast | Fast | Slow | Moderate |
| **Ease of Use** | High | High | Low | Medium |
| **Agricultural Focus** | Partial | None | None | Primary |

**Choose AgBioData MPC when:**
- Privacy is a requirement, not optional
- You need to discover shared data across agricultural databases
- You want cryptographic guarantees, not just access control
- Simple PSI queries are sufficient for your use case

**Choose traditional federated systems when:**
- Privacy is not a concern
- You need complex queries with filters and joins
- Performance is critical
- You need rich annotation data beyond identifiers

**Choose Beacon when:**
- You only need variant presence/absence queries
- You want a simple, standardized protocol
- Partial privacy (with rate limiting) is acceptable

**Choose full MPC frameworks when:**
- You need custom MPC protocols beyond PSI
- You're building GWAS or machine learning pipelines
- You have MPC expertise on your team
