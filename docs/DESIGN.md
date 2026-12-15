# AgBioData MPC Design Document

> **Historical document.** This describes the project's earlier *AgBioData-MPC* (multi-party computation) design. The MPC simulation code has been removed; the project is now the AgBioData MCP server. See the README for current functionality.

## Overview

This document describes the design decisions, architecture, and known limitations
of the AgBioData MPC system.

## Design Goals

1. **Single MPC for All Databases**: A centralized MPC system that all AgBioData
   databases can contribute to, making it easy to discover and query.

2. **Database Sovereignty**: Databases maintain control of their data by deciding
   what metadata to contribute.

3. **Privacy Preservation**: No single party can see the complete data from any
   database.

4. **Practical Usability**: Simple REST API and Python interface for researchers.

## Architecture

### Three-Party Honest Majority

The MPC uses 3 computing nodes with additive secret sharing. This provides:
- Information-theoretic security against 1 corrupted party
- Efficient computation (addition is free)
- Simple implementation

In production, the 3 nodes would be run by different organizations (e.g.,
3 different AgBioData member institutions) to ensure no single entity controls
all shares.

### Data Flow

```
Database → Hash entities → Secret share → Distribute to 3 nodes
                                              ↓
Researcher → Query → MPC protocol → Result (only intersection/counts revealed)
```

### Entity Hashing

Entities are hashed using SHA-256 with the format:
```
hash = SHA256("{entity_type}:{normalized_identifier}")[:16]
```

This means:
- Same identifier + same type = same hash
- Different identifiers = different hashes (even if biologically equivalent)
- Different types = different hashes (even with same ID)

## Known Limitations

### 1. Cross-Database Identifier Matching

**Limitation**: Entities with different identifiers but representing the same
biological entity won't match in PSI operations.

**Example**: A maize gene might have:
- MaizeGDB ID: `Zm00001eb001000`
- Gramene ID: `GRMZM2G001000`
- NCBI ID: `LOC100273531`

These all refer to the same gene, but produce different hashes.

**Workarounds**:
- Normalize all IDs to a common namespace before ingestion
- Use a mapping service to resolve IDs
- Modify PSI to check alternate_ids (reduces privacy)

### 2. Simulation vs Real MPC

**Limitation**: The current implementation simulates MPC by having the Hub
access all data. In production, this would need to be changed.

**What Would Change for Production**:
- Hub only orchestrates, doesn't see data
- Nodes communicate via secure channels
- Protocols use actual secret sharing operations

### 3. Semi-Honest Security Only

**Limitation**: The system assumes semi-honest (honest-but-curious) adversaries.
Malicious adversaries could deviate from the protocol.

**For Malicious Security**:
- Use MPC frameworks like MP-SPDZ with malicious protocols
- Add verification steps
- Increase number of parties

### 4. No Query Privacy

**Limitation**: The query terms themselves are visible to the system. A researcher
querying for "BRCA1" reveals their interest in that gene.

**Possible Solutions**:
- Private Information Retrieval (PIR)
- Oblivious query preprocessing

## Future Work

1. **ID Resolution Service**: A secure way to map between database-specific IDs

2. **Real MPC Backend**: Integration with MP-SPDZ or similar framework

3. **Malicious Security**: Support for stronger adversary models

4. **Query Privacy**: Add PIR or similar for query privacy

5. **Richer Queries**: Support for range queries, pattern matching, etc.

6. **Differential Privacy**: More sophisticated DP mechanisms

## References

- [AgBioData Consortium](https://www.agbiodata.org/)
- [MP-SPDZ Documentation](https://mp-spdz.readthedocs.io/)
- [Private Set Intersection Survey](https://eprint.iacr.org/2017/299.pdf)
