# Paper 2: Manuscript Skeleton

## Working Title
**Oscillatory Feedback Modules as Evolutionary Units of Cancer Vulnerability**

## Alternative Titles
- Negative Feedback Loop Architecture Predicts Cancer Gene Status Across Signaling Pathways
- Algorithmic Discovery of Cancer-Enriched Oscillatory Modules from Pathway Topology

---

## Abstract (draft)

Intracellular signaling oscillations arise from negative feedback loops (NFLs) embedded
in signaling networks. Whether NFL membership per se predicts cancer gene status—beyond
pathway membership—remains untested. Here we algorithmically extract all short NFLs
(2–3 node) from KEGG signaling networks, identify 128 unique motifs collapsing into
14 pathway-level oscillatory modules, and show that NFL genes are 59-fold enriched for
Cancer Gene Census membership compared to non-NFL genes in the same pathways
(Fisher exact p = 9×10⁻⁴⁴). This enrichment converges with an independent topology-based
classification (12.8× vs 12.1×), with 12 cancer genes discovered exclusively through
NFL extraction. Data-driven community detection confirms real modularity (Q = 0.39)
partially concordant with KEGG annotations (ARI = 0.48). Evolutionary analysis across
15 species reveals a conservation gradient from universal eukaryotic NFLs (ERK/DUSP,
Ca²⁺/SERCA; ~1500 Mya) to vertebrate-specific circuits (Notch, JAK-STAT; ~435 Mya),
with all ancient loops exhibiting asymmetric waveforms. These results establish
feedback loop membership as a specific predictor of cancer vulnerability and suggest
oscillatory modules as fundamental evolutionary units of cellular regulation.

---

## Figure Plan

### Figure 1: NFL Extraction Pipeline and Validation
- **A**: Schematic: KEGG KGML → signed DiGraph → cycle enumeration → NFL motifs
- **B**: Example: p53/MDM2 two-node NFL; E2F1/CCNE1/RB1 three-node NFL
- **C**: Deduplication cascade: 228 raw → 128 unique → 59 modules → 14 pathway groups
- **D**: Biological validation: 7/20 full, 9/20 partial, 4/20 artifact (pie chart)

### Figure 2: Cancer Gene Enrichment (MAIN RESULT)
- **A**: Three-test waterfall: NFL vs genome (12.8×), vs KEGG (28.1×), vs non-NFL KEGG (OR=59)
- **B**: 2×2 table visualization for Test 3 (critical test)
- **C**: Convergent validation: Paper 1 (12.1×) vs Paper 2 (12.8×) — two methods, same number
- **D**: Venn diagram: 24 shared + 12 NFL-only + 46 Paper1-only CGC genes

### Figure 3: Modularity and Cross-Talk
- **A**: Loop-loop Jaccard network colored by Louvain communities (resolution=1.0)
- **B**: Pathway-level network (14 nodes) with cross-talk edges
- **C**: ARI comparison: data-driven vs KEGG at three resolutions
- **D**: Hub genes: MAPK1 bridges MAPK/ERK + BMP/SMAD + JAK-STAT (3 modules)

### Figure 4: Evolutionary Conservation
- **A**: Ortholog matrix heatmap (22 loops × 15 species, ordered by divergence)
- **B**: Conservation gradient: vertebrate (21/22) → invertebrate (12/22) → unicellular (1-3/22)
- **C**: Age vs waveform asymmetry scatter (ρ = −0.38; without NRF2: ρ = −0.66*)
- **D**: Categorical statement: all loops >1000 Mya = Class I; symmetric = metazoan only

### Figure 5: Cell-Type Expression (pending Phase 3.3)
- **A**: Class II/Class I expression ratio across cell types
- **B**: Immune vs epithelial comparison
- **C**: Prediction: communicating cells preferentially use symmetric loops

---

## Supplementary

### Table S1: 22 core feedback loops with gene pairs, Ensembl IDs, literature PMIDs
### Table S2: Ortholog matrix (43 genes × 15 species)
### Table S3: 128 unique NFL motifs with HGNC symbols, pathway evidence
### Table S4: 59 modules with gene composition and CGC counts
### Table S5: Community detection results at 3 resolutions
### Table S6: Biological validation details for 20 random motifs
### Table S7: Full KEGG signaling gene list (16,760 genes) with CGC status

### Figure S1: KEGG graph properties (nodes, edges, density per pathway)
### Figure S2: Alias resolution map (KEGG symbols → HGNC)
### Figure S3: Leave-one-out sensitivity for age-A correlation
### Figure S4: Modularity Q and ARI as function of Louvain resolution
### Figure S5: All three Fisher exact tests with different age cutoffs

---

## Results Structure

### 1. Algorithmic extraction of negative feedback loops from KEGG networks
- Method: signed DiGraph, cycle enumeration, NFL filter
- Result: 21 two-node + 207 three-node NFLs
- Deduplication: 128 unique → 14 pathway-level modules
- Validation: 80% of random sample biologically supported

### 2. NFL genes are specifically enriched for cancer genes
- Three tests with increasing specificity
- Critical test: NFL vs non-NFL in same pathways → OR = 59
- Convergent validation with independent method
- 12 new cancer genes found exclusively through NFL extraction

### 3. Oscillatory modules show real but non-trivial modularity
- Community detection without pathway labels
- Q = 0.39 confirms modular organization
- ARI = 0.48: partially but not fully explained by KEGG
- Cross-talk nodes: MAPK1 (3 modules), SMAD2/3, TP53, PIK3CA

### 4. Evolutionary conservation reveals asymmetry-first architecture
- Conservation gradient across 1.5 billion years
- All universal eukaryotic NFLs = Class I (asymmetric, A < 0.35)
- Symmetric waveforms found exclusively among metazoan innovations
- NRF2/KEAP1: convergent evolution outlier (ancient but symmetric in mammals)

### 5. Cell-type specific expression supports detection-vs-communication model
- (Pending Phase 3.3 results)

---

## Key Statistics Summary

| Result | Value | p-value |
|--------|-------|---------|
| NFL CGC enrichment vs genome | 12.8× | 2×10⁻³¹ |
| NFL CGC enrichment vs KEGG signaling | 28.1× | 5×10⁻⁴⁴ |
| NFL vs non-NFL Fisher exact OR | 59.0 | 9×10⁻⁴⁴ |
| Community modularity Q | 0.39 | — |
| ARI (data-driven vs KEGG pathway) | 0.48 | — |
| Age-A Spearman ρ | −0.38 | 0.089 |
| Age-A without NRF2 | −0.66 | 0.015 |
| Bio-validation rate | 80% ≥partial | — |
| Convergence: Paper 1 enrichment | 12.1× | — |
| Convergence: Paper 2 enrichment | 12.8× | — |

---

## Data/Code Availability

All scripts: `paper2/step01-step08_*.py`
All data: `paper2/data/`
KEGG source: 159 KGML files from KEGG API
CGC reference: COSMIC Cancer Gene Census v103 (740 genes)
