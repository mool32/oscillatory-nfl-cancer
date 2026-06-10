"""
Phase 2.2b: Community detection on NFL motif overlap network
WITHOUT using KEGG pathway labels.

Key question: Do data-driven communities (gene overlap only) match KEGG?
"""

import csv
import json
import itertools
from collections import Counter, defaultdict
import subprocess
import sys

# --- Install dependencies if needed ---
def install(pkg):
    subprocess.check_call([sys.executable, "-m", "pip", "install", pkg, "-q"])

try:
    import networkx as nx
    print(f"networkx version: {nx.__version__}")
except ImportError:
    install("networkx")
    import networkx as nx

try:
    from networkx.algorithms.community import louvain_communities
    LOUVAIN_SOURCE = "networkx"
    print("Using networkx built-in Louvain")
except ImportError:
    try:
        import community as community_louvain
        LOUVAIN_SOURCE = "python-louvain"
        print("Using python-louvain")
    except ImportError:
        install("python-louvain")
        import community as community_louvain
        LOUVAIN_SOURCE = "python-louvain"
        print("Installed and using python-louvain")

try:
    from sklearn.metrics import adjusted_rand_score
    print("sklearn available for ARI")
except ImportError:
    install("scikit-learn")
    from sklearn.metrics import adjusted_rand_score

# ============================================================
# 1. LOAD DATA
# ============================================================

MOTIF_FILE = "/Users/teo/Desktop/research/paper2/data/unique_nfl_motifs.csv"
MODULE_FILE = "/Users/teo/Desktop/research/paper2/data/nfl_modules.csv"
OUTPUT_FILE = "/Users/teo/Desktop/research/paper2/data/community_detection_results.json"

# Load motifs
motifs = []  # list of dicts: {id, genes_hgnc (str), gene_set (set), length, n_inh, n_pw, n_variants}
with open(MOTIF_FILE) as f:
    reader = csv.DictReader(f)
    for i, row in enumerate(reader):
        gene_str = row["genes_hgnc"].strip()
        gene_set = set(gene_str.split("|"))
        motifs.append({
            "motif_id": i,
            "genes_hgnc": gene_str,
            "gene_set": gene_set,
            "length": int(row["length"]),
            "n_inh": int(row["n_inh"]),
            "n_pw": int(row["n_pw"]),
            "n_variants": int(row["n_variants"]),
        })

print(f"\nLoaded {len(motifs)} unique motifs")

# Load modules (KEGG pathway labels)
modules = []
with open(MODULE_FILE) as f:
    reader = csv.DictReader(f)
    for row in reader:
        modules.append({
            "module_id": int(row["module_id"]),
            "pathway_label": row["pathway_label"],
            "n_motifs": int(row["n_motifs"]),
            "all_genes": set(row["all_genes"].split("|")),
            "representative": row["representative"],
        })

print(f"Loaded {len(modules)} KEGG modules")

# Build motif -> module mapping
# We need to assign each motif row to a module
# The modules file has n_motifs per module; motifs are ordered top to bottom
# Reconstruct by assigning motifs sequentially per module
motif_to_module = {}
motif_to_pathway = {}
idx = 0
for mod in modules:
    for _ in range(mod["n_motifs"]):
        if idx < len(motifs):
            motif_to_module[idx] = mod["module_id"]
            motif_to_pathway[idx] = mod["pathway_label"]
            idx += 1

print(f"Motifs assigned to modules: {idx} / {len(motifs)}")

# Verify assignment by checking gene overlap
mismatch_count = 0
for mid, mod in enumerate(motifs):
    mod_id = motif_to_module.get(mid)
    if mod_id is None:
        continue
    kegg_mod = next(m for m in modules if m["module_id"] == mod_id)
    if not mod["gene_set"].issubset(kegg_mod["all_genes"]):
        mismatch_count += 1

print(f"Gene-set mismatches between motif and assigned module: {mismatch_count}")
if mismatch_count > 5:
    print("WARNING: Sequential assignment may be wrong. Reassigning by gene overlap...")
    # Reassign by best-matching module
    motif_to_module = {}
    motif_to_pathway = {}
    for mid, mot in enumerate(motifs):
        best_mod = None
        best_overlap = -1
        for mod in modules:
            overlap = len(mot["gene_set"] & mod["all_genes"])
            if overlap > best_overlap:
                best_overlap = overlap
                best_mod = mod
        motif_to_module[mid] = best_mod["module_id"]
        motif_to_pathway[mid] = best_mod["pathway_label"]
    print("Reassigned by gene-overlap best match.")


# ============================================================
# 2. BUILD MOTIF-MOTIF OVERLAP NETWORK (Jaccard similarity)
# ============================================================

print("\n--- Building motif-motif Jaccard network ---")

G = nx.Graph()
for i, mot in enumerate(motifs):
    G.add_node(i, genes="|".join(sorted(mot["gene_set"])),
               pathway=motif_to_pathway.get(i, "unknown"))

edge_count = 0
for i, j in itertools.combinations(range(len(motifs)), 2):
    gi = motifs[i]["gene_set"]
    gj = motifs[j]["gene_set"]
    intersection = len(gi & gj)
    if intersection == 0:
        continue
    union = len(gi | gj)
    jaccard = intersection / union
    G.add_edge(i, j, weight=jaccard)
    edge_count += 1

print(f"Nodes: {G.number_of_nodes()}, Edges: {G.number_of_edges()}")
print(f"Network density: {nx.density(G):.4f}")

# Connected components
components = list(nx.connected_components(G))
print(f"Connected components: {len(components)}")
for ci, comp in enumerate(sorted(components, key=len, reverse=True)):
    print(f"  Component {ci+1}: {len(comp)} nodes")


# ============================================================
# 3. LOUVAIN COMMUNITY DETECTION AT 3 RESOLUTIONS
# ============================================================

def run_louvain(G, resolution, seed=42):
    """Run Louvain and return communities + modularity."""
    if LOUVAIN_SOURCE == "networkx":
        comms = louvain_communities(G, weight="weight", resolution=resolution, seed=seed)
        comms = [list(c) for c in comms]
    else:
        partition = community_louvain.best_partition(G, weight="weight",
                                                      resolution=resolution,
                                                      random_state=seed)
        comm_dict = defaultdict(list)
        for node, cid in partition.items():
            comm_dict[cid].append(node)
        comms = list(comm_dict.values())

    # Compute modularity using networkx
    comm_sets = [set(c) for c in comms]
    Q = nx.community.modularity(G, comm_sets, weight="weight")
    return comms, Q


print("\n--- Louvain community detection ---")
results_by_resolution = {}

for resolution in [0.5, 1.0, 1.5]:
    comms, Q = run_louvain(G, resolution)
    print(f"\nResolution={resolution}: {len(comms)} communities, Q={Q:.4f}")
    for ci, comm in enumerate(sorted(comms, key=len, reverse=True)):
        all_genes = set()
        for mid in comm:
            all_genes |= motifs[mid]["gene_set"]
        gene_counts = Counter()
        for mid in comm:
            for g in motifs[mid]["gene_set"]:
                gene_counts[g] += 1
        top_genes = [g for g, _ in gene_counts.most_common(5)]
        pathways_in_comm = [motif_to_pathway.get(mid, "?") for mid in comm]
        dominant_pathway = Counter(pathways_in_comm).most_common(1)[0][0]
        print(f"  C{ci+1} ({len(comm)} motifs): top genes={top_genes}, "
              f"dominant_pathway={dominant_pathway}")

    results_by_resolution[str(resolution)] = {
        "n_communities": len(comms),
        "modularity_Q": Q,
        "communities": comms,
    }


# ============================================================
# 4. DETAILED ANALYSIS OF RESOLUTION=1.0 COMMUNITIES
# ============================================================

print("\n--- Detailed analysis: resolution=1.0 ---")
comms_1, Q_1 = run_louvain(G, 1.0)

community_details = []
for ci, comm in enumerate(sorted(comms_1, key=len, reverse=True)):
    all_genes = set()
    gene_counts = Counter()
    for mid in comm:
        for g in motifs[mid]["gene_set"]:
            all_genes.add(g)
            gene_counts[g] += 1
    top_genes = [g for g, _ in gene_counts.most_common(10)]

    # Auto-label: top 3 most frequent genes
    auto_label = "/".join(top_genes[:3])

    pathways_in_comm = [motif_to_pathway.get(mid, "?") for mid in comm]
    pathway_counter = Counter(pathways_in_comm)

    detail = {
        "community_idx": ci + 1,
        "n_motifs": len(comm),
        "motif_ids": sorted(comm),
        "motifs_genes": [motifs[m]["genes_hgnc"] for m in sorted(comm)],
        "all_genes": sorted(all_genes),
        "n_genes": len(all_genes),
        "top_genes_by_frequency": top_genes,
        "auto_label": auto_label,
        "kegg_pathway_composition": dict(pathway_counter),
        "dominant_kegg_pathway": pathway_counter.most_common(1)[0][0],
    }
    community_details.append(detail)

    print(f"\nCommunity {ci+1} ({len(comm)} motifs, {len(all_genes)} genes)")
    print(f"  Auto-label (top genes): {auto_label}")
    print(f"  All genes: {sorted(all_genes)}")
    print(f"  KEGG composition: {dict(pathway_counter)}")


# ============================================================
# 5. ADJUSTED RAND INDEX: DATA-DRIVEN vs KEGG
# ============================================================

print("\n--- Adjusted Rand Index (ARI): data-driven vs KEGG ---")

# Build label arrays
motif_ids_ordered = list(range(len(motifs)))

# KEGG labels (module_id as integer)
kegg_labels = [motif_to_module.get(mid, -1) for mid in motif_ids_ordered]

# Data-driven labels (community index)
dd_labels_1 = [-1] * len(motifs)
for ci, comm in enumerate(comms_1):
    for mid in comm:
        dd_labels_1[mid] = ci

ARI_results = {}
for resolution in [0.5, 1.0, 1.5]:
    comms_r, Q_r = run_louvain(G, resolution)
    dd_labels = [-1] * len(motifs)
    for ci, comm in enumerate(comms_r):
        for mid in comm:
            dd_labels[mid] = ci
    ari = adjusted_rand_score(kegg_labels, dd_labels)
    print(f"  Resolution={resolution}: ARI={ari:.4f}, Q={Q_r:.4f}, "
          f"n_communities={len(comms_r)}")
    ARI_results[str(resolution)] = {"ARI": ari, "Q": Q_r, "n_communities": len(comms_r)}

    if ari > 0.5:
        verdict = "REAL MODULARITY (data-driven matches KEGG)"
    elif ari > 0.3:
        verdict = "PARTIAL MATCH (moderate agreement)"
    else:
        verdict = "KEGG ARTIFACT (data-driven diverges from KEGG)"
    print(f"    => {verdict}")

# Also compute KEGG-pathway-level ARI (collapse to pathway label)
# Map pathway string to integer
pathway_names = sorted(set(motif_to_pathway.values()))
pathway_int_map = {p: i for i, p in enumerate(pathway_names)}
kegg_pathway_labels = [pathway_int_map[motif_to_pathway.get(mid, "?")]
                        for mid in motif_ids_ordered]

print("\n  ARI vs KEGG pathway labels (not module_id):")
for resolution in [0.5, 1.0, 1.5]:
    comms_r, Q_r = run_louvain(G, resolution)
    dd_labels = [-1] * len(motifs)
    for ci, comm in enumerate(comms_r):
        for mid in comm:
            dd_labels[mid] = ci
    ari = adjusted_rand_score(kegg_pathway_labels, dd_labels)
    print(f"  Resolution={resolution}: ARI vs pathway={ari:.4f}")
    ARI_results[str(resolution)]["ARI_vs_pathway_label"] = ari


# ============================================================
# 6. PATHWAY-LEVEL OVERLAP NETWORK
# ============================================================

print("\n--- Pathway-level overlap network ---")

# Collect all genes per pathway label
pathway_genes = defaultdict(set)
for mid, mot in enumerate(motifs):
    pw = motif_to_pathway.get(mid, "unknown")
    pathway_genes[pw] |= mot["gene_set"]

pathway_names_list = sorted(pathway_genes.keys())
print(f"Unique pathway labels: {pathway_names_list}")

# Build pathway-pathway Jaccard network
PG = nx.Graph()
for pw in pathway_names_list:
    PG.add_node(pw, genes=sorted(pathway_genes[pw]), n_genes=len(pathway_genes[pw]))

pathway_edges = []
for pw1, pw2 in itertools.combinations(pathway_names_list, 2):
    g1 = pathway_genes[pw1]
    g2 = pathway_genes[pw2]
    intersection = g1 & g2
    if not intersection:
        continue
    union = g1 | g2
    jaccard = len(intersection) / len(union)
    PG.add_edge(pw1, pw2, weight=jaccard,
                shared_genes=sorted(intersection),
                n_shared=len(intersection))
    pathway_edges.append({
        "pathway1": pw1,
        "pathway2": pw2,
        "jaccard": jaccard,
        "n_shared": len(intersection),
        "shared_genes": sorted(intersection),
    })

pathway_edges.sort(key=lambda x: x["jaccard"], reverse=True)

print(f"\nPathway network: {PG.number_of_nodes()} pathways, "
      f"{PG.number_of_edges()} cross-pathway edges")
print("\nTop cross-pathway connections:")
for e in pathway_edges[:10]:
    print(f"  {e['pathway1']} <-> {e['pathway2']}: "
          f"Jaccard={e['jaccard']:.3f}, shared_genes={e['shared_genes']}")

# Identify cross-talk hub genes (genes appearing in multiple pathways)
gene_pathway_map = defaultdict(set)
for pw, genes in pathway_genes.items():
    for g in genes:
        gene_pathway_map[g].add(pw)

crosstalk_genes = {g: sorted(pws) for g, pws in gene_pathway_map.items() if len(pws) > 1}
print(f"\nCross-talk genes (in >1 pathway): {len(crosstalk_genes)}")
for g, pws in sorted(crosstalk_genes.items(), key=lambda x: len(x[1]), reverse=True)[:15]:
    print(f"  {g}: {pws}")


# ============================================================
# 7. SUMMARY AND SAVE RESULTS
# ============================================================

# Determine overall verdict at resolution 1.0
ari_1 = ARI_results["1.0"]["ARI"]
ari_pw_1 = ARI_results["1.0"]["ARI_vs_pathway_label"]

if ari_pw_1 > 0.5:
    overall_verdict = "REAL MODULARITY: Data-driven communities strongly match KEGG pathway organization"
elif ari_pw_1 > 0.3:
    overall_verdict = "PARTIAL MODULARITY: Moderate match between data-driven and KEGG"
else:
    overall_verdict = "KEGG ARTIFACT: Data-driven communities do not match KEGG organization"

print(f"\n{'='*60}")
print(f"OVERALL VERDICT: {overall_verdict}")
print(f"{'='*60}")
print(f"Resolution=1.0: Q={Q_1:.4f}, ARI (module)={ari_1:.4f}, "
      f"ARI (pathway)={ari_pw_1:.4f}, n_communities={len(comms_1)}")

results = {
    "summary": {
        "n_motifs": len(motifs),
        "n_modules_kegg": len(modules),
        "n_unique_pathway_labels": len(pathway_names_list),
        "network_nodes": G.number_of_nodes(),
        "network_edges": G.number_of_edges(),
        "network_density": nx.density(G),
        "n_connected_components": len(components),
        "louvain_source": LOUVAIN_SOURCE,
    },
    "louvain_by_resolution": ARI_results,
    "resolution_1_0": {
        "modularity_Q": Q_1,
        "n_communities": len(comms_1),
        "communities": community_details,
    },
    "pathway_overlap_network": {
        "nodes": [
            {"pathway": pw, "n_genes": len(pathway_genes[pw]),
             "genes": sorted(pathway_genes[pw])}
            for pw in pathway_names_list
        ],
        "edges": pathway_edges,
        "cross_talk_genes": {g: pws for g, pws in
                              sorted(crosstalk_genes.items(),
                                     key=lambda x: len(x[1]), reverse=True)},
    },
    "verdict": overall_verdict,
    "interpretation": {
        "ARI_module_1_0": ARI_results["1.0"]["ARI"],
        "ARI_pathway_1_0": ARI_results["1.0"]["ARI_vs_pathway_label"],
        "modularity_Q_1_0": Q_1,
        "interpretation_note": (
            "ARI > 0.5 = modularity is biologically real (data-driven matches KEGG); "
            "ARI < 0.3 = modularity may be KEGG annotation artifact"
        ),
    },
}

with open(OUTPUT_FILE, "w") as f:
    json.dump(results, f, indent=2)

print(f"\nResults saved to: {OUTPUT_FILE}")
print("\nDone.")
