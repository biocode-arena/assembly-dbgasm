# Design card: dbgasm (assembly)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| metamdbg | 0.297 | 0.625 |
| metaflye | 0.300 | 0.500 |
| metaspades | 0.302 | 0.500 |
| myloasm | 0.321 | 0.750 |
| megahit | 0.643 | 0.750 |

myloasm and megahit explain the largest share of this tool's components alone (0.750).

## Outside the library

RUS is 0.250: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 1 unmapped item as explained gives RUS 0.250; counting it as unexplained gives 0.333.

The reference tools score 0.125 to 0.533 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: metamdbg 0.528, metaflye 0.429, metaspades 0.533, myloasm 0.398, megahit 0.125. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.250, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| graph_model | `graph_model/de_bruijn_graph/single_k_de_bruijn/unlisted` | published_in_field | Velvet (Zerbino and Birney 2008) builds its graph for one k-mer length, and Ray Meta (Boisvert et al. 2012) is run with one k-mer size (31 in the benchmark of Nurk et al. 2017). | src/asm.cpp:128-133; src/asm.cpp:155-159; src/asm.cpp:162-165; run.sh:24-25; run.sh:19-22 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| graph_simplification | Delete an isolated unitig with no predecessors or successors when its mean stored k-mer count is below a fixed absolute coverage threshold, regardless of its length. | no family/method fits: this is absolute-coverage removal of isolated unitigs, not short-tip removal, local-relative pruning, or progressive abundance filtering; it acts on unitig mean coverage after graph construction rather than filtering individual k-mers by count. |

Slots in which the mapping found no component: sequence_overlap_detection, coverage_model, strain_and_variant_handling, consensus_and_polishing, scaffolding.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 96 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 cc7de9fb3df4.
- Reference library: assembly_sota_v1 (metamdbg, metaflye, metaspades, myloasm, megahit).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
