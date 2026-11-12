# Design card: depthblend (binning-v2)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty.

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| MetaBAT2 | 0.245 | 0.214 |
| VAMB | 0.273 | 0.214 |
| SemiBin2 | 0.231 | 0.214 |
| QuickBin | 0.289 | 0.357 |
| CONCOCT | 0.400 | 0.286 |

QuickBin explains the largest share of this tool's components alone (0.357).

## Outside the library

RUS is 0.214: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 2 unmapped items as explained gives RUS 0.143; counting them as unexplained gives 0.262.

The reference tools score 0.429 to 0.714 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: MetaBAT2 0.429, VAMB 0.625, SemiBin2 0.438, QuickBin 0.714, CONCOCT 0.500. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.143, related_in_field 0.071, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| distance | `distance/heuristic_distance/weighted_feature_distance/hand_weighted` | related_in_field | MetaBAT 2 (Kang et al. 2019) joins a tetranucleotide score and an abundance score in a weighted geometric mean with a weight set by the number of samples; the ontology method is a sum with hand-set weights. | binner.py:323-323; binner.py:324-324; binner.py:325-326 |
| clustering_core | `clustering_core/centroid_clustering/kmeans/unlisted` | published_in_field | MetaBinner (Wang et al. 2023) runs k-means++ with a partial seed of marker-gene contigs on several feature matrices. | binner.py:282-282; binner.py:283-283; binner.py:244-244; binner.py:247-249; binner.py:269-269 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| clustering_core | Initial groups are the connected components of the unweighted anchor graph; with no edges, each anchor is its own group. | no family/method fits |
| coverage_features | Data-dependent block gates: the shape columns are set to zero when their global length-weighted spread is below 0.10, and the magnitude column is set to zero when its length-weighted SD is below 0.08. | no family/method fits |

Slots in which the mapping found no component: auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: claude-opus-5-5, prompt version extraction_v1, 164 anchors checked against the source.
- Mapper: claude-opus-5-5, prompt version mapping_v1.
- Ontology: ontology_v2.yaml, version 2, sha256 5a37c13c698f.
- Reference library: binning_sota_v2 (MetaBAT2, VAMB, SemiBin2, QuickBin, CONCOCT).
- Prior-art file: prior_art_v2.yaml, version 2, status draft.
