# Integrated B-vitamin panel

The default PathwayGenie configuration includes all eight vitamin groups. The existing riboflavin/biotin modules are retained; B1, B3, B5, B6, B9 and B12 route/phase rows are added. B6 routes and B12 phases remain separate, so mutually exclusive enzymes are not required together.

Activity-specific curated profiles confirm components at native trusted cutoffs plus the configured coverage floor. Broad family/domain profiles remain context candidates. Missing-specific-model activities remain unassayed and outside the measured-panel denominator. Route status stays unresolved if a required step is unassayed. These pathway percentages are separate from bacterial SCG genome-completeness estimates.

All original profile parameters and native cutoffs are retained. The five searched Shelton et al. Bza profiles have an ACC bookkeeping header added (SHELTON2019_Bza*); original-file and derived-file hashes are recorded separately. BzaC is retained in review_only and is not searched or scored because its published file has no native cutoff. See provenance/B_vitamin_sources.md for source citations and licenses.

metahopper_annotate.py always uses this bundled configuration in the active Python environment, after Bakta annotation. The standalone PathwayGenie.py command supports custom configurations for direct callers. Search caches are keyed to library bytes, so new libraries are searched on an existing annotation run while unchanged Bakta inputs remain reusable.
