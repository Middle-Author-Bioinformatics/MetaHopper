# Bin reassembly

In the one-shot workflow, MetaHopper recruits reads competitively and reassembles eligible bins with Unicycler. In the curation workflow, use [bin expansion](helpers.md#expand-the-chosen-bins) after selecting bins.

Passing reads map against the whole preliminary assembly. Unambiguous pairs must
map to the same eligible bin; merged/orphan single reads must map unambiguously
to an eligible bin. Mixed domain-only catch-all bins are excluded. Reassembly
uses one rank, defaults to bacterial/archaeal bins no larger than 20 Mbp, and
downsamples excessive recruited coverage to 200× by default.

Candidate assemblies must retain at least 95% of original sequence, stay within
the length-ratio bounds (normally 0.95–1.25), and improve contiguity. Rejection or
failure retains the original bin. These gates are not a contamination assessment
or proof of a complete circular genome; review taxonomy, graph/coverage evidence
and CheckM with the lineage's biology in mind.
