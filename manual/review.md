# Reviewing bins

Open `metahopper_report.html` in your browser.

1. Compare candidate bins and quality scores in **Bins**.
2. Open **BinaRena** to inspect coverage, GC, length and composition. Select contigs by clicking or using the lasso.
3. Enter a name and click **Save selection as bin**.
4. Export saved bins as TSV. Use **Export complete bin set** to include untouched baseline bins.
5. Transfer the TSV to the server for expansion.

Use **Undo** or **Unsave selection** to correct assignments. Export before closing the report.

To download FASTAs, load the matching assembly under **Local assembly** and click **Download saved bins (.zip)**. For a fresh or imported V2 run, use `initial/final/assembly/consolidated_contigs.fasta`.

For graph inspection, select contigs and load the matching GFA through **Assembly graph**. Select linked segments in order and export the path as TSV or FASTA when sequences and overlaps are available.

Compare taxonomy, coverage, composition and quality together. CheckM can underestimate completeness of reduced symbiont genomes; N50 alone does not establish assembly correctness.
