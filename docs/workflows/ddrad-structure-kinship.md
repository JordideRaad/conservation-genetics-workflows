# ddRAD SNPs: population structure and kinship

Script: [`R/ddrad_pca_kinship_structure.R`](../../R/ddrad_pca_kinship_structure.R)

## Question

Which individuals in a captive breeding population are related, duplicated or genetically
distinct, so that pairings and transfers can be planned on genetic evidence rather than on the
studbook alone?

## Input

- **A VCF of biallelic SNPs.** For example, Stacks `populations` output that has already been
  filtered for depth and restricted to autosomes. Sample names may carry a fixed suffix (here
  `.calmd`), which the script removes.

  ```
  #CHROM      POS   ID               REF ALT QUAL FILTER INFO FORMAT IND001.calmd IND002.calmd ...
  CM000001.1  5505  CM000001.1_5505  T   G   .    PASS   .    GT     1/1          1/1          ...
  ```

- **Sample metadata** (`;`-separated). Only the samples listed here are analysed.

  ```
  sample_id;Pool
  IND001;pool_1
  ```

The example data in [`data/example/ddrad/`](../../data/example/ddrad/) are simulated:

- 40 samples in 3 breeding pools and 3,008 SNPs on 5 chromosomes;
- a known pedigree: parent–offspring, full and half sibs, cousins, and one duplicate sample;
- two deliberate mismatches: one sample is in the VCF but not in the metadata, and one is in
  the metadata but not in the VCF.

## Method

1. **Convert and select.**
   - Convert the VCF to SNPRelate's GDS format, keeping biallelic SNPs only.
   - Choose the samples explicitly: the metadata IDs minus an exclusion list. Every dropped
     sample is written to `sample_selection.csv` with the reason. Every later step uses the
     same sample set.
2. **Prune for linkage disequilibrium** with SNPRelate `snpgdsLDpruning`:
   - MAF ≥ 0.05, missing rate ≤ 0.03, |r| < 0.2 within 500 kb windows;
   - a fixed seed, because pruning starts at random positions.
3. **Run a PCA** (`snpgdsPCA`) on the pruned SNPs, coloured by pool.
4. **Estimate kinship** with two methods:
   - **KING-robust** (`snpgdsIBDKING`) is robust to population structure. Each pair is
     classified into a relationship degree using the thresholds of Manichaikul et al. (2010).
   - **Maximum likelihood** (`snpgdsIBDMLE`) assumes one homogeneous population. It is shown
     alongside KING-robust for comparison.
5. **Plot SNP density** along the chromosomes in sliding windows.
6. **Export STRUCTURE input.** Once STRUCTURE has been run externally, the script reads its
   output and plots the ancestry proportions with pophelper.

Key assumptions:

- The VCF contains autosomes only. SNPRelate's own autosome filter is off, because it only
  recognises chromosome codes 1–22 and would silently drop contigs named like `CM000001.1`.
- The SNPs have already been filtered for depth.

## Output

All files are written to `results/ddrad/`:

- `sample_selection.csv`
- `pca_scores.csv` and `fig_pca.png`
- `king_robust_pairs.csv` (kinship, IBS0, degree), `fig_king_heatmap.png` and
  `fig_king_ibs0_vs_kinship.png`
- `mle_kinship_pairs.csv` and `fig_mle_heatmap.png`
- `snp_density_windows.csv` and `fig_snp_density.png`
- `structure_input.str` and `structure_population_key.csv`
- `session_info.txt`

![KING-robust kinship against the proportion of loci with zero shared alleles (IBS0)](../figures/ddrad_king_ibs0_vs_kinship.png)

Each point in this figure is one pair of individuals. Duplicates sit at kinship ≈ 0.5 with
IBS0 = 0. Parent–offspring pairs sit near 0.25 with IBS0 ≈ 0, and full sibs near 0.25 with
IBS0 > 0. Unrelated pairs form the cloud at the bottom.

What the run finds on the example data:

- **Sample selection:** 39 of the 40 VCF samples are analysed. The excluded sample is reported
  as "not in metadata". The metadata ID that has no VCF sample is reported as a console warning.
- **Kinship:**
  - The duplicate pair is the only pair in the top class (kinship 0.49).
  - All parent–offspring pairs are classed as first degree.
  - 25 of the 29 known pairs land in the correct degree.
  - Cousins (expected kinship 0.0625) are classed as unrelated, and 8 unrelated pairs are
    classed as third degree. That is the normal noise level for ~600 pruned SNPs.
- **PCA:** the three pools separate.
- **LD pruning:** 668 SNPs remain after pruning.

[`../figures/ddrad_pca.png`](../figures/ddrad_pca.png) shows the PCA.

## Interpretation and caveats

- **KING thresholds in inbred populations.** The degree thresholds (>0.354 duplicate, 0.177–0.354
  first degree, 0.088–0.177 second, 0.044–0.088 third) assume an outbred population.
  - In small, inbred captive populations, background relatedness shifts kinship upwards, so
    distant relatives look closer than they are. Treat the classes as indicative.
  - Use IBS0 to tell parent–offspring pairs (IBS0 ≈ 0) from full sibs.
- **Kinship is relative to the sample.** Both estimators use the allele frequencies of the
  samples analysed. KING-robust gives negative values for unrelated pairs from different
  pools. This is expected, not an error.
- **Third degree is the resolution limit.** With a few hundred independent SNPs, third-degree
  and unrelated pairs overlap. More loci, not a different threshold, is the fix.
- **MLE versus KING-robust.** MLE assumes one panmictic population. When there is structure
  between pools, MLE inflates kinship within pools. Prefer KING-robust when the PCA shows
  groups.
- **PCA reflects the sampling.** Unequal pool sizes and families of close relatives can pull
  the axes. A family cluster on the PCA is not by itself evidence of a separate population.

## Decision

A breeding-programme coordinator uses the output to:

- **Resolve duplicates first.** A duplicate pair is either a sample mix-up or one animal
  sampled twice. Check it in the lab and the studbook before any pairing decision.
- **Check the studbook against the genetics.** Studbook parents that do not come out as first
  degree point to recording errors that need correcting.
- **Avoid close-kin pairings.** Use the KING-robust kinship matrix alongside the studbook mean
  kinship when recommending pairs, especially where founders were assumed to be unrelated.
- **Plan transfers between pools.** Pools that are distinct on the PCA (and in STRUCTURE) are
  candidates for exchange, to restore gene flow, or for being kept separate if they represent
  distinct lineages. That choice is a management decision that the genetics informs.
