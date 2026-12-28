# Species identification from DNA melting curves

Script: [`R/melting_curve_species_identification.R`](../../R/melting_curve_species_identification.R)

## Question

Which species does an unknown sample come from? For example, a confiscated product, a faecal
sample or a sample with an uncertain label. This workflow answers it by comparing the sample's
DNA melting curves with those of reference species, without sequencing.

## Input

**In vitro:** tab-separated exports from a qPCR instrument with high-resolution melting (HRM).

- Each file has a `Temperature` column, then one −dF/dT column per curve.
- Each curve column is named `<sample>_<primerset>`.
- Numbers use a decimal comma by default.

```
Temperature  SpeciesA_001_C  SpeciesA_001_D  SpeciesA_001_EF  SpeciesA_001_CEF  ...
70           0,1458          0,1263          0,1644           0,147             ...
```

There is one file per source group: reference species A, reference species B, the unknowns, and
other species.

**In silico:**

- a FASTA file of haplotype sequences for one amplicon;
- optionally, a CSV from the uMELT web tool.

The example data in [`data/example/melting_curves/`](../../data/example/melting_curves/) are
simulated:

- 2 reference species with 6 samples each, plus 2 other species;
- 4 primer sets (C, D, EF and CEF);
- 8 unknowns: 3 from species A, 3 from species B, one ambiguous curve that sits between them,
  and one failed run with a flat curve;
- the uMELT file follows the tool's layout and is labelled as simulated.

## Method

1. **Parse and label.**
   - Each column is assigned to a source group, and its sample ID and primer set are parsed
     from the column name.
   - Columns that cannot be parsed, or that have an unknown primer set, are written to
     `column_parsing_report.csv`.
   - Known problem samples, listed in `flagged_sample_patterns` (here the failed run), are
     analysed and plotted as a separate "flagged" set. They are not deleted.
2. **Plot each primer set** in two ways:
   - all curves, coloured by source;
   - each unknown against the mean curve of each reference species.

   LOESS smoothing (span 0.2) is used for display only.
3. **Estimate Tm**, the temperature at the highest −dF/dT, from the raw curve.
   - A Tm window can be set per primer set: for primer set D, it excludes a primer-dimer peak
     near 87 °C.
   - A peak at the edge of the window is flagged.
   - Tm is summarised per source and primer set.
4. **Predict in silico.**
   - `DECIPHER::MeltDNA` predicts melt, derivative and positional helicity curves for each
     haplotype.
   - The script prepares FASTA files for uMELT, then reads and plots uMELT's prediction.

## Output

All files are written to `results/melting_curves/`:

- `melt_curves_long.csv` and `column_parsing_report.csv`
- `tm_by_curve.csv` and `tm_summary.csv`
- `fig_main_curves.png`, `fig_main_unknown_vs_reference.png` and the same two figures for the
  flagged set
- `insilico_*.png`, `insilico_predicted_tm.csv`, `umelt_*` and `session_info.txt`

![Unknown samples against the mean reference curves, per primer set](../figures/melt_unknown_vs_reference.png)

Mean Tm (°C) of the reference species on the example data:

| Primer set | species_A | species_B | Difference |
|---|---|---|---|
| C | 83.2 | 84.4 | 1.2 |
| D | 80.0 | 79.0 | −1.0 |
| EF | 84.6 | 83.6 | −1.0 |
| CEF | 85.4 | 86.4 | 1.0 |

What the run finds:

- **Matched unknowns:** for each of the six unknowns of known species, the Tm lies within
  0.25 °C of its own reference's mean on every primer set, and about 1 °C from the other
  species. Its curve shape is also closest to its own reference (the end-to-end test checks
  this).
- **Ambiguous unknown:** `Unknown_007` sits about halfway between the two species on all four
  primer sets.
- **Failed run:** `Unknown_008` has a peak height of 0.06, against about 1.2 for real curves.
  Its "Tm" is at the low end of the temperature range.
- **In silico:** DECIPHER predicts species_B's fragment C haplotypes to melt about 1.5 °C
  higher than species_A's. That agrees in direction with the measured difference on primer
  set C ([`../figures/melt_insilico_derivative.png`](../figures/melt_insilico_derivative.png)).

## Interpretation and caveats

- **Use several primer sets.** One primer set can separate two species by only about 1 °C, which
  is close to the run-to-run variation between plates. A species call is only reliable when
  all primer sets agree.
- **Check the peak height as well as the Tm.** A failed run still "has" a Tm: the maximum of
  noise. Check `peak_value` in `tm_by_curve.csv`, and flag runs whose peak is close to the
  baseline.
- **Tm resolution.** Tm is read from the raw data, so its precision equals the instrument's
  temperature step (0.1 °C here). The smoothed curves in the figures are never used for Tm.
- **Primer dimers.** A second peak can be higher than the product peak. The Tm window per
  primer set handles this, but it has to be set from the reference runs.
- **In silico is not absolute.** MeltDNA and uMELT depend on salt settings and their models.
  Their absolute Tm differs from the instrument's. Use them for the expected *difference and
  order* between haplotypes, not to match an unknown to a temperature.
- **Only species in the reference set can be called.** An unknown from a species without a
  reference can look "intermediate". An ambiguous result means: sequence it.

## Decision

A wildlife-forensics or biobank lab uses the output to:

- **Report an identification** when every primer set agrees with one reference within the
  run-to-run variation.
- **Escalate ambiguous samples** for sequencing, such as a barcoding gene, instead of
  reporting a guess.
- **Repeat failed runs.** A flat curve is a laboratory problem, not a negative result.
- **Design or check an assay.** If the in silico predictions show that two species'
  haplotypes melt within a few tenths of a degree, choose another primer set before using the
  assay in casework.
