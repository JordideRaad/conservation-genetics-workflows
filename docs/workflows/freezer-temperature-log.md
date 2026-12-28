# Biobank freezer temperature log

Script: [`R/freezer_temperature_log.R`](../../R/freezer_temperature_log.R)

## Question

Did the −80 °C freezer holding the biobank samples stay within its limit over the period, and
is the log itself complete enough to prove it?

## Input

The input is a CSV export from a probe logger, with separate date and time columns and a
temperature column. Column names, formats, separators and the time zone are set in the CONFIG
block.

```
Date,Time,RTD
01/02/2026,00:00:00,-80.2
01/02/2026,00:05:00,-79.8
```

The example log in [`data/example/freezer/`](../../data/example/freezer/) is simulated. It
covers 30 days at 5-minute intervals and contains:

- two door openings;
- one slow warming event above −70 °C;
- one 4-hour logging gap;
- one duplicated timestamp;
- three malformed rows: a wrong date format, `ERR` and `--.-`.

## Method

The script uses base R only:

1. **Parse the timestamps.** Date and time are combined into one timestamp in an explicit time
   zone (`Europe/Brussels` by default). Rows whose timestamp or temperature cannot be parsed
   are written to `unparsed_rows.csv` and left out of the summary. They are never dropped
   silently.
2. **Sort and check completeness:**
   - readings are sorted by time;
   - duplicated timestamps are reported;
   - logging gaps are reported: intervals longer than 3 × the typical (median) interval.
3. **Summarise the record:** period, number of readings, minimum, mean and maximum. It also
   counts the readings above the alarm threshold (−70 °C by default) and their share of the
   total.
4. **Plot** temperature over time. The line breaks at logging gaps, so a missing period is
   never drawn as a straight line.

## Output

All files are written to `results/freezer_temperature/`:

- `temperature_summary.csv`
- `logging_gaps.csv`
- `unparsed_rows.csv`, if any rows could not be parsed
- `fig_temperature_over_time.png`

![Freezer temperature over 30 days, with the −70 °C alarm line](../figures/freezer_temperature.png)

What the run finds on the example log:

- **Readings:** 8,591 valid readings at a 5-minute median interval.
- **Problem rows:** the 3 malformed rows are reported, and 1 duplicated timestamp is found.
- **Gap:** 1 logging gap of 4 hours, on 12 February from 01:00 to 05:00.
- **Alarm:** 128 readings (1.5%) are above −70 °C. Almost all fall in the warming event of 24–25
  February, which peaks at −63.4 °C. The first door opening also crosses the line briefly; the
  second does not.

The answer key, [`events.csv`](../../data/example/freezer/events.csv), lists every planted
event with its start and end.

## Interpretation and caveats

- **A gap is not a pass.** No readings means no evidence. A logging gap during an excursion
  could hide a thaw, so the gap report is as important as the alarm count.
- **Count versus duration.** "Readings above threshold" × the logging interval gives the
  approximate time above the limit, but only if the interval is regular. Check the gaps first.
- **Short spikes versus sustained warming.**
  - A door opening gives a short spike that the probe air temperature shows but the samples
    barely feel.
  - A slow drift over hours, as in the warming event here, points to a failing compressor or
    seal, and it does reach the samples.
- **Time zone and daylight-saving time.** In local time, clock times between 02:00 and 03:00
  occur twice at the autumn change and cannot be ordered unambiguously. Loggers set to UTC
  avoid this.
- **One probe, one position.** The log describes the probe's location, not every rack.

## Decision

A biobank or data steward uses the output to:

- **Document compliance.** The summary table and figure go into the freezer's quality record
  for the period. Any unparsed rows and gaps are explained in that record, not hidden.
- **Investigate excursions.** For each period above the alarm limit, find out its cause (door,
  defrost or failure). Then decide whether the samples inside need a stability check or must
  be flagged in the sample database.
- **Act on equipment trends.** Repeated slow warming events justify maintenance or moving the
  samples before a full failure.
- **Fix the logging.** Gaps and malformed rows point to problems with the logger or the export.
  Fix them so that the next audit has a complete record.
