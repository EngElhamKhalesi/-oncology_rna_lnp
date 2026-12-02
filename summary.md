# Oncology RNA/LNP calculation summary

> computational research summary; not validated for clinical or experimental use

## Oligonucleotide descriptors

| Target | Length | GC % | Tm °C | MW g/mol | Hairpin heuristic | TLR motif |
|---|---:|---:|---:|---:|---|---|
| HER2 | 19 | 52.6 | 51.1 | 6077.8 | low (0) | none |
| BIRC5 | 19 | 57.9 | 53.2 | 5979.8 | low (0) | none |
| KRAS G12D | 15 | 46.7 | n/a | 4472.0 | low (0) | none |
| CTNNB1 | 27 | 44.4 | n/a | 8691.4 | low (0) | flag |

## KRAS G12D allele motif check

Result: **PASS** (heuristic).

## LNP reference design

Diameter 80 nm; raw sphere mass 0.281 fg; reference calibrated mass 0.295 fg; payload 2 wt%; raw mass-derived duplex estimate 261; calibrated reference target 273; N/P 13.7.

## Limitations

- Tm and hairpin are simplified sequence heuristics; no nearest-neighbor thermodynamics or folding engine is used.
- Allele check tests short codon-complement motifs and does not model binding affinity or full transcript variation.
- Reference calibration values are supplied as reference fields; they are not inferred from the raw equations.
- LNP N/P and encapsulation are design inputs/reference estimates; this tool does not predict biological performance.
