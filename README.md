# Coprimality and the Bootstrapping of Metre from Syncopated and Contrametric Rhythms

Reference implementation, rhythmic corpus, and schema specifications accompanying the paper:

> **Coprimality and the Bootstrapping of Metre from Syncopated and Contrametric Rhythms**  
> Gaetano Fiorin — Department of Humanities, University of Trieste  
> ORCID: [0000-0002-7442-8208](https://orcid.org/0000-0002-7442-8208) · Contact: `gaetano.fiorin@units.it`  
> Tancredi Monterosso — University of Verona / Free University of Bozen  
> ORCID: [0009-0008-6633-0199](https://orcid.org/0009-0008-6633-0199) · Contact: `tancredi.monterosso@univr.it`

---

## Overview

Most computational models of metre induction infer beat structure from onset frequency and accent distribution, treating syncopation and contrametricity *a posteriori* as deviations or costs against an established metric grid. This project takes the opposite view: **interval asymmetry in syncopated and contrametric rhythms is an *a priori* source of metric structure**.

Given only a sequence of onset timestamps—with no prior cycle length, metrical template, accent, or onset frequency—the parser anchors at the first onset and executes four steps:

1. **Projection:** Every triple of onsets `(o₁, oⱼ, oₖ)` within the memory `window` (default `32` base units) forms a bipartition with consecutive durations `t₁ = oⱼ − o₁` and `t₂ = oₖ − oⱼ`. By the **Projection Theorem**, if `g = gcd(t₁, t₂)`, the bipartition divides its span into `m = (t₁ + t₂) / g` pulses of duration `g` (level `m@g`) and places the intermediate onset at pulse `i = t₁ / g`, where `gcd(i, m) = 1`.
2. **Resonance:** All levels projected over the same span combine into a single candidate metre, adding the common coarsest grid `(span // d)@d` where `d = gcd(g₁, g₂, ...)` if not already present.
3. **Recurrence:** A candidate metre survives only if at least one subsequent stretch of length `span` is settled within the observed surface and every settled stretch carries the exact same internal onset pattern.
4. **Shortest-Span Selection:** Among surviving candidates, the parser selects the metre with the smallest `span`, thereby recovering the cycle length directly from the surface.

On a fixed cycle of length `L`, the positions that project the full cycle at the unit pulse (`L@1`) are precisely the `φ(L)` positions **coprime** to `L`—unifying Temperley's (2021) second- and fourth-position syncopation, Arom's (1991) rhythmic oddity, and Toussaint's (2013) off-beatness under one arithmetic principle.

---

## Repository Contents

| File | Description |
| :--- | :--- |
| `metricparser.py` | Zero-dependency Python 3.9+ reference implementation of Section 4 / Appendix A (under 200 lines). |
| `corpus.csv` | Dataset of 73 rhythmic entries (69 attestations, 2 constructed isochronous controls, 2 Malian onset-frequency profiles) reducing to 57 distinct surfaces. |
| `datapackage.json` | [Frictionless Data](https://specs.frictionlessdata.io/tabular-data-package/) *Tabular Data Package* descriptor and field constraints for `corpus.csv`. |
| `corpus.schema.json` | [JSON Schema (Draft 2020-12)](https://json-schema.org/) specification for row records derived from `corpus.csv`. |

---

## Requirements

- **Python 3.9 or later** (uses multi-argument `math.gcd`).
- **No external dependencies** are required to run `metricparser.py`.
- Optional: `jsonschema` (or a Frictionless validator) if validating `corpus.csv` records against `corpus.schema.json` or `datapackage.json`.

---

## Quickstart

### Python API

```python
from metricparser import canonical, from_intervals, parse

# Parse an interval sequence (e.g., the Afro-Cuban tresillo: 3+3+2)
m = from_intervals([3, 3, 2])
print(m)
# 8@1 + 4@2 span=8 nested at 0

# Parse a 16-pulse interval sequence (e.g., the Afro-Cuban son clave: 3+3+4+2+4)
son = from_intervals([3, 3, 4, 2, 4])
print(son)
# 16@1 + 8@2 + 4@4 span=16 nested at 0

# Cross-rhythmic metre (West African bembé bell pattern)
bembe = from_intervals([2, 2, 1, 2, 2, 2, 1])
print(bembe)
# 12@1 + 6@2 + 4@3 + 3@4 span=12 cross-rhythmic at 0

# Grid & period normalization (Shiko [4,2,4,2,4] -> Cinquillo [2,1,2,1,2])
print(canonical([4, 2, 4, 2, 4]))
# [2, 1, 2, 1, 2]

# Count distinct metric analyses across all cyclic rotations of a surface
iv = canonical([3, 3, 2])
distinct = {from_intervals(iv[i:] + iv[:i]) for i in range(len(iv))}
print(len(distinct))
# 2
```

### Command-Line Usage

```bash
# Run over all 57 distinct surfaces in corpus.csv (with rotation counts)
python3 metricparser.py

# Parse a sequence of inter-onset intervals
python3 metricparser.py 3 3 2
```

### Interpreting the Output

A result such as:

```text
8@1 + 4@2 span=8 nested at 0
```

reads as follows:
- **`8@1 + 4@2`**: Metric levels in `cycle@pulse` notation (`8` pulses of duration `1` unit, plus `4` beats of duration `2` units). In every level, `cycle * pulse == span`.
- **`span=8`**: Total duration of the recovered cycle in the surface's coarsest base unit.
- **`nested` / `cross-rhythmic`**: `nested` when the sorted pulse durations form a divisibility chain (satisfying Lerdahl & Jackendoff's MWFR 2, e.g., `1 | 2 | 4`); `cross-rhythmic` when two levels clash (e.g., `6@2` against `4@3`).
- **`at 0`**: Timestamp of the anchor onset where the metre begins.

---

## Corpus & Schema Validation

[corpus.csv](corpus.csv) contains **73 entries** across 11 tradition labels (`Pygmy BaYaka`, `Bushmen San`, `W-African bell`, `Afro-Cuban`, `Ragtime`, `Ragtime half-bar`, `Pygmy Mbuti`, `Central African (C&T)`, `American dance`, `Malian jembe`, and `constructed`):

| Column | Description |
| :--- | :--- |
| `surface` | Canonical name of the rhythmic surface (`57` distinct values). |
| `intervals` | Space-separated canonical inter-onset intervals in base units. |
| `cycle` | Cycle length in base units (`sum(intervals)`). |
| `kind` | One of `attestation`, `constructed`, or `frequency profile`. |
| `tradition` | Cultural repertoire or source group. |
| `source_name` | Pattern label in the published source collection. |
| `notated_pattern` | Original notation recorded in the source collection (empty for the 2 Malian profiles; not used by the parser). |

### Reproducible Corpus Summary

Running the parser over `corpus.csv` yields:
- **57** distinct surfaces (from 73 entries): **51** multi-level analyses (**26** cross-rhythmic, **25** nested) and **6** single-level analyses (`Isochronous`, `Charleston`, `K3 aug121`, `T6`, `22 San 234`, `30 San 4646`).
- **350** cyclic rotations across the 57 surfaces, producing **152** per-surface distinct metric analyses (**43** globally distinct `Meter` objects).

---

## License

- **Dataset (`corpus.csv`) and metadata (`datapackage.json`, `corpus.schema.json`):** Creative Commons Attribution 4.0 International ([CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/)).
- **Source code (`metricparser.py`):** Open-source software license to be finalized by the author prior to repository release (e.g., MIT).
