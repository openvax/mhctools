# PRAME binding ranks with NetMHCpan 4.2c and 4.2f

**Single-protein sanity check · MHCTools 4.52.37 · 2026-12-30 · HLA-A*02:01**

!!! note "Experiment note"
    This page records a one-off build and flanking-context comparison on human
    PRAME. For general NetMHCpan usage, see the
    [MHC binding and presentation guide](binding.md#netmhcpan).

**Adding the source flanks changed the top peptide. Changing builds kept
the same winner within each condition.** Without flanks, both versions
placed `NLTHVLYPV` first for binding. With flanks, `VLDGLDVLL` led both
binding and presentation. The builds agreed on every peptide-only rank.

We compared the same 2,500 overlapping 8-12 residue windows from canonical
human [PRAME, UniProt P78395](https://www.uniprot.org/uniprotkb/P78395/entry)
in all four runs. Each row refers to one window and one allele.
**Lower percentile ranks indicate stronger predictions.** The percentiles
come from NetMHCpan's reference distributions. A place such as #2 is the
ordering within these 2,500 PRAME windows, with equal ranks sharing a place.

## Strongest prediction in each condition

Binding affinity (BA) and eluted-ligand presentation (EL) answer different
questions. The table uses the native `%Rank_BA` and `%Rank_EL` separately.
IC50 is the predicted concentration for the BA winner.

| Build | Flanks | Best BA | BA rank | IC50 (nM) | Best EL | EL rank |
|---|---|---|---:|---:|---|---:|
| 4.2c | No | NLTHVLYPV | 0.039% | 6.66 | TLAKFSPYL | 0.033% |
| 4.2f | No | NLTHVLYPV | 0.039% | 6.66 | TLAKFSPYL | 0.033% |
| 4.2c | Yes | VLDGLDVLL | 0.043% | 11.16 | VLDGLDVLL | 0.028% |
| 4.2f | Yes | VLDGLDVLL | 0.051% | 11.18 | VLDGLDVLL | 0.027% |

## Which binding predictions moved?

Values are BA percentile ranks. Coordinates are one-based and inclusive.
The four starred windows were reported as HLA-A*02:01 epitopes by
[Kessler et al.](https://pubmed.ncbi.nlm.nih.gov/11136822/).

| PRAME | Peptide | 4.2c plain | 4.2f plain | 4.2c flanked | 4.2f flanked |
|---|---|---:|---:|---:|---:|
| 100-108 | VLDGLDVLL* | 0.324% | 0.324% | 0.043% | 0.051% |
| 142-151 | SLYSFPEPEA* | 0.629% | 0.629% | 0.206% | 0.161% |
| 248-256 | TLAKFSPYL | 0.076% | 0.076% | 0.058% | 0.056% |
| 300-309 | ALYVDSLFFL* | 0.043% | 0.043% | 0.052% | 0.057% |
| 425-433 | SLLQHLIGL* | 0.118% | 0.118% | 0.075% | 0.055% |
| 435-443 | NLTHVLYPV | 0.039% | 0.039% | 0.425% | 0.446% |

With flanks, `NLTHVLYPV` fell from #1 to #21 in 4.2c and #23 in 4.2f.
`SLLQHLIGL` moved from #5 to #4 and #2 respectively. Its EL place stayed
at #2 in every run (0.036% without flanks, 0.030% and 0.031% with flanks).
All four published epitopes reached the BA top ten with flanks in both builds.

## Agreement across the protein

Each contrast holds one factor fixed. The median absolute change is in
percentage points. The last column counts windows shared by both BA top tens.

| Contrast | BA ranks changed | Median absolute BA change | EL ranks changed | Shared BA top 10 |
|---|---:|---:|---:|---:|
| 4.2c vs 4.2f, plain | 0 | 0.000 | 0 | 10 |
| 4.2c vs 4.2f, flanked | 2,499 | 1.434 | 2,498 | 9 |
| Add flanks, 4.2c | 2,500 | 5.725 | 2,498 | 5 |
| Add flanks, 4.2f | 2,500 | 5.940 | 2,500 | 6 |

Both builds put 14 windows below 0.5% BA without flanks and 25 below
0.5% with flanks. Of the 25 flanked windows, 23 were shared. The same
count can hide different windows. Because the unflanked ranks agree,
each flanked difference between builds also equals the difference between
their responses to adding flanks.

[DTU's version history](https://services.healthtech.dtu.dk/services/NetMHCpan-4.2/)
describes corrected context training data in 4.2e and a memory fix in
4.2f. These predictions reflect model behavior. The physical binding
of a fixed peptide to HLA does not change with its source sequence.
This single-protein comparison cannot establish which build is more accurate.

## Reproduce the comparison

Install both [versioned launchers](binding.md#compare-netmhcpan-and-netmhciipan-releases).
We used the Darwin arm64 builds and UniProt sequence version 1 (509 residues).
For each window the flanked run uses up to three native residues on either
side. The original runs used X padding for the 30 windows with incomplete
flanks. On MHCTools 4.53.1 and later, the example explicitly requests that
[padding policy](binding.md#protein-context-for-class-i-and-class-ii).
Omit both flank arguments for the plain run. Passing two empty strings
requests padded context. From 4.53.0, you can also keep the same inputs and
set `use_flanks=False` on the plain model or use
[`-no-flank` on a shared CSV](binding.md#compare-netmhcpan-and-netmhciipan-releases).

```python
from pathlib import Path

import pandas as pd
from datacache import fetch_file
from mhctools import NetMHCpan42

path = fetch_file("https://rest.uniprot.org/uniprotkb/P78395.fasta",
                  subdir="mhctools/uniprot")
header, *lines = Path(path).read_text().splitlines()
seq = "".join(lines)
assert "P78395" in header and "SV=1" in header and len(seq) == 509

data = pd.DataFrame([
    (i + 1, seq[i:i+n], seq[max(0, i-3):i], seq[i+n:i+n+3])
    for n in range(8, 13) for i in range(len(seq) - n + 1)
], columns=["start", "peptide", "n_flank", "c_flank"])
flanks = dict(n_flanks=data.n_flank.tolist(), c_flanks=data.c_flank.tolist())
for version in ("4.2c", "4.2f"):
    model = NetMHCpan42(alleles=["HLA-A*02:01"], program_name=f"netMHCpan-{version}",
                        alanine_pad_flanks=False)
    for condition, inputs in [("plain", {}), ("flanked", flanks)]:
        rows = model.predict(data.peptide.tolist(), **inputs)
        assert [r.peptide for r in rows] == data.peptide.tolist()
        prefix = f"{version}_{condition}"
        data[prefix + "_BA"] = [r.affinity.percentile_rank for r in rows]
        data[prefix + "_EL"] = [r.presentation.percentile_rank for r in rows]
        data[prefix + "_nM"] = [r.affinity.value for r in rows]
        print(data.nsmallest(10, prefix + "_BA")[["start", "peptide", prefix + "_BA"]])
data.to_csv("prame-ranks.csv", index=False)
```

We matched each window by start and peptide to native FASTA runs with
`-BA` and lengths 8 through 12, adding `-context` only for flanked runs.
Both percentile ranks and predicted IC50 matched for all 10,000 rows
at the precision printed by NetMHCpan.
