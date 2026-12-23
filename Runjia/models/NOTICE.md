# Notice for the files in this folder

**`resources/qct_lookup_tables.json`** holds the quantum-chemical values of mono-, di-, tri- and tetranucleotides and base pairs published by Noshay et al. in
https://github.com/nosha003/sgRNA_iRF (files `HL.Bond.Basepair.txt`, `HL.Bond.Monomer.txt`, `HL.Bond.Dimer.txt`, `HL.Bond.Trimer.txt`, `HL.Bond.Tetramer.txt`, commit 696c376), re-formatted
as JSON and restricted to DNA k-mers; every value equals theirs to within a relative 1e-6 (ours are rounded). That repository is distributed under the MIT licence:

```
MIT License

Copyright (c) 2022 Jaclyn Noshay

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

**`resources/v_column_mapping.json`** says which (position, k-mer) indicator each position-by-k-mer column of the feature matrix of Noshay et al. (2023, *Nucleic Acids Research* 51:10147,
CC BY 4.0, https://doi.org/10.1093/nar/gkad736) is. It was decoded from that matrix; credit Noshay et al.

**`resources/A_family_a_column_list.csv`** lists the 348 family A columns in the order the builders emit them, one row each, with the block, group and prefix of
Appendix Table 1 and the parsed facets (side, window, molecular unit, descriptor, position, summary statistic). It is derived from this project's own code:
`sgrna.features.a_flank.build` and `sgrna.build.a_flank_fast._plan` agree on the 348 names and their order, and both match the `eng.flank.*` header of
`data/interim/features/a_flank.csv`. Nothing in it is third-party except the descriptor short names (`HLgapeV`, `HLgapeVE`, `Hbondenergy`, `Hbondstacking`,
`Noelectrons`), which are the property names of Noshay et al. credited above with the dots and the `raw` suffix removed.

**`facer.*`** is a FACER model trained on the 33,567 curated guides of the *E. coli* SpCas9 screen: the curated release of Browne et al. (2026, CC BY,
https://doi.org/10.7717/peerj.20706) of the screen of Guo et al. (2018, *Nucleic Acids Research* 46:7052, CC BY-NC, https://doi.org/10.1093/nar/gky572). Because the training guides and scores
come from a CC BY-NC article, use the model for non-commercial research, and cite all three papers.

**`lgb045x.*`, `cat167x.*` and `d099x-pf2000.*`** are not released, and are not alternatives to the model above. They are three of this project's own
configurations, fitted once each by `sgrna.cost.mint` so that every cell of the cost table reads off one object: a file whose bytes, trees and leaves can be
counted and whose cold start can be timed. Before they existed, a single row of that table answered those questions from up to three different fits, and a reader
comparing two cells of one row was comparing two models. Nothing in `sgrna/design` loads them -- `facer.*` is the one model the design tool scores with -- and,
like it, each saw every curated guide, so no held-out accuracy can be read off any of them. The mechanical difference is the sidecar: each minted `.json` records
`minted_by` and the `sha256` of the artefact it describes, and `facer.json` records neither. They are fitted on the same 33,567 curated guides, so the citation
and non-commercial terms of the paragraph above govern them too.

This is a reading of the source licences, not legal advice.
