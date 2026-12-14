# What the four proofs actually share

I checked the [source snapshot](https://math.mit.edu/~drew/alpoge-anon-claude/source/index.html) in two ways. An import makes a declaration available. A path through exported Lean expressions shows an actual reference chain. Neither establishes logical necessity or identifies what Alpöge had in mind by “the right definition.”

## All 56 proof modules

[imports.tsv](imports.tsv) starts from each wrapper in [the index](../sources/targets.tsv) and follows the `import P.Mnnnnn` and `public import P.Mnnnnn` lines. All 56 graphs reach all nine sampled module names. Across the full graphs, 1,698 module names recur everywhere. Only 65 have identical file hashes across all graphs. After collapsing ASCII whitespace, 110 match. This normalization is a text comparison, without Lean elaboration. See [shared.json](shared.json).

Three especially relevant files match byte for byte in all 15 projects. Under `src/P/`, `M82827.lean` specifies a Euclidean plane, `M17294.lean` contains the filtered model `w357961.v827334` and `M64137.lean` gives the local axioms and the weighted inequality `w988133.star`. The other six sampled files each have two hashes, split between the 50 wrappers in the numbered projects and six in the zeros and Zilber–Pink projects. In particular, there are differences in the actual proof scripts as well as formatting. Avoid equating files by name alone.

## Four exported proof values

[paths.csv](paths.csv) gives the number of edges from each root to 19 named declarations. The JSON witnesses list the actual paths. I checked all 76 paths in the four exports, comprising 245 distinct edges when deduplicated separately within each graph. Selected lengths follow.

| Root | Local family Δ | Prime scaling | Weighted inequality | Plane |
|---|---:|---:|---:|---:|
| Rational abc | 9 | 10 | 10 | 10 |
| ERH, proof B | 6 | 7 | 7 | 8 |
| Skolem problem | 10 | 11 | 11 | 11 |
| Zilber–Pink, proof C | 8 | 9 | 9 | 10 |

The tracer follows explicit constant references from exported definitions, theorems and opaque values, including arguments and internal binder types. It omits top-level declaration types, does no reduction, and filters names during path search. These are witnesses, without claims of minimality. The other 52 wrappers were examined at the import level only.

The common family has a global filtered object over the rationals, an assignment of filtrations, symmetry and normal-law constraints, composition laws, and local scores $\Delta_p$. For a common label the [four-rule argument](../Rigidity.md) determines the local scores. The inequality `star` separately bounds a sum of local losses weighted by $\log p$ in terms of the global score's supporting weights, column sizes and entropy. Recovering the local formula alone cannot show the full construction exists. No target in the 41 specifies an object by the name “absolute shtuki.”

## Reproduction

From this directory, `python3 check.py` checks the committed endpoints, lengths and digests. For the stronger checks use local copies of the extracted sources and the four [export files](https://math.mit.edu/~drew/alpoge-anon-claude/exports/) specified in [selected.sha256](selected.sha256). The latter hashes refer to the uncompressed exports. The [source manifest](source.sha256) covers the compressed source archives. The export conversion needs a Linux environment, GNU C++20, zstd and several GB of free space. Nothing is downloaded automatically.

~~~sh
python3 imports.py /path/to/Arithmetic
bash replay.sh /path/to/exports
~~~

The replay expects compressed files named `project-XX/Name.solution.ndjson.zst` relative to the export root. It checks the uncompressed hashes before parsing, rebuilds the edges, checks every recorded step and compares regenerated paths. No external Lean kernel replay is part of these checks.
