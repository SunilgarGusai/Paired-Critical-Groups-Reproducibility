<p align="center"><img src="docs/assets/repository-banner.svg" width="100%" alt="Paired critical groups and flow lattices research data companion"/></p>

<h1 align="center">Paired Critical Groups and Flow Lattices</h1>
<p align="center"><strong>Reproducibility companion for</strong><br/>Laplacian-cospectral graphs with isometric paired critical groups and nonisometric flow lattices</p>

<p align="center"><a href="data/">Exact data</a> · <a href="scripts/">Verification scripts</a> · <a href="MANIFEST.csv">SHA-256 integrity</a> · <a href="#reproduction">Reproduction</a></p>

## Study at a glance

The construction joins a clique to disjoint copies of two seven-vertex Laplacian-cospectral graphs. For even connectivity, the family has isometric canonical paired critical groups and common full successive-minima profiles, while fifth flow-theta coefficients distinguish its flow lattices. The companion provides finite exact checks of the stated mathematical identities, not a proof by enumeration.

## Evidence and reviewer map

| Evidence | Cases | Archived certificate |
|---|---:|---|
| Integer CRT maps | 24 | [crt_isometry.json](data/crt_isometry.json) |
| Binary quotient dimensions | 975 | [binary_nullity.json](data/binary_nullity.json) |
| Discriminant geometry | 154 | [discriminant_geometry.json](data/discriminant_geometry.json) |
| Minima and indecomposability certificates | 178 | [successive_minima.json](data/successive_minima.json) |
| Spectral identities and theta coefficients | 70 | [spectral_theta.json](data/spectral_theta.json) |
| Grounded vertex invariance and atlas search | 20 family instances; 1,044 atlas representatives screened | [grounding_atlas.json](data/grounding_atlas.json) |

The graph case sets overlap. Exhaustive cut enumeration is restricted to small graphs and exhaustive short-flow enumeration to four instances. No external dataset is required.

## Reproduction

Python 3.11.9, SymPy 1.14.0 and NetworkX 3.6.1 were used.

    python -m pip install -r requirements.txt
    python reproduce.py

The runner creates a temporary copy, executes all six checks, and compares the resulting JSON data exactly with the archived values. It does not overwrite the distributed results. The scripts use exact integer or rational arithmetic for the stated certificates.

## Data availability and research provenance

The graph instances are generated from explicit finite constructions. OpenAI ChatGPT assisted substantially in mathematical argument development, literature discovery, verification-code generation and manuscript drafting. The numerical checks are computational reproducibility evidence; they do not constitute independent human peer review or establish scientific priority. This companion does not claim journal acceptance or publication.

## Citation

Refer to the manuscript title above and the repository revision consulted. Publication details and authorship metadata will be supplied when confirmed.


## Extended verification companion

The following curated archives extend the earlier public snapshot. Extract each archive into its own writable folder and follow the included README. Every archive contains a SHA-256 manifest. Finite checks and computational replay supplement, rather than replace, independent mathematical review. The original repository revision remains available.

| Evidence archive | Scientific scope | Main verification command |
|---|---|---|
| [exact-mathematical-checks.zip](reproducibility/exact-mathematical-checks.zip) | Integer-map, parity and geometry checks | python verify.py |

No manuscript drafts or private working materials are distributed. The archives contain only research-facing data and verification programs. No acceptance or independent priority clearance is asserted.
