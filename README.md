# An action-slope criterion for the scalar Morse index of Einstein–scalar two-brane equilibria

Author preprint **1.1.1**, 8 December 2026. Ronald Bibb, Liberty University.
Prepared for Journal of Mathematical Physics; not submitted to JMP and not peer reviewed.
Zenodo version DOI: [**10.5281/zenodo.24977875**](https://doi.org/10.5281/zenodo.24977875), reserved for the author’s disclosure revision.
Concept DOI: 10.5281/zenodo.24518391.
Related Paper A: [version 1.1.0](https://doi.org/10.5281/zenodo.24942888), verified as its latest published version on 8 December 2026.

- [Named article](manuscript/JMP_coexistence_article.pdf): 34 pages.
- [Matching supplement](manuscript/SI.pdf): 21 pages. Keep both PDFs together for local cross-document links.
- [Current claim-to-evidence index](docs/CLAIM_MAP.md).
- [New evidence and saved-record checks](releases/v1.1.0/README.md).
- [Baseline numerical replay instructions](docs/REPRODUCIBILITY.md).

The revision integrates the oriented action-slope index theorem, the certified connection of the rational pair to its fold, nonquadratic and softer-wall examples, finite coefficient neighborhoods and six exact pairs, domain-dependent additional-sector counts, and two repaired families of finite-time homogeneous evolutions. The manuscript states the inherited analytic assumptions and distinguishes interval certificates from floating-point observations. It does not establish an unrestricted nonlinear stability theorem or a continuum heteroclinic orbit.

Saved-record checks pass; no numerical producer was rerun for this release. Historical numerical inputs, adverse results, and earlier releases remain preserved. The new scientific evidence packets retain their original member hashes. Private manuscript sources, anonymous copies, internal manuscript reviews and active research administration are not part of this public repository.

```sh
python3 -B src/verify_package.py
cd releases/v1.1.0
python3 tools/verify_connection_records.py
python3 tools/verify_extended_records.py
```

The first command verifies package/import identities. The last two audit saved records using Python's standard library; they do not integrate an ODE. Plot regeneration uses NumPy and Matplotlib. See [rights](RIGHTS.md) for code/data permissions; the Zenodo preprint retains CC BY 4.0.

Version 1.1.1 changes the AI disclosure and release identifiers only. See [disclosure provenance](releases/v1.1.1/README.md). Scientific evidence and checks remain under releases/v1.1.0/. The prior version is published at https://doi.org/10.5281/zenodo.24976540.
