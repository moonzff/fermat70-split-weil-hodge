# Split-Weil Four-Curve Reduction, Mod-2 Stickelberger Torsion, and Klein–Plücker First-Order Unobstructedness for the Open Degree-70 Fermat Fourfold Hodge Orbit

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25468171.svg)](https://doi.org/10.5281/zenodo.25468171)

**Author:** Moonz Li (`Department of Mathematics, Independent Researcher, China`, ORCID: [0009-0000-6174-6349](https://orcid.org/0009-0000-6174-6349))  
**Permanent Zenodo Archive:** [https://doi.org/10.5281/zenodo.25468171](https://doi.org/10.5281/zenodo.25468171)  
**License:** MIT (code) / CC BY 4.0 (manuscript)

Companion verification suite (`verify_all.py`), zero-`sorry` Lean 4.15.0 kernel module (`lean4/Fermat70SplitWeilCore.lean`), and 6-page AMS-LaTeX manuscript (`paper/paper_D1_fermat70_split_weil_hodge.tex` / `.pdf`) for:

> **Split-Weil Four-Curve Reduction, Mod-$2$ Stickelberger Torsion, and Klein–Plücker First-Order Unobstructedness for the Open Degree-$70$ Fermat Fourfold Hodge Orbit**

## Reproducible Verification (`< 0.3s`, Python 3.9+ Standard Library Only)

```bash
python3 verify_all.py
lean lean4/Fermat70SplitWeilCore.lean
```

## Generative AI Statement

Large language model agents (Google DeepMind Antigravity / Gemini, 2026) were utilized during exploratory research for testing counterexamples, drafting symbolic Python 3.9 verification scripts, and encoding Lean 4 structures. All mathematical definitions, theorem statements, proofs, and primary-source bibliographic citations were independently verified for accuracy, and every computational claim is deterministically checked by `verify_all.py` and `lean4/Fermat70SplitWeilCore.lean`. No generative AI tool is listed as an author, and the human author assumes full responsibility for the integrity and correctness of the work.
