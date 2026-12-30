# Erasure correctability and stabilizer entropy under local unitaries

**[Erin Krasniqi](https://erin-krasniqi.github.io/)** · Rochester Institute of Technology, RIT Kosovo · 21 December 2026 · v2

[Read the paper (PDF)](erasure.pdf) · [Article and explanation](https://erin-krasniqi.github.io/articles/protecting-quantum-magic/) · [BibTeX](citation.bib) · [ORCID](https://orcid.org/0009-0008-0051-4163)

## Abstract

Let two disjoint regions of a stabilizer code each admit arbitrary unitary control, with the remaining qubits untouched. When can these operations reduce the stabilizer Rényi entropy of an encoded state below that of its input? For a Clifford encoder we prove that such a reduction is impossible for every pure input if and only if each region is separately correctable against erasure. The union may support a logical Pauli. The bound concerns the full state before syndrome measurement and holds even for operations that take the state out of the code space. We prove it by bounding the Pauli coefficients of observables compressed to the logical space. A separate application to the four-qubit amplitude-damping code gives the exact minimum under independent single-qubit rotations. Four is the minimum length for this property among Clifford encodings of one qubit. Both results hold at every finite order α ≥ 1 and allow an untouched reference entangled with the input.

## Reproducing the checks

`check.py` is the numerical verification script also published on the article page. It checks the compressed Pauli matrices, the plotted entropy curves and the pair-factorization calculation. These numerical checks are not a substitute for the proofs in the paper.

With Python 3.10+ and NumPy installed:

```sh
python check.py
```

## Citation

The author-hosted article is dated 21 December 2026. The PDF in this repository is identical to [v2 on the author's website](https://erin-krasniqi.github.io/articles/protecting-quantum-magic/v2.pdf).

See [citation.bib](citation.bib) or GitHub's citation metadata for the reference. The article page describes the author's use of AI in the research process.
