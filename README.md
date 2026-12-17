# PC-90250 · Certified approximation of the sharp planar heat-flow constant

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90250) · [Proof PDF](proof.pdf) · [Proof source](submission/proof.md) · [Log](log.md) · [Dated technical records](trace/actions.jsonl)

The [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/2473) explicitly allows a characterization giving certified bounds of arbitrarily small prescribed gap. We give such a construction. For any positive rational epsilon the finite-stage procedure in Sections 6–7 terminates with a rational bracket of width below epsilon. No attainment assumption or uniform positive floor for the approximating densities is needed.

**What to review.** Section 2 extracts quantitative derivative estimates from the original Gram data. Section 3 folds an arbitrary period onto one controlled square. Sections 4–5 rule out spurious limits from zeros and diverging means. Section 6 gives bounds making a finite exclusion effective; Section 7 interlaces both searches. The procedure is extremely expensive. The result is computability, not a new decimal bound or a practical solver.

## Finite checks

Expert review; no official checker. From this directory, use Python 3.12.3 and python-flint 0.9.0, with SymPy 1.14.0 for the optional audit. Use the [v1 source archive of Abu-Ajamieh and Huo](https://arxiv.org/src/2610.20653v1) as data. The scripts read the JSON certificate member, without extracting or running external code.

```sh
curl -fL https://arxiv.org/src/2610.20653v1 -o source.tar
python3 -IB submission/check.py source.tar
python3 -IB submission/audit.py source.tar
```

The member is anc/code/tensor_lower_6_1_0_1_4_align_3_2_certificate.json with SHA-256 afd1ac286b0bc36ca50604de8f6b7e54d1a2a4a2e59e7859e58da26b00b2dffa. Use check.py first for digest, identity and finite lemma. It adapts [our earlier verifier](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/c95db8db694a3e3f9254a329ff61c628c12947ed/heatjet/lower.py). The optional audit uses characteristic polynomials and an alternative multidegree grouping, checks the scaled jets symbolically and includes limiting examples. See [outputs](check_output.txt). Neither script implements the exhaustive bracket search; that algorithm and its error budgets are specified in the proof.

Rebuild with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, programming, verification and drafting. Text and data: CC BY 4.0. Code: Apache-2.0. External papers and data retain their own terms.
