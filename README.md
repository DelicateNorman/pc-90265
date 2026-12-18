# PC-90265 · Suppression of angular fluctuations in point vortex time averages

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each).

[Proposal #2580](https://github.com/OpenRSI-Foundation/physics-commons/issues/2580) · [Proof](proof.pdf) · [Source and references](submission/proof.md) · [Work log](log.md) · [Selected timestamped technical records](trace/actions.jsonl)

**Partial result.** The nonradial part of the long-time empirical vortex measure is O(1/N) in every fixed finite probability norm against any fixed twice continuously differentiable test of polynomial growth with the same type of derivative bounds. This also holds in the negative Sobolev norm of order −s for s > 3. In particular the mean square of every fixed off-diagonal monomial moment is O(1/N²). A finite observation horizon T adds a term of order 1/(T N^(3/2)) to the norm estimate, with unit circulation. Exact almost sure radiality at fixed N remains open.

The proof lifts the centered sphere to independent Gaussian coordinates at each time. It inverts the one-position projection of a pair derivative after canceling translations. The remainder admits a direct moment estimate without a temporal mixing assumption.

### Reproduction

No official checking program. With Python 3.12.3, standard library and assertions on, run here:

```sh
python3 -IBS submission/check.py
```

[Output](check_output.txt). The first two checks use exact arithmetic. The last independently tests the angular coefficients using the Cartesian velocity and gradient at 4,096 angles per case; this is a numerical diagnostic. Neither numerical estimates nor extrapolation enter the proof. Build the PDF with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, verification, code and writing. Text and data: CC BY 4.0. Code: Apache-2.0. External works retain their own terms.
