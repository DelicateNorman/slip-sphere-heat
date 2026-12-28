# Heat removal by surface slip

Can steady meridional bands that reverse direction, or vary with Péclet number, improve on the best leading coefficient from a fixed pole-to-equator motion? The sphere is held still and mirror symmetry is imposed. See pages 2–3 for the exact power and flux convention.

[27-page analysis](proof.pdf) · [text](proof.md) · [literature and audit](log.md)

For review: a bound of order square root of Péclet number uniform in the number of even modes; the sharp supremum of the limiting coefficients for fixed slips strictly directed on each hemisphere with the endpoint conditions on page 12; and an explicit improvement over pure mode two. The uniform sharp coefficient is the open question.

## Check the constants

Tested with Python 3.12.3. [check.py](check.py) uses fractions and Arb. It checks [seven finite slips](profiles.json) by rational polynomial positivity, direct integration of the wall moment, the power norm, and rigorous rounding of the coefficient. It also encloses the proposed comparison value with a tail bound. This is a verifier for specified lower witnesses, not a checker of the full open assertion.

```sh
python -m pip install python-flint==0.9.0
python check.py profiles.json
```

Expect PASS and a comparison value between 0.91453891 and 0.91453892. Supply a nonempty JSON list of records. Each contains weights, a list of raw coefficients in modes 2,4,..., and above, a strict positive lower claim after normalization. Use quoted decimals or fractions. Require positive second mode and strict positivity of the two endpoint-inclusive polynomials on page 24. Unsuccessful verification does not prove an upper bound. [make.py](make.py) regenerates the included examples.

## Independent audit

```sh
python -m pip install mpmath==1.3.0 sympy==1.14.0 numpy==2.5.5 scipy==1.18.1
python audit.py
```

Run [audit.py](audit.py) with assertions enabled. It integrates wall traction from the velocities, evaluates a hypergeometric representation, checks identities and tries four unsupported witnesses.

[70 selected development records](development.jsonl) include literature checks, technical drafts, progress updates and test results. They are excerpts, not a full transcript. Sections 5, 8–10 and 27 are marked as revised. Use the final files for reproduction. Rebuild the PDF using [layout.tex](layout.tex), Pandoc and TeX Live:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers (50% each), including equal supervision and computing resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with search, derivation, programming, verification and writing.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). The OpenRSI Foundation may archive and redistribute the pinned materials under these terms.
