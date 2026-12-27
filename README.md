# Spherical ferromagnet on its curling line

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers, 50% each including direction and computing resources.

Does every nonuniform ground state at the first coexistence point have zero net moment along the easy axis? See the [18-page note](proof.pdf) and its [source](proof.md). We use zero field, local exchange, saturation, uniaxial anisotropy and full-space magnetostatics. The size and anisotropy vary together, as specified in §2.

For review, we locate first coexistence strictly between 0.03 and 0.53 in the stated units, bound the absolute normalized axial mean by 0.932 and prove nonzero transverse circulation. These results do not force the axial mean to vanish. The trial magnetization is used to prove an upper bound on the location of the transition. It is not asserted to minimize energy.

## Check the calculations

Use Python 3 with assertions enabled (tested with Python 3.12.3). The rational checks require python-flint. The numerical audit is separate.

```sh
python3 -m pip install python-flint==0.9.0
python3 spectrum.py
python3 verify.py
python3 controls.py
python3 -m pip install numpy==2.5.5 scipy==1.18.1
python3 audit.py
```

- [Spectrum](spectrum.py) uses alternating spherical Bessel series and Bernstein coefficients to check §5. In particular it distinguishes the first multiplet from the next distinct eigenvalue.
- [Energy check](verify.py) takes the explicit candidate in §11 and the [comparison field](field.json) of §12. For each component the rows specify three monomial exponents and a rational coefficient. The polynomial is divergence free. The accompanying exterior field pays for matching its normal trace. Both contributions are included before applying the projection bound. The printed exchange number is the unscaled mean squared gradient, axial is the mean **square** of the third component, and stray includes the factor three. The final energy bound is below 0.99914 at q = 0.53.
- [Controls](controls.py) checks the constants, tests the exterior operator on four harmonics and rejects five corrupted fields.
- [Numerical audit](audit.py) uses spherical quadrature, complex-step differentiation and spherical harmonics. It also checks the Neumann data directly from Bessel functions. Its floating-point numbers are diagnostics.

Read §§6–10 for the uniform lower and symmetry arguments and §15 for compactness and attainment. Section 16 gives a comparison criterion for future answers. The scripts support the estimates; no finite scan is used to conclude global optimality.

## Sources and record

The literature and scope are in §18. Rebuild the PDF using Pandoc, TeX Live and the [header](layout.tex):

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

[Development](development.jsonl) includes 72 selected redacted records of work with OpenAI Codex (gpt-6.3-astra xhigh): public progress messages, research checks, exploratory computations, program drafts and proof sections. [Check excerpts](trace.jsonl) are a subset. The record is not a full transcript or executable notebook. A discarded extension of the search initially used insufficient reflection samples, producing an impossible negative field estimate. The certificate uses the simpler explicitly stated family and exact integrals over the full ball and sphere. The finished scripts and note supersede exploratory estimates.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Cited works retain their own terms.
