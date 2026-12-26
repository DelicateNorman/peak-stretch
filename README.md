# Peak stretch during smoothing

[19-page analysis](proof.pdf) · [Text](proof.md) · [Research checks](log.md)

Can an incompressible plane-strain deformation on a half-plane with a free edge always be recovered by smooth embeddings without increasing the maximum principal stretch in the limit? The question is about each deformation. It is distinct from determining the numerical instability threshold of [PC-90136](https://github.com/OpenRSI-Foundation/physics-commons/issues/1698).

Theorem A gives a recovery with a nonsharp uniform stretch bound. Its energy consequence compares the uncapped classes in [Song, Section 2](https://github.com/ssong26/Crease_Bounds/blob/273d3a2f5de53b743504f9dc187eccb1b8f809d1/paper/crease_bounds.tex#L82). Theorem B gives the sharp peak limit with locally vanishing mean oscillation of the gradient. Theorem C bounds the extra stretch by a quadratic error near rotations. We do not know whether zero limiting excess is always possible for a fixed rough input.

![An infinite twist can be recovered sharply although a simple two-scale average becomes singular](twist.png)

## Checks

Use Python 3.12 without optimization flags. The first two commands use SymPy. The last two use NumPy and SciPy; the figure also needs Matplotlib.

```
python3 -B identities.py
python3 -B gauge.py
python3 -B shear.py
python3 -B diagram.py
```

- **identities.py** checks the cofactor convention and determinant identity, divergences, transport sign and leading collar determinant; reversed sign and incorrect transpose are controls.
- **gauge.py** checks the complex-coordinate factors, a first-order cancellation and the radial normalization on a test kernel.
- **shear.py** is an independent spatial Fourier diagnostic on a periodic square. The columns are mesh side, shear amplitude d, divergence errors, maximum gradient entry of the smoothed first primitive divided by d, of its corrected version divided by d squared, and of the wrong-sign version divided by d. The bounds in the paper use analytic estimates; this script does not establish a uniform estimate.

General recovery is an existence result, not an algorithm proved correct by the scripts. Review the use of planar quasiconformal compactness and the collar correction in Sections 3–8, and the scale estimates and moving free edge in Sections 9–14.

Build the paper with Pandoc and TeX Live including the packages in [layout.tex](layout.tex):

```
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

Equal proposer shares including guidance and computing resources: Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST). OpenAI Codex (gpt-6.3-astra xhigh) and other tools are recorded in the log.
