# Peak speeds of nonintersecting cosmic string loops

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Research note](proof.pdf) · [TeX](proof.tex) · [Audit](audit.md) · [Development record](log.md)

Page 1 defines the question. Pages 2–4 establish the free minimum for large cutoffs. Pages 5–7 prove a lower bound and give an embedded family. Page 8 matches the exponent within a restricted family. Page 9 explains the numerical instance and related work.

Run from this directory with assertions enabled.

~~~sh
sh run.sh
~~~

The [ball-arithmetic checker](certify.py) verifies [selected bounds](bench.json) for the example at η=1/100. [Direct quadrature](independent.py) checks the balance equation, means and selected chords using Gauss–Legendre integration. See [sample output](output.txt). Rounding may vary across machines.

Tested with Python 3.12.3, python-flint 0.9.0, SciPy 1.18.1 and NumPy 2.5.5. The following optional commands use Matplotlib 3.11.2 and TeX Live with newtx to rebuild the illustration and paper.

~~~sh
python3 -B figure.py
latexmk -pdf proof.tex
~~~

![Spatial projections and lower bounds on chord separation near half a period](chords.png)
