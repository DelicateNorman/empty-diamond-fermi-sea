# An empty diamond in a square-lattice Fermi sea

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions.

[Question and proof](proof.pdf) · [Text](proof.md) · [Development notes](log.md) · [Selected actions](actions.jsonl)

We prove an expansion of the log probability through the linear term in the diameter. The open question asks whether the remainder converges and, if so, to what value.

## Reproduction

Tested with Python 3.12.3, python-flint 0.9.0, mpmath 1.3.0 and SymPy 1.14.0.

~~~sh
python3 -m pip install python-flint mpmath sympy
sh run.sh
~~~

Compare with [output.txt](output.txt).

* [verify.py](verify.py) requires only python-flint and the standard library. It checks the exact product of Section 8 using 1024-bit ball arithmetic for seven radii up to 64. Each [interval](bounds.json) is strict, with integer endpoints in units of one trillionth. The checker also tests fourteen altered bounds.
* [expand.py](expand.py) performs the Euler–Maclaurin substitutions in Section 7. It retains the contributions through linear order. The output uses H for log of two pi, V for log of two, L for log of n, U for log of the Barnes function at one half and Z for the derivative of zeta at minus one.
* [audit.py](audit.py) works at 72 decimal digits. It integrates the angular kernel and constructs the full site determinant independently for radii 1, 2, 4 and 8. It also compares single-factor triangular Gram determinants with the Barnes formula for degrees 1, 4 and 6 and all combinations of two reflection exponents and three tilts. These are numerical cross-checks.

To rebuild the note use Pandoc, pdfLaTeX and TeX Live with the NewTX and Source Sans fonts.

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.06in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

Text and data under CC BY 4.0. Code under Apache-2.0.
