# Incremental work from qutrit batteries

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers.

[Research note](proof.pdf) · [Source](proof.tex) · [First 320 marginal returns](excess.png)

With one more cell, the optimal work increment can exceed the thermodynamic work per cell. Our note proposes a proof of repeated positive excess for the specified three-level model. We ask whether the cumulative positive part has a strictly positive logarithmic coefficient.

## Reproduce

Use Python 3.12, python-flint, NumPy and SciPy. We used 3.12.3, python-flint 0.9.0, NumPy 2.5.5 and SciPy 1.18.1. Run `sh run.sh` and compare with [output.txt](output.txt). The last digits of floating-point experiments may vary across numerical libraries.

- [verify.py](verify.py) checks the constants in Section 7 and encloses the first 320 marginal returns. The numerical proof uses integer arithmetic and 224-bit Arb intervals.
- [controls.py](controls.py) enumerates full product spectra through ten cells and rejects 26 wrong or malformed certificates.
- [direct.py](direct.py) compares a truncated large-size energy calculation with the oscillatory expression evaluated at the estimated optimizing cutoff. The comparison is numerical and carries no error certificate.

Regenerate the illustration with `python3 -B figure.py` using Matplotlib 3.11.2. Use `latexmk -pdf proof.tex` with TeX Live including newtx to build the note.

## Rank certificates

The file [levels.json](levels.json) contains 321 pairs of nonnegative integer counts, one for each ensemble size n from 1 to 321 in order. The pair gives the counts of excited cells of energies 1 and φ at the last included energy. The pair sum must be at most n. The checker counts all states below it and verifies that the shell contains rank 2^n. The shell may be partially filled.

Use `python3 -B generate.py alternative.json` for a fresh candidate list and `python3 -B verify.py alternative.json` to verify it. The generator sorts floating-point energies. The checker compares algebraic energies exactly, independently of the generator. No large-size approximation enters the finite sign tests.

[Audit](audit.md) and [development notes](log.md) describe the checks and remaining assumptions.
