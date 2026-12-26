# Verification supplement

This material accompanies *Minimum dissipation for a reversible binary signal. A strict gap between exact and approximate realization*. It is separate from the self-contained TeX source.

Unpack the archive and run the following command in its directory with Python 3.9 or later. No packages, network connection or external files are used.

```
python3 -I -S -B verify.py --self-test
```

A successful run prints nine PASS lines, including the final rejection of all seven negative controls. Do not run Python with optimization enabled. The optional self-test modifies copies in memory only.

## Data and interpretation

- `target82.json` contains the fixed input for N = 2 and xi = 10^(-80). Strings encode exact fractions. The time scale gamma equals xi/16. One colour has a marker followed by 40 ordinary states. Append the second colour in the same order.
- The killed matrix S is the direct sum of -1/16 and -I + gamma A. The cross-colour matrix before normalization is X J Y. J pairs the marker with port 0 and port + with port -. The data are not rounded entries of a normalized generator. Appendix D and equation (9) give the normalization.
- `verify.py` checks support and exit rates, a rank-four Perron interval, an annihilating polynomial of degree 14 and all 126 initial values needed for the matrix transfer. It also checks scalar inequalities for the lower and upper bounds, the sign from six windows, and the two numerical parameter choices. Assertions use integers and exact fractions. Exponential intervals use a Taylor sum and a geometric remainder.
- The seven rejection tests perturb the clock, pairing, endpoint support, reciprocal graph, transfer, Perron trial column and third root of the observable polynomial. The last perturbation tests a sufficient sign condition.

The analytic arguments in Sections 2 through 8 and the appendices apply to competitors of arbitrary finite size. This script does not enumerate those competitors, verify the proof formally or determine the exact values of either infimum. Its scope is limited to the auxiliary identities and inequalities described above.

## Contributions

Zhonghan Wang led the research and set its goals and verification criteria. He has checked and understood the arguments and results and takes responsibility for the paper. OpenAI Codex assisted with derivations, checked estimates and references, wrote the verification code and drafted most of the text in both languages.

Gemini Neon separately reviewed the mathematics of the English manuscript. A local Qwen3.5-4B model was used to challenge two short arguments. These checks do not constitute formal verification or peer review.

The data file is licensed under CC BY 4.0. The program is licensed under Apache 2.0.
