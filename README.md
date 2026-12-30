# The dispersive order does not imply the expectile dispersive order

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

A. Eberl and B. Klar asked whether one way to say "Y is more spread out than X" implies another one [1]. The note in
this repository, [paper.tex](paper.tex), shows that it does not, and says how much of it is true.

The paper is on Hexagon: [hexagon:2612.11706](https://hexagonmath.org/2612.11706).

## Balance points

Take a lottery with ten tickets: one with the number -1, eight with 0 and one with 4. Imagine the tickets as weights on
a ruler. The mean is the point where the ruler is in balance. Now let the pull from below count more than the pull from
above, say five times as much. Then the balance point moves down. Statisticians call such a point an expectile. If the
pull from below counts (1-u)/u times, it is the expectile at the level u, so the factor 5 belongs to u = 1/6 and the
factor 4 to u = 1/5.

## The question and the answer

Replace the ticket with 4 by a ticket with 5. The second lottery is more spread out: between any two tickets the distance
stays the same or grows. Does the distance between two balance points also grow?

| The pull from below counts | Balance point, first lottery | Balance point, second lottery |
| --- | --- | --- |
| 5 times | -1/14 | 0 |
| 4 times | 0 | 1/37 |
| Distance of the two points | 1/14 | 1/37 |

It does not. The two points of the second lottery are closer together, although the lottery is more spread out. The
numbers are easy to check: at 0 the ticket with 4 pulls with weight 4 from above, and the ticket with -1 pulls with weight
1 from below, which counts four times.

The note has three results.

- The distance between two expectiles always grows with the spread if their levels are on different sides of 1/2 (or one
  of them is 1/2). Eberl and Klar proved this. For every other pair of levels there are examples as above, and also examples
  in which the values fill an interval.
- The loss has a limit. For two levels u < v below 1/2 the distance for Y is at least v/(1-v) times the distance for X. This
  factor cannot be improved.
- If one of the two quantities has a log-concave density (for example a normal, uniform or exponential distribution), then
  the distance grows for all pairs of levels.

## The idea

A value below the balance point counts more than a value above it. When the balance point passes a value that many tickets
have, all of them change sides, and the total weight jumps up. After that the balance point moves more slowly. In the second
lottery this happens earlier.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes about twenty seconds. The last line has to be
CONFIRMED. The program calculates with fractions, so there are no rounding errors. It checks the lottery, an example in
which the values fill an interval, the formulas behind the best factor, and the first two results on 15000 random pairs.

    python3 second_check.py

This takes about ten seconds. It shares no code with the first program, works with another description of the
distributions, and tests all three results on random examples.

The programs only cover examples. That the statements hold in general rests on the proofs, which do not use them.

## Earlier work

- A. Eberl and B. Klar [1] introduced the expectile dispersive order and its weak version, proved that the weak version
  follows from the dispersive order, and asked the question about the strong one.
- F. Bellini [2] had proved one half of the result on the weak version.
- K.-Y. Zeng, W.-W. Zhuang and T.-Z. Hu [3] also compare differences of expectiles and arrive at the dilation order, which is the
  same as the weak version.

How the work was made is stated in the Acknowledgments of the note.

1. A. Eberl and B. Klar, [Stochastic orders and measures of skewness and dispersion based on
   expectiles](https://arxiv.org/abs/2108.06138), *Statistical Papers* 64 (2023), 509-527.
2. F. Bellini, [Isotonicity properties of generalized quantiles](https://doi.org/10.1016/j.spl.2012.07.003),
   *Statistics and Probability Letters* 82 (2012), 2017-2024.
3. K.-Y. Zeng, W.-W. Zhuang and T.-Z. Hu, [Dispersive orderings induced by differences of inter risk
   measures](https://doi.org/10.1017/jpr.2022.49), *Journal of Applied Probability* 60 (2023), 358-365.

The note has the full list of references.

## License and citation

Programs: MIT License. Note and text: CC BY 4.0. See [LICENSE](LICENSE) and [LICENSE-TEXT.md](LICENSE-TEXT.md). To cite
this work, use [CITATION.cff](CITATION.cff) or the "Cite this repository" button on GitHub.
