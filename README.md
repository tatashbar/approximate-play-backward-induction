# How far can approximate play depart from backward induction?

Tohid Atashbar. Version 1.0, 16 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25263879 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25263880

## What this is

A paper (`paper/approximate_play_backward_induction.pdf`, with its LaTeX source), the program that checks its
constructions and its combinatorial step in exact rational arithmetic (`code/`), and the program's saved outputs
(`results/`).

## Summary

In a finite game of perfect information in which every mover prefers the backward-induction action by at least a
margin D, a profile of behavioral strategies that is approximately subgame perfect (regret at most eps against all
unilateral continuation strategies, in every subgame) can still leave the backward-induction path. The paper asks
how likely this can be, as a function of eps, D, the depth T and the number n of players. Write x = eps/D.

- **Enough players.** With at least as many players as decisions, the largest probability of leaving the
  backward-induction path is given exactly by a scalar recursion. It reaches one at a depth of order 1/eps, and
  eps times the first such depth tends to D - log(1+D).
- **Fixed number of players.** The probability is at most the smaller root of a quadratic, whatever the depth.
- **Joint expansion.** For fixed n and D, uniformly in the depth, the largest probability is
  min(n,T) x + kappa x^2 + O(x^3), with an explicit coefficient kappa. Depth beyond n raises kappa exactly when
  D < 1/2 and n >= 2, and kappa stops growing at depth 2n-1. The upper bound is proved by a regret decomposition
  and a count of positions in exit subgames; a matching family of games gives the lower bound.
- **Other criteria.** The largest loss of one player's expected payoff is min(T, n-1+D) x + O(x^2). For a single
  player the largest probability is min(1, x) under the full test and min(1, Tx) under the one-shot test. With
  public chance moves the two nonasymptotic bounds still hold.
- **Exact characterization.** For all parameters the largest probability is the maximum of a recursion over
  compact sets of payoff tuples.

Limits. The games are finite, with perfect information, binary actions, payoffs in [0,1] and a uniform margin at
every decision node; strategies are behavioral with independent randomizations. The joint expansion is a statement
for small x with constants that depend on n and D and are not computed, and it is proved only for games without
chance moves. No closed formula is given for 1 < n < T and eps not small; the set recursion is exact but not
implemented. The program checks the constructed games, the depth recursion and the combinatorial lemma of the
upper bound for small cases; it does not search over all games, so the upper bound of the joint expansion rests on
its proof. The paper has a section on its limits, and its last section lists which statements are proved, which
are checked by exact computation and which are only computed.

## How to run

Python 3.10 or later, standard library only. From the folder `code/`:

    python approximate_play_checks.py

The program takes about three minutes. It stops with an assertion error if a checked statement fails (do not use
`python -O`). It writes its printed log to `results/approximate_play_checks.txt` and the two tables of the paper to
`results/table_coefficients.tex` and `results/table_depth.tex`. To rebuild the paper: `pdflatex
approximate_play_backward_induction.tex`, three times, in `paper/`; the paper reads its two tables from `results/`,
and the reference list is written out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI)
and Claude Fable 5.2 (Anthropic), under the author's direction and step-by-step guidance; see the section of that
name in the paper. The author has read the statements of the results and followed the overall structure of the
proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI
system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is
responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Program: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *How far can approximate play depart from backward induction?* Version 1.0, 16 December 2026. https://doi.org/10.5281/zenodo.25263879 (all versions); https://github.com/tatashbar/approximate-play-backward-induction.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
