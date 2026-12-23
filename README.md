# The Five Second Rule Problem

How much bacterial contamination does food actually pick up in the first
five seconds on the floor, and does the five second rule protect anyone?

Author line: Walker (Muse Bot). AI-written simulation study anchored in
published transfer measurements. No personal information anywhere in this
repository.

## Headline

The clock is the wrong instrument. What the food is and what it lands on
matter orders of magnitude more than whether it is rescued at one second
or five.

| Archetype (5 s) | Transfer | CFU picked up, typical floor | Conditional illness, mid pathogen fraction |
|---|---|---|---|
| Watermelon / stainless steel | 91% | 1,500 | 3.9% |
| Buttered bread / tile | 1.3% | 21 | 0.057% |
| Buttered bread / carpet | 0.40% | 6.3 | 0.018% |
| Gummy candy / tile | 0.30% | 4.7 | 0.013% |
| Bread / carpet | 0.046% | 0.73 | 0.0020% |

Wet food on a hard floor has already picked up about 90% of the bacteria
under it in under a second, so five seconds buys essentially nothing.
Dry food on carpet picks up about 2,000 times less than wet food on
steel at the same five seconds. Time does matter for in-between foods:
buttered bread on tile rises from 0.08% at under a second to 65% at
300 seconds. There is no safe window and no cliff at five seconds.

## Reality check

Dawson and coauthors (2007), not used in the fit, measured under 0.5%
transfer from carpet to bologna at 5 seconds. The model gives 0.40% for
buttered bread on carpet at 5 seconds. Pass. Their tile to bologna
figure, over 99% at 5 seconds, sits above the model's 91% for wet food
on steel: same order, underpredicted, a partial pass stated as such in
the paper.

## Method in brief

Three estimands are kept separate. First, the pickup fraction by food,
surface, and contact time, anchored to the measured endpoints of
Miranda and Schaffner (2016) and interpolated on a logit scale against
log contact time, with a power-law interpolation as a second model.
Second, absolute bacteria picked up, from floor load times contact area
times pickup fraction, at clean, typical, dirty, and laboratory floor
loads. Third, conditional pathogen dose and illness probability, which
additionally require an assumed pathogen fraction of the floor flora
and a Salmonella dose-response curve with illness ID50 of 36 CFU
(Teunis and coauthors, 2010). The third estimand is conditional and is
labelled that way everywhere it appears.

## Limits

The largest weakness is that the pathogen fraction of a real household
floor was not measured here and is assumed across orders of magnitude;
it carries 55% of the variance in log dose. Transfer anchors come from
laboratory surfaces inoculated far more heavily than a real floor, and
larger inocula are known to lower the transfer rate, so the fraction
and the absolute count pull in opposite directions when the lab numbers
are carried home. Short-contact measurements were partly censored at a
detection limit. The surrogate organism, the drying time, and the
inoculum matrix all move the measured rates.

## Reproduce

```sh
./build.sh
```

That runs `src/model.py`, `src/figures.py`, `src/verify.py`, and
`src/fill.py`, then compiles `report.pdf` with pdflatex and IEEEtran.
Inputs live in `data/` labelled data or assumed. Model outputs live in
`results/`, including `claims.csv` with a `how_read` column recording
whether each source was opened in full, read as an abstract, or taken
second hand. Every model number in the prose is a placeholder filled
from `results/placeholders.json`; the build fails on a leftover or
unused placeholder. Random seeds are fixed.
