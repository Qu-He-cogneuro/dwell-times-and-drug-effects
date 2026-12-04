# Which drug effects on effort and delay discounting can the design recover?

[Erfanian Abdoust et al. (2024)](https://doi.org/10.1371/journal.pbio.3002714) gave 62 healthy participants placebo, haloperidol (a dopamine D2 receptor antagonist) and biperiden (a muscarinic M1 receptor antagonist) in three sessions. In each session they chose between a smaller-sooner and a larger-later reward (delay discounting) and between an easier and a harder grip-force option for less or more money (effort discounting). The authors report that haloperidol decreased and biperiden increased the willingness to exert effort, and that haloperidol reduced delay discounting. Their data are public on [OSF](https://osf.io/gx76t/).

This analysis asks a narrower question. Before a drug effect is read as a change in one parameter of a choice model, for example the discount rate *k* rather than the inverse temperature *β* that sets how deterministic choices are, the design has to be able to recover that change. Here I check which changes it can recover, using each participant's actual trial sequence.

- **Recovered well:** the discount rate under placebo in both tasks (*r* = .96 delay, .94 effort) and the haloperidol-induced change in effort discounting (*r* = .89; 10th–90th percentile over replicates .84–.91).
- **Recovered poorly to moderately:** changes in *β* under either drug (*r* = .41–.42 delay, .52–.53 effort), drug-induced changes in delay discounting (*r* = .57–.64) and the biperiden-induced change in effort discounting (*r* = .77). A drug-induced change in choice determinism is hard to separate from sampling error in this design, so a drug effect on choices cannot be attributed to valuation alone without further constraints.
- **The drugs change choices.** Parameters fitted to each drug session predict that session's held-out trials better than parameters carried over from placebo (effort, haloperidol: log loss 0.80 → 0.38).

![Recovery of discount rates, inverse temperatures and drug-induced shifts](figures/recovery.png)

*Correlation between true and recovered values across the 62 participants: median (point) and 10th–90th percentile (line) over 20 simulated replicates. Dotted lines at .5 and .8.*

## What the code does

`recover_drug_effects.R`:

1. **Design audit** ([`results/design_audit.csv`](results/design_audit.csv)). 39,060 delay choices (210 per participant and session) and 23,250 effort choices (125 per participant and session), each with a choice reaction time. Apart from sex, the trial files contain no participant measures (no questionnaires), and the effort file has no time stamp for when the participant started to act after choosing.
2. **Choice models.** Delay: hyperbolic value *A* / (1 + *kD*), fitted on log *k*. Effort: parabolic value *A* − *kE*² ([Hartmann et al., 2013](https://doi.org/10.1016/j.beproc.2013.09.014)). The probability of choosing the larger or harder option is logistic in *β* × the value difference. Maximum likelihood with bounded L-BFGS-B, separately for each participant and session.
3. **Held-out prediction** ([`results/held_out_prediction.csv`](results/held_out_prediction.csv)). Each participant's sessions are fitted on odd trials and scored on even trials, once with the placebo parameters carried over to the drug sessions and once with session-specific parameters.
4. **Recovery** ([`results/recovery_summary.csv`](results/recovery_summary.csv), [`results/recovery_replicates.csv`](results/recovery_replicates.csv)). In each of 20 replicates, every participant receives placebo parameters (delay: log *k* ~ N(−4.5, 0.7²); effort: log *k* ~ N(log 0.10, 0.35²); log *β* ~ N(log 0.55, 0.35²)) and drug shifts (on log *k*: haloperidol ~ N(0.20, 0.25²), biperiden ~ N(−0.15, 0.25²); on log *β*: haloperidol ~ N(−0.08, 0.18²), biperiden ~ N(0.08, 0.18²)). Choices are simulated on the participant's real offers in each session, the model is refitted per session, and true and recovered values (and drug-minus-placebo differences) are correlated across participants. Ratings: good (median *r* ≥ .80), moderate (.50–.80), poor (< .50). The script also reports whether the estimation errors of *k* and *β* go together (median correlation between −.05 and .19).

### Held-out prediction

| Task | Session | Log loss, placebo parameters | Log loss, session parameters | Accuracy, session parameters |
|---|---|---|---|---|
| Effort | Haloperidol | 0.797 | **0.379** | 84.9% |
| Effort | Biperiden | 0.428 | **0.291** | 88.7% |
| Delay | Haloperidol | 0.469 | **0.351** | 85.9% |
| Delay | Biperiden | 0.362 | **0.323** | 86.4% |

Under placebo both models are the same (log loss 0.304 effort, 0.298 delay).

## Limitations

- The test is deliberately favourable: the model that generates the choices is the one that is fitted, and each session is fitted on its own. Recovery here is necessary, not sufficient, for a parameter-specific claim.
- The simulated parameter distributions are assumptions, not estimates from the data. Larger true drug effects would be easier to recover.
- The data contain choices and choice times, not the onset or vigour of the subsequent action, so they say nothing about how quickly people start to act.

## Run

R (tested with 4.2) with `data.table`.

```sh
cd drug_effect_recovery
./get_data.sh                  # downloads the four OSF data files and checks their SHA-256 sums
Rscript recover_drug_effects.R # about 25 s
```

`OSF_DATA_DIR` points the script to another copy of the files. Trial- and participant-level tables go to `derived/`, which is not tracked.

## Data

The OSF project states no licence, so this folder contains no data and no participant-level results, only summary statistics. Please cite the original study:

Erfanian Abdoust, M., Froböse, M. I., Schnitzler, A., Schreivogel, E., & Jocham, G. (2024). Dopamine and acetylcholine have distinct roles in delay- and effort-based decision-making in humans. *PLOS Biology*, 22(7), e3002714. https://doi.org/10.1371/journal.pbio.3002714
