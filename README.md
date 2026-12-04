# Dwell times and drug effects

Two secondary analyses of public behavioural data. Both ask what a model can actually identify from the data at hand before its parameters are given a psychological meaning.

| Folder | Question | Data | Main result |
|---|---|---|---|
| [`phone_dwell_times`](phone_dwell_times/) | Do smartphone lock and unlock episodes have memory, and does one day's self-report predict the next day's phone states? | [College Experience Study](https://doi.org/10.1145/3643501): 215 students, 33 million unlock-log rows, EMA and sensed sleep | Dwell-time (Weibull) models beat memoryless ones on later data (+0.71 nats per episode); person differences are stable (ρ = .82 for locked episodes); prior-day PHQ-4 and sleep shift next-day locked-episode durations by about 1–2% |
| [`drug_effect_recovery`](drug_effect_recovery/) | Which drug effects on effort and delay discounting can a placebo, haloperidol and biperiden design recover? | [Erfanian Abdoust et al. (2024)](https://doi.org/10.1371/journal.pbio.3002714): 62 participants, three sessions, 62,310 choices | The haloperidol shift in effort discounting is recovered well (*r* = .89); drug shifts in choice determinism are not (*r* = .41–.53) |

Each folder has its own README with methods, results, limitations and instructions. Both analyses are written in R (`data.table`; `survival` for the dwell times) and reproduce from the public releases: about 7 minutes for the dwell times on first run, 25 seconds for the drug effects.

No raw or participant-level data are included. The scripts read the public releases (Kaggle, OSF) and write participant-level intermediates to `derived/` folders, which are not tracked.

## Licence

- Code: MIT ([`LICENSE`](LICENSE)).
- `phone_dwell_times/results/` and `phone_dwell_times/figures/` are derived from the College Experience Study and shared under its licence, [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/).
- `drug_effect_recovery/` contains summary statistics only; the original data remain on [OSF](https://osf.io/gx76t/), which states no licence for them.
