# Do smartphone lock and unlock episodes have memory?

The [College Experience Study](https://doi.org/10.1145/3643501) (CES; Nepal et al., 2024) followed more than 200 Dartmouth undergraduates through college with a phone-sensing app and short self-report surveys (EMA). Its public release includes each participant's raw lock/unlock log. This analysis treats the log as a two-state process, locked and unlocked, and asks:

1. Is the chance of switching constant (a memoryless, exponential process), or does it depend on how long the current state has lasted?
2. Are differences between people in episode duration stable over time?
3. Does a person's self-report or sleep on one day predict their locked-episode durations on the next day?

- **Dwell times have memory.** Fitted on each person's first 70% of episodes and scored on the remaining 30%, a Weibull duration model beats state-specific exponential models by 0.71 nats per episode. In both states the hazard of switching falls with time already spent in the state (Weibull shape 0.45 locked, 0.53 unlocked): the longer the phone has stayed locked or unlocked, the less likely it is to switch in the next moment. The Weibull model fits locked episodes closely but still underestimates how many unlocked episodes last longer than about 10 minutes. The previous episode's duration and the time of day add almost nothing (0.0003 nats); person-specific effects add 0.005.
- **Person differences persist.** Across 213 participants, the median locked-episode duration in the early and the late period correlates at Spearman ρ = .82 (unlocked episodes: .52).
- **Next-day associations are small.** Within persons, a PHQ-4 score one point above the person's own mean goes with about 1.3% shorter median locked episodes on the next day, and one hour more sleep with about 1.8% longer ones (both p < .001). Stress shows no association.

![Survival of locked and unlocked episodes in the late period, with exponential and Weibull fits from the early period](figures/dwell_time_survival.png)

*Share of late-period episodes still in their state after a given time (log–log axes), with the exponential and Weibull models fitted on the early period. A memoryless process would follow the dashed curve.*

## What the code does

`analyze_phone_dwell_times.R`:

1. **Episodes.** For each of the 215 unlock logs, repeated readings of the same state are collapsed, so an episode runs from one state change to the next. Gaps longer than six hours count as unobserved, not as long locked episodes. Up to 5,000 evenly spaced episodes per person enter the models; daily summaries use every valid episode. Each person's episodes are split in time into an early (first 70%) and a late period. Totals: [`results/ingestion_totals.csv`](results/ingestion_totals.csv).
2. **Duration models** ([`results/duration_model_comparison.csv`](results/duration_model_comparison.csv), [`results/duration_shape_by_state.csv`](results/duration_shape_by_state.csv)). On 250,000 evenly spaced episodes, models are fitted on the early period and scored by their mean log likelihood (log score) on the late period.
3. **Stability** ([`results/person_stability.csv`](results/person_stability.csv)). Median log duration per person, state and period, for people with at least 100 sampled episodes in both periods.
4. **Lagged day-level predictors** ([`results/lagged_day_level_predictors.csv`](results/lagged_day_level_predictors.csv)). Self-report (PHQ-4, stress, Photographic Affect Meter) and sensed sleep on day *d* predict log(1 + median locked-episode duration) on day *d* + 1; same-day pairs are never used. Predictors are centred on each person's own mean, the models include person and weekday fixed effects, and only next days with at least six observed hours enter.
5. **Release components** ([`results/release_components.csv`](results/release_components.csv)): what each part of the release measures.

### Duration models (late period, 74,999 episodes)

| Model | Parameters | Mean log score | Gain over exponential |
|---|---|---|---|
| Exponential, one rate per state | 2 | −7.219 | – |
| Weibull, by state | 3 | −6.510 | 0.709 |
| + previous episode duration and time of day, by state | 9 | −6.510 | 0.709 |
| + person effects | 223 | −6.505 | 0.714 |

### Next-day locked-episode duration

| Predictor on day *d* (within person) | Person-days | Participants | Next-day median locked duration | p |
|---|---|---|---|---|
| PHQ-4 (0–12), per point | 31,954 | 212 | −1.3% | 5 × 10⁻⁷ |
| Sleep, per hour | 197,968 | 214 | +1.8% | 1 × 10⁻⁶⁹ |
| Stress (1–5), per point | 31,954 | 212 | −0.5% | .31 |
| Photographic Affect Meter (1–16), per point | 31,763 | 212 | 0.0% | .90 |

The Photographic Affect Meter is entered as its picture number (1–16), which mixes valence and arousal, so its null result says little.

## Limitations

- A locked phone is not inactivity, low drive or a delayed start: the phone may be in a pocket during a walk or on the desk during work. The analysis describes phone states, not behaviour behind them.
- The next-day associations are exploratory and not causal. The four predictors were not corrected for multiple testing (PHQ-4 and sleep would survive a Bonferroni correction).
- Time stamps are used in UTC. Time of day enters only as a daily cycle (sine and cosine), so a fixed time-zone offset does not matter, but daylight-saving changes add some noise.

## Run

R (tested with 4.2) with `data.table` and `survival`.

1. Download the [CES release from Kaggle](https://www.kaggle.com/datasets/subigyanepal/college-experience-dataset) (free account; about 2.8 GB) and unzip it so that `data/kaggle_release/Raw Sensing/unlock/` holds the unlock logs:
   ```sh
   cd phone_dwell_times
   unzip college-experience-dataset.zip -d data/kaggle_release
   ```
   `CES_DATA_DIR` points the script to another copy.
2. `Rscript analyze_phone_dwell_times.R`. The first run reads about 33 million log rows; later runs reuse the episode tables cached in `derived/`, which is not tracked and holds participant-level data.

## Data and licence

The CES release is licensed [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). The tables in `results/` and the figure are derived from it and are shared under the same licence; the code is MIT-licensed (see the repository root). No raw or participant-level data are included. Please cite the original study:

Nepal, S., Liu, W., Pillai, A., Wang, W., Vojdanovski, V., Huckins, J. F., Rogers, C., Meyer, M. L., & Campbell, A. T. (2024). Capturing the college experience: A four-year mobile sensing study of mental health, resilience and behavior of college students during the pandemic. *Proceedings of the ACM on Interactive, Mobile, Wearable and Ubiquitous Technologies*, 8(1), Article 38. https://doi.org/10.1145/3643501
