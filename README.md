# SEEM3410 Team Project — Shaw College Downhill Shuttle Simulation

Discrete-event simulation (Python + `simpy`) of the Shaw College downhill
campus shuttle stop at CUHK during the morning class-change peak, calibrated
to one field session on Monday 30 November 2026, 10:50–11:31
(71 students, 12 departures).

Team: Ho Chun Hei (1155233902), Li Cheung Kong (1155234803), He Stephen (1155234644)

---

## 1. Requirements

* Python 3.9 or newer
* `simpy` 4.x — the only package needed to run the simulation
* `matplotlib` — only needed to regenerate the figures
* `numpy` — only needed by the figure script

```
python -m pip install simpy matplotlib
```

## 2. Files

```
shaw_shuttle_sim.py        the model, the scenarios and all reported metrics
make_figures.py            rebuilds the three report figures (PNG, 300 dpi)
README.md                  this file
data/observed_arrivals.csv students counted per clock minute (:50 - :31)
data/observed_departures.csv  every recorded departure with stop, direction
                              and students left behind
results/                   outputs of the reference run (see section 5)
report_assets/             the three figures used in the report
```

`data/observed_departures.csv` has a `source` column: `observed` = counted in
the field, `inferred` = added from the operator's timetable because the
observation window ended at :31 (the Line 3 run from the :20 departure reaches
the downhill stop around :34).  Only `observed` rows are used for validation.

## 3. Run it

```
python shaw_shuttle_sim.py                      # all scenarios, 30 replications
python shaw_shuttle_sim.py --scenario base      # baseline detail only
python shaw_shuttle_sim.py --reps 60            # tighter confidence intervals
python shaw_shuttle_sim.py --data assumed       # the proposal's assumptions only
python shaw_shuttle_sim.py --sweep              # Line 7 departure-time sweep
python shaw_shuttle_sim.py --sensitivity        # demand / running-time sweeps
python shaw_shuttle_sim.py --csv results        # write the CSV outputs
python make_figures.py                          # regenerate the three figures
```

Without `--data`, the script uses the observed data whenever
`data/observed_arrivals.csv` exists.

## 4. Seeds and configuration

* `DEFAULT_SEED = 20261116`; replication *r* uses seed `20261116 + r`.
* 30 replications per scenario (95% confidence intervals, Student-t).
* Common random numbers: every student draws destination, patience, boarding
  time and travel times from a stream keyed by student id, so the same student
  appears in every scenario; bus jitter and residual capacity are keyed by
  (line, run index).  Scenario differences are therefore paired.
* Parameters live at the top of `shaw_shuttle_sim.py`:
  `ARRIVAL_BLOCKS` (λ), `BUS_CAPACITY` / `DWELL_MIN` / `BOARDING_MEAN_MIN` (μ),
  `TRAVEL_SPECS`, `RESIDUAL`, `SCHEDULE`, `Discipline`.

## 5. Expected output (reference run)

`python shaw_shuttle_sim.py --reps 30 --csv results` reproduces
`results/observed_run.txt`; the key numbers are:

| metric | value |
| :--- | ---: |
| arrivals per morning | 72.0 (71 expected) |
| average wait | 2.98 ± 0.17 min |
| average total time | 12.10 ± 0.21 min |
| P(late for the :30 class) | 41.4% ± 2.1% |
| P(late) Admin / NA-UC / YIA | 37.8% / 40.1% / 45.2% |
| students left behind, downhill departures | 7.6 (observed: 8) |

Scenario results (paired differences from the baseline) are printed in the
`SCENARIO COMPARISON` table.  Re-timing both uphill Line 3 runs to :12 and :21
on the downhill stop gives **35.5%** and a mean wait of **2.27 min**; the
single `L3 :29 -> :20` conversion gives 38.5% and 2.69 min.

`python shaw_shuttle_sim.py --sensitivity` reproduces the two one-at-a-time
sensitivity analyses in section 6 of the report: scaling demand by ×0.8 and
×1.6 moves P(late) from 39.6% to 40.0% for the baseline and from 33.7% to
34.5% with the recommended policy, and stretching the slow lines (Lines 4 and
7) from 6.5 to 11 min to Admin moves it from 40.5% to 42.3% (35.1% to 35.7%
with the policy).  The policy keeps a 5-6 point advantage in every cell.

## 6. Model in one paragraph

Students arrive as a non-homogeneous Poisson process with a 1-minute
piecewise-constant rate taken directly from the counts.  Each bus pulls in,
boards one student at a time (each boarding takes an Exponential service time
and one seat) and leaves when full or at its scheduled departure.  Shaw has
two stops: the downhill stop, where buses head for NA/UC and the Administration
Building, and the uphill stop, which serves the upper colleges only and
therefore carries none of the studied passengers.  A student is late if
arrival at the alighting stop plus the walk to the classroom is after :30.

## 7. Known limitations

* One morning of data (71 students); the arrival profile is representative of
  a normal teaching day, not of exam week.
* Travel times, residual bus capacity, walking times (except the YIA walk,
  which is known to be at least 3.5 min) and the destination mix are
  **assumptions** (the field record does not contain them).  The report flags
  them; the tardiness estimate is insensitive to the travel time
  (6.5-11 min changes P(late) from 40.5% to 42.3%) but sensitive to when
  students arrive (±3 min changes it by about 13 pp).
* Uphill departures are modelled as pass-throughs; transfers from Line 8 are
  timed against the expected Administration Building arrival of the next
  direct run.
