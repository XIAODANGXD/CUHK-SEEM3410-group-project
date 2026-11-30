#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
shaw_shuttle_sim.py
===================
Discrete-event simulation (simpy) of the Shaw College downhill campus shuttle
stop at CUHK during the morning class-change peak.

SEEM3410 System Modeling and Simulation, 2026-27 Term 1
Team: Ho Chun Hei, Li Cheung Kong, He Stephen

-------------------------------------------------------------------------------
WHAT IS MODELED
-------------------------------------------------------------------------------
One bus stop (Shaw College), one queue area, four downhill lines (3, 4, 7, 8)
plus an optional express variant (7X) used only by policy scenarios.

* Students arrive as a NON-HOMOGENEOUS POISSON PROCESS (NHPP) with
  piecewise-constant rates, drawn block by block (`ARRIVAL_BLOCKS`).
* Each student draws a destination (Admin / NA-UC / YIA) and a "patience type"
  (boards the first bus vs. holds out for a preferred line) and a personal
  boarding time.
* Buses follow a timetable.  Lines 3/4/8 come from uphill and arrive with a
  random RESIDUAL capacity; Line 7 starts at Shaw empty with full capacity.
  Timetable deviation is Triangular for through lines and ~zero for Line 7.
* Shaw has TWO stops on the loop: 逸夫書院（下行）, where buses head for NA/UC
  and the Administration Building, and 逸夫書院（上行）, where buses head for
  the upper colleges (敬文, 39區, 伍宜孫).  All three studied destinations are
  reached from the DOWNHILL stop, so uphill departures carry none of our
  passengers and are pass-throughs in the model.
* A bus occupies the berth, boards students one at a time (each boarding
  consumes one seat and a random amount of time), and departs when it is FULL
  or when its scheduled departure time is reached.
* YIA students may only ride Line 8 by transferring at the Administration
  Building to a later Line 3/4/7 run; everyone else rides direct.
* A student is TARDY if (arrival at the alighting stop + walking time to the
  classroom) is later than the :30 class start.

-------------------------------------------------------------------------------
EVENT SEQUENCE (one replication)
-------------------------------------------------------------------------------
 1. The clock starts at :-3 and the NHPP arrival process begins; every
    student is created up front with all of their random attributes, so the
    same student appears in every scenario (common random numbers).
 2. Each scheduled run has its own process.  It wakes at
    pull_in = scheduled + deviation - dwell, requests the single berth, and
    starts boarding when it gets it.
 3. Boarding loop while seats remain and the dwell window is open:
      a. take the earliest-waiting student who is able AND willing to ride
         this line (destination served direct, or a transfer is accepted);
      b. remove them from the queue, hold the bus for their personal boarding
         time, consume one seat;
      c. if nobody can board, sleep until the next arrival or until the
         departure deadline, whichever comes first.
 4. The bus leaves when it is full or when the window closes
    (timetable time, or later if it was held up by the previous bus).
 5. On departure each rider's destination arrival is computed (direct ride,
    or Admin transfer for YIA on Line 8), and the tardiness flag is set.
 6. At :45 the run stops.  Anyone still queued is reported as unserved
    (censored) and excluded from the wait/tardiness averages.

-------------------------------------------------------------------------------
OUTPUT
-------------------------------------------------------------------------------
  * KPI table with 95% confidence intervals over replications: mean / median /
    p90 wait, mean total time, P(tardy) overall and per destination.
  * 5-minute interval table: arrivals, time-average and peak queue length,
    berth busy rate, seat load and mean wait of the students boarding.
  * Departure log: actual departure time, free seats, boarded, load, students
    left behind and how many of the riders end up late.
  * Scenario comparison with paired differences, plus an optional sweep of the
    Line 7 departure time (`--sweep`) and a CSV export (`--csv DIR`).

-------------------------------------------------------------------------------
HOW THE ARRIVAL RATE (lambda) AND THE SERVICE RATE (mu) ARE DEFINED
-------------------------------------------------------------------------------
lambda(t)  : expected student arrivals per MINUTE at the Shaw stop, in the
             block structure of `ARRIVAL_BLOCKS` = (start, end, rate).  Inside
             a block inter-arrival times are Exponential(rate), so the number
             of arrivals in a block of length L is Poisson(rate * L) and the
             blocks are independent.  Change a rate to re-scale demand; add a
             block to add another step of the morning rush.  The model clock is
             "minutes after the hour" (0.0 = :00, 30.0 = :30 class start).

mu         : the service capacity of the stop is defined at two levels, which
             is what makes the "bus" a batch server:

             mu_board = 1 / BOARDING_MEAN_MIN   (students served per minute by
                        one boarding stream; 0.02 min -> 50 students/min).
                        Each individual boarding time is Exponential(mu_board).

             mu_bus   = min(BUS_CAPACITY, mu_board * DWELL_MIN)  students per
                        departure, i.e. the bus can only load as many as fit
                        and as many as can walk through the door during the
                        dwell window.  With capacity 65, dwell 2.0 min and
                        mu_board = 50/min, a departure can load 65 students,
                        so it is capacity-bound, not time-bound.

             The through lines are NOT empty when they arrive, so their
             effective service rate is a random variable:
             mu_bus_effective = residual_capacity (Uniform on the range given
             in `RESIDUAL`).  Line 7 has residual = BUS_CAPACITY.

             Utilisation in a window [a, b) is therefore approximately
             rho = lambda_bar * (b - a) / sum(mu_bus over departures in [a, b)).

-------------------------------------------------------------------------------
HOW TO RUN
-------------------------------------------------------------------------------
    python shaw_shuttle_sim.py                 # observed data if data/ exists
    python shaw_shuttle_sim.py --data assumed  # the proposal's assumptions only
    python shaw_shuttle_sim.py --reps 60       # more replications (tighter CI)
    python shaw_shuttle_sim.py --scenario base # one scenario, full detail
    python shaw_shuttle_sim.py --sweep         # Line 7 departure-time sweep
    python shaw_shuttle_sim.py --sensitivity   # demand / running-time sweeps
    python shaw_shuttle_sim.py --csv results   # also write CSV for the report

Requires: Python >= 3.9 and `pip install simpy` (only third-party package).

The observed baseline reads `data/observed_arrivals.csv` (students counted per
minute) and `data/observed_departures.csv` (departure, line, direction,
students left behind).  Each observed minute becomes one Poisson block, so the
simulation reproduces the measured profile instead of a fitted curve.  The
departure log is printed next to the field record as a validation table.

-------------------------------------------------------------------------------
WHERE TO CHANGE THINGS (all in the "PARAMETERS" section below)
-------------------------------------------------------------------------------
    ARRIVAL_BLOCKS      lambda(t): demand level and shape of the rush
    DEST_WEIGHTS        share of Admin / NA-UC / YIA demand
    BUS_CAPACITY, RESIDUAL, DWELL_MIN, BOARDING_MEAN_MIN   mu and batch size
    TRAVEL_SPECS        route travel times (median min, coefficient of variation)
    SCHEDULE            the timetable (minutes after the hour) -- THIS is the
                        lever for "shift the Line 7 departure earlier"
    Discipline          queueing rule, willingness to board a slow bus,
                        preferred lines per destination, transfer acceptance
    SCENARIOS           the A/B experiments (see the registry near the bottom)

The most common change, shifting the :17 Line 7 run, is a one-liner:

    cfg.schedule["L7"] = [0.0, 12.0]      # was [0.0, 17.0]

or, keeping the same bus and only moving the late run:

    shift_run(cfg, "L7", at=17.0, delta=-5.0)

Both are shown in `scenario_line7_early()` below; `--sweep` runs the whole
family of offsets automatically.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import random
import statistics
import sys
from collections import deque
from dataclasses import dataclass, field
from typing import Callable, Sequence

try:
    import simpy
except ImportError:  # pragma: no cover - friendly message for first run
    sys.exit(
        "simpy is required.  Install it with:\n\n    python -m pip install simpy\n"
    )

# =============================================================================
# 0.  CLOCK, DESTINATIONS, SMALL HELPERS
# =============================================================================
# The simulation clock counts MINUTES AFTER THE HOUR: 0.0 = :00, 17.0 = :17.
# The class starts at 30.0.  The run starts a little before the first event so
# that a bus can complete its dwell before its scheduled departure.
T_START = -3.0

DESTINATIONS: tuple[str, ...] = ("Admin", "NA/UC", "YIA")


def make_bounds(start: float, end: float, step: float = 5.0) -> list[tuple[float, float]]:
    """Consecutive [a, b) reporting windows covering [start, end)."""
    lo = math.floor(start / step) * step
    bounds: list[tuple[float, float]] = []
    t = lo
    while t < end - 1e-9:
        bounds.append((t, min(t + step, end)))
        t += step
    return bounds


def _sim_minute(clock_minute: float) -> float:
    """Wall-clock minute (50..59 then 0..31) -> simulation clock (-10..31)."""
    return clock_minute - 60.0 if clock_minute >= 40.0 else clock_minute

# Every line that any scenario may put on the road.  Travel times are sampled
# for this universe (not for the active lines) so that common random numbers
# stay aligned when a scenario adds or removes a line.
LINE_UNIVERSE: tuple[str, ...] = ("L3", "L4", "L7", "L7X", "L8")


def _fmt(x: float, nd: int = 2) -> str:
    return f"{x:.{nd}f}"


def _clock(t: float) -> str:
    """Format minutes-after-the-hour as a wall clock label (e.g. 12.3 -> ':12')."""
    return f":{int(math.floor(t)) % 60:02d}"


def _p90(values: Sequence[float]) -> float:
    """90th percentile with the small-sample convention used in the report."""
    if not values:
        return math.nan
    ordered = sorted(values)
    idx = min(len(ordered) - 1, int(round(0.90 * (len(ordered) - 1))))
    return ordered[idx]


# =============================================================================
# 1.  PARAMETERS  (lambda, mu, travel, timetable, behaviour)
# =============================================================================

# -----------------------------------------------------------------------------
# 1.1  lambda(t) -- non-homogeneous Poisson arrivals
# -----------------------------------------------------------------------------
# (start, end, rate in students per MINUTE).  Lectures start at :30, so the
# stop spikes between :00 and :15 and decays afterwards.  The default shape
# gives 2*3 + 5*5 + 12*5 + 9*5 + 3*5 + 1*5 + 0.4*5 = 158 expected arrivals.
# The small pre-:00 block represents students who are already waiting when the
# first bus arrives; without it the :00 departure would leave empty simply
# because nobody has arrived yet.
# Replace this tuple (or pass your own to SimConfig) to test a different peak.
ARRIVAL_BLOCKS: tuple[tuple[float, float, float], ...] = (
    (-3.0, 0.0, 2.0),     # before :00 a few early students already queue
    (0.0, 5.0, 5.0),      # :00-:05  early birds
    (5.0, 10.0, 12.0),    # :05-:10  THE SPIKE
    (10.0, 15.0, 9.0),    # :10-:15  still heavy
    (15.0, 20.0, 3.0),    # :15-:20  tail of the rush
    (20.0, 25.0, 1.0),    # :20-:25  stragglers
    (25.0, 30.0, 0.4),    # :25-:30  very late arrivals
)

# -----------------------------------------------------------------------------
# 1.2  Destination mix and walking times
# -----------------------------------------------------------------------------
# Categorical distribution of where a student is headed (proposal section 3.2).
DEST_WEIGHTS: dict[str, float] = {"Admin": 0.37, "NA/UC": 0.15, "YIA": 0.48}

# Minutes from the alighting stop to the classroom door.  A student is tardy
# if arrival_at_stop + walk > CLASS_START.
#
# YIA = 3.5 min is a measured/known value: the bus stops at S.H. Ho College
# (善衡書院) and the walk from there to the YIA classrooms takes at least
# 3.5 minutes.  The other two are assumptions.
#
# The model covers the three destinations above only; students heading for
# other parts of the campus are outside its boundary.  (For reference, ELB is
# not a bus stop: passengers alight at University Station and walk 4.5-5.5 min,
# which is not modelled here.)
WALK_TO_CLASS: dict[str, float] = {"Admin": 1.5, "NA/UC": 2.0, "YIA": 3.5}
CLASS_START: float = 30.0

# -----------------------------------------------------------------------------
# 1.3  mu -- the batch server
# -----------------------------------------------------------------------------
BUS_CAPACITY: int = 65          # seats on a full bus (= max batch size)
DWELL_MIN: float = 2.0          # minutes a bus may occupy the berth
# The stop is a long kerb, not a single bay: the field record has departures at
# :00 (Line 7 and Line 8) and at :16/:17/:18, so several buses load at once.
BERTH_CAPACITY: int = 3
# Mean boarding time per student, in minutes.  mu_board = 1 / 0.02 = 50/min.
# This is the individual-level service rate; capacity is the batch-level one.
BOARDING_MEAN_MIN: float = 0.02

# FREE seats on a through bus when it reaches Shaw: Uniform integer on
# (lo, hi), drawn before every run.  Line 7 is re-positioned at Shaw and always
# arrives empty, i.e. with its full capacity free.
RESIDUAL: dict[str, tuple[int, int]] = {
    "L3": (12, 28),
    "L4": (25, 45),
    "L7X": (0, 0),      # placeholder, overwritten by empty_at_shaw
    "L8": (20, 40),
}

# Timetable deviation in minutes, Triangular(low, mode, high).  Through lines
# suffer uphill traffic and boarding delays; Line 7 leaves on a near-fixed
# schedule (proposal section 3.3).
JITTER: dict[str, tuple[float, float, float]] = {
    "L3": (0.0, 0.5, 2.0),
    "L4": (0.0, 0.5, 2.0),
    "L7": (0.0, 0.0, 0.6),
    "L7X": (0.0, 0.0, 0.6),
    "L8": (0.0, 0.5, 2.0),
}

# -----------------------------------------------------------------------------
# 1.4  Travel times: Log-normal(median minutes, coefficient of variation)
# -----------------------------------------------------------------------------
# Proposal 3.5: route-specific in-transit times.  Lines 3 and 8 are 5-7 min
# faster to the Administration Building than Lines 4 and 7; Lines 4 and 7 are
# the fast way to NA/UC; YIA is served direct by 3/4/7 and Line 8 only with a
# transfer at Admin.
#
#   key = (line, destination) -> minutes from the Shaw stop to the alighting
#   stop.  For YIA direct lines this already includes the Admin -> S.H. Ho leg.
@dataclass(frozen=True)
class TravelSpec:
    """Log-normal travel time parameterised by its MEDIAN and CV."""

    median: float
    cv: float = 0.15

    @property
    def sigma(self) -> float:
        # CV^2 = exp(sigma^2) - 1  =>  sigma = sqrt(ln(1 + CV^2))
        return math.sqrt(math.log(1.0 + self.cv ** 2))

    @property
    def mean(self) -> float:
        return self.median * math.exp(0.5 * self.sigma ** 2)

    def sample(self, rng: random.Random) -> float:
        return rng.lognormvariate(math.log(self.median), self.sigma)


TRAVEL_SPECS: dict[tuple[str, str], TravelSpec] = {
    # Observed (stopwatch) running times from the Shaw downhill stop:
    #   Lines 3 and 8 -> Administration Building : 4.5 min
    #   Lines 4 and 7 -> Administration Building : 8.5 min
    #   Line 3 -> S.H. Ho College                 : 8.0 min
    # The Admin -> S.H. Ho leg is therefore 3.5 min on Line 3, and is used as
    # the transfer hop (see HOP_SPEC).
    ("L3", "Admin"): TravelSpec(4.5, 0.12),
    ("L8", "Admin"): TravelSpec(4.5, 0.12),
    ("L7X", "Admin"): TravelSpec(4.5, 0.12),
    # slow to Admin (Lines 4, 7)
    ("L4", "Admin"): TravelSpec(8.5, 0.15),
    ("L7", "Admin"): TravelSpec(8.5, 0.15),
    # NA/UC: only 4, 7 and 8; 4 and 7 are faster than 8 (assumed)
    ("L4", "NA/UC"): TravelSpec(4.0, 0.12),
    ("L7", "NA/UC"): TravelSpec(4.0, 0.12),
    ("L8", "NA/UC"): TravelSpec(8.0, 0.15),
    # YIA direct (3, 4, 7, 7X) = Admin leg + the 3.5 min hop
    ("L3", "YIA"): TravelSpec(8.0, 0.15),
    ("L4", "YIA"): TravelSpec(12.0, 0.16),
    ("L7", "YIA"): TravelSpec(12.0, 0.16),
    ("L7X", "YIA"): TravelSpec(8.0, 0.15),
    # Line 8 does not serve YIA directly; only its Admin leg is needed because
    # the YIA passenger alights at Admin and transfers (see HOP_SPEC).
    ("L8", "YIA"): TravelSpec(4.5, 0.12),
}

# Admin -> S.H. Ho hop: 3.5 min, from the observed Line 3 running times
# (8.0 min to S.H. Ho minus 4.5 min to Admin).  Used both as the transfer hop
# for YIA passengers alighting from Line 8 and as the Admin -> YIA leg.
HOP_SPEC = TravelSpec(3.5, 0.15)
TRANSFER_BUFFER_MIN = 0.5     # min connection time at the Admin bus stop

# -----------------------------------------------------------------------------
# 1.5  The timetable -- THE DECISION LEVER
# -----------------------------------------------------------------------------
# Minutes after the hour at which each run leaves the Shaw stop.
#   Line 7  :00, :17  (originates at Shaw, empty, full capacity)
#   Line 4  :02, :22, :42
#   Line 8  :07, :27, :47
#   Line 3  :14, :34, :54
# Edit a list to reschedule a line; delete an entry to cancel a run; add an
# entry to insert one.  This is the object every scenario below mutates.
SCHEDULE: dict[str, list[float]] = {
    "L7": [0.0, 17.0],
    "L4": [2.0, 22.0, 42.0],
    "L8": [7.0, 27.0, 47.0],
    "L3": [14.0, 34.0, 54.0],
    "L7X": [],                    # express variant, only used by scenarios
}

# -----------------------------------------------------------------------------
# 1.6  Queue discipline and boarding behaviour (proposal 2.1 and 3.6)
# -----------------------------------------------------------------------------
@dataclass
class Discipline:
    """How students queue and when they are willing to board a given run."""

    # "single": one FCFS line for all destinations (today's operation).
    # "per_destination": one line per destination, served round-robin so that
    #   a single destination cannot monopolise a bus.
    queue_mode: str = "single"

    # p in the Bernoulli trial of proposal 3.6: probability that a student
    # boards the first bus that can carry them, regardless of how slow it is.
    # The remaining (1 - p) "hold out" for a preferred line, but never longer
    # than `max_hold_min` or when no preferred bus is due within
    # `lookahead_min`.
    board_first_prob: dict[str, float] = field(
        default_factory=lambda: {"Admin": 0.70, "NA/UC": 0.70, "YIA": 0.70}
    )

    # A "holding" student only accepts these lines for their destination.
    preferred_lines: dict[str, frozenset[str]] = field(
        default_factory=lambda: {
            "Admin": frozenset({"L3", "L8", "L7X"}),
            "NA/UC": frozenset({"L4", "L7"}),
            "YIA": frozenset({"L3", "L4", "L7", "L7X"}),
        }
    )

    max_hold_min: float = 6.0        # patience cap for holding out
    lookahead_min: float = 12.0      # horizon used to see a preferred bus coming
    # Fraction of YIA students willing to take Line 8 and transfer at Admin.
    # 0.0 = nobody transfers, 1.0 = everybody does.
    yia_transfer_prob: float = 0.30


# -----------------------------------------------------------------------------
# 1.7  Run control
# -----------------------------------------------------------------------------
HORIZON: float = 45.0     # simulate up to :45 so every queued student clears
DEFAULT_REPS: int = 30
DEFAULT_SEED: int = 20261116

# -----------------------------------------------------------------------------
# 1.8  Route definitions (which lines can carry which destination)
# -----------------------------------------------------------------------------
@dataclass(frozen=True)
class RouteSpec:
    """One downhill line: capacity, destinations served and randomness."""

    line: str
    capacity: int
    serves: frozenset[str]                       # destinations reached direct
    transfer_ok: frozenset[str] = frozenset()    # reached with a transfer
    empty_at_shaw: bool = False                  # True only for Line 7 / 7X
    residual: tuple[int, int] = (0, 0)
    jitter: tuple[float, float, float] | None = None

    def service(self, dest: str, direction: str = "down") -> str | None:
        """'direct', 'transfer' or None (cannot carry this destination).

        Shaw has TWO stops on the loop: the DOWNHILL stop (bus heading to
        NA/UC and Admin) and the UPHILL stop (bus heading to the upper
        colleges - 敬文, 39區, 伍宜孫).  The studied destinations are all
        reached from the DOWNHILL stop, so an uphill departure carries none of
        our passengers and is modelled as a pass-through.
        """
        if direction == "up":
            return None
        if dest in self.serves:
            return "direct"
        if dest in self.transfer_ok:
            return "transfer"
        return None


def make_lines() -> dict[str, RouteSpec]:
    """Fresh RouteSpec objects (so each scenario owns its own configuration)."""
    return {
        "L3": RouteSpec("L3", BUS_CAPACITY, frozenset({"Admin", "YIA"}),
                        residual=RESIDUAL["L3"], jitter=JITTER["L3"]),
        "L4": RouteSpec("L4", BUS_CAPACITY, frozenset({"Admin", "NA/UC", "YIA"}),
                        residual=RESIDUAL["L4"], jitter=JITTER["L4"]),
        "L7": RouteSpec("L7", BUS_CAPACITY, frozenset({"Admin", "NA/UC", "YIA"}),
                        empty_at_shaw=True, jitter=JITTER["L7"]),
        "L8": RouteSpec("L8", BUS_CAPACITY, frozenset({"Admin", "NA/UC"}),
                        transfer_ok=frozenset({"YIA"}),
                        residual=RESIDUAL["L8"], jitter=JITTER["L8"]),
        # Express: Shaw -> Admin -> S.H. Ho, no NA/UC loop, full bus.
        "L7X": RouteSpec("L7X", BUS_CAPACITY, frozenset({"Admin", "YIA"}),
                         empty_at_shaw=True, jitter=JITTER["L7X"]),
    }


# =============================================================================
# 2.  CONFIGURATION OBJECT
# =============================================================================
@dataclass
class SimConfig:
    """Everything a scenario may change.  Deep-copied per scenario via
    `baseline_config()`, so scenarios never share mutable state."""

    name: str = "base"
    schedule: dict[str, list[float]] = field(default_factory=dict)
    lines: dict[str, RouteSpec] = field(default_factory=dict)
    discipline: Discipline = field(default_factory=Discipline)
    arrival_blocks: tuple[tuple[float, float, float], ...] = ARRIVAL_BLOCKS
    dest_weights: dict[str, float] = field(default_factory=lambda: dict(DEST_WEIGHTS))
    walk: dict[str, float] = field(default_factory=lambda: dict(WALK_TO_CLASS))
    travel: dict[tuple[str, str], TravelSpec] = field(
        default_factory=lambda: dict(TRAVEL_SPECS)
    )
    class_start: float = CLASS_START
    dwell_min: float = DWELL_MIN
    boarding_mean: float = BOARDING_MEAN_MIN
    transfer_hop: TravelSpec = HOP_SPEC
    transfer_buffer: float = TRANSFER_BUFFER_MIN
    horizon: float = HORIZON
    t_start: float = T_START
    interval_bounds: list[tuple[float, float]] = field(
        default_factory=lambda: make_bounds(T_START, 35.0)
    )
    # (line, scheduled minute) -> "down" / "up" / "unknown".  An uphill run
    # cannot carry passengers towards the central campus (Admin / YIA).
    directions: dict[tuple[str, float], str] = field(default_factory=dict)
    # Observed "students left at the stop" per departure, used for validation.
    observed_left: list[tuple[float, str, str, int]] = field(default_factory=list)
    # Interpret the observed uphill runs as ordinary departures that can carry
    # any destination ("any"), or as runs that only help NA/UC ("strict").
    up_serves_all: bool = False


def assumed_config() -> SimConfig:
    """The original assumptions (proposal's timetable and demand profile)."""
    return SimConfig(
        name="base (assumed)",
        schedule={k: list(v) for k, v in SCHEDULE.items()},
        lines=make_lines(),
        discipline=Discipline(),
    )


# -----------------------------------------------------------------------------
# 2.1  Observed data (data/observed_*.csv)
# -----------------------------------------------------------------------------
def load_observed(data_dir: str = "data") -> tuple[dict[float, int], list[tuple]]:
    """Read the two field-record CSVs and return (counts, departures).

    counts     : simulation minute -> students observed arriving in that minute
    departures : (minute, line, direction, students left at the stop, source)

    `source` is "observed" for a departure seen in the field record and
    "inferred" for one added from the operator's timetable (the observation
    window ended at :31, but the Line 3 run from the :20 departure reaches the
    downhill stop around :34).
    """
    counts: dict[float, int] = {}
    with open(os.path.join(data_dir, "observed_arrivals.csv"),
              newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            counts[_sim_minute(float(row["clock_minute"]))] = int(row["count"])

    departures: list[tuple] = []
    with open(os.path.join(data_dir, "observed_departures.csv"),
              newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            departures.append((
                _sim_minute(float(row["clock_minute"])),
                row["line"].strip(),
                row["direction"].strip() or "unknown",
                int(row["left_behind"]),
                (row.get("source") or "observed").strip(),
            ))
    return counts, departures


def observed_config(data_dir: str = "data") -> SimConfig:
    """Baseline built from the field record instead of the proposal's guesses.

    * lambda(t): one 1-minute block per observed count, so the Poisson process
      reproduces the measured minute-by-minute profile.
    * timetable: the 12 departures actually observed.
    * the observed "students left behind" is kept for the validation table.
    """
    counts, departures = load_observed(data_dir)
    blocks = tuple((m, m + 1.0, float(c)) for m, c in sorted(counts.items()) if c > 0)

    schedule: dict[str, list[float]] = {line: [] for line in make_lines()}
    directions: dict[tuple[str, float], str] = {}
    for minute, line, direction, _left, _src in departures:
        schedule.setdefault(line, []).append(minute)
        directions[(line, round(minute, 3))] = direction
    for line in schedule:
        schedule[line] = sorted(set(schedule[line]))

    cfg = SimConfig(
        name="observed (1 morning)",
        schedule=schedule,
        lines=make_lines(),
        discipline=Discipline(),
        arrival_blocks=blocks,
        t_start=min(counts) - 3.0,
        interval_bounds=make_bounds(min(counts), 35.0),
        directions=directions,
        observed_left=departures,
        up_serves_all=(_UP_POLICY["mode"] == "any"),
    )
    return cfg


_DATA_SOURCE = {"mode": "assumed", "dir": "data"}
_UP_POLICY = {"mode": "strict"}


def configure_data_source(mode: str, data_dir: str = "data",
                          up_policy: str = "strict") -> None:
    """Select the baseline: 'assumed' (proposal) or 'observed' (field record)."""
    _DATA_SOURCE["mode"] = mode
    _DATA_SOURCE["dir"] = data_dir
    _UP_POLICY["mode"] = up_policy


def baseline_config() -> SimConfig:
    """The current (as-is) operation, from whichever data source is selected."""
    if _DATA_SOURCE["mode"] == "observed":
        return observed_config(_DATA_SOURCE["dir"])
    return assumed_config()


def shift_run(cfg: SimConfig, line: str, at: float, delta: float) -> SimConfig:
    """Move the run scheduled at `at` on `line` by `delta` minutes (in place)."""
    cfg.schedule[line] = [
        t + delta if abs(t - at) < 1e-9 else t for t in cfg.schedule[line]
    ]
    return cfg


def add_run(cfg: SimConfig, line: str, at: float) -> SimConfig:
    cfg.schedule.setdefault(line, []).append(at)
    cfg.schedule[line] = sorted(cfg.schedule[line])
    return cfg


def remove_run(cfg: SimConfig, line: str, at: float) -> SimConfig:
    cfg.schedule[line] = [t for t in cfg.schedule.get(line, []) if abs(t - at) > 1e-9]
    return cfg


def scaled_config(scale: float = 1.0, shift: float = 0.0) -> SimConfig:
    """Baseline with the whole arrival profile scaled and/or shifted.

    This is the lever behind the two arrival-side sensitivities in section 6 of
    the report: `scale` multiplies every Poisson rate (demand level) and
    `shift` moves every block later (students arriving later than observed).
    Student attributes are still drawn from the id-keyed streams, so scenarios
    stay paired.
    """
    cfg = baseline_config()
    if scale == 1.0 and shift == 0.0:
        return cfg
    cfg.arrival_blocks = tuple((a + shift, b + shift, r * scale)
                               for a, b, r in cfg.arrival_blocks)
    cfg.t_start = min(cfg.t_start, cfg.arrival_blocks[0][0] - 1.0)
    cfg.interval_bounds = make_bounds(cfg.arrival_blocks[0][0], 35.0)
    return cfg


def retime_policy(cfg: SimConfig) -> SimConfig:
    """Apply the recommended policy to any configuration, in place.

    The two uphill (deadhead) Line 3 runs are removed and re-inserted as
    downhill runs at :12 and :21.  Kept separate from the scenario definition
    so the same lever can be applied to a scaled/shifted baseline.  The policy
    only makes sense on the observed record, which is where the uphill calls
    are known; 'add two runs instead of moving them' would silently add buses.
    """
    deadheads = [t for t in cfg.schedule.get("L3", [])
                 if cfg.directions.get(("L3", round(t, 3))) == "up"]
    if not deadheads:
        raise ValueError(
            "the retiming policy needs uphill Line 3 calls to move; "
            "run with --data observed")
    for t in deadheads:
        remove_run(cfg, "L3", at=t)
    for t in (12.0, 21.0):
        add_run(cfg, "L3", at=t)
    cfg.name = "uphill L3 -> :12 and :21"
    return cfg


# =============================================================================
# 3.  ENTITIES
# =============================================================================
@dataclass(eq=False)
class Student:
    """A student waiting at / boarding from the Shaw stop.

    eq=False keeps identity semantics, which matters when the queue removes a
    specific object rather than a value-equal copy.
    """

    sid: int
    arrival: float
    dest: str
    patient: bool                 # True = will hold out for a preferred line
    accept_transfer: bool         # willing to ride Line 8 and transfer
    board_time: float             # personal boarding duration (minutes)
    travel: dict[tuple[str, str], float]   # pre-drawn travel time per (line, dest)
    hop: float                    # Admin -> S.H. Ho hop if transferring

    # outcome (filled in during the run)
    wait: float | None = None
    board_ts: float | None = None
    depart: float | None = None
    dest_arrival: float = math.inf
    tardy: bool = False
    line: str | None = None
    run_key: tuple[str, int] | None = None
    transferred: bool = False


@dataclass(eq=False)
class Run:
    """One scheduled departure of one line."""

    line: str
    index: int
    scheduled: float              # timetable time (after the shift lever)
    pull_in: float                # when the bus reaches the berth
    capacity: int
    seats: int                    # residual seats offered at Shaw
    deviation: float = 0.0
    departure: float | None = None
    boarded: list[Student] = field(default_factory=list)
    waiting_after: int = 0        # queue length when it left (denied boarding)
    admin_eta: float = 0.0        # expected arrival at Admin (for transfers)
    seats_initial: int = 0        # residual seats when it pulled in
    direction: str = "down"       # "down" / "up" / "unknown"

    @property
    def key(self) -> tuple[str, int]:
        return (self.line, self.index)


# =============================================================================
# 4.  THE WAITING AREA
# =============================================================================
class StopQueue:
    """FIFO waiting area with a wake-up event for the boarding bus.

    `changed` is triggered whenever a student joins.  The bus replaces the
    event after consuming it, so it never busy-polls and never misses an
    arrival (put() is always followed by a trigger).
    """

    def __init__(self, env: simpy.Environment, mode: str):
        self.env = env
        self.mode = mode
        if mode == "per_destination":
            self._queues: dict[str, deque[Student]] = {d: deque() for d in DESTINATIONS}
        else:
            self._queues = {"ALL": deque()}
        self.changed = env.event()

    # -- producers ----------------------------------------------------------
    def put(self, student: Student) -> None:
        key = student.dest if self.mode == "per_destination" else "ALL"
        self._queues[key].append(student)
        if not self.changed.triggered:
            self.changed.succeed()

    # -- consumers ----------------------------------------------------------
    def discard(self, student: Student) -> None:
        key = student.dest if self.mode == "per_destination" else "ALL"
        self._queues[key].remove(student)

    def size(self) -> int:
        return sum(len(q) for q in self._queues.values())

    def candidates(self) -> list[Student]:
        """All waiting students in boarding order.

        single queue      : pure arrival order.
        per_destination   : round-robin over the destination lines, so the
                            Admin line (55% of demand) cannot fill a bus on
                            its own and every group gets a fair share of the
                            seats.  This is what makes the queueing rule a
                            genuine decision lever rather than a relabelling
                            of FCFS.
        """
        if self.mode != "per_destination":
            return list(self._queues["ALL"])
        out: list[Student] = []
        pos = {d: 0 for d in DESTINATIONS}
        while True:
            progressed = False
            for d in DESTINATIONS:
                q = self._queues[d]
                if pos[d] < len(q):
                    out.append(q[pos[d]])
                    pos[d] += 1
                    progressed = True
            if not progressed:
                break
        return out


# =============================================================================
# 5.  SIMULATION ENGINE
# =============================================================================
class ShawShuttleSim:
    """One replication of the morning peak."""

    def __init__(self, cfg: SimConfig, seed: int):
        self.cfg = cfg
        self.seed = seed
        # The clock starts before the first event so that a bus can complete
        # its dwell and still leave exactly on time.
        self.env = simpy.Environment(initial_time=cfg.t_start)
        self.berth = simpy.Resource(self.env, capacity=BERTH_CAPACITY)
        self.queue = StopQueue(self.env, cfg.discipline.queue_mode)

        self.students: list[Student] = []
        self.runs: list[Run] = []
        self.queue_trace: list[tuple[float, int]] = [(cfg.t_start, 0)]
        self.busy: list[tuple[float, float]] = []       # boarding intervals

        self._rng_arrivals = random.Random(f"{seed}|arrivals")
        self._build()

    # -- random streams -----------------------------------------------------
    # Common random numbers (guidelines, section 4): randomness is attached to
    # entities by KEY, not by call order.  Student k always draws the same
    # destination, patience, boarding time and travel times in every scenario;
    # run (line, index) always draws the same jitter and residual capacity.
    # Comparisons are therefore paired, which sharply reduces the variance of
    # the scenario differences.  Caveat: a scenario that deletes a run makes
    # the later runs of that line shift index, so those few runs draw a
    # different jitter/residual; the student-level streams are unaffected.
    def _student_rng(self, sid: int) -> random.Random:
        return random.Random(f"{self.seed}|student|{sid}")

    def _run_rng(self, line: str, index: int) -> random.Random:
        return random.Random(f"{self.seed}|run|{line}|{index}")

    # -- construction -------------------------------------------------------
    def _poisson_arrivals(self) -> list[float]:
        """NHPP with piecewise-constant rates (exact, block by block)."""
        times: list[float] = []
        for start, end, rate in self.cfg.arrival_blocks:
            if rate <= 0:
                continue
            t = start
            while True:
                t += self._rng_arrivals.expovariate(rate)   # Exponential(rate)
                if t >= end:
                    break
                times.append(t)
        times.sort()
        return times

    def _build(self) -> None:
        dests = tuple(self.cfg.dest_weights)
        weights = [self.cfg.dest_weights[d] for d in dests]
        disc = self.cfg.discipline

        for sid, t in enumerate(self._poisson_arrivals()):
            rng = self._student_rng(sid)
            dest = rng.choices(dests, weights=weights, k=1)[0]
            patient = rng.random() >= disc.board_first_prob[dest]
            accept_transfer = rng.random() < disc.yia_transfer_prob
            board_time = rng.expovariate(1.0 / self.cfg.boarding_mean)
            travel = {
                (line, d): self.cfg.travel[(line, d)].sample(rng)
                for line in LINE_UNIVERSE
                for d in DESTINATIONS
                if (line, d) in self.cfg.travel
            }
            hop = self.cfg.transfer_hop.sample(rng)
            self.students.append(
                Student(sid, t, dest, patient, accept_transfer, board_time,
                        travel, hop)
            )

        for line, times in self.cfg.schedule.items():
            spec = self.cfg.lines.get(line)
            if spec is None:
                continue
            for idx, sched in enumerate(sorted(times)):
                if sched > self.cfg.horizon:
                    continue
                rng = self._run_rng(line, idx)
                deviation = rng.triangular(*spec.jitter) if spec.jitter else 0.0
                if spec.empty_at_shaw:
                    seats = spec.capacity
                else:
                    seats = min(spec.capacity, rng.randint(*spec.residual))
                pull_in = sched + deviation - self.cfg.dwell_min
                direction = self.cfg.directions.get((line, round(sched, 3)), "down")
                self.runs.append(
                    Run(line=line, index=idx, scheduled=sched,
                        pull_in=max(self.cfg.t_start, pull_in),
                        capacity=spec.capacity, seats=seats,
                        seats_initial=seats, deviation=deviation,
                        direction=direction)
                )

        self.runs.sort(key=lambda r: (r.pull_in, r.line, r.index))

        # Expected arrival at the Administration Building for every run; a
        # transferring YIA passenger catches the first DIRECT run whose
        # expected Admin arrival is late enough to be caught (section 5.4).
        for run in self.runs:
            spec = self.cfg.lines[run.line]
            run.admin_eta = run.scheduled + self.cfg.travel[(run.line, "Admin")].mean

    # -- simpy processes ----------------------------------------------------
    def _arrival_process(self):
        for student in self.students:
            yield self.env.timeout(max(0.0, student.arrival - self.env.now))
            self.queue.put(student)
            self.queue_trace.append((self.env.now, self.queue.size()))

    def _bus_process(self, run: Run):
        """Pull in, board until full or until the scheduled departure, leave."""
        env = self.env
        yield env.timeout(max(0.0, run.pull_in - env.now))

        with self.berth.request() as req:
            yield req
            # Boarding closes at the scheduled departure.  If the bus reached
            # the berth late it still gets a short loading window, but it does
            # not carry its dwell forward and delay the buses behind it.
            deadline = run.scheduled + run.deviation
            if deadline <= env.now:
                deadline = env.now + 0.5

            while run.seats > 0:
                remaining = deadline - env.now
                if remaining <= 1e-9:
                    break

                student = self._pick_boarder(run, env.now)
                if student is None:
                    # Nobody can board right now: wait for a new arrival or
                    # for the departure time, whichever comes first.
                    wake = self.queue.changed
                    if wake.triggered:
                        self.queue.changed = env.event()
                        continue
                    yield wake | env.timeout(remaining)
                    if self.queue.changed.triggered:
                        self.queue.changed = env.event()
                    continue

                # Sequential boarding: one seat, one random service time.
                self.queue.discard(student)
                t0 = env.now
                yield env.timeout(student.board_time)
                self.busy.append((t0, env.now))
                self.queue_trace.append((env.now, self.queue.size()))

                run.seats -= 1
                run.boarded.append(student)
                student.wait = env.now - student.arrival
                student.board_ts = env.now
                student.line = run.line
                student.run_key = run.key

            run.departure = env.now
            run.waiting_after = self.queue.size()
            self._close_run(run)

    def _pick_boarder(self, run: Run, now: float) -> Student | None:
        """First waiting student (by arrival) who accepts this run."""
        for student in self.queue.candidates():
            if self._willing(student, run, now):
                return student
        return None

    def _willing(self, student: Student, run: Run, now: float) -> bool:
        """Can this student carry this run, and do they want it?"""
        spec = self.cfg.lines[run.line]
        direction = "down" if self.cfg.up_serves_all else run.direction
        svc = spec.service(student.dest, direction)
        if svc is None:
            return False
        if svc == "transfer" and not student.accept_transfer:
            return False

        disc = self.cfg.discipline
        if not student.patient:                 # boards the first bus offered
            return True
        if run.line in disc.preferred_lines.get(student.dest, frozenset()):
            return True
        # A holding student gives up when waiting too long, or when no
        # preferred bus is due within the look-ahead window.
        if now - student.arrival >= disc.max_hold_min:
            return True
        if not self._preferred_due(student, now):
            return True
        return False

    def _preferred_due(self, student: Student, now: float) -> bool:
        limit = now + self.cfg.discipline.lookahead_min
        preferred = self.cfg.discipline.preferred_lines.get(student.dest, frozenset())
        for run in self.runs:
            if run.scheduled < now - 1e-9 or run.scheduled > limit:
                continue
            if run.line not in preferred:
                continue
            svc = self.cfg.lines[run.line].service(
                student.dest, "down" if self.cfg.up_serves_all else run.direction)
            if svc == "direct":
                return True
            if svc == "transfer" and student.accept_transfer:
                return True
        return False

    # -- after a departure: convert boarding into a destination arrival -----
    def _close_run(self, run: Run) -> None:
        dep = run.departure if run.departure is not None else self.env.now
        spec = self.cfg.lines[run.line]
        for student in run.boarded:
            student.depart = dep
            direction = "down" if self.cfg.up_serves_all else run.direction
            svc = spec.service(student.dest, direction)
            if svc == "direct":
                student.dest_arrival = dep + student.travel[(run.line, student.dest)]
            else:
                student.transferred = True
                student.dest_arrival = self._transfer_arrival(student, run, dep)

    def _transfer_arrival(self, student: Student, run: Run, dep: float) -> float:
        """Ride Line 8 to Admin, then catch the next direct bus to S.H. Ho."""
        t_admin = dep + student.travel[(run.line, "Admin")]
        need = t_admin + self.cfg.transfer_buffer
        best = None
        for other in self.runs:                      # already sorted by time
            if other.line == run.line:
                continue
            if self.cfg.lines[other.line].service("YIA", other.direction) != "direct":
                continue
            if other.scheduled < dep - 1e-9:         # left Shaw before we did
                continue
            if other.admin_eta >= need:
                best = other
                break
        if best is None:
            return math.inf                          # no connection: never arrives
        return best.admin_eta + student.hop

    # -- driver -------------------------------------------------------------
    def run(self) -> dict:
        self.env.process(self._arrival_process())
        for run in self.runs:
            self.env.process(self._bus_process(run))
        self.env.run(until=self.cfg.horizon)

        # Tardiness of every served student.  A student still queued when the
        # service ends never reaches class, so they count as tardy too.
        for student in self.students:
            if student.depart is None:
                student.tardy = True
                continue
            student.tardy = (
                student.dest_arrival + self.cfg.walk[student.dest]
                > self.cfg.class_start + 1e-9
            )
        return self._collect()

    # -- metrics ------------------------------------------------------------
    def _collect(self) -> dict:
        cfg = self.cfg
        served = [s for s in self.students if s.depart is not None]
        unserved = [s for s in self.students if s.depart is None]
        n_total = len(self.students)

        waits = [s.wait for s in served if s.wait is not None]
        totals = [s.dest_arrival - s.arrival for s in served
                  if math.isfinite(s.dest_arrival)]
        tardy = [s for s in self.students if s.tardy]

        by_dest: dict[str, dict] = {}
        for d in DESTINATIONS:
            group = [s for s in self.students if s.dest == d]
            group_served = [s for s in group if s.depart is not None]
            group_arrived = [s for s in group_served if math.isfinite(s.dest_arrival)]
            by_dest[d] = {
                "n": len(group),
                "share": (len(group) / n_total) if n_total else math.nan,
                "wait": statistics.fmean([s.wait for s in group_served]) if group_served else math.nan,
                "p90_wait": _p90([s.wait for s in group_served]) if group_served else math.nan,
                "ride": statistics.fmean([s.dest_arrival - s.depart for s in group_arrived])
                        if group_arrived else math.nan,
                "total": statistics.fmean([s.dest_arrival - s.arrival for s in group_arrived])
                         if group_arrived else math.nan,
                "tardy": (sum(1 for s in group if s.tardy) / len(group)) if group else math.nan,
                "late_n": sum(1 for s in group if s.tardy),
                "unserved": len(group) - len(group_served),
            }

        intervals = []
        for a, b in cfg.interval_bounds:
            arrivals = sum(1 for s in self.students if a <= s.arrival < b)
            departures = [r for r in self.runs if r.departure is not None
                          and a <= r.departure < b]
            # boardings counted on the same buses as the seats offered, so that
            # load = boarded / offered is a load factor (boarding happens in
            # the dwell before the departure, sometimes in the previous window)
            boarded = [s for r in departures for s in r.boarded]
            mean_q, peak_q = self._queue_stats(a, b)
            offered = sum(r.seats_initial for r in departures)
            intervals.append({
                "label": f"{_clock(a)}-{_clock(b)}",
                "a": a, "b": b,
                "arrivals": arrivals,
                "departures": len(departures),
                "seats": offered,
                "boarded": len(boarded),
                "mean_q": mean_q,
                "peak_q": peak_q,
                "busy": self._busy_fraction(a, b),
                "mean_wait": statistics.fmean([s.wait for s in boarded if s.wait is not None]) if boarded else math.nan,
                "util": (len(boarded) / offered) if offered else math.nan,
            })

        runs = []
        for r in self.runs:
            if r.departure is None:
                continue
            late_on_board = sum(1 for s in r.boarded if s.tardy)
            runs.append({
                "line": r.line,
                "direction": r.direction,
                "index": r.index,
                "scheduled": r.scheduled,
                "departure": r.departure,
                "deviation": r.deviation,
                "capacity": r.capacity,
                "seats": r.seats_initial,
                "boarded": len(r.boarded),
                "load": len(r.boarded) / r.capacity if r.capacity else 0.0,
                "waiting_after": r.waiting_after,
                "late_on_board": late_on_board,
                "mean_wait": statistics.fmean([s.wait for s in r.boarded]) if r.boarded else math.nan,
            })

        return {
            "scenario": cfg.name,
            "seed": self.seed,
            "n_arrivals": len(self.students),
            "n_served": len(served),
            "n_unserved": len(unserved),
            "mean_wait": statistics.fmean(waits) if waits else math.nan,
            "median_wait": statistics.median(waits) if waits else math.nan,
            "p90_wait": _p90(waits),
            "mean_total": statistics.fmean(totals) if totals else math.nan,
            "tardy_prob": len(tardy) / n_total if n_total else math.nan,
            "late_raw": (sum(1 for s in self.students if s.dest_arrival > cfg.class_start)
                         / n_total) if n_total else math.nan,
            "late_n": len(tardy),
            "by_dest": by_dest,
            "intervals": intervals,
            "runs": runs,
        }

    def _queue_stats(self, a: float, b: float) -> tuple[float, int]:
        """Time-average and maximum number of students waiting on [a, b)."""
        prev_t, prev_n = a, 0
        for t, n in self.queue_trace:
            if t <= a + 1e-12:
                prev_n = n
            else:
                break
        peak = prev_n
        area = 0.0
        for t, n in self.queue_trace:
            if t <= a + 1e-12:
                continue
            if t >= b:
                break
            area += (t - prev_t) * prev_n
            prev_t, prev_n = t, n
            peak = max(peak, n)
        area += max(0.0, b - prev_t) * prev_n
        return area / (b - a), peak

    def _busy_fraction(self, a: float, b: float) -> float:
        """Fraction of [a, b) during which at least one boarding is under way."""
        merged: list[tuple[float, float]] = []
        for t0, t1 in sorted(self.busy):
            if merged and t0 <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], t1))
            else:
                merged.append((t0, t1))
        covered = 0.0
        for t0, t1 in merged:
            lo, hi = max(t0, a), min(t1, b)
            if hi > lo:
                covered += hi - lo
        return covered / (b - a)


# =============================================================================
# 6.  REPLICATIONS AND AGGREGATION
# =============================================================================
@dataclass
class Estimate:
    """Sample mean with a 95% confidence half-width across replications."""

    mean: float
    halfwidth: float = 0.0
    n: int = 1

    def __str__(self) -> str:
        if self.n <= 1 or math.isnan(self.halfwidth):
            return _fmt(self.mean)
        return f"{self.mean:.2f}+/-{self.halfwidth:.2f}"


# Two-sided 95% Student-t critical values (df -> t).  Beyond the table the
# normal value 1.96 is used; 30 replications give df = 29.
_T95 = {1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447, 7: 2.365,
        8: 2.306, 9: 2.262, 10: 2.228, 11: 2.201, 12: 2.179, 13: 2.160,
        14: 2.145, 15: 2.131, 16: 2.120, 17: 2.110, 18: 2.101, 19: 2.093,
        20: 2.086, 21: 2.080, 22: 2.074, 23: 2.069, 24: 2.064, 25: 2.060,
        26: 2.056, 27: 2.052, 28: 2.048, 29: 2.045, 30: 2.042,
        35: 2.030, 40: 2.021, 45: 2.014, 50: 2.009, 55: 2.004, 59: 2.001,
        60: 2.000, 70: 1.994, 80: 1.990, 90: 1.987, 100: 1.984, 120: 1.980}


def _estimate(values: Sequence[float]) -> Estimate:
    vals = [v for v in values if math.isfinite(v)]
    n = len(vals)
    if n == 0:
        return Estimate(math.nan, math.nan, 0)
    mean = statistics.fmean(vals)
    if n == 1:
        return Estimate(mean, 0.0, 1)
    sd = statistics.stdev(vals)
    t = _T95.get(n - 1, 1.960)
    return Estimate(mean, t * sd / math.sqrt(n), n)


def run_replications(cfg: SimConfig, reps: int, seed: int = DEFAULT_SEED) -> dict:
    """Run `reps` independent replications and aggregate with 95% CIs."""
    results = [ShawShuttleSim(cfg, seed + r).run() for r in range(reps)]

    def col(key: str) -> list[float]:
        return [float(r[key]) for r in results]

    agg: dict = {
        "scenario": cfg.name,
        "reps": reps,
        "results": results,
        "n_arrivals": _estimate(col("n_arrivals")),
        "n_unserved": _estimate(col("n_unserved")),
        "mean_wait": _estimate(col("mean_wait")),
        "median_wait": _estimate(col("median_wait")),
        "p90_wait": _estimate(col("p90_wait")),
        "mean_total": _estimate(col("mean_total")),
        "tardy_prob": _estimate(col("tardy_prob")),
        "late_raw": _estimate(col("late_raw")),
        "late_n": _estimate(col("late_n")),
        "by_dest": {},
        "intervals": [],
        "runs": [],
    }

    for d in DESTINATIONS:
        agg["by_dest"][d] = {
            key: _estimate([float(r["by_dest"][d][key]) for r in results])
            for key in ("n", "share", "wait", "p90_wait", "ride", "total", "tardy")
        }

    n_int = len(results[0]["intervals"])
    for i in range(n_int):
        agg["intervals"].append({
            key: (_estimate([float(r["intervals"][i][key]) for r in results])
                  if key not in ("label", "a", "b") else results[0]["intervals"][i][key])
            for key in results[0]["intervals"][i]
        })

    # Average the departure log by (line, scheduled time) across replications.
    merged: dict[tuple[str, float], list[dict]] = {}
    for r in results:
        for run in r["runs"]:
            merged.setdefault((run["line"], round(run["scheduled"], 3)), []).append(run)
    for (line, sched), group in sorted(merged.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        agg["runs"].append({
            "line": line,
            "direction": group[0].get("direction", "down"),
            "scheduled": sched,
            "departure": statistics.fmean([g["departure"] for g in group]),
            "seats": statistics.fmean([g["seats"] for g in group]),
            "boarded": statistics.fmean([g["boarded"] for g in group]),
            "load": statistics.fmean([g["load"] for g in group]),
            "waiting_after": statistics.fmean([g["waiting_after"] for g in group]),
            "late_on_board": statistics.fmean([g["late_on_board"] for g in group]),
            "mean_wait": statistics.fmean([g["mean_wait"] for g in group if not math.isnan(g["mean_wait"])])
                          if any(not math.isnan(g["mean_wait"]) for g in group) else math.nan,
        })
    return agg


# =============================================================================
# 7.  REPORTING
# =============================================================================
def _table(headers: Sequence[str], rows: Sequence[Sequence[object]],
           aligns: Sequence[str] | None = None, indent: str = "  ") -> str:
    cols = len(headers)
    widths = [len(str(h)) for h in headers]
    for row in rows:
        for i, cell in enumerate(row):
            widths[i] = max(widths[i], len(str(cell)))
    aligns = list(aligns or (["<"] + [">"] * (cols - 1)))
    head = indent + "  ".join(f"{str(h):{aligns[i]}{widths[i]}}" for i, h in enumerate(headers))
    sep = indent + "  ".join("-" * w for w in widths)
    body = [
        indent + "  ".join(f"{str(c):{aligns[i]}{widths[i]}}" for i, c in enumerate(row))
        for row in rows
    ]
    return "\n".join([head, sep, *body])


def print_header(title: str, width: int = 96) -> None:
    print("\n" + "=" * width)
    print(title)
    print("=" * width)


def print_input_summary(cfg: SimConfig) -> None:
    print_header("INPUT SUMMARY  (lambda, mu, timetable)")
    total = sum((b - a) * rate for a, b, rate in cfg.arrival_blocks)
    print("  Student arrivals: non-homogeneous Poisson, piecewise-constant rate")
    # Minute-level data is shown as 5-minute means so the table stays readable.
    if len(cfg.arrival_blocks) > 12:
        buckets: dict[float, float] = {}
        for a, b, rate in cfg.arrival_blocks:
            key = math.floor(a / 5.0) * 5.0
            buckets[key] = buckets.get(key, 0.0) + rate * (b - a)
        display = [(k, k + 5.0, v / 5.0) for k, v in sorted(buckets.items())]
        print("  (minute-level observations, shown as 5-minute means)")
    else:
        display = list(cfg.arrival_blocks)
    print(f"  {'window':<12}{'lambda (per min)':>18}{'expected':>10}")
    for a, b, rate in display:
        print(f"  {_clock(a)+'-'+_clock(b):<12}{rate:>14.1f}{rate * (b - a):>12.1f}")
    print(f"  {'total':<12}{'':>18}{total:>10.1f}   expected arrivals in the window")

    print("\n  Destinations: " + " | ".join(
        f"{d} {cfg.dest_weights[d]:.0%}" for d in DESTINATIONS))
    print(f"  Class start :{int(cfg.class_start):02d}; tardy if arrival + walk > :30 "
          f"(walk: " + ", ".join(f"{d} {w:.1f}" for d, w in cfg.walk.items()) + ")")

    print(f"\n  Bus capacity {BUS_CAPACITY} seats; dwell {cfg.dwell_min:.1f} min; "
          f"boarding mu_board = {1.0 / cfg.boarding_mean:.0f} students/min")
    print(f"  Effective mu per departure = min(capacity, mu_board * dwell) = "
          f"{min(BUS_CAPACITY, (1.0 / cfg.boarding_mean) * cfg.dwell_min):.0f} students")
    rows = []
    for line, spec in cfg.lines.items():
        if not cfg.schedule.get(line):
            continue
        times = ", ".join(_clock(t) for t in sorted(cfg.schedule[line]))
        cap = ("full (empty at Shaw)" if spec.empty_at_shaw
               else f"U({spec.residual[0]},{spec.residual[1]}) residual")
        serves = "/".join(sorted(spec.serves)) + (
            " (+YIA via transfer)" if spec.transfer_ok else "")
        rows.append([line, times, f"{cap}", serves])
    print()
    print(_table(["line", "departures", "seats offered at Shaw", "serves"], rows))
    print(f"\n  Queue discipline: {cfg.discipline.queue_mode}; "
          f"P(board first bus) = "
          + ", ".join(f"{d} {p:.2f}" for d, p in cfg.discipline.board_first_prob.items()))
    print(f"  Preferred lines  : "
          + "; ".join(f"{d}={'/'.join(sorted(v))}" for d, v in cfg.discipline.preferred_lines.items()))
    print(f"  Hold-out cap {cfg.discipline.max_hold_min:.1f} min, "
          f"look-ahead {cfg.discipline.lookahead_min:.1f} min, "
          f"P(YIA accepts Line 8 transfer) = {cfg.discipline.yia_transfer_prob:.2f}")


def print_kpi(agg: dict) -> None:
    print_header(f"KEY PERFORMANCE INDICATORS  ({agg['reps']} replications, 95% CI)")
    print(f"  Arrivals per morning : {agg['n_arrivals'].mean:6.1f}   "
          f"(still queued at the end: {agg['n_unserved'].mean:.2f})")
    print(f"  Average wait         : {str(agg['mean_wait']):>10} min")
    print(f"  Median / p90 wait    : {agg['median_wait'].mean:6.2f} / {agg['p90_wait'].mean:5.2f} min")
    print(f"  Average total time   : {str(agg['mean_total']):>10} min   (wait + ride)")
    print(f"  P(tardy)             : {agg['tardy_prob'].mean:6.1%} +/-{agg['tardy_prob'].halfwidth:.1%}"
          f"   ({agg['late_n'].mean:.1f} students/morning)")
    print(f"  P(arrive after :30)  : {agg['late_raw'].mean:6.1%}   (without the walk to class)")

    print("\n  By destination:")
    rows = []
    for d in DESTINATIONS:
        m = agg["by_dest"][d]
        rows.append([
            d,
            f"{m['n'].mean:.1f}",
            f"{m['share'].mean:.0%}",
            f"{m['wait'].mean:.2f}",
            f"{m['p90_wait'].mean:.2f}",
            f"{m['ride'].mean:.2f}",
            f"{m['total'].mean:.2f}",
            f"{m['tardy'].mean:.1%}",
        ])
    print(_table(["dest", "n", "share", "wait", "p90", "ride", "total", "P(tardy)"], rows))


def print_intervals(agg: dict) -> None:
    print_header("SYSTEM STATE BY 5-MINUTE INTERVAL  (averaged over replications)")
    rows = []
    for itv in agg["intervals"]:
        rows.append([
            itv["label"],
            f"{itv['arrivals'].mean:.1f}",
            f"{itv['mean_q'].mean:.1f}",
            f"{itv['peak_q'].mean:.0f}",
            f"{itv['departures'].mean:.1f}",
            f"{itv['boarded'].mean:.1f}",
            f"{itv['busy'].mean:.0%}",
            f"{itv['util'].mean:.0%}" if not math.isnan(itv["util"].mean) else "-",
            f"{itv['mean_wait'].mean:.2f}" if not math.isnan(itv["mean_wait"].mean) else "-",
        ])
    print(_table(
        ["interval", "arrive", "mean Q", "peak Q", "buses", "boarded",
         "berth busy", "load", "wait"],
        rows))
    print("  berth busy = share of the interval with a student boarding (the");
    print("  boarding system busy rate); load = boarded / free seats on the buses.")


def print_runs(agg: dict) -> None:
    print_header("DEPARTURE LOG  (averaged over replications)")
    rows = []
    for r in agg["runs"]:
        rows.append([
            r["line"],
            {"down": "dn", "up": "up"}.get(r.get("direction", "down"), "?"),
            _clock(r["scheduled"]),
            f"{r['departure']:5.2f}",
            f"{r['seats']:.1f}",
            f"{r['boarded']:.1f}",
            f"{r['load']:.0%}",
            f"{r['waiting_after']:.1f}",
            f"{r['late_on_board']:.1f}",
        ])
    print(_table(
        ["line", "dir", "sched", "departs", "seats", "boarded", "load", "left", "late"],
        rows))
    print("  dir: dn = downhill stop (serves Admin/NA-UC/YIA), up = uphill stop")
    print("  (upper colleges only, carries nobody in this model);")
    print("  departs = actual departure in minutes after the hour (17.35 = :17:21);")
    print("  left = students still queued when the bus left; "
          "late = boarded students who reach class after :30.")


def print_validation(agg: dict, observed: Sequence[tuple]) -> None:
    """Compare the simulated left-behind counts with the field record.

    Only the downhill-stop departures are compared: the uphill stop serves a
    different passenger stream (upper colleges), so its counts are not the
    queue this model represents.
    """
    print_header("VALIDATION AGAINST THE FIELD RECORD (downhill stop only)")
    sim = {(r["line"], round(r["scheduled"], 3)): r for r in agg["runs"]}
    rows = []
    obs_total = 0
    sim_total = 0.0
    skipped_up = 0
    skipped_inferred = 0
    for minute, line, direction, left, source in observed:
        if direction == "up":
            skipped_up += 1
            continue
        if source != "observed":
            skipped_inferred += 1
            continue
        run = sim.get((line, round(minute, 3)))
        if run is None:
            continue
        obs_total += left
        sim_total += run["waiting_after"]
        rows.append([
            _clock(minute),
            f"{line}",
            f"{left:d}",
            f"{run['waiting_after']:.1f}",
            f"{run['waiting_after'] - left:+.1f}",
        ])
    print(_table(["departs", "line", "observed", "simulated", "diff"], rows))
    print(f"  students left at the stop: observed {obs_total}, "
          f"simulated {sim_total:.1f}")
    excluded = []
    if skipped_up:
        excluded.append(f"{skipped_up} uphill calls")
    if skipped_inferred:
        excluded.append(f"{skipped_inferred} inferred departure")
    if excluded:
        print(f"  ({' and '.join(excluded)} excluded: different queue / "
              f"not observed)")
    print("  A student left at the stop is one still queued when the bus")
    print("  departs; it is not a capacity refusal (the buses arrive with")
    print("  12-45 free seats).  The model matches the total but not each")
    print("  bus.  Passengers who arrive after :22 still reach class late")
    print("  rather than being stranded, except New Asia/United passengers")
    print("  after the :24 Line 4, which no later downhill run serves.")


def print_scenario_table(aggs: Sequence[dict]) -> None:
    print_header("SCENARIO COMPARISON  (paired replications, 95% CI)")
    base = aggs[0]
    rows = []
    for a in aggs:
        n = min(len(a["results"]), len(base["results"]))
        d_w = [a["results"][i]["mean_wait"] - base["results"][i]["mean_wait"]
               for i in range(n)]
        d_t = [a["results"][i]["tardy_prob"] - base["results"][i]["tardy_prob"]
               for i in range(n)]
        d_wait = statistics.fmean(d_w) if d_w else math.nan
        d_tardy = statistics.fmean(d_t) if d_t else math.nan
        # paired half-width: the spread of the per-replication differences
        hw_tardy = _estimate(d_t).halfwidth
        rows.append([
            a["scenario"][:30],
            str(a["mean_wait"]),
            f"{d_wait:+.2f}",
            f"{a['tardy_prob'].mean:.1%}",
            f"{a['tardy_prob'].halfwidth:.1%}",
            f"{d_tardy:+.1%}",
            f"{hw_tardy:.1%}",
            f"{a['by_dest']['Admin']['tardy'].mean:.1%}",
            f"{a['by_dest']['NA/UC']['tardy'].mean:.1%}",
            f"{a['by_dest']['YIA']['tardy'].mean:.1%}",
            str(a["mean_total"]),
        ])
    print(_table(
        ["scenario", "wait", "d_wait", "P(tardy)", "+/-", "d_tardy", "+/-",
         "Admin", "NA/UC", "YIA", "total time"],
        rows))
    print("  d_wait / d_tardy = paired difference from the first scenario "
          "(base);")
    print("  the +/- columns are the marginal CI of P(tardy) and the paired "
          "CI of d_tardy.")


def print_sweep(rows: Sequence[dict]) -> None:
    print_header("SENSITIVITY: SHIFTING THE :17 LINE 7 RUN")
    out = []
    for r in rows:
        out.append([
            f"{r['delta']:+.0f}",
            _clock(r["l7_time"]),
            f"{r['wait']:.2f}",
            f"{r['tardy']:.1%}",
            f"{r['yia_tardy']:.1%}",
            f"{r['admin_tardy']:.1%}",
            f"{r['nauc_tardy']:.1%}",
            f"{r['late_n']:.1f}",
        ])
    print(_table(
        ["shift", "L7 time", "wait", "P(tardy)", "YIA", "Admin", "NA/UC", "late n"],
        out))
    print("  shift is in minutes relative to the current :17 departure "
          "(negative = earlier).")


def run_sensitivity(reps: int = DEFAULT_REPS, seed: int = DEFAULT_SEED) -> None:
    """The two one-at-a-time sensitivities quoted in section 6 of the report.

    (a) demand level: every Poisson rate multiplied by 0.8 / 1.0 / 1.6;
    (b) running time of the slow lines (4 and 7) to the Administration
        Building: 6.5 / 8.5 / 11.0 min.  Those runs continue to S.H. Ho, so
        the same difference is applied to their YIA leg (8.5 min to Admin
        corresponds to the observed 12.0 min to YIA), i.e. the whole slow ride
        is stretched, not only its first half.

    Every cell is evaluated for the baseline and for the recommended policy.
    """
    rows = []
    print_header("SENSITIVITY: DEMAND LEVEL AND SLOW-LINE RUNNING TIME")
    for scale in (0.8, 1.0, 1.6):
        base = run_replications(scaled_config(scale=scale), reps, seed)
        pol = run_replications(retime_policy(scaled_config(scale=scale)), reps, seed)
        rows.append([
            f"x{scale:.1f}",
            f"{base['tardy_prob'].mean:.1%}",
            f"{pol['tardy_prob'].mean:.1%}",
            f"{(pol['tardy_prob'].mean - base['tardy_prob'].mean) * 100:+.1f}",
            f"{base['mean_wait'].mean:.2f}",
            f"{pol['mean_wait'].mean:.2f}",
        ])
    print(_table(
        ["demand", "P(late) base", "P(late) policy", "diff pp",
         "wait base", "wait policy"], rows))
    print("  demand scale multiplies every 1-minute Poisson rate; "
          "x1.6 is 115 students a morning.")

    admin_keys = (("L4", "Admin"), ("L7", "Admin"))
    yia_keys = (("L4", "YIA"), ("L7", "YIA"))
    saved = {k: TRAVEL_SPECS[k] for k in admin_keys + yia_keys}
    rows = []
    try:
        for median in (6.5, 8.5, 11.0):
            for k in admin_keys:
                TRAVEL_SPECS[k] = TravelSpec(median, saved[k].cv)
            for k in yia_keys:
                TRAVEL_SPECS[k] = TravelSpec(median + HOP_SPEC.median, saved[k].cv)
            base = run_replications(scaled_config(), reps, seed)
            pol = run_replications(retime_policy(scaled_config()), reps, seed)
            rows.append([
                f"{median:.1f} -> {median + HOP_SPEC.median:.1f}",
                f"{base['tardy_prob'].mean:.1%}",
                f"{pol['tardy_prob'].mean:.1%}",
                f"{(pol['tardy_prob'].mean - base['tardy_prob'].mean) * 100:+.1f}",
                f"{base['mean_wait'].mean:.2f}",
                f"{pol['mean_wait'].mean:.2f}",
            ])
    finally:
        TRAVEL_SPECS.update(saved)
    print(_table(
        ["slow ride Admin -> YIA", "P(late) base", "P(late) policy", "diff pp",
         "wait base", "wait policy"], rows))
    print("  Lines 4 and 7 to Admin and onward to S.H. Ho; "
          "8.5 -> 12.0 is the observed case.")


# =============================================================================
# 8.  SCENARIOS  (the A/B experiments)
# =============================================================================
def scenario_base() -> SimConfig:
    return baseline_config()


def scenario_line7_early(delta: float = -5.0, name: str | None = None) -> SimConfig:
    """Decision lever 2.2: pull the :17 Line 7 run earlier (default 5 min)."""
    cfg = baseline_config()
    shift_run(cfg, "L7", at=17.0, delta=delta)
    cfg.name = name or f"L7 :17 -> :{int(17 + delta):02d}"
    return cfg


def scenario_l7_and_l3_early() -> SimConfig:
    """Lever 2.2 combined: move the :17 Line 7 and the next Line 3 earlier."""
    cfg = baseline_config()
    shift_run(cfg, "L7", at=17.0, delta=-4.0)
    # the Line 3 run nearest :15 (either :14 in the proposal or :16 observed)
    l3 = min(cfg.schedule.get("L3", [15.0]), key=lambda t: abs(t - 15.0))
    shift_run(cfg, "L3", at=l3, delta=-2.0)
    cfg.name = "L7 -> :13, L3 -2 min"
    return cfg


def scenario_express_at_17() -> SimConfig:
    """Lever 2.3 (data-driven): keep the :17 slot but make it an express.

    The observed :17 Line 7 is only 2-3 minutes too late for YIA because it
    takes the slow path; running the same time slot as an express removes both
    the lateness and the slow ride.
    """
    cfg = baseline_config()
    remove_run(cfg, "L7", at=17.0)
    add_run(cfg, "L7X", at=17.0)
    cfg.name = "express at :17 (same slot)"
    return cfg


def scenario_fill_gap() -> SimConfig:
    """Reallocate the deadhead :29 uphill Line 3 to a :20 downhill run.

    In the field record the :29 Line 3 is running uphill and carries nobody
    from the downhill stop; the last downhill departure that reaches a
    classroom on time is :24, and after the :24 Line 4 no remaining downhill
    run serves New Asia/United at all (the :18 and :26 Line 8 calls run
    uphill).  This scenario moves that bus to where the downhill queue is.

    The run to remove is the last *uphill* Line 3 call, not the last Line 3
    call: the :34 run is downhill and removing it would strand the queue.
    """
    cfg = baseline_config()
    uphills = [t for t in cfg.schedule.get("L3", [])
               if cfg.directions.get(("L3", round(t, 3))) == "up"]
    if not uphills:
        raise ValueError(
            "scenario_fill_gap needs the observed record (a Line 3 uphill "
            "call to move); run with --data observed")
    remove_run(cfg, "L3", at=max(uphills))
    add_run(cfg, "L3", at=20.0)
    cfg.name = "uphill L3 :29 -> :20 down"
    return cfg


def scenario_retime_deadheads() -> SimConfig:
    """Reallocate the two uphill Line 3 runs to downhill coverage.

    In the field record the uphill Line 3 runs (:07 and :29) stop at the upper
    stop and carry none of our passengers.  Re-timing them to :12 and :21
    closes the two ten-minute gaps down the hill (:06->:16 and :24->:34)
    without adding a bus.  (Observed-data scenario.)
    """
    return retime_policy(baseline_config())


def scenario_express() -> SimConfig:
    """Lever 2.3: turn the :17 Line 7 into a Shaw-originating express run.

    The express bus leaves at :10, is empty at Shaw (full capacity) and runs
    the fast direct path to Admin / S.H. Ho, so YIA passengers avoid both the
    late departure and the slow path.
    """
    cfg = baseline_config()
    remove_run(cfg, "L7", at=17.0)
    add_run(cfg, "L7X", at=10.0)
    cfg.name = "express L7X @ :10"
    return cfg


def scenario_per_destination_queue() -> SimConfig:
    """Lever 2.1: separate destination queues instead of one FCFS line.

    Each destination has its own line and the boarding officer alternates
    between lines (round-robin), so the Admin line - 55% of demand - can no
    longer fill a bus on its own.
    """
    cfg = baseline_config()
    cfg.discipline.queue_mode = "per_destination"
    cfg.name = "destination queues"
    return cfg


def scenario_selective_admin() -> SimConfig:
    """Lever 2.1: Admin students skip the slow :00/:02 buses.

    Only 25% of Admin-bound students board the first bus; the rest hold for a
    fast Line 3/8 (up to 6 minutes), which is intended to leave early capacity
    for NA/UC passengers.
    """
    cfg = baseline_config()
    cfg.discipline.board_first_prob["Admin"] = 0.25
    cfg.name = "selective Admin boarding"
    return cfg


def scenario_reallocate() -> SimConfig:
    """Capacity reallocation: move the :00 Line 7 run (empty, before the rush)
    to a :09 express run, i.e. use the same bus where the queue actually is.
    """
    cfg = baseline_config()
    remove_run(cfg, "L7", at=0.0)
    add_run(cfg, "L7X", at=9.0)
    cfg.name = "reallocate L7 :00 -> L7X :09"
    return cfg


def scenario_bundle() -> SimConfig:
    """Promising combination: reallocate the wasted :00 run to a :09 express
    and move the :17 run to :15 (covers the spike, still catches late arrivals).
    """
    cfg = baseline_config()
    remove_run(cfg, "L7", at=0.0)
    add_run(cfg, "L7X", at=9.0)
    shift_run(cfg, "L7", at=17.0, delta=-2.0)
    cfg.name = "realloc + L7 -> :15"
    return cfg


def scenario_no_transfer() -> SimConfig:
    """Lever 2.1 (transfer question): no YIA passenger accepts Line 8."""
    cfg = baseline_config()
    cfg.discipline.yia_transfer_prob = 0.0
    cfg.name = "YIA never transfers"
    return cfg


SCENARIOS: dict[str, Callable[[], SimConfig]] = {
    "base": scenario_base,
    "s1_l7_early": scenario_line7_early,
    "s2_l7_l3_early": scenario_l7_and_l3_early,
    "s3_express": scenario_express,
    "s4_express_17": scenario_express_at_17,
    "s5_fill_gap": scenario_fill_gap,
    "s6_retime_deadheads": scenario_retime_deadheads,
    "s6_per_dest": scenario_per_destination_queue,
    "s7_selective_admin": scenario_selective_admin,
    "s8_reallocate": scenario_reallocate,
    "s9_bundle": scenario_bundle,
    "s10_no_transfer": scenario_no_transfer,
}


# =============================================================================
# 9.  CSV EXPORT (optional, for the report package)
# =============================================================================
def _csv(value: float | None, spec: str = ".4f") -> str:
    """Format a number for CSV, writing an empty cell instead of 'nan'/'inf'."""
    if value is None or not math.isfinite(value):
        return ""
    return format(value, spec)


def export_csv(aggs: Sequence[dict], outdir: str) -> None:
    """Write the per-replication data behind the report tables."""
    os.makedirs(outdir, exist_ok=True)
    rep_path = os.path.join(outdir, "replications.csv")
    with open(rep_path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["scenario", "rep", "n_arrivals", "n_served",
                         "mean_wait", "median_wait", "p90_wait", "mean_total",
                         "tardy_prob", "late_raw", "late_n",
                         "admin_tardy", "nauc_tardy", "yia_tardy"])
        for agg in aggs:
            for i, r in enumerate(agg["results"]):
                writer.writerow([
                    agg["scenario"], i, r["n_arrivals"], r["n_served"],
                    _csv(r["mean_wait"]), _csv(r["median_wait"]),
                    _csv(r["p90_wait"]), _csv(r["mean_total"]),
                    _csv(r["tardy_prob"], ".6f"), _csv(r["late_raw"], ".6f"),
                    r["late_n"],
                    _csv(r["by_dest"]["Admin"]["tardy"]),
                    _csv(r["by_dest"]["NA/UC"]["tardy"]),
                    _csv(r["by_dest"]["YIA"]["tardy"]),
                ])

    base = aggs[0]
    run_path = os.path.join(outdir, "departures_baseline.csv")
    with open(run_path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["line", "scheduled", "departure", "seats",
                         "boarded", "load", "waiting_after", "late_on_board",
                         "mean_wait"])
        for r in base["runs"]:
            writer.writerow([r["line"], f"{r['scheduled']:.2f}",
                             _csv(r["departure"]), _csv(r["seats"], ".1f"),
                             _csv(r["boarded"], ".2f"), _csv(r["load"]),
                             _csv(r["waiting_after"], ".2f"),
                             _csv(r["late_on_board"], ".2f"),
                             _csv(r["mean_wait"])])

    itv_path = os.path.join(outdir, "intervals_baseline.csv")
    with open(itv_path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["interval", "arrivals", "mean_queue", "peak_queue",
                         "buses", "boarded", "berth_busy", "load", "mean_wait"])
        for itv in base["intervals"]:
            writer.writerow([
                itv["label"], _csv(itv["arrivals"].mean, ".2f"),
                _csv(itv["mean_q"].mean, ".3f"), _csv(itv["peak_q"].mean, ".2f"),
                _csv(itv["departures"].mean, ".2f"),
                _csv(itv["boarded"].mean, ".2f"),
                _csv(itv["busy"].mean), _csv(itv["util"].mean),
                _csv(itv["mean_wait"].mean),
            ])

    print(f"\n  CSV written to {outdir}: {os.path.basename(rep_path)}, "
          f"{os.path.basename(run_path)}, {os.path.basename(itv_path)}")


# =============================================================================
# 10.  COMMAND LINE
# =============================================================================
def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Simulation of the Shaw College downhill shuttle at the morning peak.")
    parser.add_argument("--reps", type=int, default=DEFAULT_REPS,
                        help=f"replications per scenario (default {DEFAULT_REPS})")
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED,
                        help="master seed; scenarios share it for common random numbers")
    parser.add_argument("--scenario", default="all",
                        help="scenario key, or 'all' (default). See SCENARIOS.")
    parser.add_argument("--sweep", action="store_true",
                        help="sweep the Line 7 :17 departure offset from -8 to +2 min")
    parser.add_argument("--sensitivity", action="store_true",
                        help="demand-level and slow-line running-time sweeps "
                             "(the two one-at-a-time analyses in section 6)")
    parser.add_argument("--csv", metavar="DIR", default=None,
                        help="write replications/departures/intervals CSV files here")
    parser.add_argument("--detail", action="store_true",
                        help="print the full baseline report (default when one scenario)")
    parser.add_argument("--data", choices=("auto", "assumed", "observed"),
                        default="auto",
                        help="baseline inputs: 'observed' reads data/observed_*.csv "
                             "(default: observed when those files exist)")
    parser.add_argument("--data-dir", default="data",
                        help="directory holding the observed CSV files")
    parser.add_argument("--up-policy", choices=("strict", "any"), default="strict",
                        help="how to read the observed uphill runs: 'strict' = "
                             "they only serve NA/UC (default), 'any' = they can "
                             "carry any destination")
    args = parser.parse_args(argv)

    if args.reps < 1:
        parser.error("--reps must be at least 1")

    # Resolve the data directory: the package is meant to be run from its own
    # folder, but the figures (and a grader) may be run from elsewhere.
    data_dir = args.data_dir
    if not os.path.isdir(data_dir):
        alt = os.path.join(os.path.dirname(os.path.abspath(__file__)), data_dir)
        if os.path.isdir(alt):
            data_dir = alt
    observed_available = os.path.exists(
        os.path.join(data_dir, "observed_arrivals.csv"))
    if args.data == "auto":
        mode = "observed" if observed_available else "assumed"
    else:
        mode = args.data
    if mode == "observed" and not observed_available:
        parser.error(f"no observed data in '{data_dir}'")
    configure_data_source(mode, data_dir, args.up_policy)

    if args.scenario == "all":
        keys = list(SCENARIOS)
    else:
        if args.scenario not in SCENARIOS:
            parser.error(f"unknown scenario '{args.scenario}'. "
                         f"Choose from: {', '.join(SCENARIOS)}")
        keys = [args.scenario]

    print_header("SHAW COLLEGE DOWNHILL SHUTTLE -- MORNING PEAK SIMULATION")
    print(f"  replications : {args.reps}    seeds : {args.seed}..{args.seed + args.reps - 1}")
    print(f"  clock        : minutes after the hour (0 = :00, 30 = :30 class start)")
    print(f"  data source  : {mode}"
          + ("  (data/observed_*.csv)" if mode == "observed" else "  (proposal assumptions)"))
    print(f"  scenarios    : {', '.join(keys)}")

    base_cfg = SCENARIOS[keys[0]]()
    print_input_summary(base_cfg)

    aggs: list[dict] = []
    for key in keys:
        try:
            cfg = SCENARIOS[key]()
        except ValueError as exc:
            print(f"\n  [{key}] skipped: {exc}")
            continue
        agg = run_replications(cfg, args.reps, args.seed)
        agg["key"] = key
        aggs.append(agg)
        print(f"\n  [{key}] done: {agg['n_arrivals'].mean:.1f} arrivals, "
              f"mean wait {agg['mean_wait'].mean:.2f} min, "
              f"P(tardy) {agg['tardy_prob'].mean:.1%}")

    # Detailed report for the baseline (or for the single scenario requested).
    detail = args.detail or len(keys) == 1
    if detail:
        print_header(f"BASELINE DETAIL -- {aggs[0]['scenario']}")
        print_kpi(aggs[0])
        print_intervals(aggs[0])
        print_runs(aggs[0])
    else:
        print_kpi(aggs[0])

    if len(aggs) > 1:
        print_scenario_table(aggs)

    if mode == "observed":
        _, observed_departures = load_observed(data_dir)
        print_validation(aggs[0], observed_departures)

    if args.sweep:
        sweep_rows = []
        for delta in range(-8, 3):
            cfg = scenario_line7_early(float(delta), name=f"L7 {delta:+d}")
            agg = run_replications(cfg, args.reps, args.seed)
            sweep_rows.append({
                "delta": delta,
                "l7_time": 17.0 + delta,
                "wait": agg["mean_wait"].mean,
                "tardy": agg["tardy_prob"].mean,
                "late_n": agg["late_n"].mean,
                "yia_tardy": agg["by_dest"]["YIA"]["tardy"].mean,
                "admin_tardy": agg["by_dest"]["Admin"]["tardy"].mean,
                "nauc_tardy": agg["by_dest"]["NA/UC"]["tardy"].mean,
            })
        print_sweep(sweep_rows)

    if args.sensitivity:
        try:
            run_sensitivity(args.reps, args.seed)
        except ValueError as exc:
            print(f"\n  sensitivity skipped: {exc}")

    if args.csv:
        export_csv(aggs, args.csv)

    print("\nDone.\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
