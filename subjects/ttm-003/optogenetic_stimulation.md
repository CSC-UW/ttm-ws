---
title: TTM-003 optogenetic stimulation (2026-10-16, the two 48 h recordings and the SD recording)
updated: 2026-11-10
---

# TTM-003 optogenetic stimulation

## The two sessions of 2026-10-16

Two short Open Ephys sessions on `/Volumes/tetrode/TTM3/`, recorded on
Record Node 102 with the IMU rig (streams `IMU_port_A`, `acquisition_board`,
`memory_usage`; GUI 1.1.0, Acquisition Board plugin 2.0.0). Both
`structure.oebin` files carried the blank-channel-name bug and were repaired
on 2026-10-21 (`docs/developer_notes/openephys_blank_channel_names.md`).
The laser TTL is line 1 of the acquisition-board TTL events; line 2 holds
one sub-millisecond toggle per session that coincides with a line-1 edge
(crosstalk, ignored).

| Experiment | Session | Duration | Trains |
|---|---|---|---|
| `TTM-003-OPTO1` | `2026-10-16_14-06-44` | 32.0 min | 5 x pattern A, 2 x pattern B |
| `TTM-003-OPTO2` | `2026-10-16_14-44-22` | 20.6 min | 3 x pattern B, 2 x pattern A |

## Hand log (Graham Findlay, recorded 2026-10-21)

Verbatim from the experimenter. BC = behaviour change, NR = neural
response. The structured copy that scripts read is `stimulation_log.toml`.

```
# Recording 2026-10-16_14-06-44

## Pulse pattern A: 200ms laser on, 1/s, for 120s.

1. Laser level 4.0 (0.5 mW intensity), delivered at ~1m30s. Subject awake. No obvious behavior change (BC) or neural response (NR).
2. Laser level 4.1 (0.55 mW), ~5m. Awake. No BC, maybe NR.
3. Laser level 4.2 (4.2 mW), ~9m. Awake. No BC, clear NR.
4. Laser level 4.2 (4.2 mW), ~18m. Drowsy. No BC, clear NR.
5. Laser level 4.2 (4.2 mw), ~21m. Drowsy. No BC, clear NR.

## Pulse pattern B: 50ms laser on, 3/s, for 120s.

6. Laser level 4.5 (9.8 mW), ~26m. Awake. No BC, clear NR.
7. Laser level 4.5 (9.8 mW), ~29m. Awake. No BC, clear NR.

# Recording 2026-10-16_14-44-22

## Pulse pattern B (see above)

1. Laser level 4.5 (9.8 mW), ~1m. Awake. No BC, clear NR.
2. Laser level 4.5 (9.8 mW), ~4m. Drowsy. No BC, clear NR.

## Pulse pattern A (see above)

3. Laser level 4.2 (4.2 mW), ~8m30s. Drowsy. No BC, clear NR.
4. Laser level 4.2 (4.2 mw), ~11m30s. Drowsy. No BC, clear NR.
5. Laser level 4.5 (9.8 mW), ~15m. Drowsy. No BC, clear NR.
```

## What the TTL record says

`scripts/stim_trains.py` groups the laser TTL pulses into trains and joins
them, in order, with the hand log; the result is
`results/stimulation_trains.csv` (one row per train) and
`results/stimulation_pulses_<session>.csv` (one row per pulse, seconds from
the first acquisition-board sample). Every train in the hand log has a TTL
train at the logged time (all twelve onsets within 5 s of the estimates).
Measured pulse parameters differ from the nominal ones:

| Pattern | Nominal | Measured (TTL) |
|---|---|---|
| A | 200 ms, 1 Hz, 120 s | 207 ms pulses, 1004 ms period (0.996 Hz), 118 pulses over 118 s |
| B | 50 ms, 3 Hz, 120 s | 64 ms pulses, 349.5 ms period (2.86 Hz), 355 pulses over 124 s |

Each train is preceded (by 0.4 s for pattern A, within the first period for
pattern B) by two to five sub-millisecond toggles on the laser line; the
scripts drop them (`glitch` column) and they are not counted above.

The fifth train of `2026-10-16_14-44-22` was hand-logged as pattern A at
laser level 4.5, but its TTL pulses are pattern B (355 x 64 ms at 2.86 Hz).
The log entry was corrected to B on 2026-10-26; the CSV carries both
`logged_pattern` and `ttl_pattern`, which now agree for every train.

## The 48 h recording (2026-10-20_09-02-12)

No train-by-train hand log was kept. The protocol as run, which is what the
TTL is expected to show (`expected` in `stimulation_log.toml`): pattern A
(200 ms on, 1 pulse/s), 60 pulses per train, one train every 2 h, at laser
level 4.5 (9.8 mW). The level was set by mistake: the intended level was
4.2 (4.2 mW), the level of the clear pattern-A responses on October 16, and
the error was caught after the recording (Graham Findlay, 2026-10-23). The
power may fatigue or damage the driven cells if they are pushed too hard;
whether it did is a question for the per-block tables.

What the TTL recorded (`results/stimulation_blocks_2026-10-20_09-02-12.csv`):
44 trains. Trains 1 to 4 (58 pulses each) at 0.45, 1.98, 4.33 and 5.96 h;
trains 5 to 23 between 7.69 and 8.09 h (16:43 to 17:08) are single pulses
and short runs from manual tests while the laser was not connected to the
animal, and train 24 at 17:09:28, a full 60-pulse train, did not reach the
animal either (no evoked volley, no suppression on TT6, TT8 or TT12; the
fifth delivered train is the one at 17:11). Trains 25 to 44 are the 60-pulse
trains every 2.000 h from 8.15 h to 46.15 h. The `not_delivered` window of
7.6 h to 8.13 h in the log marks trains 5 to 24 as not delivered, so 24
trains were delivered. All real pulses measure 207 ms at 0.995 Hz.

## The second 48 h recording (2026-11-03_09-01-38)

No train-by-train hand log either. The protocol as run
(`expected` in `stimulation_log.toml`): pattern C (50 ms on, 1 pulse/s,
20 pulses per train), one train every 20 min for the whole recording, at
about 0.3 mW (Graham Findlay, 2026-11-05). On October 16 pattern A at
0.5 mW gave no visible response and at 0.55 mW maybe one.

What the TTL recorded (`results/stimulation_blocks_2026-11-03_09-01-38.csv`):
145 trains of 20 pulses, every one pattern C, with no sub-millisecond
toggles before them. The median pulse per train is 62.9 to 64.0 ms, the
64 ms that pattern B's nominal 50 ms pulses measured on October 16, at a
1004 ms period (0.996 Hz). Trains 2, 4, 24, 55 and 82 each hold one pulse
of 77 to 78 ms (`anomalous`). Trains start every 1200 s from 09:01:57 on
November 3, except one interval of 1061 s between trains 87 and 88
(13:41:58 to 13:59:39 on November 4), and the last starts at 08:59:40 on
November 5. No `not_delivered` window is entered, so all 145 trains count
as delivered; whether the light reached the animal has not been checked,
as it was for TTM-003-48H's train 24 with `opto_blocks.py`.

## The sleep deprivation recording (2026-11-07_09-29-59)

No hand log. It has no entry in `stimulation_log.toml`, which lists
trains: its pulses come singly, at least 2 s apart. Laser pulses on TTL
line 1 (20 ms) and shams on line 3 (10 ms) ran in the recording's first
and last hour (`scripts/sd_events.py`,
`results/sd_events_2026-11-07_09-29-59.*` and the `TTM-003-SD1`
manifest). The laser power was 0.14 mW (experimenter, 2026-11-10), less
than half the second 48 h recording's 0.3 mW; the laser level is not
recorded here. From 09:00 to 09:30, before the recording started, the
experimenter tested pulse levels (experimenter, 2026-11-10); those
pulses are not in the recording.
