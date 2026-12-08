---
title: The headstage IMU stream
updated: 2026-12-08
status: needs_verification
---

Every acquisition of subjects TTM-002 and TTM-003 (archive folders `TTM2/`
and `TTM3/`) has a stream from the inertial measurement unit on the
headstage, `Acquisition_Board-101.IMU_port_A`, written by the Open Ephys
Acquisition Board plugin 2.0.0. The rig is a third-generation Open Ephys
acquisition board with the OEPS-6571 headstage. TTM-001's acquisitions
(`TTM1/`) have no such stream. `ttm.imu` reads it and `ttm-imu` writes it
to `<session>.imu.zarr`; this note records how the stream behaves. Numbers
are from TTM-003's 48 h recording, TTM-003-48H (acquisition
`TTM3/2026-10-20_09-02-12`, manifest
`subjects/ttm-003/experiments/TTM-003-48H.toml`), unless another recording
is named.

## Channels

Eighteen int16 channels at 100 Hz. The settings call the device "the BNO
device"; the channels, their scales and the frame layout match the Bosch
BNO055's output registers. The chip fuses its gyroscope, accelerometer and
magnetometer on board, and only the fused outputs are recorded:

| channels | content | scale (`bit_volts`) |
|---|---|---|
| Eul-Y, Eul-R, Eul-P | heading (yaw), roll, pitch | 0.0625 deg |
| Quat-W, Quat-X, Quat-Y, Quat-Z | orientation quaternion | 2^-14 |
| Acc-X, Acc-Y, Acc-Z | linear acceleration, gravity removed by the chip | 0.01 m/s^2 |
| Grav-X, Grav-Y, Grav-Z | gravity vector | 0.01 m/s^2 |
| Temp | chip temperature | 1 deg C |
| Cal-Mag, Cal-Acc, Cal-Gyr, Cal-Sys | calibration status, 0 to 3 | 1 |

There is no raw gyroscope, accelerometer or magnetometer channel. The
quaternion has the finest resolution: one count is a rotation of about
0.007 deg. Temperature has 1 deg C steps and spans 30 to 37 deg C over the
48 h.

## Timing

`timestamps.npy` is on the neural stream's clock, but consecutive
timestamps differ by 5.2 to 14.6 ms (0.1 and 99.9 percentiles) instead of
10 ms. `sample_numbers.npy` is the IMU's own counter and has no gaps. A
least-squares line through the timestamps against the counter gives
100.00000004 Hz, every timestamp lies between 1.04 ms before and 4.31 ms
after the line, and there is no drift across the 48 h. `ttm.imu` therefore
times each sample by that line and places it on the session timeline the
way the neural stream is placed. The slice table (`slice_table.csv`, one
row per recorded segment) gives each segment's first neural timestamp,
`oe_t_start`, and its start on the session timeline, `t_start`; a sample's
session time is `t_start + (fitted timestamp - oe_t_start)`. The first IMU
sample falls at session time 2.2 ms.

SpikeInterface reads the stream
(`read_openephys(folder, stream_name="Record Node 102#Acquisition_Board-101.IMU_port_A")`,
gains equal to `bit_volts`), but times it by its sample numbers divided by
100: 28.340 s for the first sample, whose timestamp is 28.355 s, while the
first neural timestamp is 28.353 s. In TTM-003-SD1, a 5 h recording made
during sleep deprivation, the first sample's number over 100 is 21.6 ms
before its timestamp. Neither the sample number over 100 nor the timestamp
is session time until the mapping above is applied.

## Repeated quaternions

4.8% of samples repeat the previous sample's quaternion exactly (`stale`
in the store). The repeats come in runs: 88% of runs are a single sample,
12% last 2 to 9 samples, and 381 runs last 10 to 46 samples. Single
repeats recur every 5 samples (the flag's autocorrelation is 0.39 at a lag
of 5 samples and 0.32 at 10, and below 0.14 at the other lags up to 10),
which puts lines at 20 and 40 Hz in an angular speed computed sample by
sample. Some of the longer runs may be a head that is still to within the
quaternion's resolution. In `imu_movement.zarr` a bin's angular speed is
the rotation between consecutive quaternions summed over the bin's five
samples and divided by its 50 ms, so a single repeated sample adds nothing
and the next step carries its rotation.

The repeats keep time with the 20.04 to 20.09 Hz bursts on the
tetrodes: on TTM-003-SD1, 0.80 of the repeats fall 580 to 630 frames
after a burst on `ttm.imu`'s line, where 0.65 of the samples repeat
against 0.006 elsewhere, and TTM-003-48H's first 2 h show the same
window (`investigations/periodic-signals/`, "Both signals keep time with
the headstage IMU"). The BNO055 reads its magnetometer at 20 Hz in its
fusion modes that use it; conjecture: a read that falls during that
measurement returns the previous output, and the bursts are the
measurement.

## Linear acceleration and the synthetic EMG

The comparisons below use the synthetic EMG of `ttm-emg`, its
`per_window` estimator: the mean pairwise correlation of 300 to 600 Hz
activity across one channel on each of three tetrodes, high when the
muscles of the head and neck are active. Sleep-like windows are the 30 s
windows in the top quarter of mean delta power across tetrodes
(`delta.idelta.zarr`, `ttm-swa`) and the bottom quarter of synthetic EMG;
active windows are the top tenth of synthetic EMG. Both exclude 23.9 to
29.0 h, which covers the sleep deprivation by novel objects (23.96 to
28.96 h after the recording started).

In the 759 sleep-like windows the mean linear-acceleration vector has a
median length of 0.099 m/s^2, against a median RMS of 0.108 m/s^2 for the
vector about that mean. Whatever its source, a constant offset that size
inflates the RMS of a nearly still head, so `imu_movement.zarr` takes the
RMS about a 1 s running mean instead. A guess at the source: 0.1 m/s^2 is
what gravity would leak into the output through about 0.6 deg of error in
the chip's tilt estimate.

| measure | sleep-like median | active median | ratio |
|---|---|---|---|
| angular speed (rad/s) | 0.050 | 1.29 | 26 |
| linear acceleration RMS about its 1 s mean (m/s^2) | 0.096 | 1.41 | 15 |

Over the whole 48 h, deprivation included, the Spearman correlation with
the synthetic EMG is 0.76 for angular speed and 0.78 for linear
acceleration RMS in 1 s bins, 0.84 and 0.85 in 10 s bins, and 0.90 and
0.91 in 60 s bins.

In the sleep-like windows the quaternion also carries an oscillation
whose peak frequency varies from window to window between 2.6 and 3.9 Hz
(5 and 95 percentiles, median 3.4 Hz), with harmonics near 7 and 10.5 Hz
and an amplitude of about 0.1 to 0.3 deg. Breathing would explain it, but
that is conjecture: it has not been compared with any independent
respiratory signal.

## Calibration channels

The plugin splits the BNO055's calibration status byte into four
channels, taking bits `2i+1:2i` for channel `i` and naming channels 0 to 3
Mag, Acc, Gyr and Sys
([AcqBoardONI.cpp line 382](https://github.com/open-ephys-plugins/acquisition-board/blob/v2.0.0/Source/devices/oni/AcqBoardONI.cpp#L382)
for the names,
[lines 2055 to 2061](https://github.com/open-ephys-plugins/acquisition-board/blob/v2.0.0/Source/devices/oni/AcqBoardONI.cpp#L2055-L2061)
for the bits). That is the register layout in Bosch's datasheet (SYS bits
7:6, GYR 5:4, ACC 3:2, MAG 1:0). The byte reaches the plugin from the
board's firmware, whose source is not public. ONIX, Open Ephys's other
acquisition system, documents the same BNO055 device
([bno055.rst](https://github.com/open-ephys/onix-docs/blob/2c71c5a/source/Hardware%20Guide/Datasheets/bno055.rst))
and lists the four fields in the reverse order, which may only be a matter
of how the list is drawn.

The recorded values do not fit the labels. Cal-Acc is 3 and Cal-Gyr is 0
at every sample of the 48 h, from the first. According to Bosch the
gyroscope calibrates after a few seconds in one stable position, and the
accelerometer needs six stable positions, one with each axis
perpendicular to gravity. The following is conjecture: a mouse that
sleeps for hours keeps its head still long enough for the gyroscope, and
cannot turn the headstage through six positions for the accelerometer,
so the values would fit the two labels exchanged. Bosch's note that the
accelerometer is factory calibrated (below) could explain Cal-Acc reading
3 from the start, but not a gyroscope that never calibrates.

Cal-Mag is 3 in 94% of the seconds in the top tenth of angular speed, 4%
of those in the stillest quarter, and 97% of the time from 23.9 to 29.0 h.
Cal-Sys is 0 whenever Cal-Mag is 0 and in 73% of the samples where
Cal-Mag is 1. The data do not show whether Mag and Sys are exchanged as
well.

The chip calibrates continuously in the background, which cannot be
turned off, and Bosch's calibration steps apply after every power-on
reset. The plugin's source has no code that reads, saves or restores the
calibration offsets. According to ONIX's documentation of the device's
firmware, the chip runs in NDOF mode (full fusion with the magnetometer);
that the third-generation board does the same is an inference from its
identical frame layout, scales and rate. The Open Ephys wiki's
[IMU-Data page](https://github.com/open-ephys/wiki/wiki/IMU-Data) quotes
Bosch: the accelerometer is factory calibrated, so calibrating it is not
mandatory; the magnetometer must be calibrated after every power-on,
which in NDOF mode happens from ordinary movement.

A bench test would settle the labels: power the headstage up afresh,
record with it lying still for 30 s (the gyroscope's channel should rise
to 3), then on each of its six faces for about 5 s (the accelerometer's),
then waved in a figure 8 (the magnetometer's).
