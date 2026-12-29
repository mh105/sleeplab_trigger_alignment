# Stanford Sleep-Lab EEG Alignment

This MATLAB pipeline aligns a Stanford high-density EEG recording with its
clinical sleep-study EDF. The two systems receive the same scheduled
triggers and have independent start times and clocks. The pipeline uses
the shared trigger intervals to identify trustworthy continuous regions, maps
the high-density EEG onto the **clinical EDF clock**, and writes a new EDF in
which 12 direct output channels retain the native clinical voltage grid and the
clinical montage displays the intended aligned high-density derivations.

[`align_recordings.m`](align_recordings.m) is the entry point. It preserves the
clinical EDF and every signal header as the output container. When the clinical
mastoid data are normal, `E1`, `E2`, `M1`, and `M2` retain their recorded content
and the eight scalp rows receive clinical-mastoid-compensated aligned data. When
the clinical mastoids are faulty, all 12 direct output rows are replaced from
aligned HD-EEG sources. Montage-generated EDF rows remain unchanged in both
pathways because the clinical system rebuilds its display montage after import.

## Why alignment is needed

The HD-EEG and clinical systems record the same night independently. Even when
both receive the same triggers, they may begin at different times, accumulate
small clock drift, or lose individual triggers. Matching by recording start time
alone would therefore introduce offsets that grow over the night.

The Stanford trigger schedule provides repeated landmarks. Four consecutive
`64` triggers delimit a recurring cycle; the intervening `63` triggers carry a
distinctive interval pattern. The pipeline compares that pattern between the
two systems, excludes unsafe gaps, and uses every matched pulse in each
continuous segment to estimate its clock offset and rate.

One recording-wide clock aligns HD-EEG to the original clinical waveforms.
The pipeline tests all four physiological comparisons and prefers native
HD `Lm − Rm` against the original EDF `M1 − M2`. Automatic alignment needs
corroboration. If only one clock passes, a second comparison may still
confirm it by pooling waveforms. ECG by itself always stops for review.
When ECG supplies the clock, simultaneous scalp waveforms can reveal a
repeatable ECG bias by body position. The pipeline subtracts verified
biases from ECG observations and refits the common offset and drift.
Otherwise it tests a constant offset adjustment. A turn never introduces
a jump in the resampling clock.
When a scalp comparison supplies the clock, the pipeline assesses ECG
bias even when the raw comparison passes. It reports raw and corrected
errors for reproducible predictions and preserves a passing ECG vote.
The scalp clock stays fixed.
A simultaneous clinical EDF flatline can qualify for a verified offset
change even if no trigger is lost.
Mastoid, EOG or ECG timing can also establish temporary changes in drift
or a rate change that persists to the last paired trigger. Each change
requires fine local evidence and a check
on the resampled signals. The public arguments stay the same.
Each segment keeps its own trigger clock, even when amplifier restarts split
the night. When the EDF auxiliary inputs alone drop out, the pipeline can
remove a step in the trigger clock and keep the uninterrupted HD samples.
Short segments and segments without local physiological evidence
use the same correction. The reports identify where timing is unconfirmed.
If triggers stop early on either system or both, the pipeline can fit the
initial pairs and project that clock over the remaining overlap. This leading
mode always requires full physiological verification. A persistent terminal
HD failure can shorten checks in continuous mode while preserving the EDF timeline.

```mermaid
flowchart LR
    A["HD-EEG .set<br/>nominally 500 Hz"] --> C["Clean EEG events"]
    B["Clinical EDF<br/>256 Hz scalp channels"] --> D["Decode trigger channel"]
    C --> E["Check shared 63/64<br/>trigger coverage"]
    D --> E
    E --> F["Match continuous segments<br/>or project a leading clock"]
    F --> U["Check for isolated EDF auxiliary outages<br/>Correct verified trigger steps"]
    U --> T["Measure mastoid, EOG and ECG in each segment<br/>Refine local rate changes and fit the common clock"]
    T --> K["Check segments and ten time bins<br/>Check interruptions beyond paired triggers"]
    K --> P["Corroborate the clock<br/>Calibrate an ECG offset if supported"]
    P --> G["Filter, resample and verify HD-EEG<br/>on the EDF clock"]
    G --> H["Place segments on the full EDF<br/>timeline and zero-fill gaps"]
    H --> I["Detect faulty clinical mastoids<br/>and prepare 12 output channels"]
    I --> J["QA figures and<br/>*_aligned.edf"]
```

## Pipeline at a glance

Before step 1, [`verify_acquisition_dates.m`](helper_functions/verify_acquisition_dates.m)
compares the local start dates in the raw HD-EEG CNT and the clinical EDF.
Different nights can share the same trigger schedule, so trigger agreement
alone cannot establish that two recordings belong together.

The ten rows below correspond to the progress checklist for a full run of
`align_recordings.m`.

| Step | Stage | Main code | Result |
| ---: | --- | --- | --- |
| 1 | Load or find the EDF trigger channel | `SleepEEG_loadedf`, `auto_trig_channel` | Trigger trace and native trigger sampling rate |
| 2 | Load the HD-EEG recording | `ANT_interface_loadset` | EEGLAB `EEG` structure at 500 Hz |
| 3 | Load the clinical EDF | `SleepEEG_loadedf` | Complete EDF and 256 Hz scalp-channel clock |
| 4 | Match triggers, select usable ranges and check physiology | `extract_triggers`, `align_trigger_clocks`, `detect_auxiliary_outages`, `correct_auxiliary_clock`, `detect_usable_range`, `measure_physiology_lags`, `detect_physiology_interruptions`, `detect_sustained_drift`, `fit_physiology_alignment`, `physiology_region_checks`, `verify_auxiliary_continuity`, `pool_physiology_evidence`, `measure_ecg_position_bias`, `refit_ecg_positions`, `calibrate_ecg_offset` | Segment clocks, one clinical correction and local timing checks |
| 5 | Truncate HD-EEG channels | `truncate_eeg_segments` | One channels-by-samples array per segment selected for resampling |
| 6 | Resample the segments | `resample_eeg_segments`, `verify_physiology_alignment` | Filtered HD-EEG on the EDF sample grid and verification of delivered timing |
| 7 | Rebuild the full timeline | `concatenate_eeg_segments`, `usable_edf_mask` | EDF-length array plus matched and usable sample masks |
| 8 | Prepare final output channels | `faulty_clinical_detection`, `substitute_eeg_data` | Pathway-specific 12-channel output, bounds report, and trace QA |
| 9 | Run final sanity checks | `sanity_check_spectrogram`, `sanity_check_eog` | Spectrogram and EOG comparison figures |
| 10 | Write the aligned EDF | `blockEdfWrite` | `<clinical-name>_aligned.edf` |

## Requirements

- MATLAB with the lab dependencies below. The recording-wide timing suite
  passed on the lab server with R2024a Update 1. Earlier trigger work was
  also tested on R2026a.
- Signal Processing Toolbox (`buttord`, `butter`, `zp2sos`, `filtfilt`,
  `kaiserord`, `kaiser`, `pwelch`, and `dpss`).
- Statistics and Machine Learning Toolbox, used by the spectrogram QA scaling
  helper.
- The lab's `sleepeeg_code` repository, which supplies `SleepEEG_loadedf`,
  `blockEdfWrite`, `multitaper_spectrogram_mex` and its compiled backend, and
  `climscale`.
- The lab's `ant_interface_code` repository, which supplies
  `ANT_interface_loadset` and access to EEGLAB.

Put `SleepEEG_addpath` from `sleepeeg_code` on the MATLAB path. It configures
the lab repositories and resolves the SAS data directory on the Mac and
lab server. Confirm those paths before running an alignment.

<details>
<summary><strong>Current input and recording assumptions</strong></summary>

The implementation relies on the following Stanford acquisition contract and
fails early for most violations:

- The unsuffixed CNT and EDF must start on exactly the same calendar date.
- The HD-EEG `.set` file has a sampling rate of exactly 500 Hz.
- The clinical EDF contains a channel labeled exactly `C3`, sampled at exactly
  256 Hz.
- The optional `trig_channel` argument defaults to `'auto'`. Explicit channel
  names require a 128 Hz signal on the usual trigger scale. `'auto'` supports
  native trigger rates of at least 64 Hz that divide the 256 Hz scalp rate
  exactly (64, 128, or 256 Hz for one-second records).
- After impedance events, `boundary` events, `1000` manual annotations, and
  `9001`/`9002` amplifier markers are excluded, the first remaining HD-EEG
  events are the validation sequence `1, 2, 4, 8, 16, 32, 64`.
- The decoded EDF may contain zero or more `1, 2, 4, 8, 16, 32, 64`
  validation sequences. When more than one is present, the final sequence is
  authoritative for restart alignment. Step 4 also checks for a raised idle
  level that masks only `1` and `2`. Without either form of validation the
  guarded partial-cycle late-start path is the only supported start.
- After validation events are removed, alignment triggers are only `63` and
  `64`, and `64` occurs in runs of exactly four.
- Continuous matching requires compatible repeating 50-trigger cycles.
  Leading matching requires validated opening sequences on both systems
  and the additional checks in Step 4.
- The EDF scalp sampling rate is an integer multiple of the EDF trigger-channel
  sampling rate.
- Each required mapped HD-EEG source label in step 5 occurs exactly once. The
  EDF contains exactly one each of `Fp1`, `Fp2`, `F3`, `F4`, `C3`, `C4`, `O1`,
  `O2`, `E1`, `E2`, `M1`, and `M2`. Those 12 direct channels are 256 Hz `uV`
  signals with common valid physical and int16 digital limits. Stored
  `E2:M1`, `E1:M2`, and `E2:M2` rows are not required because the final EOG
  check reconstructs those derivations from the direct rows.

These are current input contracts, with most enforced by executable assertions;
the duplicate-HD-label caveat is noted under current limitations. They are not
general EDF requirements. A recording with different sampling rates,
trigger-value ranges, trigger codes, or channel labels requires a deliberate
code update and corresponding tests.

</details>

## Expected data layout

Run the pipeline from the repository root. `SleepEEG_addpath(matlabroot, 'sas')`
selects the external subject-data root; beneath that root, the current path
construction expects:

```text
<data root returned by SleepEEG_addpath>/
└── <subject_code>/
    ├── raw/
    │   └── <subject_code>_sleep.cnt
    ├── set/
    │   └── <subject_code>_sleep_ds500_Z3.set
    └── clinical/
        └── <subject_code>.edf
```

On the current macOS configuration, that data root is
`~/Dropbox/Active_projects/sas/data`. Subject recordings are external to this
repository and should not be copied into the checkout.

The date check reads the ANT RF64/RIFF `info` chunk (`StartDate` and
`StartFraction`) and the EDF fixed header (`dd.MM.yy`, years 1985–2084).
It skips the signal data and logs the two dates. Both explicit trigger selection
and Auto stop if a date is missing, unreadable, or different. Start times can
differ within a day. Starts on opposite sides of midnight fail the check.

For repeat visits, keep the latest night under the filenames above and the
previous night under `_sleep_bad.cnt` and `_bad.edf`. Alignment always uses the
unsuffixed pair. If the chosen CNT changes, regenerate the `.set` from that CNT.
The date check compares the raw headers and cannot identify a stale `.set`.

## Running the pipeline

1. Confirm that the external lab-code paths near the top of
   [`align_recordings.m`](align_recordings.m) match your checkout.
2. Confirm that the paired files follow the subject layout above.
3. In MATLAB, change into the repository root and pass the subject code as a
   row character vector. The full call is
   `align_recordings(subject_code, channel_overrides, trig_channel, usable_range)`.
   Only the subject code is required.

```matlab
cd('/path/to/sleeplab_trigger_alignment')
align_recordings('sas_058')                  % auto trigger, auto range, apply physiology
align_recordings('sas_001', {}, 'TcPPG')     % explicitly select the trigger channel

% Or keep the figures open for interactive review:
figure_cleanup = align_recordings('sas_001');
% ...review figures...
clear figure_cleanup

% Replace the default HD-EEG source for C3:
align_recordings('sas_046', {'C3', 'LL5'})

% Or specify multiple replacements in one two-column cell array:
align_recordings('sas_046', {'C3', 'LL5'; 'C4', 'RR5'})

% Detect persistent HD failure and apply the corroborated physiological correction.
align_recordings('sas_028')

% Automatically recognize early loss of the EDF trigger.
align_recordings('sas_022')

% Require evidence across every matched segment in full.
align_recordings('sas_058', {}, 'auto', 'full')

% Check the first two hours of a single segment, keeping the full timeline.
align_recordings('sas_028', {}, 'auto', [0 7200])
```

**When updating older calls, swap arguments two and three.** If the only
previous option was `'auto'`, omit it. For a named trigger with no overrides,
pass `{}` second and the channel name third.

The second argument, `channel_overrides`, is a two-column cell array with
one replacement per row. The first column holds the aligned channel name
and the second holds its HD-EEG source label. Each entry must be a nonempty
row character vector. Omitting this argument or passing `{}` keeps the
default mapping. Overrides leave the aligned channel names and EDF output
labels unchanged.

The third argument, `trig_channel`, defaults to `'auto'` to search the EDF.
Pass a row character vector to select a specific trigger channel.

The fourth argument, `usable_range`, replaces the logical `no_bound_check`
argument. Mode names for both `trig_channel` and `usable_range` are
case-insensitive. The per-channel 5% rejection threshold always applies
within the selected range.

| Value | Scope of physiological checks, clinical mastoid selection and voltage rejection |
| --- | --- |
| `'auto'` (default) | Keep every segment in full unless widespread HD failure persists through the end of the recording. Only the final segment can be shortened. |
| `'full'` | Use every matched segment in full. |
| `[start end]` | Supply one row per segment, in seconds from its first matched EDF trigger. Each interval must fit within its segment. The start is inclusive and the end is exclusive, except that the full segment endpoint includes the last trigger sample. |

**The output retains the full EDF duration.** In continuous mode, a
shorter range limits the checks. The recording-wide correction extends
outside that range. Exclude extrapolated samples from analysis. They can
clip during export and lack timing verification. Local artifacts can
also occur inside a usable range.

The function takes **at most four arguments**. Remove the former fifth
argument. Every recording requires a physiological correction.
The former `'report'` and `'off'` options are gone. A successful call writes
an aligned EDF, including when migrating an old report-only command.
A failed required timing assessment saves the Step 4 evidence and stops before
export. An older aligned EDF may still exist, so check the current log.

The pipeline selects `continuous` or `leading` automatically. The
`trig_channel` argument chooses the input channel independently of that
decision. Shortened ranges are supported for continuous segments. Leading
alignment requires full-range physiological checks to validate the projection.

The function prints a progress checklist and saves a timestamped log, diagnostic
PNGs and [one HDF5 diagnostics file](#read-the-hdf5-diagnostics) in the subject's
`clinical` directory. Full runs also write the aligned EDF there.
With no captured output, the figures close before the
function returns. Capturing `figure_cleanup` keeps them open until that value is
cleared.

### Read the HDF5 diagnostics

`<subject>_diagnostics_YYYYMMDD_HHMMSS.h5` uses the same timestamp as the
alignment log. Each table occupies one group with one dataset per column.
The examples assume `file` points to a specific run.

```matlab
addpath('helper_functions')
limits = read_alignment_diagnostics(file,'/usable_range');
windows = read_alignment_diagnostics(file,'/recording/windows');
triggers = read_alignment_diagnostics(file,'/segments/01/triggers');
delays = h5read(file,'/recording/delivered/delay_sec');
```

| Group | Contents |
| --- | --- |
| `/usable_range` | Segment limits, timing status and final usable sample bounds |
| `/recording/<report>` | Recording-wide tables, including any optional checks performed |
| `/segments/NN/<report>` | One segment's windows, triggers, channel checks, interruptions or delivered measurements |
| `/source_csv/<filename>` | Exact bytes of each original CSV, including empty tables with headers |
| `/matlab/<filename>` | Exact bytes of the original MAT files, including nested fit and delivery structures |

The root attributes record `schema_version` (1), `subject`, `run` and `stage`.
Table attributes give `source_file`, `rows` and `column_order` (JSON). Numeric
columns use doubles at the precision of the exported CSV. The MATLAB reader
handles text padding and empty tables. Optional reports appear only when
the corresponding check ran. Use the MAT attachments for native types and
full precision. To recover the original files into a new directory, run
`paths = extract_alignment_diagnostics(file,tempname);`. The helper verifies
the attachments against their SHA-256 checksums before writing them.

The pipeline stages the reports in a private directory. Before EDF export it
verifies the HDF5 contents, publishes the bundle and removes the working copies.
`stage=complete` means the diagnostic reports finished. Check the matching log
and EDF to confirm successful export. If alignment stops after generating
evidence, the pipeline tries to save `stage=partial` and retains the original
error. A failure before the first report leaves no bundle. If packaging itself
fails, the warning gives the location of the retained working files.

For independent Python checks, install `h5py` and `numpy` in your Python
environment. From the repository root, batch tools can read a selected run
in either layout. Only diagnostic files are materialized in the temporary
directory. Continue reading EDFs, figures and logs from `clinical`.

```python
from diagnostics.diagnostics import diagnostic_files, verify_bundle

summary = verify_bundle(file)  # Also accepts expected_hashes={original_name: sha256, ...}.
with diagnostic_files(clinical, summary["subject"], summary["run"]) as reports:
    ranges = next(reports.glob("*_usable_range_*.csv"))
    # Read the original CSVs and MAT files here before temporary cleanup.
```

Run `python -B -m unittest discover -s diagnostics` to test the Python checker.
MATLAB alignment and extraction do not require Python.

### Package previously aligned runs

Use [pack_existing_runs](diagnostics/pack_existing_runs.m) to consolidate
existing reports without recomputing alignment. Supply a table of subject
codes and the timestamps of completed runs. The manifest should identify
the exact log and diagnostics to use, even if several runs are present.

```matlab
addpath('helper_functions','diagnostics')
% Example only. Replace the timestamp with the one in the alignment log.
runs = table("sas_002","20261228_214044",'VariableNames',{'subject','run'});
staging = tempname;
mkdir(staging)
files = pack_existing_runs(subject_root,runs,staging);
```

`subject_root` contains the subject folders, each with a `clinical` directory.
The helper checks for matching successful logs, ranges and recording fits
before creating any files. It leaves the originals in place. Verify each
staged file with `verify_bundle` and the per-run diagnostic checksums from the
original inventory. After installing each verified bundle, verify it again
at its destination before retiring only the corresponding CSV and MAT files.
Keep the EDFs, logs, PNGs, scoring files and other subject data in place.

## Pipeline, step by step

### 1. Load the EDF trigger channel

By default the pipeline searches the EDF for the trigger channel. It loads
the complete EDF once, logs the selected label, rate, and physical limits,
and reuses the original recording at step 3. If you specify a channel name,
step 1 loads only that channel.

<details>
<summary><strong>Technical details</strong></summary>

For an explicit label, `SleepEEG_loadedf(fn_edf, {trig_channel})` returns the
EDF header, the selected signal header, and its samples. The pipeline derives
the trigger sampling rate from EDF metadata.

```matlab
trigger_Fs = signalHeader.samples_in_record ./ header.data_record_duration;
```

In Auto mode [`auto_trig_channel.m`](helper_functions/auto_trig_channel.m)
examines every non-annotation signal with a usable rate and calibration.
Each candidate is converted to the numeric TcPPG scale using the **declared
EDF physical limits**. For example, `PAP Leak` with limits −305 and 310 maps
to −100 and 100. The working trace is

```matlab
trace = (physical_trace - physical_min) ./ (physical_max - physical_min) .* 200 - 100;
```

The search skips traces that never reach the code-64 band. For dense signals
with more than 1,000 rising threshold crossings and more than one per second
on average, it first checks for a step from baseline into at least three
consecutive code-64 samples. It then uses the same EDF decoder and
trigger checks as Step 4. A candidate normally needs a repeated 50-trigger
cycle after the final validation sequence, or across the available trace if
validation is absent. A shorter stream can qualify through the
[leading EDF screen](helper_functions/is_leading_edf_candidate.m) below.
The search stops with an error if no signal qualifies or multiple signals
qualify. Step 4 still verifies the match against the HD-EEG events.

Only the trigger copy in `signalCell{1}` is scaled. The original clinical
signals and headers retain their calibration. Trigger indices remain on the
**native trigger clock**. At 64 Hz, a 50 ms pulse spans three or four samples,
enough to split joined pulses. The matching tolerance is 31.25 ms and each
trigger sample interval spans four 256 Hz scalp sample intervals.

</details>

### 2. Load the HD-EEG recording

The Stanford HD-EEG `.set` file is loaded into an EEGLAB `EEG` structure. Its
events provide one side of the shared trigger sequence, while `EEG.data`
provides the channels that will ultimately be aligned.

<details>
<summary><strong>Technical details</strong></summary>

The path is split with `fileparts`, then loaded with
`ANT_interface_loadset(filename, filepath, false)`. That wrapper starts EEGLAB
without its GUI and calls `pop_loadset`. The pipeline reads `EEG.srate` and
asserts that it is exactly 500 Hz.

The HD-EEG clock is not assumed to remain exactly 500 Hz during alignment. The
nominal rate is used for trigger times and input validation; a segment-specific
effective rate is derived later from matched EDF anchors.

</details>

### 3. Load the complete clinical EDF

The pipeline loads every clinical EDF channel or reuses the Auto load. The
original EDF supplies the authoritative output duration, channel headers,
non-EEG signals, and the 256 Hz scalp-channel sample grid.

<details>
<summary><strong>Technical details</strong></summary>

The scalp sampling rate is derived from the exact `C3` label:

```matlab
c3_index = strcmp({signalHeader_all.signal_labels}, 'C3');
edf_Fs = signalHeader_all(c3_index).samples_in_record ...
    / header_all.data_record_duration;
```

The implementation asserts `edf_Fs == 256`. The trigger-channel sample count
and the trigger-to-scalp sampling-rate ratio later define the total length of
the aligned EEG matrix. The
[`sanity_plot_EDF_data.m`](helper_functions/sanity_plot_EDF_data.m) helper then
plots the trigger, C3, M1, and E2 signals on four linked native time axes.

</details>

### 4. Extract triggers, match cycles, and define continuous segments

After extraction, [align_trigger_clocks](helper_functions/align_trigger_clocks.m)
selects the path from the observed coverage, before matching. It never
retries a failed continuous match as a leading match.

- **Continuous** uses the usual repeated cycles to pair intervals, exclude
  unsafe gaps and fit a clock for each supported segment.
- **Leading** handles an opening sequence followed by persistent trigger
  loss in one or both systems. From their first task pulses, both recordings
  must continue for at least twice the shorter observed trigger span.
  A temporary outage followed by a return to full-night coverage stays on
  the continuous path. If the required evidence below fails, alignment stops.

<details>
<summary><strong>Leading alignment and projection limits</strong></summary>

The following thresholds are conservative starting values for the Stanford
schedule. Require a single EDF validation sequence, no rejected detections
after validation, and at least 20 paired task pulses spanning 15 minutes on
both systems. For early EDF loss the signal must return to baseline after
the last pulse. The final validation-to-first-task intervals must agree
within two samples at the slower trigger rate. This anchors cycle one even
when many subsequent cycles have the same task pattern.

Every shared code and interval must match in order. Both streams must
follow the four-64, 46-63 schedule, including any unpaired tail. Check the
opening three intervals against one second (within 250 ms), disallow gaps
over 120 s, and compare each available interval with its counterpart
50 pulses earlier. The same two-sample tolerance applies to these comparisons
and to the maximum residual of the fitted trigger clock.

The fitted clock uses **only observed pairs**. When one stream continues,
the last surviving task pulse that fits in both files bounds the processing
interval. When both stop early, use the overlapping file support. Grid
rounding affects the processing bounds only. The slope and intercept still
come from the measured pairs. The range CSV records `trigger_mode`,
`trigger_count`, `last_pair_sec` and `projected_sec` separately from the
usable range. Elapsed times start at the first matched EDF task pulse.
The Step 4.3 plot separates the fitted and projected clock. The vertical
dashed line in Step 4.4 marks the last observed pair.

For example, `sas_022` has 28 shared pulses over about 25 minutes. The
physiological correction measures the discrepancy between the **projected**
trigger clock and the clinical signals throughout the remaining night.
Its slope estimates the relative auxiliary-to-clinical drift only under
the assumption that the opening trigger slope persisted. An error in
that projection also enters the measured correction.

</details>

<details>
<summary><strong>Technical details: trigger extraction</strong></summary>

[`extract_triggers.m`](helper_functions/extract_triggers.m) performs different
cleanup for each acquisition system.

For HD-EEG events it:

- normalizes event types to stripped strings;
- removes impedance events and EEGLAB `boundary` events;
- excludes manual annotations whose comma-delimited leading code is exactly
  `1000`, including annotations before validation, while preserving the original
  `EEG.event` entries;
- verifies and removes the initial `1, 2, 4, 8, 16, 32, 64` validation sequence;
- removes amplifier disconnect/reconnect codes `9001` and `9002` from the
  canonical trigger stream while retaining their raw text, original event
  indices and latencies, and surrounding trigger anchors in an interruption
  table; marker order is validated, with a trailing disconnect recorded as
  `missing_reconnect`;
- requires all remaining events to be `63` or `64`; and
- requires each retained run of `64` events to contain exactly four triggers.

[`extract_edf_triggers.m`](helper_functions/extract_edf_triggers.m) normally
finds contiguous samples above `1`. A raised idle level can join many pulses.
For each run lasting at least two seconds and reaching at least 18,
[`edf_trigger_activity.m`](helper_functions/edf_trigger_activity.m) checks
whether at least 90% of samples are within one unit of the median. If the
median plus one is below 18, that local threshold separates the pulses.
The log records each affected span. Sampling times and amplitudes stay
unchanged. After splitting joined pulses, the decoder requires a strict
majority of samples inside one code's band. An isolated overshoot cannot
change the code of a stable plateau. The event table still reports the
original peak in `max_value`.
These thresholds apply to the loaded physical values for
explicit labels and to the converted working trace for Auto.

| Trigger code | Accepted plateau range |
| ---: | ---: |
| `1` | 5–6 |
| `2` | 11–12.1 |
| `4` | 18–19 |
| `8` | 24–25 |
| `16` | 30–31 |
| `63` | 36–37 |
| `64` | 42–43 |

Stable 63-to-64 transitions that arrived as one above-threshold chunk are split
before classification when both value-range runs contain at least three samples.
The extractor also resolves the validation sequence's ambiguous sixth pulse as
`32`, removes unmapped orphan chunks, records and removes every validation
occurrence, and discards malformed `64` runs. Zero EDF validation sequences are
permitted; when sequences are present, metadata identifies the final one as the
authoritative validation boundary.

When a complete EDF validation sequence is found, triggers before the first
complete sequence are excluded as startup noise. Task markers other than `63`
and `64` before the final validation sequence are also excluded. Valid `63`/`64`
triggers between validation sequences remain available for restart alignment.
Unexpected mapped trigger types after the final validation still fail.

If no complete validation is present, an elevated idle can hide codes `1`
and `2`. The only supported partial validation is a unique, contiguous
`4,8,16,32,64` at 0.50 ± 0.05 s intervals followed by four task `64`s.
The same elevated span must cover this sequence, with a detection threshold
of at least 12.1. Auto may screen this candidate provisionally.
[`extract_triggers.m`](helper_functions/extract_triggers.m) checks the
idle signal back to the predicted time of code `1`. It compares the
visible intervals, the gap to the first task pulse and the three quartet
intervals with HD-EEG, within two samples at the slower trigger rate.
Disagreement stops alignment before either clock fit. The validation table
starts at the observed `4`. No missing timestamps are synthesized.

Trigger times in both systems use MATLAB's one-based sample convention:

```text
time_seconds = (latency - 1) / sampling_rate
```

Because the entry point passes `true`, a three-panel comparison of HD-EEG,
clinical EDF, and overlaid inter-trigger intervals is plotted.

</details>

<details>
<summary><strong>Technical details: continuous trigger matching</strong></summary>

[`match_triggers.m`](helper_functions/match_triggers.m) calls
[`extract_canonical_cycle.m`](helper_functions/extract_canonical_cycle.m) for
each system. Runs of four `64` events define candidate cycle boundaries. Among
bounded chunks, the most frequently repeated trigger-type and interval
structure becomes the canonical cycle. At least three intact boundaries must be
present, the selected structure must repeat at least twice, and ties between
distinct structures are rejected. HD-EEG must begin at an intact boundary; EDF
may instead contain a guarded leading partial cycle.

The EEG and EDF canonical cycles must each contain exactly 50 triggers with the
same types and interval timing within a shared tolerance:

```matlab
interval_tolerance_sec = 2 / min([eeg_Fs, edf_trigger_Fs]);
```

The matcher advances through EEG and EDF chunks independently. It explicitly
records canonical matches, short loss in either system, a shared trigger glitch,
a suspected missing cycle boundary, divergent noncanonical chunks, leading EDF
data before a trigger-box restart, and the terminal relationship between the
recordings. Supported gaps are bracketed by trustworthy trigger anchors;
ambiguous loss that cannot be resolved safely stops or requires re-locking.

Missing-boundary recovery checks both systems within the recovered window.
Advancing across two counterpart chunks does not make the second chunk trusted:
its intervals are mapped independently to canonical positions and compared
directly with the recovered intervals. Separate timing discrepancies or missing
triggers create additional gaps while valid runs on either side are retained.
Amplifier brackets in consumed chunks are also audited, including brackets that
cross into the next chunk. The matcher stores the approved recovery pairs for
segment extraction; unresolved cycle correspondence fails explicitly.

For a true EDF late start without a validation sequence, the leading events must
be only `63` triggers and provide at least two consecutive intervals that match
one unique suffix of both the EDF canonical cycle and HD-EEG cycle 1. The first
matched `63` source pair becomes the initial anchor. Ambiguous phase, insufficient
evidence, or disagreement fails explicitly. When a final EDF validation sequence
follows earlier regular triggers, those earlier events are marked pre-alignment,
the first complete post-validation cycle must match HD-EEG cycle 1, and its first
regular `64` becomes the restart anchor.

Each paired `9001`/`9002` amplifier interruption is audited against EDF timing.
A single affected interval is retained only when it remains within tolerance.
Supported mismatched or multi-interval brackets are excluded only when their
anchors map safely and a post-reconnect interval confirms re-locking. If the
matcher marks an interruption as `manual_review`, `align_recordings` raises
`align_trigger_clocks:UnresolvedInterruption` before segment extraction.
A final disconnect without a reconnect is
treated as terminal EEG loss when its pre-disconnect anchor maps safely to EDF,
ending the trusted segment at that anchor.

With plotting enabled, the matcher shows the original HD-EEG trigger timeline,
the HD-EEG timeline shifted to the initial EDF anchor, and the EDF timeline.
Unsafe intervals and terminal padding/truncation are marked on the plot.

</details>

<details>
<summary><strong>Technical details: continuous-segment extraction and drift checks</strong></summary>

[`extract_segments.m`](helper_functions/extract_segments.m) reconstructs the
matched trigger intervals from the matcher's comparison history and approved
recovery pairs. Every retained pair is checked again for matching endpoint types
and interval timing before segments are formed. Consecutive
paired intervals become one segment; discontinuities in either system begin a
new segment. Intervals flagged as unsafe by amplifier-interruption handling are
excluded even if their trigger timing otherwise matches. The resulting table
includes inclusive EEG and EDF start/end samples, durations, source
chunk/interval identifiers, and clock-drift metrics.

For each segment, Step 4.3 counts each trusted pulse once, including the
last destination. Let `x` and `y` be elapsed HD and EDF seconds, each
measured from its own first matched pulse. Least squares fits the line

```text
y - x = c + d*x
y_fit = c + (1 + d)*x
```

The segment table records `trigger_count`, `trigger_intercept_sec` (`c`)
and `trigger_drift_sec_per_sec` (`d`). Multiply `d` by one million to
obtain ppm. In continuous alignment, the observed first and last pulses bound the segment.
The fitted line can miss either endpoint. With just two pulses it passes
through both and there is no independent check of linearity.

The maximum absolute residual `y - y_fit` must remain within the trigger
matching tolerance. The Step 4.3 figure shows cumulative `y - x` for each
segment. The optional third output of `extract_segments` contains a table
of pulse times and residuals for each segment.

#### Recover an outage confined to EDF auxiliary inputs

In continuous mode, [detect_auxiliary_outages](helper_functions/detect_auxiliary_outages.m)
checks the gaps between paired runs. The selected trigger and at least
three other auxiliary inputs must share at least ten seconds of digital
zero, with varying signals immediately before and after. Every available
member of the known auxiliary bank must agree on the edges to within
0.25 s at its native sampling rate. All 13 original clinical leads must
stay finite with no full second of constant samples anywhere between the
paired triggers. Without that evidence, the runs remain separate.

[correct_auxiliary_clock](helper_functions/correct_auxiliary_clock.m)
requires at least three pairs per adjoining run, an intact HD trigger
schedule, no overlapping amplifier interruption and no unexplained EDF
pulses. Each missing pulse must project into the outage from both sides.
Any contradiction at this stage stops alignment.

The fit uses only observed pairs. For adjoining runs, fit a common slope
`d` and separate intercepts `c_j` to `y - x` using elapsed times from
the first pair of the group. The signed step `c_(j+1) - c_j` must agree
with the difference between the bracketing EDF interval and the HD
interval scaled by `1 + d`, within two trigger tolerances. Remove the
cumulative step from the EDF trigger times and repeat the ordinary clock
fit and residual check. A negative step means the EDF trigger clock fell
behind. Its correction also applies to the intercepts of later segments.

The corrected runs form one continuous segment for filtering, physiological
timing and resampling. The original EDF sample grid, observed outer pulse
bounds and raw trigger plots stay intact. Only the trigger clock is
corrected. Other gaps, including clinical restarts and HD disconnections,
retain their own handling.

[verify_auxiliary_continuity](helper_functions/verify_auxiliary_continuity.m)
compares residuals from the same physiological pair before, inside and
after the trigger gap, both before and after resampling. Each flank needs
five reliable windows within 30 minutes, including one within ten minutes.
Two consistent windows can support an interior estimate. A change over
15 ms between stable medians of any pair stops export. When no pair can
corroborate both flanks, the report says `trigger only`. All recording-wide
timing, drift, support and delivery checks still apply.

</details>

### 4.4. Measure physiological timing in each trigger segment

#### Select the usable range before looking at lag estimates

In `'auto'` mode, [detect_usable_range](helper_functions/detect_usable_range.m)
screens the mapped HD sources before filtering. It operates independently
of ECG and EOG availability, correlation strength and voltage exceedance.
It never shortens a segment in response to a failed fit.

The following conservative thresholds are provisional.

1. Flag a source if its one-second standard deviation is below 1 µV or
   above 100 µV. Count each distinct mapped electrode once, including
   replacements supplied in `channel_overrides`.
2. Require at least nine abnormal sources in **every second** of a terminal
   run covering at least ten minutes within the final matched segment.
   The failure must continue through the end of the HD recording, including
   samples after the final trigger. The last second is also checked directly
   to cover a fractional remainder. A recovered bathroom break leaves the
   original range intact. If the mapped sources cannot be screened
   unambiguously, keep full checks.
3. Map the onset to EDF seconds with the fitted trigger clock. Subtract
   60 seconds to guard against backward filter transients and round down to
   a whole minute. Stop if no usable interval remains. A valid ECG can
   survive even when the HD sources needed for substitution have failed.

Automatic shortening produces a prominent `AUTO USABLE RANGE SHORTENED`
log entry and one extra `step4_3_segNN_AUTO_SHORTENED_<timestamp>.png`
showing the source measurements, number of abnormal channels and cutoff.
The timestamp identifies the run even if an earlier warning plot remains.
Every run reaching range selection records the requested mode, segment
duration, selected limits and automatic shortening decision in
`/usable_range` in the diagnostics file. The bundle also preserves
`<subject>_usable_range_<timestamp>.csv`. Step 7 adds the one-based,
inclusive sample bounds on the 256 Hz EDF grid after edge losses. Check
the matching log for successful completion before using this file.

#### Keep measurements within each segment

[physiology_window_seconds](helper_functions/physiology_window_seconds.m)
uses 60-second windows when a full segment can fit at least 25 windows plus
six seconds of filter padding. Otherwise it uses 30-second windows. The
segment duration only changes measurement resolution. It never determines
whether to keep a segment or fit its own physiological clock. A segment
with no complete windows still retains its trigger-supported samples.

#### Measure delay within the selected interval

The trigger matches define the continuous regions and the initial mapping.
An EDF trigger input can differ in timing from the clinical channels.
[measure_physiology_lags](helper_functions/measure_physiology_lags.m)
measures the remaining HD delay relative to the original EDF, before any
channel substitution. [hd_sample_map](helper_functions/hd_sample_map.m)
inverts the fitted trigger clock for the padded HD windows and their
interpolation positions. A positive delay means the HD waveform appears late.

| Pair | HD sources (defaults) | Original EDF | Band | Minimum absolute correlation |
| --- | --- | --- | --- | ---: |
| Mastoid | Lm − Rm | M1 − M2 | 4–30 Hz | 0.20 |
| EOG_M2 | VEOGL − RD6 | E1 − M2 | 4–30 Hz | 0.20 |
| ECG | Lm − Rm | ECG II | 5–30 Hz | 0.15 |
| EOG_bipolar | VEOGL − R1 | E1 − E2 | 4–30 Hz | 0.20 |

The table is in [selection order](helper_functions/physiology_pairs.m).
Saved arrays keep the original indices for EOG_M2, EOG_bipolar and ECG,
with Mastoid in row four. The EOG sources follow the `VEOGL`, `M2` and `Fp2`
overrides. Mastoid and ECG share native HD `Lm − Rm`, distinct from the
mapped output mastoids. The EOG measures also share inputs. They count
as separate comparisons even though their errors can be correlated.
A missing or duplicate source makes its comparison unavailable. Output
montage requirements are unchanged.

Each window needs three seconds of filter padding on both sides within
the usable interval. Nonfinite and flat signals remain disqualifying.
The estimator records input quality before subtraction. Clean comparisons
use forward-backward filtering at each native rate.

#### Recover timing from intermittently clipped differences

When either original EDF input to Mastoid or either EOG comparison clips
or exceeds the high-voltage limit, subtract the pair and mask the union of
samples within 1.1 digital steps of either rail. Exclude the full filter
support around them, about 125 ms per side, including in padding. Use a
centered finite impulse response filter on both systems. Reject windows
with less than half the comparison samples left or more than 2% of the
retained native difference at or above 1,000 µV in absolute value.
The normalized correlation uses the same retained EDF sample times at
every lag. Holes stay on the clock. This recovery also runs for local
10 and 20 s probes and delivery checks. ECG II keeps its original checks.

The mask can recover timing when shared noise cancels through subtraction.
It cannot recover clipped voltages. Step 8 still evaluates the original
mastoid voltages separately for channel substitution.

Clinical rates come from the EDF header and must be integer
multiples of 256 Hz. Each pair ordinarily searches ±2.5 s independently,
both before and after resampling. Only a confirmed clinical interruption
with missing ordinary matches can trigger a [wider search](#retry-after-loss-of-all-ordinary-matches).
The absolute
peak must clear its threshold and be at least 1.5 times the best competitor
more than 150 ms away. A second local maximum 15–150 ms away that reaches
90% of the best peak is also ambiguous. This check helps distinguish nearby
opposite-polarity QRS peaks. A quadratic interpolation refines the peak location.

#### Keep consistent ECG and EOG polarities within each segment

Two opposite peaks of the same QRS complex can trade places as the
strongest peak. EOG comparisons can also switch signs, including in
windows recovered by the clipping mask. Both can look like timing jumps.
After the ordinary window checks, each segment gets independent votes for
[ECG](helper_functions/filter_ecg_polarity.m) and
[EOG_M2 and EOG_bipolar](helper_functions/filter_eog_polarity.m).
Each [vote](helper_functions/filter_peak_polarity.m) requires at least
20 accepted windows for that comparison and at least 80% with the same sign.
The segment MAT file saves the ECG sign in `ecg_polarity` and the eye
signs in `eog_polarity`, ordered `[EOG_M2 EOG_bipolar]`. The 10 s and 20 s
refinement grids reuse the same votes. Mastoid measurements are unchanged.

The CSV retains the original delay and correlation for each excluded
window with status `polarity mismatch`. The code never substitutes a
secondary peak or recovers a previously rejected window.
An undecided ECG vote prevents that segment's ECG from proposing or
confirming a local rate change. An undecided EOG vote preserves the original
peak evidence for the usual local and recording-wide consistency checks.
The interruption scan, coverage checks and fits use the retained windows.
The fit still needs at least 20 windows after filtering.

### 4.5. Fit and verify a recording-wide physiological clock

[recording_physiology_windows](helper_functions/recording_physiology_windows.m)
places each local measurement at elapsed EDF time `T = T_i + t`. The origin
is the first matched EDF pulse. For segment `i`,

```text
T_i      = (edf_start_sample_i - edf_start_sample_1) / trigger_Fs
delay(T) = A + B*T + sum(shift_k for each restart with gap_end_k <= T)
                   + sum(delta_j * clip((T - start_j)/(end_j - start_j), 0, 1))
```

Elapsed time includes true gaps. The ten equal time bins span the first
usable start through the last usable end. Gaps remain empty and each segment
contributes only windows within its own limits. All eligible pairs use the
same EDF coordinates. No interpolation or filtering crosses an HD break.

#### Recognize a possible clinical EDF restart

In continuous mode, [detect_edf_restarts](helper_functions/detect_edf_restarts.m)
scans the original clinical recording before physiological measurement.
It looks for shared outages with matched data on both sides, including
outages that begin and end between consecutive pulses. An amplifier event,
loss of a few leads or a timing difference alone cannot introduce a new offset.
The following conservative thresholds are provisional.

1. All 13 original clinical channels (Fp1/2, F3/4, C3/4, O1/2, M1/2,
   E1/2 and ECG II) must be exactly constant together. Each can hold a
   different value. Require at least **1 second of simultaneous flatline**
   between the first and last paired triggers, including all native ECG
   samples. Measure the common interval after resolving the lead-specific
   edges at their original sampling rates. Onset and recovery must each
   agree within one second across channels. Each lead must vary and have
   finite samples in the second immediately before and after its flatline.
   Leading mode uses the last measured pair as the detection limit.
   Physiological checks still cover the projected tail.

   An outage can occur inside a segment or overlap any part of the gap
   between two adjacent segments. There is no minimum fraction of the
   trigger gap to cover. Multiple outages in one unmatched gap
   can establish only one net change. A flatline spanning multiple gaps
   produces a warning and cannot independently authorize a change.
   Omit measurement windows whose inputs or filter padding overlap the
   outage. Search for temporary rate changes separately on each side.
2. A qualifying gap splits the intercept of the recording model. The
   shared slope uses only pairs of bin medians from the same uninterrupted
   EDF interval. Split a bin crossing a restart for estimation and withhold
   the whole bin together for validation. Divide each uninterrupted EDF
   interval into three equal time spans, excluding the outage and any
   overlapping trigger gap. Require ten accepted windows per interval,
   with at least two in each third. Withhold each third in turn and require
   its 95th-percentile absolute error to stay within 15 ms. Each interval
   also needs two populated whole-night bins so that withholding one bin
   still leaves evidence for its offset. The existing whole-night checks
   continue to apply. Refit the slope and offsets in each fold. The 10 ms stability
   limit includes every shift, and the 15 ms agreement limit applies to
   shifts across eligible pairs. Refit without shifts of 15 ms or less.
   If one side of a single intersegment gap falls entirely within the
   first or last whole-night bin, the separate offset cannot survive a
   holdout. On that specific coverage failure, test the common clock
   with a fixed zero shift. This option excludes wide-search retries.
3. [Verify both sides](helper_functions/verify_edf_restarts.m) of each
   candidate, including zero shifts. Use only the neighboring uninterrupted
   observations within 30 minutes of the outer edges of the flatline and
   any trigger gap. Require
   at least five reference windows on each side, one within ten minutes
   on each side and at least 90% polarity agreement on each side.
   For the fixed-zero test above, when the primary has fewer than five
   observations on either side, use the highest-priority agreeing fit
   with local coverage. Sparse primary observations must still agree.
   Use the same local witness after resampling.
   Require an absolute residual 95th percentile, absolute median and
   difference between side medians of at most 15 ms. A conflicting change
   from another locally stable comparison stops export.
4. Repeat the local checks on the resampled signals. At least 80% of
   originally accepted reference windows on each side must still match
   at the same centers with the original polarity. Missing evidence or
   failed checks stop export. The standard recording and regional checks
   remain in force.

Within a continuous trigger segment, keep the original trigger fit,
zero-pad the HD contribution from the first flat sample up to but excluding
the first recovered sample, and apply the shift from recovery onward.
The flatline is masked even when the verified shift is zero. Across an
existing trigger gap, keep the trigger-defined padding and apply the shift
at the first paired pulse of the following segment. Both cases retain the
new offset in later segments. The fit makes no estimate of when inside
the outage the offset changed. A shared clinical outage in leading mode
stops alignment for review because the projected clock lacks paired triggers.

#### Retry after loss of all ordinary matches

The [retry decision](helper_functions/plan_wide_search.m) uses the physical
flatlines and the **original** ±2.5 s results. It requires one shared
clinical outage in continuous mode, at least 20 accepted windows from one
measure in the preceding segment or interval, and no accepted matches
from the break through the end of usable time, including the final tenth.
An opposite-polarity ECG match after the break also prevents this retry.
An automatically shortened HD interval stays on the ordinary path because
its terminal filter guard was calculated on the original trigger clock.
Ordinary disagreement,
unstable drift, missing corroboration and delivery failures never trigger it.

For this retry only, successive shared flatlines separated by at most
180 s may define one outage. Shared flatlines must occupy at least half
that interval. It may span at most two adjacent segments, with any
positive overlap sufficient for a trigger gap. Exclude the **entire**
interval, including brief returns, from timing and HD substitution. Retain
the original trigger fits and any longer trigger-defined padding.

1. [Measure coarse lags](helper_functions/measure_wide_lags.m) at 20 fixed
   post-recovery centers within the next usable trigger interval. Each
   60 s clinical window has its own disjoint HD search span, with up to
   ±180 s of lag and 3 s of filter padding. Require at least half the
   clinical samples after masking clipped samples and filter support.
   Keep the strongest absolute normalized correlation at full overlap.
2. [Nominate one center](helper_functions/select_wide_offset.m) using odd
   windows. The same two methods must produce peaks with |r| ≥ 0.10,
   consistent polarity per method and lag differences ≤30 ms. Both lags
   must lie outside ±2.5 s and at least 50 ms inside the wider search.
   Require four of ten pair means within 100 ms of their median and
   four of ten even windows confirming that frozen center and signs.
   Repeated competing centers or polarities require review.
3. Round the confirmed center to the nearest second and repeat the
   ordinary ±2.5 s measurements around that advance after recovery. Only
   these ordinary measurements enter the fit. Keep all recording, local
   and restart checks. [Require two full fits](helper_functions/verify_wide_search.m)
   that reproduce the proposed delay within 100 ms at the median and
   each have at least ten additional post-recovery windows with absolute
   residual p95 ≤15 ms, excluding the 20 search centers. Repeat that check
   on the delivered data. A local ECG rate change remains eligible, while
   ECG alone cannot establish recording-wide timing.
4. Apply the sum of the coarse advance and fitted restart shift once
   during HD resampling. Delivery checks search around zero. Exclude
   samples beyond either end of the original HD support.

#### Detect and refine temporary rate changes

Both sums are empty for ordinary recordings. Each row of `recording_fit.zones`
contains a start, end and signed extra delay in seconds. Its contribution
increases or decreases linearly between the two times and persists through
later segments. The ordinary slope resumes after an isolated temporary
change. Adjacent rows can describe successive rates. These boundaries
never split a recording or cause padding.

1. [Detect candidates](helper_functions/detect_drift_zones.m) separately
   for each pair within each segment, even if a global fit might pass.
   Compare detrended five-minute medians separated by six minutes on a
   30 s grid. Require three observations per side and three consecutive
   same-direction contrasts. The provisional minimum is 8 ms, raised for
   noisy traces and unstable flanks. This scan can miss changes close to
   segment edges or in sparse data. It never authorizes correction alone.
2. [Remeasure candidates](helper_functions/refine_drift_zone.m) within
   eight minutes on either side, clipped to usable segment bounds. Check
   10 and 20 s windows separately. When the original segment has a reliable
   ECG polarity, [measure individual QRS delays](helper_functions/measure_qrs_delays.m)
   using EDF ECG II and native HD Lm − Rm. The search stays fixed at
   ±90 ms around one local estimate, or around zero after resampling.
   Reject clipping, ambiguous peaks, sign reversals and atypical shapes.
3. [Compare a ramp, jump and line](helper_functions/fit_drift_zone.m) on
   each time scale. Account for a finite window straddling a jump. Require
   at least five interior measurements spanning the proposed change and
   five on each flank. Refit both boundaries after withholding contiguous
   blocks and excluding overlapping windows and padding. The ramp must
   improve interior mean absolute error over both alternatives by more
   than the larger of 0.4 ms and 15% of its own error. Require at most
   5 ms spread in predicted delay across refits and 15 ms held-out
   absolute p95. These local limits are provisional.
4. [Measure rate consistency](helper_functions/drift_zone_rates.m)
   directly from the accepted delays after removing ordinary local drift.
   A correction requires at least 30 s. Five overlapping windows each span
   half the zone and start every eighth of its duration. Include only
   observations fully inside the zone, assigned to windows by their centers.
   Each window needs five or more centers, coverage in its first and last
   quarters and no internal gap above 45% of its length. Use the median of
   all pairwise slopes in each window. All five slopes must have the sign of
   the added drift, with the largest magnitude at most twice the smallest.
5. [Compare the evidence](helper_functions/select_drift_evidence.m).
   Prefer supported Mastoid, EOG_M2, ECG and EOG_bipolar in that order.
   Within each pair, prefer the finest supported scale, including beat
   timing for ECG. Compare fitted changes
   at every knot within 5 ms. For another reliable pair that cannot fit its
   own knots, compare detrended flank medians with at least four observations
   per side. A discrepancy above 7.5 ms blocks correction. With at least five
   well-distributed interior observations, the observed slope across the
   proposed duration must also support the same direction and increment
   within 5 ms. A constant difference between pairs cancels. Contradictory
   reliable evidence stops export. A ramp that passes the prediction
   checks but has too few measurements in the five overlapping windows
   can corroborate independently established knots. It cannot authorize
   a correction alone. One signal can suffice when the others are unusable.
   Multiple resolutions of one pair count only once.
6. [Fit the common clock](helper_functions/fit_recording_drift.m) with
   the validated boundaries fixed. Alternate the ordinary slope from the
   original ten bins with signed increments from local flanks. Require
   convergence within 0.1 ms, agreement with the local changes within 5 ms
   and with the predicted boundary delays within 15 ms. Check the remaining
   ordinary intervals for residual trends above 15 ms where supported.
   Local observations never add votes to the recording-wide bins.

#### Rapid changes at the matched recording boundaries

With continuous triggers, probe up to 16 minutes at each usable matched
endpoint, within one uninterrupted interval of at least five minutes.
The dedicated terminal fit below takes priority. Remeasure the original
10 s and 20 s windows and individual QRS complexes even when the regular
grid lacks a flank. Fit the free boundary against the known endpoint,
reversing time for an opening change. A supported interior change keeps
its observed boundaries.

For changes up to ten minutes, require an observed increment of at
least 8 ms and five times local noise. Retain the rate consistency,
held-out step and line comparisons, spread and error limits. Check
other available signals for contradictions. Freeze the accepted change
before scanning the remaining delays. After resampling,
[verify the delivered change](helper_functions/verify_boundary_drift.m)
in the interior and check the ordinary flank, free boundary and endpoint.
The delivery filter excludes one minute at the edge. Require at least
five verifiable interior observations beyond that guard and apply the
gap limit over the remaining span. The [local ECG validation](#local-ecg-validation)
can account for a fixed bias at both boundaries. Retain the raw delays
to check reproduction of the signed change.

#### Iterative drift detection

With continuous triggers, one change can obscure a second change anywhere
in the recording. Step 4 [repeats the search](helper_functions/fit_recording_drift.m)
on the original delay measurements after subtracting accepted increments.
Each increment stays constant after its ramp ends. The search excludes
those intervals and respects trigger segments and clinical restarts.

On each pass, each uninterrupted interval can contribute one new sustained
change. Prefer the lowest ratio of held-out ramp error to the better of
the line and step errors. If a new change falls in a previously used
flank, remeasure the earlier ramp without that neighbor. A revision needs
the same two witnesses, direction, at least 50% overlap relative to the
longer ramp and lower held-out ramp error. Check for newly exposed rapid
changes and revisit the final uninterrupted interval. Reuse unchanged
boundary measurements and keep earlier unresolved contrasts for review.

Once the search stabilizes, refit the common clock on the original
measurements. A failed held-out prediction, unstable or ambiguous
drift, or excessive trend between changes triggers a wider sustained
search. It tests durations through 240 minutes, with up to 180 minutes
on either side of an interior search center or 360 minutes of context
at a true recording boundary. This leaves room for the required ordinary
flank of at least half the change duration. A candidate at the ordinary 90-minute
ceiling can also trigger a longer boundary comparison when both witnesses
favor it. All the usual corroboration, slope and prediction limits apply.

One method can pass its own checks while other methods fail timing
validation. If that leaves the clock on hold for lack of corroboration,
the same wider search runs once before waveform pooling. It requires a
timing failure of the kinds listed above. Missing coverage or inconsistent
polarity alone cannot trigger this retry. A corroborated clock and
leading-trigger alignment retain their existing checks.

The log retains the initial rejection and records whether the refit passed.
If the wider search finds no supported change, an original error still
stops alignment. A provisional clock keeps its hold and the same options
for pooling sparse evidence. A new supported change requires a fresh fit
on the original measurements and all local and recording-wide checks.
An unfinished search after eight passes stops alignment for review.

#### Sustained changes

For continuous triggers the [sustained scan](helper_functions/detect_sustained_drift.m)
looks for slower changes that need more than the short scan's 11-minute
contrast to accumulate. It searches the original measurements within each
segment and clinical interval, separately from previously accepted ramps.
It compares a continuous ramp with an abrupt step and a straight line on
withheld contiguous blocks. Two signals must support the same signed change,
including at least one scalp comparison. The five overlapping rate estimates
test consistency through the rise or fall. A position-related change in ECG
alone cannot establish a sustained ramp. The scan uses the same ECG
polarity decision as the rapid detector for each trigger segment. With
undecided polarity, ECG can neither support nor veto a sustained change.

On shorter segments a single rate change at a recording edge can resemble
an interior change in the opposite direction. If the scan reaches a true
recording boundary, test that alternative before reserving the interior
interval. Both original signals must pass the one-sided checks and each
must have a smaller absolute error on the same observations. The ordinary
boundary scan still has to confirm the change.

For an interior change, the provisional search spans 10–90 minutes on a
two-minute grid. Each signal needs five measurements on each flank and
eight inside. Its change must reach at least 4 ms and at least four
times its median absolute residual.
The fitted intervals must overlap by at least half the longer duration,
with signed increments agreeing within 3 ms. The mean rate in each
overlapping interval must fall between half and twice the fitted extra
rate, in the same direction. Withheld predictions must beat both simpler
models for each signal and stay within a 5 ms spread across refits.

**Changes at either matched trigger boundary.** The interior rapid detector
tests two short medians about 11 minutes apart. A slow change can stay
below its 8 ms contrast even when it accumulates appreciable delay over
an hour. The interior search needs a prior flank, which is unavailable
at time zero. An additional search therefore anchors the start at the
first matched trigger and estimates only the change observed from there.
It cannot determine when the physical change began before that trigger.
At the final matched trigger, mirror both time and delay to perform the
same test in reverse. Convert the result back to forward EDF time so a
positive increment still means increasing HD delay.

- Search only at a true matched endpoint included in the usable interval.
  The ordinary scan uses up to 150 minutes in the adjacent uninterrupted segment, stopping
  at any previously accepted zone. A shortened usable interval, an
  interior disconnect or a clinical restart cannot supply an endpoint.
- Start by searching 10–90 minutes from the endpoint in one-minute
  increments. Each supporting signal needs a measurement in the first
  two minutes, coverage in the first and last thirds of the ramp, and
  ordinary evidence spanning at least 20 minutes or half the ramp
  duration, whichever is longer. Withhold contiguous blocks and reject
  endpoint changes over 5 minutes or a quarter of the ramp duration,
  whichever is larger.
- Keep the 4 ms minimum, rate-consistency tests, held-out comparisons
  and two-signal requirement. Prefer two scalp comparisons when available.
  ECG can corroborate a scalp comparison.

The recording-wide refit estimates the initial offset and ordinary slope
with all verified increments held fixed. The recording figure marks the
limits of each change. The `_sustained.csv`
report gives the timing, witnesses, prediction errors, discovery pass
(`search_pass`) and whether the recording-wide retry was active
(`extended`). Step 6
[checks both witnesses](helper_functions/verify_sustained_drift.m) before,
inside and after the ramp and writes `_sustained_delivery.csv`. For a
change at the first or last trigger, the corresponding outside counts
are zero. Step 6 checks
coverage in both halves and compares reproduction errors in the first
third from the endpoint with the opposite third and adjacent ordinary interval.
Losing the evidence or failing to reproduce the change stops export.

#### Drift that persists to the end of the recording

In continuous mode the pipeline [screens the last uninterrupted clinical
interval](helper_functions/detect_terminal_drift.m) before looking for
temporary changes. A shortened final usable range cannot establish drift
through the last trigger. The screen looks for a sustained change between
early and late rates when one line misses the 15 ms absolute p95 or 10 ms
late median target. A proposal alone cannot authorize a correction.

The [terminal fit](helper_functions/fit_terminal_drift.m) compares a
continuous slope change with a jump and a line. It requires measurements
on both sides of the onset and near the last trigger. It holds the right
endpoint fixed and keeps the first-level rate consistency, 5 ms prediction
spread and 15 ms held-out p95 requirements. The [refinement
pass](helper_functions/refine_terminal_drift.m) uses the 10 s grid to
localize the onset when supported and prefers 20 s measurements for
assessing sustained rates. The regular grid determines the provisional
slopes.

Only a supported first change with excessive residual error or prediction
spread triggers [one additional fit](helper_functions/fit_residual_drift.m).
It fits a signed linear increment to the residual delays. The new slope
can continue to the last trigger or return to the first accelerated or
decelerated rate. The accumulated delay persists. The correction remains
continuous and is applied once during resampling.

* Keep the first correction fixed. Divide the secondary interval into up
  to twelve contiguous blocks. Hold out each occupied interior block, exclude
  overlapping windows and padding, and re-estimate the extra slope and its
  boundaries. Surrounding measurements anchor the fit.
* Require the same sign and at most 50% deviation from the original extra
  slope in every refit. Only the secondary fit uses this rule in place of
  the five local rates and allows 10 ms prediction spread. Its held-out
  absolute p95 must stay within 15 ms and it must outperform a step and
  no extra correction.
* Subtract the proposed extra change and repeat the original first-level
  validation. These tests are conditional on the other correction.
  The recording-wide fit still holds out tenths with validated increments
  fixed. An unresolved additional contrast stops export.

#### Position and movement during a possible rate change

The [position diagnostic](helper_functions/drift_position_context.m) adds
available EDF `Pos.` and `Mvmt` traces to the local figures. It uses each
channel's own sampling rate and the segment's first paired EDF trigger as
time zero. Position values are native codes. Dashed lines mark transitions
between different codes sustained for at least 30 s each. Up to 30 s of
intervening transient codes are allowed. Missing samples break continuity.

Within three minutes of the proposed change, compare normalized median QRS
templates separately within EDF ECG II and HD Lm − Rm before and after
each sustained turn. Each side needs at least ten accepted beats in that
stable state within three minutes of the turn, excluding 15 s next to the
turn. A template correlation below 0.95 in either signal produces an
advisory in the log and figure. This provisional threshold flags possible
waveform changes that can affect cross-correlation timing. It does not
establish the cause of a timing change. These local diagnostics have no
vote in drift detection or selection. Missing channels simply omit the
corresponding traces. The recording-wide [ECG validation](#validate-ecg-by-position)
uses separate measurements from repeated positions.

#### Small changes without a supported local slope

With continuous triggers, an unresolved proposal can retain the common
clock with a warning. A conflict involving a supported correction or an
unresolved change in leading mode still requires review. For each proposing
pair, [check the common clock](helper_functions/verify_retained_drift.m)
using its regular windows in the same segment up to eight minutes on either
side. Require three or more observations in each five-minute flank and in
the central six minutes. Normally consecutive centers must be at most 180 s apart.
The original contrast and the absolute difference between flank medians
must each be at most 15 ms. Each absolute residual must also be within
15 ms, with the limited exception for a secondary comparison below.
For an ECG calibration with [validated position predictions](#validate-ecg-by-position),
only the peak residual is scored against the expected ECG measurement.
The contrast, flank difference and coverage checks always use the raw observations.

If the only failure is a single gap over 180 s and at most 240 s, check
[short-window coverage](helper_functions/check_drift_gap.m) for that pair
and segment. Three accepted 10 or 20 s windows must span both halves, with
at most 120 s between centers including the two regular endpoints. Keep
the windows disjoint from one another and the endpoints, including 3 s of
filter padding on each side. Require the same peak sign as both endpoints.
Every eligible short-window residual must be within ±15 ms, even for windows
outside the chosen three. For a position refit, score a short ECG window
against the frozen bias only if the native EDF position is stable throughout
that window. These observations contribute only to coverage.
They never increase regular counts or support a new slope through this check.

**An isolated secondary peak can trigger a separate check.** Two comparisons
can have slightly different fitted offsets and drift even when their
recording-wide fits agree within tolerance. If a secondary comparison
exceeds the peak residual limit against the selected clock, the pipeline
can [test its own prediction](helper_functions/check_secondary_drift.m)
with the disputed interval withheld. This is available only in continuous
mode, for a comparison with a full agreeing fit and no other failed local
check. A peak failure on the primary reference still stops alignment.
The gap exception above cannot be combined with this check.

1. Withhold the entire 16-minute neighborhood, bounded by the usable
   segment and clinical restart limits. Combine overlapping neighborhoods
   of the same comparison that contain an excessive peak. Exclude windows
   touching the withheld interval, including their 3 s filter margins.
   Repeat the normal fit checks with the original rate changes and restart
   boundaries fixed. The primary and secondary methods must still qualify
   and agree. The secondary prediction must be within 15 ms of the applied
   clock. The difference between its flank medians must be within 15 ms on
   the withheld regular windows. The same limit applies to peak error
   except for the isolated EOG_M2 case below.
2. Require the primary and at least one other agreeing full fit to support
   the common clock locally. Each needs consistent polarity, evidence in
   both flanks and the center, a regular measurement at every disputed
   center, and at least two fine measurements within 30 s of each such
   center. Require 10 or 20 s windows covering at least 80% of the local
   span, with no spacing above 60 s and the same polarity as the regular
   windows. Test each width separately.
3. Other reliable comparisons can veto the exception, including partial
   support. Check both fine grids and the regular grid. A matching signed
   proposal in the same group, a residual or flank change above 15 ms, or
   a change in the same direction of at least 8 ms from the opposite
   flank at a disputed center blocks the exception. The 8 ms threshold
   follows the minimum contrast in the initial drift scan.

**An isolated EOG_M2 excursion can generate a suspected M2 noise warning.**
With Mastoid as the reference, EOG_M2 can exceed 15 ms against its own
held-out prediction only at centers already over the common-clock limit.
The disputed centers must form a single run bracketed by in-limit
observations at most 180 s apart. All flank, coverage and contradiction
checks above still apply. Mastoid and bipolar EOG must each provide full
local support on the regular and fine grids. At every disputed regular
center require direct agreement among Mastoid, bipolar EOG and ECG within
15 ms of the clock and of one another. ECG needs a full agreeing raw fit
and the segment's locked polarity. Sparse ECG between these centers is
acceptable. A position-corrected global ECG comparison cannot supply this
evidence. The warning identifies a discrepancy specific to EOG_M2. It
does not establish which electrode caused it or change the sample timing.

If the checks pass, retain the original clock and issue a warning. The
zone plot shows the common-clock peak, held-out peak, omitted interval
and supporting comparisons. The recording MAT file stores the frozen
predicted difference and supporting methods and widths in
`probes{k}.retention(j).secondary`. The field is empty for ordinary cases.
For suspected M2 noise, `m2_warning` marks the exception and
`peak_support_sec` records the three simultaneous residuals in seconds.

After resampling, require at least 80% of the original accepted observations
on the regular grid to be confirmed at the same times with the same pair
and peak sign. Any gap exception must retain its original endpoints and
pass again using only confirmed short windows at identical centers, widths
and polarity. A secondary exception requires all original disputed centers
and the same supporting methods and widths. Subtract the frozen difference
between the held-out and applied fits from the delivered secondary lags.
Each disputed peak must also reproduce its original residual within 15 ms.
For an M2 warning, repeat the three-way comparison at the same centers
and require each supporting residual to reproduce within 15 ms.
A new held-out error over 15 ms blocks export.
Save the repeated checks in `retention_delivery`. No new peak exception
can be introduced at delivery. A new long gap requires review. Repeat
the limits on both original and delivered residuals for these matches.
Failure stops export. All recording-wide, regional and interruption checks
still apply. These thresholds are provisional.

#### Recording-wide checks

[fit_physiology_alignment](helper_functions/fit_physiology_alignment.m)
fits each signal pair separately. These provisional limits apply across the
usable recording.

1. Require at least 20 accepted windows and at least two in each of eight
   or more bins, including both ends. The largest gap including the edges
   must be at most 20% of the span. Require polarity consistency, allowing
   ECG polarity to differ between trigger segments.
2. Take the median delay and time in each nonempty bin. Use the median
   pairwise slope and median intercept. Refit with each bin withheld.
   The spread at either endpoint and in total change must stay within
   10 ms. Use zero drift if every estimated total change is within 5 ms.
   Otherwise the sign must be stable. The complete correction must stay within
   ±2.45 s of trigger time over the usable span, leaving a 50 ms margin
   inside the [correlation search](helper_functions/physiology_search_seconds.m).
3. Require a pooled held-out 95th percentile absolute error of at most
   15 ms. Fail if no pair passes. Use the first eligible reference in the
   table above for the entire recording. Compare **all** eligible models
   at both endpoints and every rate or restart boundary. Require pairwise
   agreement within 15 ms there and for each restart shift, and within
   10 ms for total ordinary drift. If secondary ECG disagrees, the
   [bias check](#validate-ecg-by-position) can test a corrected ECG
   refit against the same limits.

#### Corroborate the selected clock

[Compare measurements](helper_functions/corroborate_physiology.m) at
identical segment and window centers. Full fits that agree count as
corroboration, including EOG_M2 with EOG_bipolar. Check partial evidence
even when full fits exist. A comparison that failed polarity, stability,
search range or prediction checks cannot be recycled as partial support.

- A pair with insufficient full coverage can corroborate a noncardiac
  reference with at least ten shared accepted windows spanning at least
  half the usable interval, at least three bins with two observations,
  two or more per clinical era and consistent polarity. Require 90% of
  paired delays within 15 ms and no more than 10 ms change between the
  median differences in the first and last thirds of shared observations.
  Only the reference determines the initial fit. A persistent disagreement
  exceeding 15 ms in the same direction in at least 80% of distributed
  observations stops alignment unless the ECG bias checks below resolve it.
- If **ECG is the only qualifying full fit**, sparse accepted windows
  alone cannot clear the hold. Step 4 requires pooled confirmation from
  another comparison at any offset. If it is missing, the error remains
  `fit_physiology_alignment:ECGOnlyReviewRequired`. A single mastoid or
  EOG fit without ordinary or pooled support also stops for review.
  The plots, comparison table and model remain available for inspection.
- With continuous triggers, an ECG disagreement can invoke
  [secondary ECG validation](#validate-ecg-by-position). If the bias-corrected
  ECG refit confirms drift, corrected ECG can provide
  `partial support` for a scalp clock under the conditions below.
  A comparison labeled `position bias`, `constant bias` or `mixed bias`
  supplies no vote. Calibrated ECG is excluded from pooled corroboration.
  EOG can corroborate Mastoid through the ordinary checks. Its agreement
  alone cannot dismiss an ECG conflict. A distributed EOG comparison
  favoring ECG over Mastoid by at least 5 ms in half or more of the
  simultaneous windows still blocks the fallback.

#### Pool weak waveforms for corroboration

Pool when the clock needs corroboration or when ECG supplies the clock.
After the other Step 4 checks pass, [remeasure](helper_functions/measure_physiology_lags.m)
comparisons with insufficient coverage against the original fit. For an
ECG reference, include an agreeing full bipolar EOG fit if present. It
retains its original role even if pooling is inconclusive. Comparisons
that failed a fit check stay excluded. Pooling cannot select the reference,
move a boundary, resolve a disagreement or replace either full fit
required after a wide search.

1. Keep the original disjoint window grid, usable limits, signal quality
   screens, clipping masks and filter guards. Reserve 60 s of supported
   output at each segment edge. ECG requires a decided segment polarity.
   Combine signed sample products at **every** lag across ±2.5 s using
   only retained samples. Each window contributes in proportion to its
   samples and signal energy. No products span a gap.
2. [Test progressively longer blocks](helper_functions/pool_physiology_evidence.m).
   Divide the elapsed usable span into 80, 40, 20 and 10 equal parts,
   splitting each at segment boundaries. Then test whole segments and
   finally combine segments. Keep clinical restart eras separate throughout.
   Require at least ten usable windows, coverage in the first and last
   fifths, at least three tenths containing two or more observations each
   and at least four windows per clinical era. In each era, independently
   pool its first and last thirds by elapsed time, with at least two
   windows each. Require peaks of the same polarity as the chosen blocks,
   within 15 ms of zero and within 10 ms of each other. This guards against
   one event near the middle dominating both halves of a long block.
3. A block needs at least four windows. Find the largest absolute
   correlation across the full search. Reject an edge peak or a competing
   local maximum 15–150 ms away reaching 90% of its magnitude. The peak
   must be at least twice the strongest competitor beyond 150 ms.
   Repeat the search in each chronological half with a minimum ratio of
   1.5. All three peaks must have the same sign, lie within 15 ms of zero
   and span at most 10 ms. These reproducibility checks allow weak pooled
   correlations. Ordinary window correlation thresholds remain unchanged.
4. Select the finest scale where **every nonempty block** confirms the
   clock. A reproducible outlying peak or inconsistent confirmed polarity
   at any scale blocks alignment, even if the whole night agrees. Without
   any qualifying comparison the original review hold remains.

The thresholds are provisional. The `support` field lists agreeing full
fits, `partial_support` lists qualifying shared-window comparisons and
`pool.support` lists confirming pooled waveforms when pooling ran.
Unresolved candidates keep `review_required` set.

#### Refit ECG delays by position

For an ECG reference, attempt a refit as soon as the original clock
passes its checks and the position and
scalp evidence are available. [Measure ECG minus scalp delay](helper_functions/measure_ecg_position_bias.m)
at shared centers. Recenter the scalp correlation sums on each concurrent
ECG observation before pooling within a position episode and recording
tenth. A common clock error cancels in this difference. Each block needs
four windows and consistent full and split-half peaks. Report the scalp
derivations separately, then combine their medians with equal weight.

When ordinary windows lack support, retry calibration with clean fragments
from masked 60 s scalp windows. Each must retain at least 3 s. Keep the
original voltage, polarity, clipping and filter checks. A block using
fragments needs at least 60 clean seconds in total, including at least
15 s in each chronological half. The `fragments` column of
`_position_blocks.csv` identifies these contributions. They can estimate
ECG bias only. They cannot establish individual delays, authorize a
timing change independently or verify delivery.

Keep bias estimates separate by trigger segment and uninterrupted EDF
interval. Where the original fit verified an EDF restart, hold its
signed timing step fixed in every ECG refit, including every validation
fold. Repeat the local third checks with overlapping scalp blocks excluded
from calibration. Check the evidence on each side of the restart before
and after resampling. An unverified restart cannot be rescued by calibration.

The [position refit](helper_functions/refit_ecg_positions.m) uses these
provisional safeguards.

1. Require at least ten contributing centers, two separate episodes and
   two recording tenths per position in a single derivation. Require a
   common scalp derivation across supported codes within each segment.
   Reproducible small or constant biases also qualify. Simultaneous
   leads do not add minutes. Exclude estimates over 25 ms in magnitude or
   with more than 5 ms spread between derivations.
2. Withhold each tenth from calibration and clock fitting. To score a
   window, also exclude its position episode and adjacent filter padding
   from its bias estimate. Require predictions for at least 80% of accepted
   ECG observations and agreement with the final bias within 5 ms. Report
   gain over a constant when estimable. It does not gate a refit.
3. Subtract the bias from supported ECG delays and repeat the recording
   fit, preserving verified rate changes. Changing or unknown positions
   cannot train the clock. Retest drift boundaries and ordinary intervals.
   Keep the 15 ms held-out p95 limit overall and for each supported code.
   Verify the fitted clock against pooled scalp waveforms again, both
   before and after resampling. Unknown positions retain zero expected
   bias during delivery checks. No position code enters the sample map.
4. If the final pool lacks coverage, verification alone may use at least
   15 clean seconds in a 60 s scalp window. Individual delay estimation
   retains the 30 s minimum. Keep clipping and filter masks,
   peak tests and disagreement checks. Contradictions or failed verification
   stop export.

**Paired scalp residuals.** For each position refit, [compare the pooled
scalp delays](helper_functions/compare_ecg_refit_pool.m) on the original
and refitted ECG clocks before resampling. Both measurements use the same
scalp derivation, EDF windows, retained sample counts and pooling scale.
The log summarizes each derivation at its selected verification scale
to avoid counting overlapping blocks twice. It reports the number of
comparable blocks, median absolute residuals and median paired reduction.
Each block's `abs_gain_ms` is `abs(before_ms) - abs(after_ms)`. Positive
values indicate a smaller error after refitting.

The CSV retains individual signed delays at all scales. A reproducible
peak over 15 ms remains visible. Unmatched samples, ambiguous peaks or
polarity reversals have no paired gain. Because the refit can reuse
these observations and the refitted clock determines the selected
scale, this comparison is descriptive. It does not affect acceptance
or replace the held-out position checks.

#### Calibrate the ECG offset

QRS shape differences can bias the delay between clinical ECG and HD
`Lm − Rm`. If no position refit qualifies and ECG timing has passed
all required corroboration checks,
[test one constant adjustment](helper_functions/calibrate_ecg_offset.m)
against the pooled scalp measurements. The signed residual is the extra
HD advance in milliseconds. A negative residual reduces the advance.
The following thresholds are provisional.

1. Prefer Mastoid, then EOG_M2, then bipolar EOG. Use the selected
   pooling scale for each comparison. Require at least three blocks
   wholly in each half of usable EDF time and a block center in every
   quarter. A single whole-night peak can corroborate timing but cannot
   estimate the adjustment.
2. For the first comparison with this coverage, take the median block
   residual. Require a magnitude of at least 2 ms. At least 80% of blocks
   and all four quarter medians must share its sign. The quarter medians
   must span at most 5 ms. Predict each half using the other half's median.
   Both predictions must reduce median absolute residual by at least 1 ms.
   This split tests the offset adjustment only. The original ECG drift
   uses all eligible ECG observations.
3. Every supporting pooled signal must improve in each interval separated by
   clinical restarts. The first and last third peaks in each interval
   must both improve and finish within 5 ms of zero. Block and half-block
   residuals must stay within 15 ms. Ordinary supporting comparisons
   must retain or improve their median absolute agreement.
4. The original ECG fit must pass its 15 ms held-out p95 limit. Add the
   absolute adjustment to that p95 as a conservative upper bound. If the
   bound exceeds 15 ms, a knot exceeds 15 ms, or an eligible local
   ECG median exceeds 10 ms, the [position check](#validate-ecg-by-position)
   below can evaluate signed errors for a continuous recording
   without modeled clinical restarts. Keep every local restart limit,
   search margin and drift boundary limit. Repeat local timing checks on
   the proposed clock.

If calibration lacks support, keep the corroborated ECG clock. A failed
original timing check still stops alignment. Apply an accepted adjustment
once before resampling. The drift, local rate changes, trigger clocks and
restart shifts stay fixed. The recording MAT file preserves the original
pair models, holdout statistics and pooled measurements. Its
`recording_fit.offset_sec` gives the final advance at the first trigger.

#### Validate ECG by position

The [position report](helper_functions/ecg_position_report.m) describes
ECG timing even when a scalp comparison supplies the recording clock.
The [window labels](helper_functions/ecg_position_windows.m) use the original
EDF position sample rate, the first matched trigger of each segment and
the full 30 or 60 s measurement window. A turn, missing samples or an
outage inside a window leaves its position unknown. Native code zero is
valid. The report keeps ECG minus scalp differences at identical centers
so the common clock cancels. The recording figure shows the observations
by position and any frozen predictions separately.

**Secondary ECG with a scalp clock.** The pipeline first checks the raw
measurements. It then [estimates ECG bias](helper_functions/validate_secondary_ecg.m)
from simultaneous ECG minus reference delays. The common clock cancels
from this difference. The offset, drift, rate changes, restart steps
and sampled output stay fixed.

- **Diagnostic only.** If the raw checks pass, both continuous and leading
  modes still test for a reproducible bias on the final fit. A successful
  comparison is stored in `recording_fit.ecg_diagnostic`. The original
  corroboration roles, review decision and delivery requirements stay in
  force. Insufficient evidence leaves the residuals raw. A failure to
  reproduce the diagnostic estimate cannot by itself reject an alignment.
- **Used for validation.** In continuous mode, the existing fallback
  can resolve a conflict between estimates, an isolated ECG peak failure
  for a proposed change or a [local ECG delay failure](#local-ecg-validation)
  for an accepted change. These predictions stay in
  `recording_fit.secondary_ecg` and must pass the delivery checks below.
  Leading mode always requires the original evidence.

Both paths [compare raw and corrected errors](helper_functions/ecg_bias_summary.m)
on the same observations. After resampling, the comparison uses confirmed
interior windows and the original predictions. A window without a
prediction keeps its full raw error in both columns. The model comparisons
refer to the original fit only. No new model is learned from delivered data.

1. Use accepted measurements in the same trigger segment, clinical
   interval and position. Exclude the test episode, adjacent filter
   margins, the whole test tenth and disputed ECG neighborhoods. Require
   at least five training comparisons per prediction and at least two
   episodes with five paired predictions each per supported position.
2. Require predictions for 80% of accepted ECG windows. In each supported
   interval, at least two repeated positions must together improve the
   median absolute prediction error by at least 1 ms over a constant
   balanced across positions. Allow at most 25 ms of bias and 5 ms
   deviation from the corresponding position median. The ECG absolute
   error p95 must improve and stay within 15 ms overall and within each
   supported position. Unknown positions keep their raw errors.
3. If the position model lacks coverage or improvement for a recording-wide
   comparison, [test blocks of concurrent ECG and scalp evidence](helper_functions/secondary_ecg_blocks.m).
   The raw ECG fit must be eligible, within 25 ms of the reference and
   within 15 ms of its accumulated drift. Keep trigger segments and clinical
   intervals separate, even for a zero restart step. Use paired medians
   with at least five windows per episode and tenth. When evidence is
   sparse, pool weak waveforms from the selected scalp comparison against
   ECG, then try [clipping-masked fragments](#refit-ecg-delays-by-position)
   if necessary. Pooled polarity must match the selected scalp signal.
   A disagreement over 15 ms in a held-out block or a polarity conflict
   stops the retry, even if other blocks agree.
   - Prefer a repeatable position effect. Otherwise test a constant within
     the interval by withholding one recording tenth at a time. Give each
     tenth equal weight. Require three or more populated tenths spanning at
     least half the interval's observed ECG time, ten contributing windows,
     and ranges of at most 5 ms for both tenth and position medians.
     Require a median gain of at least 1 ms over zero bias and every
     held-out block error within 15 ms.
   - Require predictions for at least 80% of ECG windows in each interval,
     and check the ECG residuals and paired differences against 15 ms
     within each supported calibration group. For a constant, check ECG
     errors separately in each position, including brief stays without
     paired scalp measurements. Unknown positions retain their raw
     errors. No bias estimate is borrowed across intervals.
4. Recheck a failed recording-wide comparison with the predicted bias
   removed from ECG alone. A full ECG model must still agree under
   block deletion. Only the diagnostic ECG model is fitted again.
   Contradictory scalp timing, unstable polarity and conflicting restart
   shifts still require review. A previously agreeing raw ECG can retain
   its role when only a local delay needed validation.
5. Corrected ECG can provide partial support when its original full
   fit passed validation and stayed within 25 ms of the scalp clock.
   Apply the 10 ms accumulated drift agreement limit to the validated
   ECG refit. Differences in bias across positions or segments can tilt
   the original slope. Keep the raw drift difference for inspection.
   The corrected observations must pass the usual shared-window coverage,
   polarity, agreement and stability checks. Test them for unexplained
   runs or trends within each uninterrupted interval, including times
   without corresponding scalp observations. Repeat these checks after
   resampling with the frozen predictions and retain the full ECG
   reproduction and endpoint requirements. This partial support can clear
   a single scalp fit. It cannot establish the absolute offset independently,
   change the clock, resolve another local dispute or clear ECG-only timing.
6. For a disputed local peak the original contrast, flanks and gaps
   must pass unchanged. Require simultaneous agreement at each disputed
   center and local confirmation of the scalp reference on both the
   regular grid and a 10 or 20 s grid. Other reliable comparisons can
   veto the exception. Resampling must preserve these witnesses and
   original peaks. Repeat the 80% coverage and 15 ms checks on delivered
   ECG and paired observations with the same frozen predictions. A new
   delivery failure cannot initiate this fallback.

**Drift sensitivity.** Compare bin medians within the same position,
trigger segment and clinical interval after removing any verified ramps
and restart increments. Each median needs at least three observations.
Use the median of at least six pairwise slopes from at least two positions
spanning at least five bin steps. For an ECG reference, a difference
exceeding 10 ms over the usable span triggers a [scalp comparison](helper_functions/check_ecg_position_drift.m).
For each supporting pooled method with at least three separate blocks
in each half, center each slope on one half and predict the other,
evaluating delays at block midpoints. Keeping the original slope requires
at least one such method, median absolute errors within 15 ms and at
least 1 ms improvement over the alternative in both directions for every
tested method. Otherwise stop for review. This diagnostic never installs
an alternative slope.

**Prediction for a constant adjustment.** The [ECG bias check](helper_functions/validate_ecg_bias.m)
uses the original clock and fixed waveform measurements. Thresholds
are provisional.

1. For each stable ECG window, withhold its entire position episode and
   its recording tenth. Estimate the median ECG residual from at least
   five other windows in the same position, segment and clinical interval.
   Require at least two episodes with five predictions each for a position,
   and a reduction of at least 1 ms in median absolute error relative
   to zero on the original clock.
2. With the same exclusions, subtract the median residual of at least
   three disjoint training blocks from the scalp source selected for
   calibration. This predicts the ECG measurement relative to the scalp
   signals. The proposed adjustment and resampled measurements do not train
   the prediction. The original drift and the pooled waveform selection
   stay fixed throughout this check.
3. Require a measurable drift sensitivity within 10 ms and predictions
   for at least 80% of the original ECG observations across at least two
   position codes. Freeze membership using coverage alone. A failed
   prediction check vetoes this entire calibration path. Rescore the
   original signed tenfold errors after the constant adjustment against
   those predictions. Unknown or unsupported
   positions still count with an expected residual of zero. Absolute
   p95 must improve and stay within 15 ms overall and within 15 ms for
   every predicted code. Missing evidence leaves the ordinary margin in force.

For this constant adjustment the offset comes solely from the scalp
calibration. The position codes and predicted biases cannot create sampling
steps, establish a drift zone or corroborate an ECG-only recording.

#### Look for contradictory local evidence

[physiology_region_checks](helper_functions/physiology_region_checks.m)
reports each pair by segment and by recording-wide time bin. It computes
signed median error, absolute 95th percentile, window count, observed span
and robust residual slope times that span. A bin crossing a restart is
checked separately on each side. It has no combined slope. For the chosen
reference, `holdout_median_sec` shows the signed error with the bin or
whole segment withheld. Segment holdouts require the remaining data to
support another reliable fit. These estimates are diagnostic only.

A **provisional 50 ms** local limit complements the tighter global checks.
A region fails when at least three and at least 60% of its observations
exceed that limit in the same direction, or three consecutive accepted
observations do so within 180 seconds. A coherent change above 50 ms also
fails. The trend requires six or more observations spanning at least
180 seconds, no gap greater than half the span and at least 75% within
15 ms of the local trend. A single 20 ms deviation cannot trigger this
regional check.

A secondary discrepancy raises a review warning when the chosen reference
is within 15 ms at three or more matching times covering at least 75% of
the contradictory observations. Persistent disagreement from a globally
supported comparison still stops export when it involves at least six
observations spanning five minutes. Missing measurements alone do not
invalidate a continuous segment.

#### Resolve regional disagreements from unstable ECG polarity

In continuous mode, ECG may have clear local peaks yet fail the recording
fit with `fit_physiology_alignment:UnstablePolarity`. When Mastoid supplies
the clock, [check each disputed time](helper_functions/check_unstable_ecg.m)
from both the segment and bin tests. The following conditions allow a
visible warning while keeping the mastoid correction.

* ECG polarity must be inconsistent in the affected segment. A validated
  EOG fit or qualifying partial EOG support must corroborate Mastoid.
* Within five minutes on either side of each disputed time, require at
  least three distinct centers for Mastoid and three for the corroborating
  EOG comparison. Require a shared center within three minutes. All must
  be in the same trigger segment and uninterrupted clinical interval.
* Alongside accepted measurements, this local check can use weak peaks
  with absolute correlation at least 0.08 that pass both ordinary peak
  separation tests. These peaks come from the full lag search. They
  cannot fit a clock, qualify a corroborating pair or count toward the
  ordinary coverage limits. Every qualifying local observation of both
  comparisons must have its expected polarity and agree with the mastoid
  clock within 15 ms.
* Repeat the check after resampling, including original conflicts even
  if ECG peaks disappear. Require the same EOG comparison and matching
  window times and polarities before and after correction. Missing local
  support or a contradictory check stops export.

The log and recording-wide timing figure flag the discrepancy. The
original ECG delays and regional review rows remain available for
inspection. The existing checks for leading alignment and other ECG
failure reasons still apply.

#### Check the transition beyond observed triggers

In **continuous** mode, the trigger matcher checks pulse intervals, amplifier
markers and re-locks. The recording-wide and regional checks still apply.
In **leading** mode, [detect_physiology_interruptions](helper_functions/detect_physiology_interruptions.m)
also checks the corrected residuals at the last paired pulse and throughout
the projection. It requires the same comparison on both sides of the
transition with at least three observations per side. Across all pairs,
projection gaps over 30 minutes, uncovered edges over 10 minutes, or
three minutes at the lag search limit without another accepted comparison
stop export. An HD amplifier interruption anywhere in a leading segment
also stops export.

The detector compares three-window median residuals on each side of a
candidate. The minimum step is 50 ms plus 10 ms times the gap as a fraction
of usable duration. It also compares a single residual level against
a shared slope with a step, using up to eight observations per side and
only within-side slopes. The measured change and amplifier markers give
separate clues to the affected system. A negative step suggests HD time
loss and a positive step suggests EDF time loss. A conflicting or uncertain
attribution requires review. Both supported and unresolved material changes
block export. The pipeline never guesses a sample edit inside a gap.

#### Review the timing evidence

The suffixes below refer to files preserved inside the bundle with prefix
`<subject>_physiology_<timestamp>`. For a CSV such as `_windows.csv`,
the queryable table is `/recording/windows`.

| Suffix | Contents |
| --- | --- |
| `_windows.csv` | Original measurements, segment index, local seconds and elapsed EDF seconds |
| `_corroboration.csv`, `_delivered_corroboration.csv` | Roles, fitted differences, shared coverage, paired delays, EOG comparisons and delivery checks. For bias-corrected secondary ECG, `position_corrected` identifies the comparison, `raw_drift_difference_ms` records the original difference and `drift_difference_ms` reports the refit used for agreement |
| `_pool.csv`, `_delivered_pool.csv` | When pooling has usable samples, block centers, retained seconds, peak strength, competitor ratio, residual lags for each block and both halves, status and selected scale |
| `_position_blocks.csv`, `_position_bias.csv` | ECG minus scalp measurements by episode and recording tenth, and summaries per derivation and position |
| `_position_refit.csv` | Proposed ECG bias in ms, withheld gain, window count and error p95 for each supported segment, clinical interval and position |
| `_position_refit_pool.csv` | Paired scalp residuals before and after the ECG position refit, absolute error reduction in ms, comparison status and selected pooling scale. Also saved in `recording_fit.ecg_position.pool_comparison` |
| `_ecg_calibration.csv` | For constant calibration, original advance, source, block count, half estimates and held-out gains, proposed and applied adjustment in ms, and decision reason |
| `_ecg_positions.csv` | Pre-calibration ECG residuals, episode counts, held-out median absolute errors and paired mastoid differences by segment, clinical interval and position |
| `_ecg_position_windows.csv` | Accepted ECG observations, positions, same-time scalp differences, training exclusions and available held-out predictions in seconds |
| `_ecg_bias_summary.csv` | Scalp reference only. Method, use in validation, coverage, raw and scored absolute p95 residuals and median absolute paired differences in ms before and after resampling. The original row includes maximum model and accumulated drift differences when available |
| `_ecg_diagnostic.csv`, `_delivered_ecg_diagnostic.csv`, `_ecg_diagnostic_blocks.csv` | Diagnostic only. Original and delivered ECG residuals, fixed predictions and scored errors in seconds, plus training blocks when used |
| `_secondary_ecg.csv`, `_delivered_secondary_ecg.csv` | Secondary ECG fallback only. Raw ECG residuals, paired differences, held-out predictions, scored errors and delivery checks |
| `_secondary_ecg_blocks.csv` | Block fallback only. Paired or pooled ECG minus scalp delays by segment, clinical interval, position episode and recording tenth |
| `_ecg_sensitivity.csv` | Opposite-half scalp prediction errors for materially different drift estimates, when testable |
| `_delivered_ecg_position.csv` | When active, raw ECG delays, expected biases and scored errors on the confirmed delivery grid |
| `.mat` | Recording-wide fit and pair decisions, clock, usable limits, regional diagnostics, delivery evidence and timing failure if present |
| `_regions.csv`, `_delivered_regions.csv` | Segment and bin checks before and after resampling, in seconds. Missing or unsupported estimates are `NaN` |
| `_ecg_checks.csv`, `_delivered_ecg_checks.csv` | For disputed unstable ECG, the corroborating EOG comparison, local counts, distance to the nearest shared window in seconds and outcome at each time |
| `_delivered.csv` | Remeasured windows, with newly accepted or sign-inconsistent peaks excluded from confirmation |
| `_delivered_interruptions.csv` | Leading-mode projection checks repeated on the confirmed waveform measurements |
| `_zoneNN_delivery.csv` | Counts, medians, absolute p95 and status for each local delivery check |
| `_terminal.csv`, `_terminal_delivery.csv` | Terminal and secondary checks before and after resampling, including the source and fixed bias used per region |

The recording MAT file includes `probes` with segment-local observations,
rejected measurements, comparison models and boundary sensitivity ranges.
`context` stores position and movement traces, sustained transitions, beat
counts and template correlations. Unavailable correlations are `NaN`.
`fit.rates` records the five slopes in ppm and their consistency check.
`corroborating_pairs` lists supporting comparisons. For proposals retained
without a correction, `retention` and `retention_delivery` record the
original and matched coverage, residuals and flank differences. When short
windows supply coverage, `gap` includes the regular endpoints, eligible
observations, selected centers and maximum spacing in seconds.
`step4_6_drift_zoneNN.png` shows each candidate, including rejected ones.
The left column shows the wider neighborhood, normally 12 minutes on
either side of the change. The right column zooms in on the fitted ramp
or, if unavailable, the original candidate. Both columns use time from
the segment's first matched pulse. The four pairs share one delay scale
in milliseconds. The first row identifies the pair used for the local fit.
The orange ramp and dashed alternative jump appear only there, over the
interval used for fitting. The shaded band marks the proposed ramp across
rows. The green line shows the recording model when available. A proposed
duration shorter than one window cannot be resolved from those measurements.

Markers distinguish accepted 10 s, 20 s and regular observations. An ECG
fit based on individual beats also shows the QRS measurements. Overlapping
probes in the same segment can supply extra context in the wider view.
The plot counts each center once per pair and window length. No additional
observations enter the fit. Triangles mark off-scale delays. The coverage
panel refers to the original probe. Green circles identify short windows
selected for the initial gap check. Delivery can select a different triple
from the same eligible measurements if a window fails confirmation.
`step6_drift_zoneNN_delivery.png` adds the local pair's confirmed residuals
after resampling. `recording_fit.zones` uses recording-wide EDF time.

For a change found by the dedicated terminal detector, the MAT file stores `terminal`
with the initial and revalidated fits, optional secondary fit, original
measurements, corroborating comparisons and delivery results.
`step4_6_terminal_drift.png` and `step6_terminal_drift_delivery.png`
show the timing model, the residuals after the first correction and the
remeasured delays when available.

For an isolated auxiliary outage, `_auxiliary_candidates.csv` records the
flatline and original run numbers. `_auxiliary.mat` preserves the original
pairs and runs alongside the corrected segments, and `_triggers.csv`
retains the observed EDF times with an `auxiliary_shift_sec` column.
`_auxiliary.csv` and `_delivered_auxiliary.csv` give the signed step,
corroborating pairs and local residuals on the recording clock. Times
start at the first paired EDF pulse. The extra `step4_3_auxiliaryNN.png`
figure shows the trigger discrepancy and local physiological checks.

The log and `_clinical_flatlines.csv` record every shared clinical flatline
lasting at least one second inside the paired interval. The assessment
distinguishes synchronized loss from differing onset or recovery times
and insufficient flank activity. Only synchronized outages qualify for
restart fitting or a wide search. `_restart_candidates.csv` records each proposed timing
boundary and the associated gap in seconds since the first paired EDF pulse. Equal
`before_segment` and `after_segment` identify a clinical outage inside one
trigger segment. In this case the gap times are the flatline edges. The MAT
file stores `recording_fit.local_holdout_p95_sec` for modeled shifts, with
one row per signal pair and one column per chronological local third.
When the model reaches local verification, `_restarts.csv` and
`_delivered_restarts.csv` record the signed shift, evidence and residuals
on both sides before and after resampling, respectively. The recording
plot marks flatline edges in teal and breaks the fitted line at the gap.

For a wide retry, `_ordinary_windows.csv` retains the initial failed
measurements. The Step 4 wide-search figure, `_wide_peaks.csv`,
`_wide_checks.csv` and `_wide.mat` show the candidate evidence, including
unconfirmed peaks. The MAT file retains the original shared flatlines.
The main window tables and fitted delays use the recentered clock.
Restart tables report `coarse_sec`, the residual `shift_sec` and their
sum `total_shift_sec`. The recording MAT file saves the actual per-segment
resampling parameters in `sampling`.

The range report records the segment start on the EDF clock, accepted
and confirmed reference counts and the local `physiology_status`. A
`projected` row has no local reference confirmation. A `sparse` row has
one or two confirmations. Check `recording_timing` and `timing_error` for
the overall timing decision and the log for final EDF export.

Review each segment under `/segments/NN`. The preserved CSV with no
suffix after `segNN` maps to `windows`. Other table names follow the suffix.

- `<subject>_physiology_<timestamp>_segNN.csv` records elapsed seconds from
  the segment start, source pair, delay in seconds, signed peak, nearby and
  distant competing peak magnitudes and window status. The `masked` flag
  identifies recovery attempts. `retained_fraction` is the fraction of
  central samples available to the lag search. Only `accepted`
  windows enter the fit.
- `_channels.csv` lists each window's pair, system, source channel and
  screening status. Shared inputs appear once per pair. For a signal with
  several faults the recorded status takes the first applicable reason in
  this order — nonfinite, flat, clipped, high voltage. A status of `ok`
  refers to that input alone. The main CSV records the comparison outcome.
  The log summarizes window counts by channel and status.
- `_triggers.csv` records observed EDF elapsed time (`time_sec`), HD
  elapsed time (`eeg_elapsed_sec`) and `residual_sec` for each matched pulse.
- `_interruptions.csv` records the projected timing checks, including the
  corrected residual contrast, fitted step, threshold, bracketing times and
  device hypotheses. Continuous segments have no projection checks.
- The per-segment `.mat` stores local timing, trigger residuals, source
  quality, polarity and, after resampling, supported sample bounds and
  the segment's reference statistics.
- `step4_4_segNN_physiology.png` shows the local measurements, trigger
  residuals and the common clock evaluated in local time.
  `step4_5_recording_physiology.png` shows the whole night, residuals
  before and after resampling, the ten bins, trigger gaps, projected
  timing and any shortened check interval. Amber segments have no accepted
  reference windows before resampling. With supported secondary ECG
  predictions, a separate panel shows the raw and corrected residuals,
  identifies whether predictions were used for validation, and marks
  windows without a prediction with gray crosses.

The fit measures relative timing. Hardware attribution requires additional evidence.

### 5. Truncate and order the HD-EEG channels

For each retained segment, the required Stanford channels are selected from the
full HD-EEG recording in a fixed clinical order. The vertical EOG channel
supports QA and the faulty-mastoid replacement pathway. When mastoid or
ECG timing needs delivery checks, the pipeline temporarily carries
the native HD `Lm − Rm` difference through Step 6 for verification. This
extra row is removed before Step 7 and never written to the EDF.

<details>
<summary><strong>Technical details: channel mapping</strong></summary>

[`get_hd_eeg_channel_mapping.m`](helper_functions/get_hd_eeg_channel_mapping.m)
defines the following default label mapping, shared by
[`truncate_eeg_segments.m`](helper_functions/truncate_eeg_segments.m) and the
final QA functions:

| Aligned label | Stanford HD-EEG label | Role |
| --- | --- | --- |
| `Fp1` | `L1` | EDF EEG |
| `Fp2` | `R1` | EDF EEG; also faulty-path `E2` source |
| `F3` | `LL2` | EDF EEG |
| `F4` | `RR2` | EDF EEG |
| `C3` | `LA2` | EDF EEG |
| `C4` | `RA2` | EDF EEG |
| `O1` | `LL11` | EDF EEG |
| `O2` | `RR11` | EDF EEG |
| `M1` | `LD6` | HD reference and faulty-path `M1` source |
| `M2` | `RD6` | HD reference and faulty-path `M2` source |
| `VEOGL` | `VEOGL` | EOG QA and faulty-path `E1` source |

`channel_overrides` can replace any of these eleven aligned-channel sources,
including `M1`, `M2`, and `VEOGL`. Invalid cell-array formats, unknown aligned
names, and repeated aligned names cause an error. Truncation also requires
each selected HD-EEG source label to exist in the recording. Replacing a
mastoid source changes every aligned derivation that uses it; replacing `Fp2`
also changes its use as the faulty-path `E2` source.

Truncation returns one cell per matched segment, with channels in rows and the
inclusive range `eeg_start_sample:eeg_end_sample` in columns. Missing mapped
labels cause an error. A segment with constant values throughout every
mapped source also stops export, even if the cardiac trace is usable.
The entry point defines `aligned_eeg_channel_names` once and passes it
explicitly to truncation, resampling, and concatenation rather than storing the
list as an ad hoc field in `eeg_input` or `edf_input`.

</details>

### 6. Filter and resample each segment onto the EDF clock

Each continuous HD-EEG segment is mean-centered, high-pass filtered, protected
against aliasing, and evaluated directly on the exact 256 Hz EDF sample grid.
The fitted trigger clock determines the initial sampling positions.
Physiological refinement adjusts both the offset and the rate in
the same interpolation pass throughout the matched segment, including any
extrapolated portion. Each segment uses its own trigger fit.

<details>
<summary><strong>Technical details: timing and exact output length</strong></summary>

The observed or projected EDF bounds determine the output size.

```text
target_sample_span = (edf_end - edf_start) * (edf_Fs / edf_trigger_Fs)
output_count       = round(target_sample_span) + 1
```

The `+1` includes both anchor positions. Let `t = k / edf_Fs` be the
clinical time of zero-based output index `k` within the segment. Step 4.5
estimates the **additional** HD delay after trigger alignment.
[segment_physiology_timing](helper_functions/segment_physiology_timing.m)
expresses the common fit in local time. The local intercept is
`a = A + B*T_i` plus all restart shifts through the start of segment
`i`. The ordinary slope is `b = B`. Temporary rate changes remain
separate, with boundaries expressed relative to the segment start.
Step 6 uses the same inverse trigger clock as Step 4.4 to compute the
zero-based source position.

```text
trigger_hd_rate = nominal_hd_Fs / (1 + d)
source_position = trigger_hd_rate * (t + delay(T_i + t) - c)
effective_hd_Fs = trigger_hd_rate * (1 + local_delay_slope)
```

Outside a zone the local delay slope is `b`. Within a zone it is
`b + delta_j/(end_j - start_j)`. The sample mapping must increase
strictly. A single filter design covers the slowest and fastest rates
in the segment. A clinical outage leaves the HD filter continuous when
its trigger clock is continuous. The resampler skips all output indices
inside the outage and excludes the apparent rate across the step from
filter design. The Step 6 QA plots use the longest uninterrupted supported
span. This map applies to all HD rows. Clinical
channels and trigger samples retain their EDF time coordinates.
The helper asserts the target span is integral and verifies the output
length for every segment. For direct helper calls with legacy segment
tables lacking both fitted coefficients, the original endpoint ratio is
used. A partial fit raises an error.

</details>

<details>
<summary><strong>Technical details: filtering and interpolation</strong></summary>

[`resample_eeg_segments.m`](helper_functions/resample_eeg_segments.m) applies
the following operations to every channel:

1. Convert to double precision.
2. Subtract the channel mean.
3. Apply a zero-phase Butterworth high-pass using second-order sections and
   `filtfilt`: 80 dB final attenuation at 0.15 Hz and no more than 0.05 dB final
   loss at the 0.30 Hz passband edge.
4. Evaluate a Kaiser-windowed sinc kernel on the EDF grid. The same kernel
   combines fractional-delay interpolation with an 80 dB anti-aliasing design
   whose passband ends at 120 Hz and stopband begins at the 128 Hz EDF Nyquist
   frequency.

The sinc calculation is blockwise to avoid creating an hours-long dense weight
matrix, and it reflects sample indices at segment boundaries. Near 500 Hz, the
anti-aliasing design produces a 315-tap symmetric kernel. Very-low-frequency
high-pass transients can extend roughly 50–60 seconds from a segment edge, which
is important when interpreting short segments.

During this stage, the entry point reports each channel's high-pass filtering
and approximately 10% progress milestones for the exact-grid resampling of each
segment.

Because the entry point enables sanity plots, each resampled segment also produces a
5-by-2 trace comparison for the eight scalp and two HD mastoid source
channels: the mean-centered, high-pass, anti-alias-filtered signal on the input
grid versus the resampled signal on the EDF output grid. A second figure shows
a Welch spectrum of the resampled signals. `VEOGL` is excluded from these
plots.

</details>

### 6.1. Verify the delivered timing before channel substitution

The pipeline remeasures the resampled signals at the original window
centers. Each segment excludes unsupported edges and the first and last
60 seconds of supported data to avoid filter transients. ECG and both EOG
comparisons reuse their original polarity decisions. No second correction is fitted.

[verify_physiology_alignment](helper_functions/verify_physiology_alignment.m)
requires 80% of the reference's previously accepted interior windows to
pass with the same polarity across the recording. At least ten must remain
with observations in the first and last fifths of the usable span. The
95th percentile absolute prediction error must be at most 15 ms. The
expected delay is zero except for [validated ECG position predictions](#validate-ecg-by-position).
Reuse these predictions at the same segment and window center without
refitting. Each predicted position code must also retain 80% of its
interior observations and meet the 15 ms error limit separately. The
MAT file retains the raw `delivery.p95_abs_sec` and the scored
`delivery.validation_p95_sec`. Regional checks
repeat against zero delay. Leading mode repeats the projection checks on
confirmed measurements. A failure stops export.

Repeat the corroboration checks on confirmed observations. Require at
least ten confirmed interior windows and 80% retention with both ends
represented for each other full fit. The 95th percentile absolute change
from its expected residual must be at most 15 ms. This checks preservation
of any observed lead bias. Required partial corroboration must survive
delivery. Secondary ECG uses its frozen predictions and the same groups
as before resampling, including one group per interval for a constant.
For pooled evidence, remeasure the resampled waveform with the original
window membership and retained sample counts. Each supporting comparison
must confirm the same blocks at the same scale and polarity. The peak
in each selected block must reproduce within 10 ms of its original
residual minus any applied ECG adjustment. A new comparison cannot
replace lost evidence.

After calibration, require lower median absolute residuals for each
supporting pooled signal in every clinical interval and for the calibration
source in both halves of the night. In each interval, the median of the
original minus delivered block delays must reproduce the adjustment
within 2 ms or half its magnitude, whichever is smaller. A delivery
failure stops export.

For an isolated temporary change, [verify local delivery](helper_functions/verify_drift_zone.m)
using the same pair, time scale and polarity. Verify the two-minute flanks,
both boundary neighborhoods and the interior separately. Each requires
80% confirmation, absolute p95 at most 15 ms and absolute median at most
10 ms. The median residual must change by at most 5 ms between flanks.
An unsupported or failed local check stops export even if the full-night
95th percentile passes.

[Terminal verification](helper_functions/verify_terminal_drift.m) replaces
the return boundary and following flank with a one-sided check of the final
four minutes. Require at least three matched measurements, including one
in the final two minutes. The primary comparison must verify the first
onset, the interiors and the tail.

Only missing secondary boundary or flank evidence can use another pair.
That pair must recover the incremental change independently, agree within
5 ms at every knot and have a fixed bias within 15 ms. Subtract that bias
only for verification. A pair used to compare flanks must verify both.
Repeat the checks using the same original sources, times, polarities and
biases after resampling. A disagreement, missing required evidence or
failed residual check blocks export.

#### Local ECG validation

For an accepted ECG rate change, [read the native position channel](helper_functions/ecg_drift_positions.m)
over the entire local fit. A turn, missing position or clinical interruption
rules out a fixed allowance. This applies to rapid changes at the beginning,
middle or end and to the separate terminal model, including its extra ramp.

- A verified ECG position refit supplies the bias for the matching segment,
  clinical interval and position.
- With a scalp clock, try the secondary ECG check only when a local delay
  or boundary prediction fails. For this fallback and for the optional
  constant calibration, require held-out predictions from within the probe
  whose training exclusions cover its entire interval. The predictions
  must agree within 5 ms and have magnitude at most 25 ms.

[Freeze one bias](helper_functions/score_ecg_drift.m) before resampling.
Use it for every knot and subtract it once when scoring delivered delays.
For a terminal witness, add its fixed difference from the reference to
the reference bias. The reports give the total in `expected_bias_ms`.
The MAT file retains raw and scored delays. Coverage, polarity, signed
changes, slopes and the sample map receive no local bias adjustment.

### 7. Concatenate segments and zero-fill the EDF timeline

The resampled segments are placed at their matching positions on an array with
the exact length of the original EDF C3 channel. Samples before the first
segment, between segments and after the last
segment remain zero. The EDF time axis stays intact. Runs joined across a
verified auxiliary outage share one segment number and keep the HD samples
between the two bracketing pulses.
The final mapped input center must also fall inside the
same HD segment. Unsupported edge samples stay zero in the working
array and are excluded from the Step 8 mask. The code never fills them
with data from an adjacent segment.

<details>
<summary><strong>Technical details</strong></summary>

Matched EDF bounds are still expressed on the trigger-channel clock. With

```text
ratio = edf_Fs / edf_trigger_Fs
```

[`concatenate_eeg_segments.m`](helper_functions/concatenate_eeg_segments.m)
converts either inclusive one-based bound as

```text
scalp_sample = (trigger_sample - 1) * ratio + 1
```

The helper requires an integer ratio, chronological non-overlapping segments,
in-range bounds, and an exact agreement between each resampled segment's length
and its converted EDF bounds. It derives the total scalp sample count from the
length of `edf_input.DC_trace` and the trigger-to-scalp sampling-rate ratio,
then preallocates zeros so unmatched or unsafe regions are explicit in every
aligned channel, including `VEOGL`. Its second output is a logical vector
marking the supported portion of each placement range. Internal clinical
outages have false mask values, excluding padding from lead selection and
the voltage exceedance report.
[`usable_edf_mask.m`](helper_functions/usable_edf_mask.m) intersects that
mask with the selected interval of each segment. A range containing no
supported samples stops the run.

</details>

### 8. Detect faulty clinical mastoids and prepare final output channels

The clinical system imports direct electrode values and applies its display
montage afterward. All 12 direct rows therefore retain their original EDF
headers and native shared calibration; no channel is requantized or rescaled.
The data written into those rows depend on the clinical mastoid status.
Exported montage-generated rows and all other EDF signals remain exactly as
loaded.

<details>
<summary><strong>Technical details: detection, substitution, and bounds QA</strong></summary>

[`faulty_clinical_detection.m`](helper_functions/faulty_clinical_detection.m)
is called internally by `substitute_eeg_data`; the entry point does not pass a
separate fault flag. It examines direct `M1` and `M2` only within the logical
usable sample mask. For each mastoid it calculates the proportion satisfying
`abs(signal) >= 1000 uV`, then marks the clinical system faulty only when the
unrounded mean of those two proportions is greater than 2%. Its plain-text log
report includes selected and total sample counts, coverage, both channel
percentages, their mean, and a `NORMAL` or `FAULTY` status. Missing, duplicate,
wrong-rate, wrong-unit, wrong-length, `NaN`, or `Inf` inputs fail explicitly.

[`substitute_eeg_data.m`](helper_functions/substitute_eeg_data.m) uses the
following exact output derivations. The loaded collection remains
`signalCell_all`; the substituted collection is returned as `signalCell_final`
and is used for output-channel QA and EDF writing. The original
`signalCell_all` remains available for the clinical EOG alignment check.

| EDF channel | Normal clinical pathway | Faulty clinical pathway |
| --- | --- | --- |
| `Fp1` | aligned `Fp1 - M2` + clinical `M2` | aligned `Fp1` |
| `Fp2` | aligned `Fp2 - M1` + clinical `M1` | aligned `Fp2` |
| `F3` | aligned `F3 - M2` + clinical `M2` | aligned `F3` |
| `F4` | aligned `F4 - M1` + clinical `M1` | aligned `F4` |
| `C3` | aligned `C3 - M2` + clinical `M2` | aligned `C3` |
| `C4` | aligned `C4 - M1` + clinical `M1` | aligned `C4` |
| `O1` | aligned `O1 - M2` + clinical `M2` | aligned `O1` |
| `O2` | aligned `O2 - M1` + clinical `M1` | aligned `O2` |
| `M1` | clinical `M1` | aligned `M1` (default HD source `LD6`) |
| `M2` | clinical `M2` | aligned `M2` (default HD source `RD6`) |
| `E1` | clinical `E1` | aligned `VEOGL` |
| `E2` | clinical `E2` | aligned `Fp2` (default HD source `R1`) |

Thus, in the normal pathway, a clinical montage such as `C3:M2` displays

```text
(aligned C3 - aligned M2 + clinical M2) - clinical M2
    = aligned C3 - aligned M2
```

In the faulty pathway, the clinical montage subtracts the replaced HD mastoid
directly from the aligned active electrode. Because the same already-processed
aligned `Fp2` row serves both `Fp2` and `E2`, it is not filtered or resampled
twice.

In an HD gap the normal pathway stores the clinical reference in each
substituted scalp row, so the displayed mastoid-referenced EEG is zero.
The original clinical mastoids and EOG remain available. In the faulty
pathway all 12 HD-derived rows are zero in the gap.

Before substitution, the helper validates that all 12 direct labels occur
exactly once, are `uV` channels with a common samples-per-record value, and
share valid physical and int16 digital limits. It does not modify those limits.
It prints a 12-row table after substitution in the order `Fp1`, `Fp2`,
`F3`, `F4`, `C3`, `C4`, `O1`, `O2`, `M1`, `M2`, `E1`, `E2`. The table records
each channel's pathway-specific output derivation, shared physical limits, and
the percentage strictly outside those limits across all supported matched
samples. A restricted run prints a second table for the usable samples of
the same 12 output signals. Exact boundary values are allowed. The helper
returns unrounded usable and full percentages as its third and fourth
outputs, respectively. The tables display three decimals.

The step 8 figure plots every output sample in all 12 rows, with dotted
native physical bounds and y-limits extending 500 uV beyond them. After
printing the table and creating the requested figure, the helper applies the
5% threshold to the unrounded percentages in the usable range. Exceeding
the threshold stops EDF writing and leaves the figure open for inspection.

</details>

### 9. Run final sanity checks

Two additional views compare the aligned output with signals that remain in
their native recording context: a C3:M2 spectrogram comparison and a
four-trace EOG comparison. These are intended for human review before the
aligned EDF is used downstream.

<details>
<summary><strong>Technical details: QA figures</strong></summary>

[`sanity_check_spectrogram.m`](helper_functions/sanity_check_spectrogram.m)
compares:

- native HD-EEG `C3:M2`, calculated from the effective `C3` and `M2` source
  channels (default `LA2 - RD6`) after mean-centering and the same high-pass
  filter, at the original 500 Hz; and
- the clinical-montage result reconstructed as final EDF `C3 - M2`, which
  recovers the resampled, zero-padded HD-EEG `C3:M2` at the EDF rate under
  either clinical pathway.

Both use multitaper spectrograms over 0–40 Hz with shared color limits. Before
each call, the requested 0.05-second step is rounded upward to a whole number
of samples at that signal's sampling rate.
The native plot title names the effective sources, including any overrides.

[`sanity_check_eog.m`](helper_functions/sanity_check_eog.m) compares aligned
`VEOGL:M2` (default sources `VEOGL - RD6`) with `E2:M1`, `E1:M2`, and `E2:M2`
reconstructed from the original clinical EDF `E1`, `E2`, `M1`, and `M2` rows
in `signalCell_all` on a shared EDF time axis. Stored montage rows are ignored, so
the figure always compares the aligned HD-EEG signal against direct clinical
recordings rather than pathway-specific substituted output.
It accepts the same optional mapping to name the effective `VEOGL` and `M2`
sources in its HD-EEG plot title; the plotted data already come from the
aligned rows selected using that mapping.

With plotting enabled throughout the current entry point, it opens:

- inter-trigger interval comparisons;
- the native clinical EDF trigger, C3, M1, and E2 channels;
- the original/aligned/EDF trigger timeline;
- a clock-drift plot with one trace per segment;
- an extra warning plot only when automatic range selection shortens checks;
- a timing and residual plot for each segment and a recording-wide overview;
- per-segment time-trace and Welch-spectrum resampling checks;
- all 12 final output EDF rows with native writer bounds;
- native-versus-aligned C3:M2 spectrograms; and
- aligned-versus-clinical EOG traces.

These figures are saved automatically as step-numbered alignment-check PNGs in
the subject's `clinical` directory. Figures within the same step include an
execution-order index so alphabetical sorting preserves their intended order;
per-segment resampling filenames also include a zero-padded segment number.
The [`save_and_track_alignment_figure.m`](helper_functions/save_and_track_alignment_figure.m)
helper registers cleanup for the explicit returned figure handles before
exporting them. Clearing a captured
`figure_cleanup` therefore closes only those figures, and an export failure
still closes the tracked set without affecting unrelated figures. The current
filename tails after the common `<subject_code>_alignment_check_` prefix
are `step3_clinical_trigger_c3_m1_e2`, `step4_1_trigger_intervals`,
`step4_2_trigger_alignment`, `step4_3_clock_drift`, optionally
`step4_3_auxiliaryNN` or `step4_3_segNN_AUTO_SHORTENED_<timestamp>`,
`step4_4_segNN_physiology`, `step4_5_recording_physiology`, `step6_segNN_1_trace`,
`step6_segNN_2_spectrum`, `step8_scalp_substitution`, `step9_1_spectrogram`, and
`step9_2_eog`, each followed by `.png`.

</details>

### 10. Write the aligned EDF

Finally, the complete EDF header and signal collection are written beside the
source recording with `_aligned` inserted before the `.edf` extension.

<details>
<summary><strong>Technical details</strong></summary>

The output name is currently constructed with:

```matlab
edfFN = strrep(fn_edf, '.edf', '_aligned.edf');
blockEdfWrite(edfFN, header_all, signalHeader_all, signalCell_final);
```

When its output is captured, `align_recordings` returns cleanup guards that keep
the QA figures open until that output is cleared. With no captured output, its
figures close before the function returns. Full runs produce the aligned
EDF, `<subject_code>_alignment_YYYYMMDD_HHMMSS.log`, step-numbered
alignment-check PNGs and one `<subject_code>_diagnostics_YYYYMMDD_HHMMSS.h5` file.
If the aligned EDF already exists, the writer writes over
it in place. PNG names do not include the log's run timestamp, so archive or
remove the earlier `<subject_code>_alignment_check_*.png` set before rerunning;
otherwise plots for segments not produced by the new run can remain beside the
new files.

</details>

## Interpreting the output

- **Time is EDF time.** The output length and sample positions follow the
  clinical 256 Hz scalp clock.
- **Zero-filled working data outside matched segment bounds mean no trusted
  aligned HD-EEG is available.** In the normal pathway, a prepared scalp row
  equals its original clinical mastoid in these regions, so the clinical
  montage subtraction displays zero. In the faulty pathway, all 12 replacement
  sources are zero there. Individual samples inside a valid, mean-centered
  segment can also naturally equal zero.
- **The 12 direct montage headers remain unchanged.** Eight scalp rows are
  always replaced. Clinical `E1`, `E2`, `M1`, and `M2` remain original only in
  the normal pathway and are replaced from aligned HD-EEG sources in the faulty
  pathway. Montage-generated rows, other clinical channels, and unrelated
  metadata are carried through unchanged.
- **Plots are part of the review.** A completed checklist means the code ran to
  the writer; it does not replace visual inspection for incorrect channel
  polarity, clipping, unexpected gaps, or physiologically implausible alignment.

## Current limitations

- Use MATLAB row character vectors for the subject code and explicit labels,
  as in `align_recordings('sas_001', {}, 'TcPPG')`. The Auto selector also accepts
  a MATLAB string scalar and ignores case. The CNT, `.set`, and clinical EDF
  basenames are fixed from the subject code. Plotting and the external lab-code
  paths remain hard-coded.
- In continuous alignment a request to re-lock after trigger loss alone
  can still allow the pipeline to write the earlier trustworthy
  segments and leave later aligned montage derivations at zero, using the
  pathway-specific direct rows described above.
  Review the alignment plot and segment table. A terminal region without a
  preceding lock, or with disagreeing trigger correspondence, fails explicitly;
  supported shorter/longer terminal cases still anchor and pad or truncate.
- HD-EEG and EDF replacement channels are assumed to use compatible physical
  units. No unit conversion is performed. The 12 direct montage channels retain
  their native shared physical and digital limits. The helper reports
  the percentage outside those limits for each channel. Alignment stops
  before writing if any usable-range percentage exceeds 5%.
- Other signal-header fields, including transducer and prefilter descriptions,
  also remain those of the original clinical channels and may not describe the
  substituted HD-EEG source.
- HD-EEG channel lookup does not currently reject duplicate source labels. Each
  mapped Stanford label must therefore occur exactly once in `EEG.chanlocs`.
- Physiological timing uses shared waveforms in the selected frequency
  bands. Differences in electrode location, filtering and QRS morphology
  can introduce a consistent timing bias even with excellent repeatability.
  The timing tolerances need evaluation across more recordings. Segments
  without shared physiology rely on the stability of the common correction.
- The aligned EDF is written directly to its final path. The external writer
  does not compare its `fwrite` counts with the expected counts, and the entry
  point does not request or check writer status before reporting completion.
  Preserve any prior aligned output and verify the new file in the intended
  viewer.
- The only MATLAB return is the figure-cleanup cell. The log captures the
  printed trigger diagnostics. Physiology reports include individual
  segment rows but omit the full trigger match-result structure.
- Tests exercise the helpers with synthetic fixtures, but there is no automated
  end-to-end test of `align_recordings.m` on a complete paired recording.

## Tests

The unit tests use primarily synthetic fixtures and cover CNT and EDF
acquisition-date checks, automatic trigger selection, calibration, native
64 Hz timing and placement, canonical-cycle
inference, guarded EDF partial-cycle starts, final-validation restarts,
`9001`/`9002` amplifier interruptions, trigger loss, terminal alignment, segment
construction, automatic leading alignment, local physiological timing jumps,
marker-based attribution, all-trigger fitting and linear-drift validation, per-channel
screening, clipping masks, signed mastoid, EOG and ECG delays, composition of both clock adjustments,
position episode holdouts, per-position delivery and scalp drift sensitivity,
physiology fallback and rejection, sparse segment and time-bin errors,
EDF elapsed time across interruptions, shared clinical flatlines, cumulative
offset changes, local evidence around restarts, exact EDF-grid resampling, filter
response, zero padding and matched-sample masks, faulty-clinical detection,
both channel-substitution pathways, terminal failure and recovery, usable
sample masks, the 5% rejection threshold, QA plots,
and PNG export naming.

One matcher regression uses the tracked, trigger-event-only fixture
`tests/sas_023_trigger_event_tables.mat`. Raw subject recordings and subject
directories are not required to run the suite.

From the repository root, put the `sleepeeg_code/helper_functions` directory
on the MATLAB path for the spectrogram tests. These examples assume both
repositories share a parent directory.

```matlab
addpath(fullfile('..','sleepeeg_code','helper_functions'))
results = runtests('tests');
assertSuccess(results)
```

For a noninteractive shell run when `matlab` is on `PATH`:

```bash
matlab -batch "addpath('../sleepeeg_code/helper_functions'); results = runtests('tests'); assertSuccess(results)"
```

The automated suite does not replace an end-to-end run on a real paired
HD-EEG/EDF recording. In particular, verify the generated figures and inspect
the resulting EDF in the intended clinical viewer before downstream use.

## Repository structure

```text
align_recordings.m       Main ten-stage orchestration entry point
helper_functions/        Trigger, segment, resampling, detection, substitution, and QA helpers
diagnostics/             Independent bundle verification and batch QC support
tests/                   MATLAB unit tests with primarily synthetic fixtures
```

The code deliberately keeps each processing stage in a named helper so that
clock assumptions, channel contracts, and failure cases can be tested in
isolation.
