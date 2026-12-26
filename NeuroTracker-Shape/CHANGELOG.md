# Changelog

NeuroTracker Shape, newest version first. Dates are US Central time. Each version also has a document in `releases/` with the files it changed.

## [0.10.0] - 2026-12-26

Lab figure style, replicates and matched animals.

### Added

- Summary: "Groups compared" and "Conditions compared" can be drawn as a scatter with one point per animal or as mean ± SEM traces.
- Combining experiments by "Same conditions (replicates)" or by "Same animals". The same animals are matched by number, and "Match animals…" shows and corrects the matches. "Animal set" letters allow replicates of a series with the same animals.
- Statistics for each experiment on its own, to compare replicates.
- The experiments behind every figure are named under it. Resting the mouse on a point shows its experiment, animal and trials.

### Changed

- All graphs follow the lab's figure style: control black, negative blue, positive purple; optical light blue with a bar at the top, electrical light green over its whole time, both teal; heavy left axis, no grid, legend at the bottom. This replaces the red and yellow of 0.9.2.
- Mean ± SEM traces of ΔF/F0 are stacked panels with the conditions, or the groups, side by side on one scale.
- The Show list has "Groups compared" in place of "Traces by group" and "Measure by group". "Conditions compared" and the scatter are shown first.
- Lines join the points of one animal in the scatter of conditions.

### Fixed

- Mean traces left out nothing when a track sat on another animal, while the tables did. Both leave such tracks out now.
- Mean traces of experiments with different frame rates were jagged. They are now averaged on the times of the slowest one.

### Saved files

- New in a combined experiment: `animal_matches.csv`, `mean_traces.csv`, `group_summary_by_experiment.csv` and the figure `traces_by_condition`.
- New columns: `subject`, `animal_set` and `source_folder` for each trial, `source` for each animal, and `experiments` in the statistics. `dataset` and `animal` keep the original experiment and number.
- Combined experiments saved by 0.9 open as before.

## [0.9.2] - 2026-12-26

Both stimuli highlighted in the graphs.

### Changed

- In the trace graphs (Summary tab, saved figures and the Review tab) the optical stimulus is highlighted in red and the electrical stimulus in yellow. Where they overlap only the red is drawn. This replaces the grey shading and the black bar.
- Each graph has a key for the two highlights, and lines have a thin white rim so that they stay readable on them. The first cycles in the cycle-by-cycle graph are a darker purple.

### Saved files

- No numbers change. Figures saved by an older version keep their old look until the summary is exported again.

## [0.9.1] - 2026-12-26

Long condition names.

### Fixed

- Long condition names above neighbouring plots overlapped in "Traces by group". They are now wrapped.

## [0.9.0] - 2026-12-26

Updates for older experiments and multi-condition experiments.

### Added

- Opening or adding an experiment saved by an older version asks whether to update it, and lists what is out of date. "Not now" opens it and leaves the exported files as they are.
- The update copies the earlier marks, tables and tracks to `NeuroTrackerShape/backup_DATE_TIME` first. Marks, groups, corrected tracks and hand-drawn outlines are kept.
- `--morph` results of 0.6 get stimulus, repeat and condition labels from their saved outlines, without outlining every frame again.
- Summary tab: "Add…" also takes a folder of experiments or a saved summary. Each experiment has a condition, filled in from its settings, that can be renamed. Experiments with the same condition are pooled.
- "Save combined…" and "Open combined…" keep a named multi-condition experiment. It holds copies of the results, so it also opens where the experiment folders are missing.
- New plot "Conditions compared" and table `condition_comparisons.csv`: every pair of conditions within each animal group. The same animals are compared with a paired test, different animals with Mann-Whitney U.
- This changelog, and one release document per version.

### Changed

- "Save summary…" is now "Save combined…" and asks for a name when several experiments are listed.
- `group_summary.csv` has a column `n_experiments`.

### Fixed

- Plots in the Summary tab had oversized, overlapping text on high-resolution screens.
- Trial type "optical + added" from version 0.2 is read as "optical + electrical", so such trials are no longer a separate condition.

### Saved files

- New: `combined.json`, `experiments.csv`, `condition_comparisons.csv` and `data/` in a saved combination; `backup_DATE_TIME/` in an updated experiment.
- `--morph` results of 0.5 do not hold every frame and cannot be relabelled. Run `ntshape --morph FOLDER` again for those.

## [0.8.0] - 2026-12-26

Editable outlines and earlier results.

### Added

- "Edit outline": the outline becomes a smooth line through 11 points that can be dragged. The first point is the tip of the head, the last the tip of the tail.
- An analysed experiment opens with its results, so trials can be corrected without a new run.
- "Edit trials" in the Summary tab opens a listed experiment, and a notice appears when it has changes that the summary does not include.

### Changed

- "Edit outline" replaces "Redraw outline". From another frame it goes to the nearer montage frame.

### Saved files

- New: `results.npz` with tracks and outlines. Without it, results are rebuilt from the saved tracks.

## [0.7.1] - 2026-12-25

Corrections start on frame 1.

### Changed

- "Correct neuron" (before: "Correct neuron here") goes to frame 1 of the trial, also from the montage and after switching trials.

## [0.7.0] - 2026-12-25

Straightened stacks over all trials.

### Added

- `--morph` writes one straightened stack per animal with every frame of every trial in recording order.
- Frames with a stimulus on carry a label: the stimulus, the repeat and the trial's condition.
- `straightened_frames.csv` lists what each slice is. `shapes.csv` has the columns `stimulus_on` and `repeat`.

### Changed

- Straightened stacks keep the original brightness; before, the background was removed.
- The straightened summary averages the real trial frames for each stimulus, not the two montage frames.
- The stacks are not compressed, because ImageJ drops the slice labels of compressed ones.

### Fixed

- `time_s` in `shapes.csv` was one frame too early compared with the calcium traces.

### Saved files

- `straightened/by_frame/` is no longer written.

## [0.6.1] - 2026-12-25

Shorter progress messages.

### Fixed

- `--morph` without a window printed a progress line for every frame.

## [0.6.0] - 2026-12-25

Every frame outlined, and a start problem on Windows.

### Added

- `--morph` outlines every animal in every frame, on several processor cores.
- Kymographs that follow the animal, and one centerline ROI per frame.
- Options `--inlet`, `--outlet`, `--um-per-px` and `--workers`.
- `ntshape --check` tests every library the program needs.

### Changed

- Python 3.11 or newer is needed (before: 3.10).
- `animals_by_trial.csv` in the morphology folder gives medians over all clear frames.

### Fixed

- The program closed without a message on Windows, because Qt was loaded after libraries that brought an older C++ runtime. Qt is now loaded first.
- The estimated background was slightly shifted against the picture, which also changes outlines a little in normal mode.
- Tight tail curls were cut across more often; several solutions are now compared.
- A neuron could slip along the body when only two frames were read; the whole video is now tracked.

### Saved files

- Masks and ROIs are stored per video, with one slice per video frame. `analysed_frames.tif` is no longer written.

## [0.5.0] - 2026-12-25

Morphology without calcium traces.

### Added

- `--morph`: outlines, straightened images, a binary mask per animal and midline ROIs for Fiji, with or without a window.
- `--frames` and `--positions`.
- Flags `bright_body_left_out` and `end_differs_between_frames`.

### Known problems

- Closes without a message on Windows. Fixed in 0.6.0.

## [0.4.0] - 2026-12-25

Faster montage and playback, Fiji.

### Added

- Play button and space bar. The trial on screen is loaded into memory in the background.
- Buttons to open the video or montage in Fiji, or to let Fiji make the montage.

### Changed

- The montage reads only the two frames it needs from each video, several videos at a time.
- Frames of most TIFF layouts are read with a single request, which matters on a network share.

### Fixed

- The montage could take many minutes on a slow drive.

## [0.3.0] - 2026-12-24

Agreement with the MATLAB figures.

### Added

- `dFF_residual`: mean from the end of the optical to the end of the electrical stimulus.
- Direction codes such as `[0, 0, 1, 1, 2]` set the groups; an animal can also be set to positive or negative by hand.
- Flags `track_on_animal_N`, `dim_signal` and `group_differs_from_outline`.
- A setting for how long after the stimulus the peak is searched.

### Changed

- Cycle experiments use F0 from 2 to 5 s and the peak within 10 to 20 s.
- The peak is smoothed over the whole trace before the window is cut.
- The second stimulus is called "electrical" (before: "added").
- Trials whose track sat on another animal are left out of summaries.

### Saved files

- Session format 3.

## [0.2.0] - 2026-12-24

Optical and paired trials.

### Added

- Trials named `cycleNNN_movNNN` are split into optical only (10 to 20 s) and paired (second stimulus 5 to 25 s), with a `stimulus` column.
- `dFF_early` and `paired_minus_optical`, with a test against zero.
- Cycle-by-cycle views per animal, and a table with the trend over cycles and the most influential cycle.

### Changed

- Stimulus times are saved with each experiment and drawn from there in the summary.

### Saved files

- Session format 2.

## [0.1.0] - 2026-12-24

First version.

### Added

- Open an experiment, mark the channel ends and neurons, and track with NeuroTracker's own measurement, also when animals move within or between trials.
- Orientation (head to inlet or outlet), length, width and distances from the channel ends.
- Straightened animals, the two-frames-per-trial montage, and tracks in NeuroTracker's text format.
- Group summaries over stimulation settings and experiments.

### Saved files

- Session format 1.
