# Target curation for the MD: plan for a workflow of its own

Written 18 December 2026. Status: a plan for review. Nothing is built.

## 1. What this is, in one paragraph

A second workflow in the ZMART interface, beside "Target acquisition". It is
for the Molecular Devices high-content microscope (ImageXpress, with
MetaXpress). The operator points it at an overview experiment that MetaXpress
has already acquired. The workflow finds the objects in those images itself,
lets the operator select targets on a plot, places the fields of view for a
higher magnification, and writes a target list that MetaXpress acquires. It
replaces IN Carta for this job, and it replaces the dialogs of the Fiji macro
`target_curation.py`. No microscope is connected to the interface, and the
workflow acquires nothing itself.

## 2. The rules this plan follows

These are Thom's, from this and earlier sessions.

1. **Self-contained.** The workflow is one folder that clicks into the
   framework the way target acquisition does. Dropped into the folder of
   workflows, it shows up in the list at the top left.
2. **The framework is not changed for it.** The framework stays an empty
   shell. If the workflow needs something from the framework that is not
   there, the work stops and Thom is asked.
3. **Nothing is borrowed from target acquisition at run time.** The
   repository forbids it (a workflow may import its own folder and the
   workflow API, nothing else). What the workflow needs from steps 6 to 8 is
   copied in and trimmed.
4. **Nothing is promoted to the shared place for it.** A part moves to
   `zmart_interface/parts/` only if it passes the oven test. Gating, sampling
   and placing fields are about microscopy targets and do not.
5. **Simple, clean, minimal.** Build only what the bench needs. One way to do
   each thing.
6. **Raw data is never changed.** The workflow reads the experiment and writes
   only into a folder of its own.

## 3. What the operator does

Five steps. The words on the buttons and titles are proposals.

| # | Step | What the operator does | What they see when it is done |
|---|---|---|---|
| 1 | Import experiment | Chooses the experiment folder with "Browse". | The plate with the acquired wells and sites, the pictures, and a summary: plate type, wells, sites per well, channels, objective, pixel size. |
| 2 | Detect objects | Chooses the channel and the method, tries it on one site, then runs it on all. | The objects outlined on the pictures; a count per well. |
| 3 | Discover targets | Draws one or more gates on a plot of two measured features. | The selected objects marked on the pictures; a count per well. |
| 4 | Target scan area | Chooses the target objective and how many objects per well, presses "Place". | The fields of view as frames on the pictures; a count per well. |
| 5 | Export targets | Presses "Export". | Where the target list was written, and a table per well: selected, sampled, fields of view. |

Going back and changing an earlier step marks the later ones as to be done
again; the framework does that already.

There is no z in this workflow. The import makes one flat image per site and
channel: several planes are projected to their maximum, one plane is taken as
it is. Detection and the picture both use that flat image.

## 4. What the experiment looks like on disk

Read from a real experiment (2 wells, 4 sites each, 2 channels, one plane) in
a dry-run acquisition of December 2026, kept locally and not in this repository.

- **Images:** `experiment\timepoint0\<name>_t<T>_<well>_s<site>_w<channel>_z<plane>.tif`.
  One file per well, site, channel and plane. 2304 × 2304 pixels, 16 bit,
  uncompressed, with two smaller copies inside the file (1152 and 576 pixels).
- **Which file is what:** `experiment\image_metadata_1.csv`, one row per image
  file. It gives well row and column, field, channel, plane, the file name,
  the image size, and where the stage stood: `PositionXUm`, `PositionYUm`
  (the centre of the site, in micrometres of the plate), and
  `FieldOffsetPointX/Y` (the site's offset from the well centre).
- **The plate and the optics:** the `.jdce` file (JSON) in `experiment\`:
  plate name, rows and columns, well size and spacing, the offset of well A1,
  objective, pixel size (0.3238 µm at 20x), camera size, binning, channel
  names, and the plate's id and Uuid.
- **Traps found:** the image's own description has a field `_MagSetting_`
  that names a 40X objective while the experiment is 20X; the protocol file's
  `overviewSettings` names a 2X objective that was not used. The workflow
  reads objective and pixel size from the `.jdce` and checks them against the
  image's `HCS.ai Objective` and `spatial-calibration-x`; when they disagree
  it says so and stops.

The import reads the `.jdce` and `image_metadata_1.csv`, and checks that every
file they name exists. It does not need the `.mxprotocol`.

## 5. What MetaXpress needs, and what is not known

This is the largest risk of the plan.

**Known.** Today MetaXpress acquires targets from files that IN Carta made and
the Fiji macro rewrote: one file per site,
`<Target>_singleTargetData_R<row>-C<column>-F<field>-Z<z>-T<t>.csv`, in a
folder `TargetData` inside an IN Carta results folder. Each row is one field
of view: a 1 × 1 pixel bounding box at the centre of the field, in pixels of
that site's own image. The field number in the row is counted from 1, the one
in the file name from 0. This was checked at the instrument once: 99 written
targets matched the stage positions within 1.55 µm.

**Not known.** Whether MetaXpress accepts such files when IN Carta has not
run at all: whether it needs the results folder, the other files in it
(`result_metadata.csv`, the `Misc` folder), an entry in IN Carta's database,
or the experiment's Uuid; whether the operator picks the folder by hand or
MetaXpress looks for it; whether the header must be IN Carta's own, with its
measurement columns; whether a site without targets may have a file with only
a header.

**So the export comes first, as a trial at the MD, before anything is built.**
See step 0 in section 9. Until the trial is done, the export is one small
module behind one function, so that what the trial teaches changes one file.

**If MetaXpress insists on IN Carta's folder,** the fallback is that IN Carta
runs once with a trivial protocol to make the folder, and the workflow writes
its targets into it. That is less than the goal, and Thom decides then
whether it is still worth building.

## 6. How it is built

### 6.1 The folder

Working name `target_curation`, in the folder of workflows (during
development: `examples/` in ZMART-interface, beside `target_acquisition`,
because one window can only read one folder of workflows).

```
target_curation/
  workflow.json, flow.ts, types.ts, run-document.ts, style.css
  steps/
    import_experiment/   detect_objects/   discover_targets/
    target_scan_area/    export_targets/
  shared/        gating, placing fields, the plate drawing
  canvas/        the picture and what is drawn on it
  backend/       the page's calls to the program behind it, and a stand-in for tests
  bridge/        the program behind the page: routes, state
  experiment/    reading an MD experiment; writing the target list
  analysis/      starting the detection; the pipelines and steps it runs
```

Each step is self-contained: its declaration, its side column, its run, and
its drawing on the canvas. No step imports another step.

### 6.2 What is new

- **Reading the experiment** (`experiment/`, Python): the `.jdce`, the
  positions file, the grouping of files into wells, sites, channels and
  planes, the projection when there are several planes. Plain Python 3, no
  Fiji. The Fiji macro's reading functions are the reference for the
  conventions (which way the fields lie in a well), and its test plates are
  the cross-check.
- **The plate drawing** (`shared/`): wells from the plate's geometry, sites
  from the stage positions. It replaces target acquisition's stage and
  carrier code, which is built around a microscope and is not copied.
- **Writing the target list** (`experiment/`): section 5.
- **The state behind the page** (`bridge/`): an opened experiment and a
  folder for the workflow's own results, instead of a session with a
  microscope.

### 6.3 What is copied from target acquisition, and trimmed

| Piece | From | Lines there | Change |
|---|---|---|---|
| Detection settings, the try on one field, the run | `steps/discover_targets` | about 1,400 | The pixel size and the stage position are passed in from the import instead of read from a ZMART image file. |
| Starting the detection | `analysis/` (Python) | 4 files | The same change; the analysis engine itself reads a plain TIFF, and one file per channel. |
| The plot and the gates | `steps/refine_targets`, `shared/gating.ts` | about 1,150 | None expected. |
| Placing the fields | `steps/target_scan_area`, `scan-areas.ts` | about 1,200 | The field size comes from the chosen target objective instead of a reading off the microscope. A tileset is a well. |
| The picture and its display controls | `canvas/` | about 6,000 | Only the generic part and the picture engine; see 6.4. |

Each copied file keeps its unit tests, copied with it. The source commit is
written down in the workflow's README, so that later fixes in target
acquisition can be compared.

### 6.4 The picture: the one real design choice

Target acquisition shows its pictures with the ZMART viewer: the program
behind the page turns every acquired position into a pyramid file and hands it
to the viewer, and the page draws it with channels and contrast controls. That
is about 6,000 lines of page code and a storage layer, all inside target
acquisition, tied to the records a microscope run writes. There is no single
call "show this image file here".

Two ways:

- **A. Use the ZMART viewer, copy its glue.** The import hands every site to
  the viewer as target acquisition does. The operator gets the same picture:
  every channel, its colour, its contrast, the histogram. Cost: the largest
  copy in this plan, and the same code then exists twice.
- **B. A small picture of its own.** The import makes reduced 8-bit copies
  per site and channel, and the page draws them on a plain canvas with pan
  and zoom. Cost: a few hundred lines, but the display controls would have to
  be written again or left out.

**Recommended: A.** The operator judges targets by how bright they are in a
marker channel, so the display controls matter, and they exist. Writing a
second, weaker picture would be a new invention beside the viewer. The price
is the duplicated glue. When two workflows carry the same glue, the right
home for it is the viewer block itself, not the framework; that is a later
step and not part of this plan.

**To verify before building A:** whether the viewer can show the MD images in
place, given the pixel size and position from the import (the files carry
their own smaller copies), or whether each site must first be written out as
a pyramid file. If it must, the import converts a well when it is first
shown, not the whole plate at once: 96 wells of 4 sites and 2 channels are
about 8 GB.

### 6.5 The detection

The analysis engine is a block and is used as it is. Its `object_analysis`
pipelines (watershed and Cellpose) read a plain 16-bit TIFF and one file per
channel, if the call gives the pixel size and the stage position. Their
result is a table per site: position, bounding box, area, and intensity and
shape measurements per channel, plus the mask.

By the earlier decision that pipelines belong to the workflow that uses them,
the workflow brings its own copy of the pipeline files and steps in
`analysis/`, and names the analysis environments it needs
(`ZMART--object_analysis--classical`, `--cellpose`, `--umap`).

One known weakness is copied with it: a feature's name says `_c0`, `_c1` for
the order in which the channels were read, not the channel's name. Point 6.4
of the revision ("which channel each feature belongs to") is about this in
target acquisition; the import knows the channel names (DAPI, TRITC), so here
the plot can show them from the start.

### 6.6 Sampling and placing: two sets of rules exist

| | Fiji macro (decided with users of the MD) | Step 8 of target acquisition |
|---|---|---|
| Sampling unit | The well | The tileset |
| How many | Up to N objects per well | At most N per tileset |
| Which ones | Even over the **area**: a grid over the scanned area, one random object per occupied frame. A dense clump cannot dominate. | Even over the **objects**: every k-th object along a curve through the well. A dense clump gives more. |
| Which objects may be taken | Only those whose surroundings fit in the field with a margin for stage accuracy | A margin around the object |
| Placing | One field per sampled object, merged when one field can hold several, moved to avoid overlap, never dropped | Fewest fields that cover the sample, large objects stitched, fields slid to cut overlap |

**Recommended:** copy step 8's placing as it is, since it is the code this
workflow shares its look and its tests with, and make the sampling rule a
decision for Thom (section 10). The macro's area rule was chosen on purpose
("we do not want to be biased by dense areas"); if it should hold here too,
it is one function, and it then differs from target acquisition on purpose.

Fields are placed in the coordinates of the whole well and written per site.
A field belongs to the site that contains its centre; the macro's rule for
sites that overlap is copied.

## 7. What is not in the first version

- Time series and more than one timepoint.
- Looking at single planes of a z-stack.
- Protocols (saved settings to run a plate again).
- Reopening a curation that was closed. The detection's results stay on disk;
  the gates and the placed fields are in the export's record.
- Several plates in one go.
- Starting MetaXpress, or any contact with the microscope.
- The Fiji macro's report pictures. The canvas shows the same.

The Fiji macro stays as it is until this workflow has run a real plate at the
MD.

## 8. How it is tested

- **Tests first**, for every piece.
- **Reading and writing** (Python): a tiny experiment made by the test (two
  wells, two sites, two channels, a few pixels), and the real experiment on
  `D:` as a second check that runs only where it exists.
- **Against the macro:** on the same objects, the written rows have the same
  form as the macro's, and a field's place in a site's pixels comes out the
  same.
- **The copied logic** keeps the unit tests it had.
- **The page:** browser tests with a stand-in for the program behind the
  page, as target acquisition has.
- **The rules:** the repository's own check that the workflow imports nothing
  but itself and the workflow API.
- **At the MD:** one real plate from import to acquired targets, before the
  macro is retired.

## 9. Order of work

| Step | What | Who | Done when |
|---|---|---|---|
| 0 | **Trial at the MD: what MetaXpress accepts.** A ladder of folders made from the test experiment: (a) the macro's output as it is, as the control; (b) the same with every other file of IN Carta removed; (c) target files with only the columns the position needs; (d) a results folder IN Carta never made. | Folders prepared here; tried by Thom at the instrument | It is known which rung is the last that works, and how MetaXpress is pointed at it. |
| 1 | The empty workflow in the list, and **Import**: read the experiment, the summary, the plate drawn, the pictures shown. | | A real experiment opens and can be looked at. |
| 2 | **Detect objects.** | | Objects found on a real plate, outlined on the pictures. |
| 3 | **Discover targets.** | | Gates select objects; the selection shows on the pictures. |
| 4 | **Target scan area.** | | Fields placed for a chosen objective. |
| 5 | **Export targets**, in the form step 0 found. | | A target list on disk, checked against the macro's. |
| 6 | One real plate at the MD, end to end. | Thom at the instrument | The targets are acquired where the canvas showed them. |

Each of steps 1 to 5 ends with something Thom can try in the window, and with
pictures of the real page before anything that changes how it looks.

**When.** Steps 2 to 4 copy from steps 6 to 8 of target acquisition, which
the running revision is about to change (points 6.1 to 6.4 and 7.1 to 7.3).
Recommended: step 0 and step 1 can go ahead; steps 2 to 4 are copied after
the revision has signed off steps 6 to 8, so that nothing is copied a week
before it changes.

## 10. Decisions for Thom

1. **The name.** `target_curation` ("Target curation" in the list), with the
   MD named as the supported microscope, in line with "a workflow is named by
   what it is"? Or `md_target_curation`?
2. **Where it lives in the end.** Built in ZMART-interface's `examples/`
   beside target acquisition. Its home afterwards (ZMART-microscopy's
   workflows, as decided for target acquisition) is a move of one folder.
3. **The picture:** A, the ZMART viewer with copied glue (recommended), or
   B, a small picture of its own.
4. **The sampling rule:** even over the area (the macro's) or even over the
   objects (step 8's).
5. **When:** steps 2 to 4 after the revision has passed steps 6 to 8
   (recommended), or now.
6. **Step 0:** who goes to the MD, and when.
7. **How MetaXpress is told about the targets today:** is the results folder
   picked by hand, or does MetaXpress find it? This decides what step 0 has
   to try.

## 11. What could go wrong

- **MetaXpress does not accept a target list without IN Carta.** Step 0
  exists to find that out first.
- **The viewer cannot show the MD images without converting them.** Then the
  import converts well by well, and a large plate takes time and disk.
- **The copied code drifts** from target acquisition. The README names the
  commit it was copied from; a fix on one side is looked at for the other.
- **The framework turns out to assume a microscope somewhere.** Its template
  workflow has none, so this is not expected; if it happens, rule 2 applies.
- **The sites of a well overlap or leave gaps** differently on another plate.
  The macro met this (ten per cent overlap on one plate, none on another);
  its rule for which site owns an object is copied, with its tests.
- **Stage and image directions.** Which way the image's y runs against the
  stage's y is written nowhere. The macro's convention was right at the
  instrument and is taken over; step 6 checks it again.

## Appendix: where the facts come from

- The interface: the repository `ZMART-interface`,
  branch `revision-after-testing`. How a workflow is written:
  `docs/running-your-own-workflows.md`, `docs/the-workflow-api.md`; the
  template `zmart_interface/framework/fixtures/three_steps/`; the import rules
  `.dependency-cruiser.cjs`; the shared place and its test
  `zmart_interface/parts/README.md`. Steps 6 to 8:
  `examples/target_acquisition/steps/discover_targets`, `refine_targets`,
  `target_scan_area`; sampling `shared/gating.ts`; placing
  `steps/target_scan_area/scan-areas.ts`; the picture `canvas/`,
  `storage/positions.py`, `storage/viewer_service.py`; detection
  `analysis/detection.py`.
- The analysis pipelines:
  `examples/object_analysis/` in the repository `ZMART-analysis`
  (`steps/read_images.py`, `build_object_table.py`, `measure_objects.py`).
- The Fiji macro and its documents:
  this repository, the folder `target-curation/molecular-devices-HCS/`
  (`target_curation.py`, `PROGRESS_HANDOFF_2026-07-24.md` for the check at
  the instrument, `CURATION_V2_SPEC.md`, `WELL_LEVEL_SAMPLING_PLAN.md`).
- A real experiment: a dry-run acquisition of December 2026, kept locally and not in this repository.
