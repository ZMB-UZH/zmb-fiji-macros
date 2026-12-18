# Target curation for the MD: plan

Third version, 18 December 2026: after three reviews, and after Thom said that he knows how to build a folder
that MetaXpress accepts. Status: a plan.
Nothing is built. The first version and what the reviewers found are in this
folder: `PLAN_FIRST_VERSION.md` and `REVIEW_FINDINGS_2026-12-18.md`.

## 1. What this is

A workflow of its own in the ZMART interface, beside "Target acquisition",
for the Molecular Devices high-content microscope (ImageXpress with
MetaXpress). The operator points it at an overview experiment that MetaXpress
has acquired. The workflow finds the objects in those images itself, lets the
operator select targets on a plot, places the fields of view for a higher
magnification, and writes a target list that MetaXpress acquires.

It replaces IN Carta for this job, and in the end the dialogs of the Fiji
macro `target_curation.py`. No microscope is connected to the interface, and
the workflow acquires nothing itself.

## 2. The rules

1. **Self-contained.** One folder that clicks into the framework the way
   target acquisition does.
2. **The framework is not bent toward this workflow.** Where the repository
   today assumes that target acquisition is the only workflow, that is put to
   Thom as a question (section 6), not worked around.
3. **Nothing is borrowed from target acquisition while it runs.** What is
   needed from it is copied in, as little as possible.
4. **Nothing is promoted to the shared place for it.**
5. **Simple, clean, minimal.** One way to do each thing.
6. **Raw data is never changed.** The workflow writes only into a folder of
   its own.
7. **The rules the MD's users already decided stay.** Sampling and placing
   are the Fiji macro's, not new ones.

## 3. What is taken as given

**The export is possible.** Thom knows how to build a folder that MetaXpress
accepts as a target list without IN Carta. The plan does not test that again.
What the export writes is what Thom describes (section 5.3); an example
folder that MetaXpress took is the best description, because the export's
tests are then built from it.

The reviewers had proposed a trial at the MD as a gate before anything is
built, and a small script as a stage of its own. With the export settled,
neither is a stage any more. What is left of them is kept where it belongs:
the comparison of our detection with IN Carta's (section 4.4), and one real
plate at the MD at the end (section 9).

**Two things are still needed from the MD, both files, not trials:**

- the protocol file (`.mxprotocol`) of a target acquisition. It holds what
  the size of a target field depends on: the objective, the magnification
  changer (1x or 1.5x), the camera region and the binning. Its `quickId`
  section also holds a maximum of objects per well;
- an example of the folder MetaXpress accepts.

## 4. The workflow

### 4.1 What the operator does

| # | Step | What the operator does | What they see when it is done |
|---|---|---|---|
| 1 | Import experiment | Gives the experiment folder, typed or with "Browse" | The plate with the acquired wells and sites, the pictures, and a summary: plate type, wells, sites per well, channels, objective, pixel size |
| 2 | Detect objects | Chooses the channel and the method, tries it on one site, runs it on all | The objects outlined on the pictures; a count per well |
| 3 | Discover targets | Draws gates on a plot of two measured features | The selected objects marked; a count per well |
| 4 | Target scan area | Gives the target protocol and how many objects per well, presses "Place" | The fields of view as frames; per well: selected, sampled, fields, and whether the well fell short |
| 5 | Export targets | Presses "Export" | Where the target list and the record of the run were written |

There is no z. Several planes are projected to their maximum on import; one
plane is taken as it is.

### 4.2 Sampling and placing: the macro's rules, as they are

The Fiji macro's rules were decided with the users of this microscope and are
tested against known results. They are plain Python without Fiji. The
workflow carries a copy of exactly those functions, with their tests, and the
page draws what they return. Step 8 of target acquisition is **not** copied.

What that keeps, and step 8 does not have:

- the sample is even over the **area** of the well, so a dense clump cannot
  dominate;
- the sample is never changed to make placing easier;
- a **seed**, written down, so the same plate gives the same targets again;
- a margin for the accuracy of the stage;
- an object is taken only if its surroundings fit in the field;
- the well is the unit, also when it is made of several sites;
- the per-well result: full, too few objects, or constrained.

The size of a target field comes from the target's own protocol file (the
objective, the changer, the camera region, the binning), read in step 4, and
not from a list of nominal magnifications.

### 4.3 The picture: small, with contrast

The first version recommended the ZMART viewer with its glue copied from
target acquisition. That is about 10,000 lines, and the viewer cannot show
the MD images as they are: every image would be written again, about 11 GB
for a 96-well plate.

Instead:

- **Copied:** only the part of target acquisition's canvas that knows no
  viewer: the surface, pan and zoom, the layers drawn on top, and the box
  for a channel's colour and contrast. About 1,500 lines.
- **New:** the program behind the page draws the picture in tiles from the
  images themselves. The MD files already carry two smaller copies of each
  image, so no conversion is needed. The channel's contrast and colour go
  with the request, the way target acquisition already draws its small
  previews.

The operator gets every channel with its own colour and contrast, the objects
and the fields drawn on top. What is left out: the histogram panel and the
viewer's other display controls.

If the ZMART viewer later offers its page glue as part of the viewer block,
both workflows can use it. That is a later step and not part of this plan.

### 4.4 The detection

The analysis engine is used as it is. From target acquisition come the
settings form, the try on one site and the run, with one change: the pixel
size, the stage position and the place to write are given by the import
instead of read from a ZMART image file. The place to write is always given;
left out, the engine would write beside the nearest folder named `data`.

The plot shows a channel by its name (DAPI, TRITC), which the import knows,
not by the order in which the channels were read.

**Our detection beside IN Carta's.** IN Carta used a trained model on the
test experiment, and its masks and objects for those eight sites are on disk.
When step 2 works, its objects are laid beside IN Carta's once: how many, and
where they differ. If ours is clearly worse on a kind of sample, that is said
before the macro is retired.

The page asks the program behind it only for the two columns that are
plotted, not for every measurement of every object. A 96-well plate can hold
hundreds of thousands of objects.

### 4.5 The life of a curation

- **Where results go.** A folder `ZMART target curation` beside the
  experiment's `timepoint0` folder is proposed, unless the folder MetaXpress
  accepts has to lie elsewhere (section 5.3). Inside it, one folder per
  curation, named by date and time.
- **What is kept in it:** the settings, the detection's results, the gates,
  the seed, the placed fields, the exported files, and a record of the run in
  the form of the macro's `curation_changes` file.
- **Closing the window loses nothing.** Opening the same experiment again
  reads the detection's results back from that folder.
- **A second experiment** replaces the first on the page; nothing of the
  first stays in memory.
- **Leaving the workflow** while a detection runs stops it cleanly.
- **Import, detection and export are long jobs,** each with a progress line
  and a way to interrupt, as target acquisition's long steps have.

### 4.6 The folder

Working name `target_curation`, in the folder of workflows (while it is
built: `examples/` in ZMART-interface, beside `target_acquisition`, because
one window reads one folder of workflows).

```
target_curation/
  workflow.json, flow.ts, types.ts, style.css
  steps/
    import_experiment/   detect_objects/   discover_targets/
    target_scan_area/    export_targets/
  shared/        the run's document, gates, the plate drawing
  canvas/        the surface, the layers, a channel's colour and contrast
  backend/       the page's calls to the program behind it
  bridge/        the program behind the page: routes, state, the tiles
  experiment/    reading an MD experiment; writing the target list
  curation/      sampling and placing: the macro's functions
  analysis/      starting the detection
```

Each step is self-contained. No step imports another step. Every style name
and every page-wide name in copied code gets this workflow's own prefix, so
that the copy cannot restyle target acquisition.

### 4.7 What is copied, from where

| Piece | From | About | Change |
|---|---|---|---|
| Sampling, placing, which site owns an object, the target row | Fiji macro `target_curation.py` | its sections 1, 4 to 10 | none; Python 3 only |
| Detection settings, try, run | target acquisition `steps/discover_targets` | 1,300 lines | section 4.4 |
| Starting the detection | target acquisition `analysis/` | 600 lines | section 4.4 |
| The plot and the gates | target acquisition `steps/refine_targets`, `shared/gating.ts` (gates only) | 1,100 lines | columns asked for on demand |
| The canvas without a viewer | target acquisition `canvas/` | 1,500 lines | none |

Each piece comes with its unit tests. The README of the workflow names the
commit each piece was copied from.

**When.** The pieces from target acquisition are copied after the running
revision has signed off steps 6 and 7 there, so that nothing is copied a week
before it changes. Reading the experiment, the macro's rules, the picture and
the export do not depend on that and can be built before.

## 5. The MD's files

### 5.1 What the import reads

Read from a real experiment (2 wells, 4 sites each, 2 channels, one plane).

- **Images:** `experiment\timepoint0\<name>_t<T>_<well>_s<site>_w<channel>_z<plane>.tif`,
  one per well, site, channel and plane; 2304 × 2304 pixels, 16 bit, with two
  smaller copies inside each file.
- **Which file is what:** `experiment\image_metadata_1.csv`, one row per
  image: well, field, channel, plane, file name, image size, and the centre
  of the site in micrometres of the plate (`PositionXUm`, `PositionYUm`).
- **The plate and the optics:** the `.jdce` file: plate, well size and
  spacing, the place of well A1, objective, pixel size, camera size, binning,
  channel names, the plate's id and Uuid, the list of positions files, and
  whether the acquisition was complete.
- **Checked, not trusted:** objective and pixel size from the `.jdce` are
  compared with the image's own description. Two fields are known to lie
  (`_MagSetting_` in the image, `overviewSettings` in the protocol) and are
  not read.
- **Directions:** image x runs along stage X and image y along stage Y. This
  was confirmed by comparing the edges of neighbouring images.

**What the import refuses, in a plain sentence, instead of guessing:** an
acquisition that is not complete; binning other than 1; a camera region that
is not the whole sensor; more than one timepoint; a file the positions file
names that is not there.

### 5.2 Stitched plates

On some plates MetaXpress stitches each well into one image of about 8,500
pixels, without a positions file. The two plates the macro was developed on
were of this kind. The first version of the workflow reads the unstitched
kind only and says so when it meets a stitched one. Whether target
acquisition from a stitched overview is needed is a question for Thom
(section 7).

### 5.3 What the export writes

**The folder is the one Thom describes.** The export is one module behind one
function, and its tests are an example folder that MetaXpress accepted.

What is known from the files the macro writes today, as a starting point:

- one file per site, named
  `<name>_singleTargetData_R<row>-C<column>-F<field>-Z<z>-T<t>.csv`, with
  row and column counted from 1 and field, z and t from 0 in the **name**;
- one row per field of view, with field, z and t counted from 1 in the
  **row**;
- the position as a box one pixel wide and high, at the centre of the field
  less half a pixel, in the pixels of that site's own image;
- the columns that say which plate and well it is, written by the workflow
  itself: there is no row of IN Carta's to copy.

Beside the target list, the export writes the record of the run.

## 6. Questions about the framework, for Thom

The repository today assumes in a few places that target acquisition is the
only workflow. A second workflow meets them on its first day. None of these
bends the framework toward the MD; each makes it less tied to target
acquisition. They are Thom's to decide.

1. **A test of the framework** asserts that the only workflow with a program
   behind the page is `target_acquisition`. It has to list what is there
   instead.
2. **The start options** of the programs behind the page are read in one
   place for all workflows. A second workflow with an option of the same
   name as one of target acquisition's stops the start. This workflow needs
   none, so it can simply have none.
3. **One style sheet for the whole page.** Handled inside this workflow by
   its own prefix (section 4.6); nothing in the framework changes.
4. **"Browse"** opens the folder chooser through the window, which is not
   part of what a workflow is officially offered. The import therefore has a
   typed field first, and "Browse" where the window offers it, as step 1 of
   target acquisition does.
5. **The automatic checks on GitHub** name target acquisition's folders.

## 7. Decisions for Thom

1. **The folder MetaXpress accepts:** a description, or better an example
   folder that it took.
2. **A target protocol file** from the MD, for the size of the field.
3. **The name:** `target_curation` ("Target curation" in the list), with the
   MD named as the supported microscope?
4. **Stitched plates:** needed in the first version?
5. **Where results go:** beside the experiment (section 4.5), or elsewhere?
6. **The framework questions** of section 6.

## 8. What changes for the operator, honestly

**Gained:** no IN Carta; the pictures with the objects and the fields on
them while deciding; selection on a plot of what was measured; one window
from the images to the target list; the same way of working as on the other
microscopes.

**Lost, compared with the macro today:** selection by overlap of classes
(double and triple positive) becomes selection by gates on measured features;
the report pictures become what the canvas shows plus the record of the run;
running without a window. If one of these is needed, it is said before the
building starts.

**Needed where it runs:** the ZMART window and the analysis environments
(one of them with Cellpose), where the macro needs only Fiji. The images are
on a network share; reading them from there is tried with the first real
plate.

## 9. Order of work

Each step ends with something Thom can try in the window, and with pictures
of the real page before anything that changes how it looks.

| # | What | Depends on | Done when |
|---|---|---|---|
| 1 | The empty workflow in the list. **Import:** read the experiment, the summary, the plate drawn, the pictures with colour and contrast. | nothing | A real experiment opens and can be looked at. |
| 2 | **Target scan area and Export, on objects that are given:** the macro's rules behind the page, the fields drawn, the target list written in Thom's folder. Tried first on the objects IN Carta left in the test experiment. | Thom's folder; a target protocol | The same objects and seed give the same fields as the macro, and the folder is the one MetaXpress takes. |
| 3 | **Detect objects.** | the revision past step 6 | Objects found on a real plate, outlined on the pictures, and laid beside IN Carta's once. |
| 4 | **Discover targets.** | the revision past step 7 | Gates select objects; steps 2 to 5 run from our own objects. |
| 5 | One real plate at the MD, from import to acquired targets. | Thom at the instrument | The targets are acquired where the canvas showed them. |

Steps 1 and 2 use nothing that the running revision is about to change, so
they can start before it reaches steps 6 and 7. Step 2 comes before the
detection on purpose: it puts the end of the workflow, the part MetaXpress
reads, on solid ground first.

## 10. How it is tested

- Tests first, for every piece.
- Reading and writing: a tiny experiment made by the test, and the real one
  on `D:` where it exists. The export is tested against the example folder
  MetaXpress accepted.
- Sampling and placing: the macro's own tests and known results, unchanged.
  For the same objects and the same seed, the workflow and the macro give
  the same fields, to the last digit.
- The copied page code keeps the unit tests it had.
- The page: browser tests against the real program behind it, on the tiny
  experiment. No microscope has to be imitated.
- The repository's check that the workflow imports nothing but itself and
  the workflow API, and its Python counterpart.
- At the MD: one plate through the finished workflow before the macro is
  retired.

## 11. What could go wrong

- **Our detection is worse than IN Carta's trained model** on some samples.
  Section 4.4 compares them once. If it is, the workflow needs a better
  model, or IN Carta stays for those samples.
- **A large plate:** a 96-well plate with 4 sites and 2 channels is about
  11 GB of images, a 384-well plate about 43 GB. Nothing is copied or
  converted; detection time on such a plate is measured with the first real
  plate.
- **The copies drift** from target acquisition and from the macro. The
  README names where each came from. The macro's rules are held in place by
  its known results.
- **The macro and the workflow give different targets for one plate.** They
  must not: same rules, same seed, tested (section 10).
- **Sites that overlap or leave gaps** differently on another plate. The
  macro's rule for which site owns an object is carried over with its tests;
  a plate of four sites per well has still to be acquired once at the
  instrument (section 9, step 5).

## Appendix: where the facts come from

- The interface: the repository `ZMART-interface`,
  branch `revision-after-testing`: `docs/running-your-own-workflows.md`,
  `docs/the-workflow-api.md`, `docs/principles.md`,
  `zmart_interface/parts/README.md`, `.dependency-cruiser.cjs`,
  `zmart_interface/framework/fixtures/three_steps/`,
  `zmart_interface/framework/test_workflow_halves.py`,
  `zmart_interface/framework/bridge/server.py`; in
  `examples/target_acquisition/`: `steps/discover_targets`,
  `steps/refine_targets`, `steps/target_scan_area`, `shared/gating.ts`,
  `canvas/`, `storage/positions.py`, `storage/jpeg_tiles.py`,
  `bridge/pictures.py`, `analysis/detection.py`, `analysis/warm.py`.
- The analysis pipelines:
  `examples/object_analysis/` in the repository `ZMART-analysis`.
- The Fiji macro and its documents:
  this repository, the folder `target-curation/molecular-devices-HCS/`.
- A real experiment: a dry-run acquisition of December 2026, kept locally and not in this repository.
- The reviews: `REVIEW_FINDINGS_2026-12-18.md` in this folder.
