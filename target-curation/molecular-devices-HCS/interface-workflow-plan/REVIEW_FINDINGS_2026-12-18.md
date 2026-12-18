# Review of the plan for the target curation workflow

18 December 2026. Three reviewers read
`PLAN.md` and checked it against the real files.
Each had one job. This file keeps what they found, most serious first, with
where they found it. Nothing in the plan was changed on their word; Thom
decides what goes into the next version of the plan.

"Confirmed" means the reviewer saw it in the files. "Inferred" means a
conclusion drawn from them.

## What all three agree on

- **The trial at the MD comes first,** and it has to be a better trial than
  the plan's (see 1).
- **The plan's recommended picture (the ZMART viewer with copied glue) costs
  about three times what the plan says** and needs every image converted.
  Two reviewers recommend a small picture for the first version (see 3).
- **Copying step 8's placing would drop decisions the MD's users made on
  purpose.** Two reviewers recommend starting from the Fiji macro's whole
  rule set (see 4).

## 1. The trial at the MD (plan sections 5 and 9, step 0)

- **The plan's first rung is not a control (confirmed).** In the test folder
  two of the eight target files hold only a header, a case the macro's own
  documents call "still unknown". The folder on `D:` is also a copy:
  `Misc\stackInfo.json` still names the original place on `Z:`.
- **From the first rung to the second, about ten things change at once.**
- **Where MetaXpress is told about the targets is probably in the target
  protocol (confirmed key, inferred meaning).** The `.mxprotocol` has
  `uiModel.quickId` with `folderPath`, `maxObjectsPerWell` and
  `multipleSitesPerObject`. The plan does not mention it.
- **IN Carta may register its results through a service (inferred).**
  `Scripts\single_target.sql` loads the target files into a database table
  with a fixed list of columns; `Misc\well_list.json` names every site by the
  plate's Uuid; `stackInfo.json` has a `callbackUrl` on the same computer.
  The macro's rewritten ids were acquired in July, so the database is
  probably not on the way to the acquisition; the trial should confirm it.
- **A better trial:** the control is an original results folder in place,
  every site with rows. Then one change per rung: a copied folder; a file
  with only a header; a missing file; a site that is not in `well_list.json`;
  `Misc` removed; `result_metadata.csv` removed; `plate_id` changed; the
  target's name changed; the T number changed; the measurement columns empty,
  then absent; a coordinate outside the image; the folder beside `Results`.
  And the real test of the goal: **a fresh plate that IN Carta never
  opened.**
- **Write down at each rung:** the folder picked and what MetaXpress listed,
  the text of any error, the targets reported per well, and the target run's
  `image_metadata_1.csv` and `.mxprotocol`.
- **When to stop:** go on only if the fresh plate works, the positions land
  within about 2 µm, and a site without targets does not stop the run. If
  MetaXpress needs IN Carta's folder, the goal "IN Carta is replaced" is not
  met; the plan's fallback (IN Carta runs once with a trivial protocol) keeps
  IN Carta and writes inside its folder, against the plan's own rule 6.
- **First of all, before the ladder:** get the `.mxprotocol` of a target
  acquisition that worked and watch how the folder is given. That also gives
  the target's magnification changer, camera region and binning (see 5).

## 2. Build something smaller first (scope reviewer)

- The plan's first building step (import with pictures) needs the largest
  copy and answers neither real unknown: does MetaXpress take targets without
  IN Carta, and is our detection as good as IN Carta's (which used a trained
  model here, `Misc\version_2-9_5_success.json`: `"sinap": true`).
- **Proposed step before any page:** a plain Python script runs the analysis
  engine on the raw images and writes the objects in the form IN Carta
  writes them; the unchanged Fiji macro then selects, samples, places and
  reports. The engine accepts this as it is
  (`build_object_table.py:134,142`, `read_images.py:185`). The test folder
  holds IN Carta's masks and objects for the same eight sites, so the
  comparison costs nothing.
- Inferred: the macro selects by overlap of classes, so the script needs a
  rule for "positive".
- Verdict of this reviewer: do not build the page workflow yet; first the
  trial on a fresh plate, then this script on one real plate.

## 3. The picture (plan section 6.4)

- **The count is too low (confirmed).** `canvas/` is about 6,000 lines, but
  what puts the picture on the page is outside it:
  `steps/scan_the_overview/watching-the-run.ts` (420) and `shared/stage.ts`
  (1,895). With the storage layer (2,632, not in the plan's table) the
  picture under option A is about 10,000 lines of code and 3,800 of tests.
  The whole folder would be 13,000 to 14,000 lines of TypeScript and about
  4,200 of Python.
- **The MD images cannot be shown in place (confirmed).**
  `storage/positions.py:219-234` accepts only OME-Zarr or an OME-TIFF with
  ZMART's own note. Every site would be written again: about 10.8 GB for a
  96-well plate with 4 sites and 2 channels.
- **A trap in that copy:** `positions.py:414,479-493` takes 1 µm per pixel for
  a TIFF without OME data, without refusing.
- **Option B is also larger than the plan says:** 1,300 to 1,600 lines, not a
  few hundred.
- **A third way, recommended by the architecture reviewer:** copy only the
  part of the canvas that knows no viewer (`viewer.ts`, `surface.ts`,
  `layers-above.ts`, `engines/gestures.ts`, `engines/opening-view.ts`,
  `channel-box.ts`, about 1,540 lines), and let the program behind the page
  draw tiles from the smaller copies the MD files already carry, with the
  display settings in the request, as `storage/jpeg_tiles.py:318` and
  `bridge/pictures.py:138` already do for the detection card. Contrast
  control stays; no conversion, no viewer service, no second display panel.
- **The canvas serves steps 3 to 10 of target acquisition,** so "copy after
  the revision has passed steps 6 to 8" does not protect a copy of it.
- The plan's sentence that the shared glue belongs in the viewer block is
  sound (`docs/principles.md:29-32`), but it argues for moving it first or
  not using it, not for copying it now.

## 4. Sampling and placing (plan section 6.6)

What the macro's users decided and step 8's code does not do (confirmed in
the code):

- **Even over the area** (`target_curation.py:671-683`); step 8 is even over
  the objects (`gating.ts:108`).
- **The sample is never changed to make placing easier.**
- **A seed:** the macro uses the seed plus the well's number and writes it
  down; step 8 uses `Math.random`, so every press gives another sample.
- **A margin for stage accuracy,** 5 % per side; step 8 has none.
- **An object is only taken if its surroundings fit the field;** step 8
  shrinks the margin instead, and covers an object larger than a field with
  several fields.
- **Step 8 may slide a field to a place outside every site.** The macro's
  rule then gives it to the first site and the coordinates land outside the
  image; that was never tried at the instrument.
- The plan's "it is one function" is wrong: it is five pieces
  (`eligible`, `_surs_sample`, `pool_well` with `owning_field`,
  `_place_disjoint`, the seed per well).

**Recommended by two reviewers:** start from the macro's whole rule set, run
as plain Python behind the page (it is tested and has known results); the
page draws what it returns.

## 5. The size of the field of view (plan section 6.3)

- The macro works it out from the overview's objective, tube lens, binning
  and camera region, and a fixed list of target magnifications. It assumes
  the target uses the whole camera and no binning.
- The documents record as not verified: the changer at 1x or 1.5x ("a 50 %
  swing"), and a cropped camera region.
- The overview's `.jdce` has no changer. **The workflow should read the
  target's own `.mxprotocol`** (objective, changer, region, binning).

## 6. "The framework is not changed" (plan section 2, rule 2)

Places where the repository assumes target acquisition is the only workflow
(confirmed):

- `zmart_interface/framework/test_workflow_halves.py:51` asserts that the
  only workflow with a Python half is `target_acquisition`. It fails the day
  a second one has a `bridge/`.
- `.github/workflows/tests.yml:145-146` names target acquisition's paths.
- Both workflows' Python halves share one set of start options
  (`framework/bridge/server.py:323-327`): a second `--output-root` should
  stop the start.
- One style sheet for the whole page (`vite.config.js:141`), with 539 global
  names in target acquisition's `style.css`, and page-wide names such as
  `window.__theStageCanvas`: a trimmed copy would restyle target acquisition.
- "Browse" works without a framework change, but the folder chooser is not
  part of the workflow API and is absent in a browser.

These are questions for Thom before the first building step.

## 7. Missing from the plan

- **The life of a curation:** where the workflow's own results go and who
  makes the folder (`analysis/warm.py:80-81` refuses to run without one);
  what happens when a second experiment is opened; what happens to a running
  detection when the operator switches workflow; the import itself is a long
  job; closing the window would lose hours of detection, so reading results
  back from disk belongs in the first version.
- **Stitched plates.** Both earlier production plates were one stitched
  image per well (about 8,500 pixels), made by MetaXpress, with no positions
  file. The plan reads only the unstitched kind. Either refuse them with a
  clear sentence or add them to the trial.
- **Size.** One image is 13.9 MB: a 96-well plate with 4 sites and 2
  channels is 10.7 GB, 384 wells 43 GB. The page gets every measurement of
  every object today (`detection.py:125-132`); it should ask only for the two
  plotted columns.
- **What the operator loses** compared with the macro: selecting by overlap
  of classes (double and triple positive), the seed, the stage margin, the
  per-well statuses, the record of a run (`curation_changes.csv`), the report
  pictures as a record, runs without a window.
- **Who installs what:** three analysis environments with Cellpose where
  users need only Fiji today; data on a network share.
- **The row format:** `z_index` and `t_index` are counted from 1 too; the box
  is written as centre minus 0.5 with width and height 1; without IN Carta
  there is no row to copy, so the workflow writes the identity columns itself
  (`plate_id` from the `.jdce`, `well_label` as `F - 3`).

## 8. What held

- Section 4 of the plan (the experiment on disk) is right, with small
  additions: `ImageMetadataFiles` is a list; `CollectionComplete` should be
  checked; site numbers run in a serpentine; the two traps are real.
- `PositionXUm/YUm` are the site's centre in the plate's frame (computed from
  the plate geometry).
- **New, confirmed by comparing the edges of neighbouring images:** image x
  runs along stage X and image y along stage Y.
- The detection reads the MD images as they are, if the call gives the pixel
  size, the stage position and where to write. Without the last it would
  write beside the nearest folder named `data`, which on `Z:\data\...` is
  `Z:\analysis\`.
- A workflow can run long jobs and be interrupted without anything from the
  framework. One window reads one folder of workflows.

## The reviewers' verdicts

- **Architecture:** the trial at the MD can go ahead. The first building step
  cannot start yet: redo the picture section with honest numbers, put the
  framework questions to Thom, write the life of a curation, complete the
  list of what the copied steps pull in.
- **Data and export:** at the instrument, in this order: the protocol of a
  working target acquisition; the ladder, one change per rung; one well from
  20x to 60x with a target near a site border.
- **Scope:** do not build the page workflow yet. First the trial on a fresh
  plate with a clear stop rule, then the small script with the unchanged
  macro on one real plate.
