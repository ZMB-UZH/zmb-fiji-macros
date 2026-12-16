"""
Tests for target_curation.py - `python test_target_curation.py` in CPython; in Fiji
Jython `import test_target_curation; test_target_curation.run_tests()`.

They live beside the macro, not inside it, because Fiji's Python cannot open a script
longer than 100,000 characters: it stops with "Mark invalid" before running a line, so
neither the folder picker nor the dialog appears. The last block here holds the macro
under that size.
"""
from __future__ import division, print_function
import io, os

import target_curation
from target_curation import (
    _OBJECTIVES,
    _overlap_area,
    _overview_tiff_path,
    _place_disjoint,
    _surs_sample,
    build_gate_spec,
    build_overview_layout,
    cell_radius,
    curate,
    dataset_extent,
    eligible,
    field_geometry_report,
    field_overlap,
    field_spans,
    fov_px_for,
    fov_row,
    gate,
    overview_from_results,
    overview_pixel_size,
    overview_scale,
    owning_field,
    parse_gate,
    parse_site,
    pool_well,
    read_csv,
    read_field_spans,
    read_image_description,
    select_and_place,
    site_status,
    touches,
    well_of,
    write_curated_output,)

# Measured in Fiji (Jython 2.7.4): a script of 99,901 characters runs, one of 100,101
# does not.
FIJI_SCRIPT_LIMIT = 100000

# The acceptance datasets live on the facility share, not in the repo, so every block
# that uses them skips when they are absent. Nico is the single-field control (one
# stitched montage per well); Babette is the four-field case (2x2, 10% overlap). Nico
# points at the untouched `- Copy`: the sibling folder without the suffix has already
# been curated in place, so its TargetData/ holds generated FOV rows rather than IN
# Carta's original objects.
# The standing single-field control: six wells, one stitched montage each, one signal.
# Read TargetData_original, never TargetData - this folder has been curated in place,
# so its TargetData/ holds generated FOV rows rather than IN Carta's own objects.
CONTROL_RESULTS = (r"Z:\transfer\Thom\10306\FIJI_Target_Curation_Test"
                   r"\0306_H2BmCherry_OVWF10x_TXRED"
                   r"\10306_H2BmCherry_OVWF10x_TXRED_20260429_151322\experiment\Results"
                   r"\curation test_2026-Apr-29-15-23-15-269\TargetData_original")
# A plate acquired as several fields per well, to run the well-level invariants
# against real geometry. The Babette plate this was written for is no longer on the
# share; point this at the next multi-field plate that is.
MULTIFIELD_RESULTS = (r"Z:\transfer\Thom\Babette MD"
                      r"\26.19 NPTX2 ASO IF test_20260722_104349\experiment"
                      r"\Results\TriplePositive_Thom_2026-Jul-22-12-20-15-690")
MULTIFIELD_GATE, MULTIFIELD_FOV = "Green:yes; Red:yes", 1536.0
# The Nico plate the montage goldens below were measured on, also gone from the share.
NICO_RESULTS = (r"Z:\transfer\Thom\Nico MD"
                r"\NB26-15_Overview10x_DAPI-mScarlet_20260713_152811\experiment_montage"
                r"\Results\mScarlet Cells_2026-Jul-13-17-23-33-077 - Copy")


def run_tests():
    fails = []

    def check(name, got, want):
        ok = got == want
        print(("  PASS " if ok else "  FAIL ") + name)
        if not ok:
            print("        got  %r\n        want %r" % (got, want))
            fails.append(name)

    def bx(x, y, w, h):
        return (float(x), float(y), float(w), float(h))

    def disjoint(tiles, fov):
        return all(abs(a["cx"] - b["cx"]) >= fov - 1e-9 or abs(a["cy"] - b["cy"]) >= fov - 1e-9
                   for p, a in enumerate(tiles) for b in tiles[p + 1:])

    # Goldens are the values this code produces; pinned so a change is noticed, and
    # verified identical in CPython and Fiji Jython.
    GOLDEN_TILES = [(1800.5, 1800.5), (1800.5, 1000.5), (0.5, 1800.5),
                    (200.5, 1000.5), (400.5, 400.5)]
    # Nico plate, gate `mScarlet cells:yes`, FOV 384 px (60x target from a 10x overview),
    # 5 cells/well, seed 42 - the parameters of the production run.
    GOLDEN_POSITIVES, GOLDEN_ELIGIBLE = 4253, 4247
    GOLDEN_ACQUIRED, GOLDEN_FOVS, GOLDEN_CAPTURED, GOLDEN_EXTRA = 167, 166, 282, 115
    NICO_FOV = 384.0

    # The single-field control plate, FOV 384 px, 5 cells/well, seed 42. Measured on
    # the code as it stood before well-level pooling and confirmed unmoved by it, so
    # these numbers pin the montage path itself, not merely today's output.
    CONTROL_FOV = 384.0
    CONTROL_POSITIVES, CONTROL_ELIGIBLE = 1637, 1637
    CONTROL_ACQUIRED, CONTROL_FOVS, CONTROL_CAPTURED, CONTROL_EXTRA = 30, 28, 240, 210

    print("gating")
    n1, n2 = bx(0, 0, 10, 10), bx(100, 0, 10, 10)
    ch = [bx(5, 5, 4, 4)]                                   # touches n1 only
    check("edge-only contact is not overlap", touches(bx(0, 0, 10, 10), bx(10, 0, 5, 5)), False)
    check("yes gate", gate([n1, n2], {"m": ch}, {"m": True}), [n1])
    check("no gate", gate([n1, n2], {"m": ch}, {"m": False}), [n2])
    check("gate builder -> spec (channel order, ignore dropped)",
          build_gate_spec(["A", "B", "C"], {"A": "positive", "B": "ignore", "C": "negative"}), "A:yes; C:no")
    check("gate builder all-ignore -> empty", build_gate_spec(["A"], {"A": "ignore"}), "")
    check("gate builder ignores the 'object' role",
          build_gate_spec(["A", "B"], {"A": "object", "B": "positive"}), "B:yes")
    check("gate builder round-trips via parse_gate",
          parse_gate(build_gate_spec(["mScarlet cells"], {"mScarlet cells": "positive"})), {"mScarlet cells": True})

    print("site parsing + overview layout")
    check("full site parsed", parse_site("R3-C2-F1-Z0-T4"), (3, 2, 1, 0, 4))
    malformed = False
    try:
        parse_site("R3-C2")
    except ValueError:
        malformed = True
    check("malformed site rejected", malformed, True)
    check("status full", site_status(5, 5, 5), "full")
    check("status low cells", site_status(4, 4, 5), "low_cells")
    check("status constrained", site_status(6, 4, 5), "constrained")

    layout_wells = [{"site": "R3-C2-F%d-Z0-T0" % f} for f in range(4)]
    laid = build_overview_layout(layout_wells)[(0, 0)]
    field_slots = dict((parse_site(site)[2], (v["field_row"], v["field_col"]))
                       for site, v in laid.items())
    check("deterministic field grid", field_slots,
          {0: (0, 0), 1: (0, 1), 2: (1, 0), 3: (1, 1)})
    check("four fields get unique slots", len(set(field_slots.values())), 4)
    uneven = build_overview_layout(
        layout_wells + [{"site": "R3-C3-F0-Z0-T0"}])[(0, 0)]
    check("all wells share one field grid",
          (uneven["R3-C3-F0-Z0-T0"]["field_rows"],
           uneven["R3-C3-F0-Z0-T0"]["field_cols"]), (2, 2))
    check("dataset extent spans every site",
          dataset_extent([{"base": [(0, 0, 10, 20)]},
                          {"base": [(100, 50, 5, 7)]}]), (105, 57))
    def meta_row(field, x, y):
        return {"Row": "3", "Column": "2", "Field": str(field), "ZIndex": "0",
                "Timepoint": "0", "PositionXUm": str(x), "PositionYUm": str(y),
                "ImageSizeXPx": "100", "ImageSizeYPx": "80"}

    metadata_rows = [meta_row(0, 10, 20), meta_row(1, 10, 30), meta_row(2, 25, 30)]
    check("stage metadata becomes well-local pixel spans",
          field_spans(metadata_rows, 0.5),
          {(3, 2, 0, 0, 0): (0.0, 0.0, 100.0, 80.0),
           (3, 2, 1, 0, 0): (0.0, 20.0, 100.0, 80.0),
           (3, 2, 2, 0, 0): (30.0, 20.0, 100.0, 80.0)})
    check("a field without a recorded image size is left out",
          field_spans([{"Row": "3", "Column": "2", "Field": "0", "ZIndex": "0",
                        "Timepoint": "0", "PositionXUm": "10", "PositionYUm": "20"}], 0.5), {})
    check("the well key drops the field but keeps the z/time facet",
          well_of("R2-C3-F1-Z0-T4"), (2, 3, 0, 4))

    faceted = build_overview_layout(
        [{"site": "R3-C2-F0-Z0-T0"}, {"site": "R3-C2-F0-Z1-T0"},
         {"site": "R3-C2-F0-Z0-T1"}])
    check("Z/T variants are separate facets", sorted(faceted), [(0, 0), (0, 1), (1, 0)])

    print("pooling overlapping fields into one well")

    def grid(cols, rows, size, pitch_x, pitch_y=None):
        """Fields of one well on a regular grid, numbered row-major."""
        pitch_y = pitch_x if pitch_y is None else pitch_y
        return dict((r * cols + c, (c * pitch_x * 1.0, r * pitch_y * 1.0,
                                    size * 1.0, size * 1.0))
                    for r in range(rows) for c in range(cols))

    def lattice(spans, step):
        """Every lattice point the fields image, with its owner and the fields that
        actually contain it - the sampled stand-in for 'the whole imaged area'."""
        fields = sorted(spans)
        far_x = max(spans[f][0] + spans[f][2] for f in fields)
        far_y = max(spans[f][1] + spans[f][3] for f in fields)
        out = {}
        for i in range(int(far_x / step) + 1):
            for j in range(int(far_y / step) + 1):
                x, y = i * step * 1.0, j * step * 1.0
                inside = [f for f in fields
                          if spans[f][0] <= x <= spans[f][0] + spans[f][2]
                          and spans[f][1] <= y <= spans[f][1] + spans[f][3]]
                if inside:
                    out[(x, y)] = (owning_field(x, y, spans, fields, -1), inside)
        return out

    def trimmed(x, y, cols, rows, size, pitch_x, pitch_y):
        """The owner under the textbook rule for a regular grid - half of every shared
        overlap trimmed off each side - which the nearest-centre partition must
        reproduce cell for cell."""
        col = sum(1 for c in range(cols - 1) if x > c * pitch_x + (size + pitch_x) / 2.0)
        row = sum(1 for r in range(rows - 1) if y > r * pitch_y + (size + pitch_y) / 2.0)
        return row * cols + col

    for label, cols, rows, size, pitch_x, pitch_y in [
            ("one field", 1, 1, 100, 100, 100),
            ("2x2 at 10% overlap", 2, 2, 100, 90, 90),
            ("3x3 at 10% overlap", 3, 3, 100, 90, 90),
            ("unequal overlap per axis", 2, 2, 100, 90, 80),
            ("abutting fields, no overlap", 2, 2, 100, 100, 100)]:
        spans_case = grid(cols, rows, size, pitch_x, pitch_y)
        points = lattice(spans_case, 5)
        orphans = sum(1 for own, inside in points.values() if own not in inside)
        strays = sum(1 for (x, y), (own, _) in points.items()
                     if own != trimmed(x, y, cols, rows, size, pitch_x, pitch_y))
        check("%s: every imaged point is owned by a field that imaged it" % label, orphans, 0)
        check("%s: ownership is exactly a half-overlap trim" % label, strays, 0)

    g22 = grid(2, 2, 100, 90)
    check("a point exactly on the midline goes to the lower field number",
          owning_field(95.0, 50.0, g22, sorted(g22), -1), 0)
    check("the four-way corner point goes to the lowest field number",
          owning_field(95.0, 95.0, g22, sorted(g22), -1), 0)
    gapped = grid(2, 1, 100, 110)
    check("a point in a gap between fields keeps the field it was detected in",
          owning_field(105.0, 50.0, gapped, sorted(gapped), 7), 7)

    seam = {0: (0.0, 0.0, 100.0, 100.0), 1: (90.0, 0.0, 100.0, 100.0)}
    check("one field per well is passed through untouched",
          pool_well({0: [bx(10, 10, 4, 4), bx(50, 50, 6, 6)]}, {0: (0.0, 0.0, 100.0, 100.0)}),
          ([bx(10, 10, 4, 4), bx(50, 50, 6, 6)], [(0, bx(10, 10, 4, 4)), (0, bx(50, 50, 6, 6))]))
    check("a pooled box carries its well position and its field-local original",
          pool_well({1: [bx(10, 20, 4, 4)]}, {1: (200.0, 300.0, 100.0, 100.0)}),
          ([bx(210, 320, 4, 4)], [(1, bx(10, 20, 4, 4))]))
    check("a cell both fields agree on is pooled once",
          len(pool_well({0: [bx(93, 40, 4, 4)], 1: [bx(3, 40, 4, 4)]}, seam)[0]), 1)
    check("one cell the two fields outline differently collapses to the lower field",
          pool_well({0: [bx(92, 40, 4, 4)], 1: [bx(4, 40, 4, 4)]}, seam),
          ([bx(92, 40, 4, 4)], [(0, bx(92, 40, 4, 4))]))
    check("two distinct cells either side of the seam are both kept",
          len(pool_well({0: [bx(90, 40, 4, 4)], 1: [bx(8, 40, 4, 4)]}, seam)[0]), 2)
    check("distinct cells in different fields are both kept",
          len(pool_well({0: [bx(20, 40, 4, 4)], 1: [bx(60, 40, 4, 4)]}, seam)[0]), 2)

    check("the overlap the acquisition recorded is recovered",
          field_overlap(grid(2, 2, 100, 90)), (0.1, 0.1))
    check("an overlap that differs per axis is reported per axis",
          field_overlap(grid(2, 2, 100, 90, 80)), (0.1, 0.2))
    check("fields that merely abut overlap by nothing",
          field_overlap(grid(2, 2, 100, 100)), (0.0, 0.0))
    check("a gap between fields reads as negative overlap",
          field_overlap(grid(2, 1, 100, 110)), (-0.1, None))
    check("one field has no overlap to report",
          field_overlap(grid(1, 1, 100, 100)), (None, None))

    def as_well(spans_of_fields):
        return dict(((2, 3, f, 0, 0), s) for f, s in spans_of_fields.items())

    check("the report names the layout and the overlap it measured",
          field_geometry_report(as_well(grid(2, 2, 100, 90))),
          [u"field geometry: wells=1 fields=4 max-per-well=4",
           u"  overlap x: 10.0% of the field",
           u"  overlap y: 10.0% of the field"])
    check("a montage needs no geometry and the report says so",
          field_geometry_report({}),
          [u"field geometry: none recorded (a stitched montage needs none)"])
    check("one field per well is called out as nothing to pool",
          field_geometry_report(as_well(grid(1, 1, 100, 100))),
          [u"field geometry: wells=1 fields=1 max-per-well=1",
           u"  one field per well - nothing to pool"])
    check("a gap in the layout is warned about, not just reported",
          [l for l in field_geometry_report(as_well(grid(2, 1, 100, 110)))
           if u"WARNING" in l],
          [u"  WARNING: fields do not meet on x - part of the well was never imaged, "
           u"and cells there cannot be sampled"])
    check("an implausible overlap points at the pixel size and stage positions",
          [l for l in field_geometry_report(as_well(grid(2, 1, 100, 40)))
           if u"WARNING" in l],
          [u"  WARNING: over half the field overlaps on x - check the overview pixel "
           u"size and the recorded stage positions"])

    print("SURS + disjoint placement")
    check("oversized cell not eligible", eligible([bx(0, 0, 500, 500)], 100, 0.0, 0.0), [])
    _, tiles, _ = select_and_place([bx(0, 0, 10, 10), bx(20, 0, 10, 10)], 100, 0.0, 0.0, 5, 1)
    check("close pair -> 1 FOV, 2 cells", (len(tiles), len(tiles[0]["covered"])), (1, 2))
    _, tiles, _ = select_and_place([bx(0, 0, 10, 10), bx(1000, 0, 10, 10)], 100, 0.0, 0.0, 5, 1)
    check("far pair -> 2 disjoint FOVs", (len(tiles), disjoint(tiles, 100)), (2, True))
    # genuinely infeasible, not merely inconvenient: sample all three; A and B (70
    # apart, usable 60) cannot share a FOV, and B's whole feasible window lies within
    # one FOV width of A's, so no placement of B clears A. All three cells are sampled,
    # so all three are acquired: B's FOV is placed anyway, overlapping A's, because the
    # count is only allowed to fall short when the cells run out. Nothing here can be
    # swapped for it - each cell is its own frame - so overlap is the only way.
    got, tiles, _ = select_and_place([bx(0, 0, 4, 4), bx(70, 0, 4, 4), bx(1000, 0, 4, 4)],
                                     100, 0.2, 0.0, 3, 5)
    clashes = sum(1 for i, a in enumerate(tiles) for b in tiles[i + 1:]
                  if abs(a["cx"] - b["cx"]) < 100 and abs(a["cy"] - b["cy"]) < 100)
    check("a cell with no clear placement is imaged anyway, not given up",
          (len(tiles), set(b[0] for b in got)), (3, set([0.0, 70.0, 1000.0])))
    check("and it costs exactly one overlapping pair", clashes, 1)
    framed = [t for t in tiles if abs(t["cx"] - 72.0) <= 27.2 and abs(t["cy"] - 2.0) <= 27.2]
    check("the overlapping FOV still frames the cell it was placed for", len(framed), 1)
    check("the overlap taken is the least the window allowed",
          _overlap_area([{"cx": 2.0, "cy": 2.0}], framed[0]["cx"], framed[0]["cy"], 100)
          <= _overlap_area([{"cx": 2.0, "cy": 2.0}], 72.0, 2.0, 100), True)

    # ...and the awkward cell is never quietly traded for an easier neighbour. Cell 1's
    # window lies wholly within one FOV of cell 0 while cell 2's does not, but cell 2
    # was not sampled, so it is cell 1 that gets imaged - with overlap - and cell 2 is
    # left alone. Substituting it would make inclusion depend on how close a cell's
    # neighbours are, which is the density bias the sampling grid exists to remove.
    near = [bx(-20, -20, 40, 40), bx(40, -20, 40, 40), bx(130, -20, 40, 40)]
    near_hw = dict((i, 50.0 - cell_radius(near[i])) for i in range(3))
    near_x = dict((i, near[i][0] + 20.0) for i in range(3))
    near_y = dict((i, near[i][1] + 20.0) for i in range(3))
    kept = _place_disjoint([0, 1], near_x, near_y, near_hw, 100.0)
    check("the sampled cell is imaged, not an easier neighbour of it",
          (len(kept), disjoint(kept, 100.0),
           sorted(i for t in kept for i in t["covered"])), (2, False, [0, 1]))
    # ...whereas a cell whose window merely straddles a placed FOV is shifted clear
    # rather than dropped: centres 88 apart with a window of +/-27 around each, so the
    # midpoint sits 88 from the placed FOV (too close) but x = 102 is both a full FOV
    # width away and still inside the window. Before, this cell was given up.
    got2, tiles2, _ = select_and_place([bx(0, 0, 4, 4), bx(88, 0, 4, 4)], 100, 0.2, 0.0, 2, 5)
    check("cell shifted clear instead of dropped",
          (len(tiles2), disjoint(tiles2, 100), len(got2)), (2, True, 2))
    # a spread field (cells 200 px apart so no two share/overlap a 100 px FOV)
    field = [bx(x * 200, y * 200, 1, 1) for x in range(10) for y in range(10)]
    _, ftiles, _ = select_and_place(field, 100, 0.0, 0.0, 9, 3)
    check("all placed FOVs disjoint", disjoint(ftiles, 100), True)
    # per-area uniform: the sample tracks AREA, not cell density. Here 80% of the
    # cells are packed into one tiny clump (a single grid frame) and 25 sit spread
    # out; a per-CELL sample would draw ~80% of its picks from the clump, but the
    # grid draws only that one frame's worth (~1 of 25 = ~4%).
    bg = [bx(x * 800, y * 800, 1, 1) for x in range(5) for y in range(5)]
    clump = [bx(100 + (k % 10) * 2, 100 + (k // 10) * 2, 1, 1) for k in range(100)]
    mixed = bg + clump
    in_clump = set(range(len(bg), len(mixed)))
    cx = dict((i, mixed[i][0] + 0.5) for i in range(len(mixed)))
    cy = dict((i, mixed[i][1] + 0.5) for i in range(len(mixed)))
    per_trial = [sum(1 for i in _surs_sample(list(range(len(mixed))), cx, cy, 25, sd, mixed) if i in in_clump)
                 for sd in range(100)]
    clump_frac = sum(per_trial) / 100.0 / 25.0
    print("    clump share of sample = %.0f%% (its cells are 80%% of all; per-cell would be ~80%%)"
          % (100 * clump_frac))
    check("per-area uniform is not biased by dense clumps", clump_frac < 0.15, True)
    # Per-area uniformity across the WHOLE extent, not just within a clump: on an even
    # lattice each half of the scanned area must take half the picks. Folding the
    # trailing partial frame into the last full one used to draw ~65% from the near half.
    lattice = [bx(x * 10, y * 10, 1, 1) for x in range(41) for y in range(41)]
    lx = dict((i, lattice[i][0] + 0.5) for i in range(len(lattice)))
    ly = dict((i, lattice[i][1] + 0.5) for i in range(len(lattice)))
    mid_x = (min(lx.values()) + max(lx.values())) / 2.0
    mid_y = (min(ly.values()) + max(ly.values())) / 2.0
    picks = [i for sd in range(400)
             for i in _surs_sample(list(range(len(lattice))), lx, ly, 5, sd, lattice)]
    near_x = sum(1 for i in picks if lx[i] < mid_x)
    near_y = sum(1 for i in picks if ly[i] < mid_y)
    print("    halves took %d / %d (x) and %d / %d (y) of %d picks; equal area -> half"
          % (near_x, len(picks) - near_x, near_y, len(picks) - near_y, len(picks)))
    check("per-area uniform across the whole extent, both axes",
          (abs(2.0 * near_x / len(picks) - 1.0) < 0.10,
           abs(2.0 * near_y / len(picks) - 1.0) < 0.10), (True, True))
    g7 = [(t["cx"], t["cy"]) for t in select_and_place(field, 100, 0.0, 0.0, 5, 7)[1]]
    print("    tiles(seed 7) = %s" % g7)
    check("requested sample is a hard maximum", len(g7), 5)
    check("reproducible", g7, [(t["cx"], t["cy"]) for t in select_and_place(field, 100, 0.0, 0.0, 5, 7)[1]])
    check("portable golden (seed 7)", g7, GOLDEN_TILES)

    print("fov_row")
    row = fov_row({"object_id": "1", "well_label": "B - 3"}, 1, 100.0, 200.0, "FOV_1", 2.0)
    check("fresh id + identity kept", (row["object_id"], row["well_label"]), ("FOV_1", "B - 3"))
    check("bbox centred at point",
          (float(row["T1$AS_FID_Blob_BoundingBoxX"]), float(row["T1$AS_FID_Blob_BoundingBoxY"])), (99.0, 199.0))

    print("objective / overview inference")
    desc = ('<MetaData><prop id="Description" type="string" value="Binning: 1 x 1 '
            'Region: 2304 x 2304, offset at (0, 0)" />'
            '<prop id="camera-binning-x" type="int" value="1" />'
            '<prop id="HCS.ai Objective" type="string" value="10X Plan Apo Lambda D" />'
            '<prop id="HCS.ai Tube Lens" type="string" value="1X" /></MetaData>')
    scale = overview_scale(desc)
    check("overview scale parsed (10x, 1x, bin 1, 2304)", scale, (10.0, 1.0, 1, 2304))
    fov = dict((name, fov_px_for(m, c, scale[0], scale[1], scale[2], scale[3]))
               for name, (m, c) in _OBJECTIVES.items())
    print("    inferred FOV px (10x overview) = %s"
          % ", ".join("%s:%g" % (k, fov[k]) for k in ("2x", "4x", "10x", "20x", "40x", "60x")))
    check("2x  -> 11520 px", fov["2x"], 11520.0)
    check("20x -> 1152 px", fov["20x"], 1152.0)
    check("40x -> 576 px", fov["40x"], 576.0)
    check("60x -> 384 px", fov["60x"], 384.0)
    check("60x + 1.5x changer -> 256 px", fov["60x + 1.5x changer"], 256.0)
    # Read a real MetaXpress TIFF header, whichever plate is on the share. The optics
    # are the plate's own, so what is checked is that the fields come back usable - a
    # magnification, a binning and a region the FOV arithmetic can be driven with.
    real_ov = (_overview_tiff_path(MULTIFIELD_RESULTS)
               if os.path.isdir(os.path.join(MULTIFIELD_RESULTS, "TargetData")) else None)
    if real_ov and os.path.isfile(real_ov):
        mag_r, changer_r, binning_r, region_r = overview_scale(read_image_description(real_ov))
        check("real overview TIFF scale read",
              (mag_r > 0, changer_r > 0, binning_r >= 1, region_r > 0), (True,) * 4)
    else:
        print("  SKIP real overview TIFF (not present)")

    print("overview auto-discovery from the results folder")
    import tempfile, shutil
    ov_tmp = tempfile.mkdtemp()
    try:
        analysis = os.path.join(ov_tmp, "montage", "Results", "analysis")
        os.makedirs(os.path.join(analysis, "TargetData"))
        with io.open(os.path.join(analysis, "TargetData", "DAPI_singleTargetData_S.csv"),
                     "w", encoding="utf-8", newline="") as fh:
            fh.write(u"object_id,T1$AS_FID_Blob_BoundingBoxX,T1$AS_FID_Blob_BoundingBoxY,"
                     u"T1$AS_FID_Blob_BoundingBoxWidth,T1$AS_FID_Blob_BoundingBoxHeight\r\n")
        with io.open(os.path.join(analysis, "result_metadata.csv"), "w", encoding="utf-8", newline="") as fh:
            fh.write(u"well_label,greyscale_image\r\nB - 3,timepoint0\\ov.tif\r\n")   # names it, 2 up
        os.makedirs(os.path.join(ov_tmp, "montage", "timepoint0"))
        ov = os.path.join(ov_tmp, "montage", "timepoint0", "ov.tif")
        with io.open(ov, "w", encoding="utf-8") as fh:
            fh.write(u"x")
        check("overview image found by walking up from results", _overview_tiff_path(analysis), ov)
    finally:
        shutil.rmtree(ov_tmp, ignore_errors=True)
    if os.path.isdir(os.path.join(MULTIFIELD_RESULTS, "TargetData")):
        real_desc = overview_from_results(MULTIFIELD_RESULTS)
        check("overview auto-found + scaled from real results",
              overview_scale(real_desc)[0] > 0, True)
        check("overview pixel size read from the same image",
              overview_pixel_size(real_desc) > 0, True)
    else:
        print("  SKIP overview auto-discovery on real results (not present)")

    print("v1 output convention (synthetic dataset in a temp folder)")
    import tempfile, shutil
    tmp = tempfile.mkdtemp()
    try:
        td = os.path.join(tmp, "TargetData")
        os.makedirs(td)
        site = "R2-C03-F0-Z0-T0"
        dapi = ["object_id,well_label,T1$AS_FID_Blob_BoundingBoxX,T1$AS_FID_Blob_BoundingBoxY,"
                "T1$AS_FID_Blob_BoundingBoxWidth,T1$AS_FID_Blob_BoundingBoxHeight"]
        dapi += ["%d,B - 3,%d,0,10,10" % (i, i * 100) for i in range(4)]     # 4 nuclei
        ms = ["object_id,T2$AS_FID_Blob_BoundingBoxX,T2$AS_FID_Blob_BoundingBoxY,"
              "T2$AS_FID_Blob_BoundingBoxWidth,T2$AS_FID_Blob_BoundingBoxHeight"]
        ms += ["%d,%d,2,6,6" % (i, i * 100 + 2) for i in range(3)]           # positive on nuclei 0,1,2
        for name, lines in (("DAPI", dapi), ("mScarlet cells", ms)):
            with io.open(os.path.join(td, "%s_singleTargetData_%s.csv" % (name, site)),
                         "w", encoding="utf-8", newline="") as fh:
                fh.write(u"\r\n".join(lines) + u"\r\n")

        res, cur_dir, audit_dir = write_curated_output(tmp, "mScarlet cells:yes", 100.0,
                                                       sample_size=5, seed=1, run_note="t")
        n_fov = len(res["wells"][0]["tiles"])
        curated = os.path.join(cur_dir, "mScarlet cells_singleTargetData_%s.csv" % site)
        check("first run preserves originals", os.path.isdir(os.path.join(tmp, "TargetData_original")), True)
        check("curated per-site file written", os.path.isfile(curated), True)
        check("mirror + changes log written", os.path.isfile(os.path.join(audit_dir, "curation_changes.csv")), True)
        check("highest-T target lands in TargetData/", os.path.isfile(curated), True)
        check("lower-T base target is not emitted",
              os.path.isfile(os.path.join(cur_dir, "DAPI_singleTargetData_%s.csv" % site)), False)
        ch, rr = read_csv(curated)
        check("curated schema is highest T", "T2$AS_FID_Blob_BoundingBoxX" in ch, True)
        check("curated schema excludes base T", "T1$AS_FID_Blob_BoundingBoxX" in ch, False)
        check("3 positives -> 3 disjoint FOV rows", (len(rr), n_fov), (3, 3))
        check("result records independent selection/output roles",
              (res["base"], res["output"]), ("DAPI", "mScarlet cells"))
        check("synthetic site status", res["wells"][0]["status"], "low_cells")
        res2, _, _ = write_curated_output(tmp, "mScarlet cells:yes", 100.0, sample_size=5, seed=1, run_note="t2")
        check("rerun allowed (matches mirror) + reproduces", len(res2["wells"][0]["tiles"]), n_fov)
        rb = curate(os.path.join(tmp, "TargetData_original"), "DAPI:yes", fov_px=100.0, base="mScarlet cells")
        check("curate honours a chosen base object (not just the first channel)", rb["base"], "mScarlet cells")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    print("one well, four overlapping fields (synthetic)")
    tmp4 = tempfile.mkdtemp()
    try:
        FIELD, PITCH, FOV4 = 2304.0, 2073.5, 200.0        # 2x2 fields at 10% overlap
        origins4 = {0: (0.0, 0.0), 1: (PITCH, 0.0), 2: (0.0, PITCH), 3: (PITCH, PITCH)}
        spans4 = dict(((2, 3, f, 0, 0), (ox, oy, FIELD, FIELD))
                      for f, (ox, oy) in origins4.items())

        # Six physical cells: one in the interior of each field, one in the vertical
        # seam and one in the four-way corner. The seam cell falls in two fields'
        # images and the corner cell in all four, so the four CSVs hold ten rows.
        cells4 = [(500.0, 500.0), (3000.0, 500.0), (500.0, 3000.0), (3000.0, 3000.0),
                  (2150.0, 500.0), (2150.0, 2150.0)]
        td4 = os.path.join(tmp4, "TargetData")
        os.makedirs(td4)
        rows_written = 0
        for f, (ox, oy) in sorted(origins4.items()):
            local = [(x - ox, y - oy) for x, y in cells4
                     if ox <= x <= ox + FIELD and oy <= y <= oy + FIELD]
            rows_written += len(local)
            dapi4 = ["object_id,well_label,T1$AS_FID_Blob_BoundingBoxX,T1$AS_FID_Blob_BoundingBoxY,"
                     "T1$AS_FID_Blob_BoundingBoxWidth,T1$AS_FID_Blob_BoundingBoxHeight"]
            ms4 = ["object_id,T2$AS_FID_Blob_BoundingBoxX,T2$AS_FID_Blob_BoundingBoxY,"
                   "T2$AS_FID_Blob_BoundingBoxWidth,T2$AS_FID_Blob_BoundingBoxHeight"]
            for i, (x, y) in enumerate(local):
                dapi4.append("%d,B - 3,%g,%g,20,20" % (i, x - 10, y - 10))
                ms4.append("%d,%g,%g,12,12" % (i, x - 6, y - 6))
            for name, lines in (("DAPI", dapi4), ("mScarlet cells", ms4)):
                with io.open(os.path.join(td4, "%s_singleTargetData_R2-C03-F%d-Z0-T0.csv"
                                          % (name, f)), "w", encoding="utf-8", newline="") as fh:
                    fh.write(u"\r\n".join(lines) + u"\r\n")
        check("the four CSVs hold ten rows for six cells", rows_written, 10)

        try:
            curate(tmp4, "mScarlet cells:yes", fov_px=FOV4, sample_size=3)
            refused = False
        except ValueError:
            refused = True
        check("four fields without measured geometry is a hard failure", refused, True)

        res4 = curate(tmp4, "mScarlet cells:yes", fov_px=FOV4, sample_size=3, spans=spans4)
        placed4 = []
        for w in res4["wells"]:
            ox, oy = origins4[parse_site(w["site"])[2]]
            placed4 += [(t["cx"] + ox, t["cy"] + oy) for t in w["tiles"]]
        clashes = sum(1 for i, a in enumerate(placed4) for b in placed4[i + 1:]
                      if abs(a[0] - b[0]) < FOV4 and abs(a[1] - b[1]) < FOV4)
        owns_seam = [w["site"] for w in res4["wells"]
                     for b in w["selected"]
                     if abs(b[0] + b[2] / 2.0 - 2150.0) < 1e-9
                     and abs(b[1] + b[3] / 2.0 - 500.0) < 1e-9]

        check("the well is still reported as its four fields", len(res4["wells"]), 4)
        check("a cell imaged by several fields is curated once",
              sum(len(w["selected"]) for w in res4["wells"]), 6)
        check("the sample is drawn once for the well, not once per field",
              sum(len(w["acquired"]) for w in res4["wells"]), 3)
        check("no two of the well's FOVs overlap in well coordinates", clashes, 0)
        check("a seam cell goes to the field whose centre is nearest",
              owns_seam, ["R2-C03-F0-Z0-T0"])
        check("every field of the well reports the well's own status",
              sorted(set(w["status"] for w in res4["wells"])), ["full"])
        check("captured == acquired + extra across the well",
              (sum(w["captured"] for w in res4["wells"]),
               sum(len(w["acquired"]) + w["extra"] for w in res4["wells"])),
              (3, 3))
    finally:
        shutil.rmtree(tmp4, ignore_errors=True)

    print("real data - single-field montage control (auto-skip)")
    if os.path.isdir(CONTROL_RESULTS):
        res = curate(CONTROL_RESULTS, "Nuclei:yes", fov_px=CONTROL_FOV)
        pos = sum(len(w["selected"]) for w in res["wells"])
        acquired = sum(len(w["acquired"]) for w in res["wells"])
        captured = sum(w["captured"] for w in res["wells"])
        extra = sum(w["extra"] for w in res["wells"])
        fovs = sum(len(w["tiles"]) for w in res["wells"])
        print("    plate: positives=%d acquired=%d extra=%d captured=%d FOVs=%d"
              % (pos, acquired, extra, captured, fovs))
        check("control signals discovered", res["signals"], ["Nuclei"])
        check("control is one field per well",
              sorted(set(parse_site(w["site"])[2] for w in res["wells"])), [0])
        check("control positives (golden)", pos, CONTROL_POSITIVES)
        check("control eligible (golden)",
              sum(w["eligible"] for w in res["wells"]), CONTROL_ELIGIBLE)
        check("control acquired (golden)", acquired, CONTROL_ACQUIRED)
        check("control FOVs (golden)", fovs, CONTROL_FOVS)
        check("control captured (golden)", captured, CONTROL_CAPTURED)
        check("control extra/bonus (golden)", extra, CONTROL_EXTRA)
        check("control captured == acquired + extra", captured, acquired + extra)
    else:
        print("  SKIP (dataset not present)")

    print("real data - the retired Nico plate (auto-skip)")
    if os.path.isdir(os.path.join(NICO_RESULTS, "TargetData")):
        res = curate(NICO_RESULTS, "mScarlet cells:yes", fov_px=NICO_FOV)
        pos = sum(len(w["selected"]) for w in res["wells"])
        elig_n = sum(w["eligible"] for w in res["wells"])
        acquired = sum(len(w["acquired"]) for w in res["wells"])
        captured = sum(w["captured"] for w in res["wells"])
        extra = sum(w["extra"] for w in res["wells"])
        fovs = sum(len(w["tiles"]) for w in res["wells"])
        overlaps = sum(1 for wl in res["wells"] for a in range(len(wl["tiles"]))
                       for b in range(a + 1, len(wl["tiles"]))
                       if abs(wl["tiles"][a]["cx"] - wl["tiles"][b]["cx"]) < NICO_FOV
                       and abs(wl["tiles"][a]["cy"] - wl["tiles"][b]["cy"]) < NICO_FOV)
        print("    plate: positives=%d eligible=%d acquired=%d extra=%d captured=%d FOVs=%d overlaps=%d"
              % (pos, elig_n, acquired, extra, captured, fovs, overlaps))
        check("signals discovered", res["signals"], ["DAPI", "mScarlet cells"])
        check("plate positives (golden)", pos, GOLDEN_POSITIVES)
        check("plate eligible (golden)", elig_n, GOLDEN_ELIGIBLE)
        check("one field per well (the montage control)",
              sorted(set(parse_site(w["site"])[2] for w in res["wells"])), [0])
        check("no overlapping FOVs on the plate", overlaps, 0)
        check("plate acquired (golden)", acquired, GOLDEN_ACQUIRED)
        check("captured == acquired + extra", captured, acquired + extra)
        check("plate extra/bonus (golden)", extra, GOLDEN_EXTRA)
        check("extra_boxes count matches extra", sum(len(w["extra_boxes"]) for w in res["wells"]), GOLDEN_EXTRA)
        check("plate captured (golden)", captured, GOLDEN_CAPTURED)
        check("plate FOVs (golden)", fovs, GOLDEN_FOVS)
    else:
        print("  SKIP (dataset not present)")

    # A real multi-field plate, whenever one is on the share. The counts depend on the
    # plate, so what is asserted here are the invariants the well-level path must hold
    # on any of them - the same three the synthetic four-field well pins exactly.
    print("real data - multi-field plate (auto-skip)")
    if os.path.isdir(os.path.join(MULTIFIELD_RESULTS, "TargetData")):
        spans = read_field_spans(
            MULTIFIELD_RESULTS,
            overview_pixel_size(overview_from_results(MULTIFIELD_RESULTS)))
        res = curate(MULTIFIELD_RESULTS, MULTIFIELD_GATE, fov_px=MULTIFIELD_FOV, spans=spans)

        pooled, fields_per_well = {}, {}
        for w in res["wells"]:
            field = parse_site(w["site"])[2]
            ox, oy = spans[parse_site(w["site"])][:2]
            fields_per_well.setdefault(w["well"], set()).add(field)
            cur = pooled.setdefault(w["well"], {"cells": [], "tiles": []})
            cur["cells"] += [(b[0] + b[2] / 2.0 + ox, b[1] + b[3] / 2.0 + oy, field)
                             for b in w["acquired"]]
            cur["tiles"] += [(t["cx"] + ox, t["cy"] + oy, field) for t in w["tiles"]]

        def cross_field(well, key, near):
            items = well[key]
            return sum(1 for i, a in enumerate(items) for b in items[i + 1:]
                       if a[2] != b[2] and near(a, b))

        duplicates = sum(cross_field(w, "cells", lambda a, b:
                                     (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 < 40.0 ** 2)
                         for w in pooled.values())
        xfield = sum(cross_field(w, "tiles", lambda a, b:
                                 abs(a[0] - b[0]) < MULTIFIELD_FOV
                                 and abs(a[1] - b[1]) < MULTIFIELD_FOV)
                     for w in pooled.values())
        over_target = sum(1 for w in pooled.values() if len(w["cells"]) > 5)
        print("    plate: wells=%d fields/well=%s acquired=%d FOVs=%d"
              % (len(pooled), sorted(set(len(v) for v in fields_per_well.values())),
                 sum(len(w["cells"]) for w in pooled.values()),
                 sum(len(w["tiles"]) for w in pooled.values())))
        short = [w["site"] for w in res["wells"] if w["status"] == "constrained"]
        check("more than one field per well", max(len(v) for v in fields_per_well.values()) > 1, True)
        check("no cell is acquired from two fields of one well", duplicates, 0)
        check("no well exceeds the requested cell count", over_target, 0)
        # FOVs may now overlap where that was the only way to reach the requested count,
        # so what must hold is the reason a well falls short: never the placement.
        check("no well falls short while it still has cells to give", short, [])
        print("    cross-field FOV overlaps (allowed only as a last resort) = %d" % xfield)
    else:
        print("  SKIP (dataset not present)")

    # The macro has to stay small enough for Fiji to open it at all.
    print("Fiji can open the macro")
    macro = os.path.join(os.path.dirname(os.path.abspath(target_curation.__file__)),
                         "target_curation.py")
    with io.open(macro, "r", encoding="utf-8") as fh:
        size = len(fh.read())
    print("    target_curation.py = %d characters (Fiji's limit %d)" % (size, FIJI_SCRIPT_LIMIT))
    check("the macro is short enough for Fiji to open", size < FIJI_SCRIPT_LIMIT, True)

    print("\n" + ("ALL PASS" if not fails else "%d FAILED: %s" % (len(fails), fails)))
    return 1 if fails else 0

if __name__ == "__main__":
    import sys
    sys.exit(run_tests())
