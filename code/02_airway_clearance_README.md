# AirwayTwin clearance check

One script that takes a surface mesh of an airway lumen, plans a route through
it, sweeps a capsule of fixed radius along that route, and reports how far the
capsule surface stays from the airway wall at every point. Where that distance
goes negative, the sample is flagged as a contact.

It exists to turn one sentence of the AirwayTwin pitch into a number: *how much
room does the instrument actually have, station by station, and where does it
run out.* It is a geometric measurement, nothing more.

## Install and run

    pip install -r 03_requirements.txt
    python3 01_airway_clearance.py --mesh airway.stl --radius 3.0

That is the whole command. No GPU, no service, no data download. On the test
mesh below it runs in about 1.4 s on a laptop CPU.

Options:

| flag | default | meaning |
|---|---|---|
| `--mesh` | required | STL of the airway lumen (binary or ascii) |
| `--radius` | 3.0 | capsule radius in mm, i.e. the instrument's half-width |
| `--spacing` | 2.0 | route sample spacing in mm |
| `--trim` | 6.0 | drop this many mm from each end of the route |
| `--out` | `airway_clearance` | prefix for the `.csv` and `.png` it writes |

Outputs: a table on stdout, `<out>.csv` (one row per sample) and `<out>.png`
(the annotated figure). Coordinates in the CSV are in the mesh's own frame,
in millimetres.

## What it computes, step by step

1. **Read the mesh.** Binary or ascii STL, triangles only. Duplicate vertices
   are merged so the surface is treated as one shell.
2. **Find the long axis** by principal component analysis of the vertices.
3. **Cut the lumen into cross-sections** 1 mm thick, perpendicular to that
   axis, and fit a circle to each section by least squares (Kasa algebraic
   fit). The circle centres are the crude centreline.
4. **Drop implausible sections.** Any section whose fitted radius falls outside
   0.6-1.5x the median is discarded. This is what removes the tapered ends of
   the mesh and partial rings, whose circle centre is not on the lumen axis; a
   route built through those points hugs the wall and produces fake contacts.
5. **Smooth and resample.** A cubic spline through the remaining centres is
   resampled every `--spacing` mm, and `--trim` mm is dropped from each end so
   the capsule does not hang out of the open ends of the mesh.
6. **Measure.** For every sample, compute the exact Euclidean distance from the
   route point to the nearest mesh triangle (closest point on triangle),
   reported as `wall_distance_mm`. Then `clearance_mm = wall_distance_mm - radius`.
   `contact = 1` when clearance is negative, i.e. when the capsule surface is
   inside the wall.

The capsule is treated as a swept sphere at each sample; the script does not
build a full swept volume between samples. With 2 mm spacing and a smooth
route that is adequate for a clearance report, and it is stated here rather
than hidden.

## The centreline is crude, and that is deliberate

This is a surface mesh, not a segmented volume, so there is no skeleton to
extract. Fitting circles to cross-sections is the cheapest method that is still
defensible, and its weakness is known: a real airway lumen is D-shaped, not
circular (cartilage anteriorly, flat membranous wall posteriorly), so the
fitted radius summarises the section and is *larger* than the true inradius.
That is why the reported wall distances (4.4-7.4 mm) are smaller than the
fitted circle radii (median 9.8 mm): the route runs down the middle of a
D-shaped lumen, and the nearest wall is the flat posterior side.

A production version would replace steps 3-5 with a proper skeleton, for
example a distance-transform medial axis on a voxelised volume. The measurement
in step 6 would not change.

## What it does not do

- No tissue deformation. The wall is rigid.
- No force, friction, torque or contact mechanics. Distance is not pressure.
- No robot model: no kinematics, no tendon behaviour, no control, no
  articulation limits. The capsule has no direction.
- No path planning or optimisation. It measures the route it is given, which
  it derives by the crude method above.
- No patient data and no clinical validation. It says nothing about safety in
  a patient.
- No registration, no segmentation, no CT handling. You bring a mesh.

## Test case: one trachea mesh

A single airway mesh was used for the run below: 2,202,184 bytes, 44,042 triangles, about 126 mm long and
20-30 mm across, stored in metres. It is a public-domain model, so no attribution is required for its use here.
It is included in this repository as `08_trachea_mesh_public_domain.stl`, so every number below can be
reproduced from this folder.

Real output from the run committed here:

    $ python3 01_airway_clearance.py --mesh 08_trachea_mesh_public_domain.stl --radius 3.0
    mesh            08_trachea_mesh_public_domain.stl
    triangles       44042
    cross-sections  120 kept of 131 fitted, circle radius min 5.84 / median 9.77 / max 11.61 mm
    route           54 samples, 108.7 mm long, 2.0 mm spacing, 6.0 mm trimmed at each end
    capsule radius  3.0 mm
    wall distance   min 4.37 / mean 6.09 / max 7.42 mm
    contact         0 of 54 samples (clearance < 0)
    closest approach 1.37 mm clearance at s = 0.0 mm

With a 6 mm capsule on the same route, the same anatomy fails:

    contact         23 of 54 samples (clearance < 0)
    closest approach -1.63 mm clearance at s = 0.0 mm

That pair is the point of the metric. The route does not change; the instrument
does, and 23 of 54 stations go from clear to in contact. The tightest station
in both runs is the tapered entry at the start of the route, not the middle of
the trachea.

### Limits of this particular mesh

- It is a surface with gaps: 10 disconnected components and 78 boundary edges,
  open at both ends, with no thickness and no tissue around it.
- Both ends taper, so the usable lumen is shorter than the mesh.
- The route has no anatomical direction. Nothing in the file marks which end is
  proximal, so the route starts at the low end of the principal axis. Clearance
  numbers do not depend on direction.
- Millimetre units are assumed. This mesh is in metres and the script reports
  mm; a mesh in other units will report scaled numbers without warning.

## Pointing it at another mesh

    python3 01_airway_clearance.py --mesh /path/to/patient_or_phantom.stl --radius 2.5 --out my_run

Nothing else changes. If the mesh is not a single tapering tube the circle fit
will degrade, and the section filter will drop more sections; check the
`cross-sections ... kept of ... fitted` line before trusting the table.

## Files

| file | what it is |
|---|---|
| `01_airway_clearance.py` | the script |
| `03_requirements.txt` | numpy, scipy, matplotlib |
| `04_run_3mm_radius_clearance.csv` | per-sample table from the 3 mm run |
| `06_figure_3mm_radius_clearance.png` | annotated figure from the 3 mm run |
| `05_run_6mm_radius_clearance.csv`, `07_figure_6mm_radius_clearance.png` | the same at 6 mm radius |
| `08_trachea_mesh_public_domain.stl` | the public-domain mesh the two runs above were made on |

Tested with Python 3.10, numpy 2.2.6, scipy 1.15.3, matplotlib 3.10.9.
