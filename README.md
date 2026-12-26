# AirwayTwin clearance

A surgical instrument is a capsule of fixed radius. This script asks one question of a real airway: at how many stations along the route does that capsule touch the wall?

On one public-domain trachea mesh (44,042 triangles, 126 mm long), a 3 mm capsule clears the wall at all 54 stations. Widen the same capsule to 6 mm on the same route and 23 of 54 stations are in contact. Same anatomy, same route, different instrument.

Everything below is reproducible from the files in this repository.

## Run it

    pip install -r code/03_requirements.txt
    python3 code/01_airway_clearance.py --mesh code/08_trachea_mesh_public_domain.stl --radius 3.0

That is the whole command: no GPU, no service, no data download, about 1.4 s on a laptop CPU. It prints a table to stdout and writes `airway_clearance.csv` and `airway_clearance.png` beside wherever you run it. Change `--radius 3.0` to `--radius 6.0` to reproduce the second run.

| flag | default | meaning |
|---|---|---|
| `--mesh` | required | STL of the airway lumen, binary or ascii |
| `--radius` | 3.0 | capsule radius in mm, the instrument's half-width |
| `--spacing` | 2.0 | distance between stations along the route, mm |
| `--trim` | 6.0 | mm dropped from each end of the route |
| `--out` | `airway_clearance` | prefix for the `.csv` and `.png` it writes |

Tested with Python 3.10, numpy 2.2.6, scipy 1.15.3, matplotlib 3.10.9.

## The two runs

| 3 mm capsule | 6 mm capsule |
|---|---|
| ![3 mm capsule on the trachea mesh, 0 of 54 stations in contact](code/06_figure_3mm_radius_clearance.png) | ![6 mm capsule on the same route, 23 of 54 stations in contact](code/07_figure_6mm_radius_clearance.png) |
| **0 of 54 stations in contact.** Tightest station +1.37 mm of clearance, at s = 0.0 mm. | **23 of 54 stations in contact.** Deepest contact -1.63 mm, at the same station. |

The per-station tables are committed as `code/04_run_3mm_radius_clearance.csv` and `code/05_run_6mm_radius_clearance.csv`: one row per station with its position along the route, the wall distance, the clearance and a contact flag.

The route does not change between the two runs, and the tightest station in both is the tapered entry at the start of the route, not the middle of the trachea. That pair is the point of the metric: the anatomy and the route stay fixed, the instrument changes, and 23 of 54 stations go from clear to in contact.

## What the script does

It reads a surface mesh of an airway lumen, plans a route down the middle of it, sweeps a capsule of fixed radius along that route, and reports how far the capsule surface stays from the wall at every station. Where that distance goes negative, the station is flagged as a contact.

The pipeline, all plain Euclidean geometry:

1. **Read the mesh.** Binary or ascii STL, triangles only. Duplicate vertices are merged so the surface is treated as one shell.
2. **Find the long axis** by principal component analysis of the vertices.
3. **Cut the lumen into cross-sections** 1 mm thick, perpendicular to that axis, and fit a circle to each by least squares (Kasa algebraic fit). The circle centres are the crude centreline.
4. **Drop implausible sections.** Any section whose fitted radius falls outside 0.6 to 1.5 times the median is discarded. That removes the tapered ends of the mesh and partial rings, whose circle centre is not on the lumen axis; a route built through those points hugs the wall and produces fake contacts.
5. **Smooth and resample.** A cubic spline through the remaining centres, resampled every `--spacing` mm, with `--trim` mm dropped from each end so the capsule does not hang out of the open ends of the mesh.
6. **Measure.** For every station, the exact Euclidean distance from the route point to the nearest mesh triangle (closest point on triangle), reported as the wall distance. Clearance is wall distance minus radius, and the station is a contact when clearance is negative.

The capsule is treated as a swept sphere at each station; I do not build a full swept volume between stations. At 2 mm spacing on a smooth route that is adequate for a clearance report, and it is stated here rather than hidden.

## The centreline is crude, and that is deliberate

This is a surface mesh, not a segmented volume, so there is no skeleton to extract. Fitting circles to cross-sections is the cheapest method that is still defensible, and its weakness is known: a real airway lumen is D-shaped, not circular (cartilage anteriorly, flat membranous wall posteriorly), so the fitted radius summarises the section and is larger than the true inradius. That is why the reported wall distances (4.4 to 7.4 mm) are smaller than the fitted circle radii (median 9.8 mm): the route runs down the middle of a D-shaped lumen, and the nearest wall is the flat posterior side.

A production version would replace steps 3 to 5 with a proper skeleton, for example a distance-transform medial axis on a voxelised volume. The measurement in step 6 would not change.

## What I do not claim

Not a device. Not a clinical result. No patient data and no patient-derived meshes in this delivery. No robot control, no force or tissue mechanics, no validation on real tissue. The simulation numbers above come from a CPU prototype and have not been validated against physical measurement. Nothing here predicts what happens in a patient.

No tissue deformation either: the wall is rigid, and distance is not pressure. There is no force, friction, torque or contact mechanics in the script, no robot model (no kinematics, no tendon behaviour, no control, no articulation limits, and the capsule has no direction), no path planning or optimisation, no registration, no segmentation and no CT handling. You bring a mesh.

## The wider study is not in this repository

Everything above is reproducible from these files. This section is not.

The wider AirwayTwin study ran a Monte Carlo harness over a cohort of real upper-airway meshes, 8,192 trials per case, to ask how often a planned route fails and which anatomical parameter breaks it first. That harness and those meshes are not included here, so none of the cohort numbers can be reproduced from this repository.

For the record, as reported from that run: 35 meshes were processed, 6 were excluded at quality control, and 29 remained in the cohort. Across those 29, lumen radius ran 7.7 to 14.4 mm, volume 24.3 to 73.3 mL, narrowest section 17.8 to 363 mm2, contact failure 7.46 to 7.53 percent and peak airflow 2.1 to 28.1 m/s, at about 10 s per case on CPU. The worst parameter pair was the same in all 29 cases, breathing amplitude plus registration error, and airway size moved that result by under 0.1 of a point. An earlier idealised-cylinder version, 8,192 trials, reported a 7.6 percent failure rate.

Treat those as reported, not reproducible. The reproducible part of this project is the clearance check above.

## What else is in this repository

- `code/` - the clearance script, its own longer README, requirements, the public-domain mesh it was run on, and the two runs with their tables and figures.
- `media/` - the two AirwayTwin recordings, and the research videos with their sources and licences listed in `media/SOURCES.md`.
- `demo/` - the offline demo bundle. Extract the zip and open `OPEN_AirwayTwin.html` in desktop Chrome or Edge; no internet, no install, no GPU.
- `figures/` - the two demo stills, and a public-domain respiratory tract diagram.

## Where this is going

1. Port the contact model to a physics engine on GPU, so the wall can deform instead of staying rigid.
2. Replace the analytic contact with soft-body tissue.
3. Add real breathing motion, a wall displacement over one cycle. The current numbers are assumed and need a source.
4. Run thousands of trials in parallel on GPU instead of 10 s per case on CPU.
5. Replace the circle-fit centreline with a proper medial axis.
6. Run the trust check inside the run: dt against dt/2, one contact model against another, and validity depth.
7. Clean up the meshes: normals (one case has inverted normals), quality, units and a consistent format.

## Licence

MIT, 2026 Esraa Elmorshedy. See `LICENSE`.
