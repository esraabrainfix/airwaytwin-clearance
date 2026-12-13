# FOR THE ENGINEER

This document is written for one reader: an engineer who wants to know what this project is, why it exists, and what has actually been built.

## WHO WE ARE

Esraa Elmorshedy, and AirwayTwin. AirwayTwin is a research framework for patient-specific surgical robotics simulation and robustness testing.

## WHAT WE WANT TO DO

A surgical robot is trained and tested in simulation, where the anatomy and the tissue are what the model says they are. In a real patient the airway has a different shape and the wall a different stiffness. The tissue may be inflamed, and the instrument may enter at a different angle. The question this project asks is the one that follows: when the real anatomy and tissue differ from what the simulation assumed, does the surgical robot stay safe?

We want to turn that question into a number. Not "the simulation says the route is clear", but "this route survives this much change in the anatomy, and this is the parameter that breaks it first".

## WHY WE DO IT THIS WAY

Head and neck is the test area because the airway, the nerves and the large vessels sit close together and vary between people.

It is not a new simulator. The work sits on top of simulation and takes real upper-airway shapes from CT, then runs thousands of trials per case. Building a benchmark on existing simulation is deliberate: the individual steps, segmentation, route planning and virtual bronchoscopy, already work. What does not exist is a measurement of how often they fail and which anatomical factor causes the failure.

## WHAT VARIES, AND WHAT WE REPORT

Varied input: anatomy, tissue properties, breathing motion, tool angle and speed, latency, registration error.

Reported output: failure rate; peak contact force; the most dangerous parameter combinations; and a trust check that flags when the simulation itself is unreliable.

## WHAT THE CPU PROTOTYPE ALREADY SHOWED

It is a Python prototype on CPU. It does not run in a GPU physics engine yet.

v0.1, an idealised cylinder, 8,192 trials: failure rate 7.6%. The worst pair, large breathing amplitude plus positive registration error, fails about 30%. 5.6% of trials were flagged unreliable by the trust check, and those failed 43% of the time against 5.5% for the rest.

v0.2, one real mesh from CT.

v0.3, 29 real meshes, 8,192 trials each, plus an airflow estimate. The cohort was 30 real upper-airway meshes; 35 were processed, 29 passed quality control and 6 were excluded. About 10 seconds per case on CPU.

Across the 29 meshes:

- lumen radius 7.7 to 14.4 mm
- volume 24.3 to 73.3 mL
- narrowest section 17.8 to 363 mm2
- contact failure 7.46 to 7.53 percent
- peak airflow 2.1 to 28.1 m/s

The finding that matters most: the worst parameter pair is the same in all 29 cases, breathing amplitude plus registration error, and airway size changes that result by under 0.1 of a point. Anatomy variety alone does not move the verdict; the assumption about breathing and registration does.

## A THREE-MINUTE REPLAY DEMO

One screen, no internet, no live simulation. Every number is generated beforehand and the demo replays it.

- 0:00 to 0:15 - name and the question, limits bar underneath.
- 0:15 to 0:45 - one real airway rotating, tool beside the anterior wall.
- 0:45 to 1:15 - breathing starts, wall moves, tool still, contact force counter climbs.
- 1:15 to 1:50 - threshold crossed, screen turns red, sliders replay a recorded trial.
- 1:50 to 2:10 - risk heatmap over parameter pairs, worst pair pulses.
- 2:10 to 2:30 - the 29 airways in a row coloured by failure rate, click one to open its numbers.
- 2:30 to 2:50 - trust check: the same trial at dt and at dt/2, the result changes, unreliable marker appears.
- 2:50 to 3:00 - the limits screen, held.

## WHAT COMES NEXT

1. Port to a physics engine on GPU: a GPU-native simulator, or any engine that can be defended.
2. Replace the analytic contact model with soft-body tissue.
3. Add real breathing motion: a wall displacement over one cycle. The current numbers are assumed and need a source.
4. Run thousands of trials in parallel on GPU, instead of 10 seconds per case on CPU.
5. Produce the same outputs with the same definitions.
6. Run the trust check inside the run: dt against dt/2, one contact model against another, and validity depth.
7. Clean up the meshes: normals (one case has inverted normals), quality, units and a consistent format.

## WHAT WE DO NOT CLAIM

Not a device. Not a clinical result. No patient data and no patient-derived meshes in this delivery. No robot control, no force or tissue mechanics, no validation on real tissue. The simulation numbers above come from a CPU prototype and have not been validated against physical measurement. Nothing here predicts what happens in a patient.

## HOW TO READ THE REST OF THIS REPOSITORY

- `code/` - the clearance script, its own README, requirements, the public-domain mesh it was run on, and the two run outputs with their figures.
- `media/` - the two AirwayTwin recordings, and the research videos with their sources and licences listed in `media/SOURCES.md`.
- `demo/` - the offline demo bundle. Extract the zip and open `OPEN_AirwayTwin.html` in desktop Chrome or Edge; no internet, no install, no GPU.
- `figures/` - the two demo stills, and a public-domain respiratory tract diagram.

It is evidence of work done, not a literature collection.
