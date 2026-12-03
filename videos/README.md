# Videos

Six movies of binary mergers, computed with the relativistic (XCFC) engine
`xcfc_evolve_eqrescale.exe` and rendered with
`analysis/make_movie_views2.py`.

These are low-resolution runs: 1000 to 2000 particles per star on a 64³
grid. They show what the code does. They are not converged results. The
numbers quoted below were measured in the runs that produced the movies.

| File | Stars | What it shows | How the run ends |
|---|---|---|---|
| `nsns_radiation_reaction.mp4` | two neutron stars, 1.10 M☉ each | radiation reaction | normal end at 0.95 ms |
| `qsqs_radiation_reaction.mp4` | two quark stars, 1.35 M☉ each | radiation reaction; a pulsating remnant | normal end at 2.96 ms |
| `nsqs_merger_by_material.mp4` | quark star + neutron star, 1.35 M☉ each | mixed merger, coloured by material | matter reaches the edge of the grid at 2.01 ms |
| `nsqs_merger_escaper_removal.mp4` | same pair | the same run with escaper removal | guard stop at 2.32 ms |
| `nsqs_merger_combustion.mp4` | same pair | the same run with combustion | matter reaches the edge of the grid at 3.43 ms |
| `nsqs_combustion_collapse_stop.mp4` | quark star + neutron star, 1.35 M☉ each | combustion, then the collapse detector | collapse detector at 0.87 ms |

Masses are gravitational masses of the isolated stars.

## How to read a frame

- **Title.** Run name, time in milliseconds, number of particles.
- **Panels.** Top row: close view, face-on and edge-on. Bottom row: the
  same two views with a wide field; the dotted square marks the close
  window. Axes are in km.
- **Colour, one kind of matter.** Density, from black and purple (low)
  through blue, green and yellow to red (high).
- **Colour, two kinds of matter.** Blue is quark matter, orange is nuclear
  matter. Brightness is the density.
- **FATE row** (in M☉). Mass still in the box, mass removed (only with
  escaper removal), bound mass, unbound mass, and the minimum lapse. The
  lapse is 1 far from the stars and gets smaller as gravity gets stronger.
  The run stops if it falls below 0.25.
- **MADE OF row** (in M☉). Mass that started in each star. The
  two-material movies also show how much quark and nuclear matter there is
  now.

The full description is in
[docs/MANUAL_MOVIES.md](../docs/MANUAL_MOVIES.md).

## True for all six runs

- The stars do not start on a circular orbit. They start 23 to 27 km apart
  with 60 to 73% of the circular speed and fall together in less than
  1 ms. None of these runs is a slow inspiral.
- There are no neutrinos and no magnetic field.
- There is no horizon finder. "Collapse" means only that the minimum lapse
  fell below 0.25.
- One particle carries about 0.001 M☉, so any ejected mass is a handful of
  particles.
- Runs with a quark star use the tensile stabiliser, a numerical force
  that works against particle clumping.
- Radiation reaction and combustion are experimental, off by default and
  not certified. See [docs/NOT_CERTIFIED.md](../docs/NOT_CERTIFIED.md) and
  [docs/GW_RADIATION_CERTIFICATION.md](../docs/GW_RADIATION_CERTIFICATION.md).

## The six movies

### `nsns_radiation_reaction.mp4`

- **Stars.** Two neutron stars of 1.10 M☉ with the SFHoHD equation of
  state (`configs/eos_NS_SFHoHD.cfg`). 1063 particles each.
- **Switched on.** Radiation reaction (`--gw-reaction bt25`). It removes
  2.6% of the angular momentum.
- **End.** Normal end at 0.95 ms. No collapse: the minimum lapse is 0.37.
- **Keep in mind.** The movie shows that the reaction keeps working
  through a merger. It does not validate the reaction model or a waveform.

### `qsqs_radiation_reaction.mp4`

- **Stars.** Two quark stars of 1.35 M☉ (bag model, B^1/4 = 135 MeV;
  `configs/eos_QS_B135_a4075.cfg`). 2037 particles each.
- **Switched on.** Radiation reaction with the fade option
  (`--gw-reaction bt25 --gw-reaction-fade`). It acts on 61% of the steps,
  switches itself off twelve times when its own error check fails, and
  removes 3.5% of the angular momentum.
- **What happens.** The stars merge at about 0.8 ms into one object that
  pulsates strongly: its central density swings between about 1 and 2.5
  times the initial value. Nothing is ejected.
- **End.** Normal end at 2.96 ms. No collapse: the minimum lapse is 0.35.
- **Keep in mind.** The remnant (rest mass 3.29 M☉) is heavier than the
  heaviest non-rotating star of this equation of state (2.80 M☉). Rotation
  and heat hold it up for the length of this run. The total mass-energy
  rises by 2.6% during the run; it should stay constant.

### `nsqs_merger_by_material.mp4`

- **Stars.** A quark star (bag model, B^1/4 = 137.5 MeV;
  `configs/eos_QS_B137p5_a4075.cfg`) and a neutron star (SFHoHD),
  1.35 M☉ each. 1049 particles each.
- **Switched on.** Nothing extra. There is no combustion, so blue stays
  blue and orange stays orange.
- **End.** At 2.01 ms ejected matter reaches the edge of the grid and the
  run stops. No collapse: the minimum lapse is 0.31.
- **Keep in mind.** The unbound mass in the last frame, 0.013 M☉, is nine
  particles. Angular momentum drifts by 4%. The remnant moves 9 km away
  from the centre, because the two stars have different rest masses and
  the starting data carries a net momentum.

### `nsqs_merger_escaper_removal.mp4`

- **Stars.** The same pair and the same start as the previous movie.
- **Switched on.** Escaper removal (`--remove-escapers`): a particle that
  is unbound, or that crosses a face of the box, is taken out and its
  mass, energy and momentum are recorded.
- **What happens.** The movie is the same as the previous one until
  1.71 ms. Then twelve particles (0.017 M☉) are removed.
- **End.** At 2.32 ms a guard on the core density stops the run. This is
  an artefact of the guard, not a collapse: the guard loses track of the
  quark star's core when the quark matter wraps around the neutron-star
  core. The minimum lapse is 0.31.

### `nsqs_merger_combustion.mp4`

- **Stars.** The same pair and the same start again.
- **Switched on.** Combustion (`--combustion`): nuclear matter that
  touches quark matter turns into quark matter. Orange turns blue.
- **What happens.** Between 0.75 and 2.36 ms almost all the nuclear matter
  converts (1.48 of 1.49 M☉). The total rest mass does not change.
- **End.** At 3.43 ms matter reaches the edge of the grid and the run
  stops. No collapse.
- **Keep in mind.** The front speed (0.03 c) is an input, not a computed
  burning rate. No burning speed and no burning time can be read from this
  movie. Angular momentum drifts by 4.3%.

### `nsqs_combustion_collapse_stop.mp4`

- **Stars.** A quark star (bag model, B^1/4 = 135 MeV;
  `configs/eos_QS_B135_a4075.cfg`) and a neutron star (SFHoHD), 1.35 M☉
  each. 1063 particles each.
- **Switched on.** Combustion with the same front speed, 0.03 c.
- **What happens.** 27 conversions (0.038 M☉) between 0.66 and 0.86 ms.
- **End.** At 0.87 ms the minimum lapse falls below 0.25 and the collapse
  detector stops the run. The red banner "BLACK HOLE FORMED" means that
  the detector fired; the code has no horizon finder.
- **Keep in mind.** This is not a deflagration. The conversions mostly
  follow matter moving into the contact surface; the prescribed speed
  supplies about a third of the distance. There is no twin run without
  combustion, so the movie does not say whether burning changes the
  collapse.

## Making such a movie

```powershell
pip install -r requirements.txt

# one kind of matter, with the colour ramp used here:
python analysis\make_movie_views2.py --run runs\MYRUN --cmap rainbow

# two kinds of matter, coloured by material:
python analysis\make_movie_views2.py --run runs\MYRUN --by-material
```

`runs\MYRUN` is the output directory of a `merge` run. The movie is written
to `runs\MYRUN\movie_views_proj.mp4` unless `--out` names another file. All
options are in [docs/MANUAL_MOVIES.md](../docs/MANUAL_MOVIES.md).
