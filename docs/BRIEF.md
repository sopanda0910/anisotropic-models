# BRIEF — the advisor's questions, and what each of our runs is for

Kept as the yardstick: a new run should say which line of this brief it answers.

## 1. The texts, as received

**8 December 2026** (the brief from the project's advisor, pasted into the project):

> The challenge is to use Gaia data to ask 1) what's the upper limit on the BH that could be concealed in a particular GC? 2) what's the upper limit of
> the contribution of dark matter to the gravity of a particular GC? These questions are disjoint in that the BH manifests at the centre and DM (mostly)
> manifests at large r. In general both can be addressed by building self-consistent spherical models with f(E, L). I suggest holding ρ(r) constant and
> varying anisotropy via Cuddeford-Louis models (p.136). DR4 provides the projected density of stars, proper motions and line-of-sight velocities, so
> consider evaluating the likelihood of the data given a model using these data. Once you can make a model, use it to generate pseudo-data with similar
> quality to those provided by DR4. Then look for systematic data-model discrepancies when you vary f. Discover what range of fs are acceptable and
> understand what discrepancies arise when f is too wrong.
>
> As Sec 8.2 explains, a BH should be surrounded by a Bahcall-Wolf cusp. Sec 3.1.7 provides guidance as to how to add such a cusp to a simple model.
>
> If/when you move on to Gaia data, you'll look for model-data discrepancies when modelling without a BH/DM. If you find discrepancies, ask whether they
> can be fixed by adding a BH/DM. If you don't, what's the most massive BH you can add without introducing a discrepancy? I suspect a real issue regarding
> the BH will be: where is the centre of the GC really? You may find it useful to read Chapter 9 (formerly 8) of SDfP.

**12 December 2026** (the advisor's follow-up, passed on by a collaborator working on NGC 3201, who has their own repository):

> I made some mock data (without central BH) and fitted it to models with BH, and looked at one particular globular cluster and fitted it to
> Cuddeford-Louis. The immediate next steps that [the advisor] suggests is to: 1. Find classes of models (by means of confidence intervals of parameters) that are
> the most likely, and 2. Use more sophisticated models than Cuddeford-Louis, which will take mass segregation into account (the current naive CL results
> are bizarre if not problematic).

What the collaborator's repository contains, and how it compares with ours: PLAN.md, 2026-12-12.

## 2. The logic in five steps

1. Fix ρ(r) from the star counts. That fixes the stars' gravity.
2. Vary the anisotropy at that ρ(r). Each choice predicts velocities everywhere.
3. Blur the predictions with the data's errors, and find which f are acceptable and how the wrong ones fail.
4. Do all acceptable f, without any dark component, still miss the data in the same way? Only then is there something to explain.
5. Add a BH (centre) or dark matter (large r). Does it remove the discrepancy? If there was none, how much can be added before one appears? That is the limit.

The limit is the largest mass allowed by ANY acceptable f, so steps 2–3 come first. Mass and anisotropy can trade off, and that trade is the question.

## 3. Where each part stands (16 December 2026, M4)

*Superseded on 17 December: the current status is the summary table of [STUDY.md](STUDY.md) §1. This table is kept as the record of 16 December.*

| Brief | Done | Not done, or off the brief |
|---|---|---|
| Upper limit on a BH | about 0.85% of M4's mass with rho(r) from star counts, but NOT valid yet: the same method gave 0.83% for a fake cluster with 1% (errors of rho(r) ignored; PLAN.md 16 December). The earlier 1.58% used a wrong core density | the centre was held at the catalogue position; a segregated stellar model was not used |
| Upper limit on dark matter at large r | pseudo-data only: about 10–25% of M_* inside r_t could be seen (8 Dec, single-mass, older code) | **no limit for M4.** The "dark mass" runs are all central: they are not this question |
| Hold ρ(r), vary anisotropy (Cuddeford–Louis) | pseudo-data (8 Dec): anisotropy starting inside ~3 r_h is seen, beyond ~10 r_h it is not | done on M4, 16 December (PLAN.md): tangential outside, isotropic inside; errors of ρ(r) not yet included. Earlier runs were not this test: the CL grid of 14 Dec changed density and anisotropy together. The free-form f keeps the gravity fixed but lets its own density move: without a central mass it is 9% low inside 1′ |
| Which f are acceptable, how do wrong ones fail | comparison in cells, blurred to the data (scripts/coarse_compare.py) | used so far for two models only (with and without a central mass) |
| Bahcall–Wolf cusp | in every BH model | its stars are not counted in HST |
| Where is the centre? | code exists (`recentre`) | never varied in a BH limit |
| Classes of likely models (follow-up) | method (THEORY §18), King and multi-mass grids | 28 anisotropies at fixed ρ(r) scored; no calibrated class yet |
| Mass segregation (follow-up) | multi-mass models fitted to M4 | not combined with the central mass. Heavy remnants sink to the centre, so this is the natural rival to a BH |

The HST-error mocks of 15 December answered a side question (can bad errors look like mass?). It matters for step 4 but is not a goal in itself.
