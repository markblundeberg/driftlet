# AGENTS.md: driftlet

Guide for coding agents working in this repo: one preparing a pull request, or one changing a
fork of driftlet for its own use.

- **Read what your change touches,** not everything: the [README](README.md) and
  [conventions](docs/conventions.md) first, then the page for your area (the [device](docs/device.md)'s
  five and the [templates](docs/templates.md)' three are mapped there; [kit](docs/kit.md),
  [checking](docs/checking.md), [pages](docs/pages.md), [visualization](docs/visualization.md),
  [statistics](docs/statistics.md), [numerics](docs/numerics.md), [data](docs/data.md),
  [reliability](docs/reliability.md), [experiments](docs/experiments.md)), and for the source,
  [internals](docs/internals.md), whose "Where things live" maps it. The docs are the reference: a
  change that makes one untrue fixes it in the same commit, and so with a module's `// CONTRACT`.
  Math in them is $`…`$ inline (a bare $…$ breaks on GitHub) and ```math blocks; the README's is Unicode, for npm.
- **What doesn't bend:** pure-JS ES module, zero runtime dependencies, 1D, block-tridiagonal
  Jacobian, runs in a Web Worker, loadable from jsdelivr. And 2.x's API is frozen: exports, options,
  fields and warning codes may be added, but code that works today keeps working.
- **Converge or say why.** A heuristic or a fallback is fine; a wrong answer without a warning never is.
- **Tests are the deliverable.** A physics feature lands with an analytic validation test, under
  node's own runner, and a fix with a test that fails without it: `npm run failfirst -- <rev>
  test/<file>.test.js` shows that. How to check a change to the numerics is in
  [internals](docs/internals.md#checking-a-change-to-the-numerics).
- **Comments in src/** say what holds now, or why, in a line or two. What it used to do, and how
  the bug was found, go in the commit message.
- **Contributing:** work on a branch, in small commits, and open a pull request against `master`; the
  owner reviews it and cuts releases (leave `version` and the CDN pins to those). CI runs everything.
  Before you push: the tests of what you touched (`node --test test/<file>.test.js`; `npm test` is all
  of them, some 15 minutes), `npm run bench -- --check`, and `npm run smoke` after touching a demo or
  what one imports. A change that moves a saved baseline on purpose re-saves it (`--save`) in the
  same commit, and says why. `npm run figures` redraws the docs' figures from the examples above them
  (```` ```js figure=NAME ````), `npm run shots` the demos' screenshots: look at what changed.
- **Rules here stay few:** one lives in one place, and once a check enforces it, its prose goes.
- **Why driftlet exists:** someone asks their AI to explain a device (a solar cell, a battery, a
  nerve), and the AI answers with a live simulator that works the first time. The code is written
  by an AI, cold and in one shot, often without a console in view, and it's watched by a learner
  who can't check it. Honest thermodynamics is what lets that learner trust a surprise: when a
  curve dips or rings, it's the physics, not the solver. So the worst failure is a curve that
  looks plausible and teaches the wrong physics; next come an API an agent misreads on first
  contact, a failure that never reaches the page, and a slider that lags. Research numerics isn't the job (that isn't done in JS, and
  1D isn't enough for it). A corner case matters when it would mislead a learner, not when it
  would bother a referee, and a release that teaches well today beats a perfect one next month.
- **Background:** driftlet spins off the owner's ESBD web book (https://marklundeberg.com/esbd/,
  "electrochemical species band diagrams"), whose central idea is the species voltage `V_i =
  μ̄_i/(z_i F)`. driftlet doesn't require V_i (it's a display of μ̄_i, which also covers neutral
  species; the physics and the API are in μ̄), but it does insist on honest thermodynamics
  ([conventions](docs/conventions.md)): controls are μ̄ differences, φ is bookkeeping, band
  alignment is per interface. V_i is unorthodox, so don't push it: a device of electrons and holes
  alone gets the familiar energy-up band diagram (`energy: true`), and V_i comes in where it shows
  something that picture can't (ions, equilibrium between species), as an extra tool rather than a
  replacement.
