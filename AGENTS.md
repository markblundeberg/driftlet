# AGENTS.md: driftlet

Guide for coding agents working in this repo: one preparing a pull request, or one changing a
fork of driftlet for its own use.

- **Start with the docs:** [README](README.md), [docs/conventions.md](docs/conventions.md),
  [docs/device.md](docs/device.md), [docs/statistics.md](docs/statistics.md),
  [docs/numerics.md](docs/numerics.md), [docs/kit.md](docs/kit.md),
  [docs/visualization.md](docs/visualization.md), [docs/data.md](docs/data.md),
  [docs/reliability.md](docs/reliability.md), [docs/experiments.md](docs/experiments.md), [docs/templates.md](docs/templates.md) and [ROADMAP.md](ROADMAP.md). Keep them true as the code changes, since they're the reference.
  For the source itself, [docs/internals.md](docs/internals.md): a module that states a contract at its
  head (under `// CONTRACT`: src/carry.js, src/api.js) is changed with its contract and a test in the same commit. Math
  in the docs is LaTeX for GitHub: inline as $`…`$ (the backticks keep markdown's emphasis rules
  out of it; a bare $…$ breaks wherever a `_` or `*` pairs up), displays in ```math blocks; the
  README stays Unicode, for npm.
- **Constraints that don't bend:** pure-JS ES module, zero runtime dependencies, 1D,
  block-tridiagonal Jacobian, runs in a Web Worker, loadable from jsdelivr.
- **Tests are the deliverable.** Every physics feature lands with an analytic validation test
  (the validation suite). Use node's built-in test runner (`node --test`), no test dependencies.
  The demos have a browser smoke test, `npm run smoke` (headless Chrome, also in CI): run it after
  touching a demo or anything they import. `npm run shots` retakes the screenshots (each page at
  a set state, on virtual time, so unchanged pages come out byte-identical). A figure in the docs
  is drawn by the example above it (a block fenced ```` ```js figure=NAME ````, its picture at
  docs/figures/NAME.svg): after changing one, `npm run figures` and look at what changed.
- **Contributing:** work on a branch and open a pull request against `master`; the owner reviews
  it and cuts releases. Keep commits small and logically scoped. Before you open it, run
  `npm test`, and `npm run smoke` if you touched a demo or anything one imports. CI also runs
  `npm run bench -- --check` (the five drivers' deterministic work counters, matrix factorisations
  and the like, against bench/baseline.json: one more than 2% over its baseline fails; a change
  that moves one re-saves it with `--save` in the same commit), `npm run types` with a strict check
  of the declarations, `npm run stress -- --check` (random devices, every result judged),
  `npm run promise -- --check` (random transients, each held to advance's promise),
  `npm run carry -- --check` (random edits, each carried state judged by saying the edit another way) and
  `npm run goes-on -- --check` (the docs' devices and the stress families', edited as a slider does: each carries, and steps on). A CDN pin in the README and llms.txt follows `version` in
  package.json, and a test checks it: leave both to the release.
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
