// driftlet 2.0's public types, as JSDoc for `npm run types` (tsc → types/*.d.ts). No code: each
// typedef is exported by the modules that name it (index.js, kit.js). Units are SI throughout
// (m, s, V, A/m², mol/m³, J/mol, K), and a "per area" quantity is through the device's cross-section
// (A/m² planar; A through a geometry's).
//
// CONTRACT
//
// A type here says what the code returns and takes, checked by test/types.test.js: it compiles
// test/types/usage.js against the emitted declarations under tsc --strict and runs it on real
// results, where every key a result carries is declared and every key declared required is there.
// Where the code returns more than it documents (solver internals: diagnostics, a state's
// bookkeeping), the type says so with an index signature of unknown rather than guess a shape.
// A definition's type is looser than compile(): it admits each key compile reads, and compile still
// refuses what doesn't fit (a DefinitionError naming the path); it never refuses one compile takes.

// --- plain data

/**
 * A table read linearly in device x (m), held at its end values beyond them: a definition's profile
 * (c0, donors, acceptors, fixedCharge, a grade, a cross-section). The kit's tabulate(f) writes one.
 * @typedef {{ x: number[], values: number[] }} Profile
 */

/**
 * A waveform, piecewise linear on the state's clock (s): a step is two points at one time; with
 * repeat, it repeats with period t.at(-1) − t[0]. A control of advance(), never part of a
 * definition. The kit's pulse, square, triangle, ramp and shift write them.
 * @typedef {{ t: number[], values: number[], repeat?: boolean }} Waveform
 */

/**
 * What a result says of itself: something past its threshold that is likely not what was meant, or a
 * caveat on the answer. `message` is for a page to show: what on it can't be trusted, and by how much, its code at its
 * end, '… (grid.error)'. `fix` is for the page's author: what to write to change that. `detail` is the measure behind
 * it. All three are prose, and may be reworded; `code` and the named fields are stable. A number `fix` works out is one of them: a
 * grid as `regrid`, ready for dev.regrid, else under its option's name (`offset`, `mu0`, `maxStep`, …). `note` true: nothing a reader sees is wrong, so a page leaves it out. The kit's statusLine(r) does both. `code` is stable, to filter on ('grid.error', 'cold.sealed',
 * 'advance.budget', …: docs/internals.md, "Messages, warnings"); some codes carry their numbers
 * beside the message (advance.budget: time, to, budgetMs, elapsed; advance.state-error: a returned
 * state's carried error over 3× its scale, its ratio, error, scale, time and carriedIn, where naming
 * the row or store).
 * @typedef {{ code: string, message: string, fix?: string, detail?: string, note?: boolean, where?: string,
 *   regrid?: GridOptions & { regions?: Record<string, GridOptions> }, [number: string]: unknown }} Warning
 */

// --- the definition

/**
 * A species: its name (any string without the keys' punctuation), its charge number z and its
 * reference concentration cRef (mol/m³; a conductor's carrier needs none).
 * @typedef {{ name: string, z: number, cRef?: number }} SpeciesDef
 */

/**
 * A species in a material: D (m²/s; 0 is immobile), mu0 its standard chemical potential (J/mol),
 * cRef (mol/m³, overriding the species'), band (a semiconductor's, from the kit's data).
 * @typedef {{ D?: number, mu0?: number, cRef?: number, band?: string }} MaterialSpeciesDef
 */

/**
 * A statistics model over some of a material's species (ideal statistics where none is given).
 * @typedef {{ type: 'ideal', species: string[] }
 *   | { type: 'fermi-dirac', species: string[], order?: number }
 *   | { type: 'lattice', species: string[], cMax: number }
 *   | { type: 'redlich-kister', species: string[], cMax: number, A: number[] }
 *   | { type: 'debye-huckel', species: string[], epsr?: number, a?: number }} StatisticsDef
 */

/**
 * A material: epsr its relative permittivity (0: strictly neutral, each node's charge zero), its
 * species, the temperature T its data are for (K; the kit's data stamp it, and a device at another
 * T is refused), statistics, Maxwell–Stefan transport; or a conductor (a metal: one carrier,
 * ohmic), with neutral species inserted in it as a host.
 * @typedef {{ epsr: number, species: Record<string, MaterialSpeciesDef>, T?: number, mu0T?: number,
 *   data?: Record<string, unknown>, statistics?: StatisticsDef[],
 *   maxwellStefan?: { closure: { total?: number, volumes?: Record<string, number>, solvent?: string }, D: Record<string, number>, frame?: 'volume' } }
 *   | { conductor: { species: string, conductivity: number }, T?: number,
 *   inserted?: Record<string, { D: number, mu0: number, cMax: number, g?: number, ocv?: { x: number[], E: number[], muRef?: number, z?: number } }> }} MaterialDef
 */

/**
 * A piece of a definition's library: species and materials, merged by name (the kit's
 * semiconductor(), aqueous(), metal() and trap() write them).
 * @typedef {{ species?: SpeciesDef[], materials?: Record<string, MaterialDef> }} LibraryPiece
 */

/**
 * Grid options (m): each left out keeps its default. hmin the finest cell, at a region's ends and
 * at the facing edges of two contact pads in it;
 * hmax the coarsest; ratio the growth from cell to cell; minCells a region's least; hLeft, hRight
 * a region's end cells.
 * @typedef {{ hmin?: number, hmax?: number, ratio?: number, minCells?: number, hLeft?: number, hRight?: number }} GridOptions
 */

/**
 * A region, left to right: its name (required; no '|' or '/'), material and length (m). c0 is the
 * amount of each species to start from (mol/m³, a number or a profile), needed for whatever no
 * contact feeds; fixedCharge (C/m³) or donors/acceptors (mol/m³, one or the other); a grade of its
 * material's species and ε along x; a flow velocity (m/s, toward +x) and eddy mixing (m²/s).
 * @typedef {{ name: string, material: string, length: number,
 *   c0?: Record<string, number | Profile>, fixedCharge?: number | Profile, donors?: number | Profile, acceptors?: number | Profile,
 *   grade?: { species?: Record<string, { mu0?: number | Profile, cRef?: number | Profile, D?: number | Profile }>, epsr?: number | Profile },
 *   velocity?: number, mixing?: number, grid?: GridOptions }} RegionDef
 */

/**
 * Where a metal's face holds zero charge: an electrode potential E (V) against a named couple
 * ({ equation, at: its participants' concentrations }) or a kit electrode ({ ...AgAgCl, at: { 'Cl-':
 * c } }: its ion, offset), or a number, V − φ_edge at zero charge in the model's own gauge (at a
 * contact or a port, the only form).
 * @typedef {number | { E: number, vs: { equation?: string, nu?: Record<string, number>, at: Record<string, number>, fixed?: Record<string, number>, ion?: string, offset?: number } }} ZeroCharge
 */

/**
 * A capacitor: C (F/m²) and where it holds zero charge (a membrane's face needs none: a dipole
 * aligns it).
 * @typedef {{ C: number, zeroCharge?: ZeroCharge }} Capacitance
 */

/**
 * A gate's rate (1/s) as a function of the voltage it reads: NeuroML's three forms.
 * @typedef {{ type: 'exp' | 'sigmoid' | 'expLinear', rate: number, midpoint: number, scale: number }} GateRate
 */

/**
 * How a species crosses a face: freely ('equilibrium'), not at all ('blocked'), or by a law,
 * gated by the face's gates (each gate's power).
 * @typedef {'equilibrium' | 'blocked' | { type: 'equilibrium' } | { type: 'blocked' }
 *   | { type: 'conductance', G: number, gates?: Record<string, number> }
 *   | { type: 'permeability', P: number, gates?: Record<string, number> }} FaceLink
 */

/**
 * A reaction at a face or a port: its equation ('Fe3+ + e- = Fe2+'; a participant on both sides of
 * a face labelled 'Li+(left)') or its nu, and its kinetics: Butler–Volmer (k0, mol/(m²·s), alpha),
 * Marcus–Hush–Chidsey (lambda, J/mol, in place of alpha), a reversible two-state law in place of
 * k0 (saturating: its forward and backward limits, mol/(m²·s), and each reactant's half-saturation
 * concentration, mol/m³), or interface SRH at a pinned face (srh: capture velocities, m/s); fixed
 * participants that aren't species (a solid, the solvent) at their μ (J/mol); bare: its transition
 * state holds a bare site of the face's surface.
 * @typedef {{ equation?: string, nu?: Record<string, number>, k0?: number, alpha?: number, lambda?: number,
 *   saturating?: { vmax: number, K: Record<string, number>, vmaxReverse?: number },
 *   fixed?: Record<string, number>, bare?: boolean, srh?: { vn: number, vp: number, n1?: number } }} FaceReactionDef
 */

/**
 * A face between two regions, keyed 'A|B' left to right. Between one material it needs nothing.
 * An alignment between two materials is never defaulted: a dipole (V, φ_R − φ_L) or a step of one
 * species' level (phi 'pinned', the default where both sides have a φ). A metal's face, or a membrane,
 * is a capacitance, or phi 'uncharged' (no charge on the face and no displacement through it: beside
 * a metal, a bare electrode's face; between two sides, a Donnan face); beside a semiconductor a
 * metal's e⁻ is written species: { 'e-': 'blocked' } (a metal that passes its e⁻ into a
 * semiconductor is a contact: the kit's ohmic(), or a pinned barrier); diffuse puts an analytic double
 * layer beside a strictly neutral side; inner, an inner Helmholtz plane and what adsorbs on it;
 * gates with gating (which side is inside, and the voltage their rates were fitted in); species,
 * how each crosses; reactions; surface, species that sit on a metal's face; planes and gaps, the
 * general form the shorthands write; sheetCharge, a fixed charge on its plane (C/m²; a membrane's on
 * its right plate), not at a metal's face.
 * @typedef {{ capacitance?: Capacitance, diffuse?: { epsr: number }, inner?: Record<string, { C: number, adsorbates: Record<string, { mu0: number, sites: number, g?: number, k: number, theta0?: number }> }>,
 *   gates?: Record<string, { alpha: GateRate, beta: GateRate }>, gating?: { inside: string, voltage: 'membrane' | 'bath-to-bath' },
 *   species?: Record<string, FaceLink>, reactions?: FaceReactionDef[], phi?: 'pinned' | 'uncharged',
 *   dipole?: number, step?: { species: string, value: number }, planes?: { name: string, fixedCharge?: number }[], gaps?: { dipole?: number, C?: number }[],
 *   surface?: Record<string, { mu0: number, capacity: number, theta0?: number }>, sheetCharge?: number }} InterfaceDef
 */

/**
 * How a contact holds or passes a species: in equilibrium with its terminal (offset, V: its level
 * less the terminal's), blocked, or at a rate (a conductance G, an exchange k, a surface velocity v).
 * A charged species but the terminal's gives its offset; a neutral one its outside mu (J/mol), as an
 * exchange (a neutral species' law) always does.
 * @typedef {'equilibrium' | 'blocked' | { type: 'blocked' } | { type: 'equilibrium', offset?: number, mu?: number }
 *   | { type: 'conductance', G: number, offset?: number } | { type: 'exchange', k: number, mu: number }
 *   | { type: 'velocity', v: number, offset?: number, mu?: number }} ContactLink
 */

/**
 * A composition held at a contact (or a port), read by a named reference: a species of c ('Cl-'),
 * a kit electrode ({ equation, ion, offset }: AgAgCl, SHE) or 'phi' (the bath's φ, where it is
 * exact). sealed lists the species it holds back. The kit's bath() writes the contact.
 * @typedef {{ c: Record<string, number>, reference: string | { equation?: string, ion: string, offset: number },
 *   offset?: number, material?: string, sealed?: string[] }} BathDef
 */

/**
 * A port's bath: the outside's composition, read by its reference as a contact's bath is (no
 * material or sealed: those place a contact's end region).
 * @typedef {{ c: Record<string, number>, reference: string | { equation?: string, ion: string, offset: number }, offset?: number }} PortBathDef
 */

/**
 * A contact, 'left' (x = 0) or 'right': its default drive (V, I in A/m² into the device, or V
 * behind R in Ω·m²), the species whose level its terminal's V is, how it holds each species, its φ
 * law ('bulk': charge-neutral, beside ε > 0 only where every charged species there is held in
 * equilibrium; 'uncharged': no displacement passes; pinned at zeroCharge, V − φ at the end where
 * it holds no charge, a number or 'neutral': computed once, at compile, where the end is neutral at
 * equilibrium, 'bulk''s alignment, also where a trap's states or a rate-linked carrier sit there), a
 * capacitor (a blocking plate), or a bath ('bulk', or with phi 'uncharged' or the neutral-aligned
 * plate). The kit's ohmic() and bath() write them.
 * @typedef {{ V?: number, I?: number, R?: number, terminal?: string, species?: Record<string, ContactLink>,
 *   phi?: 'bulk' | 'uncharged' | { type: 'pinned', zeroCharge: number | 'neutral' }, capacitance?: Capacitance, bath?: BathDef }} ContactDef
 */

/**
 * A port, keyed by name: an electrode or channel acting over a window of a region ([x0, x1] in
 * device x, m; the whole region if left out), with area per volume (1/m), and like a contact its
 * drive, terminal, links, capacitor, reactions, gates, surface species or bath.
 * @typedef {{ region: string, window?: [number, number], V?: number, I?: number, R?: number, terminal?: string, offset?: number,
 *   area?: number, capacitance?: Capacitance, reactions?: FaceReactionDef[],
 *   species?: Record<string, 'equilibrium' | 'blocked' | { type: 'blocked' } | { type: 'equilibrium', offset?: number, mu?: number } | { type: 'conductance', G: number, offset?: number, gates?: Record<string, number> } | { type: 'exchange', k: number, mu?: number }>,
 *   surface?: Record<string, { mu0: number, capacity: number, theta0?: number }>, gates?: Record<string, { alpha: GateRate, beta: GateRate }>,
 *   bath?: PortBathDef }} PortDef
 */

/**
 * A bulk reaction: its equation or nu, and one law per material: mass action (kf, by material),
 * SRH (tauN, tauP in s, n1 in mol/m³) or Auger (Cn, Cp), on 'e- + h+ = 0'; fixed participants at
 * their μ (J/mol).
 * @typedef {{ equation?: string, nu?: Record<string, number>, kf?: Record<string, number>,
 *   srh?: Record<string, { tauN: number, tauP: number, n1?: number }>, auger?: Record<string, { Cn: number, Cp: number }>,
 *   fixed?: Record<string, number> }} BulkReactionDef
 */

/**
 * A light source, keyed by name: a beam (flux, mol/(m²·s), absorbed at alpha, 1/m, in its material,
 * entering from the side toward points away from; or alpha by material, { Si: 1e6 }, and no material, where
 * several take it in turn) or a uniform rate (mol/(m³·s)) over [from, to]
 * (device x, m); makes, what one absorbed photon makes ('e- + h+' by default where both are species).
 * @typedef {{ from?: number, to?: number, toward?: '+x' | '-x', makes?: string | Record<string, number> }
 *   & ({ material: string, flux?: number, alpha?: number, rate?: number } | { material?: undefined, flux: number, alpha: Record<string, number>, rate?: undefined })} LightDef
 */

/**
 * A device, as plain data (JSON-able, structured-cloneable into a Worker), in SI. T is required;
 * regions run left to right; interfaces are keyed 'A|B' by their regions' names (or an array, by
 * position); contacts are 'left' and 'right'; ports and light are keyed by name. Nothing that
 * carries physics is defaulted (an alignment, a capacitor's zero charge, a bath's reference, the
 * side a gate calls inside). compile(def) refuses what it can't build, naming the path and the fix.
 * @typedef {{ version?: 2, T: number, library?: LibraryPiece[], species?: SpeciesDef[], materials?: Record<string, MaterialDef>,
 *   regions: RegionDef[], interfaces?: Record<string, InterfaceDef> | InterfaceDef[], contacts?: { left?: ContactDef, right?: ContactDef },
 *   ports?: Record<string, PortDef>, bulkReactions?: BulkReactionDef[], light?: Record<string, LightDef>, grid?: GridOptions,
 *   geometry?: 'planar' | 'spherical' | 'cylindrical' | { type: 'planar' | 'spherical' | 'cylindrical', r0?: number } | { area: Profile } }} Definition
 */

// --- calls

/**
 * A terminal's drive by name: a held voltage V (its metal's electrons' level, V), a held current I
 * (A/m², into the device), a series resistance R (Ω·m²) behind its V. A terminal the call doesn't
 * name keeps the drive of the state it starts from. light multiplies the definition's: one number for
 * every source, or one each by name (1 is the definition, 0 is dark), held like a drive.
 * @typedef {{ V?: Record<string, number>, I?: Record<string, number>, R?: Record<string, number>, light?: number | Record<string, number> }} Controls
 */

/**
 * advance()'s controls: a V, an I or a light may also be a waveform, on the state's clock.
 * @typedef {{ V?: Record<string, number | Waveform>, I?: Record<string, number | Waveform>, R?: Record<string, number>,
 *   light?: number | Waveform | Record<string, number | Waveform> }} AdvanceControls
 */

/**
 * A device's state: a plain value, structured-cloneable, safe to keep or post to a Worker, and
 * opaque past these fields. status: 'steady' (a solve's or a branch's point), 'stepped' (an
 * advance's), 'carried' (a carry's, not yet solved) or 'initial'. time is its clock (s; 0 for a
 * steady state none of whose starts had one). controls is the drive it holds (light
 * each source's multiple, left out where every one is 1). A state of one device is
 * another's only through carry().
 * @typedef {{ modelKey: string, status: 'steady' | 'stepped' | 'carried' | 'initial', time?: number, controls: Controls & { light?: Record<string, number> },
 *   errorBound?: number, u: Float64Array, uLo: Float64Array, [internal: string]: unknown }} State
 */

/**
 * Where a call starts: a result with a state (a solve's, an advance's, a branch's end, a carry's)
 * or a state. Left out: cold, the definition's own start. Present but undefined or null throws.
 * @typedef {State | SolveResult | AdvanceResult | BranchResult | CarryResult} From
 */

/**
 * Solver internals by name (each verb's own, refused by name when unknown: the CallError lists them).
 * @typedef {Record<string, unknown>} Numerics
 */

/**
 * @typedef {Controls & { from?: From, newtonOnly?: boolean, budgetMs?: number, numerics?: Numerics }} SolveOptions
 */

/**
 * A probe read at each recorded time (trace.probes[j][k]): a species' c (the default), μ̄ ('mu') or V
 * at x (m; on a face, region names its side, else the left one is read), φ at x, or a face's flux of a species or a gate's fraction.
 * @typedef {{ x: number, species: string, quantity?: 'c' | 'mu' | 'V', region?: string } | { x: number, quantity: 'phi', region?: string }
 *   | { interface: string, flux: string } | { interface: string, gate: string }} Probe
 */

/**
 * advance()'s until, by terminal: a level (V, or A/m² into the device) its V or current is to reach, from whichever
 * side it starts; or a limit, met at once where it is already past it. The first to happen stops the run.
 * @typedef {number | { below: number } | { above: number }} Level
 * @typedef {{ V?: Record<string, Level>, current?: Record<string, Level> }} Until
 */

/**
 * advance() takes by (a duration, s) or to (a time on the state's clock, s), one of them. record
 * gives a trace at every Δt or at the listed times, with probes: times records those in the call's span
 * (after its start, to its end; one within the clock's rounding of the end is the end) and skips the
 * rest, so a page passes its whole grid every frame. A positive duration by that
 * cannot advance the clock or is rounded by more than 0.1% of itself is refused (a pulse's length;
 * retime(state, 0) moves a state near zero, where a short duration is represented). rtol is the
 * integration accuracy at the reported time (1e-3): each current within rtol of itself, each stored
 * amount within rtol of itself (+
 * numerics.concentrationAtol's floor, where set), each potential within (rtol + atol) RT (past 40 RT of
 * motion since the promise began, rtol/40 of its largest excursion, which stays until a solve), within
 * 3× (a current or a floating V over it refuses, or, its error from earlier calls or small beside the largest current the run
 * has reported there, warns, advance.accuracy; the state over it warns, advance.state-error).
 * numerics.concentrationAtol (none by default: every amount relative to itself) is a floor in mol/m³, or a
 * map of them by bulk species name, times each bulk box: an amount under floor/rtol is held to the floor, on
 * its amount and on its level alike, so its level (its μ̄) only to about the floor over the amount; set it
 * where a trace stands in for zero. It doesn't reach a surface store (mol/m²), and a species a map leaves out
 * is judged as with no floor given. maxStep, step (a fixed step), method ('bdf2' or 'be'); promise: false is a
 * demo's per-step control, with no error estimate, each record time inside a step read from its
 * interpolant. until stops the run when a terminal's V or current gets to a level, by by or to at the latest.
 * @typedef {AdvanceControls & { from?: From, by?: number, to?: number, until?: Until,
 *   record?: { every: number, probes?: Probe[] } | { times: number[], probes?: Probe[] },
 *   rtol?: number, maxStep?: number, method?: 'bdf2' | 'be', step?: number, budgetMs?: number, promise?: boolean, numerics?: Numerics }} AdvanceOptions
 */

/**
 * impedance() about a steady state: one of f (Hz), omega (rad/s) or rates (Laplace s, 1/s), a
 * number or a list; terminal 'right' by default; profiles true for each point's response inside
 * the device (points[k].profile).
 * @typedef {{ from: From, terminal?: string, f?: number | ArrayLike<number>, omega?: number | ArrayLike<number>,
 *   rates?: number | ArrayLike<number | { re: number, im: number }>, profiles?: boolean, numerics?: Numerics }} ImpedanceOptions
 */

/**
 * stability() about a steady state: modes, the eigenvalues to resolve; shifts, where to look; contour
 * true for a second, independent count of the growing modes (its budget numerics.contourBudget).
 * @typedef {{ from: From, modes?: number, shifts?: { re: number, im: number }[], contour?: boolean, numerics?: Numerics }} StabilityOptions
 */

/**
 * branch() from a steady state along one terminal's drive to `to` (V, or A/m² for a held current);
 * stability false: no marks and no Hopf points (a curve at a fraction of the cost), true by default.
 * @typedef {{ from: From, terminal?: string, to: number, stability?: boolean, budgetMs?: number, numerics?: Numerics }} BranchOptions
 */

// --- results

/**
 * What every result carries. ok false: reason says why, in a sentence or two a page can show; code is
 * its kind, a stable name to act on ('limit.depleted', 'solve.not-found', …: docs/internals.md); fix is what the page's author can change; detail is
 * the solver's own account, whole (reason, fix and detail are prose, and may be reworded; code is stable). Each readout it lacks (and its state) throws a ResultError naming the
 * reason when read. diagnostics are the solver's own numbers by name
 * (each verb's; the ones named here are stable). species: the device's, { name, z } in the definition's
 * order (1.x's r.species). 1.x's readouts (r.current, r.converged,
 * r.terminalVoltage, r.contacts, …) throw their 2.0 rename.
 * @template {string} K
 * @typedef {{ kind: K, ok: boolean, reason?: string, code?: string, fix?: string, detail?: string, warnings: Warning[], diagnostics: Diagnostics, species: { name: string, z: number }[] }} Envelope
 */

/**
 * The solver's numbers: the work the call did, its Newton iterations and factorizations summed over
 * every run (a solve's warm attempt, cold retries, drive ramp, light or charge homotopy stages, a voltage march's steps and
 * refinement, runs counting them; an advance's over its steps), advance's accepted and rejected steps,
 * a budget's account; the rest by name, unknown here.
 * @typedef {{ iterations?: number, accepted?: number, rejected?: number, factorizations?: number, runs?: number,
 *   budget?: { budgetMs: number, elapsed: number, stopped?: boolean, spent?: boolean, [detail: string]: unknown },
 *   promise?: string, [detail: string]: unknown }} Diagnostics
 */

/**
 * A terminal's readout: V (V), current (into the device, A/m² planar), the charge its plate stores
 * (C/m²), supply (each species it passes into the device, mol/(m²·s)), links (a contact's: each
 * species' link type). A stepped or carried state adds its current's parts.
 * @typedef {{ V: number, current: number, charge: number, supply: Record<string, number>, links?: Record<string, string>,
 *   conduction?: number, displacement?: number, currentError?: number, currentResolution?: number,
 *   ledger?: { current: number, conduction: number, displacement: number, resolution: number } }} TerminalReadout
 */

/**
 * An analytic diffuse layer at a face: its drop psi (V, its plane's φ less its edge node's), its own
 * charge (C/m²), each ion's excess (mol/m²) and concentration at its plane (mol/m³).
 * @typedef {{ psi: number, charge: number, excess: Record<string, number>, plane: Record<string, number> }} DiffuseLayerReadout
 */

/**
 * A face reaction's rate (mol/(m²·s) of the face) and its total through the cross-section.
 * @typedef {{ face: number, name: string, reaction: number, equation: string | null, rate: number, total: number }} FaceRateReadout
 */

/**
 * A face's readouts, by its key 'A|B'. flux: each linked species' flux left to right (mol/(m²·s));
 * displacement (C/m², null where none passes); gates (each one's fraction); planes (each plane's φ,
 * V); adsorbates (by plane, by species: θ and μ); rates; made (what its reactions make on each side,
 * mol/(m²·s)); oneWay (a permeability's one-way fluxes, [toward +x, toward −x]); diffuse (each side's
 * analytic layer); links; sheetCharge (C/m², its planes' fixed charge; not at a metal's face); on a
 * conductor face with a surface, theta (by species) and bare. V (the
 * voltage across a membrane, V) and dipole (V) throw a ResultError saying why where the face has
 * none (between two materials V is a Galvani difference; a metal's face has no dipole).
 * @typedef {{ flux: Record<string, number>, displacement: number | null, gates: Record<string, number>, planes: Record<string, number>,
 *   adsorbates: Record<string, Record<string, { theta: number, mu: number }>>, rates: FaceRateReadout[],
 *   made: { left: Record<string, number>, right: Record<string, number>, surface?: Record<string, number> },
 *   oneWay: Record<string, [number, number]>, diffuse: { left?: DiffuseLayerReadout, right?: DiffuseLayerReadout },
 *   links: Record<string, string>, sheetCharge?: number, theta?: Record<string, number>, bare?: number, V: number, dipole: number }} InterfaceReadout
 */

/**
 * A port's readouts, by its name (its V, current and stored charge are r.terminals[name]): its
 * window's nodes x (m), nodeCurrent, the current into the device at each (A/m²), shunt, and with a
 * capacitance beta; with gates, Vm and each gate's fraction per node; with a surface, theta and bare
 * per node.
 * @typedef {{ name: string, x: number[], nodeCurrent: number[], shunt: number, beta?: number, Vm?: number[],
 *   gates?: Record<string, number[]>, theta?: Record<string, number[]>, bare?: number[] }} PortReadout
 */

/**
 * A bulk reaction's rate per node (mol/(m³·s)), its total through the cross-section and the regions
 * it runs in.
 * @typedef {{ path: string, equation: string | null, rate: number[], total: number, regions: string[] }} BulkReactionReadout
 */

/**
 * A conductor's face, an indicator: the metal's charge (C/m²), the electrolyte's edge cell and
 * Debye length (m), their ratio; diffuse where the layer is analytic; draw, each reaction's (by its index on the face and its equation) pull on
 * its participants at the plane.
 * @typedef {{ face: number, name: string, charge: number, edgeCell: number, debye: number, resolution: number, diffuse?: boolean,
 *   draw?: { reaction: number, equation: string | null, species: string, theta: number, drawn: boolean, shift: number }[] }} ElectrodeReadout
 */

/**
 * Each side of a conductor or capacitive face that screens on the grid: its edge cell against its
 * Debye length (m), an indicator.
 * @typedef {{ face: number, name: string, side: 'left' | 'right', edgeCell: number, debye: number, resolution: number }} ResolutionReadout
 */

/**
 * Each analytic diffuse layer: its Debye length and the bulk span it sits in (m), its reach.
 * @typedef {{ face: number, name: string, side: 'left' | 'right', debye: number, span: number, reach: number, curvature?: number }} LayerReadout
 */

/**
 * A strictly neutral region beside an analytic layer: the ε its layer has, its least conductivity
 * (S/m) and the frequency (rad/s) where the bulk displacement the model leaves out would set in.
 * @typedef {{ region: number, name: string, epsr: number, kappa: number, onset: number }} NeutralBulkReadout
 */

/**
 * A layer on the grid: its kind, extent and resolution, and its estimated error.
 * @typedef {{ kind: string, from: number, to: number, node: number, cell: number, debye: number, resolution: number, readAt: string, error: number }} GridLayerReadout
 */

/**
 * A region of one cation and one anion: per node, the salt's c, t⁰₊, conductivity (S/m) and
 * thermodynamic factor, on the molar scale, 1 + d ln f±/d ln c (under a Maxwell–Stefan volume closure with the
 * closure's pressure's share; Newman's tabulated molal factor, 1 + d ln γ±/d ln m, is φ_S times it).
 * @typedef {{ region: number, name: string, cation: string, anion: string, x: number[], c: number[], t0plus: number[],
 *   conductivity: number[], thermodynamicFactor: number[] }} ElectrolyteReadout
 */

/**
 * A Maxwell–Stefan region: its closure, its ends, per segment the volume-averaged velocity (m/s),
 * and its compression ε, one number (Σ v̄c = 1 + ε; for a gas 1 + ε = p/p₀; null where an end is open).
 * @typedef {{ region: number, name: string, closure: 'total' | 'volumes', ends: { left: 'open' | 'closed', right: 'open' | 'closed' },
 *   x: number[], velocity: number[], compression: number | null }} MixtureReadout
 */

/**
 * A state's readouts, read lazily on first use. Per node: x (m), phi (V; NaN where a material has no
 * φ: a strictly neutral one, a conductor, every material of a device that holds no charge anywhere), region (each node's region
 * index); per species and node: mu (μ̄, J/mol; NaN where absent), c (mol/m³), V (μ̄/(zF), V), Vstd
 * ((μ° + zFφ)/(zF), V), muStd (μ° + zFφ, J/mol); flux (each species' toward +x across each segment);
 * terminals, interfaces and ports by name; bulkReactions; light by source name, each { rate (per node,
 * mol/(m³·s): its events, NaN outside its materials), total (mol/(m²·s)), multiple (the light of the state, 1 the definition's), and of a beam where its photons went (total's unit): absorbed, by region, and transmitted, what passes its far end (to, or the device's) }; amounts, what the device
 * conserves at its drive, each { label (in the definition's words), amount (mol/m²), closed (false
 * where a held current moves it), [] where the drive conserves nothing (every stretch open to a terminal
 * held at a voltage), a solve's and an advance's alike at one drive }; the indicators (electrodes by face name 'A|B'); time (s).
 * @typedef {{ x: number[], phi: number[], mu: Record<string, number[]>, c: Record<string, number[]>, V: Record<string, number[]>,
 *   Vstd: Record<string, number[]>, muStd: Record<string, number[]>, flux: Record<string, number[]>, region: number[],
 *   terminals: Record<string, TerminalReadout>, interfaces: Record<string, InterfaceReadout>, ports: Record<string, PortReadout>,
 *   bulkReactions: BulkReactionReadout[], light: Record<string, { rate: number[], total: number, multiple: number, absorbed?: Record<string, number>, transmitted?: number }>,
 *   amounts: { label: string, amount: number, closed: boolean }[], electrodes: Record<string, ElectrodeReadout>, resolution: ResolutionReadout[],
 *   layers: LayerReadout[], neutralBulk: NeutralBulkReadout[], gridLayers: GridLayerReadout[], electrolytes: ElectrolyteReadout[],
 *   mixtures: MixtureReadout[], time: number }} Readouts
 */

/**
 * solve(): a steady state and its readouts. start says where it started ('cold' or 'from'); done is
 * true on an ok result and false where its budget was spent before it converged (ok false).
 * @typedef {Envelope<'solve'> & Readouts & { state: State, start: 'cold' | 'from', done?: boolean }} SolveResult
 */

/**
 * A jump's impulse at time (s): per terminal the charge it passed in that instant (C/m², into the
 * device), the sum of displacement (its plate's or end's displacement charge) and storage (what the
 * stores held through it took up: a held end's boxes, a conductor's face charge carried in by it).
 * @typedef {{ time: number, terminals: Record<string, { charge: number, displacement: number, storage: number }> }} Impulse
 */

/**
 * advance()'s trace, with record: at each time (t, s: landed on, or under promise: false inside a step
 * read from its interpolant), each terminal's V, current (into
 * the device) and passed (the charge passed since the call began, C/m²; currentError,
 * currentResolution and currentScale, the scale the promise judged it against, with the promise on);
 * light, each source's multiple, on a device that has one; total, each terminal's passed over the call; impulses
 * (a step's charge at a jump); probes[j][k], probe j at time k.
 * @typedef {{ t: number[], terminals: Record<string, { V: number[], current: number[], passed: number[], currentError?: number[], currentResolution?: number[], currentScale?: number[] }>,
 *   light?: Record<string, { multiple: number[] }>, total: Record<string, number>, impulses: Impulse[], probes?: number[][] }} AdvanceTrace
 */

/**
 * advance(): the state reached and its readouts. done is false where budgetMs stopped it short of
 * to (ok true). If the frame stopped after a rejected attempt, its next trial is carried by state
 * and can be resumed even if time stayed the same. trace throws a ResultError where record wasn't
 * given. impulses gives the charge passed by any drive jump in the call. stopped, where until was given: the
 * condition met, its terminal named under V or current, with its level (at), the time, and how well that is
 * known (timeError, s, under the promise); null where none was met.
 * @typedef {Envelope<'advance'> & Readouts & { state: State, start: 'cold' | 'from', done?: boolean, trace: AdvanceTrace,
 *   stopped?: { V?: string, current?: string, at: number, time: number, timeError?: number } | null,
 *   impulses?: Impulse[] }} AdvanceResult
 */

/**
 * Each frequency's own account: ok, and how its solve went; with profiles: true, its profile, the
 * response inside the device per volt of the excited terminal's δV (a ModeProfile's shape: the
 * excited terminal's V is 1, another held at a voltage 0), whether a voltage or a current drives it
 * (behind a series R, per volt of its source: its own V is 1 − R·Y); each terminal's charge where it has one.
 * @typedef {{ omega?: number, s?: { re: number, im: number }, ok: boolean, reason?: string, profile?: ModeProfile, [detail: string]: unknown }} ImpedancePoint
 */

/**
 * impedance(): at the excited terminal, Z (Ω·m²) and Y = 1/Z, each { re, im } over the
 * frequencies (Z.re[k]); currents, every terminal's current (into the device) per volt of the
 * excited one's, by name (S/m²: the transadmittance; currents[terminal] is Y); f (Hz) and omega
 * (rad/s); with rates given, rates, the Laplace rates s (1/s) split into re and im, and omega their
 * imaginary part.
 * @typedef {Envelope<'impedance'> & { terminal: string, f: number[], omega: Float64Array, rates?: { re: Float64Array, im: Float64Array },
 *   Z: { re: Float64Array, im: Float64Array }, Y: { re: Float64Array, im: Float64Array },
 *   currents: Record<string, { re: Float64Array, im: Float64Array }>, points: ImpedancePoint[] }} ImpedanceResult
 */

/** @typedef {{ re: number, im: number }} Complex */
/** @typedef {{ re: Float64Array, im: Float64Array }} ComplexArray */

/**
 * What a stability mode stores, by the readout that reads it: a face's gates (fraction), its
 * surface's θ, its adsorbates' θ (by plane), its analytic layers' excess (mol/m²); an electrode's
 * charge (C/m²); a port's gates and θ per node of its window; a terminal held at its current, its
 * charge (C/m²). Only what the device has.
 * @typedef {{ interfaces: Record<string, { gates?: Record<string, Complex>, theta?: Record<string, Complex>,
 *   adsorbates?: Record<string, Record<string, { theta: Complex }>>, diffuse?: Record<string, { excess: Record<string, Complex> }> }>,
 *   electrodes: Record<string, { charge: Complex }>, ports: Record<string, { gates?: Record<string, ComplexArray>, theta?: Record<string, ComplexArray> }> }} ModeStores
 */

/**
 * A stability mode's right vector in the result's readouts, each one's change per unit of the
 * mode's amplitude (normalised to its largest φ or level, 1 in V_T or RT): phi (V), mu (J/mol) and
 * c (mol/m³) per node, each terminal's V (0 where held at a voltage), and what it stores. An
 * impedance point's profile has the same shape, per volt of its excited terminal's δV.
 * @typedef {ModeStores & { phi: ComplexArray, mu: Record<string, ComplexArray>, c: Record<string, ComplexArray>,
 *   terminals: Record<string, { V: Complex, charge?: Complex }> }} ModeProfile
 */

/**
 * A stability mode's left vector: its amplitude per unit of each stored readout added (c per
 * mol/m³ at a node, the rest per its own unit), so a perturbation's amplitude is Σ left·δ over the
 * stored readouts, and Σ left·profile is 1 for its own mode and 0 for another. constrained: a dual
 * only on perturbations that hold the conserved amounts. A held box reads 0: nothing added there
 * reaches the mode.
 * @typedef {ModeStores & { c: Record<string, ComplexArray>, terminals: Record<string, { charge: Complex }>, constrained: boolean }} ModeLeft
 */

/**
 * A stability mode: its eigenvalue re + i·im (1/s), its error, its profile and its left (null where
 * not representable, warning 'stability.left').
 * @typedef {{ re: number, im: number, error: number, profile: ModeProfile, left: ModeLeft | null }} StabilityMode
 */

/**
 * stability(): its verdict, the modes it verified, and the window it searched (null where none). An
 * ok result has a reason too (with its code and detail) where its verdict is 'undecided' (each certificate tried and why it
 * failed) or where a certificate decided it while the mode list stayed unresolved.
 * @typedef {Envelope<'stability'> & { verdict: 'stable' | 'unstable' | 'undecided', modes: StabilityMode[],
 *   window: { complete: boolean, modesResolved: boolean, modeReason?: string, [detail: string]: unknown } | null }} StabilityResult
 */

/**
 * A branch's point: the terminal's V and I (and source, behind R), each terminal's V
 * and current, the tangent's dV/ds, dI/ds and dI/dV, its stability mark, how it was certified, and
 * its steady state.
 * @typedef {{ V: number, I: number, source?: number, terminals: Record<string, { V: number, current: number }>, dVds: number,
 *   dIds: Record<string, number>, dIdV: Record<string, number>,
 *   stability: { verdict: string, growing: number, modes: { re: number, im: number, error: number }[], [detail: string]: unknown } | null,
 *   growing: number | null, corrector: number, certified: string, state: State, [detail: string]: unknown }} BranchPoint
 */

/**
 * A branch's event: a fold, a Hopf point, a stability mismatch, its end; V and I the terminal's there
 * (the nearest it came to one it found and couldn't locate; NaN, both, where it came to none).
 * @typedef {{ kind: 'fold' | 'hopf' | 'mismatch' | 'end', V: number, I: number, [detail: string]: unknown }} BranchEvent
 */

/**
 * branch(): its points (each with its state), events, why it ended; state is its last point's (so
 * from: br continues where it ended); done false where budgetMs stopped it short of to.
 * @typedef {Envelope<'branch'> & { terminal: string, points: BranchPoint[], events: BranchEvent[], end: string | null,
 *   state: State, done?: boolean }} BranchResult
 */

/**
 * carry(): the state mapped onto this device (status 'carried': a start, not yet solved) and its
 * readouts; restarted (on an ok result) whether the time steps start afresh from it
 * (warning 'carry.restart').
 * @typedef {Envelope<'carry'> & Readouts & { state: State, restarted?: boolean, carried?: { [detail: string]: unknown } }} CarryResult
 */

/**
 * Any verb's result.
 * @typedef {SolveResult | AdvanceResult | ImpedanceResult | StabilityResult | BranchResult | CarryResult} Result
 */

export {};
