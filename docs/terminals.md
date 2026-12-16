# Terminals: contacts, ports and their drives

How a device is wired: the contacts at its two ends, the ports attached along it (a gate, an injector, an
axon's membrane, an electrode spread through a film), and the voltage or current each is held at. Its
neighbours: [faces](faces.md) between regions, and [the calls](running.md) that take a drive.

## Terminals

The two contacts and every port are the device's terminals, named `left` (the contact at x = 0),
`right` and by each port's name (`dev.terminals` lists them; `left` and `right` are there even
where a contact is left out, a wall whose current is 0, and a drive there is refused, saying so). A
terminal's drive is a **control of
the call**, by terminal name:

```js nocheck
dev.solve({ from, V: { right: 0.4 } });                    // held at a voltage
dev.solve({ from, I: { right: -2 } });                     // driven by a current into the device, A/m² (I: 0 is open circuit)
dev.solve({ from, V: { wire: 0 }, R: { wire: 1e-3 } });    // a source V behind a series resistance R (Ω·m², or Ω with a geometry)
```

- **`V`**: the terminal's voltage, the shift of its outside phase's ladder, as the voltage of
  its `terminal` species (a metal's electrons; a bath's reference's reading). It is in volts on
  one scale for every terminal, so `right.V − left.V` is what a voltmeter between the two wires
  reads.
- **`I`**: the current into the device through this terminal (conduction plus displacement);
  the voltage floats and is solved for.
- **`V` and `R`**: a source behind a resistance, $`I = (V - V_{\mathrm{terminal}})/R`$. A call's `R: { name: 0 }`
  takes a state's resistance away, the terminal held at `V` itself, and a definition's
  `R: 0` is none. An `R` alone
  changes the load and keeps the source.

A terminal the call doesn't name keeps the drive of the state it starts from; cold, the
definition's (a contact's or a port's own `V`, `I` or `R`, else `V: 0`). Naming `I` on a terminal
held at `V` (or the reverse) switches its kind for that call, the state carried exactly. A
result's `state.controls` is the drive it holds, as a call writes it: `{ V: { left: 0, right: 0.2 }, R: { right: 1e-3 } }`. [Light](definition.md#light) is a control beside these, held the same
way.

Every current is **into the device**: a diode with its p side on the right is forward biased at
`right.V > left.V`, and its current into the right terminal is positive. In steady state the
terminal currents sum to zero.

At least one terminal must be held at a voltage, or the device's overall level floats (refused,
naming what floats). A terminal nothing passes (a sealed end, a port of neutral
species) takes no drive. Where only one terminal passes anything, its current is zero at any
drive by charge conservation and its V only moves every level together: it holds `V: 0`. A
contact can be driven by a current only if something passes it (a linked species, or a plate's
displacement), and a terminal that only stores (a gate, a host filling) has no steady state at a
current: `solve()` says so, and `advance()` follows it.

**Waveforms.** In `advance()`, a `V` or an `I` may be piecewise linear in time:
`{ t: [0, 1, 2], values: [0, 0.5, 0], repeat: true }` (s and V, or s and A/m²), constant beyond the
points, or periodic with period $`t_{\mathrm{last}} - t_0`$ when `repeat` is set: a triangle wave is a
cyclic voltammogram. The kit writes them: `pulse`, `square`, `ramp`, `triangle`. A **step** is two
points at one time, `{ t: [0, 1e-3, 1e-3], values: [0, 0, 0.5] }`; write a jump as a step rather
than as a very fast ramp, which the time-step control has to resolve. `advance()` lands on every
breakpoint. A waveform is never part of a definition, and `solve()` holds numbers.

A waveform's `t` is on the **state's clock**: a result's `time` (s), which `advance()` moves and
`solve()` doesn't. So a second `advance()` handed the same `pulse` finds it in the past; the kit's
`shift(wave, r)` starts a waveform at a result's time. After a waveform, the state holds its last
value.

## Contacts

A contact is an interface whose far side is an **outside phase with known levels**: think of it as
one more region whose node is fully known. The outside phase's levels form a rigid ladder,
$`V_i = V + \mathtt{offset}_i`$ for charged species ($`\bar\mu`$ given directly for neutral ones). The
offsets are the outside phase's own chemistry, and the external circuit slides the whole ladder by
the terminal voltage V: held, or floating under a current (see [terminals](#terminals)). The laws
joining it to the device are the same as at internal interfaces.

```js nocheck
contacts: {
  left: {
    V: 0, // the terminal's drive where a call names none: V, or I, or V behind R
    terminal: 'e-', // the species whose voltage V is
    species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 }, 'Cl-': 'blocked' },
    phi: 'bulk', // 'bulk' | 'uncharged' | { type: 'pinned', zeroCharge }; or capacitance: { C, zeroCharge }
  },
  right: { bath: { c: { 'Na+': 10, 'Cl-': 10 }, reference: 'Cl-' }, V: 0 },
}
```

The kit writes the two common ones: `ohmic({ carriers, V })` (each carrier held in equilibrium
with a metal, `'bulk'`) and `bath(c, { reference, V })`. A contact left out, or one with no
species and no plate, is a sealed end: nothing passes it, and it takes no drive.

**Species laws** (default `'blocked'`):
- `'equilibrium'`: the species is in equilibrium with the outside phase, so it's held at
  $`V_i = V + \mathtt{offset}`$ (charged) or $`\bar\mu = \mathtt{mu}`$ (neutral, J/mol).
  - The offset defaults to 0 only for the terminal species. Any other species needs one,
    because it's a property of the outside phase: the chemical potential, per charge, of the
    neutral combination the species forms with the terminal species there.
  - For an ion at a reversible electrode,
    $`\mathrm{M}^{n+} + n\,\mathrm{e}^- \rightleftharpoons \mathrm{M(s)}`$ gives
    $`\mathtt{offset} = \mu_{\mathrm{M}}/(nF)`$, the metal's own chemical potential per charge, which
    is 0 on the usual table convention. ($`E^\circ`$ isn't the offset: it's already carried by the
    ion's $`\mu^\circ`$ in the solution.)
  - At a metal, holes and electrons share the metal's voltage: `offset: 0`.
- `{ type: 'conductance', G, offset }` (charged species): ohmic exchange with the outside level
  at $`V + \mathtt{offset}`$, $`J = G \cdot (V_{\mathrm{out}} - V_i)`$, G in S/m².
- `{ type: 'exchange', k, mu }` (neutral species):
  $`N_{\mathrm{in}} = k \cdot (\mu_{\mathrm{out}} - \mu)/RT`$, k in mol/(m²·s).
- `{ type: 'velocity', v, offset }` (or `mu`, for a neutral species): a surface velocity,
  $`N_{\mathrm{in}} = v\,c\,(e^{(\bar\mu_{\mathrm{out}} - \bar\mu)/RT} - 1)`$ with v in m/s: for dilute
  species that's $`v\,(c_{\mathrm{eq}} - c)`$, $`c_{\mathrm{eq}}`$ the end node's concentration in
  equilibrium with the outside level. It lies between `'blocked'` (v → 0) and `'equilibrium'`
  (v → ∞): a contact's surface recombination velocity, or thermionic emission over a Schottky
  barrier (below).
- `'blocked'`: no flux. A carrier both contacts block, as holes in an undoped film between two contacts of electrons alone, comes
  only from the pairs made inside: give the region a `c0` near its dark densities (e⁻ and h⁺ at n_i), where the cold start begins.

At a conductor's contact the carrier is held in equilibrium, and a contact resistance is a series
resistance behind the terminal, the drive's `R` (a conductance link there is refused, saying so).

A contact holding several species in equilibrium fixes the composition at its end: with Ag⁺ and
e⁻ both held in a silver halide, its electron and hole densities follow from their levels and
neutrality, not from `c0`. Read them from the result.

**`bath`** (instead of `species` and `terminal`): the outside phase is a composition `c` read by
a `reference`. The chemical potential of each species in the bath is
$`\mu_i = \mu_i^\circ + RT\ln(c_i/c_{\mathrm{ref},i}) + RT\,\mathrm{ex}_i(c)`$.
The [statistics model](statistics.md) supplies the dimensionless excess $`\mathrm{ex}_i(c)`$ at the
bath's composition, for example $`\ln\gamma_i`$ for Debye–Hückel or
$`-\ln(1-\sum_j c_j/c_{\max})`$ on a shared lattice. Ideal species have zero excess. The model
uses the material's standard levels and reference concentrations, with the excess measured
relative to the ideal law at the same concentration. The composition must fit the model, leaving
vacant sites on a lattice and lying on Debye–Hückel's dilute branch. The contact holds each linked species'
electrochemical potential in equilibrium with the bath, and the terminal's V is what the reference
reads:

- **a species of `c`** (`'Cl-'`): an electrode reversible to that ion; V is the ion's own level.
- **a kit electrode** (`AgAgCl`, `RHE`): a real reference electrode's wire, dipped in the bath itself: a
  constant from its ion's level there ($`-\mu^\circ_{\mathrm{AgCl}}/F`$ below Cl⁻'s for Ag/AgCl, evaluated
  at the device's T from 0 to 50 °C, with 1.138 V at 25 °C). So `AgAgCl` moves with the bath's chloride
  (0.340 V against SHE in 10 mM; the saturated-KCl electrode of a data sheet, 0.197 V, has its own
  solution), and a hydrogen electrode with its pH. `SHE` dipped so is an RHE, and warns off 1 M H⁺,
  `definition.she`, with the `offset` that makes it read SHE. Between two alike
  the constant cancels; against a metal electrode it is what makes V the cell's voltage.
- **`'phi'`**: V is the bath's own $`\phi`$, an ideal salt bridge (no junction potential), the
  convention by which membrane potentials are $`\phi`$ differences. Allowed only where it is
  exact: every bath of the device read so, in one material with ideal statistics.

There is no default reference. The composition is neutral (with the end region's fixed charge),
and it accounts for every species that moves in the end material: each is in `c` (a trace,
`1e-6` or so, for one the bath holds none of: a reservoir holds it at ~0, it doesn't wall it in)
or named in `sealed`, held back by the bath. A bath's φ law is `'bulk'`; a bath that seals a
charged species beside a material of $`\varepsilon > 0`$ takes `phi: 'uncharged'` instead (the
refusal names the choices). `material` names the bath's own material where it is another than
the end's (a solution against an ion exchanger or a gel): its composition is then neutral by
itself, and the end node takes its levels through a Donnan step. The excess is evaluated in the
bath's own material in that case, using its whole listed composition, including species absent
from the end. Otherwise it is evaluated in the end material with its grade at the contact.
A species omitted from `c` contributes zero to the bath's occupancy or ionic strength.

A closed beaker has no bath, and is refused until something measures its φ: give one end an ion it
holds, `ohmic({ carriers: ['Na+'], V: 0 })`, which alone passes no current.

**`phi`**, required whenever any species connects at the contact (but in a device that holds no
charge anywhere: its species all neutral, no fixed charge, and no φ law but `'uncharged'` written at
a contact or face. Its φ then decouples whatever its ε, Laplace's equation with zero field at both
ends setting it only to a constant nothing reads: it isn't solved for, and `r.phi` reads `NaN`, as in
a strictly neutral material of neutral species):
- `'bulk'`: the end node is plain bulk, locally neutral, with no double layer at the contact
  (ohmic contacts, baths). The outside takes whatever surface charge that needs. Beside a
  material of $`\varepsilon > 0`$ this holds the end neutral in place of its Gauss law, which is
  passive only while every charged species there is held in equilibrium, so it is refused where
  one is blocked or passed at a rate (one carrier of `ohmic({ carriers })`, a surface velocity,
  an electrode's spectator ion): the refusal names the plate to give instead.
- `'uncharged'`: no displacement passes the contact ($`D = 0`$): zero field there, the material
  continuing past it.
- `{ type: 'pinned', zeroCharge }`: a metal plate on the end, $`\phi_{\mathrm{edge}} = V - \mathtt{zeroCharge}`$.
  This is what a "fixed $`\phi`$" boundary honestly means. `zeroCharge` is a number, $`V - \phi`$
  at the end where the plate holds no charge, or `'neutral'`: the alignment at which this end is
  neutral at equilibrium, computed once at compile (what `'bulk'` is with every species held; the
  plate then holds the field's charge in transients and under a rate link's current). For
  example, a Schottky barrier $`\phi_B`$ on n-type material with $`\mu^\circ_{\mathrm{e}^-} = 0`$ is
  `zeroCharge: φ_B`. On p-type silicon a barrier $`\phi_B`$ for holes is `zeroCharge: E_g − φ_B`: either way it is
  $`E_c - E_F`$ at the metal (eV), because the library's h⁺ has the gap for its $`\mu^\circ`$. With a carrier linked in equilibrium, a pinned contact sets that carrier's
  density at the edge,
  $`c_{\mathrm{edge}} = c_{\mathrm{ref}} \exp\big((z F\,\mathtt{zeroCharge} - \mu^\circ)/RT\big)`$, so a contact
  that injects holes at $`N_v`$ (their `cRef`, $`\mu^\circ = 0`$) is `zeroCharge: 0`, and a 0.5 eV
  barrier for them is `zeroCharge: -0.5`. A plate that comes out holding more
  carriers than a solid has atoms, its sign turned over or the other band's edge meant, says so (`definition.barrier`). This is the contact for a layer of one carrier with
  nothing to neutralise it (a hole-only organic diode), where local neutrality can't hold.
- `capacitance: { C, zeroCharge }` (in place of `phi`): a gate or Stern layer to a conductor at
  the terminal voltage V. The displacement into the device is
  $`C \cdot ((V - \mathtt{zeroCharge}) - \phi_{\mathrm{edge}})`$, so `zeroCharge` is the value of
  $`V - \phi_{\mathrm{edge}}`$ at which the plate carries no charge: the potential of zero charge
  of an electrode, or for a gate the flat-band voltage less the semiconductor's bulk $`\phi`$
  ($`V_{\mathrm{FB}} = \mathtt{zeroCharge} + \phi_{\mathrm{bulk}}`$). So to start uncharged at
  V = 0, give `zeroCharge` = −φ_bulk, which the material's composition sets (`r.phi` far from
  the face, after a solve). The plate's charge is `r.terminals[name].charge`.

An ideally blocking electrode (inert: no reactions, nothing crossing) is a contact with no
terminal species and no links, `{ V, phi: { type: 'pinned', zeroCharge } }`: the solution's
diffuse layer, resolved on the grid, is its whole double layer, and a Stern layer in series is
`capacitance: { C, zeroCharge }` in place of the pinned law.

A Schottky contact is that pinned barrier with its carriers passing at their emission velocities:

```js
import { compile, units } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

const v = 2e4; // m/s: Bethe's thermionic-emission velocity, A*T²/(F N_c)
const dev = compile({
  T: 300,
  library: [semiconductor('Si')],
  regions: [{ name: 'n', material: 'Si', length: units.um(2), donors: units.perCm3(1e16) }],
  contacts: {
    left: {
      V: 0, terminal: 'e-',
      species: { 'e-': { type: 'velocity', v }, 'h+': { type: 'velocity', v, offset: 0 } },
      phi: { type: 'pinned', zeroCharge: 0.85 }, // a 0.85 eV barrier (μ°_e⁻ = 0 in the library's Si)
    },
    right: ohmic({ V: 0 }),
  },
  bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-7, tauP: 1e-7 } } }],
  grid: { hmin: units.nm(1), hmax: units.nm(40) },
});
const on = dev.solve({ from: dev.solve(), V: { left: 0.3 } }); // forward: the metal raised 0.3 V
console.log(on.terminals.left.current.toFixed(1), on.terminals.left.links['e-']); // => 50.8, velocity
```

With $`v = A^* T^2/(F N_c)`$ ($`N_c`$ in mol/m³, the data library's `cRef` for e⁻) the forward
current is thermionic emission's, $`J = A^* T^2 e^{-\phi_B/V_T}(e^{V/V_T} - 1)`$, lowered where the
drift–diffusion through the depletion region can't keep up (Crowell and Sze's combination): here
4% short of it. With `'equilibrium'` links instead (an infinite velocity) the barrier passes
whatever the semiconductor brings to it, which is the diffusion theory of the Schottky diode:
there, 23 times more current. Neither has image-force lowering or tunnelling.

Like every alignment, `zeroCharge` is a property of that interface. To estimate it from vacuum
levels, `vacuumZeroCharge(def, W, inside)` from `driftlet/kit` takes the work function W of the
conductor at the terminal voltage and the inside material's anchor and offset (see the
[alignment guide](alignment.md)).

Contacts carry no reactions. An electrode reaction belongs at the face of a conductor region,
with the contact behind it holding the conductor's electrons (see
[faces next to a conductor](faces.md#faces-next-to-a-conductor)).

## Internal ports

A port is an outside phase with known levels, like a contact's, attached to a window of nodes
inside one region instead of at an end: the 1D stand-in for whatever feeds, drains or charges the
region sideways. It's a [terminal](#terminals) like a contact (held at `V`, behind `R`, or driven
by `I`; a reference electrode is a port at `I: 0`), and in its window it does any of these, in
any combination:

| Field | What it adds | For |
|---|---|---|
| `species` | [levels held or exchanged](#levels-held-or-exchanged), per volume | source and drain grounding a channel, salt injected mid-solution, O₂ from the air |
| `reactions`, `area` | an [electrode spread through the window](#electrodes-spread-through-a-window) | a thin film on a metal, a crevice, a porous electrode |
| `surface` | [species on that electrode's sites](#an-electrodes-surface-adsorbates-and-passive-films) | adsorbates, a passive film |
| `capacitance`, `area` | [charge held across a capacitance](#a-capacitance-through-a-window) | a gate along a channel, a double layer |
| `gates` | [voltage-gated channels](#a-membrane-through-a-window-gated-channels) on its conductance links | an axon's membrane along it |

```js nocheck
ports: {
  tap: {                         // its name: letters, digits and - _ . +
    region: 'n',                 // the region's name
    window: [0.9e-6, 1.1e-6],    // [x0, x1] in device x, m (default: the whole region)
    V: 0,                        // its drive where a call names none: V, or I, or V behind R
    terminal: 'e-',              // the species whose level V is
    species: { 'e-': 'equilibrium' },
  },
}
```

The window holds exactly `x1 − x0` of exchange, electrode and capacitance however the grid
falls: each node whose box reaches into it takes the part of its box inside. A window of no width
is refused (at a point, the host is a face or a contact). A port that acts on no node at all is
refused too.

On a [conductor region](definition.md#materials), a port is a wire to the whole conductor: it takes no window,
only the conductor's carrier, and a conductance link's `G` is per area (S/m², a resistance
$`R \cdot A`$ to the port's voltage as $`G = 1/(R \cdot A)`$). That's how a floating electrode is tied
to ground through a resistor, or a floating conductor between two capacitive faces (a floating
gate, which otherwise keeps its charge through any steady solve) is charged: held at a voltage,
then left charged at `I: 0`.

### Levels held or exchanged

```js nocheck
species: {
  'e-': 'equilibrium',                                // μ̄ held at V_i = V + offset throughout the window
  'Na+': { type: 'conductance', G: 1e9, offset: 0.2 }, // source G (V_out − V_i)/(zF) per volume, G in S/m³
  O2: { type: 'exchange', k: 1e-3, mu: -2e3 },         // neutral: source k (μ_out − μ)/RT per volume, k in mol/(m³·s)
}
```

Links and offsets are those of contacts, per volume instead of per area: 0 by default only for
the terminal species, and an absolute `mu` for neutral species. A held (`'equilibrium'`) level
whose window reaches a device end where the contact holds the same species is refused: the two
levels would meet one cell apart, and the current between them would be the grid's, doubling as
the cells halve. The window defaults to the whole region, so give it a gap from that contact (its
drop then sits across the gap, and the current has its limit), or block the species there. A port
that exchanges only neutral species carries no current, so it takes no drive.

A port driven by a current floats to whatever voltage delivers it: with a conductance `G` per
volume over a window of width $`w`$, about $`I/(G w)`$ above the window's level for that species. So
`G` decides how the current is shared across the window, not how much enters. A small `G` spreads
it evenly, like a current source; a large one pins the window near the port's level, and the
current enters wherever the species is drawn away fastest. At `I: 0` the port still ties that
species' level together across its window (a large `G` shorts the window for it: the port's
`shunt` readout is what passes from node to node through it), so keep such windows narrow.

How near the edge the current enters depends on the transfer length $`\ell = \sqrt{\sigma/G}`$, with $`\sigma`$ the carrier's
conductivity in the film. For a neutral exchange near concentration $`c`$ it is $`\sqrt{Dc/k}`$ since the link reads the log of concentration.
The [grid](definition.md#grid) can only guess this length from the definition. Check a finer grid if the concentration changes much.

**A source and a drain** are two held windows on one film, with a gate's [capacitance](#a-capacitance-through-a-window) along it
for a transistor. The current flows in the gap between the pads, whatever its width beside the grid's cells
(there's [a node at each edge](definition.md#grid)). Two pads that touch or overlap are refused: one level has one value.

```js
import { compile, units, FARADAY, GAS_CONSTANT } from 'driftlet';

const T = 300, VT = (GAS_CONSTANT * T) / FARADAY, t = 10e-9, mu = 1e-2; // a film 10 nm thick, 10⁻² m²/(V·s)
const pad = (from, to, V) => ({ region: 'film', window: [units.um(from), units.um(to)], V, terminal: 'e-', species: { 'e-': 'equilibrium' } });
const transistor = compile({
  T,
  species: [{ name: 'e-', z: -1, cRef: 46 }],
  materials: { film: { epsr: 0, species: { 'e-': { D: mu * VT, mu0: 0 } } } },
  regions: [{ name: 'film', material: 'film', length: units.um(100) }],
  ports: {
    source: pad(10, 45, 0),
    drain: pad(55, 90, 0.5),
    gate: { region: 'film', V: 1, area: 1 / t, capacitance: { C: 1e-3, zeroCharge: 0.3 } }, // F/m²
  },
});
const on = transistor.solve();
console.log((on.terminals.drain.current * t).toFixed(3)); // => 0.283
```

That's in A per metre of the film's width, 0.4% over the charge-sheet formula's 0.282.

An exchange link's source is linear in $`\mu_{out} - \mu`$, so it grows without bound as the
species runs out ($`\ln c`$). A supply limited by diffusion through a film above the window, such
as O₂ reaching a thin layer of water from the air, is linear in $`c`$ instead: for that, a
[bulk reaction](definition.md#bulk-reactions) with the outside phase as a fixed participant.

A held level can also stand in for a supply. In a 1D MOS capacitor without a port, inversion
electrons arrive only by generation or by diffusion from the back contact. The steady state
still solves (to equilibrium), but they can't follow a signal faster than that supply: the
impedance gives the low-frequency C–V only below a knee set by the time the inversion charge
takes to refill, and the high-frequency curve above it. A port holding the electrons beside the
oxide, as source and drain would, supplies them at once, and the device shows the low-frequency
C–V at any frequency (a conductance link instead puts the knee where you choose).

### Electrodes spread through a window

A port can hold an electrode: a metal whose carrier sits at the port's level, reacting all
through the window rather than at one face. That's the floor under a thin film of electrolyte, the
walls of a crevice or a pit, or the matrix of a porous electrode, wherever the metal conducts well
enough to be one level. Give the port its `reactions` (Butler–Volmer or Marcus–Hush–Chidsey, as
at a face), the carrier as its `terminal` (a declared species; it need be in no material), and
the electrode's `area` per volume of the window, one number:

```js nocheck
species: [{ name: 'e-', z: -1 }, /* … */],
ports: {
  iron: {
    region: 'film', terminal: 'e-', V: -0.5,
    area: 1 / 100e-6,           // m²/m³: a film 100 µm thick on the metal
    reactions: [ // (illustrative rates)
      { equation: 'Fe2+ + 2 e- = Fe(s)', fixed: { 'Fe(s)': 0 }, k0: 5e-6, alpha: 0.5 },
      { equation: 'O2 + 2 H2O + 4 e- = 4 OH-', fixed: { H2O: -237.13e3 }, k0: 3e-9, alpha: 0.125 },
    ],
  },
}
```

Each node's rate per area is the face's law, with the region's species at that node and the
carrier at activity 1 and level $`V`$. Times the area per volume, it makes and consumes the
region's species there, and the electrons it takes or gives are the port's current. Held at a
voltage, the port is a potentiostat. At `I: 0` the reactions settle at the mixed potential, the
corrosion potential where anodic and cathodic currents cancel over the window, while each node
can be a net anode or a net cathode (`ports[name].nodeCurrent` reads which). An electrode that's
the device's only path for current passes none whatever its drive: it holds `V: 0`, which also
fixes the level the solution's φ is read against.

In 1D, a film on a metal is a slice along the metal: the film's thickness enters through `area`,
and through a bulk reaction for anything that reaches the film from above. Where the thickness
varies, give the device its [cross-section](definition.md#geometry) too, so that ions travelling along the film
squeeze through where it thins. The region must be strictly neutral ($`\varepsilon = 0`$), as in
porous-electrode theory: each spot's double layer is below the grid, so the reactions can't leave
the solution charged (give the port a [capacitance](#a-capacitance-through-a-window) for the
double layer's charge).

### An electrode's surface: adsorbates and passive films

An electrode port can carry species on its surface, sharing its sites: an adsorbed intermediate,
or a passive film taken as a coverage. Each has a coverage $`\theta`$ at every node of the window,
Langmuir statistics, $`\mu = \mu^\circ + RT\ln(\theta/\theta_0)`$ with $`\theta_0 = 1 - \sum\theta`$ the
bare fraction, and `capacity` $`\Gamma`$, mol of sites per m² of electrode. Reactions name them like
species, and their kinetics are Langmuir: in the Butler–Volmer prefactor each surface species
counts at its coverage $`\theta`$ (as a solution species does at $`c/c_{\mathrm{ref}}`$), and a reaction
that fills $`\Delta`$ sites going forward holds $`m = \max(\Delta, 0)`$ bare ones in its transition
state, so its forward rate goes as $`\theta_0^{\,m}`$ and its backward as $`\theta_0^{\,m-\Delta}`$.
Adsorption goes on at a rate ∝ $`\theta_0`$ and off ∝ $`\theta`$, an adsorbed couple converts at a
rate ∝ its coverage, and $`2\mathrm{H_{ads}} \to \mathrm{H_2}`$ goes as $`\theta_H^2`$ and back as
$`\theta_0^2`$. A chemical step like that one, Tafel's `'2 Hads = H2'` beside Volmer's
`'H+ + e- = Hads'`, passes no electron: give it `k0` and no `alpha`. A reaction with `bare: true`
runs only on bare metal, needing a bare site even where it fills none ($`m \ge 1`$): a metal
dissolving, blocked by a film. (So `bare` isn't symmetric under writing a reaction backwards.)
Equilibrium is exact throughout, from the affinity. A species' `theta0` is its starting coverage
(not the bare fraction). Surface species carry no charge, so an adsorbed redox couple balances
its electrons through the solution: `'Oads + e- = Rads + Cl-'`.

```js nocheck
ports: {
  iron: {
    region: 'film', terminal: 'e-', V: 0, area: 1 / 100e-6,
    surface: { 'Fe(OH)2': { mu0: -490e3, capacity: 2e-5, theta0: 1e-6 } }, // theta0: the start
    reactions: [ // (illustrative rates)
      { equation: 'Fe2+ + 2 e- = Fe(s)', fixed: { 'Fe(s)': 0 }, k0: 5e-6, alpha: 0.5, bare: true },  // dissolves where bare
      { equation: 'Fe(s) + 2 OH- = Fe(OH)2 + 2 e-', fixed: { 'Fe(s)': 0 }, k0: 1e-4, alpha: 0.5 }, // the film forms, on bare sites
      { equation: 'O2 + 2 H2O + 4 e- = 4 OH-', fixed: { H2O: -237.13e3 }, k0: 3e-9, alpha: 0.125 }, // on film or not
    ],
  },
}
```

A film forms where the potential and the pH favour it, through its own thermodynamics, and blocks
what needs bare metal: the dissolution current climbs with potential, peaks, and falls as the film
covers the metal, the active–passive curve. Each node's surface stores $`\Gamma\,d\theta/dt`$ per area
of electrode, so filling it passes a current, and what passes through a surface is conserved with
it. It's a monolayer picture: a real passive oxide is nanometres thick, grows, and breaks down
under chloride, none of which a coverage has.

Cautions:
- **A film's μ° is a fitted number.** A monolayer given a bulk hydroxide's ΔG°f passivates iron far
  into neutral water, so choose it to put the passivation where the metal's chemistry does.
- **Without a double layer, passivation can jump.** With no capacitance the potential follows the
  kinetics instantly, and when the last active patch covers over, the potential where no current
  flows can vanish from the active branch: a discontinuity, where a transient stops. Give the port
  a [capacitance](#a-capacitance-through-a-window) and it's a quick, continuous swing, as on a real
  electrode.

### A capacitance through a window

A port can hold charge across a capacitance spread through its window: per area of electrode,
$`\sigma = C\,(V - \mathtt{zeroCharge} - \phi)`$ on the port's side (C in F/m²), with `area` per volume
as for reactions, and the window holds the opposite. Each node's charge balance gains $`a\sigma`$:
Gauss's law averaged across the section, $`-\partial_x(\varepsilon\,\partial_x\phi) = \rho + a\sigma`$,
and at $`\varepsilon = 0`$ neutrality $`\rho + a\sigma = 0`$, the mobile species rearranging to supply
it (counter-ions in, co-ions out). The port passes the charging current, none in a steady state.
`zeroCharge` is in the frame a contact's is: $`V - \phi`$ at zero charge, with $`\phi`$ the device's
own, which a bath or contact sets; to have a port uncharged at its V, give `zeroCharge` = V − φ at
its window (`r.phi` after a solve). Capacitances on overlapping windows add (a channel's top and
bottom gates). A capacitance alone, driven by a current, only charges: `advance()` follows it,
and `solve()` returns `ok: false` (there's no steady state, as for a gate contact driven by one).
The port's charge is `r.terminals[name].charge`.

```js nocheck
// a thin-film transistor: the gate along a 10 nm channel through 1 mF/m² (35 nm of SiO₂)
gate: { region: 'channel', V: 1.5, area: 1 / 10e-9, capacitance: { C: 1e-3, zeroCharge: 0.3 } }
// a porous electrode's double layer, alongside its reactions
iron: { region: 'film', terminal: 'e-', V: 0, area: 1e4, capacitance: { C: 0.2, zeroCharge: -0.4 }, reactions: [/* … */] }
```

A volumetric capacitance $`C^*`$ (F/m³, an organic electrochemical transistor's) goes in per
area of a nominal electrode: `area: 1 / t, capacitance: { C: Cstar * t }` for a film t thick. The
gate charges the carriers through their own chemical capacitance too, in series, so $`dQ/dV_G`$
comes out below $`C^*`$.

That's the gradual-channel approximation of a field-effect transistor, exact for a thin film
with no body (a TFT, an organic or oxide transistor) while the channel is long against the gate
dielectric, and failing where it pinches off (where the 2D field takes over). It's also the
Bernards model of an organic electrochemical transistor, cable theory for an axon's membrane,
and a porous electrode's double layer. In a pore, which C to give depends on the pore's width
against the Debye length; `ports[name].beta` reads the ratio of the port's capacitance to the
ions' own, and past 1 (activated carbon, low salt) the model has left de Levie's transmission
line ([internals](internals.md#ports)).

### A membrane through a window: gated channels

A port with a capacitance can carry [gates](faces.md#voltage-gated-channels), as a face can: at each node of
its window, each gate is a fraction open with Hodgkin–Huxley kinetics in the voltage across the
port's capacitance there, $`V_m = \phi - (V - \mathtt{zeroCharge})`$, and its conductance links name
the gates that scale them (`G × m³h`). That's a membrane all along a region, between it and an
outside held by the port: an axon's, with x running along the axon. Per volume of axoplasm, a
cylinder of radius a has $`2/a`$ of membrane (`area`). Give the port the outside's composition as a
`bath: { c, reference }`: read by `reference: 'phi'`, its V is the outside's $`\phi`$ (held at 0,
with `zeroCharge: 0`), and each linked ion's level there follows from the composition,
$`(\mu^\circ + RT\ln(c_{out}/c_{\mathrm{ref}}))/(zF)`$ against it, as an `offset` would give it. A
conductance link's current is then $`G\,(V_{i,out} - V_i)`$, which is $`g\,a_m (E_i - V_m)`$:
Hodgkin and Huxley's linear channel, with $`E_i`$ the Nernst potential at the inside's
concentration there. The kit's `hodgkinHuxley({ T })` writes their gates and links per area of
membrane; a port's `G` is per volume, so `hodgkinHuxley({ T, area })` writes each times `area`:

```js
import { compile, FARADAY, GAS_CONSTANT } from 'driftlet';
import { aqueous, bath, hodgkinHuxley, pulse, shift } from 'driftlet/kit';

const T = 291.65, VT = (GAS_CONSTANT * T) / FARADAY; // 18.5 °C
const area = 2 / 238e-6; // a squid giant axon, radius 238 µm: m² of membrane per m³ of axoplasm
const hh = hodgkinHuxley({ T, area }); // per volume: each G times area
const water = aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0, T });
water.species.push({ name: 'A-', z: -1, cRef: 1000 }); // the axoplasm's impermeant anions
water.materials.water.species['A-'] = { D: 0, mu0: 0 };
const axoplasm = { 'Na+': 50, 'K+': 400, 'Cl-': 40, 'A-': 410 };
// the outside, as far as the channels go: Hodgkin and Huxley's reversal potentials
const E = { 'Na+': 0.05, 'K+': -0.077, 'Cl-': -0.054387 }, z = { 'Na+': 1, 'K+': 1, 'Cl-': -1 };
const sea = Object.fromEntries(Object.keys(E).map((s) => [s, axoplasm[s] * Math.exp((z[s] * E[s]) / VT)]));
const dev = compile({
  T,
  library: [water],
  regions: [{ name: 'axon', material: 'water', length: 0.02, c0: axoplasm }],
  ports: {
    membrane: {
      region: 'axon', V: 0, area,
      capacitance: { C: 0.01, zeroCharge: 0 },
      bath: { c: sea, reference: 'phi' },
      gates: hh.gates,
      species: hh.species,
    },
  },
  contacts: { left: bath(axoplasm, { reference: 'phi', V: -0.065 }) }, // an electrode in the axoplasm; the far end sealed
  grid: { hmin: 5e-4, hmax: 5e-4 },
});
const rest = dev.advance({ by: 0.02, promise: false }); // cold: from c0, the membrane settling to rest
const stim = shift(pulse({ start: 1e-4, width: 5e-4, amplitude: 20 }), rest); // A/m², 0.1 ms from now
const probes = [{ x: 0.005, quantity: 'phi' }, { x: 0.015, quantity: 'phi' }];
const run = dev.advance({ from: rest, by: 2e-3, I: { left: stim }, promise: false, record: { every: 1e-5, probes } });
const peakAt = (v) => run.trace.t[v.indexOf(Math.max(...v))];
const [near, far] = run.trace.probes;
console.log(`rest ${(1e3 * rest.ports.membrane.Vm.at(-1)).toFixed(1)} mV; the spike peaks at ${(1e3 * Math.max(...near)).toFixed(0)} mV and travels at ${(0.01 / (peakAt(far) - peakAt(near))).toFixed(0)} m/s`); // => -65.0 mV, 25 mV, 19 m/s
```

With the axoplasm strictly neutral and the outside held (no resistance outside), the ions'
drift along x and the membrane's charging are cable theory, without its being put in: the spike
propagates at Hodgkin and Huxley's speed (they computed 18.8 m/s by hand for this axon; the 19
here is read off probes 10 µs apart, on 0.5 mm cells, under `promise: false`). A myelinated axon
is one region with several ports, each with its `window`: the nodes' gated, the internodes' a small
capacitance (myelin) and nothing else ([an axon in parts](templates-physiology.md#one-axon-several-ports-a-stretch-with-its-sodium-channels-blocked)). Each result's
`ports[name]` reports the gates at each node of the window, `gates[name][j]`, and the voltage they
follow, `Vm[j]`.

What a transient starts from. A cold `advance()` starts at each region's `c0` with every plate
uncharged, so the membrane starts at $`V_m = 0`$ (but beside a contact that holds its φ), the
gates at their $`x_\infty(0)`$, and it repolarises through a whole transient: let it settle
before you measure, as above. A cold `solve()` is no substitute: an axon without pumps has no
resting steady state, and the steady state it finds is the run-down one, Na⁺ in and K⁺ out through
every link until each is level.

### What a result reports

A port is a terminal: its voltage, total current, stored charge and what it supplies are
`r.terminals[name]` (`{ V, current, charge, supply }`). `r.ports[name]` is what it does along its
window:

| Field | Contents |
|---|---|
| `x[j]` | the window's node j (m) |
| `nodeCurrent[j]` | what its links and reactions pass into the device at node j (A/m²; a plate's charging not included) |
| `shunt` | what passes from node to node through the port's outside phase, $`(\sum|I_j| - |\sum I_j|)/2`$: an electrode's corrosion current at open circuit, or a window shorted by a large `G` |
| `theta[name][j]`, `bare[j]` | with a surface: each species' coverage θ, and the bare fraction θ₀ |
| `beta` | with a capacitance: the port's capacitance against the ions' own, per volume |
| `gates[name][j]`, `Vm[j]` | with gates: each gate's fraction open, and the voltage across the capacitance that they follow (V) |

The kit's `polarization(r, { port, x }, V)` gives each reaction's rate at a spot of the electrode
with its level moved, an Evans diagram ([kit](kit.md#polarization-curves-an-evans-diagram)).
