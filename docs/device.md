# Device reference: a map

The reference is five pages, each short enough to read whole:

- **[The definition](definition.md)**: its [keys](definition.md#top-level), [species](definition.md#species),
  [materials](definition.md#materials), [regions](definition.md#regions) ([graded](definition.md#graded-regions)),
  [bulk reactions](definition.md#bulk-reactions) and recombination, [light](definition.md#light),
  the [grid](definition.md#grid) and its warnings, the [geometry](definition.md#geometry).
- **[Faces between regions](faces.md)**: [interfaces](faces.md#interfaces) (alignment, double layers, electrode
  reactions and their kinetics), [species on a metal's surface](faces.md#a-faces-surface-a-tethered-couple-adsorbates),
  [membranes](faces.md#membranes), [voltage-gated channels](faces.md#voltage-gated-channels),
  [faces next to a conductor](faces.md#faces-next-to-a-conductor).
- **[Terminals](terminals.md)**: [drives and waveforms](terminals.md#terminals), [contacts](terminals.md#contacts),
  [internal ports](terminals.md#internal-ports): an [electrode](terminals.md#electrodes-spread-through-a-window) or a
  [capacitance](terminals.md#a-capacitance-through-a-window) spread through a window, an axon's
  [membrane](terminals.md#a-membrane-through-a-window-gated-channels).
- **[Running a device and reading its results](running.md)**: [the calls](running.md#using-a-device),
  [`solve`](running.md#solve), [`advance`](running.md#advance) and [`until`](running.md#stopping-when-something-happens),
  [`regrid`, `edit` and `carry`](running.md#regrid-edit-and-carry), [a result's fields](running.md#results).
- **[Impedance, stability and branches](impedance.md)**: [`impedance`](impedance.md#impedance),
  [`stability`](impedance.md#stability), [`branch`](impedance.md#branch).

A code on a page, `(grid.error)`, is in [codes](codes.md), with what to write.

The helpers are on three more: [the kit](kit.md) writes a definition's pieces, [checking](checking.md) judges a
definition and an answer, and [pages](pages.md) has charts, sliders and Workers.
Whole devices to start from are in [the templates](templates.md).
