// Each potential's largest motion since a promise began, against each reference (advance.js's excursion
// weights: a row's weight is the least, over the references that count, of its largest motion against
// each). A row r's motion against reference t at a sample p is
//   moved(p, r, t) = |(u_r + uLo_r − from_r) − gauge_r·(termV(p, t) − refFrom[t])|,
// and most[r·nRef + t] the largest over the samples so far (a terminal whose V is an unknown isn't
// measured on its own row), nRef = nT + 1 (the ground last). most is the caller's array: it is what the
// state carries (state.carried.excursion.most), written out whole by columnsOut().
//
// The references are kept in classes. Those whose motion termV(p, t) − refFrom[t] was the same, to the
// bit, at every sample so far have the same column of most, so a class updates its first member's column
// (its rep) alone, and the others' are written out where the state carries them. A class splits where its
// members' motions part, the new class's rep given the class's column first. A terminal whose V is an
// unknown is a class of its own. Every max and min is the one the sweep over every reference takes, over
// equal values, so every number is the sweep's; the work is O(rows × classes) a sample, not O(rows ×
// terminals): myelin's 162 ports at 2,774 nodes, all held at 0 V, are one class (the sweep was 2.7 s of a
// 44 s settle: 2.0/speed-b). A carried column set is grouped once, by a hash of its bits and then whole.
//
// excursions({ n, nT, gauge, potRow, counts, slotOf, termV, potFrom, refFrom, potMostT, potMost, carried })
//   to(p): sample p's motions into most, and potMost[r] the least of row r's over the counted references;
//   prepare(b), mostWith(r, b): row r's least, over the counted references, of most with trial b's own
//     motion (b's motions read by prepare; mostWith prepares where b isn't the last prepared);
//   columnsOut(): most, every column written.
// excursionWork.moved counts the motions computed (a work counter: deterministic, never read to decide).
export const excursionWork = { moved: 0 };

export function excursions({ n, nT, gauge, potRow, counts, slotOf, termV, potFrom, refFrom, potMostT, potMost, carried }) {
  const nRef = nT + 1;
  const own = (t) => t < nT && slotOf(t) >= 0;
  const movedBy = (p, r, dV) => Math.abs((p.u[r] + p.uLo[r] - potFrom[r]) - gauge[r] * dV);
  const copyColumn = (from, to) => { for (let r = 0; r < n; r++) potMostT[r * nRef + to] = potMostT[r * nRef + from]; };
  let classes = [];
  {
    const sameColumn = (t, u) => { for (let r = 0; r < n; r++) if (!Object.is(potMostT[r * nRef + t], potMostT[r * nRef + u])) return false; return true; };
    const bits = new Uint32Array(potMostT.buffer, potMostT.byteOffset, 2 * potMostT.length), byHash = new Map();
    for (let t = 0; t < nRef; t++) {
      let hash = 0;
      if (carried) for (let r = 0; r < n; r++) { const k = 2 * (r * nRef + t); hash = (Math.imul(hash, 31) + bits[k]) | 0; hash = (Math.imul(hash, 31) + bits[k + 1]) | 0; }
      const bucket = byHash.get(hash) ?? [];
      const c = own(t) ? null : bucket.find((c) => sameColumn(c.rep, t));
      if (c) c.members.push(t);
      else {
        const fresh = { rep: t, members: [t] };
        classes.push(fresh);
        if (!own(t)) { bucket.push(fresh); byHash.set(hash, bucket); }
      }
    }
  }
  const dV = new Float64Array(nRef);
  const motions = (p) => { for (let t = 0; t < nRef; t++) dV[t] = termV(p, t) - refFrom[t]; };
  // (a class's members grouped by their motion at the sample motions last read)
  const groupsOf = (c) => {
    if (c.members.length === 1) return [c.members];
    const groups = [];
    for (const t of c.members) {
      const g = groups.find((g) => Object.is(dV[g[0]], dV[t]));
      if (g) g.push(t); else groups.push([t]);
    }
    return groups;
  };
  const counted = (members) => members.some((t) => counts[t]);
  let live = [];
  function to(p) {
    motions(p);
    const next = [];
    for (const c of classes) {
      for (const members of groupsOf(c)) {
        const rep = members.includes(c.rep) ? c.rep : members[0];
        if (rep !== c.rep) copyColumn(c.rep, rep);
        next.push({ rep, members });
      }
    }
    classes = next;
    live = classes.map((c) => ({ rep: c.rep, dV: dV[c.rep], counts: counted(c.members), slot: own(c.rep) ? slotOf(c.rep) : -1 }));
    let work = 0;
    for (let r = 0; r < n; r++) {
      if (!potRow[r]) continue;
      let least = Infinity;
      for (let q = 0; q < live.length; q++) {
        const c = live[q], k = r * nRef + c.rep;
        if (c.slot !== r) { potMostT[k] = Math.max(potMostT[k], movedBy(p, r, c.dV)); work++; }
        if (c.counts) least = Math.min(least, potMostT[k]);
      }
      potMost[r] = least;
    }
    excursionWork.moved += work;
  }
  // (with a trial b's own motion: a step's check. b's references grouped by b's motions, each group's
  // column its class's)
  let preparedFor = null, groups = [];
  function prepare(b) {
    motions(b);
    groups = [];
    for (const c of classes) for (const members of groupsOf(c)) if (counted(members)) groups.push({ rep: c.rep, dV: dV[members[0]] });
    preparedFor = b;
  }
  function mostWith(r, b) {
    if (b !== preparedFor) prepare(b);
    let least = Infinity;
    for (let q = 0; q < groups.length; q++) {
      const g = groups[q];
      least = Math.min(least, Math.max(potMostT[r * nRef + g.rep], movedBy(b, r, g.dV)));
    }
    excursionWork.moved += groups.length;
    return least;
  }
  function columnsOut() {
    for (const c of classes) for (const t of c.members) if (t !== c.rep) copyColumn(c.rep, t);
    return potMostT;
  }
  return { to, prepare, mostWith, columnsOut };
}
