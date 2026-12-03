"""Metric parser: the reference implementation of the procedure of section 4,
specified in Appendix A.

The parser anchors at the first onset it hears, runs three stages ---
projection, resonance and recurrence --- and ends with one selection step,
shortest span. It is given onset times and nothing else: no cycle length, no
metrical template, no accent, no onset frequency. Recurrence recovers the cycle.

    from metricparser import from_intervals
    from_intervals([3, 3, 2])        # the tresillo: 8@1 + 4@2 span=8 nested at 0

Parameter
---------
window   how far ahead of the anchor a bipartition may reach, in the surface's
         base unit: the coarsest duration measuring all of its intervals,
         which canonical() derives before parsing begins. Default 32
         (section 4.6): the bound set by a base unit of at least ~100 ms and a
         metric span of at most ~5 s, within which London (2012: 75) computes
         a maximum of 30-32 elements for a cycle spanning three seconds.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence, Set
from math import ceil, gcd      # gcd of several arguments: Python 3.9 or later

__all__ = ["parse", "from_intervals", "canonical", "Meter"]

OBSERVATION: int = 160          # base units of surface read (section 4.6)


class Meter:
    """A set of levels over one stretch, anchored where that stretch begins.
    A level is a pair (cycle, pulse) with cycle * pulse = span; origin is the
    onset the metre is anchored at."""

    __slots__ = ("levels", "span", "origin")

    def __init__(self, levels: Sequence[tuple[int, int]], span: int, origin: int) -> None:
        self.levels: tuple[tuple[int, int], ...] = tuple(levels)
        self.span, self.origin = span, origin

    @property
    def depth(self) -> int:
        return len(self.levels)

    @property
    def nested(self) -> bool:
        """True when the pulses form a divisibility chain (MWFR 2 of Lerdahl &
        Jackendoff), False when the metre is cross-rhythmic."""
        p = sorted(g for _, g in self.levels)
        return all(b % a == 0 for a, b in zip(p, p[1:]))

    def __repr__(self) -> str:
        return "%s span=%d %s at %d" % (
            " + ".join("%d@%d" % (m, g) for m, g in self.levels),
            self.span, "nested" if self.nested else "cross-rhythmic", self.origin)

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Meter):
            return NotImplemented
        return (self.levels, self.span, self.origin) == (other.levels, other.span, other.origin)

    def __hash__(self) -> int:
        return hash((self.levels, self.span, self.origin))


def parse(onsets: Iterable[int], window: int = 32) -> Meter | None:
    """Return the metric analysis of an onset sequence --- the metre anchored
    at its first onset, at the shortest span that survives there --- or None
    when no metre survives. Onset times are whole numbers of the surface's
    base unit (Appendix A); from_intervals() supplies them in that form.
    """
    sorted_onsets = sorted(set(onsets))
    oset = set(sorted_onsets)
    anchor, end = sorted_onsets[0], sorted_onsets[-1]

    # Stages 1 and 2: projection and resonance (sections 4.2 and 4.3).
    candidates = []
    for k in range(2, len(sorted_onsets)):
        hi = sorted_onsets[k]
        span = hi - anchor
        if span > window:
            break
        levels: set[tuple[int, int]] = set()
        for mid in sorted_onsets[1:k]:
            t1, t2 = mid - anchor, hi - mid
            g = gcd(t1, t2)
            levels.add(((t1 + t2) // g, g))
        d = gcd(*(g for _, g in levels))
        levels.add((span // d, d))    # adds nothing if a level of pulse d is there
        candidates.append((levels, span))

    # Stage 3: recurrence (section 4.4).
    survivors = [(levels, span) for levels, span in candidates
                 if _recurs(oset, anchor, span, end)]

    # Selection: shortest span (section 4.5).
    if not survivors:
        return None
    levels, span = min(survivors, key=lambda c: c[1])
    return Meter(tuple(sorted(levels, reverse=True)), span, anchor)


def _recurs(oset: Set[int], anchor: int, span: int, end: int) -> bool:
    """Recurrence for one metre. From the anchor, the metre predicts that the
    next stretch of its span carries the onsets of the present one, each one
    span later, and no others; when that holds, it predicts again from there.
    A prediction is settled once the surface reaches the end of the next
    stretch. True when at least one prediction has settled and every settled
    prediction has held. A prediction that holds leaves the pattern unchanged,
    so each stretch is compared with the first."""
    first = _pattern(oset, anchor, span)
    x = anchor + span
    if x + span > end:
        return False                  # no prediction settled
    while x + span <= end:
        if _pattern(oset, x, span) != first:
            return False              # the first failure retires the metre
        x += span
    return True


def _pattern(oset: Set[int], lo: int, span: int) -> frozenset[int] | None:
    """The onsets strictly between lo and lo + span, measured from lo; None
    when the stretch is not delimited by onsets at both ends."""
    if lo not in oset or lo + span not in oset:
        return None
    return frozenset(p - lo for p in range(lo + 1, lo + span) if p in oset)


def canonical(intervals: Sequence[int]) -> list[int]:
    """Reduce an interval sequence to the surface it describes: divide out any
    common measure, then take the shortest period that generates the whole.

    Both steps remove grid, not rhythm. [4, 2, 4, 2, 4] and [2, 1, 2, 1, 2] are
    one surface written on grids of different resolution; [1, 1, 1, 1] and [1]
    are one surface written over cycles of different length.
    """
    d = gcd(*intervals)
    iv = [x // d for x in intervals]
    n = len(iv)
    for p in range(1, n + 1):         # p = n always matches, so this returns
        if n % p == 0 and iv[:p] * (n // p) == iv:
            return iv[:p]
    return iv                         # unreachable, satisfies type checkers


def from_intervals(intervals: Sequence[int], cycles: int | None = None, window: int = 32) -> Meter | None:
    """Parse a cyclic sequence of inter-onset intervals, e.g. [3, 3, 2].

    The sequence is reduced by canonical() first, so the window is measured in
    the surface's base unit. The last interval runs from the final onset to
    the first onset of the next repetition. The surface is read over `cycles`
    repetitions, closed by the first onset of the next; by default over 160
    base units rounded up to whole cycles, and never fewer than three
    (section 4.6).
    """
    iv = canonical(intervals)
    if cycles is None:
        cycles = max(3, ceil(OBSERVATION / sum(iv)))
    onsets, t = [], 0
    for _ in range(cycles):
        for x in iv:
            onsets.append(t)
            t += x
    onsets.append(t)
    return parse(onsets, window)


if __name__ == "__main__":
    import csv, pathlib, sys
    args = sys.argv[1:]
    if args:
        print(from_intervals([int(x) for x in args]))
    else:
        with pathlib.Path(__file__).with_name("corpus.csv").open(encoding="utf-8") as f:
            for name, raw in {r["surface"]: r["intervals"] for r in csv.DictReader(f)}.items():
                iv = canonical([int(x) for x in raw.split()])
                rot = len({from_intervals(iv[i:] + iv[:i]) for i in range(len(iv))})
                print(f"{name:<26} {raw:<26} rot={rot}  {from_intervals(iv)}")
