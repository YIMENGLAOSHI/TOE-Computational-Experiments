"""A fixed-length ring of float64 rows: same numbers as a list of lists, 44% of the memory.

Why this exists
---------------
`LocalCausalDAG.step` keeps every sub-step snapshot of the state so the retarded coupling can read
`m` sub-steps back. As a Python list of lists each row costs ~1.4 MB at n=75,625 (75k boxed floats plus
the list), and the queue length grows with `m` - so memory is Theta(m * n) and the m=1024 rung that would
decide L hit the wall on a 3.9 GB box. Stored as `array('d')` a row is 8 bytes per element (~0.61 MB),
and the ring stops shifting the queue (`del hist[:k]`) on every sub-step.

The one condition that matters
------------------------------
**Bit-identity to the frozen path.** Every verdict in this repository rests on "bit-for-bit the same
numbers", so this class is not allowed to change any value:

  * `array('d')` holds IEEE-754 doubles, exactly what the Python floats already are - no rounding;
  * indexing a row returns a Python float, so `f * lag[u]` stays a Python-float multiply;
  * iteration yields rows oldest-to-newest and each row yields Python floats, so a builtin `sum(row)`
    sees exactly the sequence a list-of-lists would have given it. That matters because the model's
    `peak_inventory = max(sum(s) for s in hist)` is a published number, and CPython 3.12's `sum` is not
    naive left-to-right addition - it uses compensated summation, which disagrees with `numpy.sum` on
    values like [1e16, 1, 1, -1e16] (2.0 vs 0.0; pinned in tests/test_hist_ring.py). Feeding the same
    inputs to the same function in the same order is the only way to keep the number identical without
    re-deriving the arithmetic.

Nothing here is a physics decision; it is storage. `tests/test_hist_ring.py` also replays a short
trajectory through the ring and through a plain list and requires identical numbers, and the real gate
(`ci/check_hist_equivalence.py`) replays the committed m=128 and m=512 runs and requires zero drift.
"""

from __future__ import annotations

from array import array

__all__ = ["HistRing"]


class HistRing:
    """Ring buffer of fixed-width float rows, API-compatible with the list-of-lists it replaces.

    Supported: ``len``, ``append``, ``hist[i]`` (ints, negative ints, slices), ``del hist[:k]``,
    iteration in chronological order, ``.rows()`` for a copy, pickling. Rows come back as
    ``array('d')``, which indexes and iterates as Python floats.
    """

    __slots__ = ("width", "_cap", "_buf", "_head", "_len")

    def __init__(self, width: int, capacity: int | None = None, rows=None):
        if width <= 0:
            raise ValueError("width must be positive")
        self.width = int(width)
        self._cap = None
        self._buf: list = []
        self._head = 0
        self._len = 0
        self.set_capacity(capacity)
        for r in rows or ():
            self.append(r)

    @property
    def capacity(self) -> int | None:
        return self._cap

    # ------------------------------------------------------------------ construction
    @classmethod
    def from_rows(cls, rows, width: int, capacity: int | None = None) -> "HistRing":
        """Adopt an existing sequence of rows (a legacy pickle, or the list this class replaced)."""
        return cls(width, capacity, rows)

    def set_capacity(self, capacity: int | None) -> None:
        """Fix the number of rows kept. Older rows are dropped, newest kept; idempotent."""
        if capacity is not None and capacity <= 0:
            raise ValueError("capacity must be positive")
        if capacity == self._cap:
            return
        rows = list(self)                     # chronological, oldest first
        if capacity is not None and len(rows) > capacity:
            rows = rows[-capacity:]
        self._cap = capacity
        self._buf = [None] * (capacity if capacity is not None else len(rows))
        if capacity is None:
            self._buf = []
        self._head = 0
        self._len = 0
        for r in rows:
            self._append_raw(r)

    # --------------------------------------------------------------------- storage
    def _append_raw(self, row) -> None:
        if len(row) != self.width:
            raise ValueError(f"row width {len(row)} != {self.width}")
        if not isinstance(row, array) or row.typecode != "d":
            row = array("d", row)              # C-level copy of the exact same doubles
        if self._cap is None:
            self._buf.append(row)
            self._len += 1
        elif self._len < self._cap:
            self._buf[(self._head + self._len) % self._cap] = row
            self._len += 1
        else:                                   # full: overwrite the oldest, advance the head
            self._buf[self._head] = row
            self._head = (self._head + 1) % self._cap

    def append(self, row) -> None:
        self._append_raw(row)

    # ------------------------------------------------------------------ list protocol
    def __len__(self) -> int:
        return self._len

    def _phys(self, i: int) -> int:
        if i < 0:
            i += self._len
        if not 0 <= i < self._len:
            raise IndexError(f"hist index {i} out of range (len={self._len})")
        if self._cap is None:
            return i
        return (self._head + i) % self._cap

    def __getitem__(self, key):
        if isinstance(key, slice):
            return [self._buf[self._phys(i)] for i in range(*key.indices(self._len))]
        return self._buf[self._phys(key)]

    def __delitem__(self, key) -> None:
        """Drop rows from the front, mirroring the list's ``del hist[:k]``."""
        if not isinstance(key, slice):
            raise TypeError("only slice deletion is supported")
        start, stop, _ = key.indices(self._len)
        if start != 0:
            raise IndexError("only front deletion (hist[:k]) is supported")
        drop = max(0, stop)
        if drop == 0:
            return
        if self._cap is None:                  # unbounded: the buffer *is* the queue
            del self._buf[:drop]
        else:
            for i in range(drop):
                self._buf[self._phys(i)] = None
            self._head = (self._head + drop) % self._cap
        self._len -= drop

    def __iter__(self):
        for i in range(self._len):
            yield self._buf[self._phys(i)]

    def rows(self) -> list:
        return list(self)

    def tolist(self) -> list[list[float]]:
        return [list(r) for r in self]

    # --------------------------------------------------------------------- pickling
    def __getstate__(self):
        return (self.width, self._cap, list(self))

    def __setstate__(self, state) -> None:
        width, cap, rows = state
        self.width = width
        self._cap = None
        self._buf = []
        self._head = 0
        self._len = 0
        self.set_capacity(cap)
        for r in rows:
            self.append(r)

    def __repr__(self) -> str:                # keeps pickles/traces readable, never used to decide
        return f"HistRing(width={self.width}, capacity={self._cap}, len={self._len})"
