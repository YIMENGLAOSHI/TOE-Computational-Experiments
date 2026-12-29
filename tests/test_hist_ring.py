"""Guards for `toe_cx.hist_ring.HistRing` and its use inside `LocalCausalDAG.step`.

The ring only exists to make m=1024 affordable; the condition for keeping it is that **no number
changes**. Three layers of test, because each can pass while the next fails:

  1. the data structure alone (list parity, exact bytes, iteration order, pickling);
  2. a short trajectory through the model with the ring and with a plain-list shim, compared field by
     field - including `peak_inventory`, the one observable whose value depends on Python's
     left-to-right summation;
  3. a reverse control: a *leaky* ring (one row too few) must visibly move the times, so layer 2 is
     demonstrably able to fail rather than merely quiet.

The authoritative gate is still `ci/check_hist_equivalence.py`, which replays the committed m=128 and
m=512 runs (27 layers each) and requires zero drift. These tests are the cheap part of the same claim.
"""

import math
import pickle
import random
import struct
import sys
import unittest
from array import array
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from toe_cx import causal_model as CM                            # noqa: E402
from toe_cx.hist_ring import HistRing                           # noqa: E402


def _rows(ring):
    return [list(r) for r in ring]


class ListShim:
    """What the history was before this change: a list of lists with a manual trim."""

    __slots__ = ("width", "_capacity", "_rows")

    def __init__(self, width, capacity=None, rows=None):
        self.width = width
        self._capacity = capacity
        self._rows = [list(r) for r in (rows or ())]

    @classmethod
    def from_rows(cls, rows, width, capacity=None):
        return cls(width, capacity, rows)

    @property
    def capacity(self):
        return self._capacity

    def set_capacity(self, capacity):
        self._capacity = capacity
        if capacity is not None and len(self._rows) > capacity:
            del self._rows[:len(self._rows) - capacity]

    def append(self, row):
        self._rows.append(list(row))
        if self._capacity is not None and len(self._rows) > self._capacity:
            del self._rows[:len(self._rows) - self._capacity]

    def __len__(self):
        return len(self._rows)

    def __getitem__(self, key):
        return self._rows[key]

    def __iter__(self):
        return iter(self._rows)


class TestListParity(unittest.TestCase):
    """Same API, same answers as the list of lists it replaces."""

    def test_append_len_index_and_trim_match_a_list(self):
        rng = random.Random(20261229)
        ring, ref = HistRing(5, 7), []
        for _ in range(40):
            row = [rng.uniform(-1, 1) for _ in range(5)]
            ring.append(row)
            ref.append(row)
            if len(ref) > 7:
                del ref[:len(ref) - 7]
            self.assertEqual(len(ring), len(ref))
            self.assertEqual(_rows(ring), ref)
            self.assertEqual(list(ring[-1]), ref[-1])
            if len(ref) > 1:
                self.assertEqual(list(ring[-2]), ref[-2])

    def test_indexing_matches_list_for_slices_and_negative_indices(self):
        ref = [[float(i), float(i) + 0.25] for i in range(6)]
        ring = HistRing(2, 6, ref)
        for i in range(-6, 6):
            self.assertEqual(list(ring[i]), ref[i])
        self.assertEqual([list(r) for r in ring[1:4]], ref[1:4])
        self.assertEqual([list(r) for r in ring[-2:]], ref[-2:])
        with self.assertRaises(IndexError):
            ring[6]

    def test_front_deletion_matches_del_slice(self):
        ref = [[float(i)] for i in range(5)]
        ring = HistRing(1, 5, ref)
        del ring[:2]
        del ref[:2]
        self.assertEqual(_rows(ring), ref)
        self.assertEqual(len(ring), 3)

    def test_capacity_set_later_trims_and_then_keeps_the_newest(self):
        ring = HistRing(1, None, [[float(i)] for i in range(10)])
        ring.set_capacity(4)
        self.assertEqual(_rows(ring), [[6.0], [7.0], [8.0], [9.0]])
        ring.set_capacity(4)                     # idempotent
        self.assertEqual(len(ring), 4)
        ring.set_capacity(6)                     # growth keeps what is there
        self.assertEqual(_rows(ring), [[6.0], [7.0], [8.0], [9.0]])

    def test_pickling_preserves_order_and_capacity(self):
        ref = [[float(i)] for i in range(9)]
        ring = HistRing(1, 4, ref)
        back = pickle.loads(pickle.dumps(ring))
        self.assertEqual(_rows(back), ref[-4:])
        self.assertEqual(back.capacity, 4)
        self.assertEqual(len(back), 4)


class TestStorageIsExact(unittest.TestCase):
    """The stored doubles are the same doubles, byte for byte."""

    def test_rows_hold_the_exact_bytes(self):
        vals = [0.1, 1.0 / 3.0, math.pi, 2.0 ** -1074, math.nextafter(1.0, 2.0)]
        ring = HistRing(len(vals), 1, [vals])
        row = ring[-1]
        self.assertIsInstance(row, array)
        self.assertEqual(row.typecode, "d")
        self.assertEqual(struct.pack("<5d", *row), struct.pack("<5d", *vals))
        self.assertIsInstance(row[0], float)     # arithmetic stays Python-float arithmetic

    def test_sum_of_a_row_matches_the_list_path(self):
        """`peak_inventory` is `max(sum(row))`; the builtin must see the same floats in the same order.

        Note the value is 2.0, not 0.0: CPython 3.12's `sum` uses compensated summation, so the naive
        left-to-right reading of this vector is wrong. The ring's job is not to fix or change that - it
        is to hand `sum` the identical sequence the list path handed it.
        """
        vals = [1e16, 1.0, 1.0, -1e16]
        ring = HistRing(4, 1, [vals])
        self.assertEqual(sum(ring[-1]), sum(vals))
        self.assertEqual(sum(list(ring[-1])), sum(vals))
        self.assertEqual(sum(vals), 2.0)

    def test_numpy_summation_is_not_bit_equal(self):
        """Why the model still sums rows the slow way instead of calling numpy.sum."""
        try:
            import numpy as np
        except ImportError:                      # numpy is the optional fast path
            self.skipTest("numpy not installed")
        vals = [1e16, 1.0, 1.0, -1e16]
        self.assertNotEqual(float(np.sum(array("d", vals))), sum(vals))

    def test_memory_per_row_is_eight_bytes_per_node(self):
        ring = HistRing(1000, 3, [[0.0] * 1000])
        self.assertEqual(len(ring[-1].tobytes()), 8 * 1000)


def _params(n=256, m=16, t_end=4):
    return dict(family="lattice_dag_d1", n=n, seed=5, edge_prob=0.12, rho=1.0, rho_axis=0.0,
                variant="reference", t_end=t_end, m_substeps=m, theta=0.5, lambda_leak=0.05,
                coupling_w=0.9, epsilon_onset=1e-6, perturbation=1.0, front_steps=8)


def _run(shim=None, n=256, m=16, layers=4):
    """Drive the model a few layers; `shim` replaces the history container if given."""
    prm = _params(n=n, m=m, t_end=layers)
    model = CM.LocalCausalDAG()
    original = CM.HistRing
    if shim is not None:
        CM.HistRing = shim
    try:
        state = model.initialize(prm, None, random.Random(0))
        for _ in range(layers):
            state = model.step(state, 1.0)
    finally:
        CM.HistRing = original
    return state, model


class TestModelIsUnchanged(unittest.TestCase):
    """A short trajectory through the ring equals the same trajectory through a plain list."""

    def test_state_matches_the_list_path_field_by_field(self):
        ring_state, ring_model = _run()
        list_state, list_model = _run(shim=ListShim)
        self.assertIsInstance(ring_state.hist, HistRing)
        self.assertIsInstance(list_state.hist, ListShim)
        self.assertEqual(ring_state.x, list_state.x)
        self.assertEqual(ring_state.onset, list_state.onset)
        self.assertEqual(ring_state.act, list_state.act)
        self.assertEqual(ring_state.t, list_state.t)
        self.assertEqual(ring_state.max_hop_jump, list_state.max_hop_jump)
        self.assertEqual(_rows(ring_state.hist), _rows(list_state.hist))
        self.assertEqual(ring_model.observables(ring_state), list_model.observables(list_state))
        self.assertEqual(ring_model.observables(ring_state)["peak_inventory"],
                         list_model.observables(list_state)["peak_inventory"])

    def test_peak_inventory_is_actually_exercised(self):
        """Guard against a vacuous comparison: the number must not be zero on both sides."""
        state, model = _run()
        self.assertGreater(model.observables(state)["peak_inventory"], 0.0)

    def test_legacy_list_state_is_adopted_without_a_migration_step(self):
        """A pickle written before the ring still carries a list; step() must accept it."""
        ring_state, _ = _run()
        prm = _params()
        model = CM.LocalCausalDAG()
        model.initialize(prm, None, random.Random(0))
        legacy = pickle.loads(pickle.dumps(ring_state))
        legacy.hist = [list(r) for r in legacy.hist]      # what an old checkpoint looks like
        self.assertIsInstance(legacy.hist, list)
        stepped = model.step(legacy, 1.0)
        self.assertIsInstance(stepped.hist, HistRing)


class TestReverseControl(unittest.TestCase):
    """A ring one row too short must move the numbers, or the equality above proves nothing."""

    def test_a_leaky_history_changes_the_trajectory(self):
        class Leaky(HistRing):
            """Keeps only two rows, so the retarded read cannot reach m sub-steps back."""

            def set_capacity(self, capacity):
                super().set_capacity(None if capacity is None else 2)

        ring_state, _ = _run()
        leaky_state, _ = _run(shim=Leaky)
        moved = (ring_state.onset != leaky_state.onset) or (ring_state.act != leaky_state.act)
        self.assertTrue(moved, "shortening the delay window changed nothing - the test is idle")

    def test_rounding_the_rows_would_change_the_sum(self):
        """The `tolist()`+`round()` temptation: rounding rows is not a storage change."""
        vals = [0.1234567891234, 0.9876543210987, 1.0 / 7.0]
        ring = HistRing(3, 1, [vals])
        rounded = [round(x, 9) for x in ring[-1]]
        self.assertNotEqual(sum(rounded), sum(vals))


class TestDocsQuoteTheProbe(unittest.TestCase):
    """§4o's table and the README commands must come from the probe's ledger, not from memory."""

    def test_section_4o_quotes_the_probe_ledger(self):
        import json
        led = json.loads((ROOT / "evidence" / "ledgers" / "hist_ring_memory.json").read_text("utf-8"))
        body = (ROOT / "reports" / "PROGRAM_STATUS.md").read_text("utf-8")
        self.assertIn("## 4o.", body)
        sec = body.split("## 4o.", 1)[1].split("## 5.", 1)[0]
        for m in (128, 512, 1024):
            row = led[f"m{m}"]
            self.assertIn(f"| {m} | {row['seconds_one_layer']}s |", sec,
                          f"§4o no longer quotes m={m}'s one-layer time")
            self.assertIn(f"{row['peak_rss_mb']:.0f} MB", sec,
                          f"§4o no longer quotes m={m}'s peak RSS")
            self.assertIn(f"{row['projected_27_layers_minutes']} min", sec)
        self.assertIn(f"{led['m1024']['bytes_per_row']}", sec)
        # reverse control: a number the probe did not produce must not be present
        self.assertNotIn(f"{led['m1024']['peak_rss_mb'] + 111:.0f} MB", sec)

    def test_readme_lists_the_equivalence_gates(self):
        body = (ROOT / "README.md").read_text("utf-8")
        for cmd in ("ci/check_hist_equivalence.py --m 128", "ci/check_hist_equivalence.py --m 512",
                    "ci/probe_hist_memory.py"):
            self.assertIn(cmd, body)


if __name__ == "__main__":
    unittest.main()
