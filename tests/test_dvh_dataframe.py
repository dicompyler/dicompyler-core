"""Tests for lossless tabular export of stored DVH bins."""

import builtins
import io
import unittest
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_array_equal

from dicompylercore.dvh import DVH
from dicompylercore.dvh_dataframe import to_dataframe

try:
    import pandas as pd
except ImportError:
    pd = None


class TestOptionalPandas(unittest.TestCase):

    def test_missing_dependency(self):
        original = builtins.__import__

        def guarded_import(name, *args, **kwargs):
            if name == "pandas":
                raise ImportError("not installed")
            return original(name, *args, **kwargs)

        with patch("builtins.__import__", side_effect=guarded_import):
            with self.assertRaisesRegex(ImportError, "dataframe"):
                to_dataframe({})


@unittest.skipIf(pd is None, "optional pandas dependency not installed")
class TestDVHDataFrame(unittest.TestCase):

    def test_mixed_grids_and_units(self):
        curves = {
            ("sample-b", "roi"): DVH([8, 3], [0, 2, 5]),
            ("sample-a", "roi"): DVH(
                [7, 2, 1], [0, 1, 3, 7], dvh_type="differential",
                dose_units="%", volume_units="%"),
        }
        frame = to_dataframe(curves)
        self.assertEqual(frame.index.names,
                         ["sample_id", "structure_id", "bin_index"])
        self.assertEqual(list(frame.index), [
            ("sample-b", "roi", 0), ("sample-b", "roi", 1),
            ("sample-a", "roi", 0), ("sample-a", "roi", 1),
            ("sample-a", "roi", 2),
        ])
        self.assertTrue(frame.index.is_unique)
        self.assertFalse(frame.isna().any().any())
        for key, curve in curves.items():
            rows = frame.loc[key[0]].loc[key[1]]
            assert_array_equal(rows.bin_left, curve.bins[:-1])
            assert_array_equal(rows.bin_right, curve.bins[1:])
            assert_array_equal(rows["count"], curve.counts)
            self.assertTrue((rows.dose_units == curve.dose_units).all())
            self.assertTrue((rows.volume_units == curve.volume_units).all())
            self.assertTrue((rows.dvh_type == curve.dvh_type).all())

    def test_repeated_boundaries_and_names(self):
        curves = {
            ("s", "1"): DVH([3, 0], [0, 0, 1], name="same"),
            ("s", "2"): DVH([2], [0, 0], name="same"),
        }
        frame = to_dataframe(curves)
        self.assertEqual(len(frame), 3)
        self.assertTrue(frame.index.is_unique)
        self.assertEqual(list(frame.bin_left), [0, 0, 0])
        self.assertEqual(list(frame.bin_right), [0, 1, 0])

    def test_empty(self):
        frame = to_dataframe({})
        self.assertTrue(frame.empty)
        self.assertEqual(frame.index.names,
                         ["sample_id", "structure_id", "bin_index"])
        self.assertEqual(list(frame.columns), [
            "bin_left", "bin_right", "count", "dose_units",
            "volume_units", "dvh_type"])

    def test_no_mutation(self):
        curve = DVH([4, 3], [0, 1, 2])
        frame = to_dataframe({("s", "r"): curve})
        frame.iloc[0, 0] = 99
        frame.iloc[0, 2] = 88
        assert_array_equal(curve.bins, [0, 1, 2])
        assert_array_equal(curve.counts, [4, 3])

    def test_mixed_dtype_no_rounding(self):
        large = 2**60 + 1
        curve_a = DVH(np.array([large], dtype=np.uint64), [0, 1])
        curve_b = DVH([0.25], [0, 0.5])
        frame = to_dataframe({("s", "a"): curve_a, ("s", "b"): curve_b})
        self.assertEqual(frame.loc[("s", "a", 0), "count"], large)
        self.assertIsInstance(frame.loc[("s", "a", 0), "count"], int)
        self.assertEqual(frame.loc[("s", "b", 0), "count"], 0.25)

    def test_csv_roundtrip(self):
        frame = to_dataframe({
            ("001", "NA"): DVH([0.1, 0.12345678912345678], [0., 0.2, 1.]),
            ("002", "02"): DVH([0.3], [0., 0.4]),
        })
        loaded = pd.read_csv(
            io.StringIO(frame.to_csv()),
            dtype={"sample_id": str, "structure_id": str},
            keep_default_na=False, float_precision="round_trip",
            index_col=["sample_id", "structure_id", "bin_index"],
        )
        pd.testing.assert_frame_equal(frame, loaded, check_exact=True)

    def test_csv_mixed_precision_documented_recipe(self):
        large = 2**60 + 1
        frame = to_dataframe({
            ("001", "NA"): DVH(np.array([large], dtype=np.uint64), [0, 1]),
            ("002", "02"): DVH([0.25], [0, 0.5]),
        })
        csv = frame.to_csv()
        raw = pd.read_csv(
            io.StringIO(csv),
            dtype={"sample_id": str, "structure_id": str,
                   "bin_left": str, "bin_right": str, "count": str},
            keep_default_na=False,
            index_col=["sample_id", "structure_id", "bin_index"],
        )

        def parse_number(value):
            try:
                return int(value)
            except ValueError:
                return float(value)

        for column in ("bin_left", "bin_right", "count"):
            raw[column] = pd.Series(
                [parse_number(value) for value in raw[column]],
                index=raw.index, dtype=object,
            )
        self.assertEqual(raw.loc[("001", "NA", 0), "count"], large)
        self.assertIsInstance(raw.loc[("001", "NA", 0), "count"], int)
        self.assertEqual(raw.loc[("002", "02", 0), "count"], 0.25)
        self.assertEqual(list(raw.index), list(frame.index))
        naive = pd.read_csv(io.StringIO(csv))
        self.assertNotEqual(int(naive["count"].iloc[0]), large)

    def test_synthetic_dicom_integration(self):
        from pydicom.dataset import Dataset

        dataset, histogram, roi = Dataset(), Dataset(), Dataset()
        roi.ReferencedROINumber = 7
        histogram.DVHReferencedROISequence = [roi]
        histogram.DVHData = [1, 10, 2, 4]
        histogram.DVHDoseScaling = 0.5
        histogram.DVHType = "CUMULATIVE"
        histogram.DoseUnits = "GY"
        histogram.DVHVolumeUnits = "CM3"
        dataset.DVHSequence = [histogram]
        curve = DVH.from_dicom_dvh(dataset, 7)
        frame = to_dataframe({("001", "7"): curve})
        assert_array_equal(frame.bin_left, [0, 0.5])
        assert_array_equal(frame.bin_right, [0.5, 1.5])
        assert_array_equal(frame["count"], [10, 4])
        self.assertEqual(list(frame.dose_units), ["Gy", "Gy"])
        self.assertEqual(list(frame.volume_units), ["cm3", "cm3"])
        self.assertEqual(list(frame.dvh_type), ["cumulative", "cumulative"])

    def test_invalid_input(self):
        with self.assertRaises(TypeError):
            to_dataframe([])
        with self.assertRaises(TypeError):
            to_dataframe({("s", "r"): 1})
        for key in ["str", ("s",), ("", "r"), ("s", 1)]:
            with self.subTest(key=key):
                with self.assertRaises(ValueError):
                    to_dataframe({key: DVH([1], [0, 1])})
        for curve in [
            DVH([], [0]), DVH([1, 2], [0, 1]),
            DVH([[1]], [0, 1]), DVH(["1"], [0, 1]),
            DVH([1], [0, 1], dose_units=None),
        ]:
            with self.subTest(bins=curve.bins, counts=curve.counts):
                with self.assertRaises(ValueError):
                    to_dataframe({("s", "r"): curve})

    def test_independent_reference(self):
        rng = np.random.default_rng(11)
        curves = {}
        expected = []
        for i in range(100):
            n = int(rng.integers(1, 100))
            bins = np.r_[0, rng.integers(0, 10, size=n).cumsum()]
            counts = rng.integers(0, 1000, size=n)
            key = (str(i // 4), str(i % 4))
            curves[key] = DVH(counts, bins)
            for j in range(n):
                expected.append((*key, j, int(bins[j]),
                                 int(bins[j + 1]), int(counts[j])))
        frame = to_dataframe(curves)
        actual = list(frame.reset_index().iloc[:, :6].itertuples(
            index=False, name=None))
        self.assertEqual(actual, expected)


if __name__ == "__main__":
    unittest.main()
