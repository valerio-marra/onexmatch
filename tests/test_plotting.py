import tempfile
import unittest
import warnings
from pathlib import Path
from unittest.mock import patch

import cartopy.crs as ccrs
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from onexmatch import onexmatch


class PlottingTests(unittest.TestCase):
    def plot(self, ra, dec, dra=0, ddec=0):
        catalog = pd.DataFrame({"id": range(len(ra)), "ra": ra, "dec": dec})
        source = pd.DataFrame({
            "ra": (catalog.ra + np.asarray(dra) / 3600) % 360,
            "dec": catalog.dec + np.asarray(ddec) / 3600,
        })
        self.addCleanup(plt.close, "all")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "catalog.csv"
            catalog.to_csv(path, index=False)
            args = (
                dict(file=str(path), label="cat", id="id", ra="ra", dec="dec"),
                dict(df=source, label="src", ra="ra", dec="dec"),
            )
            expected = onexmatch(*args, make_plot=False, verbose=False)
            with warnings.catch_warnings(), plt.rc_context(), patch.object(plt, "show"):
                warnings.simplefilter("error", RuntimeWarning)
                matches = onexmatch(*args, make_plot=True, verbose=False)
            pd.testing.assert_frame_equal(matches, expected, check_exact=True)
            for ext in ("pdf", "png"):
                plot_path = Path(tmp) / f"onexmatch_cat_src_sep_and_skyplot.{ext}"
                self.assertGreater(plot_path.stat().st_size, 0)

        distances, offsets, sky = plt.gcf().axes
        # Both histograms must include the exact matches.
        self.assertEqual(len(distances.containers), 2)
        for bars in distances.containers:
            self.assertEqual(sum(bar.get_height() for bar in bars), len(ra))
        x, y, _ = sky.projection.transform_points(
            ccrs.PlateCarree(), -catalog.ra.values, catalog.dec.values
        ).T
        for coords, (low, high) in ((x, sky.get_xlim()), (y, sky.get_ylim())):
            self.assertTrue(np.all((low <= coords) & (coords <= high)))
        return offsets, sky

    def test_wide_field_with_exact_matches(self):
        _, sky = self.plot(
            [5, 65, 125, 185, 245, 305], [-35, -20, 0, 20, 30, 50],
            dra=[0, 0.1, -0.1, 0, 0.2, 0], ddec=[0, 0, 0.1, 0.2, -0.1, 0],
        )
        self.assertIsInstance(sky.projection, ccrs.PlateCarree)

    def test_field_and_pair_crossing_ra_zero(self):
        offsets, sky = self.plot(
            [359.99998, 359.9, 0.1, 0.2], [15, 15.1, 15.2, 15.3],
            dra=[0.2, 0, -0.1, 0], ddec=[0, 0, 0.1, -0.2],
        )
        self.assertIsInstance(sky.projection, ccrs.Gnomonic)
        self.assertLess(np.abs(offsets.collections[0].get_coordinates()).max(), 1)

    def test_single_exact_match(self):
        offsets, _ = self.plot([150], [22])
        self.assertIn("KDE skipped", offsets.get_title())

    def test_collinear_offsets(self):
        offsets, _ = self.plot([10, 11, 12], [25, 25, 25], dra=[0, 0.1, 0.2])
        self.assertIn("KDE skipped", offsets.get_title())
