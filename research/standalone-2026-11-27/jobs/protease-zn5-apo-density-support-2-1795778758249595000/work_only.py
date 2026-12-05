"""Exclude test amplitudes from Servalcat 0.4.142 overall scale estimation."""
from importlib.metadata import version
import sys

import numpy as np
from servalcat.refine import refine_xtal
from servalcat.xtal.sigmaa import LsqScale


def main():
    assert version("servalcat") == "0.4.142"
    args = refine_xtal.parse_args(sys.argv[1:])
    assert args.free is not None and args.use_in_est == "work" and not args.twin
    native_set_data = LsqScale.set_data

    def set_work_data(self, hkldata, *positional, **keywords):
        native_set_data(self, hkldata, *positional, **keywords)
        free = hkldata.df["FREE"].to_numpy() == args.free
        assert np.any(free & np.isfinite(self.obs))
        self.sel = self.sel & ~free
        self.obs[free] = np.nan
        assert np.any(np.isfinite(self.obs))

    LsqScale.set_data = set_work_data
    refine_xtal.main(args)


if __name__ == "__main__":
    main()
