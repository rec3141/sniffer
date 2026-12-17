#!/usr/bin/env python3
"""Extract ion traces from the MTBLS700 stool headspace GC-MS CDF files.

Writes one compressed npz holding, per sample, retention time (s), total ion
current, and the summed intensity at each nominal mass in IONS for every scan.
Nominal mass m collects centroids in [m - 0.3, m + 0.7).

Usage: extract_eics.py STUDY_DIR OUT.npz
"""
import csv, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.io import netcdf_file

# 32 O2 | 33,34 H2S | 45,47,48 methanethiol, 2-octanol (45) | 62 DMS | 60 acids
# 76 CS2 | 79,94 DMDS | 126 DMTS | 90,117 indole | 130,131 skatole | 107,108 cresol
IONS = [28, 32, 33, 34, 35, 36, 40, 44, 45, 46, 47, 48, 60, 61, 62, 64, 73, 76,
        79, 84, 87, 90, 94, 107, 108, 117, 126, 130, 131]


def read(job):
    name, path = job
    with netcdf_file(path, "r", mmap=False) as f:
        v = f.variables
        rt = v["scan_acquisition_time"][:].astype("f8")
        start = v["scan_index"][:].astype("i8")
        count = v["point_count"][:].astype("i8")
        def scaled(n):
            x = v[n]
            return x[:].astype("f8") * getattr(x, "scale_factor", 1.0)
        mz, inten = scaled("mass_values"), scaled("intensity_values")
        lo, hi = float(mz.min()), float(mz.max())
        stamp = f.experiment_date_time_stamp.decode()
    scan = np.repeat(np.arange(len(rt)), count)
    order = np.concatenate([np.arange(s, s + c) for s, c in zip(start, count)])
    mz, inten = mz[order], inten[order]
    nominal = np.floor(mz + 0.3).astype(int)
    tic = np.bincount(scan, inten, len(rt))
    eic = np.stack([np.bincount(scan[nominal == m], inten[nominal == m], len(rt)) for m in IONS])
    return name, stamp, rt, tic, eic.astype("f4"), lo, hi


def main(study, out):
    with open(os.path.join(study, "a_MTBLS700_Fec_GC_MS.txt")) as fh:
        jobs = [(r["Sample Name"], os.path.join(study, r["Raw Spectral Data File"]))
                for r in csv.DictReader(fh, delimiter="\t")]
    d = {"ions": np.array(IONS)}
    names, stamps, ranges = [], [], []
    with ProcessPoolExecutor(int(os.environ.get("SLURM_CPUS_PER_TASK", 2))) as ex:
        for name, stamp, rt, tic, eic, lo, hi in ex.map(read, jobs):
            names.append(name); stamps.append(stamp); ranges.append((lo, hi))
            d[f"{name}|rt"], d[f"{name}|tic"], d[f"{name}|eic"] = rt.astype("f4"), tic.astype("f4"), eic
    np.savez_compressed(out, samples=np.array(names), stamps=np.array(stamps), mz_range=np.array(ranges), **d)
    print(len(names), "samples written to", out)


if __name__ == "__main__":
    main(*sys.argv[1:3])
