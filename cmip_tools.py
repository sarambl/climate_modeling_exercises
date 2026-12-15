"""
Helper functions for Case 3, Part B (CMIP6 analysis).

    download_cmip(variable, model, ...)  - download files from ESGF into Data/
    open_cmip(files, scenario)           - open all files for one model, one variable
                                           and one scenario as one Dataset with the
                                           dimensions (member, time, lat, lon)

Example:
    import cmip_tools as ct
    ct.download_cmip("pr", "MPI-ESM1-2-LR")
    pr_mpi_ssp585 = ct.open_cmip("Data/pr_Amon_MPI-ESM1-2-LR_*.nc", scenario="ssp585")
"""

import glob
import re
import time
import warnings
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

# variable_table_model_experiment_member_grid[_timerange].nc
_FILENAME = re.compile(
    r"^(?P<variable>[^_]+)_(?P<table>[^_]+)_(?P<model>[^_]+)_(?P<experiment>[^_]+)_"
    r"(?P<member>r\d+i\d+p\d+f\d+)_(?P<grid>g[^_.]*)(?:_(?P<timerange>[\d-]+))?\.nc$"
)


def _parse(path):
    m = _FILENAME.match(Path(path).name)
    if m is None:
        raise ValueError(
            f"Cannot read the CMIP6 file name '{Path(path).name}'. Do not rename the "
            "files you download: the name tells open_cmip what is in them."
        )
    return m.groupdict()


def _only_one(infos, key):
    values = sorted({i[key] for i in infos})
    if len(values) > 1:
        raise ValueError(
            f"Your files contain more than one {key}: {values}. Call open_cmip "
            f"separately for each {key} (e.g. use a more specific file pattern)."
        )
    return values[0]


def _open_one_run(files, variable):
    """Open all files of one member and one experiment as one DataArray."""
    # Read times as cftime dates (works for all model calendars). Newer xarray
    # versions use CFDatetimeCoder, older ones the use_cftime argument.
    if hasattr(xr, "coders") and hasattr(xr.coders, "CFDatetimeCoder"):
        time_kwargs = dict(decode_times=xr.coders.CFDatetimeCoder(use_cftime=True))
    else:
        time_kwargs = dict(use_cftime=True)
    ds = xr.open_mfdataset(
        sorted(files),
        combine="by_coords",
        data_vars="minimal",
        coords="minimal",
        compat="override",
        **time_kwargs,
    )
    da = ds[variable]
    if da.lat.ndim != 1:
        raise ValueError("This variable is on a curvilinear grid; open_cmip only "
                         "handles regular lat/lon grids. Choose another variable.")
    # Monthly data: give every month the time stamp YYYY-MM-15. This makes models
    # with different calendars (e.g. 360-day years in UKESM) directly comparable.
    times = pd.to_datetime([f"{t.year:04d}-{t.month:02d}-15" for t in da.time.values])
    da = da.assign_coords(time=times)
    # Overlapping files can give the same month twice: keep the first.
    da = da.isel(time=~da.get_index("time").duplicated())
    return da.drop_vars([c for c in da.coords if c not in ("time", "lat", "lon")])


def _fill_missing_months(da, label, end):
    """Warn about missing months and insert them as NaN, so gaps show up in plots.
    Every run starts with the historical run, which starts in January 1850."""
    t = da.get_index("time")
    last = max(t[-1], pd.Timestamp(f"{end}-15"))
    expected = pd.date_range("1850-01-01", last, freq="MS") + pd.Timedelta(days=14)
    missing = expected.difference(t)
    if len(missing) == 0:
        return da
    warnings.warn(f"{label}: {len(missing)} months are missing between "
                  f"{missing[0]:%Y-%m} and {missing[-1]:%Y-%m} (set to NaN). "
                  "Did a file fail to download?")
    return da.reindex(time=expected).chunk({"time": 240})


def open_cmip(files, scenario):
    """
    Open the CMIP6 files for one model, one variable and one scenario.

    Parameters
    ----------
    files : str
        A file pattern for one model and one variable,
        e.g. "Data/pr_Amon_MPI-ESM1-2-LR_*.nc".
        Do not rename the files: the information is read from the file names.
    scenario : str
        "ssp126", "ssp585" or "historical".

    Returns
    -------
    xarray.Dataset with dimensions (member, time, lat, lon). For a scenario, the
    historical run (1850-2014) comes first, followed by the scenario (2015-2100).
    Longitudes run from -180 to 180. Months without data (e.g. a file that failed
    to download) are NaN, and you get a warning.
    """
    paths = sorted(glob.glob(files))
    if not paths:
        raise FileNotFoundError(f"No files match {files!r}. Check the path and pattern.")

    infos = [dict(_parse(p), path=p) for p in paths]
    variable = _only_one(infos, "variable")
    model = _only_one(infos, "model")
    grid = _only_one(infos, "grid")

    experiments = ["historical"] if scenario == "historical" else ["historical", scenario]
    groups = defaultdict(dict)  # member -> experiment -> files
    for i in infos:
        if i["experiment"] in experiments:
            groups[i["member"]].setdefault(i["experiment"], []).append(i["path"])
    if not any(scenario in g for g in groups.values()):
        raise FileNotFoundError(f"No {scenario} files for {variable} from {model} in {files!r}.")

    per_member = []
    for member, by_exp in sorted(groups.items()):
        missing = [e for e in experiments if e not in by_exp]
        if missing:
            warnings.warn(f"{model} {member}: no {missing} files, so this member is left out.")
            continue
        da = xr.concat([_open_one_run(by_exp[e], variable) for e in experiments], dim="time")
        da = da.isel(time=~da.get_index("time").duplicated())
        end = "2014-12" if scenario == "historical" else "2100-12"
        da = _fill_missing_months(da, f"{model} {scenario} {member}", end)
        per_member.append(da.expand_dims(member=[member]))

    out = xr.concat(per_member, dim="member", join="outer")

    # Longitudes from -180 to 180, sorted, so regions are easy to select.
    if float(out.lon.max()) > 180:
        out = out.assign_coords(lon=((out.lon + 180) % 360) - 180).sortby("lon")
    out = out.sortby("lat")

    ds = out.to_dataset(name=variable)
    ds.attrs.update(model=model, scenario=scenario, grid=grid, table=infos[0]["table"])
    t = out.get_index("time")
    print(f"{variable}, {model}, {scenario}: members {list(out.member.values)}, "
          f"{t[0]:%Y-%m} to {t[-1]:%Y-%m}, units '{out.attrs.get('units', '?')}'")
    return ds


# --- downloading ---------------------------------------------------------------

# ESGF search service (tested Dec 2026). If it stops working, try another node.
ESGF_SEARCH_URL = "https://esgf-node.ornl.gov/esgf-1-5-bridge"
MIN_SPEED = 100e3  # bytes/s; below this, another server is tried (if there is one)


def _search_files(variable, model, experiments, members, table):
    import json
    import urllib.parse
    import urllib.request

    docs, offset = [], 0
    while True:
        query = dict(project="CMIP6", source_id=model, variable_id=variable,
                     table_id=table, experiment_id=",".join(experiments),
                     member_id=",".join(members), type="File", latest="true",
                     format="application/solr+json", limit=500, offset=offset)
        url = ESGF_SEARCH_URL + "?" + urllib.parse.urlencode(query)
        with urllib.request.urlopen(url, timeout=300) as r:
            resp = json.load(r)["response"]
        docs += resp["docs"]
        offset += 500
        if offset >= resp["numFound"]:
            return docs


def _sha256(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def download_cmip(variable, model, experiments=("historical", "ssp126", "ssp585"),
                  members=("r1i1p1f1", "r2i1p1f1", "r3i1p1f1"), table="Amon",
                  grid=None, folder="Data"):
    """
    Download CMIP6 files from ESGF into `folder`. Works on Windows, Mac and Linux.

    Example:
        ct.download_cmip("pr", "MPI-ESM1-2-LR")
        ct.download_cmip("tas", "UKESM1-0-LL", members=["r1i1p1f2", "r2i1p1f2", "r3i1p1f2"])
        ct.download_cmip("mrsos", "IPSL-CM6A-LR", table="Lmon")

    Files that are already in `folder` are skipped, so if something fails,
    just run the same line again. Each file is checked against its checksum.
    If one server does not answer, the next server with a copy is tried.
    """
    import urllib.request

    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    experiments, members = list(experiments), list(members)

    print(f"Searching ESGF for {variable} ({table}) from {model} ...")
    docs = _search_files(variable, model, experiments, members, table)
    if not docs:
        raise ValueError(f"No files found for {variable} / {table} / {model} / {experiments} "
                         f"/ {members}. Check the names in the ESGF portal.")

    grids = sorted({d["grid_label"][0] for d in docs})
    if grid is None and len(grids) > 1:
        raise ValueError(f"{model} has {variable} on several grids: {grids}. "
                         f"Choose one, e.g. grid='{grids[0]}'.")
    grid = grid or grids[0]

    files = {}  # file name -> info, with all servers that have a copy
    for d in docs:
        if d["grid_label"][0] != grid:
            continue
        info = files.setdefault(d["title"], dict(
            size=int(d["size"]), sha=d["checksum"][0].lower(),
            exp=d["experiment_id"][0], member=d["member_id"][0], urls=[]))
        for u in d.get("url", []):
            href, _, kind = u.split("|")
            if kind == "HTTPServer" and href not in info["urls"]:
                info["urls"].append(href)

    found = {(f["exp"], f["member"]) for f in files.values()}
    not_found = [f"{e} {m}" for e in experiments for m in members if (e, m) not in found]
    total_mb = sum(f["size"] for f in files.values()) / 1e6
    print(f"Found {len(files)} files ({total_mb:.0f} MB) on grid '{grid}'.")
    if not_found:
        print("  NOT available on ESGF:", ", ".join(not_found))

    failed = []
    for i, (name, info) in enumerate(sorted(files.items()), start=1):
        target = folder / name
        label = f"[{i}/{len(files)}] {name}"
        if target.exists() and target.stat().st_size == info["size"]:
            print(f"{label}: already downloaded")
            continue
        tmp = target.with_name(target.name + ".part")
        for n_url, url in enumerate(info["urls"]):
            other_servers_left = n_url < len(info["urls"]) - 1
            try:
                start, done = time.time(), 0
                with urllib.request.urlopen(url, timeout=60) as r, open(tmp, "wb") as f:
                    while block := r.read(1 << 16):
                        f.write(block)
                        done += len(block)
                        elapsed = time.time() - start
                        # A server can be very slow without stopping: switch if another has a copy.
                        if other_servers_left and elapsed > 30 and done / elapsed < MIN_SPEED:
                            raise IOError(f"too slow ({done / elapsed / 1e3:.0f} kB/s)")
                if _sha256(tmp) != info["sha"]:
                    raise IOError("checksum does not match")
                tmp.replace(target)
                print(f"{label}: OK ({info['size'] / 1e6:.0f} MB)")
                break
            except Exception as err:  # try the next server
                print(f"{label}: failed from {url.split('/')[2]} ({err}); trying next server")
                tmp.unlink(missing_ok=True)
        else:
            failed.append(name)

    if failed:
        print(f"\n{len(failed)} files could not be downloaded:")
        for name in failed:
            print("  ", name)
        print("Run the same command again later; files you already have are skipped.")
    else:
        print("\nDone. All files are in", folder)
    return sorted(files)
