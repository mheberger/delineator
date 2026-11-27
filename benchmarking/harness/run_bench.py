"""
Benchmark: delineator vs. pysheds vs. TauDEM, warm and cold, repeated.

Two scenarios:

warm   Batch use. A fresh worker process per (tool, megabasin) block
       imports the tool, does its one-off setup (pysheds loads the whole
       flow-direction raster), delineates one discarded warm-up outlet, then
       every outlet of that megabasin in shuffled order. Just before each
       block, its data files are read end to end (untimed), so they are in
       the OS file cache. Setup and per-outlet times are reported separately.

cold   One-off use. Before each run, the files that tool reads are purged
       from the Windows file cache (and the purge is checked); then a fresh
       worker delineates a single outlet. wall_since_launch_s is the time
       from starting the process to having the polygon in memory, including
       Python start-up and imports. Python and its libraries stay in the file
       cache, as they would on a machine that has used them recently.

Each warm round or cold repetition visits every (tool, outlet) once, in a
freshly shuffled, seeded order, so drift (heat, background tasks) spreads
over all tools. Tools can have different numbers of repetitions
(warm_rounds and cold_reps in the config, or --warm-rounds/--cold-reps). A
tool with fewer than the most-repeated tool takes part in evenly spaced
rounds, so its runs still span the whole run.

Before the first timed block, every CPU runs flat out for --heat-soak
seconds (default 120). Timing then starts at the speed the CPU can sustain,
not during its first minute of turbo boost.

Results go to results/<timestamp>/ next to the config file: results.jsonl
(one record per setup or delineation), metadata.json (machine, software,
data files, settings), and logs/ (each worker's stderr, including TauDEM's
own output).

Examples, from a folder holding bench_config.json and the prepared outlets:
    python ..\\harness\\run_bench.py --config bench_config.json --outlets outlets.csv
    python ..\\harness\\run_bench.py --config bench_config.json --outlets outlets.csv --quick
    python ..\\harness\\run_bench.py ... --warm-rounds 5 delineator=20 --cold-reps 3
Then: python ..\\harness\\summarize.py results\\<timestamp>
"""

import argparse
import csv
import json
import os
import random
import subprocess
import sys
import threading
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
from pathlib import Path
from time import perf_counter

HARNESS = Path(__file__).resolve().parent
REPO = HARNESS.parent.parent
sys.path.insert(0, str(HARNESS))

import machine_info  # noqa: E402
import winperf  # noqa: E402
from tools import TOOLS  # noqa: E402

# Peak committed memory per flow-direction cell, measured in the pilot
# (megabasins 23 and 62). Used only to warn about runs that will not fit.
BYTES_PER_CELL = {"pysheds": 14.5, "taudem": 9.3}

# A run "paged" if the system wrote this much out to make room in memory, or,
# in a warm run (data files cached), read this much in. Background activity
# stays under ~100 MB; summarize.py uses the same rule.
PAGING_FLAG_MB = 500


def looks_paged(r: dict) -> bool:
    out_mb, in_mb = r.get("system_paged_out_mb") or 0, r.get("system_paged_in_mb") or 0
    return out_mb > PAGING_FLAG_MB or (r.get("scenario") == "warm" and in_mb > PAGING_FLAG_MB)


def load_config(path: Path) -> dict:
    cfg = json.loads(path.read_text())
    scratch = Path(cfg["scratch_dir"])
    cfg["scratch_dir"] = str(scratch if scratch.is_absolute() else (path.parent / scratch).resolve())
    return cfg


def load_outlets(path: Path) -> list[dict]:
    rows = list(csv.DictReader(path.open(newline="", encoding="utf-8")))
    return [{"id": int(r["id"]), "megabasin": int(r["megabasin"]),
             "lat": float(r["lat"]), "lng": float(r["lng"]),
             "accum_pixels": int(r["accum_pixels"]) if r.get("accum_pixels") else None} for r in rows]


def resolve_reps(from_config, from_cli, default: int, tools) -> dict:
    """
    Repetitions per tool. Each source is an int (every tool), a {tool: n}
    dict, or CLI words like "5" and "delineator=20". The CLI overrides the
    config, and later words override earlier ones.
    """
    reps = {t: default for t in tools}

    def apply(spec, strict):
        if spec is None:
            return
        if isinstance(spec, int):
            spec = [str(spec)]
        elif isinstance(spec, dict):
            spec = [f"{k}={v}" for k, v in spec.items()]
        for word in spec:
            if "=" not in word:
                reps.update({t: int(word) for t in reps})
                continue
            tool, n = word.split("=", 1)
            if tool not in TOOLS:
                raise SystemExit(f"Unknown tool in repetitions: {tool}")
            if tool in reps:
                reps[tool] = int(n)
            elif strict:
                raise SystemExit(f"Repetitions given for {tool}, which is not in --tools")

    apply(from_config, strict=False)
    apply(from_cli, strict=True)
    return reps


def spread_rounds(n: int, total: int) -> set[int]:
    """n of the round numbers 0 .. total-1, evenly spaced."""
    return {min(total - 1, int((k + 0.5) * total / n)) for k in range(n)}


def _spin(seconds: float) -> int:
    end, x = perf_counter() + seconds, 0
    while perf_counter() < end:
        for i in range(10_000):
            x += i * i
    return x


def heat_soak(seconds: float) -> None:
    if seconds <= 0:
        return
    n = os.cpu_count() or 1
    print(f"Heat soak: {n} logical CPUs busy for {seconds:.0f} s, so timing starts at sustained speed")
    with ProcessPoolExecutor(max_workers=n) as pool:
        list(pool.map(_spin, [seconds] * n))


def raster_cells(path: Path) -> int:
    import rasterio
    with rasterio.open(path) as src:
        return src.width * src.height


class Runner:
    def __init__(self, args, cfg: dict, out: Path, warm_reps: dict, cold_reps: dict):
        self.args, self.cfg, self.out = args, cfg, out
        self.warm_reps, self.cold_reps = warm_reps, cold_reps
        self.config_path = out / "bench_config.resolved.json"
        self.config_path.write_text(json.dumps(cfg, indent=2))
        (out / "logs").mkdir()
        (out / "jobs").mkdir()
        Path(cfg["scratch_dir"]).mkdir(parents=True, exist_ok=True)
        self.results = (out / "results.jsonl").open("a", encoding="utf-8")
        self.tools = {name: TOOLS[name](cfg) for name in args.tools}
        self.block_count = 0

    def files(self, tool: str, megabasin: int) -> list[Path]:
        return self.tools[tool].data_files(megabasin)

    def write(self, record: dict) -> None:
        self.results.write(json.dumps(record) + "\n")
        self.results.flush()

    def run_worker(self, tool: str, megabasin: int, outlets: list[dict], warmup: bool,
                   tags: dict, timeout_s: float) -> None:
        self.block_count += 1
        block = f"{self.block_count:04d}_{tags['scenario']}_{tool}_{megabasin}"
        job = self.out / "jobs" / f"{block}.json"
        job.write_text(json.dumps(outlets))
        cmd = [sys.executable, str(HARNESS / "worker.py"), "--tool", tool,
               "--config", str(self.config_path), "--megabasin", str(megabasin), "--outlets", str(job)]
        if warmup:
            cmd.append("--warmup")
        base = {**tags, "tool": tool, "megabasin": megabasin, "block": block}
        done_at = {}
        with (self.out / "logs" / f"{block}.log").open("w", encoding="utf-8") as log:
            t0 = perf_counter()
            proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=log, text=True,
                                    bufsize=1, cwd=self.cfg["scratch_dir"])
            timed_out = threading.Event()

            def kill():
                timed_out.set()
                proc.kill()
            timer = threading.Timer(timeout_s, kill)
            timer.start()
            try:
                for line in proc.stdout:
                    if line.startswith("@@DONE "):
                        done_at[int(line.split()[1])] = perf_counter() - t0
                    elif line.startswith("@@RESULT "):
                        record = {**base, **json.loads(line[len("@@RESULT "):])}
                        if record["kind"] == "outlet":
                            record["wall_since_launch_s"] = done_at.get(record["order"])
                            self.report(record)
                        elif record["kind"] == "setup" and record["status"] != "ok":
                            print(f"    !! setup failed{' (out of memory)' if record.get('out_of_memory') else ''}: "
                                  f"{record.get('error', '')[:120]}")
                        self.write(record)
                    else:
                        log.write(line)
                proc.wait()
            finally:
                timer.cancel()
        if proc.returncode != 0 or timed_out.is_set():
            self.write({**base, "kind": "block_failed", "returncode": proc.returncode,
                        "timed_out": timed_out.is_set(), "elapsed_s": perf_counter() - t0})
            print(f"    !! {block} failed (return code {proc.returncode}"
                  f"{', timed out' if timed_out.is_set() else ''}); see logs/{block}.log")

    @staticmethod
    def report(r: dict) -> None:
        flag = " (warm-up)" if r.get("warmup") else ""
        status = "" if r["status"] == "ok" else f"  {r['status'].upper()}: {r.get('error', '')[:120]}"
        wall = f", {r['wall_since_launch_s']:.2f} s from launch" if r["scenario"] == "cold" else ""
        paging = (f", PAGED (out {r.get('system_paged_out_mb') or 0:,.0f} MB, "
                  f"in {r.get('system_paged_in_mb') or 0:,.0f} MB)" if looks_paged(r) else "")
        print(f"    {r['tool']:<10} {r['id']:>8}  {r['total_s']:8.2f} s{wall}{paging}{flag}{status}")

    @staticmethod
    def prewarm(paths) -> None:
        """Read files end to end so they are in the file cache (not timed)."""
        for p in paths:
            with open(p, "rb", buffering=0) as f:
                while f.read(16 << 20):
                    pass

    def warm(self, outlets, rng: random.Random) -> None:
        # Each block re-reads its own data files first: a previous block's
        # large allocations (pysheds peaks at ~24 GB on the Amazon) can push
        # them out of the cache, and the warm scenario promises a warm cache.
        megabasins = sorted({o["megabasin"] for o in outlets})
        total = max(self.warm_reps.values())
        rounds = {t: spread_rounds(n, total) for t, n in self.warm_reps.items() if n > 0}
        for rnd in range(total):
            blocks = [(t, mb) for t in self.tools if rnd in rounds.get(t, ()) for mb in megabasins]
            rng.shuffle(blocks)
            for tool, mb in blocks:
                batch = [o for o in outlets if o["megabasin"] == mb]
                rng.shuffle(batch)
                print(f"[warm round {rnd + 1}/{total}] {tool}, megabasin {mb}")
                self.prewarm(self.files(tool, mb))
                self.run_worker(tool, mb, batch, warmup=True,
                                tags={"scenario": "warm", "round": rnd},
                                timeout_s=self.args.block_timeout)

    def cold(self, outlets, rng: random.Random) -> dict:
        megabasins = sorted({o["megabasin"] for o in outlets})
        candidates = sorted({p for t in self.tools for mb in megabasins for p in self.files(t, mb)},
                            key=lambda p: p.stat().st_size, reverse=True)
        calibration = winperf.calibrate(candidates[0])
        print(f"Cache purge calibration on {candidates[0].name}: warm {calibration['warm_us']:.0f} µs, "
              f"cold {calibration['cold_us']:.0f} µs per random 4 KiB read")
        if calibration["ratio"] < 3:
            print("  WARNING: cold and warm reads are hard to tell apart on this storage; "
                  "purge checks are unreliable")
        total = max(self.cold_reps.values())
        reps = {t: spread_rounds(n, total) for t, n in self.cold_reps.items() if n > 0}
        for rep in range(total):
            items = [(t, o) for t in self.tools if rep in reps.get(t, ()) for o in outlets]
            rng.shuffle(items)
            for i, (tool, outlet) in enumerate(items, 1):
                checks = [winperf.purge_and_verify(p, calibration["threshold_us"])
                          for p in self.files(tool, outlet["megabasin"])]
                purge_ok = all(c["ok"] for c in checks)
                if not purge_ok:
                    print(f"    WARNING: purge did not take for "
                          f"{[Path(c['file']).name for c in checks if not c['ok']]} "
                          f"(is another program holding the file open?)")
                print(f"[cold rep {rep + 1}/{total}, {i}/{len(items)}] {tool}, outlet {outlet['id']}")
                self.run_worker(tool, outlet["megabasin"], [outlet], warmup=False,
                                tags={"scenario": "cold", "rep": rep, "purge_ok": purge_ok,
                                      "purge_checks": checks},
                                timeout_s=self.args.cold_timeout)
        return calibration


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--config", type=Path, required=True, help="bench_config.json")
    p.add_argument("--outlets", type=Path, required=True, help="CSV from prepare_outlets.py")
    p.add_argument("--tools", nargs="+", default=list(TOOLS), choices=list(TOOLS))
    p.add_argument("--scenarios", nargs="+", default=["warm", "cold"], choices=["warm", "cold"])
    p.add_argument("--ids", nargs="+", type=int, help="only these outlet ids")
    p.add_argument("--warm-rounds", nargs="+", metavar="N|TOOL=N",
                   help="warm rounds, for every tool or per tool (default: config, else 5)")
    p.add_argument("--cold-reps", nargs="+", metavar="N|TOOL=N",
                   help="cold repetitions, for every tool or per tool (default: config, else 3)")
    p.add_argument("--seed", type=int, default=2026)
    p.add_argument("--heat-soak", type=float, default=120, help="seconds of full CPU load first (0: none)")
    p.add_argument("--block-timeout", type=float, default=7200, help="seconds per warm block")
    p.add_argument("--cold-timeout", type=float, default=3600, help="seconds per cold run")
    p.add_argument("--quick", action="store_true",
                   help="smoke test: the two outlets with the fewest upstream cells (or --ids), "
                        "1 warm round, 1 cold rep, no heat soak")
    p.add_argument("--label", default="", help="appended to the results folder name")
    args = p.parse_args()

    cfg = load_config(args.config)
    outlets = load_outlets(args.outlets)
    if args.ids:
        outlets = [o for o in outlets if o["id"] in set(args.ids)]
    elif args.quick:
        outlets = sorted(outlets, key=lambda o: (o["accum_pixels"] is None, o["accum_pixels"] or 0))[:2]
    if not outlets:
        raise SystemExit("No outlets selected")
    if args.quick:
        args.warm_rounds, args.cold_reps, args.heat_soak = ["1"], ["1"], 0
        args.label = args.label or "quick"
    warm_reps = resolve_reps(cfg.get("warm_rounds"), args.warm_rounds, 5, args.tools)
    cold_reps = resolve_reps(cfg.get("cold_reps"), args.cold_reps, 3, args.tools)

    stamp = datetime.now().strftime("%Y-%m-%d_%H%M")
    out = args.config.resolve().parent / "results" / (stamp + (f"_{args.label}" if args.label else ""))
    out.mkdir(parents=True)
    runner = Runner(args, cfg, out, warm_reps, cold_reps)
    rng = random.Random(args.seed)

    megabasins = sorted({o["megabasin"] for o in outlets})
    all_files = sorted({p for t in runner.tools for mb in megabasins for p in runner.files(t, mb)})
    missing = [str(p) for p in all_files if not p.exists()]
    if missing:
        raise SystemExit(f"Missing data files: {missing}")

    print(f"{len(outlets)} outlets in {len(megabasins)} megabasins. Repetitions: warm {warm_reps}, "
          f"cold {cold_reps}")
    print("Collecting machine information")
    meta = machine_info.collect(all_files + [Path(cfg["scratch_dir"])], REPO,
                                cfg.get("mpiexec", "mpiexec"), cfg.get("gagewatershed", "GageWatershed"))
    cells = {mb: raster_cells(Path(cfg["pysheds_fdir"].format(mb=mb))) for mb in megabasins}
    estimates = {t: {mb: BYTES_PER_CELL[t] * n / 2**30 for mb, n in cells.items()}
                 for t in runner.tools if t in BYTES_PER_CELL}
    meta.update(arguments={k: (str(v) if isinstance(v, Path) else v) for k, v in vars(args).items()},
                config=cfg, outlets=outlets, data_files=machine_info.file_inventory(all_files),
                repetitions={"warm": warm_reps, "cold": cold_reps}, raster_cells=cells,
                memory_estimate_gb=estimates)
    if not meta["on_ac_power"]:
        print("WARNING: not on mains power; laptops throttle on battery")
    av = meta.get("antivirus") or {}
    if av.get("RealTimeProtectionEnabled"):
        if av.get("exclusions_readable"):
            missing = [f for f, excluded in av["data_folders_excluded"].items() if not excluded]
            print("Defender real-time protection is on; "
                  + (f"these folders are NOT excluded: {missing}" if missing else
                     "all data folders are excluded"))
        else:
            print("Defender real-time protection is on. Windows shows its exclusions only to "
                  "administrators, so they are not recorded; note them yourself (e.g. with --label)")
    available_gb = meta["memory_mb"]["available_mb"] / 1024
    for tool, by_mb in estimates.items():
        over = {mb: gb for mb, gb in by_mb.items() if gb > available_gb}
        if over:
            print(f"WARNING: {available_gb:.0f} GB of RAM free, but {tool} probably needs more in "
                  f"megabasins {', '.join(f'{mb} (~{gb:.0f} GB)' for mb, gb in over.items())}. "
                  f"Those runs will page to disk or fail; summarize.py marks them.")
    (out / "metadata.json").write_text(json.dumps(meta, indent=2, default=str))

    if not winperf.prevent_idle_sleep():
        print("WARNING: could not stop Windows from idle-sleeping during the run")
    started = perf_counter()
    heat_soak(args.heat_soak)
    if "warm" in args.scenarios:
        runner.warm(outlets, rng)
    if "cold" in args.scenarios:
        meta["purge_calibration"] = runner.cold(outlets, rng)
    meta["elapsed_s"] = perf_counter() - started
    (out / "metadata.json").write_text(json.dumps(meta, indent=2, default=str))
    print(f"Done in {meta['elapsed_s'] / 60:.1f} min. Results in {out}")
    print(f"Summarize with:  python \"{HARNESS / 'summarize.py'}\" \"{out}\"")
    return 0


if __name__ == "__main__":
    sys.exit(main())
