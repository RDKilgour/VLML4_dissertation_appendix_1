"""This is the actual orchestrator .py file to run for one CHESS-SCAPE (scenario, member) combo & generate outputs.
N.b. This has been made resume-safe in case of an issue during a run, so it'll skip completed years.
"""
import argparse
import shutil
import subprocess
import sys
import time
from pathlib import Path


# Establishing the project root for file access, read & write etc.
PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT / "prep"))
from prep_chess_scape_inputs import build_growing_year  # noqa: E402

DRIVER_R = PROJECT_ROOT / "drivers" / "wheat_driver_scape.R"
OUT_ROOT = PROJECT_ROOT / "data" / "outputs" / "wheat_yields"
INPUT_ROOT = PROJECT_ROOT / "data" / "derived" / "chess_scape_inputs"

SHARED_FIRST_YEAR, SHARED_LAST_YEAR = 1982, 2010
FIRST_YEAR = 1982
LAST_YEAR = 2079

# No-CO2 runs are sensitivity runs & deliberately written to own directory ensure no mix up in analysis.
NO_CO2 = False

# Parameter for harvest day, same treatment as No-CO2 above wrt directory
HARVEST_JDAY = None

# Tags runs per the above, so can't rewrite over non-sensitivity version for same scenario/member combo.
def run_tag():
    tag = ""
    if NO_CO2:
        tag += "_noco2"
    if HARVEST_JDAY is not None:
        tag += f"_hj{HARVEST_JDAY}"
    return tag

# Functions to generate output paths & req directories
def scenario_dir(scenario):
    return f"{scenario}{run_tag()}"


def output_path(scenario, member, year):
    return OUT_ROOT / scenario_dir(scenario) / member / f"wheat_yield_gy{year}.nc"

# This is the main function to run 1 year. Includes some error handling & skips pre-existing years.
# Quite a few print statements in here but they are useful for the 100-year runs & identifying any issues.
def run_one_year(scenario, member, year, keep_inputs):
    out_path = output_path(scenario, member, year)
    if out_path.exists():
        print(f"[{scenario}/{member}/{year}] SKIP — output already exists")
        return "skipped"

    try:
        input_path = build_growing_year(
            scenario, member, year, verbose=True,
            out_suffix=run_tag(),
        )
    except FileNotFoundError as e:
        print(f"[{scenario}/{member}/{year}] SKIP — missing source data: {e}", file=sys.stderr)
        return "skipped_missing_data"
    except AssertionError as e:
        print(f"[{scenario}/{member}/{year}] FAILED at prep_chess_scape_inputs.build_growing_year: {e}",
              file=sys.stderr)
        sys.exit(1)

    r_cmd = ["Rscript", str(DRIVER_R), str(input_path), str(out_path)]
    if NO_CO2:
        r_cmd.append("noco2")
    if HARVEST_JDAY is not None:
        r_cmd.append(f"harvest={HARVEST_JDAY}")
    result = subprocess.run(
        r_cmd, cwd=str(PROJECT_ROOT), capture_output=True, text=True,
    )
    print(result.stdout)
    if result.returncode != 0:
        print(f"[{scenario}/{member}/{year}] FAILED — wheat_driver_scape.R exited with code {result.returncode}",
              file=sys.stderr)
        print(result.stderr, file=sys.stderr)
        print(f"\n[{scenario}/{member}] Stopping - fix & rerun")
        sys.exit(1)

    if not keep_inputs and input_path.exists():
        input_path.unlink()
        print(f"[{scenario}/{member}/{year}] Deleted {input_path.name} (regenerable, pass --keep-inputs to retain)")

    return "completed"

#B ecause everything up to 2010 is shared between rcp85,60,45, this just copies those outputs to prevent needless model runs when 
# running the wheat model for RCP60 and 45.
def reuse_shared_years(scenario, member):
    """Copy 1982-2010 outputs relevant member's rcp85 run for rcp60 or 45."""
    assert scenario in ("rcp45", "rcp60")
    src_dir = OUT_ROOT / "rcp85" / member
    dst_dir = OUT_ROOT / scenario / member
    dst_dir.mkdir(parents=True, exist_ok=True)

    missing = []
    for year in range(SHARED_FIRST_YEAR, SHARED_LAST_YEAR + 1):
        src = src_dir / f"wheat_yield_gy{year}.nc"
        if not src.exists():
            missing.append(year)
    if missing:
        print(f"Problem: rcp85/{member} missing shared-period outputs for years {missing}. ", file=sys.stderr)
        sys.exit(1)

    n_copied, n_skipped = 0, 0
    for year in range(SHARED_FIRST_YEAR, SHARED_LAST_YEAR + 1):
        src = src_dir / f"wheat_yield_gy{year}.nc"
        dst = dst_dir / f"wheat_yield_gy{year}.nc"
        if dst.exists():
            n_skipped += 1
            continue
        shutil.copy2(src, dst)
        n_copied += 1
    print(f"[{scenario}/{member}] 1982-2010: copied {n_copied}, skipped {n_skipped}")

# Set the args for the run & parse them. N.b. can force it to run rcp45 and 60 for shared years.
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--scenario", required=True, choices=["rcp85", "rcp45", "rcp60"])
    parser.add_argument("--member", required=True, choices=["01", "04", "06", "15"])
    parser.add_argument("--years", type=int, nargs="+", help="Specific growing years (overrides --start/--end)")
    parser.add_argument("--start", type=int, default=None)
    parser.add_argument("--end", type=int, default=None)
    parser.add_argument("--keep-inputs", action="store_true")
    parser.add_argument("--skip-shared-reuse", action="store_true")
    parser.add_argument("--harvest-jday", type=int, default=None)
    parser.add_argument("--no-co2", action="store_true")
    args = parser.parse_args()

    global NO_CO2, HARVEST_JDAY
    NO_CO2 = args.no_co2
    HARVEST_JDAY = args.harvest_jday
    if HARVEST_JDAY is not None:
        print(f"Harvest date sensitivity run (HarvestJday={HARVEST_JDAY})")
        if args.scenario in ("rcp45", "rcp60") and not args.skip_shared_reuse:
            args.skip_shared_reuse = True
            print("    (shared-period reuse disabled — the rcp85 source tree used HarvestJday=243.)\n")
    if NO_CO2:
        print("No-CO2 sensitivity run")
        if not args.skip_shared_reuse:
            # The 1982-2010 reuse copies from the production rcp85 tree, which
            # was run with CO2 on. This forces a re-run with NoC02 so it's correct. 
            args.skip_shared_reuse = True
            
    if args.years:
        years = args.years
    else:
        if args.scenario == "rcp85" or NO_CO2:
            # Forces correct treatement re re-use of years between RCPs.
            default_start, default_end = FIRST_YEAR, LAST_YEAR
        else:
            default_start, default_end = SHARED_LAST_YEAR + 1, LAST_YEAR
        start = args.start if args.start is not None else default_start
        end = args.end if args.end is not None else default_end
        years = list(range(start, end + 1))

    print(f"CHESS-SCAPE run: {args.scenario}/{args.member}, "
          f"{len(years)} growing year(s) ({years[0]}-{years[-1]}) \n")

    if args.scenario in ("rcp45", "rcp60") and not args.skip_shared_reuse:
        reuse_shared_years(args.scenario, args.member)
        years = [y for y in years if y > SHARED_LAST_YEAR]

    t_start = time.time()
    counts = {"completed": 0, "skipped": 0, "skipped_missing_data": 0}
    for year in years:
        status = run_one_year(args.scenario, args.member, year, args.keep_inputs)
        counts[status] = counts.get(status, 0) + 1
        print()

    total_elapsed = time.time() - t_start
    print(f"=== Done: {args.scenario}/{args.member} — "
          f"{counts.get('completed', 0)} completed, {counts.get('skipped', 0)} skipped, "
          f"{counts.get('skipped_missing_data', 0)} skipped (missing data), "
          f"in {total_elapsed / 60:.1f} min ===")


if __name__ == "__main__":
    main()
