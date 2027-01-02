#!/usr/bin/env python3
"""Full-size regression test of metaGT on one benchmark dataset (after IsoQuant's isoquant_tests/github/run_pipeline.py).

Usage: run_pipeline.py <config.yaml> -o <output_base> [--skip-run] [--skip-eval] [--keep-work] [--update-baselines]

1. Runs the pipeline from this checkout in <output_base>/<name>/ (results/ and work/ inside; the folder is wiped
   first): nextflow run <repo> -profile <profile> -c configs/selfhosted.config --input <samplesheet> <nextflow_options>.
   NXF_VER and NXF_CONDA_CACHEDIR come from the environment (the workflow sets them).
2. Scores it with evaluate_v2.py <dataset> (writes eval.json; needs the eval env, see evaluate_v2.py).
3. Checks that every file under `check_output_files` exists in results/ and that every metric under `baselines:` is
   within ±tolerance of the run's value. As in IsoQuant the check is two-sided: a clear improvement also fails until
   the baseline is updated, so every change in results is seen and acknowledged in the commit that updates it.
   Performance metrics (performance.*) are the exception: they are checked one-sided, so only an increase beyond the
   tolerance fails. CPU time swings with the host's load (with identical results, Medium20 took 5.5 to 8.1 and
   Complex32 6.0 to 8.3 CPU-hours), so the configs allow +50% for cpu_hours and +25% for peak memory; a faster run
   with unchanged results is not a regression.
   `tolerance` (relative) is a number, or a mapping from metric names or prefixes to numbers with a `default`; the
   longest matching prefix wins. A baseline of 0 must be met exactly.
4. Writes new_baselines.yaml (the run's values for the listed metrics, plus performance) and report.md, which is
   also appended to $GITHUB_STEP_SUMMARY. With --update-baselines the config's baseline values are rewritten in
   place from this run (only metrics already listed; comments and layout are kept).

Metric names are the eval.json paths with the MetaGT_v2 level dropped: capture.captured_95_pct, misassembly.misassembled,
frame.reverse_only_pct, quant.spearman, quant_vs_featurecounts.spearman_vs_featurecounts, catalogue.metaG_CDS,
performance.cpu_hours, rnaSPAdes.capture.captured_95_pct, ...

Config keys: name, dataset (evaluate_v2.py dataset), samplesheet (relative to the config), profile [conda],
nextflow_options, group [dataset], sample [metaT], eval_threads [16], check_output_files ({group} is replaced),
tolerance [0.01], baselines.
"""
import argparse
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
from enum import IntEnum

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
EVALUATE = os.path.join(HERE, "evaluate_v2.py")
SELFHOSTED_CONFIG = os.path.join(HERE, "configs", "selfhosted.config")


class ExitCode(IntEnum):
    SUCCESS = 0
    CONFIG_ERROR = 1
    PIPELINE_FAILED = 11
    EVALUATION_FAILED = 12
    METRICS_OUT_OF_RANGE = 20
    MISSING_OUTPUT = 21


def log(msg):
    print("[run_pipeline] " + msg, flush=True)


def flatten(d, prefix=""):
    out = {}
    for k, v in d.items():
        key = prefix + str(k)
        if isinstance(v, dict):
            out.update(flatten(v, key + "."))
        elif isinstance(v, (int, float)) and not isinstance(v, bool):
            out[key] = float(v)
    return out


def run_metrics(eval_json):
    """eval.json → {metric name: value}; MetaGT_v2.* is lifted to the top level."""
    with open(eval_json) as fh:
        res = json.load(fh)
    flat = flatten({k: v for k, v in res.items() if k != "MetaGT_v2"})
    flat.update(flatten(res.get("MetaGT_v2", {})))
    return flat


def tolerance_for(name, tol):
    if not isinstance(tol, dict):
        return float(tol)
    best = None
    for k in tol:
        if k != "default" and (name == k or name.startswith(k + ".")) and (best is None or len(k) > len(best)):
            best = k
    return float(tol[best] if best is not None else tol.get("default", 0.01))


def one_sided(name):
    """Performance metrics only fail when they grow: a faster or leaner run is not a regression."""
    return name.startswith("performance.")


def check_metrics(baselines, metrics, tol):
    """Rows (name, baseline, value, tolerance, status); status is ok / out of range / missing."""
    rows = []
    for name, base in flatten(baselines).items():
        t = tolerance_for(name, tol)
        if name not in metrics:
            rows.append((name, base, None, t, "missing"))
            continue
        val = metrics[name]
        if one_sided(name):
            ok = val - base <= abs(base) * t + 1e-9
        else:
            ok = abs(val - base) <= abs(base) * t + 1e-9
        rows.append((name, base, val, t, "ok" if ok else "out of range"))
    return rows


def fmt(v):
    if v is None:
        return "–"
    return "%d" % v if float(v).is_integer() else ("%.4f" % v).rstrip("0")


def report(name, rows, metrics, missing_files, status):
    lines = ["### %s: %s" % (name, status), "", "| Metric | Baseline | Run | Change | Tolerance | |",
             "|---|---|---|---|---|---|"]
    for metric, base, val, t, st in rows:
        change = "–" if val is None else ("%+.2f%%" % (100.0 * (val - base) / base) if base else fmt(val - base))
        mark = {"ok": "✅", "out of range": "❌ out of range", "missing": "❌ missing"}[st]
        bound = ("+%g%%" if one_sided(metric) else "±%g%%") % (100 * t)
        lines.append("| %s | %s | %s | %s | %s | %s |" % (metric, fmt(base), fmt(val), change, bound, mark))
    perf = {k: v for k, v in metrics.items() if k.startswith("performance.")}
    if perf:
        lines += ["", "Performance (not checked unless listed above): " +
                  ", ".join("%s %s" % (k.split(".", 1)[1], fmt(v)) for k, v in sorted(perf.items()))]
    if missing_files:
        lines += ["", "Missing output files: " + ", ".join("`%s`" % f for f in missing_files)]
    return "\n".join(lines) + "\n"


def number(v):
    return int(v) if float(v).is_integer() else round(v, 4)


def nest(flat):
    """{"a.b": 1} → {"a": {"b": 1}}, the layout of the config's baselines block."""
    out = {}
    for key, v in flat.items():
        *parents, leaf = key.split(".")
        d = out
        for p in parents:
            d = d.setdefault(p, {})
        d[leaf] = v
    return out


def update_config(config_file, values):
    """Rewrite `key: number` lines under the top-level `baselines:` block with the run's values (by dotted path)."""
    with open(config_file) as fh:
        lines = fh.readlines()
    leaf = re.compile(r"^(\s*)([\w.]+):(\s*)(-?[0-9.eE+-]+)(\s*(#.*)?)$")
    section = re.compile(r"^(\s*)([\w.]+):\s*(#.*)?$")
    in_block, stack, changed = False, [], 0
    for i, line in enumerate(lines):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        indent = len(line) - len(line.lstrip())
        if indent == 0:
            in_block = line.startswith("baselines:")
            stack = []
            continue
        if not in_block:
            continue
        stack = [(ind, key) for ind, key in stack if ind < indent]
        m = leaf.match(line.rstrip("\n"))
        if m:
            key = ".".join([k for _, k in stack] + [m.group(2)])
            if key in values:
                lines[i] = "%s%s:%s%s%s\n" % (m.group(1), m.group(2), m.group(3) or " ", number(values[key]),
                                              m.group(5) or "")
                changed += 1
            continue
        m = section.match(line.rstrip("\n"))
        if m:
            stack.append((indent, m.group(2)))
    with open(config_file, "w") as fh:
        fh.writelines(lines)
    return changed


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("config_file")
    ap.add_argument("-o", "--output", required=True, help="output base; the run goes to <output>/<name>")
    ap.add_argument("--skip-run", action="store_true", help="score and check an existing run in <output>/<name>")
    ap.add_argument("--skip-eval", action="store_true", help="only check an existing <output>/<name>/eval.json")
    ap.add_argument("--keep-work", action="store_true", help="keep the Nextflow work directory after a passing run")
    ap.add_argument("--update-baselines", action="store_true",
                    help="rewrite the config's baseline values from this run")
    a = ap.parse_args()

    config_file = os.path.abspath(a.config_file)
    with open(config_file) as fh:
        cfg = yaml.safe_load(fh)
    for k in ("name", "dataset", "samplesheet"):
        if k not in cfg:
            log("config error: '%s' is not set in %s" % (k, config_file))
            return ExitCode.CONFIG_ERROR
    name = cfg["name"]
    group = cfg.get("group", cfg["dataset"])
    run_dir = os.path.join(os.path.abspath(a.output), name)
    eval_json = os.path.join(run_dir, "eval.json")

    if not (a.skip_run or a.skip_eval):
        if os.path.exists(run_dir):
            log("removing the previous run in " + run_dir)
            shutil.rmtree(run_dir)
        os.makedirs(run_dir)
        samplesheet = os.path.join(os.path.dirname(config_file), cfg["samplesheet"])
        cmd = (["nextflow", "run", REPO, "-profile", cfg.get("profile", "conda"), "-c", SELFHOSTED_CONFIG,
                "--input", samplesheet, "--outdir", "results", "-w", "work", "-ansi-log", "false"]
               + shlex.split(cfg.get("nextflow_options", "")))
        log("NXF_VER=%s; in %s: %s" % (os.environ.get("NXF_VER", "(default)"), run_dir, " ".join(cmd)))
        rc = subprocess.run(cmd, cwd=run_dir).returncode
        if rc != 0:
            log("pipeline failed with exit status %d (log: %s/.nextflow.log)" % (rc, run_dir))
            return ExitCode.PIPELINE_FAILED

    if not a.skip_eval:
        cmd = [sys.executable, EVALUATE, cfg["dataset"], run_dir, "--group", group,
               "--sample", cfg.get("sample", "metaT"), "--threads", str(cfg.get("eval_threads", 16))]
        log("scoring: " + " ".join(cmd))
        # the evaluator's tools (minimap2, featureCounts) sit next to the interpreter of the eval env
        env = dict(os.environ, PATH=os.path.dirname(sys.executable) + os.pathsep + os.environ.get("PATH", ""))
        rc = subprocess.run(cmd, env=env).returncode
        if rc != 0:
            log("evaluation failed with exit status %d" % rc)
            return ExitCode.EVALUATION_FAILED

    metrics = run_metrics(eval_json)
    baselines = cfg.get("baselines") or {}
    rows = check_metrics(baselines, metrics, cfg.get("tolerance", 0.01))
    missing_files = [f.format(group=group) for f in cfg.get("check_output_files", [])
                     if not os.path.exists(os.path.join(run_dir, "results", f.format(group=group)))]
    failed = [r for r in rows if r[4] != "ok"]
    status = "passed" if not failed and not missing_files else "FAILED"
    for metric, base, val, t, st in rows:
        log("%-55s baseline %-10s run %-10s ±%g%%  %s" % (metric, fmt(base), fmt(val), 100 * t, st))
    for f in missing_files:
        log("missing output file: results/" + f)

    new = {k: number(metrics[k]) for k in flatten(baselines) if k in metrics}
    new.update({k: number(v) for k, v in metrics.items() if k.startswith("performance.")})
    with open(os.path.join(run_dir, "new_baselines.yaml"), "w") as fh:
        yaml.safe_dump({"baselines": nest(new)}, fh, sort_keys=False)
    text = report(name, rows, metrics, missing_files, status)
    with open(os.path.join(run_dir, "report.md"), "w") as fh:
        fh.write(text)
    if os.environ.get("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a") as fh:
            fh.write(text + "\n")
    if a.update_baselines:
        log("updated %d baseline values in %s" % (update_config(config_file, metrics), config_file))

    log("%s: %s (%s)" % (name, status, run_dir))
    if failed:
        return ExitCode.METRICS_OUT_OF_RANGE
    if missing_files:
        return ExitCode.MISSING_OUTPUT
    if not (a.keep_work or a.skip_run or a.skip_eval) and os.path.isdir(os.path.join(run_dir, "work")):
        shutil.rmtree(os.path.join(run_dir, "work"))
    return ExitCode.SUCCESS


if __name__ == "__main__":
    sys.exit(main())
