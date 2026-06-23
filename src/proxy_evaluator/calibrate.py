"""Calibration tools: compare local evaluator scores with Kattis submissions.

Important limitation discovered during calibration of submission 19823138:
Kattis only exposes *group-level* scores for this contest, not per-testcase
numeric scores. The Sample group reports Accepted/Wrong Answer only; the
Secret group (cases 2-7) reports a single combined score. Therefore the
local proxy can be calibrated with:

  * Invariants that must hold on every case (passthrough -> SSIM 1.0).
  * The Sample case (data/1.in / 1.ans) -> accepted and SSIM >= 0.9.
  * The Secret group average score, if local outputs for cases 2-7 are
    available, against the published Kattis group score.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, Any, List, Optional

import numpy as np

# Reuse evaluator
from .evaluator import evaluate
from .mesh import load_obj, save_obj


KATTIS_BASE = "https://imc2.kattis.com"
LOGIN_URL = f"{KATTIS_BASE}/login"
SUBMISSIONS_URL = f"{KATTIS_BASE}/contests/imc2-2/submissions"


def _get_credentials():
    user = os.environ.get("KATTIS_USER")
    password = os.environ.get("KATTIS_PASS")
    if not user or not password:
        raise RuntimeError("Set KATTIS_USER and KATTIS_PASS environment variables")
    return user, password


# ---------------------------------------------------------------------------
# Kattis networking via curl (matches submit_one.sh)
# ---------------------------------------------------------------------------

def _curl_login_and_get_cookie(user: str, password: str) -> str:
    """Login with curl and return path to a temporary cookie jar."""
    cookie_jar = tempfile.NamedTemporaryFile(delete=False, suffix=".txt")
    cookie_jar.close()

    # Get CSRF token. Explicit UTF-8 decoding avoids Windows default gbk issues.
    csrf_output = subprocess.run(
        ["curl", "-s", "-c", cookie_jar.name, f"{KATTIS_BASE}/login"],
        capture_output=True, check=True,
    )
    csrf_text = csrf_output.stdout.decode("utf-8", errors="replace")
    csrf_match = re.search(r'name="csrf_token" value="([^"]+)"', csrf_text)
    if not csrf_match:
        raise RuntimeError("Cannot find CSRF token on Kattis login page")
    csrf = csrf_match.group(1)

    # Login POST; discard body to avoid /dev/null on Windows.
    # Kattis returns 302 on successful login (redirect to /) and 200 on failure.
    devnull = "NUL" if os.name == "nt" else "/dev/null"
    login_result = subprocess.run(
        [
            "curl", "-s", "-b", cookie_jar.name, "-c", cookie_jar.name,
            "-X", "POST", f"{KATTIS_BASE}/login",
            "--data-urlencode", f"csrf_token={csrf}",
            "--data-urlencode", f"user={user}",
            "--data-urlencode", f"password={password}",
            "-o", devnull, "-w", "%{http_code}",
        ],
        capture_output=True, text=True, check=True,
    )
    http_code = login_result.stdout.strip()
    if http_code not in ("200", "302"):
        raise RuntimeError(f"Kattis login failed: HTTP {http_code}")

    return cookie_jar.name


def _fetch_with_cookie(url: str, cookie_jar: str) -> str:
    """Fetch a URL using the provided curl cookie jar."""
    result = subprocess.run(
        ["curl", "-s", "-b", cookie_jar, url],
        capture_output=True, check=True,
    )
    return result.stdout.decode("utf-8", errors="replace")


def _parse_testcase_statuses(html: str) -> List[Dict[str, Any]]:
    """Parse per-testcase accepted/rejected markers from title attributes.

    Returns a list like [{"case": 1, "status": "Accepted"}, ...].
    """
    cases = []
    pattern = re.compile(r'title="Test case (\d+)/(\d+): ([^"]+)"')
    for match in pattern.finditer(html):
        case_no = int(match.group(1))
        status = match.group(3).strip()
        cases.append({"case": case_no, "status": status})
    # Deduplicate while preserving order
    seen = set()
    unique = []
    for c in cases:
        if c["case"] not in seen:
            seen.add(c["case"])
            unique.append(c)
    return sorted(unique, key=lambda x: x["case"])


def _parse_test_groups(html: str) -> List[Dict[str, Any]]:
    """Parse Sample/Secret group structure and scores.

    Returns a list like:
        [{"name": "Sample", "status": "Accepted", "score": None,
          "cases": [1]},
         {"name": "Secret", "status": "Accepted", "score": 76.138368,
          "cases": [2, 3, 4, 5, 6, 7]}]
    """
    # Isolate the testgroups list so we do not match stray status divs.
    list_match = re.search(
        r'<ul class="testgroups-list">(.*?)</ul>',
        html, re.DOTALL,
    )
    if not list_match:
        return []

    groups = []
    # Split by top-level <li> ... </li> within the list.
    for block in re.findall(r'<li>(.*?)</li>', list_match.group(1), re.DOTALL):
        header_match = re.search(
            r'<span class="judgement-group-header">(.*?)</span>',
            block,
        )
        if not header_match:
            continue
        name = header_match.group(1).strip()

        # Group status: Accepted / Wrong Answer. Look for the first status
        # div inside this group's judgement-group block.
        status_match = re.search(
            r'<div class="judgement-group">.*?<div class="status[^"]*">.*?<span>([^<]+)</span>',
            block, re.DOTALL,
        )
        status = status_match.group(1).strip() if status_match else "Unknown"

        # Group score, e.g. (76.138368/100)
        score_match = re.search(r'\(([\d.]+)/100\)', block)
        score = float(score_match.group(1)) if score_match else None

        # Cases belonging to this group from testcase title attributes
        cases = sorted({
            int(m.group(1))
            for m in re.finditer(r'title="Test case (\d+)/(\d+):', block)
        })

        groups.append({
            "name": name,
            "status": status,
            "score": score,
            "cases": cases,
        })
    return groups


def fetch_submission(submission_id: int | str) -> Dict[str, Any]:
    """Fetch Kattis submission details using curl."""
    user, password = _get_credentials()
    cookie_jar = _curl_login_and_get_cookie(user, password)
    try:
        url = f"{KATTIS_BASE}/contests/imc2-2/submissions/{submission_id}"
        html = _fetch_with_cookie(url, cookie_jar)

        info: Dict[str, Any] = {"submission_id": str(submission_id)}

        # Overall status from the main judge table, e.g. "Accepted (76.138368)"
        overall_match = re.search(
            r'<div class="status[^"]*">.*?<span>([^<]+)</span>',
            html, re.DOTALL,
        )
        overall = overall_match.group(1).strip() if overall_match else "Unknown"
        info["status"] = overall

        # Overall score, either from the status text or from group scores
        score_in_status = re.search(r'[\d.]+', overall)
        if score_in_status:
            info["score"] = float(score_in_status.group(0))
        else:
            info["score"] = None

        info["test_case_statuses"] = _parse_testcase_statuses(html)
        info["groups"] = _parse_test_groups(html)

        # Fill legacy field for callers that expect per-case scores.
        # Since Kattis does not expose them, we leave it empty and rely on groups.
        info["test_case_scores"] = []

        rt_match = re.search(r'(\d+\.\d+)\s*s', html)
        if rt_match:
            info["runtime"] = float(rt_match.group(1))

        return info
    finally:
        Path(cookie_jar).unlink(missing_ok=True)


def fetch_recent_submissions(limit: int = 20) -> List[Dict[str, Any]]:
    """Fetch recent submissions for the current user using curl."""
    user, password = _get_credentials()
    cookie_jar = _curl_login_and_get_cookie(user, password)
    try:
        html = _fetch_with_cookie(SUBMISSIONS_URL, cookie_jar)

        results = []
        rows = re.findall(
            r'<a[^>]*href="/contests/imc2-2/submissions/(\d+)"[^>]*>([^<]+)</a>',
            html,
        )
        seen = set()
        for sid, _ in rows:
            if sid in seen:
                continue
            seen.add(sid)
            info = {"submission_id": sid}
            row_match = re.search(
                rf'<a[^>]*href="/contests/imc2-2/submissions/{sid}".*?</tr>',
                html,
                re.DOTALL,
            )
            if row_match:
                row = row_match.group(0)
                status_match = re.search(
                    r'<span[^>]*class="[^"]*status[^"]*"[^>]*>([^<]+)<', row
                )
                info["status"] = status_match.group(1).strip() if status_match else "Unknown"
                score_match = re.search(r'data-score="([^"]*)"', row)
                if score_match and score_match.group(1):
                    info["score"] = float(score_match.group(1))
            results.append(info)
            if len(results) >= limit:
                break

        return results
    finally:
        Path(cookie_jar).unlink(missing_ok=True)


# ---------------------------------------------------------------------------
# Running solvers locally
# ---------------------------------------------------------------------------

def run_solver_on_case(solver_path: str, original_path: str, output_path: str) -> None:
    """Run a compiled solver binary on one input file and write output."""
    with open(original_path, "rb") as fin, open(output_path, "wb") as fout:
        subprocess.run([solver_path], stdin=fin, stdout=fout, check=True)


def compile_solver(source_path: str, output_path: str) -> None:
    """Compile a C++ solver using the same flags as the submission pipeline."""
    src_dir = Path(source_path).parent
    cmd = [
        "g++", "-std=c++11", "-O3",
        "-o", str(output_path), str(source_path),
        str(src_dir / "simplifier.cpp"),
    ]
    subprocess.run(cmd, check=True)


def evaluate_solver(solver_source: str,
                    cases: Dict[int, str],
                    mode: str = "strict",
                    ssim_mode: str = "gaussian",
                    keep_outputs: Optional[str] = None,
                    verbose: bool = True) -> Dict[int, Dict[str, Any]]:
    """Compile solver, run on each case, evaluate locally.

    Parameters
    ----------
    solver_source : path to qem_v*.cpp
    cases : dict mapping case number -> original input file path
    mode, ssim_mode : passed to evaluate()
    keep_outputs : optional directory to write solver outputs

    Returns
    -------
    dict mapping case number -> evaluation result
    """
    src_path = Path(solver_source).resolve()
    exe_path = Path(tempfile.gettempdir()) / f"{src_path.stem}_calib.exe"
    compile_solver(str(src_path), str(exe_path))

    results = {}
    for case_no, original_path in sorted(cases.items()):
        if keep_outputs:
            out_dir = Path(keep_outputs)
            out_dir.mkdir(parents=True, exist_ok=True)
            output_path = out_dir / f"case{case_no}.out"
        else:
            output_path = Path(tempfile.gettempdir()) / f"case{case_no}_{src_path.stem}.out"

        run_solver_on_case(str(exe_path), original_path, str(output_path))
        result = evaluate(original_path, str(output_path), mode=mode, ssim_mode=ssim_mode, verbose=False)
        # Attach ssim_mode to the result so calibration logs know which mode was used.
        result["ssim_mode"] = ssim_mode
        results[case_no] = result
        if verbose:
            print(f"Case {case_no}: valid={result['is_valid']} ssim={result['final_ssim']:.6f} "
                  f"score={result['score']:.4f} -> {output_path}")

    exe_path.unlink(missing_ok=True)
    return results


# ---------------------------------------------------------------------------
# Calibration
# ---------------------------------------------------------------------------

def compare_submission(submission_id: int | str,
                       test_cases: Dict[int, Dict[str, Any]],
                       mode: str = "strict",
                       ssim_mode: str = "gaussian",
                       verbose: bool = True) -> Dict[str, Any]:
    """Compare local evaluation against a Kattis submission.

    test_cases maps case number -> {"original": path, "simplified": path}

    Because Kattis only exposes group-level scores, this function:
      * Checks Sample cases against their Accepted/Wrong Answer status.
      * Averages local scores over the Secret group cases (if provided)
        and compares that average to the Kattis Secret group score.
    """
    kattis = fetch_submission(submission_id)
    groups = kattis.get("groups", [])
    group_by_case: Dict[int, Dict[str, Any]] = {}
    for g in groups:
        for c in g.get("cases", []):
            group_by_case[c] = g

    local_results = []
    secret_local_scores = []
    secret_case_numbers = []

    for case_no in sorted(test_cases.keys()):
        paths = test_cases[case_no]
        local = evaluate(
            paths["original"], paths["simplified"],
            mode=mode, ssim_mode=ssim_mode, verbose=False,
        )

        group = group_by_case.get(case_no)
        group_name = group["name"] if group else "Unknown"
        kattis_status = group["status"] if group else "Unknown"

        # For the Secret group we can average local scores; for Sample we only
        # have pass/fail information.
        is_secret = group_name == "Secret"
        if is_secret:
            secret_local_scores.append(local["score"])
            secret_case_numbers.append(case_no)

        status_agrees = _status_agrees(local, kattis_status)

        local_results.append({
            "case": case_no,
            "group": group_name,
            "kattis_status": kattis_status,
            "local": local,
            "status_agrees": status_agrees,
        })

        if verbose:
            print(f"Case {case_no} ({group_name}): local_ssim={local['final_ssim']:.6f} "
                  f"local_score={local['score']:.4f} kattis_status={kattis_status} "
                  f"agrees={status_agrees}")

    # Secret group comparison
    secret_kattis = next((g for g in groups if g["name"] == "Secret"), None)
    secret_delta = None
    secret_local_avg = None
    if secret_kattis and secret_local_scores:
        secret_local_avg = float(np.mean(secret_local_scores))
        if secret_kattis.get("score") is not None:
            secret_delta = secret_kattis["score"] - secret_local_avg

        if verbose:
            print(f"\nSecret group (cases {secret_case_numbers}):")
            print(f"  Local average score : {secret_local_avg:.4f}")
            print(f"  Kattis group score  : {secret_kattis.get('score', 'N/A')}")
            if secret_delta is not None:
                print(f"  Delta               : {secret_delta:.4f}")

    result = {
        "kattis": kattis,
        "local_results": local_results,
        "secret_local_average": secret_local_avg,
        "secret_kattis_score": secret_kattis.get("score") if secret_kattis else None,
        "secret_delta": secret_delta,
    }
    return result


def _status_agrees(local_result: Dict[str, Any], kattis_status: str) -> bool:
    """Return whether the local pass/fail verdict matches Kattis status.

    Kattis reports 'Accepted' if the case passes all validity + SSIM checks.
    Local 'is_valid' and final_ssim >= 0.9 should match that.
    """
    local_pass = local_result["is_valid"] and local_result["final_ssim"] >= 0.9
    kattis_pass = kattis_status.lower() == "accepted"
    return local_pass == kattis_pass


def sweep_ssim_modes(submission_id: int | str,
                     test_cases: Dict[int, Dict[str, Any]],
                     mode: str = "strict") -> Dict[str, Any]:
    """Run calibration for both Gaussian and uniform SSIM modes."""
    results = {}
    for ssim_mode in ("gaussian", "uniform"):
        print(f"\n=== SSIM mode: {ssim_mode} ===")
        results[ssim_mode] = compare_submission(
            submission_id, test_cases, mode=mode, ssim_mode=ssim_mode, verbose=True
        )
    return results


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description="Calibrate local evaluator against Kattis")
    sub = ap.add_subparsers(dest="command", required=True)

    # info: fetch Kattis submission details
    p_info = sub.add_parser("info", help="Fetch Kattis submission details")
    p_info.add_argument("--submission-id", required=True)
    p_info.add_argument("--json", action="store_true")

    # recent: list recent submissions
    p_recent = sub.add_parser("recent", help="List recent Kattis submissions")
    p_recent.add_argument("--limit", type=int, default=10)
    p_recent.add_argument("--json", action="store_true")

    # compare: compare local files against a Kattis submission
    p_compare = sub.add_parser("compare", help="Compare local evaluation to a Kattis submission")
    p_compare.add_argument("--submission-id", required=True)
    p_compare.add_argument("--cases", required=True, help="JSON file mapping case -> {original, simplified}")
    p_compare.add_argument("--ssim-mode", choices=["gaussian", "uniform"], default="gaussian")
    p_compare.add_argument("--fast", action="store_true")
    p_compare.add_argument("--sweep", action="store_true", help="Try both Gaussian and uniform SSIM modes")
    p_compare.add_argument("--json", action="store_true")

    # run-solver: compile and run a solver locally on available cases
    p_run = sub.add_parser("run-solver", help="Compile solver and evaluate all local cases")
    p_run.add_argument("solver", help="Path to qem_v*.cpp")
    p_run.add_argument("--cases", required=True, help="JSON file mapping case number -> original input path")
    p_run.add_argument("--ssim-mode", choices=["gaussian", "uniform"], default="gaussian")
    p_run.add_argument("--fast", action="store_true")
    p_run.add_argument("--keep-outputs", help="Directory to save generated outputs")
    p_run.add_argument("--json", action="store_true")

    return ap


def main(argv: list[str] | None = None) -> int:
    ap = build_parser()
    args = ap.parse_args(argv)

    if args.command == "info":
        info = fetch_submission(args.submission_id)
        if args.json:
            print(json.dumps(info, indent=2))
        else:
            print(f"Submission {info['submission_id']}: {info['status']} score={info['score']}")
            for g in info.get("groups", []):
                cases = ",".join(str(c) for c in g["cases"])
                score = f" score={g['score']:.6f}" if g["score"] is not None else ""
                print(f"  {g['name']} group: status={g['status']}{score} cases=[{cases}]")
            for c in info.get("test_case_statuses", []):
                print(f"  Case {c['case']}: {c['status']}")

    elif args.command == "recent":
        recent = fetch_recent_submissions(args.limit)
        if args.json:
            print(json.dumps(recent, indent=2))
        else:
            for info in recent:
                sid = info.get("submission_id")
                status = info.get("status", "?")
                score = info.get("score", "?")
                print(f"{sid}: {status} score={score}")

    elif args.command == "compare":
        with open(args.cases, "r", encoding="utf-8") as f:
            test_cases = json.load(f)
        test_cases = {int(k): v for k, v in test_cases.items()}

        mode = "fast" if args.fast else "strict"
        if args.sweep:
            result = sweep_ssim_modes(args.submission_id, test_cases, mode=mode)
        else:
            result = compare_submission(
                args.submission_id, test_cases, mode=mode,
                ssim_mode=args.ssim_mode, verbose=not args.json,
            )
        if args.json:
            print(json.dumps(result, indent=2, default=str))

    if args.command == "run-solver":
        with open(args.cases, "r", encoding="utf-8") as f:
            cases = json.load(f)
        cases = {int(k): v for k, v in cases.items()}

        mode = "fast" if args.fast else "strict"
        results = evaluate_solver(
            args.solver, cases, mode=mode,
            ssim_mode=args.ssim_mode, keep_outputs=args.keep_outputs,
            verbose=False,
        )
        # Print only JSON to stdout so callers can redirect cleanly.
        print(json.dumps(results, indent=2, default=str))

    return 0


if __name__ == "__main__":
    sys.exit(main())
