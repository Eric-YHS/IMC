#!/usr/bin/env python3
"""
Kattis Submission Script for IMC 2026
=====================================
Handles: login → submit → poll for result → return scores

Usage:
    python submit.py [--cpp|--py] path/to/solution.ext
"""

import sys
import os
import json
import time
import re
import argparse
import urllib.request
import urllib.parse
import http.cookiejar
from pathlib import Path

KATTIS_BASE = "https://imc2.kattis.com"
LOGIN_URL = f"{KATTIS_BASE}/login"
SUBMIT_URL = f"{KATTIS_BASE}/contests/imc2-2/problems/simplifygeometry/submit"
PROBLEM_URL = f"{KATTIS_BASE}/contests/imc2-2/problems/simplifygeometry"

# --- Language detection ---
LANG_MAP = {
    '.cpp': 'C++', '.cc': 'C++', '.cxx': 'C++',
    '.c': 'C',
    '.java': 'Java',
    '.py': 'Python 3',
}


def get_credentials():
    """Get credentials from env or prompt."""
    user = os.environ.get('KATTIS_USER')
    password = os.environ.get('KATTIS_PASS')
    if not user:
        user = input("Kattis email: ")
    if not password:
        import getpass
        password = getpass.getpass("Kattis password: ")
    return user, password


def make_opener(user, password):
    """Create an authenticated URL opener."""
    cj = http.cookiejar.CookieJar()
    opener = urllib.request.build_opener(
        urllib.request.HTTPCookieProcessor(cj),
        urllib.request.HTTPRedirectHandler()
    )

    # Common headers to avoid 403
    common_headers = {
        'User-Agent': 'Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0.0.0 Safari/537.36',
        'Accept': 'text/html,application/xhtml+xml,application/xml;q=0.9,*/*;q=0.8',
        'Accept-Language': 'en-US,en;q=0.9',
    }

    # Get login CSRF
    req = urllib.request.Request(LOGIN_URL, headers=common_headers)
    resp = opener.open(req)
    html = resp.read().decode('utf-8')
    m = re.search(r'name="csrf_token" value="([^"]+)"', html)
    if not m:
        raise RuntimeError("Cannot find CSRF token on login page")
    csrf = m.group(1)

    # Login
    data = urllib.parse.urlencode({
        'csrf_token': csrf, 'user': user, 'password': password
    }).encode()
    resp = opener.open(urllib.request.Request(LOGIN_URL, data=data))
    if resp.status != 200:
        raise RuntimeError(f"Login failed: {resp.status}")
    print("[OK] Logged in")

    return opener


def submit(opener, filepath, language=None):
    """Submit a solution file. Returns submission_id."""
    # Auto-detect language
    ext = Path(filepath).suffix.lower()
    if language is None:
        language = LANG_MAP.get(ext)
    if language is None:
        raise ValueError(f"Cannot detect language for extension {ext}")

    # Read source
    with open(filepath, 'r', encoding='utf-8', errors='replace') as f:
        code = f.read()

    filename = Path(filepath).name

    # Build JSON payload (matching Kattis JS format)
    payload = json.dumps({
        "files": [{
            "filename": filename,
            "code": code,
            "id": 1,
            "session": None
        }],
        "language": language,
        "mainclass": "",
        "problem": "simplifygeometry"
    })

    req = urllib.request.Request(
        SUBMIT_URL,
        data=payload.encode('utf-8'),
        headers={
            'Content-Type': 'application/json',
            'Accept': 'application/json',
        },
        method='POST'
    )

    resp = opener.open(req)
    result = json.loads(resp.read().decode('utf-8'))

    if not result.get('success'):
        raise RuntimeError(f"Submission failed: {result.get('error_messages')}")

    sid = result['submission_id']
    print(f"[OK] Submitted as ID {sid}")
    return sid


def poll_result(opener, submission_id, max_wait=300):
    """Poll for submission result. Returns dict with verdict."""
    url = f"{KATTIS_BASE}/contests/imc2-2/submissions/{submission_id}"
    start = time.time()

    while time.time() - start < max_wait:
        resp = opener.open(urllib.request.Request(url))
        html = resp.read().decode('utf-8')

        # Look for status
        status_match = re.search(r'<span[^>]*class="[^"]*status[^"]*"[^>]*>([^<]+)<', html)
        if status_match:
            status = status_match.group(1).strip()
        else:
            # Try alternative status formats
            if 'Accepted' in html:
                status = 'Accepted'
            elif 'Wrong Answer' in html:
                status = 'Wrong Answer'
            elif 'Runtime Error' in html:
                status = 'Runtime Error'
            elif 'Time Limit Exceeded' in html:
                status = 'Time Limit Exceeded'
            elif 'Compile Error' in html:
                status = 'Compile Error'
            elif 'Running' in html or 'judging' in html.lower():
                status = 'Running'
            else:
                status = 'Pending'

        # Look for score
        score_match = re.search(r'>Score[^<]*<[^>]*>([\d.]+)<', html)
        score = float(score_match.group(1)) if score_match else None

        # Check if terminal state
        terminal = status not in ('Running', 'Pending', '')
        if terminal:
            # Extract detailed results
            info = {'status': status, 'score': score, 'submission_id': submission_id}

            # Try to get test case results
            tc_scores = re.findall(r'data-score="([^"]*)"', html)
            if tc_scores:
                info['test_case_scores'] = [float(s) if s else 0 for s in tc_scores]

            # Try to get runtime
            rt_match = re.search(r'(\d+\.\d+)\s*s', html)
            if rt_match:
                info['runtime'] = float(rt_match.group(1))

            return info

        time.sleep(3)

    return {'status': 'Timeout', 'score': None}


def main():
    ap = argparse.ArgumentParser(description='Submit to IMC 2026 Kattis')
    ap.add_argument('file', help='Solution file to submit')
    ap.add_argument('--lang', help='Language (auto-detected from extension)')
    ap.add_argument('--user', help='Kattis email')
    ap.add_argument('--pass', dest='password', help='Kattis password')
    ap.add_argument('--poll', action='store_true', default=True, help='Poll for result')
    ap.add_argument('--no-poll', action='store_false', dest='poll', help="Don't poll")
    args = ap.parse_args()

    # Credentials
    user = args.user or os.environ.get('KATTIS_USER')
    password = args.password or os.environ.get('KATTIS_PASS')
    if not user or not password:
        user, password = get_credentials()

    opener = make_opener(user, password)
    sid = submit(opener, args.file, args.lang)

    if args.poll:
        print("Waiting for result...")
        result = poll_result(opener, sid)
        print(json.dumps(result, indent=2))
    else:
        print(f"Submission ID: {sid}")
        print(f"Check: {KATTIS_BASE}/contests/imc2-2/submissions/{sid}")


if __name__ == '__main__':
    main()
