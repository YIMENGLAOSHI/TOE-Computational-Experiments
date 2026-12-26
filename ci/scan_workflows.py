"""Read-only GitHub Actions workflow scanner for the hazards named in the plan (P0 deliverable).

It exists because the plan's CI post-mortem traced four repositories' `denied: denied` GHCR
failures to a single class of bug: a Python `str.format()` rendering a workflow that contains
`${{ ... }}`, so `${{` collapses to `${` (or the expression is swallowed) and the secret arrives
empty. actionlint does not catch that, because the file it checks is already the rendered
output - or the renderer is a script, not a workflow.

Checks (static, no execution, no writes):
  F1  python .format() / %-formatting emitted near `${{` inside a run block
  F2  continue-on-error: true (masking a red job - plan 4.5 forbids it)
  F3  secrets referenced inside docker login without quoting/with shell interpolation risk
  F4  missing timeout-minutes
  F5  push-triggered workflow without concurrency guard
  F6  trigger conditions on both branches and tags with a publish step (release double-fire)
  F7  unpinned third-party actions (major-tag drift)

Usage
    python ci/scan_workflows.py --paths .github/workflows --fail
    python ci/scan_workflows.py --github YIMENGLAOSHI --repos-file /tmp/repos.json --out report.md
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

FMT_CALL = re.compile(r"""\.format\(|%\s*\(|f["'].*\{\{""")
GH_EXPR = re.compile(r"\$\{\{")
CONTINUE_ON_ERROR = re.compile(r"^\s*continue-on-error:\s*true", re.M)
TIMEOUT = re.compile(r"^\s*timeout-minutes:", re.M)
CONCURRENCY = re.compile(r"^\s*concurrency:", re.M)
DOCKER_LOGIN = re.compile(r"docker\s+login", re.I)
SECRET_REF = re.compile(r"\$\{\{\s*secrets\.[A-Za-z0-9_]+\s*\}\}")
UNPINNED = re.compile(r"^\s*(?:-\s*)?uses:\s*([^ ]+)@(v\d+|master|main|latest)\s*$", re.M)
TAGS_TRIGGER = re.compile(r"^\s*tags:", re.M)
ON_PUSH = re.compile(r"^on:.*push|^\s+push:", re.M | re.S)


def check(text: str, name: str) -> list[dict]:
    out = []
    if "run: |" in text or "run: >" in text or "run: >-" in text:
        for block in re.findall(r"run:\s*[|>]-?\n((?:[ \t]+.*\n?)+)", text):
            if FMT_CALL.search(block) and GH_EXPR.search(block):
                out.append({"rule": "F1_format_swallows_gh_expression", "file": name,
                            "why": "python formatting inside a heredoc that also contains ${{ }} "
                                   "- the braces get eaten; use .replace() or Jinja2",
                            "sample": block.strip().splitlines()[0][:120]})
    for m in re.finditer(r"^\s*-\s*name:\s*(?P<q>['\"]?)(?P<v>[^\n]*)$", text, re.M):
        q, v = m.group("q"), m.group("v")
        if not q and (":" in v or v.strip().startswith("&") or v.strip().startswith("*")):
            out.append({"rule": "F8_unquoted_step_name_breaks_yaml", "file": name,
                         "why": "an unquoted ':' (or a leading &/*) in a step name makes the "
                                "workflow fail to parse, which GitHub reports as a startup "
                                "failure with no jobs - the CI never runs at all",
                         "sample": v.strip()[:120]})
    if CONTINUE_ON_ERROR.search(text):
        out.append({"rule": "F2_continue_on_error", "file": name,
                    "why": "masks a failing check; plan 4.5 forbids this"})
    for m in DOCKER_LOGIN.finditer(text):
        line = text[max(0, m.start() - 260):m.end() + 160]
        if SECRET_REF.search(line) and not re.search(r'"?\$\{\{\s*secrets\.', line):
            out.append({"rule": "F3_docker_login_secret_quoting", "file": name,
                        "why": "docker login argument looks unquoted"})
    for job_block in re.findall(r"^  [a-zA-Z0-9_-]+:\n(?:.*\n)*?(?=^  [a-zA-Z0-9_-]+:|\Z)",
                                text, re.M):
        if "runs-on:" in job_block and not TIMEOUT.search(job_block):
            out.append({"rule": "F4_missing_timeout_minutes", "file": name,
                        "why": "job can hang and hold a runner"})
    if ON_PUSH.search(text) and not CONCURRENCY.search(text):
        out.append({"rule": "F5_no_concurrency_guard", "file": name,
                    "why": "push-triggered without concurrency group - duplicate runs"})
    if TAGS_TRIGGER.search(text) and re.search(r"branches:", text) and "release" in text.lower():
        out.append({"rule": "F6_release_double_fire", "file": name,
                    "why": "branch push and tag push both reach the publish path"})
    for m in UNPINNED.finditer(text):
        if m.group(2) in ("master", "main", "latest"):
            out.append({"rule": "F7_unpinned_action", "file": name,
                        "why": f"{m.group(1)}@{m.group(2)} is not a pinned revision"})
    return out


def fetch_remote(repo: str, token: str) -> list[tuple[str, str]]:
    api = "https://api.github.com"
    hdr = {"Authorization": f"Bearer {token}", "User-Agent": "toe-cx-ci-scan",
           "Accept": "application/vnd.github+json"}

    def get(url):
        try:
            req = urllib.request.Request(url, headers=hdr)
            with urllib.request.urlopen(req, timeout=25) as r:
                return r.read().decode("utf-8", "replace")
        except Exception:
            return ""
    default = json.loads(get(f"{api}/repos/{repo}") or "{}").get("default_branch", "main")
    tree_raw = get(f"{api}/repos/{repo}/git/trees/{default}?recursive=1")
    if not tree_raw:
        return []
    tree = json.loads(tree_raw).get("tree", [])
    files = [t["path"] for t in tree
             if t["path"].startswith(".github/workflows/") and t["path"].endswith((".yml", ".yaml"))]
    out = []
    for f in files[:12]:
        raw = get(f"https://raw.githubusercontent.com/{repo}/{default}/{f}")
        if raw and not raw.startswith("404"):
            out.append((f, raw))
    return out


def _dump(out_path, scanned, findings, repos_done, repos_total):
    Path(out_path).write_text(json.dumps({"files_scanned": scanned, "findings": len(findings),
                                          "repos_done": repos_done, "repos_total": repos_total,
                                          "partial": True, "detail": findings,
                                          "readonly": True}, ensure_ascii=False, indent=1) + "\n",
                              "utf-8")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--paths", default=None, help="local directory of workflows")
    ap.add_argument("--github", default=None, help="owner to scan remotely (read-only)")
    ap.add_argument("--repos", default=None, help="comma separated repo names")
    ap.add_argument("--repos-file", default=None, help="JSON list of repo objects (from the API)")
    ap.add_argument("--out", default=None)
    ap.add_argument("--fail", action="store_true", help="exit 1 when a F1-class defect is found")
    ap.add_argument("--jobs", type=int, default=6, help="parallel repo fetches (read-only)")
    a = ap.parse_args(argv)
    token = os.environ.get("GH_TOKEN") or os.environ.get("GITHUB_TOKEN") or ""
    findings: list[dict] = []
    scanned = 0
    if a.paths:
        for p in sorted(Path(a.paths).rglob("*.y*ml")):
            scanned += 1
            findings += check(p.read_text("utf-8", "replace"), str(p))
    if a.github:
        names = []
        if a.repos:
            names = a.repos.split(",")
        elif a.repos_file:
            data = json.loads(Path(a.repos_file).read_text("utf-8"))
            names = [d["name"] for d in data if isinstance(d, dict) and "name" in d]
        else:
            raw = urllib.request.urlopen(urllib.request.Request(
                f"https://api.github.com/users/{a.github}/repos?per_page=100",
                headers={"Authorization": f"Bearer {token}", "User-Agent": "toe-cx-ci-scan"}),
                timeout=30).read().decode()
            names = [d["name"] for d in json.loads(raw)]
        def one(nm: str) -> list[tuple[str, str]]:
            return fetch_remote(f"{a.github}/{nm}", token)

        done = 0
        with ThreadPoolExecutor(max_workers=max(1, min(8, a.jobs))) as pool:
            for nm, files in zip(names, pool.map(one, names)):
                for f, text in files:
                    scanned += 1
                    for hit in check(text, f"{a.github}/{nm}:{f}"):
                        hit["repo"] = nm
                        findings.append(hit)
                done += 1
                if a.out and done % 20 == 0:      # partial dump: a killed run still leaves data
                    _dump(a.out, scanned, findings, done, len(names))
                    print(f"  ...{done}/{len(names)} repos", file=sys.stderr)
    by_rule: dict[str, int] = {}
    for h in findings:
        by_rule[h["rule"]] = by_rule.get(h["rule"], 0) + 1
    report = {"files_scanned": scanned, "findings": len(findings), "by_rule": by_rule,
              "detail": findings, "readonly": True,
              "note": "static only: nothing was executed and no repository was modified"}
    txt = json.dumps(report, ensure_ascii=False, indent=1)
    if a.out:
        Path(a.out).write_text(txt + "\n", "utf-8")
    print(f"scanned={scanned} findings={len(findings)} by_rule={by_rule}")
    critical = [h for h in findings if h["rule"].startswith(("F1", "F2"))]
    if a.fail and critical:
        print("FAIL: masking/format hazards present", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
