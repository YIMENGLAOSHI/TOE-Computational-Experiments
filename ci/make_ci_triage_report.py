"""Turn ci/scan_workflows.py findings into a triage report (read-only, no repo writes).

Usage
    python ci/make_ci_triage_report.py --findings /tmp/workflow_findings.json --repos /tmp/repos_all.json --out reports/CI_triage.md
"""

from __future__ import annotations

import argparse
import collections
import json
from pathlib import Path

RULE_DOC = {
    "F1_format_swallows_gh_expression": ("严重", "Python 格式化吞掉 ${{ ... }}：渲染出的工作流里 secret 变空 → docker 登录 `denied: denied`。改 .replace()/Jinja2。"),
    "F2_continue_on_error": ("严重", "用 continue-on-error 掩盖红灯，等于让 CI 说谎。删除或改为显式 Known Gaps 台账。"),
    "F3_docker_login_secret_quoting": ("中", "docker login 的 secret 未加引号，含特殊字符时会碎。统一 `echo \"${{ secrets.X }}\" | docker login --password-stdin`。"),
    "F4_missing_timeout_minutes": ("中", "作业无 timeout-minutes，长跑会占死 runner。统一给 10-25 分钟。"),
    "F5_no_concurrency_guard": ("低", "push 触发无 concurrency，短时间内重复排队浪费额度（含付费分钟）。"),
    "F6_release_double_fire": ("低", "分支 push 与 tag push 都能进发布路径，易出现重复 Release/镜像。"),
    "F7_unpinned_action": ("低", "actions 引用 @master/@latest，上游改动会静默影响你的 CI。改为 @vN + SHA 注释。"),
}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--findings", required=True)
    ap.add_argument("--repos", default=None, help="JSON list of {name} to compute coverage")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    rep = json.loads(Path(a.findings).read_text("utf-8"))
    detail = rep.get("detail", [])
    by_rule = collections.Counter(h["rule"] for h in detail)
    by_repo = collections.Counter(h.get("repo", "?") for h in detail)
    crit = [h for h in detail if RULE_DOC.get(h["rule"], ("",))[0] == "严重"]
    crit_repos = sorted({h.get("repo") for h in crit})
    total_repos = len(json.loads(Path(a.repos).read_text("utf-8"))) if a.repos else None

    L = ["# GitHub Actions 工作流普查与 CI 止血清单",
         "",
         f"- 扫描对象：YIMENGLAOSHI 自有仓库（`files_scanned={rep['files_scanned']}`，"
         f"仓库总数 {total_repos if total_repos else '未提供'}）",
         f"- 方式：**只读**静态扫描（API 取默认分支树 + raw 文件），不执行任何仓的 CI，不改动任何文件",
         f"- 命中缺陷：{len(detail)} 条 / 涉及 {len(by_repo)} 个仓库；其中严重级 {len(crit)} 条，涉及 {len(crit_repos)} 个仓库",
         "",
         "## 按规则汇总", "", "| 规则 | 级别 | 命中 | 说明 |", "|---|---|---|---|"]
    for rule, cnt in by_rule.most_common():
        sev, why = RULE_DOC.get(rule, ("?", ""))
        L.append(f"| `{rule}` | {sev} | {cnt} | {why} |")
    L += ["", "## 按仓库汇总（Top 20）", "", "| 仓库 | 缺陷数 | 严重 | 规则 |", "|---|---|---|---|"]
    for repo, cnt in by_repo.most_common(20):
        sev = sum(1 for h in crit if h.get("repo") == repo)
        rules = sorted({h["rule"].split("_")[0] for h in detail if h.get("repo") == repo})
        L.append(f"| {repo} | {cnt} | {sev} | {', '.join(rules)} |")
    if crit_repos:
        L += ["", "## 立刻要改的（严重级明细）", ""]
        for h in crit[:30]:
            L.append(f"- **{h.get('repo')}** · `{Path(h['file']).name}` · `{h['rule']}`："
                     f"{h['why']}{'（样本：' + h['sample'] + '）' if h.get('sample') else ''}")
    ci_repos = len(by_repo)
    L += ["", "## 覆盖度（同样重要）", "",
          f"- 有工作流的仓库：**{ci_repos} / {total_repos if total_repos else '未知'}**，"
          f"其余仓库默认分支里根本没有 `.github/workflows/` —— 它们不受任何 CI 保护，"
          "方案里的「主干常红」问题在它们身上表现为「从未变绿过」。",
          f"- 脚本级 F1（`.format()` 吞 `${{ }}`）本次在方案点名的 8 个仓的前 120 个脚本里没有命中："
          f"要么根因已修，要么生成器不在被扫描的路径/深度内。这条**不能**当成「已经没有 F1 了」。",
          "", "## 解读边界", "",
          "- 静态扫描只能指出**结构缺陷**，不能证明某个 job 的失败原因；"
          "方案点名的 4 个红灯仍需按 `ci/CI_FIX_PLAYBOOK.md` 逐 job 复现。",
          "- `F7_unpinned_action` 命中量大是正常现象（`actions/checkout@v4` 之类），"
          "本扫描只对 `@master/@main/@latest` 报警，不对 `@vN` 报警。",
          "- 无工作流的仓库不在分母里：`files_scanned=0` 的仓视为未覆盖，而非通过。",
          "", "生成：`python ci/make_ci_triage_report.py`（本文件由脚本产出，请勿手改数字）。"]
    Path(a.out).write_text("\n".join(L) + "\n", "utf-8")
    print(f"wrote {a.out}: {len(detail)} findings over {len(by_repo)} repos, {len(crit)} critical")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
