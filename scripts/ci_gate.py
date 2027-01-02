"""Merge-candidate scope planner and aggregate PR gate verdict for Electra CI."""

from __future__ import annotations

import argparse
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
import json
from pathlib import Path
import re
import subprocess
import sys
from typing import Any


SHA_RE = re.compile(r"\A[0-9a-f]{40}\Z")
VALID_EVENTS = frozenset({"pull_request", "merge_group", "local"})
VALID_RESULTS = frozenset({"success", "failure", "cancelled", "skipped"})

UNCONDITIONAL_CHECKS: tuple[str, ...] = ("identity",)

# Exact path applicability rules for every Electra PR workflow plus shared workflow-lint.
# Every original pull_request.paths filter is preserved verbatim without weakening.
OPTIONAL_CHECK_PATTERNS: dict[str, tuple[str, ...]] = {
    "packages": (
        "Cargo.toml",
        "Cargo.lock",
        "crates/**",
        "integrations/*/Cargo.toml",
        "integrations/*/Cargo.lock",
        "scripts/check-dependencies.py",
        "scripts/tests/test_dependency_closure.py",
        "scripts/tests/test_consumer_packages.py",
        "scripts/tests/test_integration_lock_versions.py",
        "scripts/tests/test_release_cohort.py",
        "scripts/release_identity.py",
        "scripts/verify-consumer-packages.py",
        "scripts/verify-release-packages.py",
        ".github/workflows/rust-release.yml",
        ".github/workflows/workspace-packages.yml",
    ),
    "native-schematic": (
        "crates/**",
        "integrations/**",
        "scripts/verify-desktop-workflow.py",
        "scripts/verify-native-editor.py",
        ".github/workflows/native-schematic.yml",
    ),
    "ac-tree-qualification": (
        ".github/workflows/ac-tree-qualification.yml",
        "integrations/leto-direct/**",
        "crates/electra-ac/**",
        "crates/electra-circuit/**",
        "crates/electra-va/**",
        "crates/electra-va-circuit/**",
        "scripts/qualify-transients.py",
        "scripts/qualify-frontend.py",
        "scripts/frontend-probe.rs",
        "scripts/matching-reference.py",
        "scripts/qualify-va.py",
        "scripts/va-probe.rs",
        "scripts/transient-probe.rs",
        "scripts/allocation_resource.py",
        "Cargo.toml",
        "Cargo.lock",
    ),
    "board-replay": (
        "crates/electra-board-field/**",
        "crates/electra-board/**",
        "crates/electra-schematic/**",
        "integrations/kicad-board/**",
        ".github/workflows/board-replay.yml",
    ),
    "mechanical-preview": (
        "crates/electra-board/src/bin/electra-step.rs",
        "integrations/kicad-board/mechanical/**",
        "integrations/metis-probe/src/mechanical*",
        "integrations/metis-probe/src/mechanical/**",
        "integrations/metis-probe/src/bin/electra-mechanical.rs",
        "integrations/metis-probe/Cargo.*",
        ".github/workflows/mechanical-preview.yml",
    ),
    "eunomia-provider-replay": (
        ".github/workflows/eunomia-provider-replay.yml",
    ),
    "resource-allocations": (
        ".github/workflows/resource-allocations.yml",
        "scripts/measure-resource-budgets.py",
        "scripts/allocation_resource.py",
        "scripts/process_resource.py",
        "scripts/tests/test_process_resource.py",
        "scripts/tests/test_resource_allocations.py",
        "scripts/tests/test_resource_workloads.py",
    ),
    "tyche-replay": (
        "Cargo.lock",
        ".github/workflows/tyche-replay.yml",
        ".github/tyche/**",
        "crates/electra-circuit/src/analysis/stats.rs",
    ),
    "windows-resources": (
        ".github/workflows/windows-resources.yml",
    ),
    "released-consumers": (
        ".github/workflows/released-consumers.yml",
        "scripts/tests/released-consumers/**",
        "scripts/verify-consumer-packages.py",
        "scripts/release_identity.py",
    ),
    "workflow-lint": (
        ".github/workflows/**",
        ".github/actionlint.yml",
        ".github/actionlint.yaml",
    ),
}

ALL_CHECKS: tuple[str, ...] = UNCONDITIONAL_CHECKS + tuple(OPTIONAL_CHECK_PATTERNS)


class ScopeError(ValueError):
    """Raised when merge-candidate or base git identity cannot be proven."""


@dataclass(frozen=True)
class ScopePlan:
    event_name: str
    candidate_sha: str
    base_sha: str
    parents: tuple[str, ...]
    changed_files: tuple[str, ...]
    applicable: dict[str, bool]
    matched_files: dict[str, tuple[str, ...]]

    @property
    def applicable_optional(self) -> tuple[str, ...]:
        return tuple(name for name in OPTIONAL_CHECK_PATTERNS if self.applicable[name])

    def compact_dict(self) -> dict[str, Any]:
        return {
            "event_name": self.event_name,
            "candidate_sha": self.candidate_sha,
            "base_sha": self.base_sha,
            "changed_file_count": len(self.changed_files),
            "applicable": {name: self.applicable[name] for name in ALL_CHECKS},
        }

    def full_dict(self) -> dict[str, Any]:
        return {
            **self.compact_dict(),
            "parents": list(self.parents),
            "changed_files": list(self.changed_files),
            "matched_files": {name: list(paths) for name, paths in self.matched_files.items()},
        }


@dataclass(frozen=True)
class Verdict:
    passed: bool
    mode: str
    applicable_optional: tuple[str, ...]
    skipped_optional: tuple[str, ...]
    failures: tuple[str, ...]
    job_results: dict[str, str]

    def to_dict(self) -> dict[str, Any]:
        return {
            "passed": self.passed,
            "mode": self.mode,
            "applicable_optional": list(self.applicable_optional),
            "skipped_optional": list(self.skipped_optional),
            "failures": list(self.failures),
            "job_results": dict(self.job_results),
        }


def output_key(check_name: str) -> str:
    """Convert a check ID to a GitHub Actions step-output identifier."""
    return check_name.replace("-", "_")


def normalize_path(path: str) -> str:
    cleaned = path
    while cleaned.startswith("./"):
        cleaned = cleaned[2:]
    return cleaned


def glob_to_regex(pattern: str) -> re.Pattern[str]:
    """Compile a GitHub Actions path glob to an anchored regex.

    Unlike fnmatch, `*` and `?` do not cross `/` boundaries; only `**` does.
    """
    normalized = normalize_path(pattern)
    while "/**/**/" in normalized:
        normalized = normalized.replace("/**/**/", "/**/")
    while normalized.startswith("**/**/"):
        normalized = normalized[3:]
    while normalized.endswith("/**/**"):
        normalized = normalized[:-3]
    parts: list[str] = [r"\A"]
    index = 0
    length = len(normalized)
    while index < length:
        if normalized.startswith("/**/", index):
            parts.append(r"/(?:.+/)?")
            index += 4
        elif index == 0 and normalized.startswith("**/"):
            parts.append(r"(?:.+/)?")
            index += 3
        elif normalized[index:] == "/**":
            parts.append(r"/.+")
            index += 3
        elif normalized.startswith("**", index):
            parts.append(r".*")
            index += 2
        elif normalized[index] == "*":
            parts.append(r"[^/]*")
            index += 1
        elif normalized[index] == "?":
            parts.append(r"[^/]")
            index += 1
        else:
            parts.append(re.escape(normalized[index]))
            index += 1
    parts.append(r"\Z")
    return re.compile("".join(parts), re.DOTALL)


_COMPILED_PATTERNS: dict[str, tuple[re.Pattern[str], ...]] = {
    check: tuple(glob_to_regex(pattern) for pattern in patterns)
    for check, patterns in OPTIONAL_CHECK_PATTERNS.items()
}


def match_path(path: str, pattern: str) -> bool:
    return glob_to_regex(pattern).fullmatch(normalize_path(path)) is not None


def plan_applicability(
    changed_files: Sequence[str],
) -> tuple[dict[str, bool], dict[str, tuple[str, ...]]]:
    """Determine which checks apply to a set of changed repository-relative paths."""
    normalized_files = tuple(sorted({normalize_path(p) for p in changed_files if p}))
    applicable: dict[str, bool] = {name: True for name in UNCONDITIONAL_CHECKS}
    matched: dict[str, tuple[str, ...]] = {name: () for name in UNCONDITIONAL_CHECKS}
    for check, regexes in _COMPILED_PATTERNS.items():
        hits = tuple(
            path for path in normalized_files if any(rx.fullmatch(path) is not None for rx in regexes)
        )
        applicable[check] = bool(hits)
        matched[check] = hits
    return applicable, matched


def validate_sha(value: str, label: str) -> str:
    cleaned = value.strip()
    if not SHA_RE.fullmatch(cleaned):
        raise ScopeError(f"{label} must be a full 40-character lowercase hex commit SHA, got {value!r}")
    return cleaned


def _git_bytes(repo: Path, *args: str) -> bytes:
    result = subprocess.run(
        ["git", "--no-replace-objects", *args],
        cwd=repo,
        capture_output=True,
        check=False,
        timeout=60,
    )
    if result.returncode != 0:
        stderr = result.stderr.decode("utf-8", "replace").strip()
        raise ScopeError(f"git {' '.join(args)} failed: {stderr}")
    return result.stdout


def _git_text(repo: Path, *args: str) -> str:
    return _git_bytes(repo, *args).decode("utf-8", "strict").strip()


def _verify_commit(repo: Path, sha: str, label: str) -> str:
    validated = validate_sha(sha, label)
    resolved = _git_text(repo, "rev-parse", "--verify", "--end-of-options", f"{validated}^{{commit}}")
    if resolved != validated:
        raise ScopeError(f"{label} resolved to {resolved}, expected {validated}")
    return resolved


def _is_ancestor(repo: Path, ancestor: str, descendant: str) -> bool:
    result = subprocess.run(
        ["git", "--no-replace-objects", "merge-base", "--is-ancestor", ancestor, descendant],
        cwd=repo,
        capture_output=True,
        check=False,
        timeout=60,
    )
    if result.returncode == 0:
        return True
    if result.returncode == 1:
        return False
    stderr = result.stderr.decode("utf-8", "replace").strip()
    raise ScopeError(f"git merge-base --is-ancestor failed: {stderr}")


def resolve_git_scope(
    repo: Path,
    *,
    event_name: str = "local",
    candidate: str | None = None,
    base: str | None = None,
    pr_base: str | None = None,
    pr_head: str | None = None,
    merge_group_head: str | None = None,
) -> ScopePlan:
    """Resolve exact merge-candidate HEAD vs exact base SHA and changed file scope."""
    if event_name not in VALID_EVENTS:
        raise ScopeError(f"unsupported event_name {event_name!r}; expected one of {sorted(VALID_EVENTS)}")

    candidate_clean = validate_sha(candidate, "candidate") if candidate else None
    base_clean = validate_sha(base, "base") if base else None
    pr_base_clean = validate_sha(pr_base, "pr_base") if pr_base else None
    pr_head_clean = validate_sha(pr_head, "pr_head") if pr_head else None
    merge_group_head_clean = (
        validate_sha(merge_group_head, "merge_group_head") if merge_group_head else None
    )

    head_sha = _git_text(repo, "rev-parse", "--verify", "HEAD^{commit}")
    if candidate_clean is not None and head_sha != candidate_clean:
        raise ScopeError(
            f"checkout HEAD {head_sha} does not match expected merge candidate {candidate_clean}"
        )

    parent_line = _git_text(repo, "rev-list", "--parents", "-n", "1", head_sha, "--").split()
    if not parent_line or parent_line[0] != head_sha:
        raise ScopeError(f"unexpected rev-list output for HEAD {head_sha}: {parent_line!r}")
    parents = tuple(parent_line[1:])

    if event_name == "pull_request":
        if candidate_clean is None:
            raise ScopeError("pull_request scope requires an explicit --candidate commit SHA")
        if pr_base_clean is None:
            raise ScopeError("pull_request scope requires an explicit --pr-base commit SHA")
        if pr_head_clean is None:
            raise ScopeError("pull_request scope requires an explicit --pr-head commit SHA")
        if len(parents) != 2:
            raise ScopeError(
                f"pull_request candidate {head_sha} must be a 2-parent synthetic merge commit, "
                f"found {len(parents)} parent(s) {list(parents)}"
            )
        first_parent, second_parent = parents
        if second_parent != pr_head_clean:
            raise ScopeError(
                f"merge candidate second parent {second_parent} does not match PR head {pr_head_clean}"
            )
        base_sha = _verify_commit(repo, first_parent, "first parent")
        pr_base_verified = _verify_commit(repo, pr_base_clean, "PR base")
        if not _is_ancestor(repo, pr_base_verified, base_sha):
            raise ScopeError(
                f"merge candidate first parent {base_sha} does not descend from PR base {pr_base_verified}"
            )
        if base_clean is not None and base_sha != base_clean:
            raise ScopeError(
                f"merge candidate first parent {base_sha} does not match explicit base {base_clean}"
            )
    elif event_name == "merge_group":
        if candidate_clean is None:
            raise ScopeError("merge_group scope requires an explicit --candidate commit SHA")
        if base_clean is None:
            raise ScopeError("merge_group scope requires an explicit --base commit SHA")
        if merge_group_head_clean is None:
            raise ScopeError("merge_group scope requires an explicit --merge-group-head commit SHA")
        if head_sha != merge_group_head_clean:
            raise ScopeError(
                f"checkout HEAD {head_sha} does not match merge_group head {merge_group_head_clean}"
            )
        base_sha = _verify_commit(repo, base_clean, "merge_group base")
        if not _is_ancestor(repo, base_sha, head_sha):
            raise ScopeError(
                f"merge_group base {base_sha} is not an ancestor of merge_group head {head_sha}"
            )
    else:
        if base_clean is not None:
            if pr_base_clean is not None and base_clean != pr_base_clean:
                raise ScopeError(f"explicit base {base_clean} does not match pr_base {pr_base_clean}")
            if pr_head_clean is not None:
                if len(parents) != 2 or parents[1] != pr_head_clean:
                    raise ScopeError(
                        f"HEAD {head_sha} parents {list(parents)} do not match pr_head {pr_head_clean}"
                    )
            base_sha = _verify_commit(repo, base_clean, "base")
        else:
            if len(parents) != 2:
                raise ScopeError(
                    f"HEAD {head_sha} has {len(parents)} parent(s); pass --base explicitly or check out a "
                    "2-parent merge commit"
                )
            first_parent, second_parent = parents
            if pr_base_clean is not None and first_parent != pr_base_clean:
                raise ScopeError(
                    f"merge commit first parent {first_parent} does not match pr_base {pr_base_clean}"
                )
            if pr_head_clean is not None and second_parent != pr_head_clean:
                raise ScopeError(
                    f"merge commit second parent {second_parent} does not match pr_head {pr_head_clean}"
                )
            base_sha = _verify_commit(repo, first_parent, "first parent")

    raw_diff = _git_bytes(repo, "diff", "--name-only", "-z", "--no-renames", base_sha, head_sha, "--")
    decoded_paths: set[str] = set()
    for entry in raw_diff.split(b"\0"):
        if not entry:
            continue
        try:
            decoded_paths.add(normalize_path(entry.decode("utf-8", "strict")))
        except UnicodeDecodeError as error:
            raise ScopeError(f"git diff emitted non-UTF-8 path {entry!r}") from error
    changed_files = tuple(sorted(decoded_paths))
    applicable, matched_files = plan_applicability(changed_files)
    return ScopePlan(
        event_name=event_name,
        candidate_sha=head_sha,
        base_sha=base_sha,
        parents=parents,
        changed_files=changed_files,
        applicable=applicable,
        matched_files=matched_files,
    )


def write_github_output(plan: ScopePlan, output_path: Path) -> None:
    compact_json = json.dumps(plan.compact_dict(), separators=(",", ":"), sort_keys=True)
    lines = [
        f"candidate_sha={plan.candidate_sha}",
        f"base_sha={plan.base_sha}",
        f"plan_json={compact_json}",
    ]
    for check in OPTIONAL_CHECK_PATTERNS:
        value = "true" if plan.applicable[check] else "false"
        lines.append(f"{output_key(check)}={value}")
    with output_path.open("a", encoding="utf-8") as handle:
        handle.write("\n".join(lines) + "\n")


def _normalize_needs(needs_map: Mapping[str, Any]) -> tuple[dict[str, str], list[str]]:
    normalized: dict[str, str] = {}
    errors: list[str] = []
    for job_name, raw_value in needs_map.items():
        if isinstance(raw_value, str):
            result = raw_value
        elif isinstance(raw_value, Mapping) and isinstance(raw_value.get("result"), str):
            result = raw_value["result"]
        else:
            errors.append(f"malformed job result for {job_name!r}: {raw_value!r}")
            continue
        if result not in VALID_RESULTS:
            errors.append(f"unsupported job result for {job_name!r}: {result!r}")
            continue
        normalized[job_name] = result
    return normalized, errors


def evaluate_verdict(
    scope_result: str,
    plan: Mapping[str, Any] | None,
    needs_map: Mapping[str, Any],
    *,
    expected_candidate: str | None = None,
) -> Verdict:
    """Evaluate aggregate PR gate pass/fail verdict against the planned check scope."""
    failures: list[str] = []
    job_results, parse_errors = _normalize_needs(needs_map)
    failures.extend(parse_errors)

    if scope_result != "success":
        failures.append(f"scope job did not succeed (result={scope_result!r})")
    if "scope" not in job_results:
        failures.append("missing job result for 'scope'")
    elif job_results["scope"] != scope_result:
        failures.append(
            f"scope result mismatch: --scope-result={scope_result!r} vs needs.scope={job_results['scope']!r}"
        )

    if not isinstance(plan, Mapping) or not isinstance(plan.get("applicable"), Mapping):
        failures.append("missing or malformed scope plan JSON")
        return Verdict(
            passed=False,
            mode="failed",
            applicable_optional=(),
            skipped_optional=(),
            failures=tuple(failures),
            job_results=job_results,
        )

    plan_event = plan.get("event_name")
    if not isinstance(plan_event, str) or plan_event not in VALID_EVENTS:
        failures.append(f"scope plan event_name is invalid: {plan_event!r}")
    plan_candidate = plan.get("candidate_sha")
    if not isinstance(plan_candidate, str) or not SHA_RE.fullmatch(plan_candidate):
        failures.append(f"scope plan candidate_sha is invalid: {plan_candidate!r}")
    plan_base = plan.get("base_sha")
    if not isinstance(plan_base, str) or not SHA_RE.fullmatch(plan_base):
        failures.append(f"scope plan base_sha is invalid: {plan_base!r}")
    if expected_candidate is not None:
        expected_clean = expected_candidate.strip()
        if not SHA_RE.fullmatch(expected_clean):
            failures.append(f"expected candidate SHA is invalid: {expected_candidate!r}")
        elif plan_candidate != expected_clean:
            failures.append(
                f"scope plan candidate_sha {plan_candidate!r} does not match expected candidate {expected_clean!r}"
            )

    applicable_raw = plan["applicable"]
    expected_keys = set(ALL_CHECKS)
    actual_keys = set(applicable_raw.keys())
    if actual_keys != expected_keys:
        missing_keys = sorted(expected_keys - actual_keys)
        extra_keys = sorted(actual_keys - expected_keys)
        failures.append(
            f"scope plan applicable keys mismatch (missing={missing_keys}, extra={extra_keys})"
        )
        return Verdict(
            passed=False,
            mode="failed",
            applicable_optional=(),
            skipped_optional=(),
            failures=tuple(failures),
            job_results=job_results,
        )

    for key in ALL_CHECKS:
        if not isinstance(applicable_raw[key], bool):
            failures.append(f"scope plan applicable[{key!r}] must be boolean, got {applicable_raw[key]!r}")
    if failures:
        return Verdict(
            passed=False,
            mode="failed",
            applicable_optional=(),
            skipped_optional=(),
            failures=tuple(failures),
            job_results=job_results,
        )

    if applicable_raw["identity"] is not True:
        failures.append("identity check must always be planned as applicable")

    identity_result = job_results.get("identity")
    if identity_result != "success":
        failures.append(f"unconditional check 'identity' must succeed, got {identity_result!r}")

    applicable_optional: list[str] = []
    skipped_optional: list[str] = []

    for check in OPTIONAL_CHECK_PATTERNS:
        expected_run = applicable_raw[check]
        actual = job_results.get(check)
        if expected_run:
            applicable_optional.append(check)
        if actual is None:
            failures.append(f"missing job result for check {check!r}")
            continue
        if actual in ("failure", "cancelled"):
            failures.append(f"check {check!r} ended with blocking status {actual!r}")
            continue
        if expected_run:
            if actual != "success":
                failures.append(
                    f"applicable check {check!r} did not succeed (expected 'success', got {actual!r})"
                )
        else:
            if actual == "skipped":
                skipped_optional.append(check)
            else:
                failures.append(
                    f"non-applicable check {check!r} was not skipped (expected 'skipped', got {actual!r})"
                )

    known_jobs = {"scope", *ALL_CHECKS}
    for job_name, result in sorted(job_results.items()):
        if job_name not in known_jobs:
            failures.append(f"unexpected job {job_name!r} in needs map (result={result!r})")

    if failures:
        mode = "failed"
    elif not applicable_optional:
        mode = "intentional_no_work"
    else:
        mode = "checked"

    return Verdict(
        passed=not failures,
        mode=mode,
        applicable_optional=tuple(applicable_optional),
        skipped_optional=tuple(skipped_optional),
        failures=tuple(failures),
        job_results=job_results,
    )


def format_verdict_markdown(verdict: Verdict, plan: Mapping[str, Any] | None) -> str:
    lines = ["## Electra PR Gate Verdict", ""]
    status = "PASSED" if verdict.passed else "FAILED"
    lines.append(f"- **Status:** `{status}` (`{verdict.mode}`)")
    if isinstance(plan, Mapping):
        if plan.get("event_name"):
            lines.append(f"- **Event:** `{plan['event_name']}`")
        if plan.get("candidate_sha"):
            lines.append(f"- **Candidate:** `{plan['candidate_sha']}`")
        if plan.get("base_sha"):
            lines.append(f"- **Base:** `{plan['base_sha']}`")
        if isinstance(plan.get("changed_file_count"), int):
            lines.append(f"- **Changed files:** `{plan['changed_file_count']}`")
    lines.append("")
    lines.append("| Check | Planned | Result |")
    lines.append("| --- | --- | --- |")
    applicable = plan.get("applicable", {}) if isinstance(plan, Mapping) else {}
    for check in ALL_CHECKS:
        planned = applicable.get(check, "unknown")
        result = verdict.job_results.get(check, "missing")
        lines.append(f"| `{check}` | `{planned}` | `{result}` |")
    if verdict.failures:
        lines.append("")
        lines.append("### Blocking Failures")
        for failure in verdict.failures:
            lines.append(f"- {failure}")
    return "\n".join(lines) + "\n"


def _cmd_plan(args: argparse.Namespace) -> int:
    try:
        plan = resolve_git_scope(
            Path(args.repo),
            event_name=args.event_name,
            candidate=args.candidate or None,
            base=args.base or None,
            pr_base=args.pr_base or None,
            pr_head=args.pr_head or None,
            merge_group_head=args.merge_group_head or None,
        )
    except ScopeError as error:
        print(f"ci_gate plan error: {error}", file=sys.stderr)
        return 1

    if args.github_output:
        write_github_output(plan, Path(args.github_output))

    payload = json.dumps(plan.full_dict(), indent=2, sort_keys=True) + "\n"
    if args.json_out:
        Path(args.json_out).write_text(payload, encoding="utf-8")
    print(payload, end="")
    return 0


def _cmd_verdict(args: argparse.Namespace) -> int:
    plan: Mapping[str, Any] | None = None
    parse_failures: list[str] = []
    if args.plan_json:
        try:
            loaded = json.loads(args.plan_json)
            if isinstance(loaded, Mapping):
                plan = loaded
            else:
                parse_failures.append("plan JSON must be a JSON object")
        except json.JSONDecodeError as error:
            parse_failures.append(f"invalid plan JSON: {error}")

    needs_map: Mapping[str, Any] = {}
    try:
        loaded_needs = json.loads(args.needs_json)
        if isinstance(loaded_needs, Mapping):
            needs_map = loaded_needs
        else:
            parse_failures.append("needs JSON must be a JSON object")
    except json.JSONDecodeError as error:
        parse_failures.append(f"invalid needs JSON: {error}")

    verdict = evaluate_verdict(
        args.scope_result,
        plan,
        needs_map,
        expected_candidate=args.expected_candidate,
    )
    if parse_failures:
        verdict = Verdict(
            passed=False,
            mode="failed",
            applicable_optional=verdict.applicable_optional,
            skipped_optional=verdict.skipped_optional,
            failures=tuple(parse_failures) + verdict.failures,
            job_results=verdict.job_results,
        )

    if args.summary_file:
        with Path(args.summary_file).open("a", encoding="utf-8") as handle:
            handle.write(format_verdict_markdown(verdict, plan))

    payload = json.dumps(verdict.to_dict(), indent=2, sort_keys=True) + "\n"
    if args.json_out:
        Path(args.json_out).write_text(payload, encoding="utf-8")
    print(payload, end="")
    return 0 if verdict.passed else 1


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    plan_parser = subparsers.add_parser("plan", help="Derive merge-candidate scope and applicable checks")
    plan_parser.add_argument("--repo", default=".", help="Path to git repository checkout")
    plan_parser.add_argument("--event-name", default="local", choices=sorted(VALID_EVENTS))
    plan_parser.add_argument("--candidate", default="", help="Expected HEAD commit SHA")
    plan_parser.add_argument("--base", default="", help="Explicit base commit SHA")
    plan_parser.add_argument("--pr-base", default="", help="Expected PR base commit SHA (HEAD^1)")
    plan_parser.add_argument("--pr-head", default="", help="Expected PR head commit SHA (HEAD^2)")
    plan_parser.add_argument(
        "--merge-group-head",
        default="",
        help="Expected merge_group.head_sha cross-checked against HEAD (required on merge_group)",
    )
    plan_parser.add_argument("--github-output", default="", help="Path to $GITHUB_OUTPUT file")
    plan_parser.add_argument("--json-out", default="", help="Optional path to write full JSON plan")
    plan_parser.set_defaults(func=_cmd_plan)

    verdict_parser = subparsers.add_parser("verdict", help="Evaluate aggregate PR gate verdict")
    verdict_parser.add_argument("--scope-result", required=True, help="Result of the scope job")
    verdict_parser.add_argument("--plan-json", default="", help="Compact JSON emitted by scope job")
    verdict_parser.add_argument("--needs-json", required=True, help="JSON mapping of job results (e.g. toJSON(needs))")
    verdict_parser.add_argument(
        "--expected-candidate",
        default=None,
        help="Optional expected merge-candidate SHA (e.g. github.sha) cross-checked against plan_json",
    )
    verdict_parser.add_argument("--json-out", default="", help="Optional path to write JSON verdict")
    verdict_parser.add_argument("--summary-file", default="", help="Optional path to append Markdown summary")
    verdict_parser.set_defaults(func=_cmd_verdict)

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
