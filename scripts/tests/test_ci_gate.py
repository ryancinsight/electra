"""Unit and git-integration tests for Electra's merge-candidate CI gate."""

from __future__ import annotations

import io
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout

SCRIPTS_DIR = Path(__file__).resolve().parents[1]
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import ci_gate  # noqa: E402


def _git(repo: Path, *args: str) -> str:
    result = subprocess.run(
        ["git", *args],
        cwd=repo,
        capture_output=True,
        text=True,
        check=True,
    )
    return result.stdout.strip()


def _init_repo(root: Path) -> str:
    _git(root, "init", "-b", "main")
    _git(root, "config", "user.name", "Electra CI Test")
    _git(root, "config", "user.email", "ci-test@electra.invalid")
    _write_files(
        root,
        {
            "README.md": "electra\n",
            "Cargo.toml": "[workspace]\n",
            "Cargo.lock": "version = 4\n",
            "docs/guide.md": "guide\n",
            "crates/electra-board/src/lib.rs": "pub fn board() {}\n",
            "crates/electra-circuit/src/analysis/stats.rs": "pub fn stats() {}\n",
            "crates/electra-review/src/lib.rs": "pub fn review() {}\n",
            ".github/workflows/pr-gate.yml": "name: Electra PR Gate\n",
        },
    )
    _git(root, "add", ".")
    _git(root, "commit", "-m", "initial base")
    return _git(root, "rev-parse", "HEAD")


def _write_files(root: Path, files: dict[str, str]) -> None:
    for rel_path, content in files.items():
        path = root / rel_path
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content, encoding="utf-8")


def _commit_files(root: Path, files: dict[str, str], message: str) -> str:
    _write_files(root, files)
    _git(root, "add", *files.keys())
    _git(root, "commit", "-m", message)
    return _git(root, "rev-parse", "HEAD")


def _needs_from_plan(
    applicable: dict[str, bool],
    *,
    scope: str = "success",
    overrides: dict[str, str] | None = None,
    github_shape: bool = True,
) -> dict[str, object]:
    raw: dict[str, str] = {"scope": scope}
    for check in ci_gate.ALL_CHECKS:
        raw[check] = "success" if applicable[check] else "skipped"
    if overrides:
        raw.update(overrides)
    if github_shape:
        return {name: {"result": status, "outputs": {}} for name, status in raw.items()}
    return dict(raw)


class GlobMatchingTests(unittest.TestCase):
    def test_single_star_does_not_cross_slash(self) -> None:
        self.assertTrue(ci_gate.match_path("integrations/leto-direct/Cargo.toml", "integrations/*/Cargo.toml"))
        self.assertFalse(
            ci_gate.match_path("integrations/a/b/Cargo.toml", "integrations/*/Cargo.toml")
        )
        self.assertTrue(ci_gate.match_path("integrations/a/b/Cargo.toml", "integrations/**"))

    def test_double_star_and_prefix_boundaries(self) -> None:
        self.assertTrue(ci_gate.match_path("crates/electra-ac/src/lib.rs", "crates/**"))
        self.assertFalse(ci_gate.match_path("crates_extra/foo.rs", "crates/**"))
        self.assertFalse(ci_gate.match_path("docs/crates/foo.md", "crates/**"))
        self.assertTrue(
            ci_gate.match_path(
                "integrations/metis-probe/src/mechanical_view.rs",
                "integrations/metis-probe/src/mechanical*",
            )
        )
        self.assertTrue(
            ci_gate.match_path(
                "integrations/metis-probe/src/mechanical/mesh.rs",
                "integrations/metis-probe/src/mechanical/**",
            )
        )
        self.assertFalse(
            ci_gate.match_path(
                "integrations/metis-probe/src/mechanical/mesh.rs",
                "integrations/metis-probe/src/mechanical*",
            )
        )
        # Consecutive double-star segments collapse cleanly.
        self.assertTrue(ci_gate.match_path("a/b", "a/**/**/b"))
        self.assertTrue(ci_gate.match_path("a/x/y/b", "a/**/**/b"))
        self.assertTrue(ci_gate.match_path("b", "**/**/b"))
        self.assertTrue(ci_gate.match_path("a/x/b", "a/**/**"))

    def test_newline_filenames_cannot_bypass_double_star_globs(self) -> None:
        self.assertTrue(ci_gate.match_path("crates/evil\nfile.rs", "crates/**"))
        self.assertTrue(ci_gate.match_path(".github/workflows/bad\n.yml", ".github/workflows/**"))
        self.assertTrue(ci_gate.match_path("a/x\ny/b", "a/**/b"))
        self.assertTrue(ci_gate.match_path("x\ny/b", "**/b"))

        applicable_crate, _ = ci_gate.plan_applicability(["crates/evil\nfile.rs"])
        self.assertEqual(
            {k for k in ci_gate.OPTIONAL_CHECK_PATTERNS if applicable_crate[k]},
            {"packages", "native-schematic"},
        )
        applicable_wf, _ = ci_gate.plan_applicability([".github/workflows/bad\n.yml"])
        self.assertEqual(
            {k for k in ci_gate.OPTIONAL_CHECK_PATTERNS if applicable_wf[k]},
            {"workflow-lint"},
        )

    def test_literal_backslash_in_posix_paths_cannot_bypass_single_star_globs(self) -> None:
        self.assertEqual(
            ci_gate.normalize_path(r"integrations/a\b/Cargo.toml"),
            r"integrations/a\b/Cargo.toml",
        )
        self.assertTrue(
            ci_gate.match_path(r"integrations/a\b/Cargo.toml", "integrations/*/Cargo.toml")
        )
        self.assertTrue(
            ci_gate.match_path(
                r"integrations/metis-probe/Cargo.foo\bar",
                "integrations/metis-probe/Cargo.*",
            )
        )

        applicable_pkg, _ = ci_gate.plan_applicability([r"integrations/a\b/Cargo.toml"])
        self.assertEqual(
            {k for k in ci_gate.OPTIONAL_CHECK_PATTERNS if applicable_pkg[k]},
            {"packages", "native-schematic"},
        )
        applicable_mech, _ = ci_gate.plan_applicability([r"integrations/metis-probe/Cargo.foo\bar"])
        self.assertEqual(
            {k for k in ci_gate.OPTIONAL_CHECK_PATTERNS if applicable_mech[k]},
            {"native-schematic", "mechanical-preview"},
        )


class ScopeAndVerdictScenariosTests(unittest.TestCase):
    def test_1_docs_only_pr_intentional_no_work(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp)
            base_sha = _init_repo(repo)
            _git(repo, "checkout", "-b", "docs-pr")
            pr_head = _commit_files(repo, {"docs/guide.md": "updated guide\n"}, "update docs")
            _git(repo, "checkout", "main")
            _git(repo, "merge", "--no-ff", "--no-edit", "docs-pr")
            merge_sha = _git(repo, "rev-parse", "HEAD")

            plan = ci_gate.resolve_git_scope(
                repo,
                event_name="pull_request",
                candidate=merge_sha,
                pr_base=base_sha,
                pr_head=pr_head,
            )
            self.assertEqual(plan.base_sha, base_sha)
            self.assertEqual(plan.candidate_sha, merge_sha)
            self.assertEqual(plan.changed_files, ("docs/guide.md",))
            self.assertTrue(plan.applicable["identity"])
            self.assertEqual(plan.applicable_optional, ())

            needs = _needs_from_plan(plan.applicable)
            verdict = ci_gate.evaluate_verdict("success", plan.compact_dict(), needs)
            self.assertTrue(verdict.passed)
            self.assertEqual(verdict.mode, "intentional_no_work")
            self.assertEqual(verdict.applicable_optional, ())
            self.assertEqual(len(verdict.skipped_optional), len(ci_gate.OPTIONAL_CHECK_PATTERNS))

            # Docs-only PR must still fail if identity is skipped or fails.
            bad_identity = _needs_from_plan(plan.applicable, overrides={"identity": "skipped"})
            verdict_bad = ci_gate.evaluate_verdict("success", plan.compact_dict(), bad_identity)
            self.assertFalse(verdict_bad.passed)
            self.assertEqual(verdict_bad.mode, "failed")

    def test_2_changed_code_and_manifest_applicability(self) -> None:
        cases = [
            (["scripts/check-dependencies.py"], {"packages"}),
            (["scripts/tests/test_dependency_closure.py"], {"packages"}),
            (
                ["Cargo.toml"],
                {"packages", "ac-tree-qualification"},
            ),
            (
                ["Cargo.lock"],
                {"packages", "ac-tree-qualification", "tyche-replay"},
            ),
            (
                ["crates/electra-board-field/tests/board_dimensions.rs"],
                {"packages", "native-schematic", "board-replay"},
            ),
            (
                ["crates/electra-board/src/lib.rs"],
                {"packages", "native-schematic", "board-replay"},
            ),
            (
                ["crates/electra-circuit/src/analysis/stats.rs"],
                {"packages", "native-schematic", "ac-tree-qualification", "tyche-replay"},
            ),
            (
                ["integrations/metis-probe/Cargo.toml"],
                {"packages", "native-schematic", "mechanical-preview"},
            ),
            (
                ["scripts/allocation_resource.py"],
                {"ac-tree-qualification", "resource-allocations"},
            ),
            (
                ["scripts/verify-consumer-packages.py"],
                {"packages", "released-consumers"},
            ),
            (
                ["scripts/tests/released-consumers/src/lib.rs"],
                {"released-consumers"},
            ),
            (
                ["crates/electra-review/src/lib.rs"],
                {"packages", "native-schematic"},
            ),
            (
                ["crates/electra-va/src/lib.rs"],
                {"packages", "native-schematic", "ac-tree-qualification"},
            ),
        ]
        for files, expected_optional in cases:
            with self.subTest(files=files):
                applicable, _ = ci_gate.plan_applicability(files)
                self.assertTrue(applicable["identity"])
                actual_optional = {
                    name for name in ci_gate.OPTIONAL_CHECK_PATTERNS if applicable[name]
                }
                self.assertEqual(actual_optional, expected_optional)

    def test_3_changed_workflow_triggers_workflow_lint_and_owned_check(self) -> None:
        applicable_gate, _ = ci_gate.plan_applicability([".github/workflows/pr-gate.yml"])
        self.assertEqual(
            {k for k in ci_gate.OPTIONAL_CHECK_PATTERNS if applicable_gate[k]},
            {"workflow-lint"},
        )

        applicable_board, _ = ci_gate.plan_applicability([".github/workflows/board-replay.yml"])
        self.assertEqual(
            {k for k in ci_gate.OPTIONAL_CHECK_PATTERNS if applicable_board[k]},
            {"board-replay", "workflow-lint"},
        )

        applicable_eunomia, _ = ci_gate.plan_applicability(
            [".github/workflows/eunomia-provider-replay.yml"]
        )
        self.assertEqual(
            {k for k in ci_gate.OPTIONAL_CHECK_PATTERNS if applicable_eunomia[k]},
            {"eunomia-provider-replay", "workflow-lint"},
        )

        applicable_windows, _ = ci_gate.plan_applicability(
            [".github/workflows/windows-resources.yml"]
        )
        self.assertEqual(
            {k for k in ci_gate.OPTIONAL_CHECK_PATTERNS if applicable_windows[k]},
            {"windows-resources", "workflow-lint"},
        )

        applicable_release, _ = ci_gate.plan_applicability([".github/workflows/rust-release.yml"])
        self.assertEqual(
            {k for k in ci_gate.OPTIONAL_CHECK_PATTERNS if applicable_release[k]},
            {"packages", "workflow-lint"},
        )

    def test_4_conditional_skip_expected_vs_unexpected(self) -> None:
        applicable, _ = ci_gate.plan_applicability(["crates/electra-review/src/lib.rs"])
        plan_dict = {
            "event_name": "pull_request",
            "candidate_sha": "a" * 40,
            "base_sha": "b" * 40,
            "changed_file_count": 1,
            "applicable": applicable,
        }

        # Expected conditional skips pass.
        good_needs = _needs_from_plan(applicable)
        good_verdict = ci_gate.evaluate_verdict("success", plan_dict, good_needs)
        self.assertTrue(good_verdict.passed)
        self.assertEqual(good_verdict.mode, "checked")
        self.assertEqual(good_verdict.applicable_optional, ("packages", "native-schematic"))

        # Unexpected skip of an applicable check must fail.
        unexpected_skip = _needs_from_plan(applicable, overrides={"packages": "skipped"})
        bad_verdict = ci_gate.evaluate_verdict("success", plan_dict, unexpected_skip)
        self.assertFalse(bad_verdict.passed)
        self.assertTrue(any("packages" in msg for msg in bad_verdict.failures))

        # Missing check result from needs map must fail.
        missing_needs = dict(good_needs)
        del missing_needs["native-schematic"]
        missing_verdict = ci_gate.evaluate_verdict("success", plan_dict, missing_needs)
        self.assertFalse(missing_verdict.passed)
        self.assertTrue(any("missing" in msg and "native-schematic" in msg for msg in missing_verdict.failures))

        # Non-applicable check unexpectedly succeeding (not skipped) fails to catch wiring drift.
        unexpected_run = _needs_from_plan(applicable, overrides={"board-replay": "success"})
        drift_verdict = ci_gate.evaluate_verdict("success", plan_dict, unexpected_run)
        self.assertFalse(drift_verdict.passed)
        self.assertTrue(any("board-replay" in msg for msg in drift_verdict.failures))

    def test_5_base_advances_synthetic_merge_commit_and_stale_head_rejection(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp)
            b0 = _init_repo(repo)

            # Feature branch diverges from B0 and changes only docs/guide.md.
            _git(repo, "checkout", "-b", "feature")
            pr_head = _commit_files(repo, {"docs/guide.md": "feature doc edit\n"}, "feature docs")

            # Meanwhile main advances from B0 to B1 changing board + Cargo.lock.
            _git(repo, "checkout", "main")
            b1 = _commit_files(
                repo,
                {
                    "crates/electra-board/src/lib.rs": "pub fn board() { /* main advance */ }\n",
                    "Cargo.lock": "version = 4\n# main advance\n",
                },
                "main advances",
            )

            # Stale feature head (1 parent) must be rejected on pull_request.
            _git(repo, "checkout", pr_head)
            with self.assertRaisesRegex(ci_gate.ScopeError, "2-parent synthetic merge commit"):
                ci_gate.resolve_git_scope(
                    repo,
                    event_name="pull_request",
                    candidate=pr_head,
                    pr_base=b1,
                    pr_head=pr_head,
                )

            # Stale synthetic merge commit built against B0 must be rejected when pr_base is B1.
            _git(repo, "checkout", "--detach", b0)
            _git(repo, "merge", "--no-ff", "--no-edit", pr_head)
            stale_merge = _git(repo, "rev-parse", "HEAD")
            with self.assertRaisesRegex(ci_gate.ScopeError, "first parent"):
                ci_gate.resolve_git_scope(
                    repo,
                    event_name="pull_request",
                    candidate=stale_merge,
                    pr_base=b1,
                    pr_head=pr_head,
                )

            # Fresh synthetic 2-parent merge commit M against advanced base B1:
            # Diff against HEAD^1 (B1) must see ONLY docs/guide.md, NOT main's board/Cargo.lock changes.
            _git(repo, "checkout", "main")
            _git(repo, "merge", "--no-ff", "--no-edit", pr_head)
            fresh_merge = _git(repo, "rev-parse", "HEAD")

            plan = ci_gate.resolve_git_scope(
                repo,
                event_name="pull_request",
                candidate=fresh_merge,
                pr_base=b1,
                pr_head=pr_head,
            )
            self.assertEqual(plan.base_sha, b1)
            self.assertEqual(plan.candidate_sha, fresh_merge)
            self.assertEqual(plan.parents, (b1, pr_head))
            self.assertEqual(plan.changed_files, ("docs/guide.md",))
            self.assertEqual(plan.applicable_optional, ())

            # Valid open PR when main advances (B0 -> B1) while webhook pr_base still lags at B0:
            # first_parent (B1) descends from pr_base (B0), so scope MUST succeed and diff vs B1.
            advanced_plan = ci_gate.resolve_git_scope(
                repo,
                event_name="pull_request",
                candidate=fresh_merge,
                pr_base=b0,
                pr_head=pr_head,
            )
            self.assertEqual(advanced_plan.base_sha, b1)
            self.assertEqual(advanced_plan.candidate_sha, fresh_merge)
            self.assertEqual(advanced_plan.changed_files, ("docs/guide.md",))
            self.assertEqual(advanced_plan.applicable_optional, ())

            # Ancestry MUST be checked against first_parent, NOT head_sha:
            # if pr_head itself merged B1, B1 is an ancestor of head_sha via second_parent,
            # but a synthetic merge whose first_parent is still stale B0 MUST fail closed.
            _git(repo, "checkout", "-b", "feature-merged-main", pr_head)
            _git(repo, "merge", "--no-ff", "--no-edit", b1)
            pr_head_with_b1 = _git(repo, "rev-parse", "HEAD")
            _git(repo, "checkout", "--detach", b0)
            _git(repo, "merge", "--no-ff", "--no-edit", pr_head_with_b1)
            stale_first_parent_merge = _git(repo, "rev-parse", "HEAD")
            with self.assertRaisesRegex(ci_gate.ScopeError, "first parent"):
                ci_gate.resolve_git_scope(
                    repo,
                    event_name="pull_request",
                    candidate=stale_first_parent_merge,
                    pr_base=b1,
                    pr_head=pr_head_with_b1,
                )

            # Non-existent PR base SHA must fail closed.
            _git(repo, "checkout", fresh_merge)
            with self.assertRaises(ci_gate.ScopeError):
                ci_gate.resolve_git_scope(
                    repo,
                    event_name="pull_request",
                    candidate=fresh_merge,
                    pr_base="f" * 40,
                    pr_head=pr_head,
                )

            # Local mode without --base automatically uses HEAD^1 on a 2-parent merge commit.
            local_plan = ci_gate.resolve_git_scope(repo, event_name="local")
            self.assertEqual(local_plan.base_sha, b1)
            self.assertEqual(local_plan.changed_files, ("docs/guide.md",))

            # Mismatched PR head parent must fail closed.
            with self.assertRaisesRegex(ci_gate.ScopeError, "second parent"):
                ci_gate.resolve_git_scope(
                    repo,
                    event_name="pull_request",
                    candidate=fresh_merge,
                    pr_base=b1,
                    pr_head=b0,
                )

            # Mismatched candidate SHA must fail closed.
            with self.assertRaisesRegex(ci_gate.ScopeError, "does not match expected merge candidate"):
                ci_gate.resolve_git_scope(
                    repo,
                    event_name="pull_request",
                    candidate=pr_head,
                    pr_base=b1,
                    pr_head=pr_head,
                )

            # Missing or empty candidate / pr_base / pr_head on pull_request must fail closed.
            for missing_label, kwargs in [
                ("candidate", {"candidate": "", "pr_base": b1, "pr_head": pr_head}),
                ("pr-base", {"candidate": fresh_merge, "pr_base": "", "pr_head": pr_head}),
                ("pr-head", {"candidate": fresh_merge, "pr_base": b1, "pr_head": ""}),
            ]:
                with self.subTest(missing=missing_label):
                    with self.assertRaisesRegex(ci_gate.ScopeError, f"explicit --{missing_label}"):
                        ci_gate.resolve_git_scope(repo, event_name="pull_request", **kwargs)

    def test_6_failed_and_cancelled_jobs_block_gate(self) -> None:
        applicable, _ = ci_gate.plan_applicability(["crates/electra-review/src/lib.rs"])
        plan_dict = {
            "event_name": "pull_request",
            "candidate_sha": "a" * 40,
            "base_sha": "b" * 40,
            "changed_file_count": 1,
            "applicable": applicable,
        }

        for status in ("failure", "cancelled"):
            with self.subTest(failing="packages", status=status):
                needs = _needs_from_plan(applicable, overrides={"packages": status})
                verdict = ci_gate.evaluate_verdict("success", plan_dict, needs)
                self.assertFalse(verdict.passed)
                self.assertEqual(verdict.mode, "failed")

            with self.subTest(failing="identity", status=status):
                needs = _needs_from_plan(applicable, overrides={"identity": status})
                verdict = ci_gate.evaluate_verdict("success", plan_dict, needs)
                self.assertFalse(verdict.passed)

            with self.subTest(failing="non_applicable", status=status):
                needs = _needs_from_plan(applicable, overrides={"board-replay": status})
                verdict = ci_gate.evaluate_verdict("success", plan_dict, needs)
                self.assertFalse(verdict.passed)

            with self.subTest(failing="scope", status=status):
                needs = _needs_from_plan(applicable, scope=status)
                verdict = ci_gate.evaluate_verdict(status, None, needs)
                self.assertFalse(verdict.passed)

    def test_7_merge_group_semantics_single_and_batched(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp)
            b0 = _init_repo(repo)

            # PR 1 changes board crate.
            _git(repo, "checkout", "-b", "pr1")
            _commit_files(
                repo,
                {"crates/electra-board/src/lib.rs": "pub fn board() { let _ = 1; }\n"},
                "pr1 board",
            )
            # PR 2 changes a workflow file.
            _git(repo, "checkout", b0)
            _git(repo, "checkout", "-b", "pr2")
            _commit_files(
                repo,
                {".github/workflows/pr-gate.yml": "name: Electra PR Gate\n# v2\n"},
                "pr2 workflow",
            )

            # Merge queue builds batched branch starting at b0 merging pr1 then pr2.
            _git(repo, "checkout", "--detach", b0)
            _git(repo, "merge", "--no-ff", "--no-edit", "pr1")
            _git(repo, "merge", "--no-ff", "--no-edit", "pr2")
            queue_head = _git(repo, "rev-parse", "HEAD")

            plan = ci_gate.resolve_git_scope(
                repo,
                event_name="merge_group",
                candidate=queue_head,
                base=b0,
                merge_group_head=queue_head,
            )
            self.assertEqual(plan.base_sha, b0)
            self.assertEqual(plan.candidate_sha, queue_head)
            self.assertEqual(
                set(plan.applicable_optional),
                {"packages", "native-schematic", "board-replay", "workflow-lint"},
            )

            # Missing --candidate on merge_group must fail closed.
            with self.assertRaisesRegex(ci_gate.ScopeError, "explicit --candidate"):
                ci_gate.resolve_git_scope(
                    repo,
                    event_name="merge_group",
                    base=b0,
                    merge_group_head=queue_head,
                )

            # Missing or empty --merge-group-head on merge_group must fail closed.
            for missing_mgh in (None, ""):
                with self.subTest(merge_group_head=missing_mgh):
                    with self.assertRaisesRegex(ci_gate.ScopeError, "explicit --merge-group-head"):
                        ci_gate.resolve_git_scope(
                            repo,
                            event_name="merge_group",
                            candidate=queue_head,
                            base=b0,
                            merge_group_head=missing_mgh,
                        )

            # Mismatched --merge-group-head on merge_group must fail closed.
            with self.assertRaisesRegex(ci_gate.ScopeError, "merge_group head"):
                ci_gate.resolve_git_scope(
                    repo,
                    event_name="merge_group",
                    candidate=queue_head,
                    base=b0,
                    merge_group_head=b0,
                )

            # Missing --base on merge_group must fail closed.
            with self.assertRaisesRegex(ci_gate.ScopeError, "explicit --base"):
                ci_gate.resolve_git_scope(
                    repo,
                    event_name="merge_group",
                    candidate=queue_head,
                    merge_group_head=queue_head,
                )

            # Non-ancestor --base on merge_group must fail closed.
            _git(repo, "checkout", b0)
            _git(repo, "checkout", "-b", "unrelated")
            unrelated = _commit_files(repo, {"README.md": "diverged\n"}, "unrelated")
            _git(repo, "checkout", queue_head)
            with self.assertRaisesRegex(ci_gate.ScopeError, "not an ancestor"):
                ci_gate.resolve_git_scope(
                    repo,
                    event_name="merge_group",
                    candidate=queue_head,
                    base=unrelated,
                    merge_group_head=queue_head,
                )

    def test_cli_end_to_end_plan_github_output_and_verdict(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            repo = root / "repo"
            repo.mkdir()
            base_sha = _init_repo(repo)
            _git(repo, "checkout", "-b", "pr-docs")
            pr_head = _commit_files(repo, {"README.md": "updated readme\n"}, "readme")
            _git(repo, "checkout", "main")
            _git(repo, "merge", "--no-ff", "--no-edit", "pr-docs")
            merge_sha = _git(repo, "rev-parse", "HEAD")

            gh_out = root / "github_output.txt"
            summary = root / "summary.md"

            stdout = io.StringIO()
            with redirect_stdout(stdout):
                rc = ci_gate.main(
                    [
                        "plan",
                        "--repo",
                        str(repo),
                        "--event-name",
                        "pull_request",
                        "--candidate",
                        merge_sha,
                        "--pr-base",
                        base_sha,
                        "--pr-head",
                        pr_head,
                        "--github-output",
                        str(gh_out),
                    ]
                )
            self.assertEqual(rc, 0)

            output_lines = dict(
                line.split("=", 1) for line in gh_out.read_text(encoding="utf-8").splitlines()
            )
            self.assertEqual(output_lines["candidate_sha"], merge_sha)
            self.assertEqual(output_lines["base_sha"], base_sha)
            self.assertEqual(output_lines["packages"], "false")
            self.assertEqual(output_lines["workflow_lint"], "false")
            compact_plan = json.loads(output_lines["plan_json"])

            needs_json = json.dumps(_needs_from_plan(compact_plan["applicable"]))
            verdict_out = io.StringIO()
            with redirect_stdout(verdict_out):
                rc_pass = ci_gate.main(
                    [
                        "verdict",
                        "--scope-result",
                        "success",
                        "--plan-json",
                        output_lines["plan_json"],
                        "--needs-json",
                        needs_json,
                        "--summary-file",
                        str(summary),
                    ]
                )
            self.assertEqual(rc_pass, 0)
            self.assertIn("PASSED", summary.read_text(encoding="utf-8"))
            self.assertIn("intentional_no_work", summary.read_text(encoding="utf-8"))

            # Verify non-zero exit when verdict fails.
            bad_needs_json = json.dumps(
                _needs_from_plan(compact_plan["applicable"], overrides={"identity": "failure"})
            )
            verdict_fail = io.StringIO()
            with redirect_stdout(verdict_fail):
                rc_fail = ci_gate.main(
                    [
                        "verdict",
                        "--scope-result",
                        "success",
                        "--plan-json",
                        output_lines["plan_json"],
                        "--needs-json",
                        bad_needs_json,
                    ]
                )
            self.assertEqual(rc_fail, 1)

            # Verify non-zero exit when verdict fails on empty --expected-candidate.
            verdict_empty_candidate = io.StringIO()
            with redirect_stdout(verdict_empty_candidate):
                rc_empty_candidate = ci_gate.main(
                    [
                        "verdict",
                        "--scope-result",
                        "success",
                        "--plan-json",
                        output_lines["plan_json"],
                        "--needs-json",
                        needs_json,
                        "--expected-candidate",
                        "",
                    ]
                )
            self.assertEqual(rc_empty_candidate, 1)

            # Verify zero exit when --expected-candidate matches.
            verdict_matched_candidate = io.StringIO()
            with redirect_stdout(verdict_matched_candidate):
                rc_matched_candidate = ci_gate.main(
                    [
                        "verdict",
                        "--scope-result",
                        "success",
                        "--plan-json",
                        output_lines["plan_json"],
                        "--needs-json",
                        needs_json,
                        "--expected-candidate",
                        merge_sha,
                    ]
                )
            self.assertEqual(rc_matched_candidate, 0)

            # Verify non-zero exit when plan fails on invalid SHA.
            err = io.StringIO()
            with redirect_stderr(err):
                rc_plan_fail = ci_gate.main(
                    ["plan", "--repo", str(repo), "--candidate", "not-a-sha"]
                )
            self.assertEqual(rc_plan_fail, 1)

    def test_empty_diff_and_rename_out_of_watched_path(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp)
            b0 = _init_repo(repo)

            # Empty diff (base == head on local explicit base) -> intentional_no_work.
            empty_plan = ci_gate.resolve_git_scope(repo, event_name="local", base=b0)
            self.assertEqual(empty_plan.changed_files, ())
            self.assertEqual(empty_plan.applicable_optional, ())
            verdict = ci_gate.evaluate_verdict(
                "success", empty_plan.compact_dict(), _needs_from_plan(empty_plan.applicable)
            )
            self.assertTrue(verdict.passed)
            self.assertEqual(verdict.mode, "intentional_no_work")

            # Single-parent commit without --base must fail closed.
            _git(repo, "checkout", "-b", "rename-pr")
            _git(repo, "mv", "crates/electra-review/src/lib.rs", "docs/moved.rs")
            _git(repo, "commit", "-m", "rename out of crates")
            pr_head = _git(repo, "rev-parse", "HEAD")
            with self.assertRaisesRegex(ci_gate.ScopeError, "pass --base explicitly"):
                ci_gate.resolve_git_scope(repo, event_name="local")

            # Merge commit with rename from crates/ to docs/ must still trigger packages + native-schematic.
            _git(repo, "checkout", "main")
            _git(repo, "merge", "--no-ff", "--no-edit", "rename-pr")
            merge_sha = _git(repo, "rev-parse", "HEAD")
            plan = ci_gate.resolve_git_scope(
                repo,
                event_name="pull_request",
                candidate=merge_sha,
                pr_base=b0,
                pr_head=pr_head,
            )
            self.assertIn("crates/electra-review/src/lib.rs", plan.changed_files)
            self.assertIn("docs/moved.rs", plan.changed_files)
            self.assertEqual(set(plan.applicable_optional), {"packages", "native-schematic"})

    @unittest.skipIf(os.name == "nt", "POSIX special filenames (newline, backslash) test")
    def test_posix_special_filenames_and_head_named_file_in_git_diff(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp)
            b0 = _init_repo(repo)
            _git(repo, "checkout", "-b", "special-paths")
            pr_head = _commit_files(
                repo,
                {
                    "HEAD": "not a git ref\n",
                    "crates/evil\nfile.rs": "pub fn evil() {}\n",
                    ".github/workflows/bad\n.yml": "name: bad\n",
                    r"integrations/a\b/Cargo.toml": "[package]\n",
                    r"integrations/metis-probe/Cargo.foo\bar": "x\n",
                },
                "add special filenames",
            )
            _git(repo, "checkout", "main")
            _git(repo, "merge", "--no-ff", "--no-edit", "special-paths")
            merge_sha = _git(repo, "rev-parse", "HEAD")

            plan = ci_gate.resolve_git_scope(
                repo,
                event_name="pull_request",
                candidate=merge_sha,
                pr_base=b0,
                pr_head=pr_head,
            )
            self.assertIn("HEAD", plan.changed_files)
            self.assertIn("crates/evil\nfile.rs", plan.changed_files)
            self.assertIn(".github/workflows/bad\n.yml", plan.changed_files)
            self.assertIn(r"integrations/a\b/Cargo.toml", plan.changed_files)
            self.assertIn(r"integrations/metis-probe/Cargo.foo\bar", plan.changed_files)
            self.assertEqual(
                set(plan.applicable_optional),
                {"packages", "native-schematic", "mechanical-preview", "workflow-lint"},
            )

    def test_verdict_fail_closed_on_malformed_inputs_and_extra_jobs(self) -> None:
        applicable, _ = ci_gate.plan_applicability([])
        plan_dict = {
            "event_name": "pull_request",
            "candidate_sha": "a" * 40,
            "base_sha": "b" * 40,
            "changed_file_count": 0,
            "applicable": applicable,
        }

        # String-shape needs map also works.
        plain_needs = _needs_from_plan(applicable, github_shape=False)
        self.assertTrue(ci_gate.evaluate_verdict("success", plan_dict, plain_needs).passed)

        # Missing key in plan["applicable"] fails closed.
        truncated = dict(applicable)
        del truncated["workflow-lint"]
        self.assertFalse(
            ci_gate.evaluate_verdict("success", {"applicable": truncated}, plain_needs).passed
        )

        # Non-boolean value in plan["applicable"] fails closed.
        non_bool = dict(applicable)
        non_bool["packages"] = "true"  # type: ignore[assignment]
        self.assertFalse(
            ci_gate.evaluate_verdict("success", {"applicable": non_bool}, plain_needs).passed
        )

        # Unsupported status string fails closed.
        bad_status = dict(plain_needs)
        bad_status["packages"] = "neutral"
        self.assertFalse(ci_gate.evaluate_verdict("success", plan_dict, bad_status).passed)

        # Extra unexpected job fails closed regardless of status.
        for status in ("failure", "cancelled", "skipped", "success"):
            with self.subTest(extra_status=status):
                extra_job = dict(plain_needs)
                extra_job["mystery-job"] = status
                self.assertFalse(ci_gate.evaluate_verdict("success", plan_dict, extra_job).passed)

        # Missing scope job in needs map fails closed.
        missing_scope = dict(plain_needs)
        del missing_scope["scope"]
        self.assertFalse(ci_gate.evaluate_verdict("success", plan_dict, missing_scope).passed)

        # Malformed plan provenance fields fail closed.
        for bad_field, bad_value in [
            ("event_name", "push"),
            ("candidate_sha", "not-a-sha"),
            ("base_sha", ""),
        ]:
            bad_plan = dict(plan_dict)
            bad_plan[bad_field] = bad_value
            with self.subTest(bad_field=bad_field):
                self.assertFalse(ci_gate.evaluate_verdict("success", bad_plan, plain_needs).passed)

        # Expected candidate SHA cross-check passes on exact match and fails on mismatch or empty string.
        self.assertTrue(
            ci_gate.evaluate_verdict(
                "success", plan_dict, plain_needs, expected_candidate="a" * 40
            ).passed
        )
        for bad_candidate in ("c" * 40, "", "   "):
            with self.subTest(expected_candidate=bad_candidate):
                self.assertFalse(
                    ci_gate.evaluate_verdict(
                        "success", plan_dict, plain_needs, expected_candidate=bad_candidate
                    ).passed
                )

        # Malformed CLI JSON exits non-zero.
        buf = io.StringIO()
        with redirect_stdout(buf):
            rc = ci_gate.main(
                [
                    "verdict",
                    "--scope-result",
                    "success",
                    "--plan-json",
                    "{not-json",
                    "--needs-json",
                    "{}",
                ]
            )
        self.assertEqual(rc, 1)


class WorkflowWiringTests(unittest.TestCase):
    @staticmethod
    def _parse_pr_gate_jobs_and_needs(pr_gate_text: str) -> tuple[set[str], set[str]]:
        jobs: set[str] = set()
        pr_gate_needs: set[str] = set()
        in_jobs = False
        in_pr_gate_job = False
        in_pr_gate_needs = False
        for line in pr_gate_text.splitlines():
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            if not line.startswith(" "):
                in_jobs = line.strip() == "jobs:"
                in_pr_gate_job = False
                in_pr_gate_needs = False
                continue
            if not in_jobs:
                continue
            job_match = re.fullmatch(r"  ([A-Za-z0-9_-]+):\s*(?:#.*)?", line)
            if job_match:
                job_name = job_match.group(1)
                jobs.add(job_name)
                in_pr_gate_job = job_name == "pr-gate"
                in_pr_gate_needs = False
                continue
            if in_pr_gate_job:
                if re.fullmatch(r"    needs:\s*(?:#.*)?", line):
                    in_pr_gate_needs = True
                    continue
                if in_pr_gate_needs:
                    need_match = re.fullmatch(r"      -\s+([A-Za-z0-9_-]+)\s*(?:#.*)?", line)
                    if need_match:
                        pr_gate_needs.add(need_match.group(1))
                    else:
                        in_pr_gate_needs = False
        return jobs, pr_gate_needs

    def test_workflows_match_gate_contract(self) -> None:
        workflows = SCRIPTS_DIR.parent / ".github" / "workflows"
        pr_gate = (workflows / "pr-gate.yml").read_text(encoding="utf-8")

        pr_gate_jobs, pr_gate_needs = self._parse_pr_gate_jobs_and_needs(pr_gate)
        self.assertEqual(pr_gate_jobs, {"scope", "pr-gate", *ci_gate.ALL_CHECKS})
        self.assertEqual(pr_gate_needs, {"scope", *ci_gate.ALL_CHECKS})

        try:
            import yaml
        except ImportError:
            yaml = None
        if yaml is not None:
            parsed_pr_gate = yaml.safe_load(pr_gate)
            self.assertEqual(set(parsed_pr_gate["jobs"].keys()), {"scope", "pr-gate", *ci_gate.ALL_CHECKS})
            self.assertEqual(set(parsed_pr_gate["jobs"]["pr-gate"]["needs"]), {"scope", *ci_gate.ALL_CHECKS})

        for check in ci_gate.ALL_CHECKS:
            self.assertIn(f"\n  {check}:\n", pr_gate, f"pr-gate.yml missing job {check}")
            self.assertIn(f"      - {check}\n", pr_gate, f"pr-gate job missing needs entry {check}")

        for check in ci_gate.OPTIONAL_CHECK_PATTERNS:
            key = ci_gate.output_key(check)
            self.assertIn(f"      {key}: ${{{{ steps.plan.outputs.{key} }}}}", pr_gate)
            self.assertIn(f"needs.scope.outputs.{key} == 'true'", pr_gate)

        child_workflows = [
            "workspace-packages.yml",
            "native-schematic.yml",
            "ac-tree-qualification.yml",
            "board-replay.yml",
            "mechanical-preview.yml",
            "eunomia-provider-replay.yml",
            "resource-allocations.yml",
            "tyche-replay.yml",
            "windows-resources.yml",
            "released-consumers.yml",
        ]
        for filename in child_workflows:
            text = (workflows / filename).read_text(encoding="utf-8")
            with self.subTest(workflow=filename):
                self.assertIn("workflow_call:", text)
                self.assertNotIn("\n  pull_request:", text)
                self.assertNotIn("github.event.pull_request.head.sha", text)

        # A cancelled run must end at once, and its gate must not be skipped, which would count as
        # passed. `!cancelled()` gives both; no other condition does.
        gate_job = pr_gate.split("\n  pr-gate:\n", 1)[1]
        self.assertIn("\n    if: ${{ !cancelled() }}\n", "\n" + gate_job)
        self.assertNotIn("always()", "\n".join(l for l in gate_job.splitlines() if not l.lstrip().startswith("#")))
        self.assertIn("  cancel-in-progress: ${{ github.event_name == 'pull_request' }}\n", pr_gate)
        self.assertIn("&& github.event.pull_request.number || github.sha }}\n", pr_gate)

        # The run for a closed pull request only cancels: no job runs and no check of the ruleset
        # has the name of its job.
        closed = (workflows / "pr-closed.yml").read_text(encoding="utf-8")
        self.assertIn("on:\n  pull_request:\n    types: [closed]\n", closed)
        self.assertIn("\npermissions: {}\n", closed)
        self.assertIn("  group: pr-gate-${{ github.event.pull_request.number }}\n  cancel-in-progress: true\n", closed)
        self.assertEqual(self._parse_pr_gate_jobs_and_needs(closed)[0], {"stop-checks"})
        self.assertIn("\n    if: ${{ github.event.action != 'closed' }}\n", closed)

        # Every workflow in .github/workflows/ (*.yml and *.yaml) other than these two must not
        # subscribe to pull_request or merge_group or reference stale github.event.pull_request.head.sha.
        workflow_paths = sorted(
            path for pattern in ("*.yml", "*.yaml") for path in workflows.glob(pattern)
        )
        self.assertTrue(workflow_paths)
        for workflow_path in workflow_paths:
            if workflow_path.name in {"pr-gate.yml", "pr-closed.yml"}:
                continue
            text = workflow_path.read_text(encoding="utf-8")
            with self.subTest(all_workflows=workflow_path.name):
                self.assertNotIn("\n  pull_request:", text)
                self.assertNotIn("\n  merge_group:", text)
                self.assertNotIn("github.event.pull_request.head.sha", text)

        release_identity = (workflows / "release-identity.yml").read_text(encoding="utf-8")
        self.assertNotIn("\n  pull_request:", release_identity)
        self.assertNotIn("\n  merge_group:", release_identity)

        board_replay = (workflows / "board-replay.yml").read_text(encoding="utf-8")
        self.assertIn("\n  board-replay:\n", board_replay)
        self.assertNotIn("\n  replay:\n", board_replay)

        tyche_replay = (workflows / "tyche-replay.yml").read_text(encoding="utf-8")
        self.assertIn("\n  tyche-replay:\n", tyche_replay)
        self.assertNotIn("\n  replay:\n", tyche_replay)
        self.assertIn('"$EVENT_NAME" != "merge_group"', tyche_replay)
        self.assertIn("rev-list --parents -n 1 HEAD --", tyche_replay)

        ac_tree = (workflows / "ac-tree-qualification.yml").read_text(encoding="utf-8")
        self.assertIn('"$EVENT_NAME" != "merge_group"', ac_tree)
        self.assertIn("rev-list --parents -n 1 HEAD --", ac_tree)
        self.assertIn("BASE_REVISION=%s", ac_tree)
        self.assertIn("$GITHUB_ENV", ac_tree)

        self.assertIn("--merge-group-head", pr_gate)
        self.assertIn("--expected-candidate", pr_gate)


if __name__ == "__main__":
    unittest.main()
