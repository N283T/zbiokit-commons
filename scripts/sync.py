#!/usr/bin/env python3
"""Copy and audit zbiokit-commons files stamped with source provenance.

Header convention (first line of any copied file):
    // zbiokit-commons: <rel-path> @ <commit> (mode: synced | forked)

Modes:
    synced  Verbatim copy; `update` may overwrite it when upstream changes.
    forked  Specialized in the target tool; `update` never overwrites it,
            only reports whether upstream has newer commits.

Usage:
    python3 scripts/sync.py copy <src-rel-path> <dest-file> [--forked]
    python3 scripts/sync.py update <target-repo> [--dry-run]
    python3 scripts/sync.py audit <target-repo-or-parent-dir>
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
HEADER_RE = re.compile(
    r"^// zbiokit-commons: (?P<src>\S+) @ (?P<commit>[0-9a-f]+(?:\+dirty)?|unversioned) "
    r"\(mode: (?P<mode>synced|forked)\)\n"
)


def current_commit() -> str:
    try:
        out = subprocess.run(
            ["git", "-C", str(ROOT), "rev-parse", "--short", "HEAD"],
            check=True,
            capture_output=True,
            text=True,
        )
    except (subprocess.CalledProcessError, FileNotFoundError):
        return "unversioned"
    dirty = subprocess.run(
        ["git", "-C", str(ROOT), "status", "--porcelain", "--", "src"],
        check=True,
        capture_output=True,
        text=True,
    )
    return out.stdout.strip() + ("+dirty" if dirty.stdout.strip() else "")


def stamp_header(src_rel: str, commit: str, mode: str) -> str:
    return f"// zbiokit-commons: {src_rel} @ {commit} (mode: {mode})\n"


def strip_existing_header(text: str) -> str:
    return HEADER_RE.sub("", text, count=1)


def cmd_copy(args: argparse.Namespace) -> int:
    src_rel = args.src.lstrip("./")
    src_path = (ROOT / src_rel).resolve()
    if not src_path.is_file() or ROOT not in src_path.parents:
        sys.exit(f"error: {src_rel} is not a file inside {ROOT}")

    mode = "forked" if args.forked else "synced"
    commit = current_commit()
    dest = Path(args.dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    body = strip_existing_header(src_path.read_text(encoding="utf-8"))
    dest.write_text(stamp_header(src_rel, commit, mode) + body, encoding="utf-8")
    print(f"copied {src_rel} -> {dest} ({mode} @ {commit})")
    return 0


def scan_stamped_files(base: Path) -> list[tuple[Path, str, str, str]]:
    skip = {".git", ".zig-cache", "zig-out", "zig-pkg", ".pixi", "vendor", "node_modules"}
    found: list[tuple[Path, str, str, str]] = []
    for path in sorted(base.rglob("*.zig")):
        if any(part in skip for part in path.parts):
            continue
        try:
            with path.open("r", encoding="utf-8") as fh:
                first = fh.readline()
        except OSError:
            continue
        m = HEADER_RE.match(first)
        if m:
            found.append((path, m.group("src"), m.group("commit"), m.group("mode")))
    return found


def cmd_update(args: argparse.Namespace) -> int:
    target = Path(args.target).resolve()
    commit = current_commit()
    entries = scan_stamped_files(target)
    if not entries:
        print(f"no zbiokit-commons stamped files found under {target}")
        return 0

    for dest, src_rel, old_commit, mode in entries:
        src_path = ROOT / src_rel
        if not src_path.is_file():
            print(f"WARN  {dest}: upstream missing ({src_rel})")
            continue
        if mode == "forked":
            status = "up-to-date" if old_commit == commit else f"forked @ {old_commit} (upstream @ {commit})"
            print(f"SKIP  {dest}: {status}")
            continue
        body = strip_existing_header(src_path.read_text(encoding="utf-8"))
        new_text = stamp_header(src_rel, commit, "synced") + body
        if dest.read_text(encoding="utf-8") == new_text:
            print(f"OK    {dest} ({src_rel} @ {commit})")
            continue
        if args.dry_run:
            print(f"WOULD UPDATE {dest} ({old_commit} -> {commit})")
        else:
            dest.write_text(new_text, encoding="utf-8")
            print(f"UPDATED {dest} ({old_commit} -> {commit})")
    return 0


def cmd_audit(args: argparse.Namespace) -> int:
    base = Path(args.target).resolve()
    commit = current_commit()
    entries = scan_stamped_files(base)
    if not entries:
        print(f"no stamped files under {base}")
        return 0
    for dest, src_rel, old_commit, mode in entries:
        drift = "current" if old_commit == commit else f"behind (upstream {commit})"
        print(f"{mode:6s}  {old_commit:12s}  {drift:24s}  {src_rel:28s}  {dest}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_copy = sub.add_parser("copy", help="Copy a commons file with provenance header")
    p_copy.add_argument("src", help="Relative path inside zbiokit-commons (e.g. src/io/gzip.zig)")
    p_copy.add_argument("dest", help="Destination file path")
    p_copy.add_argument("--forked", action="store_true", help="Mark as forked (manual merge only)")
    p_copy.set_defaults(func=cmd_copy)

    p_upd = sub.add_parser("update", help="Update synced files in a target repo")
    p_upd.add_argument("target", help="Target repository directory")
    p_upd.add_argument("--dry-run", action="store_true")
    p_upd.set_defaults(func=cmd_update)

    p_aud = sub.add_parser("audit", help="Report all stamped files and drift")
    p_aud.add_argument("target", help="Repository or parent directory to scan")
    p_aud.set_defaults(func=cmd_audit)

    args = parser.parse_args()
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
