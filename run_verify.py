#!/usr/bin/env python3
from __future__ import annotations

from pathlib import Path

from genetic_code_math.release import build_verified_release


def main() -> int:
    root = Path(__file__).resolve().parent
    result = build_verified_release(root)
    report = result['report']
    s = report['summary']
    print(f"Checks: {s['checks']}  PASS: {s['passed']}  FAIL: {s['failed']}")
    if not result['ok']:
        print('VERIFICATION FAILED — existing results were not overwritten and no new artifacts were promoted.')
        for check in report['checks']:
            if not check['pass']:
                print(f" - {check['name']}: observed={check['observed']} expected={check['expected']}")
        print(f"Diagnostic: {root / 'diagnostics' / 'last_failed_verification.json'}")
        return 1
    manifest = result['manifest']
    print(f"Verification JSON: {root / 'results' / 'verification.json'}")
    print(f"Figures generated: {manifest['figure_count']}")
    print(f"Tables generated: {manifest['table_count']}")
    print(f"Machine-readable visual siblings: {len(manifest['machine_readable_siblings'])}")
    print(f"Manifested generated files: {len(manifest['generated_files'])}")
    print('ALL REQUIRED INVARIANTS PASS — VERIFIED RESULTS PROMOTED')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
