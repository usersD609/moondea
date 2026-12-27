"""Reproducible conservative source/history inventory (no credentials)."""
import json
import os
from pathlib import Path
import re
import subprocess


def commit_count(root):
    # An extracted archive may itself be inside an unrelated checkout.
    git_dir = root / '.git'
    if not git_dir.exists():
        return None
    env = {k: v for k, v in os.environ.items() if not k.startswith('GIT_')}

    def git(*args):
        return subprocess.check_output(
            ['git', '--git-dir', str(git_dir), *args], cwd=root, env=env,
            text=True, stderr=subprocess.DEVNULL,
        ).strip()

    try:
        if git('rev-parse', '--is-shallow-repository') != 'false':
            return None
        return int(git('rev-list', '--count', 'HEAD'))
    except (OSError, subprocess.CalledProcessError, ValueError):
        return None


def inventory(root):
    rows = []
    for path in sorted(root.glob('*.mbt')):
        if path.name.endswith(('_test.mbt', '_wbtest.mbt')):
            continue
        lines = path.read_text(encoding='utf-8').splitlines()
        substantive = sum(bool(re.search('[A-Za-z0-9_]', line)) for line in lines
                          if not line.lstrip().startswith('//'))
        rows.append({'path': path.name, 'physical': len(lines), 'substantive_nonblank': substantive})
    return {
        'core_files': rows,
        'production_physical': sum(r['physical'] for r in rows),
        'substantive_nonblank': sum(r['substantive_nonblank'] for r in rows),
        'commits': commit_count(root),
        'excluded': 'tests, generated interfaces, examples, Python verification, docs and configuration',
    }


if __name__ == '__main__':
    result = inventory(Path(__file__).resolve().parents[1])
    print(json.dumps(result, indent=2))
    if result['production_physical'] < 1500 or result['substantive_nonblank'] < 1400:
        raise SystemExit('Production source below inventory thresholds (1500 physical / 1400 substantive)')
