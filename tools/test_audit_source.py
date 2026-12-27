"""Exercise the public inventory command in isolated trees, not this checkout."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


class InventoryTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.parent = Path(temp.name)
        self.root = self.parent / 'archive'
        self.script = self.root / 'tools' / 'audit_source.py'
        self.script.parent.mkdir(parents=True)
        shutil.copyfile(Path(__file__).with_name('audit_source.py'), self.script)
        self.source = self.root / 'core.mbt'
        self.source.write_text('x\n' * 1400 + '// ignored\n' * 100, encoding='utf-8')
        (self.root / 'extra_wbtest.mbt').write_text('x\n' * 2000, encoding='utf-8')
        self.env = {k: v for k, v in os.environ.items() if not k.startswith('GIT_')}
        self.env.update(GIT_CONFIG_NOSYSTEM='1', GIT_CONFIG_GLOBAL=os.devnull)

    def check_inventory(self, commits, *, env=None, passed=True):
        p = subprocess.run([sys.executable, '-B', '-O', str(self.script)],
                           env=env or self.env, cwd=self.parent, capture_output=True, text=True)
        self.assertEqual(p.returncode == 0, passed, p.stderr)
        result = json.loads(p.stdout)
        self.assertEqual(result['commits'], commits)
        self.assertEqual(result['production_physical'], len(self.source.read_text().splitlines()))
        self.assertEqual(result['substantive_nonblank'], self.source.read_text().count('x'))

    def test_archive_and_both_source_limits(self):
        self.check_inventory(None)
        for content in ['x\n' * 1499, 'x\n' * 1399 + '// comment\n' * 101]:
            self.source.write_text(content, encoding='utf-8')
            self.check_inventory(None, passed=False)

    def test_without_git_executable(self):
        (self.root / '.git').mkdir()
        self.check_inventory(None, env=dict(self.env, PATH=''))

    @unittest.skipUnless(shutil.which('git'), 'requires Git')
    def test_no_parent_or_incomplete_history(self):
        def git(root, *args):
            subprocess.run(['git', '-c', 'user.name=Test', '-c', 'user.email=test@example.invalid',
                            *args], cwd=root, env=self.env, check=True, capture_output=True)
        git(self.parent, 'init')
        git(self.parent, 'commit', '--allow-empty', '-m', 'parent')
        self.check_inventory(None)
        git(self.root, 'init')
        self.check_inventory(None)
        for i in range(2):
            git(self.root, 'commit', '--allow-empty', '-m', str(i))
        self.check_inventory(2, env=dict(self.env, GIT_DIR=str(self.parent / '.git')))
        head = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=self.root, env=self.env)
        (self.root / '.git' / 'shallow').write_bytes(head)
        self.check_inventory(None)


if __name__ == '__main__':
    unittest.main()
