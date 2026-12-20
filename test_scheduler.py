"""Run with the app's Windows Python. All writes are confined to a temporary project."""
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
import venv

class SchedulerTest(unittest.TestCase):
    def test_catalog_and_held_inspection(self):
        with tempfile.TemporaryDirectory() as name:
            root = Path(name)
            for source in Path(__file__).parent.glob("*.py"):
                if source.name != "test_scheduler.py":
                    shutil.copyfile(source, root / source.name)
            venv.EnvBuilder(with_pip=False).create(root / ".venv")
            (root / "input.pdb").write_text(
                "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C  \n"
                "ATOM      2  CA  GLY A   2       3.800   0.000   0.000  1.00 20.00           C  \nEND\n",
                encoding="ascii")
            subprocess.run([sys.executable, "-X", "utf8", "-c", TEST],
                           cwd=root, check=True, timeout=45)

TEST = """
from pathlib import Path
from unittest.mock import patch
import studio_devices as devices
import studio_dispatch as dispatch
import studio_queue as queue
assert queue.ROOT == Path.cwd()
assert list(devices.builtin()) == ['local']
assert set(queue.catalog()) == set(queue.protocols.PUBLIC)
assert not queue.view()['items']
request = dict(kind='inspect', hold=True, target='local', name='Designer inspection',
               params=dict(peptide=str(Path('input.pdb').resolve()), chain='', positions='', radius=4.0))
with patch.object(queue, 'wake') as wake:
    key = queue.submit(request)['id']
    assert queue.view()['items'][0]['state'] == 'Held'
    wake.assert_not_called()
    queue.change('release', key)
    wake.assert_called_once()
with patch.object(dispatch.shutil, 'disk_usage') as disk:
    disk.return_value.free = 8 * 1024**3
    dispatch.dispatch()
row = queue.view()['items'][0]
assert row['state'] == 'Complete', (row['message'], Path(row['log']).read_text(encoding='utf8'))
assert 'Chain A   2 positions' in (Path(row['folder']) / 'report.txt').read_text(encoding='utf8')
request['params']['radius'] = -1
try:
    queue.submit(request)
except ValueError:
    pass
else:
    raise AssertionError('Invalid contact radius was accepted')
"""

if __name__ == "__main__":
    unittest.main()
