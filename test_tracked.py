"""Generic status attachment tests. No worker launch or network traffic."""
import json
from pathlib import Path
import tempfile
import time
import unittest
from unittest.mock import patch

import studio_panel as panel
import studio_queue as queue
import studio_tracked as tracked


class Tracking(unittest.TestCase):
    def setUp(self):
        root=tempfile.TemporaryDirectory()
        self.addCleanup(root.cleanup)
        self.home=Path(root.name)
        (self.home/'tracked').mkdir()
        sub=patch.object(queue,'HOME',self.home)
        sub.start()
        self.addCleanup(sub.stop)
        self.key='f'*32
        self.dest=self.home/'tracked'/(self.key+'.json')
        self.data=dict(version=1,id=self.key,name='New experiment',title='Alignment',kind='example',
                       host='local',device='cpu',pct=40,updated=time.time(),state='Running',
                       completed='2 of 5',message='Two inputs complete',
                       steps=[dict(label='Part 3',state='Running',detail='Reading coordinates')])

    def display(self,**changes):
        self.dest.write_text(json.dumps(dict(self.data,**changes)))
        snapshot=dict(queue=dict(items=[],paused=False,status='Ready'),free=12.0,updated='now',
                      summaryName='Old experiment',percent=100,history=[],backups=[])
        with patch.object(panel,'_snapshot',return_value=snapshot),patch.object(queue,'wake',side_effect=AssertionError):
            return panel.read_queue(queue)

    def test_progress_and_terminal_history(self):
        d=self.display()
        self.assertEqual(d['summary']['name'],self.data['name'])
        self.assertEqual(d['summary']['percent'],40)
        self.assertEqual(len(d['history']),0)
        self.assertTrue(next(m for m in d['fleet'] if m['id']=='local')['active'])
        row=d['items'][0]
        self.assertTrue(row['tracked'])
        self.assertEqual(row['steps'],self.data['steps'])
        self.assertFalse(row['canMove'])
        self.assertRaises(ValueError,panel.request,queue,'change',dict(id=row['id'],action='cancel'))
        self.assertRaises(ValueError,tracked.report,queue,row['id'],'example')
        d=self.display(state='Complete',pct=100,report={'metric':3})
        self.assertEqual(d['history'][0]['sourceId'],'job:'+row['id'])
        self.assertFalse(next(m for m in d['fleet'] if m['id']=='local')['active'])
        self.assertEqual(tracked.report(queue,row['id'],'example')['report'],{'metric':3})
        self.assertRaises(ValueError,tracked.report,queue,row['id'],'other')
        with queue.db() as c:self.assertFalse(c.execute('SELECT 1 FROM jobs').fetchone())

    def test_stale_and_malformed(self):
        d=self.display(updated=time.time()-3600)
        self.assertEqual(d['items'][0]['state'],'Offline')
        self.assertEqual(d['items'][0]['pct'],40)
        self.assertFalse(next(m for m in d['fleet'] if m['id']=='local')['active'])
        for patch_data in (dict(pct=200),dict(state='launch'),dict(id='x'*32),dict(steps=[42])):
            self.assertFalse(self.display(**patch_data)['items'])
        self.assertRaises(ValueError,tracked.report,queue,'tracked:../../foo','example')
