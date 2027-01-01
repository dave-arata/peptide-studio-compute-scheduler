"""Exercise the public Scheduler request bridge in a disposable local queue."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
import studio_motion as motion
import studio_modes as modes
import studio_panel as panel
import studio_pdb
import studio_queue as q
import test_helicity as fixtures


def call(op, **params):
    return panel.request(q,'request',dict(action='motion',op=op,**params))


class MotionQueue(unittest.TestCase):
    def setUp(self):
        self.base=Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.object(q,'HOME',self.base/'queue'))
        self.enterContext(patch.object(q,'wake',lambda:None))
        self.enterContext(patch.dict(q.PY,main=Path(sys.executable)))
        self.enterContext(patch.object(studio_pdb,'CACHE',self.base/'cache'))

    def finish(self,key,module):
        with q.db() as c:
            row=c.execute('SELECT * FROM jobs WHERE id=?',(key,)).fetchone()
        self.assertEqual((row['kind'],row['device'],row['state']),(module.KIND,'cpu','Queued'))
        params=q.validate(q.catalog()[row['kind']],json.loads(row['params']))
        out=q.folder(row)
        out.mkdir(parents=True,exist_ok=True)
        module.run(row['kind'],params,out)
        motion.seal(q,key,row['kind'],params,out)
        with q.db(True) as c:
            q.setstate(c,key,'Complete','OK')
        return call('result',id=key),out

    def test_modes_bridge(self):
        ids={s['id'] for s in q.request(dict(action='catalog'))['types']}
        self.assertTrue({modes.KIND,motion.KIND}<=ids)
        task=call('modes',pdb=fixtures.SOURCE.read_text(),cutoff=12,count=3)
        self.assertEqual(call('list')[0]['id'],task['id'])
        with self.assertRaises(ValueError):
            call('result',id=task['id'])
        result,out=self.finish(task['id'],modes)
        self.assertEqual(len(result['modes']),3)
        self.assertEqual(len(result['sites']),76)
        (out/modes.RESULT).write_bytes(b'{}')
        with self.assertRaisesRegex(ValueError,'changed'):
            call('result',id=task['id'])

    def test_production_replicas_and_stale_input(self):
        data=fixtures.Samples('test_missing_intervals_and_replica_weighting')
        self.addCleanup(data.doCleanups)
        data.setUp()
        args=dict(id=fixtures.PARENT,runs=[1,2],every=1,startPs=0,endPs=20)
        with self.assertRaises(ValueError):
            call('helicity',token='0'*64,**args)
        task=call('helicity',token=fixtures.META['token'],**args)
        report,_=self.finish(task['id'],motion)
        self.assertEqual(report['mean'],.375)
        self.assertEqual(report['runs'][0]['times'],[2,4,14,16])
        self.assertEqual(call('list')[0]['kind'],'helicity')


if __name__=='__main__':
    unittest.main()
