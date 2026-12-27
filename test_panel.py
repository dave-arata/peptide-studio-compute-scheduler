"""Offline parity checks for the active and detached Designer Scheduler panels."""
import json
from pathlib import Path
import tempfile
import time
import unittest
from unittest.mock import patch

import studio_panel as panel
import studio_queue as q
import studio_devices as devices
import studio_fleet as fleet


def source(key,available=True):
    return dict(id=key,name=key,gpu='GPU',auto=key!='colab',idleOnly=False,available=available)


def status(**overrides):
    base=dict(id='a'*32,device='gpu',state='Running',assigned='node',target='auto',idle=False,
              name='Sample',rate=67.5)
    base.update(overrides)
    return base


class Display(unittest.TestCase):
    def test_completed_job_access_without_monitor(self):
        import studio_bridge
        item=dict(id='d'*32,name='Loop prediction',title='Predict loop conformations',
                  state='Complete',finished=True,stamp='12:00',updated=21)
        view=dict(items=[item,dict(item,id='b'*32,state='Running',finished=False)])
        with patch.object(studio_bridge,'desktop_data',side_effect=OSError(),create=True), \
             patch.object(q,'view',return_value=view):
            history=panel._records(panel._snapshot(q),'history')
        self.assertEqual([r['sourceId'] for r in history],['job:'+item['id']])
        self.assertFalse(history[0]['canOpen'])

    def test_host_identity_and_rate(self):
        rows=panel._fleet([source('auto'),source('local'),source('node'),source('colab',None)],
              [status()], [status(id='campaign-0',host='local',state='Complete',rate=None)],
              {'local':(1,26),'colab':(1,84),'node':(0,60)})
        self.assertEqual([r['source'] for r in rows],['Local','SSH','Cloud'])
        self.assertEqual([r['active'] for r in rows],[False,True,False])
        self.assertEqual([r['rate'] for r in rows],[None,67.5,None])
        self.assertEqual([r['lastRate'] for r in rows],[26,60,84])
        self.assertEqual(rows[0]['jobIds'],['campaign-0'])
        self.assertFalse(rows[2]['jobIds'])

    def test_idle_failed_and_unmeasured(self):
        for job,state in [(status(idle=True),'Reserved'),(status(state='Held'),'Inactive'),
                          (status(state='Queued'),'Inactive'),(status(device='cpu'),'Active')]:
            row=panel._fleet([source('node')],[job],[],{})[0]
            self.assertEqual(row['state'],state)
            self.assertIsNone(row['rate'])
        row=panel._fleet([source('node',False)],[],[],{})[0]
        self.assertEqual(row['state'],'Unavailable')
        self.assertIsNone(row['lastRate'])
        self.assertEqual(panel._measure('run 4, 120 ps, 14.22 ns/day'),14.22)
        for bad in ('—','NaN','Inf',0,-1,None):
            self.assertIsNone(panel._speed(bad))

    def test_safe_record_revalidation(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            (root/'work').mkdir()
            good=root/'work/report.txt'
            denied=root/'work/script.cmd'
            outside=root/'notes.txt'
            for p in good,denied,outside:
                p.write_text('fixture',encoding='utf8')
            rows=[dict(title=str(i),path=str(p)) for i,p in enumerate((good,denied,outside))]
            ids=[r['id'] for r in panel._records({'history':rows},'history')]
            rows.reverse()
            with patch.object(q,'ROOT',root/'work'),patch.object(panel,'_snapshot',return_value={'history':rows}):
                self.assertEqual(panel._open_path(q,dict(id=ids[0],what='record')),good)
                for bad in (ids[1],ids[2],str(good),'history-fake'):
                    with self.assertRaises(ValueError):
                        panel._open_path(q,dict(id=bad,what='record'))

    def test_operations_are_scoped(self):
        with patch.object(q,'request') as request,patch.object(fleet,'has_cloud',return_value=False):
            for action in ('drop','release','cancel','colabConnect','device','run'):
                with self.assertRaises(ValueError):
                    panel.request(q,'request',dict(action=action))
            request.assert_not_called()
        with self.assertRaises(ValueError):
            panel.request(q,'campaign',dict(id='bad',action='cancel'))

    def test_ephemeral_queue(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(q,'HOME',Path(tmp)),patch.object(q,'wake') as wake:
            key='b'*32
            with q.db(True) as c:
                c.execute('INSERT INTO jobs VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?)',
                         (key,1,'inspect','Inspection','Local task',json.dumps(dict(peptide='sample.pdb')),
                          'cpu',0,'Held','Review',0,time.time(),time.time()))
                c.execute('INSERT INTO routes(id,target) VALUES(?,?)',(key,'local'))
            config=panel.request(q,'request',dict(action='deviceList'))
            self.assertEqual(config['schedulerRoot'],str(q.ROOT))
            self.assertNotIn('key',config['devices'][0])
            self.assertNotIn('fingerprint',config['devices'][0])
            data=panel.request(q,'request',dict(action='catalog',saved='job:'+key))
            self.assertEqual(data['saved']['name'],'Local task')
            self.assertIn('outputs',data)
            view=panel.request(q,'queue',{})
            self.assertTrue(view['items'][0]['canEdit'])
            self.assertFalse(view['items'][0]['canLog'])
            panel.request(q,'change',dict(action='pauseQueue'))
            self.assertTrue(panel.request(q,'queue',{})['paused'])
            panel.request(q,'change',dict(action='cancel',id=key))
            self.assertEqual(q.view()['items'][0]['state'],'Cancelled')
            self.assertTrue(all(a.args==() for a in wake.call_args_list))


if __name__=='__main__':
    unittest.main()

