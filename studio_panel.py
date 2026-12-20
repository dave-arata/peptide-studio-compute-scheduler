"""Bounded UI contract for the two Designer queue views. No credentials or task paths."""
import json
import re
import time
import studio_devices as devices
import studio_fleet as fleet

def sources(q,c):
    result=[]
    config=devices.registry(c)
    for key,d in config.items():
        sample=devices.sample(c,key)
        available=(True if key=='local' else sample.get('available') if time.time()-sample.get('checked',0)<90 else None)
        result.append(dict(id=key,name=d['name'],gpu=d['gpu'],auto=d['auto'],available=available,
                           kinds=devices.supported(d)))
    enabled={k for d in result if d['auto'] for k in d['kinds']}
    result.insert(0,dict(id='auto',name='Automatic',gpu='',auto=True,available=None,kinds=sorted(enabled)))
    if fleet.has_cloud():
        result.append(dict(id='colab',name='Free Colab T4',gpu='Tesla T4',available=None,auto=False,
                           kinds=['md_dynamics']))
    return result


def read_queue(q):
    view=q.view()
    items=[]
    with q.db() as c:
        choices=sources(q,c)
        links={r['id']:r for r in c.execute('SELECT id,tool,revision FROM designer_links')}
        for r in view['items']:
            job={k:r[k] for k in ('id','name','title','kind','device','target','assigned','state','pct','message','stamp')}
            linked=links.get(r['id'])
            settings=fleet.policy(c,r['id'])
            tool=linked['tool'] if linked else ''
            targets=fleet.targets(r,choices)
            out=q.folder(r)
            if r['state']!='Running' and (out/'task.json').exists() and not ((out/'transfer-ready.json').is_file() and (out/'paused').is_file()):
                targets=[]
            job.update(designer=bool(linked),revision=linked['revision'] if linked else None,tool=tool,
                       pausable=bool(r['pausable']),checkpoint=fleet.checkpoint(q.folder(r)),
                       canFastest=r['device']=='gpu' and fleet.movable(r['kind'],r['params']),
                       fastest=bool(settings['fastest']),pendingTarget=settings['pending'],
                       targets=targets,canMove=len(targets)>1 and not settings['pending'],
                       playable=tool=='dynamics' and r['state']=='Complete')
            items.append(job)
    return dict(connected=True,devices=choices,items=items,campaign=[],
                paused=view['paused'],status=view['status'])


def request(q,operation,req):
    if operation=='queue':
        return read_queue(q)
    key=req.get('id','')
    action=req.get('action')
    if operation=='change' and action in ('pauseQueue','startQueue'):
        q.change(action,'')
        return dict(message='Dispatch paused.' if action=='pauseQueue' else 'Dispatch resumed.')
    if not isinstance(key,str) or not re.fullmatch('[0-9a-f]{32}',key):
        raise ValueError('Choose a queue task.')
    if operation=='change' and action in ('release','pause','cancel','up','down','hold'):
        q.change(action,key,req.get('confirm') is True)
        return dict(message='Task updated.')
    if operation=='move':
        return fleet.move(q,key,req.get('target'),req.get('fastest',False))
    if operation=='playback':
        import studio_playback
        return studio_playback.request(q,req)
    raise ValueError('Unsupported queue operation.')
