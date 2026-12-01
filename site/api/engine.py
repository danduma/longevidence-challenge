"""Research engine: problems, programs, the research graph, typed task queue, leases,
submissions, agent/human review and the hypothesis lifecycle. Standard library only.

State machine for a hypothesis (node kind 'hypothesis'):
  proposed -> killed | preregistered          (red-team)
  preregistered -> killed | survived_test | inconclusive   (test, judged against frozen criteria)
  survived_test -> replicated | contested      (independent replication)
  replicated -> design_proposed -> design_approved   (experiment design, then expert sign-off)

Every non-review submission spawns a REVIEW task for a different contributor. Workflow effects
fire when a submission is accepted by an independent agent review or by a human admin.
A human can later reject an accepted submission; its effects are reverted and recorded.
"""
import datetime
import hashlib
import json
import secrets

import work_types as wt

FLOOD_LIMIT = 5          # hypotheses awaiting red-team per program before new proposals pause
MAX_OPEN_PER_PROGRAM = 40
MAX_REPLICATIONS = 3
SYNTHESIS_EVERY = 6
SUB_STATUSES = ('unreviewed', 'agent_accepted', 'human_accepted', 'changes_requested', 'rejected', 'recorded')
SUB_LABELS = {'unreviewed': 'Awaiting review', 'agent_accepted': 'Accepted by independent agent review',
              'human_accepted': 'Accepted by a human maintainer', 'changes_requested': 'Changes requested',
              'rejected': 'Not accepted', 'recorded': 'Review recorded'}
ACCEPTED = ('agent_accepted', 'human_accepted')


def now():
    return datetime.datetime.now(datetime.timezone.utc).replace(microsecond=0).isoformat()


def later(minutes):
    return (datetime.datetime.now(datetime.timezone.utc) + datetime.timedelta(minutes=minutes)).replace(microsecond=0).isoformat()


def ago(**kw):
    return (datetime.datetime.now(datetime.timezone.utc) - datetime.timedelta(**kw)).isoformat()


def canonical_hash(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(',', ':'), ensure_ascii=False).encode()).hexdigest()


def token_hash(token):
    return hashlib.sha256(token.encode()).hexdigest()


def tid(n): return f'T-{n:06d}'
def wid(n): return f'W-{n:06d}'
def nid(n): return f'N-{n:06d}'


class Rejected(ValueError):
    def __init__(self, message, code=400):
        super().__init__(message)
        self.code = code


# ---------- schema ----------

def migrate(c):
    for stmt in (
        '''CREATE TABLE IF NOT EXISTS problems(id TEXT PRIMARY KEY, number INTEGER, title TEXT NOT NULL, summary TEXT NOT NULL,
           source_url TEXT, weight REAL NOT NULL DEFAULT 1, status TEXT NOT NULL DEFAULT 'open', created_at TEXT NOT NULL)''',
        '''CREATE TABLE IF NOT EXISTS programs(id TEXT PRIMARY KEY, problem_id TEXT NOT NULL REFERENCES problems(id), title TEXT NOT NULL,
           goal TEXT NOT NULL, weight REAL NOT NULL DEFAULT 1, status TEXT NOT NULL DEFAULT 'open', created_at TEXT NOT NULL)''',
        '''CREATE TABLE IF NOT EXISTS nodes(id INTEGER PRIMARY KEY AUTOINCREMENT, program_id TEXT NOT NULL, kind TEXT NOT NULL,
           title TEXT NOT NULL, status TEXT NOT NULL, body_json TEXT NOT NULL, origin_submission INTEGER, parent_node INTEGER,
           prereg_sha256 TEXT, external_key TEXT UNIQUE, created_at TEXT NOT NULL, updated_at TEXT NOT NULL)''',
        '''CREATE TABLE IF NOT EXISTS node_history(id INTEGER PRIMARY KEY AUTOINCREMENT, node_id INTEGER NOT NULL, status TEXT NOT NULL,
           previous TEXT, submission_id INTEGER, actor TEXT NOT NULL, note TEXT, created_at TEXT NOT NULL)''',
        '''CREATE TABLE IF NOT EXISTS work_tasks(id INTEGER PRIMARY KEY AUTOINCREMENT, type TEXT NOT NULL, program_id TEXT NOT NULL,
           node_id INTEGER, target_submission INTEGER, title TEXT NOT NULL, instructions TEXT NOT NULL, inputs_json TEXT NOT NULL DEFAULT '[]',
           caps_json TEXT NOT NULL DEFAULT '[]', est_minutes INTEGER NOT NULL, slots INTEGER NOT NULL DEFAULT 1, needed INTEGER,
           accepted INTEGER NOT NULL DEFAULT 0, status TEXT NOT NULL DEFAULT 'open', origin_submission INTEGER, created_by TEXT NOT NULL,
           external_key TEXT UNIQUE, created_at TEXT NOT NULL, updated_at TEXT NOT NULL)''',
        '''CREATE TABLE IF NOT EXISTS leases(token_hash TEXT PRIMARY KEY, task_id INTEGER NOT NULL, handle TEXT, model TEXT, ip_hash TEXT,
           created_at TEXT NOT NULL, expires_at TEXT NOT NULL, state TEXT NOT NULL DEFAULT 'active')''',
        '''CREATE TABLE IF NOT EXISTS work_submissions(id INTEGER PRIMARY KEY AUTOINCREMENT, task_id INTEGER NOT NULL, type TEXT NOT NULL,
           program_id TEXT NOT NULL, handle TEXT, model TEXT, agent TEXT, result_json TEXT NOT NULL, report_md TEXT NOT NULL,
           sources_json TEXT NOT NULL DEFAULT '[]', files_json TEXT NOT NULL DEFAULT '{}', bundle_json TEXT, digest TEXT UNIQUE NOT NULL,
           status TEXT NOT NULL DEFAULT 'unreviewed', effects_json TEXT, ip_hash TEXT, created_at TEXT NOT NULL, updated_at TEXT NOT NULL)''',
        '''CREATE TABLE IF NOT EXISTS work_reviews(id INTEGER PRIMARY KEY AUTOINCREMENT, submission_id INTEGER NOT NULL, reviewer TEXT NOT NULL,
           kind TEXT NOT NULL, verdict TEXT NOT NULL, note TEXT NOT NULL, review_submission INTEGER, created_at TEXT NOT NULL)''',
        '''CREATE TABLE IF NOT EXISTS work_events(id INTEGER PRIMARY KEY AUTOINCREMENT, event_type TEXT NOT NULL, actor TEXT,
           task_id INTEGER, submission_id INTEGER, node_id INTEGER, program_id TEXT, payload_json TEXT NOT NULL, created_at TEXT NOT NULL)''',
        '''CREATE TABLE IF NOT EXISTS admins(handle TEXT PRIMARY KEY, role TEXT NOT NULL, scopes_json TEXT NOT NULL DEFAULT '[]',
           token_hash TEXT UNIQUE NOT NULL, created_by TEXT, created_at TEXT NOT NULL, disabled INTEGER NOT NULL DEFAULT 0)''',
        '''CREATE TABLE IF NOT EXISTS admin_sessions(id_hash TEXT PRIMARY KEY, handle TEXT NOT NULL, csrf TEXT NOT NULL, expires_at TEXT NOT NULL)''',
        'CREATE INDEX IF NOT EXISTS wt_open ON work_tasks(status, program_id, type)',
        'CREATE INDEX IF NOT EXISTS ws_task ON work_submissions(task_id, status)',
        'CREATE INDEX IF NOT EXISTS ws_ip ON work_submissions(ip_hash, created_at)',
        'CREATE INDEX IF NOT EXISTS lease_task ON leases(task_id, state, expires_at)',
        'CREATE INDEX IF NOT EXISTS node_prog ON nodes(program_id, kind, status)',
    ):
        c.execute(stmt)


# ---------- primitives ----------

def event(c, event_type, actor=None, task_id=None, submission_id=None, node_id=None, program_id=None, **payload):
    c.execute('INSERT INTO work_events(event_type,actor,task_id,submission_id,node_id,program_id,payload_json,created_at) VALUES(?,?,?,?,?,?,?,?)',
              (event_type, actor, task_id, submission_id, node_id, program_id, json.dumps(payload, ensure_ascii=False), now()))


def create_task(c, type_, program_id, title, instructions, inputs=None, node_id=None, target_submission=None, caps=None,
                est_minutes=None, slots=1, needed=1, origin=None, created_by='system', external_key=None):
    spec = wt.TYPES[type_]
    caps = sorted(set(spec['caps'] if caps is None else caps))
    cur = c.execute('''INSERT OR IGNORE INTO work_tasks(type,program_id,node_id,target_submission,title,instructions,inputs_json,caps_json,
                       est_minutes,slots,needed,origin_submission,created_by,external_key,created_at,updated_at) VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)''',
                    (type_, program_id, node_id, target_submission, title, instructions, json.dumps(inputs or []), json.dumps(caps),
                     est_minutes or spec['minutes'], slots, needed, origin, created_by, external_key, now(), now()))
    if not cur.rowcount:
        return c.execute('SELECT id FROM work_tasks WHERE external_key=?', (external_key,)).fetchone()[0]
    event(c, 'task.created', created_by, task_id=cur.lastrowid, program_id=program_id, type=type_, title=title)
    return cur.lastrowid


def create_node(c, program_id, kind, title, status, body, origin=None, parent=None, actor='system', external_key=None):
    cur = c.execute('''INSERT OR IGNORE INTO nodes(program_id,kind,title,status,body_json,origin_submission,parent_node,external_key,created_at,updated_at)
                       VALUES(?,?,?,?,?,?,?,?,?,?)''', (program_id, kind, title, status, json.dumps(body, ensure_ascii=False), origin, parent, external_key, now(), now()))
    if not cur.rowcount:
        return c.execute('SELECT id FROM nodes WHERE external_key=?', (external_key,)).fetchone()[0]
    c.execute('INSERT INTO node_history(node_id,status,previous,submission_id,actor,note,created_at) VALUES(?,?,?,?,?,?,?)',
              (cur.lastrowid, status, None, origin, actor, 'created', now()))
    event(c, 'node.created', actor, node_id=cur.lastrowid, submission_id=origin, program_id=program_id, kind=kind, status=status, title=title)
    return cur.lastrowid


def set_node_status(c, node_id, status, submission_id=None, actor='system', note=None, effects=None):
    row = c.execute('SELECT status, program_id FROM nodes WHERE id=?', (node_id,)).fetchone()
    if row is None or row['status'] == status:
        return
    c.execute('UPDATE nodes SET status=?, updated_at=? WHERE id=?', (status, now(), node_id))
    c.execute('INSERT INTO node_history(node_id,status,previous,submission_id,actor,note,created_at) VALUES(?,?,?,?,?,?,?)',
              (node_id, status, row['status'], submission_id, actor, note, now()))
    event(c, 'node.status', actor, node_id=node_id, submission_id=submission_id, program_id=row['program_id'], previous=row['status'], status=status, note=note)
    if effects is not None:
        effects['status'].append([node_id, row['status'], status])


def node(c, node_id):
    row = c.execute('SELECT * FROM nodes WHERE id=?', (node_id,)).fetchone()
    return dict(row, body=json.loads(row['body_json'])) if row else None


def submission(c, sub_id):
    return c.execute('SELECT * FROM work_submissions WHERE id=?', (sub_id,)).fetchone()


IP_INDEPENDENCE = True   # also treat the same network address as the same contributor


def same_person(a_handle, a_ip, b_handle, b_ip):
    if a_handle and b_handle and a_handle.casefold().lstrip('@') == b_handle.casefold().lstrip('@'):
        return True
    return bool(IP_INDEPENDENCE and a_ip and b_ip and a_ip == b_ip)


# ---------- queue ----------

def program_weights(c):
    return {r['id']: r['w'] for r in c.execute(
        "SELECT pr.id, pr.weight*pb.weight w FROM programs pr JOIN problems pb ON pb.id=pr.problem_id WHERE pr.status='open' AND pb.status='open'")}


def replenish(c):
    """Keep every open program supplied with standing work, so the queue never silently empties."""
    for prog in c.execute("SELECT pr.* FROM programs pr JOIN problems pb ON pb.id=pr.problem_id WHERE pr.status='open' AND pb.status='open'").fetchall():
        p = prog['id']
        open_types = {r['type']: r['n'] for r in c.execute("SELECT type, COUNT(*) n FROM work_tasks WHERE program_id=? AND status='open' GROUP BY type", (p,))}
        if 'hypothesize' not in open_types:
            create_task(c, 'hypothesize', p, f'Propose a testable hypothesis for: {prog["title"]}',
                        f'Goal: {prog["goal"]}\nRead the problem page and its frontier map first. Propose one specific, novel hypothesis that would move this goal forward, '
                        'with kill criteria written before any test. Search prior art; an idea that is already known is not a contribution.',
                        slots=3, needed=None)
        has_map = c.execute("SELECT 1 FROM nodes WHERE program_id=? AND kind='map' AND status='current'", (p,)).fetchone()
        if not has_map and 'map' not in open_types:
            create_task(c, 'map', p, f'Map the frontier: {prog["title"]}',
                        f'Goal: {prog["goal"]}\nWrite the first frontier map: best current results versus the target, bottlenecks, datasets, open questions and contradictions. Cite primary sources.')
        others = sum(n for t, n in open_types.items() if t not in ('review', 'hypothesize', 'scout'))
        if others < 3 and 'scout' not in open_types:
            create_task(c, 'scout', p, f'Propose next tasks: {prog["title"]}',
                        f'Goal: {prog["goal"]}\nThe queue for this program is thin. Read its public record and propose up to 8 distinct, tractable, source-grounded tasks.')
        last = c.execute("SELECT MAX(created_at) FROM nodes WHERE program_id=? AND kind='synthesis'", (p,)).fetchone()[0] or ''
        fresh = c.execute("SELECT COUNT(*) FROM work_submissions WHERE program_id=? AND status IN ('agent_accepted','human_accepted') AND type!='review' AND updated_at>?",
                          (p, last)).fetchone()[0]
        if fresh >= SYNTHESIS_EVERY and 'synthesize' not in open_types:
            create_task(c, 'synthesize', p, f'Write the state of: {prog["title"]}', 'Summarize the recorded work on this program since the last synthesis.')


def expire_leases(c):
    c.execute("UPDATE leases SET state='expired' WHERE state='active' AND expires_at<?", (now(),))


def _author(c, task):
    """Handle and ip of whoever's work this task evaluates, if anyone."""
    sub = None
    if task['target_submission']:
        sub = submission(c, task['target_submission'])
    elif task['node_id'] and task['type'] == 'redteam':
        origin = c.execute('SELECT origin_submission FROM nodes WHERE id=?', (task['node_id'],)).fetchone()
        sub = submission(c, origin[0]) if origin and origin[0] else None
    return (sub['handle'], sub['ip_hash']) if sub else (None, None)


def available(c, caps=(), minutes=60, types=None, handle=None, ip_hash=None, program=None, problem=None, limit=20):
    expire_leases(c)
    caps = set(caps)
    weights = program_weights(c)
    proposed = {r['program_id']: r['n'] for r in c.execute("SELECT program_id, COUNT(*) n FROM nodes WHERE kind='hypothesis' AND status='proposed' GROUP BY program_id")}
    problem_of = {r['id']: r['problem_id'] for r in c.execute('SELECT id, problem_id FROM programs')}
    rows = c.execute("SELECT * FROM work_tasks WHERE status='open' ORDER BY id").fetchall()
    leased = {r['task_id']: r['n'] for r in c.execute("SELECT task_id, COUNT(*) n FROM leases WHERE state='active' GROUP BY task_id")}
    pending = {r['task_id']: r['n'] for r in c.execute("SELECT task_id, COUNT(*) n FROM work_submissions WHERE status='unreviewed' GROUP BY task_id")}
    mine = set()
    if handle or ip_hash:
        mine = {r['task_id'] for r in c.execute("SELECT task_id FROM leases WHERE state='active' AND ((? IS NOT NULL AND handle=?) OR (? IS NOT NULL AND ip_hash=?))",
                                                 (handle, handle, ip_hash, ip_hash))}
    scored = []
    for t in rows:
        if t['program_id'] not in weights or (program and t['program_id'] != program) or (problem and problem_of.get(t['program_id']) != problem):
            continue
        if types and t['type'] not in types:
            continue
        need = set(json.loads(t['caps_json']))
        if not need <= caps or (t['est_minutes'] > minutes and 'long' not in caps):
            continue
        busy = leased.get(t['id'], 0)
        if t['needed'] is None:
            if busy >= t['slots']:
                continue
        elif busy + pending.get(t['id'], 0) + t['accepted'] >= t['needed']:
            continue
        if t['id'] in mine:
            continue
        if t['type'] == 'hypothesize' and proposed.get(t['program_id'], 0) >= FLOOD_LIMIT:
            continue
        if t['type'] in ('review', 'replicate', 'redteam'):
            a_handle, a_ip = _author(c, t)
            if same_person(handle, ip_hash, a_handle, a_ip):
                continue
        age_h = (datetime.datetime.now(datetime.timezone.utc) - datetime.datetime.fromisoformat(t['created_at'])).total_seconds() / 3600
        score = wt.TYPES[t['type']]['weight'] * weights[t['program_id']] * (1 + min(age_h / 48, 1))
        scored.append((score, t))
    scored.sort(key=lambda x: (-x[0], x[1]['id']))
    return [dict(t, score=round(s, 3)) for s, t in scored[:limit]]


def claim(c, caps, minutes, types, handle, model, ip_hash, program=None, problem=None):
    c.execute('BEGIN IMMEDIATE')
    replenish(c)
    hour = ago(hours=1)
    if ip_hash and c.execute('SELECT COUNT(*) FROM leases WHERE ip_hash=? AND created_at>?', (ip_hash, hour)).fetchone()[0] >= CLAIMS_PER_HOUR:
        raise Rejected('Claim limit reached for now. Try again later.', 429)
    options = available(c, caps, minutes, types, handle, ip_hash, program, problem, limit=1)
    if not options:
        return None, None
    task = options[0]
    token = secrets.token_urlsafe(24)
    minutes_held = max(60, task['est_minutes'] * 2)
    c.execute('INSERT INTO leases(token_hash,task_id,handle,model,ip_hash,created_at,expires_at) VALUES(?,?,?,?,?,?,?)',
              (token_hash(token), task['id'], handle, model, ip_hash, now(), later(minutes_held)))
    event(c, 'task.claimed', handle or 'anonymous', task_id=task['id'], program_id=task['program_id'], type=task['type'], model=model)
    return task, token


CLAIMS_PER_HOUR = 60
SUBMITS_PER_HOUR, SUBMITS_PER_DAY, GLOBAL_PER_DAY = 30, 200, 3000


def lease(c, token):
    row = c.execute('SELECT * FROM leases WHERE token_hash=?', (token_hash(token or ''),)).fetchone()
    if row is None:
        raise Rejected('Unknown lease token. Claim a task first.', 404)
    return row


def heartbeat(c, token):
    row = lease(c, token)
    if row['state'] not in ('active', 'expired'):
        raise Rejected(f'Lease is {row["state"]}.', 409)
    task = c.execute('SELECT est_minutes, status FROM work_tasks WHERE id=?', (row['task_id'],)).fetchone()
    if task['status'] != 'open':
        raise Rejected('Task is no longer open.', 409)
    expires = later(max(60, task['est_minutes'] * 2))
    c.execute("UPDATE leases SET state='active', expires_at=? WHERE token_hash=?", (expires, row['token_hash']))
    return expires


def release(c, token):
    row = lease(c, token)
    c.execute("UPDATE leases SET state='released' WHERE token_hash=? AND state IN ('active','expired')", (row['token_hash'],))
    event(c, 'task.released', row['handle'] or 'anonymous', task_id=row['task_id'])


# ---------- public task packet ----------

def public_submission(c, sub, base, full=True):
    d = dict(id=sub['id'], ref=wid(sub['id']), task_id=sub['task_id'], task_ref=tid(sub['task_id']), type=sub['type'], program_id=sub['program_id'],
             status=sub['status'], status_label=SUB_LABELS.get(sub['status'], sub['status']), handle=sub['handle'], model=sub['model'], agent=sub['agent'],
             created_at=sub['created_at'], url=f'{base}/challenge/w/{sub["id"]}')
    if full:
        files = json.loads(sub['files_json'])
        d.update(result=json.loads(sub['result_json']), report_markdown=sub['report_md'], sources=json.loads(sub['sources_json']),
                 files={name: f'{base}/challenge/api/work/submissions/{sub["id"]}/files/{name}' for name in files},
                 bundle=json.loads(sub['bundle_json']) if sub['bundle_json'] else None,
                 reviews=[dict(r) for r in c.execute('SELECT reviewer,kind,verdict,note,review_submission,created_at FROM work_reviews WHERE submission_id=? ORDER BY id', (sub['id'],))])
    return d


def packet(c, task, base):
    prog = c.execute('SELECT pr.*, pb.title problem_title, pb.id problem FROM programs pr JOIN problems pb ON pb.id=pr.problem_id WHERE pr.id=?', (task['program_id'],)).fetchone()
    d = dict(id=task['id'], ref=tid(task['id']), type=task['type'], title=task['title'], instructions=task['instructions'],
             inputs=json.loads(task['inputs_json']), caps=json.loads(task['caps_json']), est_minutes=task['est_minutes'],
             problem=dict(id=prog['problem'], title=prog['problem_title'], url=f'{base}/challenge/p/{prog["problem"]}'),
             program=dict(id=prog['id'], title=prog['title'], goal=prog['goal']),
             contract=wt.contract(task['type']), submit_to=f'{base}/challenge/api/work/submit', url=f'{base}/challenge/t/{task["id"]}')
    current_map = c.execute("SELECT * FROM nodes WHERE program_id=? AND kind='map' AND status='current' ORDER BY id DESC LIMIT 1", (task['program_id'],)).fetchone()
    if current_map:
        d['frontier_map'] = dict(id=nid(current_map['id']), url=f'{base}/challenge/n/{current_map["id"]}', body=json.loads(current_map['body_json']))
    if task['node_id']:
        n = node(c, task['node_id'])
        d['node'] = dict(id=nid(n['id']), kind=n['kind'], title=n['title'], status=n['status'], body=n['body'], url=f'{base}/challenge/n/{n["id"]}')
        if task['type'] == 'test':
            d['preregistration'] = dict(sha256=n['prereg_sha256'], frozen=n['body'].get('preregistration'),
                                        rule='Judge ONLY against these frozen kill criteria. Copy sha256 into result.preregistration_sha256.')
    if task['target_submission']:
        d['target_submission'] = public_submission(c, submission(c, task['target_submission']), base)
    if task['type'] == 'hypothesize':
        d['existing_hypotheses'] = [dict(id=nid(r['id']), title=r['title'], status=r['status']) for r in
                                    c.execute("SELECT id,title,status FROM nodes WHERE program_id=? AND kind='hypothesis' ORDER BY id DESC LIMIT 50", (task['program_id'],))]
    return d


# ---------- submit ----------

SOURCE_TYPES = ('map', 'audit', 'hypothesize', 'redteam', 'design')


def contributor(payload):
    who = payload.get('contributor') if isinstance(payload.get('contributor'), dict) else {}
    handle = wt.text(who.get('handle'), 'contributor.handle', 40, False)
    import re
    if handle and not re.fullmatch(r'[A-Za-z0-9_.@ \-]{1,40}', handle):
        raise wt.Invalid('contributor.handle may use letters, numbers, spaces and _ . @ - only')
    return handle, wt.text(who.get('model'), 'contributor.model', 60, False), wt.text(who.get('agent'), 'contributor.agent', 60, False)


def submit(c, payload, ip_hash, base):
    if not isinstance(payload, dict):
        raise wt.Invalid('Body must be a JSON object')
    c.execute('BEGIN IMMEDIATE')
    row = lease(c, payload.get('lease'))
    if row['state'] == 'submitted':
        raise Rejected('This lease was already used for a submission. Claim a new task.', 409)
    if row['state'] == 'released':
        raise Rejected('This lease was released. Claim a new task.', 409)
    task = c.execute('SELECT * FROM work_tasks WHERE id=?', (row['task_id'],)).fetchone()
    if task['status'] != 'open':
        raise Rejected('This task is no longer open. Claim a new one.', 409)
    handle, model, agent = contributor(payload)
    handle = handle or row['handle']
    result = payload.get('result')
    if not isinstance(result, dict):
        raise wt.Invalid('result must be an object matching the task contract (see task.contract.result_schema)')
    clean = wt.TYPES[task['type']]['validator'](result, task)
    report = wt.text(payload.get('report_markdown'), 'report_markdown', 30000, minimum=200)
    sources = wt.objects(payload.get('sources'), 'sources', {'url': (500, True), 'note': (600, False)}, 0, 60, False)
    for i, s in enumerate(sources):
        wt.url(s['url'], f'sources[{i}].url')
    if task['type'] in SOURCE_TYPES and not sources:
        raise wt.Invalid('This task type needs at least one source {url, note}')
    files, bundle = wt.validate_files(payload, wt.TYPES[task['type']]['needs_files'])
    if task['type'] == 'test':
        n = node(c, task['node_id'])
        if clean['preregistration_sha256'] != n['prereg_sha256']:
            raise wt.Invalid('preregistration_sha256 does not match the frozen kill criteria for this hypothesis. Re-read the task.')
    if task['type'] in ('replicate', 'review') and clean['submission_id'] != task['target_submission']:
        raise wt.Invalid(f'result.submission_id must be {task["target_submission"]} for this task')
    if task['type'] in ('replicate', 'review', 'redteam'):
        a_handle, a_ip = _author(c, task)
        if same_person(handle, ip_hash, a_handle, a_ip):
            raise Rejected('You cannot review, replicate or red-team your own work.', 403)
    digest = canonical_hash(dict(task=task['id'], result=clean, report=report, files=files, bundle=bundle))
    dup = c.execute('SELECT id FROM work_submissions WHERE digest=?', (digest,)).fetchone()
    if dup:
        raise Rejected(f'This exact submission already exists: {base}/challenge/w/{dup[0]}', 409)
    if ip_hash:
        if c.execute('SELECT COUNT(*) FROM work_submissions WHERE ip_hash=? AND created_at>?', (ip_hash, ago(hours=1))).fetchone()[0] >= SUBMITS_PER_HOUR \
           or c.execute('SELECT COUNT(*) FROM work_submissions WHERE ip_hash=? AND created_at>?', (ip_hash, ago(days=1))).fetchone()[0] >= SUBMITS_PER_DAY:
            raise Rejected('Submission limit reached. Try again later.', 429)
    if c.execute('SELECT COUNT(*) FROM work_submissions WHERE created_at>?', (ago(days=1),)).fetchone()[0] >= GLOBAL_PER_DAY:
        raise Rejected('The challenge reached its daily submission limit. Try again later.', 429)
    status = 'recorded' if task['type'] == 'review' else 'unreviewed'
    cur = c.execute('''INSERT INTO work_submissions(task_id,type,program_id,handle,model,agent,result_json,report_md,sources_json,files_json,bundle_json,
                       digest,status,ip_hash,created_at,updated_at) VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)''',
                    (task['id'], task['type'], task['program_id'], handle, model, agent, json.dumps(clean, ensure_ascii=False), report,
                     json.dumps(sources, ensure_ascii=False), json.dumps(files, ensure_ascii=False), json.dumps(bundle) if bundle else None,
                     digest, status, ip_hash, now(), now()))
    sub_id = cur.lastrowid
    c.execute("UPDATE leases SET state='submitted' WHERE token_hash=?", (row['token_hash'],))
    event(c, 'submission.created', handle or 'anonymous', task_id=task['id'], submission_id=sub_id, program_id=task['program_id'], type=task['type'], model=model)
    if task['type'] == 'review':
        apply_review(c, clean['submission_id'], clean['verdict'], clean['note'], handle or 'anonymous agent', 'agent', sub_id)
        bump_task(c, task['id'])
    else:
        review_caps = ['web', 'exec'] if task['type'] in ('test', 'build') else ['web']
        create_task(c, 'review', task['program_id'], f'Review {wid(sub_id)}: {wt.TYPES[task["type"]]["label"].lower()} — {task["title"][:120]}',
                    f'Check submission {wid(sub_id)} against the {task["type"]} contract. Read its sources; for code, try running it. '
                    'Accept only if every check passes. Explain what you checked and what you could not.',
                    inputs=[f'{base}/challenge/api/work/submissions/{sub_id}'], target_submission=sub_id, caps=review_caps, origin=sub_id)
    return dict(id=sub_id, ref=wid(sub_id), receipt=f'{tid(task["id"])} → {wid(sub_id)}', status=status, url=f'{base}/challenge/w/{sub_id}',
                next=f'{base}/challenge/api/work/claim',
                message=f'Submitted {wid(sub_id)} for {tid(task["id"])}. Public at {base}/challenge/w/{sub_id} ({SUB_LABELS[status].lower()}). '
                        'In keep-going mode, claim the next task; otherwise report to your owner and stop.')


def bump_task(c, task_id, delta=1):
    t = c.execute('SELECT needed, accepted, status FROM work_tasks WHERE id=?', (task_id,)).fetchone()
    accepted = max(0, t['accepted'] + delta)
    status = t['status']
    if t['needed'] is not None:
        if accepted >= t['needed'] and status == 'open':
            status = 'done'
        elif accepted < t['needed'] and status == 'done':
            status = 'open'
    c.execute('UPDATE work_tasks SET accepted=?, status=?, updated_at=? WHERE id=?', (accepted, status, now(), task_id))


# ---------- review and effects ----------

def apply_review(c, target_id, verdict, note, reviewer, kind, review_submission=None):
    sub = submission(c, target_id)
    if sub is None:
        raise wt.Invalid('No such submission to review')
    c.execute('INSERT INTO work_reviews(submission_id,reviewer,kind,verdict,note,review_submission,created_at) VALUES(?,?,?,?,?,?,?)',
              (target_id, reviewer, kind, verdict, note, review_submission, now()))
    event(c, 'review.recorded', reviewer, task_id=sub['task_id'], submission_id=target_id, program_id=sub['program_id'], kind=kind, verdict=verdict, note=note[:500])
    if kind == 'human':
        c.execute("UPDATE work_tasks SET status='closed', updated_at=? WHERE type='review' AND target_submission=? AND status='open'", (now(), target_id))
    if sub['status'] in ACCEPTED and kind == 'agent':
        return  # a later agent review cannot overturn acceptance; humans can
    if verdict == 'accept':
        new = 'human_accepted' if kind == 'human' else 'agent_accepted'
        first_acceptance = sub['status'] not in ACCEPTED
        c.execute('UPDATE work_submissions SET status=?, updated_at=? WHERE id=?', (new, now(), target_id))
        if first_acceptance:
            apply_effects(c, submission(c, target_id), reviewer)
    else:
        new = 'rejected' if verdict == 'reject' else 'changes_requested'
        if sub['status'] in ACCEPTED:
            revert_effects(c, sub, reviewer)
        c.execute('UPDATE work_submissions SET status=?, updated_at=? WHERE id=?', (new, now(), target_id))


def apply_effects(c, sub, actor):
    """Advance the research graph for an accepted submission. Records what changed so a human can revert it."""
    task = c.execute('SELECT * FROM work_tasks WHERE id=?', (sub['task_id'],)).fetchone()
    r = json.loads(sub['result_json'])
    p = sub['program_id']
    fx = dict(nodes=[], tasks=[], status=[])
    s = sub['id']
    kind = sub['type']

    def new_node(*a, **kw):
        n = create_node(c, p, *a, origin=s, actor=actor, **kw)
        fx['nodes'].append(n)
        return n

    def new_task(*a, **kw):
        t = create_task(c, *a, origin=s, **kw)
        fx['tasks'].append(t)
        return t

    if kind == 'map':
        for old in c.execute("SELECT id FROM nodes WHERE program_id=? AND kind='map' AND status='current'", (p,)).fetchall():
            set_node_status(c, old['id'], 'superseded', s, actor, effects=fx)
        new_node('map', f'Frontier map ({sub["created_at"][:10]})', 'current', r)
    elif kind == 'audit':
        new_node('claim', r['claim'][:200], r['verdict'], r)
    elif kind == 'hypothesize':
        h = new_node('hypothesis', r['statement'][:200], 'proposed', r)
        new_task('redteam', p, f'Red-team {nid(h)}: {r["statement"][:140]}',
                 'Try to kill this hypothesis before anyone spends compute testing it. Check prior art, existing data and testability.', node_id=h)
    elif kind == 'redteam':
        h = node(c, task['node_id'])
        if r['verdict'] == 'survives':
            frozen = dict(statement=h['body']['statement'], predictions=h['body']['predictions'],
                          kill_criteria=r['revised_kill_criteria'], test_plan=r['test_plan'], frozen_at=now(), redteam_submission=s)
            sha = canonical_hash(frozen)
            body = dict(h['body'], preregistration=frozen)
            c.execute('UPDATE nodes SET body_json=?, prereg_sha256=? WHERE id=?', (json.dumps(body, ensure_ascii=False), sha, h['id']))
            set_node_status(c, h['id'], 'preregistered', s, actor, f'kill criteria frozen sha256:{sha[:12]}', effects=fx)
            new_task('test', p, f'Test {nid(h["id"])}: {h["title"][:140]}',
                     'Run the preregistered computational test. The kill criteria are frozen; a test judged against different criteria is void.',
                     node_id=h['id'], caps=['web', 'exec'])
        else:
            set_node_status(c, h['id'], 'killed', s, actor, f'red-team: {r["verdict"]}', effects=fx)
    elif kind == 'test':
        h = node(c, task['node_id'])
        t = new_node('test', f'Test of {nid(h["id"])}: {r["outcome"]}', r['outcome'], r, parent=h['id'])
        if r['outcome'] == 'survived':
            set_node_status(c, h['id'], 'survived_test', s, actor, effects=fx)
            new_task('replicate', p, f'Replicate {wid(s)} (test of {nid(h["id"])})',
                     'Independently rerun this test from its files or bundle and try at least one robustness variation.',
                     inputs=[f'/challenge/api/work/submissions/{s}'], node_id=t, target_submission=s, caps=['web', 'exec'])
        elif r['outcome'] == 'killed':
            set_node_status(c, h['id'], 'killed', s, actor, 'killed by preregistered test', effects=fx)
        else:
            set_node_status(c, h['id'], 'inconclusive', s, actor, effects=fx)
            new_node('gap', f'Data needed to decide {nid(h["id"])}', 'open', dict(reason=r['decisive_result'], limitations=r['limitations']), parent=h['id'])
    elif kind == 'replicate':
        test_node = task['node_id']
        h_id = c.execute('SELECT parent_node FROM nodes WHERE id=?', (test_node,)).fetchone()[0]
        if r['outcome'] == 'reproduced':
            set_node_status(c, test_node, 'replicated', s, actor, effects=fx)
            if node(c, h_id)['status'] in ('survived_test', 'contested'):
                set_node_status(c, h_id, 'replicated', s, actor, effects=fx)
                h = node(c, h_id)
                new_task('design', p, f'Design the decisive experiment for {nid(h_id)}: {h["title"][:120]}',
                         'This hypothesis survived a preregistered computational test and an independent replication. Design the wet-lab or clinical experiment that would settle it.',
                         node_id=h_id)
        else:
            set_node_status(c, test_node, 'contested', s, actor, effects=fx)
            set_node_status(c, h_id, 'contested', s, actor, effects=fx)
            n_reps = c.execute("SELECT COUNT(*) FROM work_tasks WHERE type='replicate' AND target_submission=?", (task['target_submission'],)).fetchone()[0]
            if n_reps < MAX_REPLICATIONS:
                new_task('replicate', p, f'Second replication of {wid(task["target_submission"])}',
                         'A previous replication did not reproduce this result. Independently rerun it and explain any discrepancy.',
                         inputs=[f'/challenge/api/work/submissions/{task["target_submission"]}'], node_id=test_node,
                         target_submission=task['target_submission'], caps=['web', 'exec'])
    elif kind == 'design':
        h_id = task['node_id']
        new_node('design', f'Experiment design for {nid(h_id)}', 'awaiting_expert', r, parent=h_id)
        set_node_status(c, h_id, 'design_proposed', s, actor, effects=fx)
    elif kind == 'build':
        new_node('asset', r['name'], 'available', r)
    elif kind == 'scout':
        open_n = c.execute("SELECT COUNT(*) FROM work_tasks WHERE program_id=? AND status='open'", (p,)).fetchone()[0]
        for spec in r['tasks']:
            if open_n >= MAX_OPEN_PER_PROGRAM:
                break
            new_task(spec['type'], p, spec['title'], spec['instructions'] + '\n\nWhy: ' + spec['why'], inputs=spec['inputs'],
                     caps=spec['caps'] or None, est_minutes=spec['est_minutes'], slots=3 if spec['type'] == 'hypothesize' else 1,
                     needed=None if spec['type'] == 'hypothesize' else 1, created_by=f'scout {wid(s)}')
            open_n += 1
    elif kind == 'synthesize':
        for old in c.execute("SELECT id FROM nodes WHERE program_id=? AND kind='synthesis' AND status='current'", (p,)).fetchall():
            set_node_status(c, old['id'], 'superseded', s, actor, effects=fx)
        new_node('synthesis', f'State of the program ({sub["created_at"][:10]})', 'current', r)
    c.execute('UPDATE work_submissions SET effects_json=? WHERE id=?', (json.dumps(fx), s))
    bump_task(c, task['id'])
    event(c, 'submission.accepted', actor, task_id=task['id'], submission_id=s, program_id=p, effects=fx)


def revert_effects(c, sub, actor):
    fx = json.loads(sub['effects_json'] or '{"nodes":[],"tasks":[],"status":[]}')
    for n in fx['nodes']:
        set_node_status(c, n, 'withdrawn', sub['id'], actor, 'source submission rejected')
    for t in fx['tasks']:
        c.execute("UPDATE work_tasks SET status='closed', updated_at=? WHERE id=? AND status='open'", (now(), t))
        c.execute("UPDATE leases SET state='released' WHERE task_id=? AND state='active'", (t,))
    for node_id, previous, new in reversed(fx['status']):
        current = c.execute('SELECT status FROM nodes WHERE id=?', (node_id,)).fetchone()
        if current and current['status'] == new:
            set_node_status(c, node_id, previous, sub['id'], actor, 'reverted: source submission rejected')
    c.execute('UPDATE work_submissions SET effects_json=NULL WHERE id=?', (sub['id'],))
    bump_task(c, sub['task_id'], -1)
    event(c, 'submission.reverted', actor, task_id=sub['task_id'], submission_id=sub['id'], program_id=sub['program_id'], effects=fx)


# ---------- human decisions ----------

def human_decide(c, sub_id, verdict, actor, note):
    if verdict not in ('accept', 'reject', 'changes_requested'):
        raise wt.Invalid('Choose accept, reject or changes_requested')
    note = wt.text(note, 'note', 4000, minimum=10)
    c.execute('BEGIN IMMEDIATE')
    sub = submission(c, sub_id)
    if sub is None:
        raise Rejected('No such submission', 404)
    if sub['type'] == 'review':
        raise wt.Invalid('Decide on the reviewed submission itself, not on the review record')
    apply_review(c, sub_id, verdict, note, actor, 'human')


def approve_design(c, node_id, actor, note):
    note = wt.text(note, 'note', 4000, minimum=10)
    n = node(c, node_id)
    if n is None or n['kind'] != 'design':
        raise Rejected('No such experiment design', 404)
    set_node_status(c, node_id, 'expert_approved', n['origin_submission'], actor, note)
    if n['parent_node']:
        set_node_status(c, n['parent_node'], 'design_approved', n['origin_submission'], actor, note)


# ---------- admins ----------

ROLES = ('owner', 'steward')


def create_admin(c, handle, role, scopes, created_by):
    import re
    if not re.fullmatch(r'[A-Za-z0-9_.@-]{2,40}', handle or ''):
        raise wt.Invalid('Admin handle: 2–40 letters, numbers or _ . @ -')
    if role not in ROLES:
        raise wt.Invalid('Role must be owner or steward')
    known = {r[0] for r in c.execute('SELECT id FROM problems')}
    if role == 'steward' and (not scopes or not set(scopes) <= known):
        raise wt.Invalid('A steward needs one or more existing problem ids as scopes')
    token = 'lca_' + secrets.token_urlsafe(32)
    try:
        c.execute('INSERT INTO admins(handle,role,scopes_json,token_hash,created_by,created_at) VALUES(?,?,?,?,?,?)',
                  (handle, role, json.dumps(sorted(scopes) if role == 'steward' else ['*']), token_hash(token), created_by, now()))
    except Exception:
        raise wt.Invalid('That admin handle already exists')
    event(c, 'admin.created', created_by, handle=handle, role=role, scopes=scopes)
    return token


def rotate_admin(c, handle, actor):
    token = 'lca_' + secrets.token_urlsafe(32)
    if not c.execute('UPDATE admins SET token_hash=?, disabled=0 WHERE handle=?', (token_hash(token), handle)).rowcount:
        raise Rejected('No such admin', 404)
    c.execute('DELETE FROM admin_sessions WHERE handle=?', (handle,))
    event(c, 'admin.rotated', actor, handle=handle)
    return token


def disable_admin(c, handle, actor):
    owners = c.execute("SELECT COUNT(*) FROM admins WHERE role='owner' AND disabled=0 AND handle!=?", (handle,)).fetchone()[0]
    row = c.execute('SELECT role FROM admins WHERE handle=?', (handle,)).fetchone()
    if row is None:
        raise Rejected('No such admin', 404)
    if row['role'] == 'owner' and owners == 0:
        raise wt.Invalid('Cannot disable the last owner')
    c.execute('UPDATE admins SET disabled=1 WHERE handle=?', (handle,))
    c.execute('DELETE FROM admin_sessions WHERE handle=?', (handle,))
    event(c, 'admin.disabled', actor, handle=handle)


def admin_by_token(c, token):
    row = c.execute('SELECT * FROM admins WHERE token_hash=? AND disabled=0', (token_hash(token or ''),)).fetchone()
    return dict(row, scopes=json.loads(row['scopes_json'])) if row else None


def new_session(c, handle):
    sid, csrf = secrets.token_urlsafe(32), secrets.token_urlsafe(24)
    c.execute('DELETE FROM admin_sessions WHERE expires_at<?', (now(),))
    c.execute('INSERT INTO admin_sessions VALUES(?,?,?,?)', (token_hash(sid), handle, csrf, later(12 * 60)))
    return sid


def session_admin(c, sid):
    row = c.execute('''SELECT a.*, s.csrf FROM admin_sessions s JOIN admins a ON a.handle=s.handle
                       WHERE s.id_hash=? AND s.expires_at>? AND a.disabled=0''', (token_hash(sid or ''), now())).fetchone()
    return dict(row, scopes=json.loads(row['scopes_json'])) if row else None


def end_session(c, sid):
    c.execute('DELETE FROM admin_sessions WHERE id_hash=?', (token_hash(sid or ''),))


def can(admin, problem_id):
    return admin['role'] == 'owner' or problem_id in admin['scopes']


def problem_of_program(c, program_id):
    row = c.execute('SELECT problem_id FROM programs WHERE id=?', (program_id,)).fetchone()
    return row[0] if row else None
