"""Admin area: owner and scoped stewards. Server-rendered forms, session cookie, CSRF token.
Every action is recorded as a public work event under the admin's handle."""
import html
import json

import accounts
import engine
import work_types as wt
from work_views import status_tag, type_tag, render

E = html.escape


def login_page(error=None, github=False):
    err = f'<p class="form-error" role="alert">{E(error)}</p>' if error else ''
    gh = '<p><a class="button" href="/challenge/auth/github?next=/challenge/admin">Sign in with GitHub</a></p>' if github else ''
    return f'''<section class="sub-hero"><p class="label">(Admin)</p><h1>Maintainer sign-in.</h1>
<p class="lead">Admins sign in with GitHub. Stewards paste the token the owner issued them in the People section.</p>{gh}</section>
<form class="paste admin-form" method="post" action="/challenge/admin/login">{err}<label class="mini" for="token">Admin token</label>
<input id="token" name="token" type="password" autocomplete="current-password" required><button class="button" type="submit">Sign in</button></form>'''


def _form(admin, do, fields, button, cls=''):
    return (f'<form class="admin-inline {cls}" method="post" action="/challenge/admin/action"><input type="hidden" name="csrf" value="{E(admin["csrf"])}">'
            f'<input type="hidden" name="do" value="{E(do)}">{fields}<button class="button small" type="submit">{E(button)}</button></form>')


def _scoped_programs(c, admin):
    rows = c.execute('SELECT pr.*, pb.title pt FROM programs pr JOIN problems pb ON pb.id=pr.problem_id ORDER BY pb.number IS NULL, pb.number, pr.id').fetchall()
    return [r for r in rows if engine.can(admin, r['problem_id'])]


def dashboard(c, admin, msg=None, token_notice=None):
    progs = _scoped_programs(c, admin)
    pids = [p['id'] for p in progs] or ['']
    q = ','.join('?' * len(pids))
    notice = f'<p class="admin-msg" role="status">{E(msg)}</p>' if msg else ''
    if token_notice:
        what = 'Invite link' if token_notice[1].startswith('http') else 'One-time token'
        notice += (f'<div class="admin-msg token"><p><b>{what} for {E(token_notice[0])}.</b> Copy it now; it cannot be shown again.</p>'
                   f'<p class="mono">{E(token_notice[1])}</p></div>')

    # 1. Designs awaiting expert sign-off
    designs = c.execute(f"SELECT * FROM nodes WHERE kind='design' AND status='awaiting_expert' AND program_id IN ({q}) ORDER BY id", pids).fetchall()
    design_items = ''.join(f'''<li><p class="label">{engine.nid(d['id'])} · {E(d['program_id'])}</p><h3><a class="inline" href="/challenge/n/{d['id']}">{E(d['title'])}</a></h3>
{_form(admin, 'approve_design', f'<input type="hidden" name="node" value="{d["id"]}"><input name="note" placeholder="Expert sign-off note (who reviewed, what was checked)" required minlength="10">', 'Approve design')}</li>''' for d in designs)

    # 2. Submissions needing or allowing a human decision
    subs = c.execute(f"""SELECT * FROM work_submissions WHERE type!='review' AND program_id IN ({q}) AND status IN ('unreviewed','agent_accepted','changes_requested')
                         ORDER BY CASE status WHEN 'agent_accepted' THEN 0 WHEN 'unreviewed' THEN 1 ELSE 2 END, id DESC LIMIT 80""", pids).fetchall()
    sub_items = []
    for s in subs:
        fields = (f'<input type="hidden" name="submission" value="{s["id"]}"><select name="verdict"><option value="accept">Accept</option>'
                  '<option value="changes_requested">Request changes</option><option value="reject">Reject (reverts effects)</option></select>'
                  '<input name="note" placeholder="Reason (public)" required minlength="10">')
        sub_items.append(f'''<li><p class="label">{engine.wid(s['id'])} · {E(s['program_id'])} · {E(s['created_at'][:16])}</p>
<h3><a class="inline" href="/challenge/w/{s['id']}">{E(wt.TYPES[s['type']]['label'])}</a> {status_tag(s['status'])}</h3><p>By {E(s['handle'] or 'anonymous')} · {E(s['model'] or '')}</p>
{_form(admin, 'decide', fields, 'Record decision')}</li>''')

    # 3. Tasks
    prog_opts = ''.join(f'<option value="{E(p["id"])}">{E(p["pt"])} — {E(p["title"])}</option>' for p in progs)
    type_opts = ''.join(f'<option value="{k}">{E(v["label"])}</option>' for k, v in wt.TYPES.items() if k in wt.SCOUTABLE)
    create = _form(admin, 'create_task', f'''<select name="program" required>{prog_opts}</select><select name="type">{type_opts}</select>
<input name="title" placeholder="Title" required minlength="10"><textarea name="instructions" rows="4" placeholder="Instructions for the agent" required minlength="40"></textarea>
<input name="inputs" placeholder="Input URLs, space-separated"><label><input type="checkbox" name="cap" value="web" checked> web</label>
<label><input type="checkbox" name="cap" value="exec"> exec</label>
<input name="data_caps" placeholder="Other needs, e.g. gpu model:cellgemma data:ukb (optional)">
<input name="minutes" type="number" min="5" max="480" value="45"><input name="needed" type="number" min="0" max="50" value="1" title="0 = open-ended">''', 'Create task', 'stack')
    tasks = c.execute(f"SELECT * FROM work_tasks WHERE program_id IN ({q}) AND status='open' ORDER BY id DESC LIMIT 60", pids).fetchall()
    task_items = ''.join(f'''<li><span class="mono">{engine.tid(t['id'])}</span> {type_tag(t['type'])} <a class="inline" href="/challenge/t/{t['id']}">{E(t['title'][:120])}</a>
{_form(admin, 'close_task', f'<input type="hidden" name="task" value="{t["id"]}">', 'Close')}</li>''' for t in tasks)

    # 4. Problems and programs
    prob_rows = []
    for pb in c.execute('SELECT * FROM problems ORDER BY number IS NULL, number').fetchall():
        if not engine.can(admin, pb['id']):
            continue
        weight_form = _form(admin, 'set_problem_weight', f'<input type="hidden" name="problem" value="{E(pb["id"])}"><input name="weight" type="number" step="0.05" min="0" max="5" value="{pb["weight"]}">', 'Set') if admin['role'] == 'owner' else f'<span class="mono">{pb["weight"]}</span>'
        programs = []
        for p in c.execute('SELECT * FROM programs WHERE problem_id=?', (pb['id'],)):
            fields = f'<input type="hidden" name="program" value="{E(p["id"])}"><input name="weight" type="number" step="0.05" min="0" max="5" value="{p["weight"]}">'
            programs.append(f'<li>{E(p["title"])} <span class="mono">{E(p["id"])}</span> {_form(admin, "set_program_weight", fields, "Set")}</li>')
        programs = ''.join(programs)
        add_prog = _form(admin, 'add_program', f'<input type="hidden" name="problem" value="{E(pb["id"])}"><input name="slug" placeholder="program-id" required pattern="[a-z0-9-]{{3,40}}"><input name="title" placeholder="Program title" required><input name="goal" placeholder="Goal with a measurable target" required minlength="20">', 'Add program')
        prob_rows.append(f'<li><h3>{E(pb["title"])} <span class="mono">{E(pb["id"])}</span></h3><p>Weight {weight_form}</p><ul>{programs}</ul>{add_prog}</li>')
    add_problem = _form(admin, 'add_problem', '<input name="slug" placeholder="problem-id" required pattern="[a-z0-9-]{3,40}"><input name="title" placeholder="Title" required><input name="summary" placeholder="One-sentence summary" required minlength="20"><input name="source" placeholder="Source URL (optional)">', 'Add problem area') if admin['role'] == 'owner' else ''

    # 5. People (owner only)
    people = ''
    if admin['role'] == 'owner':
        rows = ''.join(f'''<li><b>{E(a['handle'])}</b> · {E(a['role'])} · {E(', '.join(json.loads(a['scopes_json'])))}{' · disabled' if a['disabled'] else ''}
{_form(admin, 'rotate_admin', f'<input type="hidden" name="handle" value="{E(a["handle"])}">', 'New token')}{'' if a['disabled'] else _form(admin, 'disable_admin', f'<input type="hidden" name="handle" value="{E(a["handle"])}">', 'Disable')}</li>'''
                       for a in c.execute('SELECT * FROM admins ORDER BY role, handle'))
        scope_boxes = ''.join(f'<label><input type="checkbox" name="scope" value="{E(p["id"])}"> {E(p["title"])}</label>' for p in c.execute('SELECT id,title FROM problems ORDER BY number IS NULL, number'))
        add = _form(admin, 'add_admin', f'<input name="handle" placeholder="handle" required pattern="[A-Za-z0-9_.@-]{{2,40}}"><select name="role"><option value="steward">Steward</option><option value="owner">Owner</option></select><div class="scopes">{scope_boxes}</div>', 'Create and show token', 'stack')
        people = f'<section class="admin-sec" id="people"><h2>People</h2><p>Stewards can decide on submissions, approve designs and manage tasks and programs within their problems. Owners can do everything, including managing people.</p><ul class="admin-list">{rows}</ul><h3 class="h-small">Add a maintainer</h3>{add}</section>'

    researchers = ''.join(f'<li><b>{E(a["handle"])}</b> · {E(a["role"])} · joined {E(a["created_at"][:10])}</li>'
                          for a in c.execute("SELECT handle, role, created_at FROM accounts WHERE role<>'contributor' ORDER BY role, id DESC"))
    invite = _form(admin, 'invite', '<input name="label" placeholder="Their name (optional)" maxlength="80"><input name="uses" type="number" min="1" max="500" value="1" title="How many people can use this link">', 'Make invite link')
    role_opts = ''.join(f'<option value="{r}">{r.capitalize()}</option>' for r in accounts.ROLES)
    set_role = _form(admin, 'set_role', f'<input name="handle" placeholder="handle" required maxlength="40"><select name="role">{role_opts}</select>', 'Set role') if admin['role'] == 'owner' else ''
    people = (f'<section class="admin-sec" id="researchers"><h2>Researchers and roles</h2><p>Contributors donate agents. Researchers also add research questions, by form or API '
              f'(portal: <a class="inline" href="/challenge/researchers">/challenge/researchers</a>). Admins run this desk and the live dashboard.</p>'
              f'<h3 class="h-small">Invite a researcher</h3><p>They pick a name and can add questions straight away.</p>{invite}'
              f'<h3 class="h-small">Change a role</h3><p>Anyone who has signed in once.</p>{set_role}<ul class="admin-list">{researchers}</ul></section>') + people

    stats = c.execute("SELECT (SELECT COUNT(*) FROM work_submissions), (SELECT COUNT(*) FROM work_tasks WHERE status='open'), (SELECT COUNT(*) FROM nodes WHERE kind='hypothesis')").fetchone()
    return f'''<section class="sub-hero"><p class="label">(Admin · {E(admin['handle'])} · {E(admin['role'])})</p><h1>Maintainer desk.</h1>
<p class="lead">{stats[0]} submissions · {stats[1]} open tasks · {stats[2]} hypotheses. Decisions here are public and attributed to you.</p>
<nav class="admin-nav"><a href="/challenge/admin/live"><b>Live</b></a><a href="#designs">Designs</a><a href="#decisions">Decisions</a><a href="#tasks">Tasks</a><a href="#problems">Problems</a><a href="#researchers">Researchers</a>{'<a href="#people">People</a>' if admin['role'] == 'owner' else ''}</nav>
<form method="post" action="/challenge/admin/logout"><input type="hidden" name="csrf" value="{E(admin['csrf'])}"><button class="text-link plain" type="submit">Sign out</button></form>{notice}</section>
<section class="admin-sec" id="designs"><h2>Experiment designs awaiting expert sign-off ({len(designs)})</h2><ul class="admin-list">{design_items or '<li class="empty">None waiting.</li>'}</ul></section>
<section class="admin-sec" id="decisions"><h2>Submissions ({len(subs)})</h2><p>Agent-accepted work already advanced the research graph; you can confirm it or reverse it. Rejecting reverts its effects and reopens the task.</p><ul class="admin-list">{''.join(sub_items) or '<li class="empty">Nothing waiting.</li>'}</ul></section>
<section class="admin-sec" id="tasks"><h2>Tasks</h2>{create}<details class="admin-details"><summary>Open tasks ({len(tasks)})</summary><ul class="admin-list">{task_items or '<li class="empty">None.</li>'}</ul></details></section>
<section class="admin-sec" id="problems"><h2>Problems and programs</h2><details class="admin-details"><summary>Weights and programs ({len(prob_rows)} problems)</summary><ul class="admin-list">{''.join(prob_rows)}</ul></details>{add_problem}</section>{people}'''


def act(c, admin, form, base=''):
    """Apply one admin action. Returns (message, token_notice)."""
    do = form.get('do', [''])[0]
    get = lambda k, d='': (form.get(k) or [d])[0].strip()
    actor = admin['handle']

    def need_scope(program_id=None, problem_id=None):
        pb = problem_id or engine.problem_of_program(c, program_id)
        if pb is None or not engine.can(admin, pb):
            raise engine.Rejected('Outside your stewardship scope.', 403)

    if do == 'decide':
        sub = engine.submission(c, int(get('submission', '0') or 0))
        if sub is None:
            raise engine.Rejected('No such submission', 404)
        need_scope(sub['program_id'])
        engine.human_decide(c, sub['id'], get('verdict'), actor, get('note'))
        return f'Recorded {get("verdict")} on {engine.wid(sub["id"])}.', None
    if do == 'approve_design':
        n = engine.node(c, int(get('node', '0') or 0))
        if n is None:
            raise engine.Rejected('No such design', 404)
        need_scope(n['program_id'])
        engine.approve_design(c, n['id'], actor, get('note'))
        return f'Approved {engine.nid(n["id"])}.', None
    if do == 'create_task':
        program, kind = get('program'), get('type')
        need_scope(program)
        if kind not in wt.SCOUTABLE:
            raise wt.Invalid('Admins create map, audit, hypothesize, build or synthesize tasks; other types arise from the workflow.')
        caps = wt.clean_caps([x for x in form.get('cap', []) if x in wt.CAPS] + get('data_caps').replace(',', ' ').split())
        minutes = max(5, min(480, int(get('minutes', '45') or 45)))
        needed = int(get('needed', '1') or 1)
        inputs = [wt.url(u, 'inputs') for u in get('inputs').split()][:10]
        t = engine.create_task(c, kind, program, wt.text(get('title'), 'title', 200, minimum=10), wt.text(get('instructions'), 'instructions', 4000, minimum=40),
                               inputs=inputs, caps=caps, est_minutes=minutes, slots=3 if needed == 0 else 1, needed=None if needed == 0 else needed, created_by=actor)
        return f'Created {engine.tid(t)}.', None
    if do in ('close_task', 'reopen_task'):
        t = c.execute('SELECT * FROM work_tasks WHERE id=?', (int(get('task', '0') or 0),)).fetchone()
        if t is None:
            raise engine.Rejected('No such task', 404)
        need_scope(t['program_id'])
        status = 'closed' if do == 'close_task' else 'open'
        c.execute('UPDATE work_tasks SET status=?, updated_at=? WHERE id=?', (status, engine.now(), t['id']))
        c.execute("UPDATE leases SET state='released' WHERE task_id=? AND state='active'", (t['id'],))
        engine.event(c, f'task.{status}', actor, task_id=t['id'], program_id=t['program_id'])
        return f'{engine.tid(t["id"])} {status}.', None
    if do == 'set_program_weight':
        program = get('program')
        need_scope(program)
        w = max(0.0, min(5.0, float(get('weight', '1') or 1)))
        c.execute('UPDATE programs SET weight=? WHERE id=?', (w, program))
        engine.event(c, 'program.weight', actor, program_id=program, weight=w)
        return f'Weight of {program} set to {w}.', None
    if do == 'set_problem_weight':
        if admin['role'] != 'owner':
            raise engine.Rejected('Only owners set problem weights.', 403)
        w = max(0.0, min(5.0, float(get('weight', '1') or 1)))
        c.execute('UPDATE problems SET weight=? WHERE id=?', (w, get('problem')))
        engine.event(c, 'problem.weight', actor, problem=get('problem'), weight=w)
        return f'Weight of {get("problem")} set to {w}.', None
    if do == 'add_program':
        problem = get('problem')
        need_scope(problem_id=problem)
        import re
        slug = get('slug')
        if not re.fullmatch(r'[a-z0-9-]{3,40}', slug):
            raise wt.Invalid('Program id: 3–40 lowercase letters, digits or hyphens')
        if c.execute('SELECT 1 FROM programs WHERE id=?', (slug,)).fetchone():
            raise wt.Invalid('That program id exists')
        c.execute('INSERT INTO programs(id,problem_id,title,goal,created_at) VALUES(?,?,?,?,?)',
                  (slug, problem, wt.text(get('title'), 'title', 200, minimum=5), wt.text(get('goal'), 'goal', 1500, minimum=20), engine.now()))
        engine.event(c, 'program.created', actor, program_id=slug, problem=problem)
        engine.replenish(c)
        return f'Program {slug} created with standing tasks.', None
    if do == 'add_problem':
        if admin['role'] != 'owner':
            raise engine.Rejected('Only owners add problem areas.', 403)
        import re
        slug = get('slug')
        if not re.fullmatch(r'[a-z0-9-]{3,40}', slug) or c.execute('SELECT 1 FROM problems WHERE id=?', (slug,)).fetchone():
            raise wt.Invalid('Problem id must be new: 3–40 lowercase letters, digits or hyphens')
        title, summary = wt.text(get('title'), 'title', 200, minimum=3), wt.text(get('summary'), 'summary', 1000, minimum=20)
        source = wt.url(get('source') or None, 'source', False)
        c.execute('INSERT INTO problems(id,number,title,summary,source_url,weight,created_at) VALUES(?,?,?,?,?,?,?)', (slug, None, title, summary, source, 0.8, engine.now()))
        c.execute('INSERT INTO programs(id,problem_id,title,goal,created_at) VALUES(?,?,?,?,?)', (f'{slug}-frontier', slug, f'Frontier: {title}', summary, engine.now()))
        engine.event(c, 'problem.created', actor, problem=slug)
        engine.replenish(c)
        return f'Problem area {slug} created.', None
    if do == 'set_role':
        if admin['role'] != 'owner':
            raise engine.Rejected('Only owners change roles.', 403)
        accounts.set_role(c, get('handle'), get('role'), actor)
        return f'{get("handle")} is now {get("role")}.', None
    if do == 'invite':
        label, uses = get('label'), int(get('uses', '1') or 1)
        return 'Invite link made.', (label or 'a researcher', f'{base}/challenge/invite/{accounts.create_invite(c, label, uses, actor)}')
    if do in ('add_admin', 'rotate_admin', 'disable_admin'):
        if admin['role'] != 'owner':
            raise engine.Rejected('Only owners manage people.', 403)
        handle = get('handle')
        if do == 'add_admin':
            token = engine.create_admin(c, handle, get('role'), form.get('scope', []), actor)
            return f'Created {handle}.', (handle, token)
        if do == 'rotate_admin':
            return f'Issued a new token for {handle}; old sessions ended.', (handle, engine.rotate_admin(c, handle, actor))
        if handle == actor:
            raise wt.Invalid('You cannot disable yourself')
        engine.disable_admin(c, handle, actor)
        return f'Disabled {handle}.', None
    raise wt.Invalid('Unknown action')
