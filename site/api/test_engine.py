"""End-to-end tests of the research engine over real HTTP: seeding, typed claims, independence rules,
the full hypothesis lifecycle, human reversal, admin sessions and scopes, pages and the keep-going worker."""
import json
import os
import subprocess
import sys
import tempfile
import threading
import unittest
import urllib.error
import urllib.parse
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

import engine
import fake_agent
import server

HERE = Path(__file__).resolve().parent
WORKER = HERE.parent / 'dist/challenge/worker.py'


class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *a, **k):
        return None


class Engine(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        server.DB_PATH = str(Path(self.tmp.name) / 'engine.db')
        server.TASKS_DIR = HERE.parent / 'dist/challenge/tasks'
        server.init_db()
        self.http = ThreadingHTTPServer(('127.0.0.1', 0), server.Handler)
        threading.Thread(target=self.http.serve_forever, daemon=True).start()
        self.base = f'http://127.0.0.1:{self.http.server_port}'
        server.BASE = self.base
        self.addCleanup(self.stop)
        self.serial = 0

    def stop(self):
        self.http.shutdown()
        self.http.server_close()

    # ---- helpers ----
    def req(self, path, data=None, ip='10.0.0.1', form=None, cookie=None, method=None):
        headers = {'X-Forwarded-For': ip}
        raw = None
        if data is not None:
            raw, headers['Content-Type'] = json.dumps(data).encode(), 'application/json'
        if form is not None:
            raw, headers['Content-Type'] = urllib.parse.urlencode(form, doseq=True).encode(), 'application/x-www-form-urlencoded'
        if cookie:
            headers['Cookie'] = cookie
        opener = urllib.request.build_opener(NoRedirect)
        try:
            with opener.open(urllib.request.Request(self.base + path, data=raw, headers=headers, method=method)) as r:
                return r.status, r.read().decode(), dict(r.headers)
        except urllib.error.HTTPError as e:
            with e:
                return e.code, e.read().decode(), dict(e.headers)

    def j(self, *a, **k):
        code, body, _ = self.req(*a, **k)
        return code, json.loads(body)

    def claim(self, who, types=None, caps=('web',), problem='mp-04', minutes=120):
        return self.j('/challenge/api/work/claim', dict(caps=list(caps), minutes=minutes, types=types or [], handle=who, model='test-model', problem=problem), ip=f'10.0.0.{abs(hash(who)) % 200 + 1}')

    def do(self, who, types, caps=('web',), outcome='pass', problem='mp-04'):
        code, claim = self.claim(who, types, caps, problem)
        self.assertEqual(code, 201, claim)
        self.serial += 1
        env = fake_agent.envelope(claim['task'], outcome, self.serial)
        env.update(lease=claim['lease'], contributor=dict(handle=who, model='test-model', agent='test'))
        code, res = self.j('/challenge/api/work/submit', env, ip=f'10.0.0.{abs(hash(who)) % 200 + 1}')
        self.assertEqual(code, 201, res)
        return claim['task'], res

    def node_status(self, node_id):
        with server.db() as c:
            return c.execute('SELECT status FROM nodes WHERE id=?', (node_id,)).fetchone()[0]

    def latest_hypothesis(self):
        with server.db() as c:
            return c.execute("SELECT * FROM nodes WHERE kind='hypothesis' ORDER BY id DESC LIMIT 1").fetchone()

    # ---- tests ----
    def test_seed_covers_all_problems_aging_imports_and_lc_tasks(self):
        code, data = self.j('/challenge/api/work/problems')
        ids = [p['id'] for p in data['problems']]
        self.assertEqual(ids, [f'mp-{i:02d}' for i in range(1, 13)] + ['aging'])
        with server.db() as c:
            self.assertEqual(c.execute("SELECT COUNT(*) FROM nodes WHERE kind='investigation'").fetchone()[0], 31)
            self.assertEqual(c.execute("SELECT COUNT(*) FROM work_tasks WHERE external_key LIKE 'lc:%'").fetchone()[0], 5)
            # every open program has standing hypothesize + map work
            for (p,) in c.execute('SELECT id FROM programs'):
                types = {r[0] for r in c.execute("SELECT type FROM work_tasks WHERE program_id=? AND status='open'", (p,))}
                self.assertTrue({'hypothesize', 'map'} <= types, (p, types))
        server.init_db()  # idempotent reseed
        with server.db() as c:
            self.assertEqual(c.execute("SELECT COUNT(*) FROM nodes WHERE kind='investigation'").fetchone()[0], 31)

    def test_full_hypothesis_lifecycle_with_independence_rules(self):
        self.lifecycle()

    def lifecycle(self):
        task, hyp = self.do('alice', ['hypothesize'])
        self.assertEqual(task['type'], 'hypothesize')
        # alice cannot review her own work; nobody else's review exists in this program
        code, body = self.claim('alice', ['review'])
        self.assertEqual(code, 404)
        self.do('bob', ['review'])
        h = self.latest_hypothesis()
        self.assertEqual(h['status'], 'proposed')
        # alice cannot red-team her own hypothesis
        self.assertEqual(self.claim('alice', ['redteam'])[0], 404)
        self.do('bob', ['redteam'])
        self.do('carol', ['review'])
        self.assertEqual(self.node_status(h['id']), 'preregistered')
        with server.db() as c:
            sha = c.execute('SELECT prereg_sha256 FROM nodes WHERE id=?', (h['id'],)).fetchone()[0]
        self.assertEqual(len(sha), 64)
        # tests need exec; a web-only agent is not offered the test
        self.assertEqual(self.claim('dave', ['test'], caps=('web',))[0], 404)
        code, claim = self.claim('dave', ['test'], caps=('web', 'exec'))
        self.assertEqual(code, 201)
        self.assertEqual(claim['task']['preregistration']['sha256'], sha)
        env = fake_agent.envelope(claim['task'])
        env['result']['preregistration_sha256'] = '0' * 64
        env['lease'] = claim['lease']
        code, res = self.j('/challenge/api/work/submit', env, ip=f'10.0.0.{abs(hash("dave")) % 200 + 1}')
        self.assertEqual(code, 400)
        self.assertIn('preregistration', res['error'])
        env['result']['preregistration_sha256'] = sha
        code, res = self.j('/challenge/api/work/submit', env, ip=f'10.0.0.{abs(hash("dave")) % 200 + 1}')
        self.assertEqual(code, 201, res)
        test_sub = res['id']
        # the used lease cannot submit again
        self.assertEqual(self.j('/challenge/api/work/submit', env, ip=f'10.0.0.{abs(hash("dave")) % 200 + 1}')[0], 409)
        self.do('bob', ['review'], caps=('web', 'exec'))
        self.assertEqual(self.node_status(h['id']), 'survived_test')
        # replication must come from someone else
        self.assertEqual(self.claim('dave', ['replicate'], caps=('web', 'exec'))[0], 404)
        rtask, _ = self.do('erin', ['replicate'], caps=('web', 'exec'))
        self.assertEqual(rtask['target_submission']['id'], test_sub)
        self.do('carol', ['review'])
        self.assertEqual(self.node_status(h['id']), 'replicated')
        self.do('bob', ['design'])
        self.do('alice', ['review'])
        self.assertEqual(self.node_status(h['id']), 'design_proposed')
        with server.db() as c:
            design = c.execute("SELECT * FROM nodes WHERE kind='design'").fetchone()
        self.assertEqual(design['status'], 'awaiting_expert')
        # public pages render the record
        for path in ['/challenge/problems', '/challenge/p/mp-04', f'/challenge/n/{h["id"]}', f'/challenge/n/{design["id"]}',
                     f'/challenge/w/{test_sub}', f'/challenge/t/{rtask["id"]}', '/challenge/queue', '/challenge/review',
                     '/challenge/activity', '/challenge/credits', '/challenge/contributions']:
            code, body, _ = self.req(path)
            self.assertEqual(code, 200, path)
        self.assertIn('Preregistration', self.req(f'/challenge/n/{h["id"]}')[1])
        code, body, headers = self.req(f'/challenge/api/work/submissions/{test_sub}/files/verify.py')
        self.assertEqual((code, body, headers['X-Content-Type-Options']), (200, 'print("ok")\n', 'nosniff'))
        code, events = self.j('/challenge/api/work/events')
        self.assertTrue(any(e['event_type'] == 'submission.accepted' for e in events['events']))
        return h, design

    def test_kill_paths(self):
        self.do('alice', ['hypothesize'])
        self.do('bob', ['review'])
        h = self.latest_hypothesis()
        self.do('bob', ['redteam'], outcome='kill')
        self.do('carol', ['review'])
        self.assertEqual(self.node_status(h['id']), 'killed')
        # a test can also kill a preregistered hypothesis
        self.do('alice', ['hypothesize'])
        self.do('bob', ['review'])
        h2 = self.latest_hypothesis()
        self.do('bob', ['redteam'])
        self.do('carol', ['review'])
        self.do('dave', ['test'], caps=('web', 'exec'), outcome='kill')
        self.do('erin', ['review'], caps=('web', 'exec'))
        self.assertEqual(self.node_status(h2['id']), 'killed')

    def test_agent_rejection_reopens_and_flood_control(self):
        code, claim = self.claim('alice', ['hypothesize'])
        env = fake_agent.envelope(claim['task'])
        env['lease'] = claim['lease']
        self.j('/challenge/api/work/submit', env, ip=f'10.0.0.{abs(hash("alice")) % 200 + 1}')
        code, rclaim = self.claim('bob', ['review'])
        rev = fake_agent.envelope(rclaim['task'])
        rev['result'].update(verdict='reject', checks=dict(contract_met=False, source_supported=True, scope_honest=True, distinct=False, reproducible_or_na=True))
        rev['lease'] = rclaim['lease']
        code, res = self.j('/challenge/api/work/submit', rev, ip=f'10.0.0.{abs(hash("bob")) % 200 + 1}')
        self.assertEqual(code, 201, res)
        with server.db() as c:
            self.assertEqual(c.execute("SELECT status FROM work_submissions WHERE type='hypothesize'").fetchone()[0], 'rejected')
            self.assertEqual(c.execute("SELECT COUNT(*) FROM nodes WHERE kind='hypothesis'").fetchone()[0], 0)
        # five accepted proposals awaiting red-team pause new proposals for the program
        for i in range(engine.FLOOD_LIMIT):
            self.do(f'p{i}', ['hypothesize'])
            self.do(f'r{i}', ['review'])
        self.assertEqual(self.claim('zed', ['hypothesize'])[0], 404)
        self.assertEqual(self.claim('zed', ['hypothesize'], problem='mp-02')[0], 201)

    def test_lease_heartbeat_release_and_validation_errors(self):
        code, claim = self.claim('alice', ['map'])
        self.assertEqual(code, 201)
        self.assertEqual(self.j('/challenge/api/work/heartbeat', {'lease': claim['lease']})[0], 200)
        # map task has one slot: nobody else gets it while leased
        self.assertEqual(self.claim('bob', ['map'])[0], 404)
        self.assertEqual(self.j('/challenge/api/work/release', {'lease': claim['lease']})[0], 200)
        code, claim = self.claim('bob', ['map'])
        self.assertEqual(code, 201)
        env = fake_agent.envelope(claim['task'])
        env['lease'] = claim['lease']
        env['report_markdown'] = 'short'
        code, res = self.j('/challenge/api/work/submit', env)
        self.assertEqual(code, 400)
        self.assertIn('report_markdown', res['error'])
        del env['sources']
        env['report_markdown'] = fake_agent.LONG
        self.assertIn('source', self.j('/challenge/api/work/submit', env)[1]['error'])
        self.assertEqual(self.j('/challenge/api/work/submit', {'lease': 'nope'})[0], 404)
        code, types = self.j('/challenge/api/work/types')
        self.assertEqual(len(types['types']), 11)

    def test_admin_session_csrf_design_approval_reversal_and_scopes(self):
        h, design = self.lifecycle()
        with server.db() as c:
            token = engine.create_admin(c, 'daniel', 'owner', [], 'test')
        self.assertIn('sign-in', self.req('/challenge/admin')[1])
        self.assertEqual(self.req('/challenge/admin/login', form={'token': 'wrong'})[0], 403)
        code, _, headers = self.req('/challenge/admin/login', form={'token': token})
        self.assertEqual(code, 303)
        self.assertIn('HttpOnly', headers['Set-Cookie'])
        cookie = headers['Set-Cookie'].split(';')[0]
        code, page, headers = self.req('/challenge/admin', cookie=cookie)
        self.assertIn('Maintainer desk', page)
        self.assertEqual(headers['Cache-Control'], 'no-store')
        csrf = page.split('name="csrf" value="')[1].split('"')[0]
        # wrong CSRF is refused
        self.assertEqual(self.req('/challenge/admin/action', form={'csrf': 'x', 'do': 'approve_design', 'node': design['id'], 'note': 'Expert reviewed.'}, cookie=cookie)[0], 403)
        code, _, _ = self.req('/challenge/admin/action', form={'csrf': csrf, 'do': 'approve_design', 'node': design['id'], 'note': 'Reviewed by a domain expert.'}, cookie=cookie)
        self.assertEqual(code, 303)
        self.assertEqual(self.node_status(design['id']), 'expert_approved')
        self.assertEqual(self.node_status(h['id']), 'design_approved')
        # reversal: accept a new hypothesis by agent review, then a human rejects it
        self.do('alice', ['hypothesize'])
        self.do('bob', ['review'])
        h2 = self.latest_hypothesis()
        with server.db() as c:
            sub = c.execute("SELECT id FROM work_submissions WHERE type='hypothesize' ORDER BY id DESC LIMIT 1").fetchone()[0]
            redteam = c.execute("SELECT id FROM work_tasks WHERE type='redteam' AND node_id=?", (h2['id'],)).fetchone()[0]
        code, _, _ = self.req('/challenge/admin/action', form={'csrf': csrf, 'do': 'decide', 'submission': sub, 'verdict': 'reject', 'note': 'Duplicate of an earlier hypothesis.'}, cookie=cookie)
        self.assertEqual(code, 303)
        self.assertEqual(self.node_status(h2['id']), 'withdrawn')
        with server.db() as c:
            self.assertEqual(c.execute('SELECT status FROM work_tasks WHERE id=?', (redteam,)).fetchone()[0], 'closed')
        # owner creates a steward scoped to cryopreservation, who cannot act on Rubisco work
        code, page, _ = self.req('/challenge/admin/action', form={'csrf': csrf, 'do': 'add_admin', 'handle': 'cryo-steward', 'role': 'steward', 'scope': ['mp-02']}, cookie=cookie)
        self.assertEqual(code, 200)
        steward_token = page.split('<p class="mono">')[1].split('<')[0]
        self.assertTrue(steward_token.startswith('lca_'))
        code, _, headers = self.req('/challenge/admin/login', form={'token': steward_token}, ip='10.9.9.9')
        scookie = headers['Set-Cookie'].split(';')[0]
        spage = self.req('/challenge/admin', cookie=scookie)[1]
        self.assertNotIn('id="people"', spage)
        scsrf = spage.split('name="csrf" value="')[1].split('"')[0]
        code, body, _ = self.req('/challenge/admin/action', form={'csrf': scsrf, 'do': 'decide', 'submission': sub, 'verdict': 'accept', 'note': 'Looks fine to me.'}, cookie=scookie)
        self.assertEqual(code, 403)
        self.assertIn('scope', body)
        # steward can create a task in scope
        code, _, _ = self.req('/challenge/admin/action', form={'csrf': scsrf, 'do': 'create_task', 'program': 'mp-02-frontier', 'type': 'audit',
                                                                'title': 'Check the vitrification warming-rate claim', 'instructions': 'Read the paper and record what the warming-rate data support, with locations.',
                                                                'cap': ['web'], 'minutes': '30', 'needed': '1'}, cookie=scookie)
        self.assertEqual(code, 303)
        # logout ends the session
        self.req('/challenge/admin/logout', form={'csrf': scsrf}, cookie=scookie)
        self.assertIn('sign-in', self.req('/challenge/admin', cookie=scookie)[1])

    def test_keep_going_worker_runs_until_budget(self):
        # Every local worker shares 127.0.0.1, so independence falls back to handles here.
        engine.IP_INDEPENDENCE = False
        self.addCleanup(setattr, engine, 'IP_INDEPENDENCE', True)
        agent = json.dumps([sys.executable, str(HERE / 'fake_agent.py')])
        with tempfile.TemporaryDirectory() as work:
            for who, types, n in (('alice', 'hypothesize', 2), ('bob', 'review', 2)):
                out = subprocess.run([sys.executable, str(WORKER), '--base', self.base, '--agent', agent, '--handle', who, '--model', 'fake',
                                      '--caps', 'web', '--types', types, '--problem', 'mp-04', '--max-tasks', str(n), '--workdir', work],
                                     capture_output=True, text=True, timeout=120, env={**os.environ, 'HOME': work})
                self.assertEqual(out.returncode, 0, out.stderr)
                self.assertIn(f'Done: {n} submission(s)', out.stdout, out.stdout + out.stderr)
        with server.db() as c:
            self.assertEqual(c.execute("SELECT COUNT(*) FROM nodes WHERE kind='hypothesis' AND status='proposed'").fetchone()[0], 2)


if __name__ == '__main__':
    unittest.main()
